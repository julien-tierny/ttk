#include <vtkDoubleArray.h>
#include <vtkFloatArray.h>
#include <vtkGenericCell.h>
#include <vtkIdList.h>
#include <vtkIdTypeArray.h>
#include <vtkInformation.h>
#include <vtkIntArray.h>
#include <vtkNew.h>
#include <vtkPointData.h>
#include <vtkPointSet.h>
#include <vtkPoints.h>

#include <ttkDistanceField.h>
#include <ttkMacros.h>
#include <ttkUtils.h>

vtkStandardNewMacro(ttkDistanceField);

ttkDistanceField::ttkDistanceField() {
  this->SetNumberOfInputPorts(2);
  this->SetNumberOfOutputPorts(1);
}

int ttkDistanceField::FillInputPortInformation(int port, vtkInformation *info) {
  if(port == 0) {
    info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkDataSet");
    return 1;
  } else if(port == 1) {
    info->Set(vtkAlgorithm::INPUT_REQUIRED_DATA_TYPE(), "vtkPointSet");
    return 1;
  }
  return 0;
}

int ttkDistanceField::FillOutputPortInformation(int port,
                                                vtkInformation *info) {
  if(port == 0) {
    info->Set(ttkAlgorithm::SAME_DATA_TYPE_AS_INPUT_PORT(), 0);
    return 1;
  }
  return 0;
}

void ttkDistanceField::extractSourceGeometry(
  vtkPointSet *const sources,
  std::vector<float> &points,
  std::vector<ttk::SimplexId> &connectivity,
  std::vector<ttk::SimplexId> &offsets) const {

  const vtkIdType nPoints = sources->GetNumberOfPoints();
  const vtkIdType nCells = sources->GetNumberOfCells();

  points.resize(3 * nPoints);
  for(vtkIdType i = 0; i < nPoints; ++i) {
    double p[3];
    sources->GetPoint(i, p);
    for(int j = 0; j < 3; ++j) {
      points[3 * i + j] = static_cast<float>(p[j]);
    }
  }

  connectivity.clear();
  offsets.assign(1, 0);
  std::vector<bool> hasCell(nPoints, false);

  // split the cells into simplices (this supports polylines, quads, etc.)
  vtkNew<vtkGenericCell> cell{};
  vtkNew<vtkIdList> simplices{};
  vtkNew<vtkPoints> simplexPoints{};
  for(vtkIdType i = 0; i < nCells; ++i) {
    sources->GetCell(i, cell);
    cell->Triangulate(0, simplices, simplexPoints);
    const vtkIdType simplexSize = cell->GetCellDimension() + 1;
    const vtkIdType nSimplices = simplices->GetNumberOfIds() / simplexSize;
    for(vtkIdType j = 0; j < nSimplices * simplexSize; ++j) {
      const auto id = simplices->GetId(j);
      hasCell[id] = true;
      connectivity.emplace_back(id);
      if((j + 1) % simplexSize == 0) {
        offsets.emplace_back(connectivity.size());
      }
    }
  }

  // points which do not belong to any cell are sources too
  for(vtkIdType i = 0; i < nPoints; ++i) {
    if(!hasCell[i]) {
      connectivity.emplace_back(i);
      offsets.emplace_back(connectivity.size());
    }
  }
}

int ttkDistanceField::RequestData(vtkInformation *ttkNotUsed(request),
                                  vtkInformationVector **inputVector,
                                  vtkInformationVector *outputVector) {
  ttk::Timer const globalTimer;

  vtkDataSet *domain = vtkDataSet::GetData(inputVector[0]);
  vtkPointSet *sources = vtkPointSet::GetData(inputVector[1]);
  vtkDataSet *output = vtkDataSet::GetData(outputVector);

  auto triangulation = ttkAlgorithm::GetTriangulation(domain);
  if(triangulation == nullptr) {
    this->printErr("Wrong triangulation.");
    return 0;
  }

  this->preconditionTriangulation(triangulation);

  const int numberOfPointsInDomain = domain->GetNumberOfPoints();
  if(numberOfPointsInDomain == 0) {
    printErr("Domain has no points.");
    return 0;
  }

  const int numberOfPointsInSources = sources->GetNumberOfPoints();
  if(numberOfPointsInSources == 0) {
    printErr("Sources have no points.");
    return 0;
  }

  std::vector<ttk::SimplexId> idSpareStorage{};
  auto *identifiers = this->GetIdentifierArrayPtr(
    ForceInputVertexScalarField, 0, ttk::VertexScalarFieldName, sources,
    idSpareStorage, 0, false);

  // without identifiers, use the geometry of the sources
  std::vector<float> sourcePoints{};
  std::vector<ttk::SimplexId> sourceConnectivity{}, sourceOffsets{};
  if(identifiers == nullptr) {
    this->printWrn("No vertex identifier field detected on the sources.");
    this->printWrn(isRegularGrid(*triangulation)
                     ? "Using the Euclidean distance to the source geometry."
                     : "Projecting the sources onto the input geometry.");
    this->extractSourceGeometry(
      sources, sourcePoints, sourceConnectivity, sourceOffsets);
    this->setSourcePoints(sourcePoints.data());
    this->setSourceCells(sourceOffsets.size() - 1, sourceConnectivity.data(),
                         sourceOffsets.data());
  }

  vtkNew<ttkSimplexIdTypeArray> origin{};
  origin->SetNumberOfComponents(1);
  origin->SetNumberOfTuples(numberOfPointsInDomain);
  origin->SetName(ttk::VertexScalarFieldName);

  vtkNew<ttkSimplexIdTypeArray> seg{};
  seg->SetNumberOfComponents(1);
  seg->SetNumberOfTuples(numberOfPointsInDomain);
  seg->SetName("SeedIdentifier");

  this->setVertexNumber(numberOfPointsInDomain);
  this->setSourceNumber(numberOfPointsInSources);
  this->setVertexIdentifierScalarFieldPointer(identifiers);
  this->setOutputIdentifiers(ttkUtils::GetVoidPointer(origin));
  this->setOutputSegmentation(ttkUtils::GetVoidPointer(seg));

  vtkSmartPointer<vtkDataArray> distanceScalars{};
  int ret{};
  switch(static_cast<DistanceType>(OutputScalarFieldType)) {
    case DistanceType::Float:
      distanceScalars = vtkFloatArray::New();
      distanceScalars->SetNumberOfComponents(1);
      distanceScalars->SetNumberOfTuples(numberOfPointsInDomain);
      distanceScalars->SetName(OutputScalarFieldName.data());

      this->setOutputScalarFieldPointer(
        ttkUtils::GetVoidPointer(distanceScalars));
      ttkTemplateMacro(
        triangulation->getType(), (ret = this->execute<float, TTK_TT>(
                                     (TTK_TT *)triangulation->getData())));
      break;

    case DistanceType::Double:
      distanceScalars = vtkDoubleArray::New();
      distanceScalars->SetNumberOfComponents(1);
      distanceScalars->SetNumberOfTuples(numberOfPointsInDomain);
      distanceScalars->SetName(OutputScalarFieldName.data());

      this->setOutputScalarFieldPointer(
        ttkUtils::GetVoidPointer(distanceScalars));

      ttkTemplateMacro(
        triangulation->getType(), (ret = this->execute<double, TTK_TT>(
                                     (TTK_TT *)triangulation->getData())));
      break;

    default:
      printErr("Invalid scalar field type.");
      return 0;
      break;
  }

  // something wrong in baseCode
  if(ret != 0) {
    printErr("DistanceField.execute() error code : " + std::to_string(ret));
    return 0;
  }

  // update result
  output->ShallowCopy(domain);
  output->GetPointData()->AddArray(distanceScalars);
  output->GetPointData()->AddArray(origin);
  output->GetPointData()->AddArray(seg);
  distanceScalars->Delete();

  return 1;
}
