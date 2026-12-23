/// \ingroup base
/// \class ttk::DistanceField
/// \author Guillaume Favelier <guillaume.favelier@lip6.fr>
/// \date March 2016
///
/// \brief TTK processing package for distance field computation on PL
/// manifolds.
///
/// This package takes a list of sources and produces a distance field to the
/// closest source.
///
/// The sources can be specified in two ways:
///
/// - with vertex identifiers (setVertexIdentifierScalarFieldPointer()): the
/// sources are vertices of the input triangulation.
///
/// - with a geometrical object (setSourcePoints() and setSourceCells()), e.g. a
/// point cloud, a curve or a surface, without any correspondence with the
/// vertices of the input triangulation. This is used when no vertex identifier
/// is provided.
///
/// The type of distance depends on the input triangulation:
///
/// - regular grids: exact Euclidean distance to the sources (accelerated with
/// a BVH data structure). Periodic boundaries are not taken into account.
///
/// - otherwise: geodesic distance, approximated by shortest paths along the
/// edges of the triangulation (Dijkstra's algorithm). If the sources are given
/// as a geometrical object, each of its vertices is first projected to its
/// closest point on the triangulation, and the distance to these projections is
/// computed.
///
/// \b Related \b publication \n
/// "A note on two problems in connexion with graphs" \n
/// Edsger W. Dijkstra \n
/// Numerische Mathematik, 1959.
///
/// \sa ttkDistanceField.cpp %for a usage example.
#pragma once

// base code includes
#include <BoundingVolumeHierarchy.h>
#include <Dijkstra.h>
#include <Geometry.h>
#include <Triangulation.h>

// std includes
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <string>
#include <vector>

namespace ttk {

  class DistanceField : virtual public Debug {
  public:
    DistanceField();

    template <typename dataType>
    dataType getDistance(const SimplexId a, const SimplexId b) const;

    template <typename dataType,
              class triangulationType = ttk::AbstractTriangulation>
    int execute(const triangulationType *) const;

    inline void setVertexNumber(SimplexId vertexNumber) {
      vertexNumber_ = vertexNumber;
    }

    /// Set the number of source points (i.e. the number of vertex identifiers
    /// or the number of points of the geometrical object).
    inline void setSourceNumber(SimplexId sourceNumber) {
      sourceNumber_ = sourceNumber;
    }

    /// \return True if the triangulation is a regular grid (in which case
    /// Euclidean distances are computed).
    static bool isRegularGrid(const AbstractTriangulation &triangulation);

    inline int preconditionTriangulation(AbstractTriangulation *triangulation) {
      if(isRegularGrid(*triangulation)) {
        // no traversal needed for Euclidean distances
        return 0;
      }
      return triangulation->preconditionVertexNeighbors();
    }

    /// Set the identifiers of the source vertices in the triangulation. If
    /// null, the geometry of the sources is used instead (see
    /// setSourcePoints()).
    inline void setVertexIdentifierScalarFieldPointer(SimplexId *const data) {
      vertexIdentifierScalarFieldPointer_ = data;
    }

    /// Set the coordinates of the source points (only used without vertex
    /// identifiers).
    /// \param data xyz coordinates (size: 3 * number of sources).
    inline void setSourcePoints(const float *const data) {
      sourcePoints_ = data;
    }

    /// Set the cells of the sources (only used without vertex identifiers, on
    /// regular grids). If there is none, the sources are the source points.
    /// \param cellNumber Number of cells. The cells are simplices, possibly of
    /// different dimensions.
    /// \param connectivity Source point identifiers for each cell.
    /// \param offsets Position of the first vertex of each cell in
    /// \p connectivity (size: \p cellNumber + 1).
    inline void setSourceCells(const SimplexId cellNumber,
                               const SimplexId *const connectivity,
                               const SimplexId *const offsets) {
      sourceCellNumber_ = cellNumber;
      sourceConnectivity_ = connectivity;
      sourceOffsets_ = offsets;
    }

    inline void setOutputScalarFieldPointer(void *data) {
      outputScalarFieldPointer_ = data;
    }

    /// Set the output buffer for the identifier of the triangulation vertex
    /// associated to the closest source: the source itself if vertex
    /// identifiers are provided, otherwise the vertex which is the nearest to
    /// the closest point of the sources (-1 for unreachable vertices).
    inline void setOutputIdentifiers(void *data) {
      outputIdentifiers_ = data;
    }

    /// Set the output buffer for the index of the closest source: its rank
    /// among the sorted vertex identifiers if these are provided, otherwise the
    /// index of the closest source point (-1 for unreachable vertices).
    inline void setOutputSegmentation(void *data) {
      outputSegmentation_ = data;
    }

  protected:
    using BVH = BoundingVolumeHierarchy<SimplexId>;

    /// Euclidean distances on regular grids.
    /// \param sources Sorted list of source vertices (empty if no vertex
    /// identifiers are provided).
    template <typename dataType, class triangulationType>
    int executeEuclidean(const std::vector<SimplexId> &sources,
                         const triangulationType &triangulation) const;

    /// Geodesic distances on arbitrary triangulations.
    /// \param sources Sorted list of source vertices (empty if no vertex
    /// identifiers are provided).
    template <typename dataType, class triangulationType>
    int executeGeodesic(const std::vector<SimplexId> &sources,
                        const triangulationType &triangulation) const;

    /// Project the source points on the triangulation.
    /// \param triangulation Input triangulation.
    /// \param seeds Output seeds for the shortest path computation (the
    /// vertices of the cells containing the projections).
    /// \param nearestVertices Output nearest triangulation vertex of the
    /// projection of each source point.
    template <typename dataType, class triangulationType>
    int projectSources(const triangulationType &triangulation,
                       std::vector<Dijkstra::Seed<dataType>> &seeds,
                       std::vector<SimplexId> &nearestVertices) const;

    SimplexId vertexNumber_{};
    SimplexId sourceNumber_{};
    SimplexId *vertexIdentifierScalarFieldPointer_{};
    const float *sourcePoints_{};
    SimplexId sourceCellNumber_{};
    const SimplexId *sourceConnectivity_{};
    const SimplexId *sourceOffsets_{};
    void *outputScalarFieldPointer_{};
    void *outputIdentifiers_{};
    void *outputSegmentation_{};
  };
} // namespace ttk

template <typename dataType, class triangulationType>
int ttk::DistanceField::execute(const triangulationType *triangulation_) const {

  // start global timer
  ttk::Timer globalTimer;

#ifndef TTK_ENABLE_KAMIKAZE
  if(triangulation_ == nullptr || outputScalarFieldPointer_ == nullptr
     || outputIdentifiers_ == nullptr || outputSegmentation_ == nullptr) {
    this->printErr("Input triangulation or output buffers are not set.");
    return -1;
  }
  if(sourceNumber_ <= 0
     || (vertexIdentifierScalarFieldPointer_ == nullptr
         && sourcePoints_ == nullptr)) {
    this->printErr("No input sources.");
    return -2;
  }
#endif // TTK_ENABLE_KAMIKAZE

  // get the source vertices (sorted, without duplicates)
  std::vector<SimplexId> sources{};
  if(vertexIdentifierScalarFieldPointer_ != nullptr) {
    sources.assign(vertexIdentifierScalarFieldPointer_,
                   vertexIdentifierScalarFieldPointer_ + sourceNumber_);
    std::sort(sources.begin(), sources.end());
    sources.erase(std::unique(sources.begin(), sources.end()), sources.end());
#ifndef TTK_ENABLE_KAMIKAZE
    if(sources.front() < 0 || sources.back() >= vertexNumber_) {
      this->printErr("Source vertex identifiers are out of range.");
      return -3;
    }
#endif // TTK_ENABLE_KAMIKAZE
  }

  const int ret = isRegularGrid(*triangulation_)
                    ? this->executeEuclidean<dataType>(sources, *triangulation_)
                    : this->executeGeodesic<dataType>(sources, *triangulation_);
  if(ret != 0) {
    this->printErr(
      "Algorithm not successful (error code:  " + std::to_string(ret) + ").");
    return ret;
  }

  this->printMsg(
    "Complete", 1.0, globalTimer.getElapsedTime(), this->threadNumber_);

  return 0;
}

template <typename dataType, class triangulationType>
int ttk::DistanceField::executeEuclidean(
  const std::vector<SimplexId> &sources,
  const triangulationType &triangulation) const {

  Timer tm{};

  auto *const dist = static_cast<dataType *>(outputScalarFieldPointer_);
  auto *const origin = static_cast<SimplexId *>(outputIdentifiers_);
  auto *const seg = static_cast<SimplexId *>(outputSegmentation_);

  const bool hasIdentifiers = !sources.empty();

  // geometry of the sources
  const float *points = sourcePoints_;
  SimplexId cellNumber = sourceCellNumber_;
  const SimplexId *connectivity = sourceConnectivity_;
  const SimplexId *offsets = sourceOffsets_;

  std::vector<float> vertexPoints{};
  if(hasIdentifiers) {
    vertexPoints.resize(3 * sources.size());
    for(size_t i = 0; i < sources.size(); ++i) {
      triangulation.getVertexPoint(sources[i], vertexPoints[3 * i + 0],
                                   vertexPoints[3 * i + 1],
                                   vertexPoints[3 * i + 2]);
    }
    points = vertexPoints.data();
  }

  // no cells: each source point is a cell
  std::vector<SimplexId> pointCells{};
  if(hasIdentifiers || cellNumber == 0) {
    cellNumber = hasIdentifiers ? sources.size() : sourceNumber_;
    pointCells.resize(cellNumber + 1);
    std::iota(pointCells.begin(), pointCells.end(), 0);
    connectivity = pointCells.data();
    offsets = pointCells.data();
  }

  const BVH bvh(points, connectivity, offsets, cellNumber);

  this->printMsg("Built BVH (" + std::to_string(cellNumber) + " source cells)",
                 1.0, tm.getElapsedTime(), 1);
  tm.reStart();

  // grid geometry, to get the nearest grid vertex of a point
  const auto &dimensions = triangulation.getGridDimensions();
  std::array<float, 3> firstPoint{}, lastPoint{};
  triangulation.getVertexPoint(0, firstPoint[0], firstPoint[1], firstPoint[2]);
  triangulation.getVertexPoint(
    vertexNumber_ - 1, lastPoint[0], lastPoint[1], lastPoint[2]);

  const auto getNearestGridVertex = [&](const std::array<double, 3> &p) {
    SimplexId vertexId = 0, stride = 1;
    for(int i = 0; i < 3; ++i) {
      const double length = static_cast<double>(lastPoint[i])
                            - static_cast<double>(firstPoint[i]);
      if(dimensions[i] > 1 && length != 0) {
        const double x = (p[i] - firstPoint[i]) / length;
        vertexId += stride
                    * static_cast<SimplexId>(std::round(
                      std::min(std::max(x, 0.0), 1.0) * (dimensions[i] - 1)));
      }
      stride *= dimensions[i];
    }
    return vertexId;
  };

  // process blocks of consecutive vertices, to use the result of a vertex as an
  // initial guess for the next one
  const SimplexId blockSize = 1024;
  const SimplexId blockNumber = (vertexNumber_ + blockSize - 1) / blockSize;

#ifdef TTK_ENABLE_OPENMP
#pragma omp parallel for num_threads(threadNumber_) schedule(dynamic)
#endif // TTK_ENABLE_OPENMP
  for(SimplexId b = 0; b < blockNumber; ++b) {
    typename BVH::ClosestCell closest{};
    const SimplexId end = std::min(vertexNumber_, (b + 1) * blockSize);

    for(SimplexId v = b * blockSize; v < end; ++v) {
      std::array<float, 3> p{};
      triangulation.getVertexPoint(v, p[0], p[1], p[2]);
      bvh.getClosestCell(p.data(), points, connectivity, offsets, closest);
      dist[v] = std::sqrt(closest.squaredDistance);

      if(hasIdentifiers) {
        seg[v] = closest.id;
        origin[v] = sources[closest.id];
        continue;
      }

      origin[v] = getNearestGridVertex(closest.point);

      // closest vertex of the source cell
      double minDistance = std::numeric_limits<double>::max();
      for(SimplexId i = offsets[closest.id]; i < offsets[closest.id + 1]; ++i) {
        const float *const q = &points[3 * connectivity[i]];
        const std::array<double, 3> vertex{q[0], q[1], q[2]};
        const double d
          = Geometry::distance(vertex.data(), closest.point.data());
        if(d < minDistance) {
          minDistance = d;
          seg[v] = connectivity[i];
        }
      }
    }
  }

  this->printMsg("Computed Euclidean distances", 1.0, tm.getElapsedTime(),
                 this->threadNumber_);

  return 0;
}

template <typename dataType, class triangulationType>
int ttk::DistanceField::projectSources(
  const triangulationType &triangulation,
  std::vector<Dijkstra::Seed<dataType>> &seeds,
  std::vector<SimplexId> &nearestVertices) const {

  Timer tm{};

  // geometry of the triangulation
  std::vector<float> points(3 * static_cast<size_t>(vertexNumber_));
#ifdef TTK_ENABLE_OPENMP
#pragma omp parallel for num_threads(threadNumber_)
#endif // TTK_ENABLE_OPENMP
  for(SimplexId i = 0; i < vertexNumber_; ++i) {
    const size_t j = 3 * static_cast<size_t>(i);
    triangulation.getVertexPoint(i, points[j], points[j + 1], points[j + 2]);
  }

  // all the cells have the same dimension (if there is no cell, project on the
  // vertices)
  const bool hasCells = triangulation.getNumberOfCells() > 0;
  const SimplexId cellNumber
    = hasCells ? triangulation.getNumberOfCells() : vertexNumber_;
  const SimplexId cellSize
    = hasCells ? triangulation.getCellVertexNumber(0) : 1;

  std::vector<SimplexId> connectivity(static_cast<size_t>(cellNumber)
                                      * cellSize);
  std::vector<SimplexId> offsets(cellNumber + 1);
#ifdef TTK_ENABLE_OPENMP
#pragma omp parallel for num_threads(threadNumber_)
#endif // TTK_ENABLE_OPENMP
  for(SimplexId i = 0; i < cellNumber; ++i) {
    offsets[i] = i * cellSize;
    if(hasCells) {
      for(SimplexId j = 0; j < cellSize; ++j) {
        triangulation.getCellVertex(i, j, connectivity[offsets[i] + j]);
      }
    } else {
      connectivity[i] = i;
    }
  }
  offsets[cellNumber] = cellNumber * cellSize;

  const BVH bvh(points.data(), connectivity.data(), offsets.data(), cellNumber);

  this->printMsg("Built BVH (" + std::to_string(cellNumber) + " cells)", 1.0,
                 tm.getElapsedTime(), this->threadNumber_);
  tm.reStart();

  seeds.resize(static_cast<size_t>(sourceNumber_) * cellSize);
  nearestVertices.resize(sourceNumber_);

#ifdef TTK_ENABLE_OPENMP
#pragma omp parallel for num_threads(threadNumber_)
#endif // TTK_ENABLE_OPENMP
  for(SimplexId i = 0; i < sourceNumber_; ++i) {
    typename BVH::ClosestCell closest{};
    bvh.getClosestCell(&sourcePoints_[3 * static_cast<size_t>(i)],
                       points.data(), connectivity.data(), offsets.data(),
                       closest);

    // the distance to the projection is exact within the cell containing it
    double minDistance = std::numeric_limits<double>::max();
    for(SimplexId j = 0; j < cellSize; ++j) {
      const SimplexId v = connectivity[offsets[closest.id] + j];
      const float *const q = &points[3 * static_cast<size_t>(v)];
      const std::array<double, 3> vertex{q[0], q[1], q[2]};
      const double d = Geometry::distance(vertex.data(), closest.point.data());
      seeds[static_cast<size_t>(i) * cellSize + j]
        = {v, static_cast<dataType>(d), i};
      if(d < minDistance) {
        minDistance = d;
        nearestVertices[i] = v;
      }
    }
  }

  this->printMsg("Projected " + std::to_string(sourceNumber_) + " sources", 1.0,
                 tm.getElapsedTime(), this->threadNumber_);

  return 0;
}

template <typename dataType, class triangulationType>
int ttk::DistanceField::executeGeodesic(
  const std::vector<SimplexId> &sources,
  const triangulationType &triangulation) const {

  auto *const dist = static_cast<dataType *>(outputScalarFieldPointer_);
  auto *const origin = static_cast<SimplexId *>(outputIdentifiers_);
  auto *const seg = static_cast<SimplexId *>(outputSegmentation_);

  std::vector<Dijkstra::Seed<dataType>> seeds{};
  std::vector<SimplexId> projections{};

  if(sources.empty()) {
    const int ret = this->projectSources(triangulation, seeds, projections);
    if(ret != 0) {
      return ret;
    }
  } else {
    seeds.resize(sources.size());
    for(size_t i = 0; i < sources.size(); ++i) {
      seeds[i] = {sources[i], dataType{0}, static_cast<SimplexId>(i)};
    }
  }
  // triangulation vertex associated to each source
  const auto &sourceVertices = sources.empty() ? projections : sources;

  Timer tm{};

  const int ret
    = Dijkstra::multiSourceShortestPath(seeds, triangulation, dist, seg);
  if(ret != 0) {
    return ret;
  }

#ifdef TTK_ENABLE_OPENMP
#pragma omp parallel for num_threads(threadNumber_)
#endif // TTK_ENABLE_OPENMP
  for(SimplexId i = 0; i < vertexNumber_; ++i) {
    origin[i] = seg[i] == -1 ? -1 : sourceVertices[seg[i]];
  }

  this->printMsg("Computed geodesic distances", 1.0, tm.getElapsedTime(), 1);

  return 0;
}
