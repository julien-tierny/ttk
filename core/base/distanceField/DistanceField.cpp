#include <DistanceField.h>
#include <RegularGridTriangulation.h>

ttk::DistanceField::DistanceField() {
  this->setDebugMsgPrefix("DistanceField");
}

bool ttk::DistanceField::isRegularGrid(
  const AbstractTriangulation &triangulation) {

  const auto *const facade
    = dynamic_cast<const Triangulation *>(&triangulation);
  if(facade != nullptr) {
    const auto type = facade->getType();
    return type != Triangulation::Type::EXPLICIT
           && type != Triangulation::Type::COMPACT;
  }
  return dynamic_cast<const RegularGridTriangulation *>(&triangulation)
         != nullptr;
}
