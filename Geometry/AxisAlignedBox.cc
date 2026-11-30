#include "KinKal/Geometry/AxisAlignedBox.hh"
#include <algorithm>
#include <limits>
#include <stdexcept>
namespace KinKal {
  AxisAlignedBox::AxisAlignedBox() :
    low_(std::numeric_limits<double>::max(),std::numeric_limits<double>::max(),std::numeric_limits<double>::max()),
    high_(std::numeric_limits<double>::lowest(),std::numeric_limits<double>::lowest(),std::numeric_limits<double>::lowest()) {}

  bool AxisAlignedBox::empty() const {
    return low_.X() > high_.X() || low_.Y() > high_.Y() || low_.Z() > high_.Z();
  }

  bool AxisAlignedBox::isInside(VEC3 const& point) const {
    for(int axis = 0; axis < 3; ++axis){
      double const coord = coordinate(point,axis);
      if(coord < low(axis) || coord > high(axis)) return false;
    }
    return true;
  }

  void AxisAlignedBox::extend(VEC3 const& point) {
    low_.SetXYZ(std::min(low_.X(),point.X()),std::min(low_.Y(),point.Y()),std::min(low_.Z(),point.Z()));
    high_.SetXYZ(std::max(high_.X(),point.X()),std::max(high_.Y(),point.Y()),std::max(high_.Z(),point.Z()));
  }

  void AxisAlignedBox::extend(AxisAlignedBox const& other) {
    if(other.empty()) return;
    extend(other.low());
    extend(other.high());
  }

  bool AxisAlignedBox::overlaps(AxisAlignedBox const& other, int axis) const {
    return low(axis) < other.high(axis) && other.low(axis) < high(axis);
  }

  bool AxisAlignedBox::overlaps(AxisAlignedBox const& other) const {
    return overlaps(other,0) && overlaps(other,1) && overlaps(other,2);
  }

  AxisAlignedBox AxisAlignedBox::transformed(ROOT::Math::Rotation3D const& rot, VEC3 const& translation) const {
    AxisAlignedBox box;
    if(empty()) return box;
    for(int icorner = 0; icorner < 8; ++icorner){
      VEC3 const corner((icorner&1) ? high_.X() : low_.X(), (icorner&2) ? high_.Y() : low_.Y(), (icorner&4) ? high_.Z() : low_.Z());
      box.extend(translation + rot*corner);
    }
    return box;
  }

  double AxisAlignedBox::coordinate(VEC3 const& vec, int axis) {
    switch(axis) {
      case 0: return vec.X();
      case 1: return vec.Y();
      case 2: return vec.Z();
      default: throw std::invalid_argument("Invalid AxisAlignedBox axis");
    }
  }

  void AxisAlignedBox::setCoordinate(VEC3& vec, int axis, double value) {
    switch(axis) {
      case 0: vec.SetX(value); break;
      case 1: vec.SetY(value); break;
      case 2: vec.SetZ(value); break;
      default: throw std::invalid_argument("Invalid AxisAlignedBox axis");
    }
  }
}

std::ostream& operator <<(std::ostream& ost, KinKal::AxisAlignedBox const& box) {
  if(box.empty())
    ost << "Empty AxisAlignedBox";
  else
    ost << "AxisAlignedBox low " << box.low() << " high " << box.high();
  return ost;
}
