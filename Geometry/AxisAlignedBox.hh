//
//  Box with faces normal to the coordinate axes, given by its low and high corners.
//  Used to describe material objects and to build envelopes of them.
//  Axis indices are 0 = x, 1 = y, 2 = z.
//
#ifndef KinKal_AxisAlignedBox_hh
#define KinKal_AxisAlignedBox_hh
#include "KinKal/General/Vectors.hh"
#include "KinKal/Geometry/Solid.hh"
#include "Math/Rotation3D.h"
#include <ostream>
namespace KinKal {
  class AxisAlignedBox : public Solid {
    public:
      virtual ~AxisAlignedBox() {}
      // default construction gives an empty box, which extend() fills
      AxisAlignedBox();
      // construct from the low and high corners; a box with low > high along any axis is empty
      AxisAlignedBox(VEC3 const& low, VEC3 const& high) : low_(low), high_(high) {}
      // Solid interface
      bool isInside(VEC3 const& point) const override;
      // box-specific interface
      bool empty() const;
      auto const& low() const { return low_; }
      auto const& high() const { return high_; }
      double low(int axis) const { return coordinate(low_,axis); }
      double high(int axis) const { return coordinate(high_,axis); }
      VEC3 center() const { return 0.5*(low_+high_); }
      VEC3 halfLengths() const { return 0.5*(high_-low_); }
      double halfLength(int axis) const { return 0.5*(high(axis)-low(axis)); }
      // move the low or high face along its axis
      void setLow(int axis, double value) { setCoordinate(low_,axis,value); }
      void setHigh(int axis, double value) { setCoordinate(high_,axis,value); }
      // grow the box to contain a point or another box; extending by an empty box changes nothing
      void extend(VEC3 const& point);
      void extend(AxisAlignedBox const& other);
      // true if the open intervals of the two boxes overlap along the given axis, or along all three axes
      bool overlaps(AxisAlignedBox const& other, int axis) const;
      bool overlaps(AxisAlignedBox const& other) const;
      // smallest axis-aligned box containing this box after it is rotated (about the origin) and then translated
      AxisAlignedBox transformed(ROOT::Math::Rotation3D const& rot, VEC3 const& translation) const;
      // coordinate access by axis index
      static double coordinate(VEC3 const& vec, int axis);
      static void setCoordinate(VEC3& vec, int axis, double value);
    private:
      VEC3 low_, high_; // low and high corners
  };
}
std::ostream& operator <<(std::ostream& ost, KinKal::AxisAlignedBox const& box);
#endif
