//
// Test AxisAlignedBox: emptiness, extension, containment, overlaps, face moves, and the bound of a rotated and
// translated box.
//
#include "KinKal/Geometry/AxisAlignedBox.hh"
#include "Math/RotationZ.h"
#include "Math/RotationX.h"
#include <iostream>
#include <cmath>
#include <stdexcept>

using KinKal::VEC3;
using KinKal::AxisAlignedBox;

namespace {
  int nfail = 0;
  void check(bool ok, const char* what) {
    if(!ok){ std::cout << "FAIL: " << what << std::endl; ++nfail; }
  }
  bool near(VEC3 const& a, VEC3 const& b, double tol = 1e-9) { return (a-b).R() < tol; }
}

int main() {
  // default box is empty, and an empty box contains nothing
  AxisAlignedBox box;
  check(box.empty(), "default box is empty");
  check(!box.isInside(VEC3(0.0,0.0,0.0)), "empty box contains no point");
  // extending by points
  box.extend(VEC3(1.0,-2.0,3.0));
  check(!box.empty(), "box with one point is not empty");
  check(near(box.low(),VEC3(1.0,-2.0,3.0)) && near(box.high(),VEC3(1.0,-2.0,3.0)), "box with one point has that point as both corners");
  box.extend(VEC3(-1.0,2.0,5.0));
  check(near(box.low(),VEC3(-1.0,-2.0,3.0)) && near(box.high(),VEC3(1.0,2.0,5.0)), "box spans two points");
  check(near(box.center(),VEC3(0.0,0.0,4.0)), "center");
  check(near(box.halfLengths(),VEC3(1.0,2.0,1.0)), "half lengths");
  check(box.halfLength(1) == 2.0 && box.low(2) == 3.0 && box.high(0) == 1.0, "access by axis");
  // containment includes the faces
  check(box.isInside(VEC3(0.0,0.0,4.0)), "center inside");
  check(box.isInside(VEC3(1.0,2.0,5.0)), "corner inside");
  check(!box.isInside(VEC3(0.0,0.0,5.1)), "point beyond the high z face outside");
  // extending by an empty box changes nothing, extending by a box takes the union
  AxisAlignedBox copy(box);
  copy.extend(AxisAlignedBox());
  check(near(copy.low(),box.low()) && near(copy.high(),box.high()), "extending by an empty box changes nothing");
  copy.extend(AxisAlignedBox(VEC3(0.0,0.0,0.0),VEC3(4.0,1.0,1.0)));
  check(near(copy.low(),VEC3(-1.0,-2.0,0.0)) && near(copy.high(),VEC3(4.0,2.0,5.0)), "union of two boxes");
  // overlaps use open intervals: touching faces do not overlap
  AxisAlignedBox a(VEC3(0.0,0.0,0.0),VEC3(1.0,1.0,1.0));
  AxisAlignedBox b(VEC3(0.5,0.5,0.5),VEC3(2.0,2.0,2.0));
  AxisAlignedBox c(VEC3(1.0,0.0,0.0),VEC3(2.0,1.0,1.0));
  AxisAlignedBox d(VEC3(0.0,0.0,3.0),VEC3(1.0,1.0,4.0));
  check(a.overlaps(b) && b.overlaps(a), "overlapping boxes");
  check(!a.overlaps(c) && !a.overlaps(c,0) && a.overlaps(c,1), "touching boxes do not overlap");
  check(!a.overlaps(d) && a.overlaps(d,0) && a.overlaps(d,1) && !a.overlaps(d,2), "overlap along some axes only");
  // moving faces; a box with low above high is empty
  AxisAlignedBox e(a);
  e.setLow(2,0.25); e.setHigh(0,0.5);
  check(near(e.low(),VEC3(0.0,0.0,0.25)) && near(e.high(),VEC3(0.5,1.0,1.0)), "face moves");
  e.setHigh(1,-1.0);
  check(e.empty(), "box with low above high is empty");
  // the bound of a box rotated by 90 degrees about z and translated is the rotated box itself
  AxisAlignedBox f(VEC3(-1.0,-2.0,-3.0),VEC3(1.0,2.0,3.0));
  auto g = f.transformed(ROOT::Math::Rotation3D(ROOT::Math::RotationZ(M_PI/2)),VEC3(10.0,0.0,0.0));
  check(near(g.low(),VEC3(8.0,-1.0,-3.0)) && near(g.high(),VEC3(12.0,1.0,3.0)), "bound of a box turned by 90 degrees");
  // a cube rotated by 45 degrees about x grows by sqrt(2) in y and z
  AxisAlignedBox h(VEC3(-1.0,-1.0,-1.0),VEC3(1.0,1.0,1.0));
  auto k = h.transformed(ROOT::Math::Rotation3D(ROOT::Math::RotationX(M_PI/4)),VEC3(0.0,0.0,0.0));
  check(near(k.low(),VEC3(-1.0,-std::sqrt(2.0),-std::sqrt(2.0))) && near(k.high(),VEC3(1.0,std::sqrt(2.0),std::sqrt(2.0))), "bound of a cube turned by 45 degrees");
  check(AxisAlignedBox().transformed(ROOT::Math::Rotation3D(),VEC3(1.0,1.0,1.0)).empty(), "bound of an empty box is empty");
  // invalid axis
  bool threw = false;
  try { a.halfLength(3); } catch(std::invalid_argument const&) { threw = true; }
  check(threw, "invalid axis throws");
  std::cout << box << std::endl << AxisAlignedBox() << std::endl;
  std::cout << (nfail == 0 ? "All AxisAlignedBox checks passed" : "AxisAlignedBox checks failed") << std::endl;
  return nfail == 0 ? 0 : 1;
}
