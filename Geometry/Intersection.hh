//
//  payload for intersection calculation
//  original author: David Brown (LBNL) 2023
//
#ifndef KinKal_Intersection_hh
#define KinKal_Intersection_hh
#include "KinKal/General/Vectors.hh"
#include "KinKal/General/TimeRange.hh"
#include "KinKal/Geometry/IntersectFlag.hh"
#include "KinKal/Geometry/Ray.hh"
#include <memory>
#include <ostream>

namespace KinKal {
  struct Intersection : public IntersectFlag {
    VEC3 pos_; // intersection position
    VEC3 norm_; // surface normal at intersection
    VEC3 pdir_; // particle direction at intersection
    double time_ = 0.0; // time at intersection (from particle)
    // local plane (tangent to the surface at the intersection) coordinate system; W = norm_
    VEC3 udir_; // local plane U direction
    VEC3 vdir_; // local plane V direction
    // projected spatial covariance of the trajectory at the intersection onto the local plane, in UV coordinates.
    // This is only computed on request (by calling fillPlaneCovariance), and is then filled for onsurface intersections (in bounds or not)
    // as long as the trajectory isn't parallel to the plane. hascov_ records if it was filled; otherwise it is 0.
    PMAT pcov_;
    // approximate (~1%) fraction of the 2D Gaussian described by pcov_ that lies within the surface boundaries.  For curved surfaces
    // the boundaries are projected onto the local plane along the surface normal.  Only meaningful if hascov_ is true
    double inbfrac_ = 0.0;
    Ray ray() const { return Ray(pdir_,pos_); } // linear particle trajectory at intersection
    friend std::ostream& operator << (std::ostream& ost, KinKal::Intersection const& inter);
  };
}
#endif
