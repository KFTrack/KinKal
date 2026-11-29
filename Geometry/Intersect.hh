//
//  Calculate the intersection point of a Trajectory with a surf
//  This must be specialized for every case (every pair of trajectory and surf)
//  original author: David Brown (LBNL) 2023
//
#ifndef KinKal_Intersect_hh
#define KinKal_Intersect_hh
#include "KinKal/Geometry/Intersection.hh"
#include "KinKal/Geometry/Cylinder.hh"
#include "KinKal/Geometry/Frustrum.hh"
#include "KinKal/Geometry/Plane.hh"
#include "KinKal/Trajectory/LoopHelix.hh"
#include "KinKal/Trajectory/CentralHelix.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include "KinKal/Trajectory/KinematicLine.hh"
#include "KinKal/General/TimeDir.hh"
#include "Math/VectorUtil.h"
#include <iostream>
#include <functional>
#include <algorithm>
namespace KinKal {
  //
  // fill the local plane (tangent to the surface at the intersection) UV system. This is cheap, and is done for every onsurface intersection
  //
  inline void fillPlaneFrame(Surface const& surf, Intersection& inter) {
    auto plane = surf.tangentPlane(inter.pos_);
    inter.udir_ = plane.uDirection();
    inter.vdir_ = plane.vDirection();
  }
  //
  // Is the point at local plane coordinates (u,v) of an intersection within the surface boundaries?  The point is projected onto the
  // surface along the normal at the intersection; points that don't project onto the surface are out of bounds.
  //
  inline bool planePointInBounds(Surface const& surf, Intersection const& inter, double u, double v, double tol) {
    VEC3 ppos = inter.pos_ + u*inter.udir_ + v*inter.vdir_;
    double dist(0.0);
    auto sinter = surf.intersect(Ray(inter.norm_,ppos),dist,false,tol); // closest projection in either direction
    return sinter.onsurface_ && sinter.inbounds_;
  }
  //
  // Fraction of the 2D Gaussian with covariance pcov_ centered on the intersection that lies within the surface boundaries.
  // The integral is done in whitened coordinates (where the Gaussian is circular) as an angular integral over rays from the center.
  // Along each ray the boundary crossings are found by stepping (in units of sigma) out to rmax and refining by bisection; the Gaussian
  // mass in each inside segment [r1,r2] is exp(-r1^2/2)-exp(-r2^2/2).  A ray that is inside at rmax is taken to be inside to infinity.
  // The angular integral uses the trapezoid rule on nsector equal sectors.  Sectors whose end rays differ by more than angtol (ie that
  // contain a boundary corner, or where a boundary passes close to the center) are bisected, up to maxdepth times.
  // This handles any number of edges (corners, holes) generically.  Boundary features narrower than rstep sigma, or angular features
  // narrower than a sector (2pi/nsector) that don't change the end rays, can be missed.
  //
  inline double boundsFraction(Surface const& surf, Intersection const& inter, double tol,
      unsigned nsector=32, unsigned maxdepth=4, double angtol=0.02, double rmax=5.0, double rstep=0.25, double rtol=1.0e-3) {
    auto const& cov = inter.pcov_;
    // Cholesky decomposition cov = L L^T
    double l00 = cov(0,0) > 0.0 ? sqrt(cov(0,0)) : 0.0;
    double l10 = l00 > 0.0 ? cov(0,1)/l00 : 0.0;
    double l11sq = cov(1,1) - l10*l10;
    // degenerate covariance: the answer is the bounds state of the center
    if(l00 <= 0.0 || l11sq <= 0.0) return inter.inbounds_ ? 1.0 : 0.0;
    double l11 = sqrt(l11sq);
    auto mass = [](double r) { return exp(-0.5*r*r); }; // Gaussian mass outside whitened radius r
    bool cinside = planePointInBounds(surf,inter,0.0,0.0,tol);
    // Gaussian mass inside the boundaries along the ray at whitened angle phi, normalized to 1 for a fully-inside ray
    auto rayfrac = [&](double phi) {
      double du = l00*cos(phi); // ray direction in UV for unit whitened radius
      double dv = l10*cos(phi) + l11*sin(phi);
      auto inb = [&](double r) { return planePointInBounds(surf,inter,r*du,r*dv,tol); };
      bool inside = cinside;
      double rin = 0.0; // start of the current inside segment
      double r0 = 0.0;
      double retval(0.0);
      while(r0 < rmax){
        double r1 = std::min(r0 + rstep,rmax);
        bool in1 = inb(r1);
        if(in1 != inside){
          // bisect to find the crossing
          double ra(r0), rb(r1);
          while(rb - ra > rtol){
            double rm = 0.5*(ra+rb);
            if(inb(rm) == inside) ra = rm; else rb = rm;
          }
          double rc = 0.5*(ra+rb);
          if(inside) retval += mass(rin) - mass(rc); // leaving
          else rin = rc; // entering
          inside = in1;
        }
        r0 = r1;
      }
      if(inside) retval += mass(rin); // inside to infinity
      return retval;
    };
    // adaptive trapezoid integration over a sector, given the ray fractions at its ends
    std::function<double(double,double,double,double,unsigned)> sector = [&](double phi0, double phi1, double f0, double f1, unsigned depth) {
      if(depth < maxdepth && fabs(f0-f1) > angtol){
        double phim = 0.5*(phi0+phi1);
        double fm = rayfrac(phim);
        return sector(phi0,phim,f0,fm,depth+1) + sector(phim,phi1,fm,f1,depth+1);
      }
      return 0.5*(f0+f1)*(phi1-phi0);
    };
    double frac(0.0);
    double dsec = 2.0*M_PI/nsector;
    double f0 = rayfrac(0.0);
    double fprev = f0;
    for(unsigned isec=0; isec < nsector; ++isec){
      double phi0 = isec*dsec;
      double fnext = isec+1 < nsector ? rayfrac(phi0+dsec) : f0; // periodic
      frac += sector(phi0,phi0+dsec,fprev,fnext,0);
      fprev = fnext;
    }
    return std::clamp(frac/(2.0*M_PI),0.0,1.0);
  }
  //
  // fill the projection of the trajectory spatial covariance onto the local plane of an onsurface intersection.
  // The projection (see KTRAJ::planeCovariance) is along the trajectory direction, so it describes the covariance of where the trajectory crosses the plane.
  // If the trajectory is (nearly) parallel to the plane (|cos| of the angle between the trajectory direction and the plane normal below dirtol)
  // the projection is singular: the covariance is left 0 and hascov_ false.
  // This is optional as the projection is relatively expensive; intersect never calls it: callers that need it call it on the final intersection.
  // Only the position, time, and onsurface_ (and inbounds_, used if the covariance is degenerate) of the intersection are used as input:
  // the local frame (norm_, udir_, vdir_) is (re)filled here from the surface tangent plane at the intersection position, so this can
  // also be called on intersections constructed outside of the intersect functions.
  //
  template <class KTRAJ> void fillPlaneCovariance(KTRAJ const& ktraj, Surface const& surf, Intersection& inter, double tol, double dirtol=1.0e-10) {
    inter.pcov_ = PMAT();
    inter.hascov_ = false;
    inter.inbfrac_ = 0.0;
    if(!inter.onsurface_) return;
    auto tplane = surf.tangentPlane(inter.pos_);
    inter.norm_ = tplane.normal();
    inter.udir_ = tplane.uDirection();
    inter.vdir_ = tplane.vDirection();
    // the projection is singular if the trajectory lies in the plane
    if(fabs(inter.norm_.Dot(ktraj.direction(inter.time_))) < dirtol) return;
    Plane plane(inter.norm_,inter.udir_,inter.pos_);
    inter.pcov_ = ktraj.planeCovariance(inter.time_,plane,dirtol);
    inter.hascov_ = true;
    inter.inbfrac_ = boundsFraction(surf,inter,tol);
  }
  // the same, projecting the position covariance of a particle state estimate at the intersection time (ie one transported separately
  // from the trajectory, see ParticleStateEstimate::transport).  The projection is along the state momentum direction
  inline void fillPlaneCovariance(ParticleStateEstimate const& pse, Surface const& surf, Intersection& inter, double tol, double dirtol=1.0e-10) {
    inter.pcov_ = PMAT();
    inter.hascov_ = false;
    inter.inbfrac_ = 0.0;
    if(!inter.onsurface_) return;
    auto tplane = surf.tangentPlane(inter.pos_);
    inter.norm_ = tplane.normal();
    inter.udir_ = tplane.uDirection();
    inter.vdir_ = tplane.vDirection();
    if(fabs(inter.norm_.Dot(pse.momentum3().Unit())) < dirtol) return;
    inter.pcov_ = pse.planeCovariance(inter.norm_,inter.udir_,inter.vdir_,dirtol);
    inter.hascov_ = true;
    inter.inbfrac_ = boundsFraction(surf,inter,tol);
  }
  //
  // generic intersection implementation based on stepping across the surface within a given range in the given time direction.
  // This and the other internal implementations below don't project the covariance; that is done by the intersect functions on request
  //
  template <class KTRAJ, class SURF> Intersection stepIntersect( KTRAJ const& ktraj, SURF const& surf, TimeRange trange, double tol,TimeDir tdir = TimeDir::forwards) {
    Intersection retval;
    double ttest = tdir == TimeDir::forwards ? trange.begin() : trange.end();
    auto pos = ktraj.position3(ttest);
    double rbend = ktraj.bendRadius();
    double tstep = trange.range();
    double speed = ktraj.speed();
    // if there's curvature, take smaller steps
    if(rbend > 0.0){
      double tlenmax = 2.0*sqrt(2.0*rbend*tol); // maximum transverse length keeping the sagitta within tolerance
      double tspeed = ktraj.transverseSpeed();
      tstep = std::min(tstep,(tlenmax+tol)/tspeed);  // trajectory range defines maximum step
    }
    // sign!
    tstep *= timeDirSign(tdir);
    bool startinside = surf.isInside(pos);
    bool stepinside;
    // step until we cross the surface or the time is out of range
    do {
      ttest += tstep;
      pos = ktraj.position3(ttest);
      stepinside = surf.isInside(pos);
    } while (startinside == stepinside && trange.inRange(ttest));
    if(startinside != stepinside){
      // we crossed the surface in the last step: refine inside that step with a safeguarded linear (Newton) search.
      // The bracket [tstart, tcross] keeps one end on each side of the surface, so the search cannot leave it
      double tstart = ttest - tstep; // on the starting side
      double tcross = ttest; // on the other side
      ttest = tstart;
      double dtprev = std::numeric_limits<double>::max(); // size of the previous step
      static const unsigned maxiter(100); // bisection alone converges in far fewer iterations
      bool converged(false);
      for(unsigned niter=0; niter < maxiter; ++niter){
        pos = ktraj.position3(ttest);
        // shrink the bracket using the side of the current point
        if(niter > 0){
          if(surf.isInside(pos) == startinside)
            tstart = ttest;
          else
            tcross = ttest;
        }
        Ray ray(ktraj.direction(ttest),pos);
        double dist(0.0);
        auto rayinter = surf.intersect(ray,dist,false,tol);
        double tnext = ttest + dist/speed;
        // accept the linear step if it lands inside the bracket and at least halves the previous step
        TimeRange bracket(tstart,tcross,false); // unordered: tcross is before tstart when stepping backwards
        // closed test: once a step has converged the next one is null, landing exactly on the bracket end it starts from,
        // which TimeRange::inRange excludes
        bool inbracket = tnext >= bracket.begin() && tnext <= bracket.end();
        bool linear = rayinter.onsurface_ && inbracket && fabs(tnext-ttest) < 0.5*dtprev;
        if(linear){
          if(fabs(dist) < tol){
            ttest = tnext;
            converged = true;
            break;
          }
        } else {
          // otherwise bisect, and stop once the bracket is within tolerance
          tnext = bracket.mid();
          if(bracket.range()*speed < tol){
            ttest = tnext;
            converged = true;
            break;
          }
        }
        dtprev = fabs(tnext-ttest);
        ttest = tnext;
      }
      if(converged){
        retval.onsurface_ = true;
        retval.time_ = ttest;
        retval.pos_ = ktraj.position3(retval.time_);
        retval.pdir_ = ktraj.direction(retval.time_);
        retval.inbounds_ = surf.inBounds(retval.pos_,tol);
        retval.norm_ = surf.normal(retval.pos_);
        fillPlaneFrame(surf,retval);
      }
    }
    // check the final time to be in range
    retval.inrange_ = trange.inRange(retval.time_);
    return retval;
  }
  //
  // specializations for different trajectory and surface types
  // Helix and cylinder.  This must be explicit to differentiate from the line intersection below.
  // All the work is done in common with CentralHelix and LoopHelix
  //  The actual implementation is generic for any helix
  //
  //  First, a test if the circles can intersect at the specified time

  template < class HELIX> bool canIntersect( HELIX const& helix, KinKal::Cylinder const& cyl, TimeRange const& trange, double tol) {
    auto hbeg = helix.center(trange.begin());
    auto hend = helix.center(trange.end());
    // if the circles are fully contained one in the other no intersection is possible
    // The helix center moves linearly in time along bnom, so its distance from the cylinder axis is convex in time
    // and is largest at one end of the range.  A crossing requires the circles to not be nested at some time, so
    // it is enough to test the larger end separation.
    double dbeg = ROOT::Math::VectorUtil::Perp(hbeg - cyl.center(),cyl.axis());
    double dend = ROOT::Math::VectorUtil::Perp(hend - cyl.center(),cyl.axis());
    // If bnom is tilted from the cylinder axis, the helix circle projects onto an ellipse whose minor axis is shorter by cos(tilt),
    // so it can reach that much closer to the cylinder axis
    double cost = fabs(helix.bnom().Unit().Dot(cyl.axis()));
    double rbend = helix.bendRadius();
    double drad = cyl.radius() > rbend ? cyl.radius() - rbend : rbend*cost - cyl.radius();
    return std::max(dbeg,dend) > drad - tol;
  }

  template < class HELIX> bool canIntersect( HELIX const& helix, KinKal::Frustrum const& fru, TimeRange const& trange, double tol) {
    auto hbeg = helix.center(trange.begin());
    auto hend = helix.center(trange.end());
    // if the circles are fully contained one in the other no intersection is possible
    // As for the cylinder, the helix center distance from the axis is convex in time. While the sign of (cone radius - bend radius)
    // is unchanged the nesting cut is linear in time, so the separation beyond the cut is largest at one end of the range.
    double dbeg = ROOT::Math::VectorUtil::Perp(hbeg - fru.center(),fru.axis());
    double dend = ROOT::Math::VectorUtil::Perp(hend - fru.center(),fru.axis());
    double rbend = helix.bendRadius();
    double rfbeg = fru.radius(hbeg);
    double rfend = fru.radius(hend);
    if((rfbeg-rbend)*(rfend-rbend) < 0.0) return true;
    // If bnom is tilted from the axis the helix circle projects onto an ellipse with minor axis rbend*cos(tilt), and it spans
    // +-rbend*sin(tilt) along the axis, over which the cone radius changes by that times the cone slope
    double cost = fabs(helix.bnom().Unit().Dot(fru.axis()));
    double sint = sqrt(std::max(1.0-cost*cost,0.0));
    double slack = rbend*sint*fabs(fru.highRadius()-fru.lowRadius())/(2.0*fru.halfLength());
    auto drad = [rbend,cost](double rf) { return rf > rbend ? rf - rbend : rbend*cost - rf; };
    return std::max(dbeg - drad(rfbeg), dend - drad(rfend)) > -tol - slack;
  }

  //
  // Helix and a bounded surface of revolution (cylinder or frustrum) whose axis is roughly co-linear with the helix axis.
  // The search is first restricted to the time range where the helix is within the surface axial bounds, using the end disk crossings.
  // If no in-bounds crossing is found there and oob is true, the first crossing over the full range is returned, flagged as out-of-bounds.
  // If oob is false (default), the result of the restricted search is returned, so an out-of-bounds crossing outside the axial range is never reported.
  //
  template <class HELIX, class SURF> Intersection hbIntersect( HELIX const& helix, SURF const& surf, TimeRange trange ,double tol,TimeDir tdir, bool oob) {
    Intersection retval;
    // canIntersect is monotonic in the range: if it fails for the full range it fails for any sub-range
    if(!canIntersect(helix,surf,trange,tol)) return retval;
    auto binb = surf.inBounds(helix.position3(trange.begin()),tol);
    auto einb = surf.inBounds(helix.position3(trange.end()),tol);
    // both ends in bounds: use the full range
    if(binb && einb) return stepIntersect(helix,surf,trange,tol,tdir);
    // create a list of times to select the most restrictive range
    std::vector<double>times;
    if(binb)times.push_back(trange.begin());
    if(einb)times.push_back(trange.end());
    // find the intersections with the front and back disks.  Use those to refine the range
    // note we don't know the orientation of the trajectory WRT the axis so we have to try both
    auto frontinter = hpIntersect(helix,surf.frontDisk(),trange,tol,tdir);
    auto backinter = hpIntersect(helix,surf.backDisk(),trange,tol,tdir);
    // a failed disk search leaves time_ at 0, so require the disk intersection be on the surface
    if(frontinter.onsurface_ && trange.inRange(frontinter.time_))times.push_back(frontinter.time_);
    if(backinter.onsurface_ && trange.inRange(backinter.time_))times.push_back(backinter.time_);
    if(times.size() >=2){
      TimeRange srange(*std::min_element(times.begin(),times.end()),*std::max_element(times.begin(),times.end()));
      // intersection is possible: step within the restricted range
      if(canIntersect(helix,surf,srange,tol)){
        retval = stepIntersect(helix,surf,srange,tol,tdir);
        if(retval.onsurface_) retval.inrange_ = trange.inRange(retval.time_); // report against the caller's range, not the restricted one
        if(retval.onsurface_ && retval.inbounds_) return retval;
      }
    }
    // no in-bounds crossing: if requested, return the first crossing in the full range, which will be out-of-bounds (or none)
    if(oob) return stepIntersect(helix,surf,trange,tol,tdir);
    return retval;
  }
  //
  // Helix and cylinder
  //
  template < class HELIX> Intersection hcIntersect( HELIX const& helix, KinKal::Cylinder const& cyl, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    double rbend = fabs(helix.bendRadius());
    double ddot = fabs(helix.bnom().Unit().Dot(cyl.axis()));
    // the helix and cylinder are roughly co-linear, and the helix loops within this range
    if(rbend < trange.range()*helix.transverseSpeed() && ddot > 0.9)
      return hbIntersect(helix,cyl,trange,tol,tdir,oob);
    // intermediate case: use step intersection
    return stepIntersect(helix,cyl,trange,tol,tdir);
  }
  //
  // Helix and planar surfaces
  //
  template <class HELIX> Intersection hpIntersect( HELIX const& helix, KinKal::Plane const& plane, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards) {
    Intersection retval;
    // test if the range is lnger than the radius. If so, make an axial approximation
    double rbend = fabs(helix.bendRadius());
    if(rbend > trange.range()*helix.transverseSpeed()){
      retval = stepIntersect(helix,plane,trange,tol,tdir);
    } else {
      // the trajectory curves macroscopically over this range: see if the axis is normal
      double tstart = tdir == TimeDir::forwards ? trange.begin() : trange.end();
      auto ray = helix.axis(tstart);
      auto velo = helix.velocity(tstart);
      if(tdir == TimeDir::backwards) ray.reverse(); // reverse if going backwards in time
      double vax = velo.Dot(ray.direction()); // speed along axis
      // test for the helix being circular or tangent to the plane
      double ddot = fabs(ray.direction().Dot(plane.normal()));
      double zrange = fabs(vax*trange.range());
      if(zrange > tol && ddot > tol/zrange ){
        // Find where the helix axis crosses the plane, to reduce the range. All plane crossings of the helix lie within
        // R*tan(theta) of this point along the axis. The ray crossing can be behind the start even when the trajectory crosses the
        // plane after it, so accept either direction
        double dist(0.0);
        auto pinter = plane.intersect(ray,dist,false,tol);
        if(pinter.onsurface_){
          // translate the ray intersection distance to a time
          double tmid = tstart + dist/vax;
          // bound the range of intersections by the extrema of the cylinder-plane intersection
          double tantheta = sqrt(std::max(1.0 -ddot*ddot,0.0))/ddot;
          // distance along axis to the surface to bound the reduced range; add tolerance
          double dd = tol+rbend*tantheta;
          // intersection should be bounded by the
          auto dt = fabs(dd/vax);
          TimeRange srange(tmid-dt,tmid+dt);
          // if this range overlaps with the original, compute the intersection
          if(srange.restrict(trange)){
            // step to the intersection in the restricted range.  Use a separate intersection object as the
            // range is different
            retval = stepIntersect(helix,plane,srange,tol,tdir);
            if(retval.onsurface_) retval.inrange_ = trange.inRange(retval.time_); // report against the caller's range, not the restricted one
          }
        }
      } else {
        // simply step to intersection
        retval = stepIntersect(helix,plane,trange,tol,tdir);
      }
    }
    return retval;
  }
  //
  //  Helix and frustrum
  //
  template < class HELIX> Intersection hfIntersect( HELIX const& helix, KinKal::Frustrum const& fru, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    double ddot = fabs(helix.bnom().Unit().Dot(fru.axis()));
    // the helix and frustrum are roughly co-linear.  I need a more physical co-linear test TODO
    // For the mostly orthogonal case (ddot < 0.1), POCA of the helix axis to the frustrum axis could provide an initial estimate TODO
    if (ddot > 0.9) return hbIntersect(helix,fru,trange,tol,tdir,oob);
    // intermediate case: use step intersection
    return stepIntersect(helix,fru,trange,tol,tdir);
  }
  //
  // Tie intersect to the explicit helix implementations.
  // The projected spatial covariance is not filled: call fillPlaneCovariance on the result if it is needed.
  // If oob is true, a cylinder or frustrum search that finds no in-bounds crossing returns the first out-of-bounds crossing (see hbIntersect).
  // Plane and KinematicLine intersections return the first crossing regardless of bounds, so oob has no effect on them.
  //
  Intersection intersect( LoopHelix const& lhelix, KinKal::Cylinder const& cyl, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    auto retval = hcIntersect(lhelix,cyl,trange,tol,tdir,oob);
    return retval;
  }
  Intersection intersect( CentralHelix const& chelix, KinKal::Cylinder const& cyl, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    auto retval = hcIntersect(chelix,cyl,trange,tol,tdir,oob);
    return retval;
  }
  Intersection intersect( LoopHelix const& lhelix, KinKal::Plane const& plane, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool /*oob*/=false) {
    auto retval = hpIntersect(lhelix,plane,trange,tol,tdir);
    return retval;
  }
  Intersection intersect( CentralHelix const& chelix, KinKal::Plane const& plane, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool /*oob*/=false) {
    auto retval = hpIntersect(chelix,plane,trange,tol,tdir);
    return retval;
  }
  Intersection intersect( LoopHelix const& lhelix, KinKal::Frustrum const& fru, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    auto retval = hfIntersect(lhelix,fru,trange,tol,tdir,oob);
    return retval;
  }
  Intersection intersect( CentralHelix const& chelix, KinKal::Frustrum const& fru, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    auto retval = hfIntersect(chelix,fru,trange,tol,tdir,oob);
    return retval;
  }
  //
  // Line trajectory with generic surfaces; no specialization needed since all surfaces provide a ray intersection implementation
  //
  Intersection intersect(KinKal::KinematicLine const& kkline, KinKal::Surface const& surf, TimeRange trange,double tol,TimeDir tdir = TimeDir::forwards, bool /*oob*/=false) {
    Intersection retval;
    auto tstart = tdir == TimeDir::forwards ? trange.begin() : trange.end();
    auto pos = kkline.position3(tstart);
    auto dir = kkline.direction(tstart)*timeDirSign(tdir);
    Ray ray(dir,pos);
    double dist;
    auto rayinter = surf.intersect(ray,dist,true,tol);
    if(rayinter.onsurface_){
      retval.onsurface_ = rayinter.onsurface_;
      retval.inbounds_ = rayinter.inbounds_;
      retval.pos_ = ray.position(dist);
      retval.norm_ = surf.normal(retval.pos_);
      retval.time_ = tstart + dist*timeDirSign(tdir)/kkline.speed(tstart);
      retval.pdir_ = kkline.direction(retval.time_);
      fillPlaneFrame(surf,retval);
    }
    // check the final time to be in range;
    retval.inrange_ = trange.inRange(retval.time_);
    return retval;
  }
  // generic surface intersection cast down till we find something that works.  This will only be used for helices, as KinematicLine
  // is already complete
  template <class KTRAJ> Intersection hsIntersect(KTRAJ const& ktraj, Surface const& surf,TimeRange trange, double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    // use pointers to cast to avoid avoid a throw
    const Surface* surfp = &surf;
    // go through the possibilities: I don't know of anything more elegant
    auto plane = dynamic_cast<const Plane*>(surfp);
    if(plane)return intersect(ktraj,*plane,trange,tol,tdir,oob);
    auto cyl = dynamic_cast<const Cylinder*>(surfp);
    if(cyl)return intersect(ktraj,*cyl,trange,tol,tdir,oob);
    auto fru = dynamic_cast<const Frustrum*>(surfp);
    if(fru)return intersect(ktraj,*fru,trange,tol,tdir,oob);
    // unknown surface subclass; return failure
    return Intersection();
  }
  // now provide the explicit generic interface
  Intersection intersect( LoopHelix const& ploophelix, KinKal::Surface const& surf, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    return hsIntersect(ploophelix,surf,trange,tol,tdir,oob);
  }
  Intersection intersect( CentralHelix const& pcentralhelix, KinKal::Surface const& surf, TimeRange trange ,double tol,TimeDir tdir = TimeDir::forwards, bool oob=false) {
    return hsIntersect(pcentralhelix,surf,trange,tol,tdir,oob);
  }

}

#endif
