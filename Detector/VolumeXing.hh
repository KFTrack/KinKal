#ifndef KinKal_VolumeXing_hh
#define KinKal_VolumeXing_hh
//
//  Describe the material effects of a particle crossing a thick volume of passive material.  The matXings describe the path through the
//  volume, which ends at time() in the extrapolation direction.  The effect is integrated along the path and applied as full particle-state
//  noise when the trajectory is extrapolated through it; in a fit it acts as a thin crossing
//
#include "KinKal/Detector/ElementXing.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "KinKal/General/MomBasis.hh"
#include "KinKal/General/TimeDir.hh"
#include "KinKal/General/Vectors.hh"
#include <algorithm>
#include <cmath>

namespace KinKal {
  // Material effects of crossing a thick volume, integrated along the path in the extrapolation direction (see VolumeXing::integrateVolume).
  // The transverse terms are per projection, at the far end of the volume in the extrapolation direction.
  struct VolumeEffects {
    double dmom = 0.0; // momentum change going forwards in time (negative for energy loss)
    double mom = 0.0; // momentum at the far end
    double paramomvar = 0.0; // momentum variance along the direction from energy straggling, at the far end
    double angvar = 0.0; // scattering angle variance
    double posangcov = 0.0; // displacement-angle covariance, angle measured along the direction of extrapolation
    double posvar = 0.0; // displacement variance
    double range = -1.0; // path length from the near end where the particle stops going forwards in time; negative if it doesn't
    unsigned nstep = 0; // integration steps
  };

  template <class KTRAJ> class VolumeXing : public ElementXing<KTRAJ> {
    public:
      // Effects of the volume crossed from the near to the far end in direction tdir, starting from the reference momentum (integrateVolume).
      // The result is cached; it depends only on the direction, the reference momentum and mass, and the material path
      VolumeEffects volumeEffects(TimeDir tdir) const;
      // Integrate the volume path in midpoint steps, each losing at most volumeStepEnergyFrac of the kinetic energy at the step start, but at
      // least volumeStepRadFrac radiation lengths long, with at least volumeMinSteps steps per material component: the Bethe-Bloch mean energy
      // loss changes the momentum (lost going forwards in time, gained going backwards) and the Bohr variance gives the straggling.  The
      // scattering angle variance is evaluated over the full path, so its logarithmic term is that of the whole volume, at the momentum giving
      // the path-averaged 1/(beta p)^2, and is shared between the steps in proportion to their dl/(beta p)^2 to form the displacement moments
      // at the far end.  The integral covers the whole volume, so the LamellarMaterialScale (a correction for thin layers) doesn't apply
      VolumeEffects integrateVolume(TimeDir tdir) const;
      // momentum change going forwards in time and particle-state covariance increase at the far end of the volume, in global Cartesian basis
      void stateChange(TimeDir tdir, SVEC3& dmom, DMAT& dstatevar) const override;
      static constexpr double volumeStepEnergyFrac = 0.05; // maximum fraction of the kinetic energy lost in an integration step
      static constexpr double volumeStepRadFrac = 0.05; // minimum radiation fraction of an integration step
      static constexpr unsigned volumeMinSteps = 4; // minimum integration steps per material component
      static constexpr unsigned volumeMaxSteps = 1000; // maximum integration steps
    private:
      struct VolumeCache { bool valid_ = false; TimeDir tdir_ = TimeDir::forwards; double mom_ = 0.0; double mass_ = 0.0; double path_ = 0.0; VolumeEffects veff_; };
      mutable VolumeCache cache_;
      double materialPath() const;
  };

  template <class KTRAJ> double VolumeXing<KTRAJ>::materialPath() const {
    double path(0.0);
    for(auto const& mxing : this->matXings()) path += std::fabs(mxing.plen_);
    return path;
  }

  template <class KTRAJ> VolumeEffects VolumeXing<KTRAJ>::volumeEffects(TimeDir tdir) const {
    double const mom = this->referenceTrajectory().momentum();
    double const mass = this->referenceTrajectory().mass();
    double const path = materialPath();
    if(!cache_.valid_ || cache_.tdir_ != tdir || cache_.mom_ != mom || cache_.mass_ != mass || cache_.path_ != path){
      cache_.veff_ = integrateVolume(tdir);
      cache_.tdir_ = tdir;
      cache_.mom_ = mom;
      cache_.mass_ = mass;
      cache_.path_ = path;
      cache_.valid_ = true;
    }
    return cache_.veff_;
  }

  template <class KTRAJ> VolumeEffects VolumeXing<KTRAJ>::integrateVolume(TimeDir tdir) const {
    VolumeEffects veff;
    double const mass = this->referenceTrajectory().mass();
    double const mom0 = this->referenceTrajectory().momentum();
    double const sign = tdir == TimeDir::forwards ? 1.0 : -1.0; // energy is lost along the path going forwards in time, gained going backwards
    double energy = this->referenceTrajectory().energy();
    double mom = mom0;
    veff.mom = mom0;
    if(mom <= 0.0) return veff;
    double ltot(0.0), wsum(0.0), wlever(0.0), wlever2(0.0), dEvar(0.0);
    // steps run along the extrapolation direction: going backwards the material components are crossed in reverse order
    auto const& mxings = this->matXings();
    for(size_t ixing = 0; ixing < mxings.size(); ++ixing){
      auto const& mxing = mxings[tdir == TimeDir::forwards ? ixing : mxings.size()-1-ixing];
      double const plen = std::fabs(mxing.plen_);
      if(plen <= 0.0) continue;
      auto loss = [&](double p, double len){ return mxing.dmat_.ionizationEnergyLossBetheMean(p,len,mass) + mxing.dmat_.radiationEnergyLoss(p,len,mass); }; // negative
      double const radfrac = mxing.dmat_.radiationFraction(plen);
      double const dlmax = plen/volumeMinSteps;
      double const dlmin = radfrac > 0.0 ? std::min(volumeStepRadFrac*plen/radfrac,dlmax) : dlmax;
      double lcomp(0.0); // path covered in this component
      while(true){
        // the step loses at most volumeStepEnergyFrac of the kinetic energy at the current loss rate (both losses are linear in the path)
        double const dedx = -loss(mom,1.0);
        double dl = dedx > 0.0 ? std::clamp(volumeStepEnergyFrac*(energy-mass)/dedx,dlmin,dlmax) : dlmax;
        bool const last = veff.nstep+1 >= volumeMaxSteps || lcomp + dl >= plen*(1.0-1.0e-9);
        if(last) dl = plen - lcomp;
        // midpoint rule: the loss over the step is evaluated at the momentum half way through it
        double const emid = energy + 0.5*sign*loss(mom,dl);
        double const kmid = emid - mass;
        if(sign > 0.0 && kmid <= 0.0){
          // stops in the first half of the step
          veff.range = ltot + 0.5*dl*(energy-mass)/std::max(energy-emid,1.0e-12);
          mom = 0.0;
          break;
        }
        double const pmid = MatEnv::DetMaterial::particleMomentum(emid,mass);
        double const de = loss(pmid,dl);
        if(sign > 0.0 && energy + de <= mass){
          // stops in the second half of the step
          veff.range = ltot + dl*(energy-mass)/std::max(-de,1.0e-12);
          mom = 0.0;
          break;
        }
        double const beta = MatEnv::DetMaterial::particleBeta(pmid,mass);
        double const weight = dl/(beta*beta*pmid*pmid);
        double const smid = ltot + 0.5*dl; // path from the near end to the step middle
        wsum += weight;
        wlever += weight*smid;
        wlever2 += weight*(smid*smid + dl*dl/12.0);
        dEvar += mxing.dmat_.ionizationEnergyLossGaussVar(pmid,dl,mass) + mxing.dmat_.radiationEnergyLossVar(pmid,dl,mass);
        energy += sign*de;
        mom = MatEnv::DetMaterial::particleMomentum(energy,mass);
        ltot += dl;
        lcomp += dl;
        ++veff.nstep;
        if(last) break;
      }
      if(veff.range >= 0.0) break;
    }
    veff.mom = mom;
    veff.dmom = sign*(mom - mom0);
    if(veff.range >= 0.0 || wsum <= 0.0 || mom <= 0.0) return veff;
    // full-path scattering angle variance at the momentum whose 1/(beta p)^2 = (p^2+m^2)/p^4 is the path average
    double const invavg = wsum/ltot;
    double const peff = std::sqrt((1.0 + std::sqrt(1.0 + 4.0*invavg*mass*mass))/(2.0*invavg));
    for(auto const& mxing : mxings) veff.angvar += mxing.dmat_.scatterAngleVar(peff,std::fabs(mxing.plen_),mass);
    // lever arms to the far end: L - s
    double const fsum = 1.0/wsum;
    double const lever = ltot - wlever*fsum;
    double const lever2 = ltot*ltot - 2.0*ltot*wlever*fsum + wlever2*fsum;
    veff.posangcov = veff.angvar*lever;
    veff.posvar = veff.angvar*lever2;
    double const dpdE = energy/mom;
    veff.paramomvar = dEvar*dpdE*dpdE;
    return veff;
  }

  template <class KTRAJ> void VolumeXing<KTRAJ>::stateChange(TimeDir tdir, SVEC3& dmom, DMAT& dstatevar) const {
    auto const veff = volumeEffects(tdir);
    auto momdir = this->referenceTrajectory().direction(this->time());
    dmom = veff.dmom*SVEC3(momdir.X(),momdir.Y(),momdir.Z());
    dstatevar = DMAT();
    // the displacement from a scatter points along the change of the direction of motion, which is opposite the momentum change going backwards
    double const posmomcov = (tdir == TimeDir::forwards ? 1.0 : -1.0)*veff.posangcov*veff.mom;
    // add scale*(a b^T + b a^T)/2 for a != b, or scale*a a^T, to the symmetric covariance
    auto add = [&dstatevar](SVEC6 const& avec, SVEC6 const& bvec, double scale){
      for(size_t irow = 0; irow < NParams(); ++irow)
        for(size_t icol = 0; icol <= irow; ++icol)
          dstatevar(irow,icol) += 0.5*scale*(avec[irow]*bvec[icol] + bvec[irow]*avec[icol]);
    };
    SVEC6 momvec(0.0,0.0,0.0,momdir.X(),momdir.Y(),momdir.Z());
    add(momvec,momvec,veff.paramomvar);
    for(int idir = MomBasis::perpdir_; idir < MomBasis::ndir; ++idir){
      auto tvec = this->referenceTrajectory().direction(this->time(),static_cast<MomBasis::Direction>(idir));
      SVEC6 posvec(tvec.X(),tvec.Y(),tvec.Z(),0.0,0.0,0.0);
      SVEC6 tmomvec(0.0,0.0,0.0,tvec.X(),tvec.Y(),tvec.Z());
      add(posvec,posvec,veff.posvar);
      add(tmomvec,tmomvec,veff.angvar*veff.mom*veff.mom);
      add(posvec,tmomvec,2.0*posmomcov);
    }
  }

}
#endif
