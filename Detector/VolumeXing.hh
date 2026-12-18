#ifndef KinKal_VolumeXing_hh
#define KinKal_VolumeXing_hh
//
//  Describe the material effects of a particle crossing a thick volume of passive material.  The matXings describe the path through the
//  volume, which ends at time() in the extrapolation direction.  The effect is integrated along the path and applied as full particle-state
//  noise when the trajectory is extrapolated through it; in a fit it acts as a thin crossing
//
#include "KinKal/Detector/ElementXing.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "KinKal/MatEnv/MaterialSum.hh"
#include "KinKal/General/MomBasis.hh"
#include "KinKal/General/TimeDir.hh"
#include "KinKal/General/Vectors.hh"
#include <algorithm>
#include <cmath>
#include <utility>
#include <vector>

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
      // The result is cached; it depends only on the direction, the reference momentum and mass, and the materials and their path lengths
      VolumeEffects volumeEffects(TimeDir tdir) const;
      // Integrate the volume path in midpoint steps, each losing at most volumeStepEnergyFrac of the kinetic energy at the step start, but at
      // least volumeStepRadFrac radiation lengths long, with at least volumeMinSteps steps per material component.  The Bethe-Bloch mean energy
      // loss changes the momentum (lost going forwards in time, gained going backwards); the particle stops when its beta*gamma falls to
      // volumeStopBetaGamma.  The Bohr straggling variance of each step is added to that carried from earlier steps, which is scaled by the
      // squared ratio of the loss rates after and before the step (a fluctuation keeps its residual range).  That scaling grows without bound
      // near the end of the range, so it stops once the momentum spread reaches volumeStragglingMaxFrac of the momentum: particles slowed
      // further stop in the volume, and the spread of those that get out stays near that value.  The scattering is the Lynch-Dahl
      // Gaussian variance of the whole path, from the mixture rule over the steps (MatEnv::MaterialSum), and the steps' characteristic angles
      // chi_c^2 weight the displacement moments at the far end.  The integral covers the whole volume, so the LamellarMaterialScale (a
      // correction for thin layers) doesn't apply
      VolumeEffects integrateVolume(TimeDir tdir) const;
      // momentum change going forwards in time and particle-state covariance increase at the far end of the volume, in global Cartesian basis.
      // A particle that stops in the volume (volumeEffects range >= 0) has no state there: callers must check the range before extrapolating
      void stateChange(TimeDir tdir, SVEC3& dmom, DMAT& dstatevar) const override;
      static constexpr double volumeStepEnergyFrac = 0.05; // maximum fraction of the kinetic energy lost in an integration step
      static constexpr double volumeStepRadFrac = 0.05; // minimum radiation fraction of an integration step
      static constexpr unsigned volumeMinSteps = 4; // minimum integration steps per material component
      static constexpr unsigned volumeMaxSteps = 1000; // maximum integration steps
      static constexpr double volumeStopBetaGamma = 0.05; // beta*gamma at which the particle is taken to stop; the Bethe-Bloch mean turns into a gain below beta*gamma ~0.04 in tungsten
      static constexpr double volumeStragglingMaxFrac = 0.25; // momentum spread, as a fraction of the momentum, beyond which the carried straggling is not amplified
    private:
      using MatPath = std::pair<MatEnv::DetMaterial const*,double>;
      struct VolumeCache { bool valid_ = false; TimeDir tdir_ = TimeDir::forwards; double mom_ = 0.0; double mass_ = 0.0; std::vector<MatPath> mats_; VolumeEffects veff_; };
      mutable VolumeCache cache_;
  };

  template <class KTRAJ> VolumeEffects VolumeXing<KTRAJ>::volumeEffects(TimeDir tdir) const {
    double const mom = this->referenceTrajectory().momentum();
    double const mass = this->referenceTrajectory().mass();
    auto const& mxings = this->matXings();
    bool same = cache_.valid_ && cache_.tdir_ == tdir && cache_.mom_ == mom && cache_.mass_ == mass && cache_.mats_.size() == mxings.size();
    for(size_t ixing = 0; same && ixing < mxings.size(); ++ixing)
      same = cache_.mats_[ixing].first == &mxings[ixing].dmat_ && cache_.mats_[ixing].second == mxings[ixing].plen_;
    if(!same){
      cache_.veff_ = integrateVolume(tdir);
      cache_.tdir_ = tdir;
      cache_.mom_ = mom;
      cache_.mass_ = mass;
      cache_.mats_.clear();
      for(auto const& mxing : mxings) cache_.mats_.emplace_back(&mxing.dmat_,mxing.plen_);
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
    double const kstop = mass*(std::sqrt(1.0 + volumeStopBetaGamma*volumeStopBetaGamma) - 1.0); // kinetic energy at which the particle stops
    double ltot(0.0), wsum(0.0), wlever(0.0), wlever2(0.0), dEvar(0.0);
    MatEnv::MaterialSum scatsum; // Lynch-Dahl mixture of the steps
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
        double const kin = energy - mass;
        if(sign > 0.0 && kin <= kstop){
          // stopped at the end of the previous step
          veff.range = ltot;
          mom = 0.0;
          break;
        }
        // the step loses at most volumeStepEnergyFrac of the kinetic energy at the current loss rate (both losses are linear in the path)
        double const dedx = -loss(mom,1.0);
        double dl = dedx > 0.0 ? std::clamp(volumeStepEnergyFrac*kin/dedx,dlmin,dlmax) : dlmax;
        bool const last = veff.nstep+1 >= volumeMaxSteps || lcomp + dl >= plen*(1.0-1.0e-9);
        if(last) dl = plen - lcomp;
        // midpoint rule: the loss over the step is evaluated at the momentum half way through it
        double const emid = energy + 0.5*sign*loss(mom,dl);
        double const kmid = emid - mass;
        if(sign > 0.0 && kmid <= kstop){
          // stops in the first half of the step
          veff.range = ltot + 0.5*dl*kin/std::max(energy-emid,1.0e-12);
          mom = 0.0;
          break;
        }
        double const pmid = MatEnv::DetMaterial::particleMomentum(emid,mass);
        double const de = loss(pmid,dl);
        if(sign > 0.0 && energy + de <= mass + kstop){
          // stops in the second half of the step
          veff.range = ltot + dl*kin/std::max(-de,1.0e-12);
          mom = 0.0;
          break;
        }
        double const weight = mxing.dmat_.scatterChic2(pmid,dl,mass);
        double const smid = ltot + 0.5*dl; // path from the near end to the step middle
        wsum += weight;
        wlever += weight*smid;
        wlever2 += weight*(smid*smid + dl*dl/12.0);
        scatsum.add(mxing.dmat_,pmid,dl,mass);
        double const stepvar = mxing.dmat_.ionizationEnergyLossGaussVar(pmid,dl,mass) + mxing.dmat_.radiationEnergyLossVar(pmid,dl,mass);
        double const estart = energy, pstart = mom;
        energy += sign*de;
        mom = MatEnv::DetMaterial::particleMomentum(energy,mass);
        // an energy fluctuation keeps its residual range, so it scales with the loss rate
        double const dedxend = -loss(mom,1.0);
        double const ratio = dedx > 0.0 && dedxend > 0.0 ? dedxend/dedx : 1.0;
        double const ratiomid = de < 0.0 && dedxend > 0.0 ? dedxend*dl/(-de) : 1.0;
        // the carried variance is not amplified past a momentum spread of volumeStragglingMaxFrac*mom, nor reduced below its momentum spread at the step start
        double const emax = volumeStragglingMaxFrac*mom*mom/energy; // energy spread for that momentum spread
        double const vscale = (estart*mom)/(pstart*energy); // energy spread at the step end for the same momentum spread as at the start
        dEvar = std::min(dEvar*ratio*ratio,std::max(dEvar*vscale*vscale,emax*emax)) + stepvar*ratiomid*ratiomid;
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
    veff.angvar = scatsum.scatterVar();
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
