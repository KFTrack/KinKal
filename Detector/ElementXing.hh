#ifndef KinKal_ElementXing_hh
#define KinKal_ElementXing_hh
//
//  Describe the material effects of a particle crossing a detector element (piece of the detector)
//  Used in the kinematic Kalman fit
//
#include "KinKal/General/CloneContext.hh"
#include "KinKal/General/MomBasis.hh"
#include "KinKal/Detector/MaterialXing.hh"
#include "KinKal/Detector/LamellarMaterialScale.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include "KinKal/Fit/MetaIterConfig.hh"
#include "KinKal/General/TimeDir.hh"
#include "KinKal/General/Parameters.hh"
#include <algorithm>
#include <cmath>
#include <vector>
#include <array>
#include <ostream>
#include <stdexcept>
#include <string>

namespace KinKal {
  // Material effects of crossing a thick volume, integrated along the path in the extrapolation direction (see ElementXing::volumeEffects).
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

  template <class KTRAJ> class ElementXing {
    public:
      using PTRAJ = ParticleTrajectory<KTRAJ>;
      using KTRAJPTR = std::shared_ptr<KTRAJ>;
      ElementXing() {}
      virtual ~ElementXing() {}
      // clone op for reinstantiation
      ElementXing(ElementXing const& rhs) = default;
      virtual std::shared_ptr< ElementXing<KTRAJ> > clone(CloneContext&) const;
      virtual void updateReference(PTRAJ const& ptraj, MetaIterConfig const& miconfig) = 0; // update the trajectory reference; MetaIterConfig::xingPieceIter() is the closest-approach piece-move limit (0 = stay on the hint piece)
      virtual void updateState(MetaIterConfig const& config,bool first) =0; // update the state according to this meta-config
      virtual Parameters params() const =0; // parameter change induced by this element crossing WRT the reference parameters going forwards in time
      virtual double time() const=0; // time the particle crosses thie element
      virtual double transitTime() const=0; // time to cross this element
      virtual KTRAJ const& referenceTrajectory() const =0; // trajectory WRT which the xing is defined
      virtual std::vector<MaterialXing>const&  matXings() const =0; // Effect of each physical material component of this detector element on this trajectory
      virtual void print(std::ostream& ost=std::cout,int detail=0) const =0;
      virtual bool active() const =0;
      // True if matXings describe the path through a thick volume that ends at time() in the extrapolation direction.  Its effect is then
      // integrated along the path (volumeEffects) and applied as full particle-state noise when the trajectory is extrapolated through it;
      // in a fit it acts as a thin crossing
      virtual bool volume() const { return false; }
      // momentum change and variance increase associated with crossing this element forwards in time, in spatial basis
      void momentumChange(SVEC3& dmom, SMAT& dmomvar) const;
      // parameter change associated with crossing this element forwards in time
      Parameters parameterChange(double varscale=1.0) const;
      // cumulative material effect from all the materials in this element crossing going forwards in time, expressed as scalars
      void materialEffects(double& dmom, double& paramomvar, double& perpmomvar) const;
      // sum radiation fraction
      double radiationFraction() const;
      // Effects of the volume crossed from the near to the far end in direction tdir, starting from the reference momentum (integrateVolume).
      // Subclasses may cache the result, which depends only on the reference momentum, the mass and the direction
      virtual VolumeEffects volumeEffects(TimeDir tdir) const { return integrateVolume(tdir); }
      // Integrate the volume path in midpoint steps, each losing at most volumeStepEnergyFrac of the kinetic energy at the step start, but at
      // least volumeStepRadFrac radiation lengths long, with at least volumeMinSteps steps per material component: the Bethe-Bloch mean energy
      // loss changes the momentum (lost going forwards in time, gained going backwards) and the Bohr variance gives the straggling.  The
      // scattering angle variance is evaluated over the full path, so its logarithmic term is that of the whole volume, at the momentum giving
      // the path-averaged 1/(beta p)^2, and is shared between the steps in proportion to their dl/(beta p)^2 to form the displacement moments
      // at the far end.  The integral covers the whole volume, so the LamellarMaterialScale (a correction for thin layers) doesn't apply
      VolumeEffects integrateVolume(TimeDir tdir) const;
      // momentum change going forwards in time and particle-state covariance increase at the far end of the volume, in global Cartesian basis
      void volumeStateChange(TimeDir tdir, SVEC3& dmom, DMAT& dstatevar) const;
      static constexpr double volumeStepEnergyFrac = 0.05; // maximum fraction of the kinetic energy lost in an integration step
      static constexpr double volumeStepRadFrac = 0.05; // minimum radiation fraction of an integration step
      static constexpr unsigned volumeMinSteps = 4; // minimum integration steps per material component
      static constexpr unsigned volumeMaxSteps = 1000; // maximum integration steps
      // scale factors applied to the ionization energy loss, its variance, and the scattering variance in materialEffects
      LamellarMaterialScale const& materialScale() const { return mscale_; }
    protected:
      void setMaterialScale(LamellarMaterialScale const& mscale) { mscale_ = mscale; }
      // set the material scale from a payload of type SCALE (LamellarMaterialScale or a subclass) in this meta-iteration configuration,
      // if there is one; otherwise keep the current scale.  Returns true if a payload was found.
      // Subclasses that support track-level material corrections call this in updateState
      template <class SCALE=LamellarMaterialScale> bool findMaterialScale(MetaIterConfig const& miconfig);
    private:
      LamellarMaterialScale mscale_; // default: no scaling
  };

  template <class KTRAJ> template <class SCALE> bool ElementXing<KTRAJ>::findMaterialScale(MetaIterConfig const& miconfig) {
    auto const* mscale = miconfig.findUpdater<SCALE>();
    if(mscale != nullptr) mscale_ = static_cast<LamellarMaterialScale const&>(*mscale);
    return mscale != nullptr;
  }

  // cloning requires domain knowledge of pointer members of the cloned object,
  // which must be reassigned explicitly; the default action is thus to throw
  // an error if a clone routine has not been explicitly provided.
  template<class KTRAJ> std::shared_ptr< ElementXing<KTRAJ> > ElementXing<KTRAJ>::clone(CloneContext&) const{
    std::string msg = "Attempt to clone KinKal::ElementXing subclass with no clone() implementation";
    throw std::runtime_error(msg);
  }

  template <class KTRAJ> void ElementXing<KTRAJ>::momentumChange(SVEC3& dmom, SMAT& dmomvar) const {
    // compute the momentum change moving forwards time in global cartesian basis
    // first, compute the change and variance in the momentum basis (along and perp to the momentum direction)
    double dm, paramomvar, perpmomvar;
    materialEffects(dm, paramomvar,perpmomvar);
    // momentum change in forward time direction is due to energy loss; this is along the momentum
    auto momdir = referenceTrajectory().direction(time());
    dmom = dm*SVEC3(momdir.X(),momdir.Y(),momdir.Z());
    // now compute the covariance; this includes smearing from energy straggling and multiple scattering.
    // This is a diagonal matrix in momentum basis; no physical correlation between stragling and scattering, or orthogonal scattering.
    ROOT::Math::SVector<double, 6>  varvec(paramomvar, 0, perpmomvar, 0, 0, perpmomvar);
    SMAT mmvar(varvec); // construct matrix from upper-diagonal elements
    // loop over the momentum change basis directions and create the transform matrix between that and global Cartesian basis
    SSMAT dmdxyz; // momentum basis -> Cartesian conversion matrix
    for(int idir=0;idir<MomBasis::ndir; idir++) {
      auto mdir = referenceTrajectory().direction(time(),static_cast<MomBasis::Direction>(idir));
      SVEC3 vmdir(mdir.X(), mdir.Y(), mdir.Z());
      dmdxyz.Place_in_col(vmdir,0,idir);
    }
    // return covariance in global Cartesian coordinates
    dmomvar = ROOT::Math::Similarity(dmdxyz,mmvar);
  }

  template <class KTRAJ> Parameters ElementXing<KTRAJ>::parameterChange(double varscale) const {
    // compute this xing's effect on parameters and covariance. First compute the momentum change and variance
    SVEC3 dmom;
    SMAT dmomvar;
    momentumChange(dmom,dmomvar);
    // convert that to parameter space
    DPDV dPdM = referenceTrajectory().dPardM(time());
    auto dmomp = dPdM*dmom;
    // scale covariance as needed
    dmomvar*= varscale;
    // jacobean transform of covariance into parameter space
    auto dmompvar = ROOT::Math::Similarity(dPdM,dmomvar);
    return Parameters(dmomp,dmompvar);
  }

  template <class KTRAJ> void ElementXing<KTRAJ>::materialEffects(double& dmom, double& paramomvar, double& perpmomvar) const {
    // accumulate the change in energy and scattering angle variance from the material components
    double E = referenceTrajectory().energy();
    double mom = referenceTrajectory().momentum();
    double mass = referenceTrajectory().mass();
    // loop over individual materials and accumulate their effects
    double dE(0.0), dEVar(0.0), scatvar(0.0);
    // ionization and scattering are scaled separately (see LamellarMaterialScale); the default scale changes nothing.
    // The truncated radiation mean and variance are additive over crossings, so they aren't scaled
    for(auto const& mxing : matXings()){
      auto im = mxing.dmat_.ionizationMoments(mom,mxing.plen_,mass);
      dE += mscale_.ionization_eloss_*im.eloss_ + mxing.dmat_.radiationEnergyLoss(mom,mxing.plen_,mass);
      dEVar += mscale_.ionization_elossvar_*im.var_ + mxing.dmat_.radiationEnergyLossVar(mom,mxing.plen_,mass);
      scatvar += mscale_.scatvar_*mxing.dmat_.scatterAngleVar(mom,mxing.plen_,mass);
    }
    // convert energy change to change in momentum
    double dmdE = E/mom;
    dmom = dE*dmdE;
    paramomvar = dEVar*dmdE*dmdE;
    // scattering applies directly to momentum (1st order)
    perpmomvar = scatvar*mom*mom;
  }

  template <class KTRAJ> VolumeEffects ElementXing<KTRAJ>::integrateVolume(TimeDir tdir) const {
    VolumeEffects veff;
    double const mass = referenceTrajectory().mass();
    double const mom0 = referenceTrajectory().momentum();
    double const sign = tdir == TimeDir::forwards ? 1.0 : -1.0; // energy is lost along the path going forwards in time, gained going backwards
    double energy = referenceTrajectory().energy();
    double mom = mom0;
    veff.mom = mom0;
    if(mom <= 0.0) return veff;
    double ltot(0.0), wsum(0.0), wlever(0.0), wlever2(0.0), dEvar(0.0);
    // steps run along the extrapolation direction: going backwards the material components are crossed in reverse order
    auto const& mxings = matXings();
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

  template <class KTRAJ> void ElementXing<KTRAJ>::volumeStateChange(TimeDir tdir, SVEC3& dmom, DMAT& dstatevar) const {
    auto const veff = volumeEffects(tdir);
    auto momdir = referenceTrajectory().direction(time());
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
      auto tvec = referenceTrajectory().direction(time(),static_cast<MomBasis::Direction>(idir));
      SVEC6 posvec(tvec.X(),tvec.Y(),tvec.Z(),0.0,0.0,0.0);
      SVEC6 tmomvec(0.0,0.0,0.0,tvec.X(),tvec.Y(),tvec.Z());
      add(posvec,posvec,veff.posvar);
      add(tmomvec,tmomvec,veff.angvar*veff.mom*veff.mom);
      add(posvec,tmomvec,2.0*posmomcov);
    }
  }

  template <class KTRAJ> double ElementXing<KTRAJ>::radiationFraction() const {
    double retval(0.0);
    for(auto const& mxing : matXings())
      retval += mxing.dmat_.radiationFraction(mxing.plen_);
    return retval;
  }

}
#endif
