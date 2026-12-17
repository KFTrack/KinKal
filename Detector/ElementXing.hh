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
#include "KinKal/General/Vectors.hh"
#include "KinKal/General/Parameters.hh"
#include <vector>
#include <array>
#include <ostream>
#include <stdexcept>
#include <string>

namespace KinKal {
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
      // momentum change and variance increase associated with crossing this element forwards in time, in spatial basis
      void momentumChange(SVEC3& dmom, SMAT& dmomvar) const;
      // parameter change associated with crossing this element forwards in time
      Parameters parameterChange(double varscale=1.0) const;
      // cumulative material effect from all the materials in this element crossing going forwards in time, expressed as scalars
      void materialEffects(double& dmom, double& paramomvar, double& perpmomvar) const;
      // sum radiation fraction
      double radiationFraction() const;
      // momentum change going forwards in time and particle-state covariance increase from extrapolating through this element, in global Cartesian basis; thin by default
      virtual void stateChange(TimeDir tdir, SVEC3& dmom, DMAT& dstatevar) const;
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

  template <class KTRAJ> void ElementXing<KTRAJ>::stateChange(TimeDir, SVEC3& dmom, DMAT& dstatevar) const {
    SMAT dmomvar;
    momentumChange(dmom,dmomvar);
    // expand to the full particle state, with null position and cross-covariance
    dstatevar = DMAT();
    dstatevar.Place_at(dmomvar,3,3); // lower right corner for momentum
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

  template <class KTRAJ> double ElementXing<KTRAJ>::radiationFraction() const {
    double retval(0.0);
    for(auto const& mxing : matXings())
      retval += mxing.dmat_.radiationFraction(mxing.plen_);
    return retval;
  }

}
#endif
