//
// test the effects of a thick volume crossing integrated along the path (VolumeXing::volumeEffects) and their use in extrapolation
//
#include "KinKal/Detector/VolumeXing.hh"
#include "KinKal/Fit/Material.hh"
#include "KinKal/MatEnv/MatDBInfo.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "KinKal/MatEnv/SimpleFileFinder.hh"
#include "KinKal/Trajectory/KinematicLine.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include <cmath>
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace KinKal;
using KTRAJ = KinematicLine;

namespace {
  void require(bool ok, std::string const& message) {
    if(!ok) throw std::runtime_error(message);
  }
  bool close(double a, double b, double rtol) { return std::fabs(a-b) <= rtol*std::max(std::fabs(a),std::fabs(b)); }

  using MatPaths = std::vector<std::pair<MatEnv::DetMaterial const*,double>>;
  // a crossing of fixed paths through materials in sequence, ending at time 'time': a thick volume (BASE = VolumeXing) or a thin element (BASE = ElementXing)
  template <class BASE> class TestXing : public BASE {
    public:
      using PTRAJ = ParticleTrajectory<KTRAJ>;
      TestXing(std::shared_ptr<KTRAJ> const& ref, MatEnv::DetMaterial const& mat, double path, double time) :
        ref_(ref), time_(time) { mxings_.emplace_back(mat,path); }
      TestXing(std::shared_ptr<KTRAJ> const& ref, MatPaths const& mats, double time) : ref_(ref), time_(time) { setMaterials(mats); }
      void setMaterials(MatPaths const& mats) { mxings_.clear(); for(auto const& mat : mats) mxings_.emplace_back(*mat.first,mat.second); }
      void updateReference(PTRAJ const&, MetaIterConfig const&) override {}
      void updateState(MetaIterConfig const&,bool) override {}
      Parameters params() const override { return this->parameterChange(); }
      double time() const override { return time_; }
      double transitTime() const override { return mxings_.front().plen_/ref_->speed(time_); }
      KTRAJ const& referenceTrajectory() const override { return *ref_; }
      std::vector<MaterialXing> const& matXings() const override { return mxings_; }
      void print(std::ostream& ost=std::cout,int detail=0) const override { ost << "TestXing" << std::endl; }
      bool active() const override { return true; }
    private:
      std::shared_ptr<KTRAJ> ref_;
      double time_;
      std::vector<MaterialXing> mxings_;
  };
  using VolumeTestXing = TestXing<VolumeXing<KTRAJ>>;
  using ThinTestXing = TestXing<ElementXing<KTRAJ>>;

  std::shared_ptr<KTRAJ> muon(double mom) {
    double const mass = 105.658;
    MOM4 mom4(0.0,mom,0.0,mass);
    auto line = std::make_shared<KTRAJ>(VEC4(0.0,0.0,0.0,0.0),mom4,1,VEC3(0.0,0.0,0.0),TimeRange(-100.0,100.0));
    // a small, well-conditioned parameter covariance
    for(size_t ipar = 0; ipar < NParams(); ++ipar) line->params().covariance()(ipar,ipar) = 1.0e-6;
    return line;
  }
}

int main() {
  try {
    MatEnv::SimpleFileFinder sfinder;
    MatEnv::DetMaterialConfig dmconf;
    MatEnv::MatDBInfo matdbinfo(sfinder,dmconf);
    auto concrete = matdbinfo.findDetMaterial("CONCRETE_MARS");
    require(static_cast<bool>(concrete),"CONCRETE_MARS unavailable");
    double const mass = 105.658;
    double const path = 900.0;

    // stiff muon: the momentum changes by ~5e-4, so the moments reduce to the constant-power thick-scatterer form to that precision
    {
      double const mom = 1.0e6;
      auto ref = muon(mom);
      VolumeTestXing xing(ref,*concrete,path,0.0);
      auto veff = xing.volumeEffects(TimeDir::forwards);
      double const angvar = concrete->scatterAngleVar(mom,path,mass);
      require(close(veff.angvar,angvar,2.0e-3),"stiff angle variance differs from the full-path variance");
      require(close(veff.posangcov,angvar*path/2.0,1.0e-3),"stiff displacement-angle covariance is not L/2 theta0^2");
      require(close(veff.posvar,angvar*path*path/3.0,1.0e-3),"stiff displacement variance is not L^2/3 theta0^2");
      double const dmom = concrete->ionizationEnergyLossBetheMean(mom,path,mass)*ref->energy()/mom;
      require(close(veff.dmom,dmom,1.0e-3),"stiff momentum change differs from the Bethe mean");
      require(veff.range < 0.0,"stiff muon stops");
      require(veff.nstep == VolumeXing<KTRAJ>::volumeMinSteps,"stiff muon takes " + std::to_string(veff.nstep) + " steps");
    }

    // 1 GeV/c muon: scattering grows as it slows, so it concentrates toward the far end going forwards and the near end going backwards
    {
      double const mom = 1000.0;
      auto ref = muon(mom);
      VolumeTestXing xing(ref,*concrete,path,0.0);
      auto fwd = xing.volumeEffects(TimeDir::forwards);
      auto bwd = xing.volumeEffects(TimeDir::backwards);
      require(fwd.dmom < 0.0 && bwd.dmom < 0.0,"energy is not lost forwards in time");
      require(xing.volumeEffects(TimeDir::forwards).posvar == fwd.posvar && xing.integrateVolume(TimeDir::forwards).posvar == fwd.posvar,"cached volume effects differ from the integration");
      require(fwd.mom < mom && bwd.mom > mom,"momentum at the far end has the wrong sense");
      require(close(fwd.mom-mom,fwd.dmom,1.0e-12) && close(mom-bwd.mom,bwd.dmom,1.0e-12),"momentum change and far-end momentum disagree");
      require(fwd.posangcov < 0.5*path*fwd.angvar,"forwards lever arm is not below L/2");
      require(bwd.posangcov > 0.5*path*bwd.angvar,"backwards lever arm is not above L/2");
      // the momentum change converges with the step size
      double energy = ref->energy(), p = mom;
      unsigned const nfine = 20000;
      for(unsigned istep = 0; istep < nfine; ++istep){
        energy += concrete->ionizationEnergyLossBetheMean(p,path/nfine,mass);
        p = MatEnv::DetMaterial::particleMomentum(energy,mass);
      }
      require(close(fwd.mom,p,1.0e-4),"integrated momentum differs from the fine-step integration");
      // the straggling is the fine-step sum of the step variances, each scaled by the squared ratio of the far-end and step loss rates;
      // at 600 MeV/c the loss rate rises by ~40% through the volume, so the scaling matters
      for(double pin : {mom,600.0}){
        auto sref = muon(pin);
        VolumeTestXing sxing(sref,*concrete,path,0.0);
        double const svar = sxing.volumeEffects(TimeDir::forwards).paramomvar;
        double senergy = sref->energy(), dEvar(0.0);
        for(unsigned istep = 0; istep < nfine; ++istep){
          double const dl = path/nfine;
          double const pstart = MatEnv::DetMaterial::particleMomentum(senergy,mass);
          double const pmid = MatEnv::DetMaterial::particleMomentum(senergy + 0.5*concrete->ionizationEnergyLossBetheMean(pstart,dl,mass),mass);
          double const dedx = -concrete->ionizationEnergyLossBetheMean(pmid,1.0,mass);
          dEvar += concrete->ionizationEnergyLossGaussVar(pmid,dl,mass)/(dedx*dedx);
          senergy += concrete->ionizationEnergyLossBetheMean(pmid,dl,mass);
        }
        double const pfar = MatEnv::DetMaterial::particleMomentum(senergy,mass);
        double const dedxfar = -concrete->ionizationEnergyLossBetheMean(pfar,1.0,mass);
        double const fvar = dEvar*dedxfar*dedxfar*(senergy/pfar)*(senergy/pfar);
        require(close(svar,fvar,2.0e-3),"straggling variance " + std::to_string(svar) + " at " + std::to_string(pin) + " MeV/c differs from the fine-step sum " + std::to_string(fvar));
      }
      require(fwd.nstep < 30,"1 GeV/c muon takes " + std::to_string(fwd.nstep) + " steps");
      for(auto const& veff : {fwd,bwd})
        require(veff.posvar*veff.angvar >= veff.posangcov*veff.posangcov,"displacement-angle correlation exceeds 1");
    }

    // 5 GeV/c muon in 1800 mm: the displacement-angle lever arm from a few steps matches a fine-step integration
    {
      double const mom = 5000.0, len = 1800.0, dl = 0.1;
      auto ref = muon(mom);
      VolumeTestXing xing(ref,*concrete,len,0.0);
      auto fwd = xing.volumeEffects(TimeDir::forwards);
      require(fwd.nstep < 20,"5 GeV/c muon takes " + std::to_string(fwd.nstep) + " steps");
      double energy = ref->energy(), wsum = 0.0, wlever = 0.0;
      unsigned const nfine = static_cast<unsigned>(len/dl);
      for(unsigned istep = 0; istep < nfine; ++istep){
        double const de = concrete->ionizationEnergyLossBetheMean(MatEnv::DetMaterial::particleMomentum(energy,mass),dl,mass);
        double const pmid = MatEnv::DetMaterial::particleMomentum(energy+0.5*de,mass);
        double const beta = MatEnv::DetMaterial::particleBeta(pmid,mass);
        wsum += dl/(beta*beta*pmid*pmid);
        wlever += (istep+0.5)*dl*dl/(beta*beta*pmid*pmid);
        energy += de;
      }
      require(close(fwd.posangcov/fwd.angvar,len-wlever/wsum,1.0e-2),"lever arm differs from the fine-step integration");
    }

    // 400 MeV/c muon in 900 mm of concrete ranges out going forwards in time, not backwards
    {
      double const mom = 400.0;
      auto ref = muon(mom);
      VolumeTestXing xing(ref,*concrete,path,0.0);
      auto fwd = xing.volumeEffects(TimeDir::forwards);
      require(fwd.range > 0.0 && fwd.range < path,"400 MeV/c muon does not stop in the volume");
      double energy = ref->energy(), p = mom, range = 0.0, dl = 0.01;
      while(energy > mass + 1.0e-9){
        double de = concrete->ionizationEnergyLossBetheMean(p,dl,mass);
        if(energy + de <= mass){ range += dl*(energy-mass)/(-de); break; }
        energy += de; range += dl;
        p = MatEnv::DetMaterial::particleMomentum(energy,mass);
      }
      require(close(fwd.range,range,1.0e-2),"range differs from the fine-step range: " + std::to_string(fwd.range) + " vs " + std::to_string(range));
      require(xing.volumeEffects(TimeDir::backwards).range < 0.0,"stops going backwards");
    }

    // a muon that stops a few hundred microns short of zero kinetic energy at a step boundary is caught
    {
      double const mom = 206.063;
      auto ref = muon(mom);
      VolumeTestXing xing(ref,*concrete,path,0.0);
      auto fwd = xing.volumeEffects(TimeDir::forwards);
      require(fwd.range > 0.0 && fwd.range < path,"206.063 MeV/c muon does not stop in the volume");
      require(std::fabs(fwd.range - 216.0) < 3.0,"206.063 MeV/c muon range " + std::to_string(fwd.range) + " is not 216 mm");
    }

    // a scan of stopping momenta: every muon below the range of the volume stops, inside it
    {
      unsigned nmiss(0);
      for(double mom = 150.0; mom < 420.0; mom += 0.137){
        auto ref = muon(mom);
        VolumeTestXing xing(ref,*concrete,path,0.0);
        auto fwd = xing.volumeEffects(TimeDir::forwards);
        if(fwd.range < 0.0 && fwd.mom < mom) continue; // passes through
        if(!(fwd.range >= 0.0 && fwd.range <= path)) ++nmiss;
      }
      require(nmiss == 0,std::to_string(nmiss) + " stopping muons not flagged");
    }

    // scattering of several materials: vacuum in front changes nothing, and splitting the volume changes nothing
    {
      auto vacuum = matdbinfo.findDetMaterial("vacuum");
      require(static_cast<bool>(vacuum),"vacuum unavailable");
      double const mom = 1000.0;
      auto ref = muon(mom);
      VolumeTestXing one(ref,*concrete,path,0.0);
      VolumeTestXing vac(ref,MatPaths{{vacuum.get(),path},{concrete.get(),path}},0.0);
      VolumeTestXing split(ref,MatPaths{{concrete.get(),path/3},{concrete.get(),path/3},{concrete.get(),path/3}},0.0);
      for(auto tdir : {TimeDir::forwards,TimeDir::backwards}){
        auto vone = one.volumeEffects(tdir);
        auto vsplit = split.volumeEffects(tdir);
        require(close(vsplit.angvar,vone.angvar,1.0e-3) && close(vsplit.posvar,vone.posvar,2.0e-3),"splitting the volume changes the scattering");
        // vacuum ahead of the concrete going forwards, behind it going backwards
        auto vvac = vac.volumeEffects(tdir);
        require(close(vvac.angvar,vone.angvar,1.0e-3),"vacuum changes the scattering angle variance");
        double const vlever = tdir == TimeDir::forwards ? 0.0 : path; // extra lever arm from the vacuum behind the scatterer
        require(close(vvac.posangcov,vone.posangcov + vlever*vone.angvar,2.0e-3),"vacuum changes the displacement-angle covariance");
      }
    }

    // the cache follows a change of materials
    {
      auto aluminum = matdbinfo.findDetMaterial("Target");
      require(static_cast<bool>(aluminum),"aluminum unavailable");
      auto ref = muon(1000.0);
      VolumeTestXing xing(ref,MatPaths{{concrete.get(),400.0},{aluminum.get(),100.0}},0.0);
      xing.volumeEffects(TimeDir::forwards);
      xing.setMaterials(MatPaths{{concrete.get(),100.0},{aluminum.get(),400.0}});
      require(xing.volumeEffects(TimeDir::forwards).dmom == xing.integrateVolume(TimeDir::forwards).dmom,"cache ignores a change of materials");
    }

    // extrapolation applies the volume noise at the far end; a thin crossing adds momentum noise only
    for(bool volume : {true,false}){
      for(auto tdir : {TimeDir::forwards,TimeDir::backwards}){
        double const mom = 2000.0;
        auto ref = muon(mom);
        ParticleTrajectory<KTRAJ> ptraj(*ref);
        double const time = tdir == TimeDir::forwards ? 50.0 : -50.0;
        auto xref = std::make_shared<KTRAJ>(ptraj.nearestPiece(time));
        auto vxing = std::make_shared<VolumeTestXing>(xref,*concrete,path,time);
        std::shared_ptr<ElementXing<KTRAJ>> xing = vxing;
        if(!volume) xing = std::make_shared<ThinTestXing>(xref,*concrete,path,time);
        Material<KTRAJ> mat(xing,ptraj);
        auto before = ptraj.nearestPiece(time).stateEstimate(time);
        mat.extrapolate(ptraj,tdir);
        auto const& piece = tdir == TimeDir::forwards ? ptraj.back() : ptraj.front();
        auto after = piece.stateEstimate(time);
        DMAT dvar = after.stateCovariance() - before.stateCovariance();
        auto veff = vxing->volumeEffects(tdir);
        auto perp = ref->direction(time,MomBasis::perpdir_);
        SVEC3 pv(perp.X(),perp.Y(),perp.Z());
        auto mdir = ref->direction(time);
        SVEC3 mv(mdir.X(),mdir.Y(),mdir.Z());
        double dposvar(0.0), dposmom(0.0), dmomperp(0.0), dmompara(0.0);
        for(size_t i = 0; i < 3; ++i){
          for(size_t j = 0; j < 3; ++j){
            dposvar += pv[i]*dvar(i,j)*pv[j];
            dposmom += pv[i]*dvar(i,j+3)*pv[j];
            dmomperp += pv[i]*dvar(i+3,j+3)*pv[j];
            dmompara += mv[i]*dvar(i+3,j+3)*mv[j];
          }
        }
        if(volume){
          require(close(dposvar,veff.posvar,1.0e-3),"extrapolated displacement variance differs from the volume effect");
          double const sign = tdir == TimeDir::forwards ? 1.0 : -1.0;
          require(close(dposmom,sign*veff.posangcov*veff.mom,1.0e-3),"extrapolated displacement-momentum covariance differs from the volume effect");
          require(close(after.momentum()-before.momentum(),tdir == TimeDir::forwards ? veff.dmom : -veff.dmom,1.0e-6),"extrapolated momentum change differs");
          require(close(dmomperp,veff.angvar*veff.mom*veff.mom,1.0e-3),"extrapolated transverse momentum variance differs from the scattering angle variance");
          require(close(dmompara,veff.paramomvar,1.0e-3),"extrapolated momentum variance along the direction differs from the straggling");
        } else {
          require(std::fabs(dposvar) < 1.0e-9 && std::fabs(dposmom) < 1.0e-9,"thin crossing adds position noise");
        }
      }
    }
    std::cout << "VolumeXing: all checks passed" << std::endl;
    return 0;
  } catch(std::exception const& error) {
    std::cerr << "VolumeXing: " << error.what() << std::endl;
    return 1;
  }
}
