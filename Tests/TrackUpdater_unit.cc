//
// Test TrackUpdater and LamellarMaterialScale:
//  - MetaIterConfig::replaceUpdater replaces a payload of the same type, and payload subclasses are distinct types
//  - a TrackUpdater in a meta-iteration of the schedule is called exactly once per fit, at the start of that meta-iteration,
//    with the track and that track's copy of the configuration
//  - a LamellarMaterialScale payload it adds reaches the (Examples) StrawXings, and scales the ionization energy loss, its
//    variance, and the scattering variance in ElementXing::materialEffects, and leaves the radiation terms unscaled
//  - without a payload the material effects are bitwise identical to the unscaled sum (DetMaterial::energyLoss etc.)
//  - LamellarMaterialUpdater computes the total-material scale from the track's active crossings and passes it to the xings
//  - Track::configUpdated is called once per meta-iteration, after the updaters, with the track's copy of the configuration
//
#include "KinKal/Trajectory/LoopHelix.hh"
#include "KinKal/Trajectory/CentralHelix.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include "KinKal/General/BFieldMap.hh"
#include "KinKal/Fit/Config.hh"
#include "KinKal/Fit/Track.hh"
#include "KinKal/Fit/TrackUpdater.hh"
#include "KinKal/Fit/LamellarMaterialUpdater.hh"
#include "KinKal/Detector/LamellarMaterialScale.hh"
#include "KinKal/Examples/StrawXing.hh"
#include "KinKal/Examples/SimpleWireHit.hh"
#include "KinKal/Tests/ToyMC.hh"
#include <iostream>
#include <string>
#include <cmath>
#include <memory>
#include <vector>
#include <stdexcept>

using namespace KinKal;

namespace {
  int nfail(0);
  void check(bool ok, std::string const& what) {
    if(!ok){ ++nfail; std::cout << "FAILED: " << what << std::endl; }
  }

  struct OtherScale : public LamellarMaterialScale {}; // a distinct payload type

  const LamellarMaterialScale testScale{2.0,3.0,4.0}; // distinct values, so any mixup of the factors is detected
  bool sameScale(LamellarMaterialScale const& a, LamellarMaterialScale const& b) {
    return a.ionization_eloss_ == b.ionization_eloss_ && a.ionization_elossvar_ == b.ionization_elossvar_ && a.scatvar_ == b.scatvar_;
  }
  const double updaterTemp(0.0); // temperature of the meta-iteration with the updater

  // test updater: records its calls, and adds a fixed LamellarMaterialScale payload
  template <class KTRAJ> class TestUpdater : public TrackUpdater<KTRAJ> {
    public:
      void update(Track<KTRAJ> const& track, MetaIterConfig& miconfig) const override {
        ++ncalls_;
        temp_ = miconfig.temperature();
        usable_ = track.fitStatus().usable();
        nstraw_ = 0;
        for(auto const& exing : track.exings())
          if(dynamic_cast<StrawXing<KTRAJ> const*>(exing.get()) != nullptr) ++nstraw_;
        miconfig.replaceUpdater(testScale);
      }
      mutable unsigned ncalls_ = 0, nstraw_ = 0;
      mutable double temp_ = -1.0;
      mutable bool usable_ = false;
  };

  template <class KTRAJ> class ThrowingUpdater : public TrackUpdater<KTRAJ> {
    public:
      void update(Track<KTRAJ> const&, MetaIterConfig&) const override { throw std::runtime_error("ThrowingUpdater"); }
  };

  void testConfig() {
    MetaIterConfig miconfig(1.0);
    miconfig.addUpdater(StrawXingConfig(0.3,5.0,10.0,true));
    miconfig.replaceUpdater(LamellarMaterialScale{1.5,1.0,1.0});
    miconfig.replaceUpdater(testScale);
    check(miconfig.nUpdaters() == 2,"replaceUpdater replaces a payload of the same type");
    auto const* mscale = miconfig.findUpdater<LamellarMaterialScale>();
    check(mscale != nullptr && sameScale(*mscale,testScale),"replaced payload found");
    check(miconfig.findUpdater<OtherScale>() == nullptr,"a LamellarMaterialScale subclass is a distinct payload type");
    check(miconfig.findUpdater<StrawXingConfig>() != nullptr,"other payloads kept");
    check(LamellarMaterialScale().isDefault() && !testScale.isDefault(),"LamellarMaterialScale default");
  }

  Config fitConfig(std::shared_ptr<const TrackUpdater<LoopHelix>> const& updater) {
    Config config;
    config.maxniter_ = 10;
    config.dwt_ = 1.0e6;
    config.convdchisq_ = 1.0;
    config.divdchisq_ = 1.0e8;
    config.pdchisq_ = 1.0e8;
    config.divgap_ = 100.0;
    config.tol_ = 1.0e-4;
    config.minndof_ = 5;
    config.bfcorr_ = false;
    config.ends_ = false;
    for(double temp : {2.0,1.0,updaterTemp}){
      MetaIterConfig miconfig(temp);
      miconfig.addUpdater(StrawXingConfig(0.3,5.0,10.0,true));
      if(updater && temp == updaterTemp)miconfig.addUpdater(std::any(updater));
      config.schedule_.push_back(miconfig);
    }
    return config;
  }

  // the material effects computed from the material crossings directly, with the given scale
  template <class KTRAJ> void expectedEffects(ElementXing<KTRAJ> const& xing, LamellarMaterialScale const& ms, double& dmom, double& paravar, double& perpvar) {
    auto const& ref = xing.referenceTrajectory();
    double E = ref.energy(), mom = ref.momentum(), mass = ref.mass();
    double dE(0.0), dEVar(0.0), scatvar(0.0);
    for(auto const& mx : xing.matXings()){
      dE += ms.ionization_eloss_*mx.dmat_.ionizationEnergyLoss(mom,mx.plen_,mass) + mx.dmat_.radiationEnergyLoss(mom,mx.plen_,mass);
      dEVar += ms.ionization_elossvar_*mx.dmat_.ionizationEnergyLossVar(mom,mx.plen_,mass) + mx.dmat_.radiationEnergyLossVar(mom,mx.plen_,mass);
      scatvar += ms.scatvar_*mx.dmat_.scatterAngleVar(mom,mx.plen_,mass);
    }
    double dmdE = E/mom;
    dmom = dE*dmdE;
    paravar = dEVar*dmdE*dmdE;
    perpvar = scatvar*mom*mom;
  }

  // the material effects as computed before LamellarMaterialScale existed (total energy loss and variance per material)
  template <class KTRAJ> void unscaledEffects(ElementXing<KTRAJ> const& xing, double& dmom, double& paravar, double& perpvar) {
    auto const& ref = xing.referenceTrajectory();
    double E = ref.energy(), mom = ref.momentum(), mass = ref.mass();
    double dE(0.0), dEVar(0.0), scatvar(0.0);
    for(auto const& mx : xing.matXings()){
      dE += mx.dmat_.energyLoss(mom,mx.plen_,mass);
      dEVar += mx.dmat_.energyLossVar(mom,mx.plen_,mass);
      scatvar += mx.dmat_.scatterAngleVar(mom,mx.plen_,mass);
    }
    double dmdE = E/mom;
    dmom = dE*dmdE;
    paravar = dEVar*dmdE*dmdE;
    perpvar = scatvar*mom*mom;
  }

  bool close(double a, double b) { return std::fabs(a-b) <= 1.0e-12*std::max(std::fabs(a),std::fabs(b)); }

  void testFit(double mass, std::string const& label) {
    using KTRAJ = LoopHelix;
    DVEC sigmas(0.5, 0.5, 0.5, 0.5, 0.005, 0.5);
    UniformBFieldMap bfield(VEC3(0.0,0.0,1.0));
    // two identical toys (same random seed) give the same events for the reference and the scaled fit
    KKTest::ToyMC<KTRAJ> toy0(bfield,105.0,-1,3000.0,123421,40,true,true,0.25,mass);
    KKTest::ToyMC<KTRAJ> toy1(bfield,105.0,-1,3000.0,123421,40,true,true,0.25,mass);
    toy0.setTolerance(1.0e-5);
    toy1.setTolerance(1.0e-5);
    auto updater = std::make_shared<TestUpdater<KTRAJ>>();
    Config config0 = fitConfig(nullptr);
    Config config1 = fitConfig(updater);
    unsigned ntested(0);
    for(unsigned ievt=0; ievt < 10 && ntested < 3; ++ievt){
      std::vector<std::unique_ptr<Track<KTRAJ>>> trks;
      for(auto* toy : {&toy0,&toy1}){
        typename KKTest::ToyMC<KTRAJ>::HITCOL hits;
        typename KKTest::ToyMC<KTRAJ>::EXINGCOL xings;
        ParticleTrajectory<KTRAJ> tptraj;
        toy->simulateParticle(tptraj,hits,xings,true);
        double tmid = tptraj.range().mid();
        auto const& midhel = tptraj.nearestPiece(tmid);
        KTRAJ seed(midhel.position4(tmid),midhel.momentum4(tmid),midhel.charge(),bfield.fieldVect(midhel.position3(tmid)),
            TimeRange(hits.front()->time(),hits.back()->time()));
        toy->createSeed(seed,sigmas,10.0);
        unsigned ncalls = updater->ncalls_;
        trks.emplace_back(std::make_unique<Track<KTRAJ>>(toy == &toy0 ? config0 : config1,bfield,seed,hits,xings));
        if(toy == &toy1 && trks.back()->fitStatus().usable()){
          check(updater->ncalls_ == ncalls+1,label + " updater called once per fit");
          check(updater->temp_ == updaterTemp,label + " updater called in its own meta-iteration, with that configuration");
          check(updater->usable_ && updater->nstraw_ > 0,label + " updater sees the track state and its straw xings");
        }
      }
      auto const& trk0 = *trks[0];
      auto const& trk1 = *trks[1];
      if(!trk0.fitStatus().usable() || !trk1.fitStatus().usable()){
        std::cout << label << " event " << ievt << " skipped, fit not usable" << std::endl;
        continue;
      }
      ++ntested;
      std::string elabel = label + " event " + std::to_string(ievt);
      check(trk0.exings().size() == trk1.exings().size(),elabel + " same material xings");
      unsigned nactive(0);
      bool unscaledok(true), scaledok(true), scaleset(true), scaledefault(true);
      double radloss(0.0), radvar(0.0); // radiation terms of the scaled fit: only electrons radiate
      for(size_t ix=0; ix < trk0.exings().size(); ++ix){
        auto const& x0 = *trk0.exings()[ix];
        auto const& x1 = *trk1.exings()[ix];
        scaledefault &= x0.materialScale().isDefault();
        auto const& ms = x1.materialScale();
        scaleset &= sameScale(ms,testScale);
        if(!x0.active() || !x1.active())continue;
        ++nactive;
        for(auto const& mx : x1.matXings()){
          double mom = x1.referenceTrajectory().momentum();
          radloss += mx.dmat_.radiationEnergyLoss(mom,mx.plen_,mass);
          radvar += mx.dmat_.radiationEnergyLossVar(mom,mx.plen_,mass);
        }
        double dm, pav, pev, edm, epav, epev;
        // reference fit: bitwise identical to the unscaled sum
        x0.materialEffects(dm,pav,pev);
        unscaledEffects(x0,edm,epav,epev);
        unscaledok &= dm == edm && pav == epav && pev == epev;
        // scaled fit
        x1.materialEffects(dm,pav,pev);
        expectedEffects(x1,testScale,edm,epav,epev);
        scaledok &= close(dm,edm) && close(pav,epav) && close(pev,epev);
        // and the scale makes a difference
        unscaledEffects(x1,edm,epav,epev);
        scaledok &= std::fabs(dm) > std::fabs(edm) && pav > epav && pev > epev;
      }
      check(nactive > 0,elabel + " has active material xings");
      if(mass < 1.0)
        check(radloss < 0.0 && radvar > 0.0,elabel + " electron radiation terms present, and tested to be unscaled");
      else
        check(radloss == 0.0 && radvar == 0.0,elabel + " no muon radiation terms");
      check(scaledefault,elabel + " reference fit xings have the default scale");
      check(scaleset,elabel + " scaled fit xings have the payload scale");
      check(unscaledok,elabel + " unscaled material effects unchanged");
      check(scaledok,elabel + " scaled material effects");
      double t0 = trk0.fitTraj().range().begin();
      check(std::fabs(trk0.fitTraj().momentum(t0) - trk1.fitTraj().momentum(t0)) > 0.0,elabel + " scaled fit differs from the reference");
    }
    check(ntested == 3,label + " has 3 usable fits in 10 events");
    // an updater exception fails the fit, it doesn't escape the constructor
    {
      typename KKTest::ToyMC<KTRAJ>::HITCOL hits;
      typename KKTest::ToyMC<KTRAJ>::EXINGCOL xings;
      ParticleTrajectory<KTRAJ> tptraj;
      toy0.simulateParticle(tptraj,hits,xings,true);
      double tmid = tptraj.range().mid();
      auto const& midhel = tptraj.nearestPiece(tmid);
      KTRAJ seed(midhel.position4(tmid),midhel.momentum4(tmid),midhel.charge(),bfield.fieldVect(midhel.position3(tmid)),
          TimeRange(hits.front()->time(),hits.back()->time()));
      toy0.createSeed(seed,sigmas,10.0);
      Config tconfig = fitConfig(std::make_shared<ThrowingUpdater<KTRAJ>>());
      try {
        Track<KTRAJ> trk(tconfig,bfield,seed,hits,xings);
        check(trk.fitStatus().status_ == Status::failed && trk.fitStatus().comment_ == "ThrowingUpdater",
            label + " updater exception fails the fit");
      } catch (std::exception const&) {
        check(false,label + " updater exception escaped the Track constructor");
      }
    }
    std::cout << label << ": " << ntested << " fits tested, updater called " << updater->ncalls_ << " times" << std::endl;
  }
}

namespace {
  // LamellarMaterialUpdater that records the scale it passes in the configuration
  template <class KTRAJ> class RecordingMaterialUpdater : public LamellarMaterialUpdater<KTRAJ> {
    public:
      using LamellarMaterialUpdater<KTRAJ>::LamellarMaterialUpdater;
      void update(Track<KTRAJ> const& track, MetaIterConfig& miconfig) const override {
        LamellarMaterialUpdater<KTRAJ>::update(track,miconfig);
        auto const* ms = miconfig.findUpdater<LamellarMaterialScale>();
        found_ = ms != nullptr;
        if(found_) scale_ = *ms;
        ++ncalls_;
      }
      mutable LamellarMaterialScale scale_;
      mutable bool found_ = false;
      mutable unsigned ncalls_ = 0;
  };

  void testMaterialUpdater(double mass, std::string const& label) {
    using KTRAJ = LoopHelix;
    DVEC sigmas(0.5, 0.5, 0.5, 0.5, 0.005, 0.5);
    UniformBFieldMap bfield(VEC3(0.0,0.0,1.0));
    KKTest::ToyMC<KTRAJ> toy(bfield,105.0,-1,3000.0,123421,40,true,true,0.25,mass);
    toy.setTolerance(1.0e-5);
    LamellarMaterialUpdaterConfig muconfig;
    auto updater = std::make_shared<RecordingMaterialUpdater<KTRAJ>>(muconfig);
    LamellarMaterialUpdaterConfig bigconfig; bigconfig.minxings_ = 100000;
    auto bigupdater = std::make_shared<RecordingMaterialUpdater<KTRAJ>>(bigconfig);
    Config config = fitConfig(updater);
    Config bigcfg = fitConfig(bigupdater);
    unsigned ntested(0);
    for(unsigned ievt=0; ievt < 10 && ntested < 3; ++ievt){
      typename KKTest::ToyMC<KTRAJ>::HITCOL hits;
      typename KKTest::ToyMC<KTRAJ>::EXINGCOL xings;
      ParticleTrajectory<KTRAJ> tptraj;
      toy.simulateParticle(tptraj,hits,xings,true);
      double tmid = tptraj.range().mid();
      auto const& midhel = tptraj.nearestPiece(tmid);
      KTRAJ seed(midhel.position4(tmid),midhel.momentum4(tmid),midhel.charge(),bfield.fieldVect(midhel.position3(tmid)),
          TimeRange(hits.front()->time(),hits.back()->time()));
      toy.createSeed(seed,sigmas,10.0);
      Track<KTRAJ> trk(config,bfield,seed,hits,xings);
      if(!trk.fitStatus().usable()) continue;
      ++ntested;
      std::string elabel = label + " LamellarMaterialUpdater event " + std::to_string(ievt);
      auto const& ms = updater->scale_;
      check(updater->found_,elabel + " payload set");
      // many thin crossings: the total MPV + 0.62 xi_T exceeds the sum of the Moyal means, the total width exceeds the
      // quadrature sum of the widths, and the Lynch-Dahl total scattering exceeds the sum
      check(ms.ionization_eloss_ > 1.0 && ms.ionization_elossvar_ > 1.0 && ms.scatvar_ > 1.0,elabel + " scale factors > 1");
      bool same(true);
      for(auto const& exing : trk.exings()) same &= sameScale(exing->materialScale(),ms);
      check(same,elabel + " xings have the updater scale");
      // the scale is that of the material summary of the track
      LamellarMaterialSummary summary;
      auto rescale = updater->materialScale(trk,config.schedule_.back(),summary);
      auto rescale2 = LamellarMaterialUpdater<KTRAJ>::materialScale(summary,muconfig);
      check(sameScale(rescale,rescale2),elabel + " static scale");
      check(summary.nxings_ > muconfig.minxings_ && summary.matsum_.scatterFraction() > 0.0 && summary.matsum_.scatterFraction() < 1.0,elabel + " summary");
      check(std::fabs(rescale.ionization_eloss_/ms.ionization_eloss_-1.0) < 0.05,elabel + " scale stable");
      // too few crossings: default scale
      Track<KTRAJ> bigtrk(bigcfg,bfield,seed,hits,xings);
      check(bigupdater->found_ && bigupdater->scale_.isDefault(),elabel + " default scale below minxings");
      if(ntested == 1) std::cout << elabel << " nxings " << summary.nxings_ << " xi_T " << summary.matsum_.xi() << " : " << ms << std::endl;
    }
    check(ntested == 3,label + " LamellarMaterialUpdater has 3 usable fits in 10 events");
  }
}

namespace {
  // Track subclass recording the configUpdated calls, as a subclass caching a payload would
  template <class KTRAJ> class HookTrack : public Track<KTRAJ> {
    public:
      using HITCOL = typename Track<KTRAJ>::HITCOL;
      using EXINGCOL = typename Track<KTRAJ>::EXINGCOL;
      HookTrack(Config const& cfg, BFieldMap const& bfield, KTRAJ const& seed, HITCOL& hits, EXINGCOL& xings) :
        Track<KTRAJ>(cfg,bfield) { this->fit(hits,xings,seed); }
      std::vector<double> temps_; // temperature of each call
      std::vector<bool> found_; // whether the call had a LamellarMaterialScale payload
      LamellarMaterialScale cached_; // most recent payload
    protected:
      void configUpdated(MetaIterConfig const& miconfig) override {
        temps_.push_back(miconfig.temperature());
        auto const* ms = miconfig.findUpdater<LamellarMaterialScale>();
        found_.push_back(ms != nullptr);
        if(ms != nullptr) cached_ = *ms;
      }
  };

  void testConfigUpdated() {
    using KTRAJ = LoopHelix;
    DVEC sigmas(0.5, 0.5, 0.5, 0.5, 0.005, 0.5);
    UniformBFieldMap bfield(VEC3(0.0,0.0,1.0));
    KKTest::ToyMC<KTRAJ> toy(bfield,105.0,-1,3000.0,98765,40,true,true,0.25,0.511);
    toy.setTolerance(1.0e-5);
    auto updater = std::make_shared<TestUpdater<KTRAJ>>();
    Config config = fitConfig(updater);
    Config noupconfig = fitConfig(nullptr);
    unsigned ntested(0);
    for(unsigned ievt=0; ievt < 10 && ntested < 2; ++ievt){
      typename KKTest::ToyMC<KTRAJ>::HITCOL hits;
      typename KKTest::ToyMC<KTRAJ>::EXINGCOL xings;
      ParticleTrajectory<KTRAJ> tptraj;
      toy.simulateParticle(tptraj,hits,xings,true);
      double tmid = tptraj.range().mid();
      auto const& midhel = tptraj.nearestPiece(tmid);
      KTRAJ seed(midhel.position4(tmid),midhel.momentum4(tmid),midhel.charge(),bfield.fieldVect(midhel.position3(tmid)),
          TimeRange(hits.front()->time(),hits.back()->time()));
      toy.createSeed(seed,sigmas,10.0);
      HookTrack<KTRAJ> trk(config,bfield,seed,hits,xings);
      if(!trk.fitStatus().usable()) continue;
      ++ntested;
      std::string elabel = "configUpdated event " + std::to_string(ievt);
      check(trk.temps_.size() == config.schedule_.size(),elabel + " called once per meta-iteration");
      bool ok(trk.temps_.size() == config.schedule_.size());
      for(size_t imeta=0; ok && imeta < trk.temps_.size(); ++imeta){
        bool upmeta = config.schedule_[imeta].temperature() == updaterTemp;
        ok &= trk.temps_[imeta] == config.schedule_[imeta].temperature() && trk.found_[imeta] == upmeta;
      }
      check(ok,elabel + " payload present only in the updater meta-iteration");
      check(sameScale(trk.cached_,testScale),elabel + " cached payload");
      HookTrack<KTRAJ> nouptrk(noupconfig,bfield,seed,hits,xings);
      bool none(nouptrk.temps_.size() == noupconfig.schedule_.size());
      for(bool found : nouptrk.found_) none &= !found;
      check(none && nouptrk.cached_.isDefault(),elabel + " no payload without the updater");
    }
    check(ntested == 2,"configUpdated has 2 usable fits in 10 events");
  }
}

int main(int, char**) {
  testConfig();
  testFit(0.511,"electron");
  testFit(105.66,"muon");
  testMaterialUpdater(0.511,"electron");
  testMaterialUpdater(105.66,"muon");
  testConfigUpdated();
  std::cout << (nfail == 0 ? "TrackUpdater test passed" : "TrackUpdater test FAILED: " + std::to_string(nfail) + " checks") << std::endl;
  return nfail == 0 ? 0 : 1;
}
