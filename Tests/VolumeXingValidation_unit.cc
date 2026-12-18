//
// Validate the thick-volume material effects (VolumeXing::volumeEffects) against references that don't use its step integration: range
// tables integrated finely in kinetic energy, and a Monte Carlo of the same physics model (Bethe-Bloch mean loss with Gaussian Bohr
// straggling, Gaussian Lynch-Dahl scattering) in 1 mm steps along a straight path.  It checks stops near zero energy for several particles
// and materials, volumes of several materials, the cache, the moments at the far end in both time directions, and the straggling near the
// end of the range.  It prints a table of the checks and returns non-zero if any fails
//
#include "KinKal/Detector/VolumeXing.hh"
#include "KinKal/MatEnv/MatDBInfo.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "KinKal/MatEnv/MaterialSum.hh"
#include "KinKal/MatEnv/SimpleFileFinder.hh"
#include "KinKal/Trajectory/KinematicLine.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <iostream>
#include <memory>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using namespace KinKal;
using KTRAJ = KinematicLine;

namespace {
  using MatPaths = std::vector<std::pair<MatEnv::DetMaterial const*,double>>;
  // a crossing of fixed paths through materials in sequence, ending at time 0
  class TestXing : public VolumeXing<KTRAJ> {
    public:
      using PTRAJ = ParticleTrajectory<KTRAJ>;
      TestXing(std::shared_ptr<KTRAJ> const& ref, MatPaths const& mats) : ref_(ref) { setMaterials(mats); }
      void setMaterials(MatPaths const& mats) { mxings_.clear(); for(auto const& mat : mats) mxings_.emplace_back(*mat.first,mat.second); }
      void updateReference(PTRAJ const&, MetaIterConfig const&) override {}
      void updateState(MetaIterConfig const&,bool) override {}
      Parameters params() const override { return this->parameterChange(); }
      double time() const override { return 0.0; }
      double transitTime() const override { return mxings_.front().plen_/ref_->speed(0.0); }
      KTRAJ const& referenceTrajectory() const override { return *ref_; }
      std::vector<MaterialXing> const& matXings() const override { return mxings_; }
      void print(std::ostream& ost=std::cout,int detail=0) const override { ost << "TestXing" << std::endl; }
      bool active() const override { return true; }
    private:
      std::shared_ptr<KTRAJ> ref_;
      std::vector<MaterialXing> mxings_;
  };

  std::shared_ptr<KTRAJ> particle(double mom, double mass) {
    MOM4 mom4(0.0,mom,0.0,mass);
    auto line = std::make_shared<KTRAJ>(VEC4(0.0,0.0,0.0,0.0),mom4,1,VEC3(0.0,0.0,0.0),TimeRange(-100.0,100.0));
    for(size_t ipar = 0; ipar < NParams(); ++ipar) line->params().covariance()(ipar,ipar) = 1.0e-6;
    return line;
  }
  VolumeEffects effects(MatPaths const& mats, double mom, double mass, TimeDir tdir) {
    TestXing xing(particle(mom,mass),mats);
    return xing.volumeEffects(tdir);
  }

  double const mmu = 105.658, mpi = 139.570, mk = 493.677, mp = 938.272, md = 1875.613;
  double const stopbg = 0.05; // beta*gamma at which the references stop a particle; the range below it is microns
  double stopKinetic(double mass) { return mass*(std::sqrt(1.0 + stopbg*stopbg) - 1.0); }
  double lossRate(MatEnv::DetMaterial const& mat, double mom, double mass) {
    return -(mat.ionizationEnergyLossBetheMean(mom,1.0,mass) + mat.radiationEnergyLoss(mom,1.0,mass));
  }
  double momentum(double kin, double mass) { return MatEnv::DetMaterial::particleMomentum(kin+mass,mass); }

  // residual range against kinetic energy, Simpson-integrated from the stop on a logarithmic grid
  class RangeTable {
    public:
      RangeTable(MatEnv::DetMaterial const& mat, double mass) : mass_(mass) {
        unsigned const npt = 20000;
        double const kmin = stopKinetic(mass), kmax = 1.0e5;
        double const dlnk = std::log(kmax/kmin)/(npt-1);
        auto integrand = [&](double lnk){
          double const kin = std::exp(lnk);
          double const rate = lossRate(mat,momentum(kin,mass),mass);
          if(rate <= 0.0) throw std::runtime_error("loss rate is not positive above the stop for " + mat.name());
          return kin/rate;
        };
        lnk_.push_back(std::log(kmin));
        range_.push_back(0.0);
        for(unsigned ipt = 1; ipt < npt; ++ipt){
          double const lo = lnk_.back(), hi = lo + dlnk;
          range_.push_back(range_.back() + dlnk/6.0*(integrand(lo) + 4.0*integrand(0.5*(lo+hi)) + integrand(hi)));
          lnk_.push_back(hi);
        }
      }
      double range(double mom) const {
        double const lnk = std::log(MatEnv::DetMaterial::particleEnergy(mom,mass_) - mass_);
        if(lnk <= lnk_.front()) return 0.0;
        size_t ipt = std::upper_bound(lnk_.begin(),lnk_.end(),lnk) - lnk_.begin();
        ipt = std::min(ipt,lnk_.size()-1);
        double const frac = (lnk - lnk_[ipt-1])/(lnk_[ipt] - lnk_[ipt-1]);
        return range_[ipt-1] + frac*(range_[ipt] - range_[ipt-1]);
      }
      double momentumForRange(double range) const {
        size_t ipt = std::upper_bound(range_.begin(),range_.end(),range) - range_.begin();
        ipt = std::clamp(ipt,size_t(1),range_.size()-1);
        double const frac = (range - range_[ipt-1])/(range_[ipt] - range_[ipt-1]);
        return momentum(std::exp(lnk_[ipt-1] + frac*(lnk_[ipt] - lnk_[ipt-1])),mass_);
      }
    private:
      double mass_;
      std::vector<double> lnk_, range_;
  };

  // table of checks
  struct Row { std::string check; double kinkal, ref, value, lo, hi; };
  std::vector<Row> rows;
  void report(std::string const& check, double kinkal, double ref, double value, double lo, double hi) { rows.push_back({check,kinkal,ref,value,lo,hi}); }
  void reportRatio(std::string const& check, double kinkal, double ref, double tol) { report(check,kinkal,ref,kinkal/ref,1.0-tol,1.0+tol); }

  // particles of uniformly random momentum whose fine-step range is between 0.3 and 1.5 times the path: those with range below the path
  // must stop, at that range
  void scanStops(std::string const& label, MatEnv::DetMaterial const& mat, double mass, double path, unsigned npart, std::mt19937_64& rng) {
    RangeTable table(mat,mass);
    std::uniform_real_distribution<double> uniform(table.momentumForRange(0.3*path),table.momentumForRange(1.5*path));
    unsigned nstop(0), nmissed(0), ngain(0), nfar(0), nfalse(0);
    double maxerr(0.0), maxgain(0.0);
    for(unsigned ipart = 0; ipart < npart; ++ipart){
      double const mom = uniform(rng);
      double const range = table.range(mom);
      auto veff = effects(MatPaths{{&mat,path}},mom,mass,TimeDir::forwards);
      if(range < path - 1.0){
        ++nstop;
        if(veff.range < 0.0){
          ++nmissed;
          if(veff.mom > mom){ ++ngain; maxgain = std::max(maxgain,veff.mom - mom); }
        } else {
          double const err = std::fabs(veff.range - range);
          maxerr = std::max(maxerr,err);
          if(err > 5.0) ++nfar;
        }
      } else if(range > path + 1.0 && veff.range >= 0.0) ++nfalse;
    }
    std::string const name = label + " " + std::to_string(static_cast<int>(path)) + " mm";
    report(name + ": stops missed of " + std::to_string(nstop),nmissed,0.0,nmissed,0.0,0.0);
    if(ngain > 0) report(name + ": of those, momentum gained (max MeV/c)",ngain,0.0,maxgain,0.0,0.0);
    report(name + ": stops > 5 mm from the fine range",nfar,0.0,nfar,0.0,0.0);
    report(name + ": largest range error (mm)",maxerr,0.0,maxerr,0.0,5.0);
    report(name + ": false stops",nfalse,0.0,nfalse,0.0,0.0);
  }

  // Monte Carlo of the model along the extrapolation direction, in steps of at most dl: per step the Bethe-Bloch mean loss at the step middle,
  // a Gaussian fluctuation of the Bohr variance, and (if scatter) a Gaussian angle kick in each projection whose variance is the step's
  // share chi_c^2/sum chi_c^2 of the Lynch-Dahl variance of the whole mean path.  The kick's chi_c^2 is at the particle's own momentum
  // (perparticle) or at the mean-path momentum, as in VolumeXing.  Moments are of the particles that leave the far end
  struct ToyResult { double mom = 0.0, momvar = 0.0, posvar = 0.0, posangcov = 0.0, angvar = 0.0, fout = 0.0; };
  ToyResult toy(MatPaths const& mats, double mom0, double mass, TimeDir tdir, unsigned npart, bool scatter, bool perparticle, std::mt19937_64& rng, double dl = 1.0) {
    double const sign = tdir == TimeDir::forwards ? 1.0 : -1.0;
    double const kstop = stopKinetic(mass);
    struct Step { MatEnv::DetMaterial const* mat; double len; };
    std::vector<Step> steps;
    for(size_t imat = 0; imat < mats.size(); ++imat){
      auto const& mat = mats[tdir == TimeDir::forwards ? imat : mats.size()-1-imat];
      unsigned const nstep = static_cast<unsigned>(std::ceil(mat.second/dl));
      for(unsigned istep = 0; istep < nstep; ++istep) steps.push_back({mat.first,mat.second/nstep});
    }
    auto loss = [mass](Step const& step, double mom){ return step.mat->ionizationEnergyLossBetheMean(mom,step.len,mass) + step.mat->radiationEnergyLoss(mom,step.len,mass); };
    double angvar(0.0), chisum(0.0);
    std::vector<double> meanchi; // chi_c^2 of each step on the mean path
    if(scatter){
      MatEnv::MaterialSum msum;
      double energy = MatEnv::DetMaterial::particleEnergy(mom0,mass);
      for(auto const& step : steps){
        double const pmid = MatEnv::DetMaterial::particleMomentum(energy + 0.5*sign*loss(step,MatEnv::DetMaterial::particleMomentum(energy,mass)),mass);
        msum.add(*step.mat,pmid,step.len,mass);
        meanchi.push_back(step.mat->scatterChic2(pmid,step.len,mass));
        chisum += meanchi.back();
        energy += sign*loss(step,pmid);
      }
      angvar = msum.scatterVar();
    }
    std::normal_distribution<double> gauss(0.0,1.0);
    double sp(0.0), sp2(0.0), sx2(0.0), sxt(0.0), st2(0.0);
    unsigned nout(0);
    for(unsigned ipart = 0; ipart < npart; ++ipart){
      double energy = MatEnv::DetMaterial::particleEnergy(mom0,mass);
      double pos[2] = {0.0,0.0}, ang[2] = {0.0,0.0};
      bool alive = true;
      for(size_t istep = 0; istep < steps.size(); ++istep){
        auto const& step = steps[istep];
        double const emid = energy + 0.5*sign*loss(step,MatEnv::DetMaterial::particleMomentum(energy,mass));
        if(sign > 0.0 && emid - mass <= kstop){ alive = false; break; }
        double const pmid = MatEnv::DetMaterial::particleMomentum(emid,mass);
        energy += sign*loss(step,pmid) + gauss(rng)*std::sqrt(step.mat->ionizationEnergyLossGaussVar(pmid,step.len,mass));
        if(scatter){
          double const chic2 = perparticle ? step.mat->scatterChic2(pmid,step.len,mass) : meanchi[istep];
          double const kick = std::sqrt(angvar*chic2/chisum);
          for(int iproj = 0; iproj < 2; ++iproj){
            double const dang = kick*gauss(rng);
            pos[iproj] += step.len*(ang[iproj] + 0.5*dang);
            ang[iproj] += dang;
          }
        }
        if(sign > 0.0 && energy - mass <= kstop){ alive = false; break; }
      }
      if(!alive) continue;
      ++nout;
      double const mom = MatEnv::DetMaterial::particleMomentum(energy,mass);
      sp += mom; sp2 += mom*mom;
      for(int iproj = 0; iproj < 2; ++iproj){ sx2 += pos[iproj]*pos[iproj]; sxt += pos[iproj]*ang[iproj]; st2 += ang[iproj]*ang[iproj]; }
    }
    ToyResult res;
    res.fout = double(nout)/npart;
    if(nout < 2) return res;
    res.mom = sp/nout;
    res.momvar = (sp2 - nout*res.mom*res.mom)/(nout-1);
    res.posvar = sx2/(2*nout);
    res.posangcov = sxt/(2*nout);
    res.angvar = st2/(2*nout);
    return res;
  }

  // entering momentum for which the integrated mean momentum at the far end is pexit
  double entryMomentum(MatPaths const& mats, double mass, double pexit, double plo, double phi) {
    for(int iter = 0; iter < 60; ++iter){
      double const pmid = 0.5*(plo+phi);
      auto veff = effects(mats,pmid,mass,TimeDir::forwards);
      double const pfar = veff.range >= 0.0 ? 0.0 : veff.mom;
      if(pfar < pexit) plo = pmid; else phi = pmid;
    }
    return 0.5*(plo+phi);
  }

  // straggling as the fine-step sum of the step variances, each scaled by the squared ratio of the far-end and step loss rates
  double fineStraggling(MatEnv::DetMaterial const& mat, double path, double mom0, double mass) {
    unsigned const nfine = 20000;
    double const dl = path/nfine;
    double energy = MatEnv::DetMaterial::particleEnergy(mom0,mass), dEvar(0.0);
    for(unsigned istep = 0; istep < nfine; ++istep){
      double const pmid = MatEnv::DetMaterial::particleMomentum(energy - 0.5*dl*lossRate(mat,MatEnv::DetMaterial::particleMomentum(energy,mass),mass),mass);
      double const rate = lossRate(mat,pmid,mass);
      dEvar += mat.ionizationEnergyLossGaussVar(pmid,dl,mass)/(rate*rate);
      energy -= dl*rate;
    }
    double const pfar = MatEnv::DetMaterial::particleMomentum(energy,mass);
    double const rate = lossRate(mat,pfar,mass);
    return dEvar*rate*rate*(energy/pfar)*(energy/pfar);
  }
}

int main() {
  try {
    MatEnv::SimpleFileFinder sfinder;
    MatEnv::DetMaterialConfig dmconf;
    MatEnv::MatDBInfo matdbinfo(sfinder,dmconf);
    auto material = [&matdbinfo](std::string const& name){
      auto mat = matdbinfo.findDetMaterial(name);
      if(!mat) throw std::runtime_error(name + " unavailable");
      return mat;
    };
    auto concrete = material("CONCRETE_MARS");
    auto vacuum = material("vacuum");
    auto aluminum = material("Target");
    auto csi = material("CsI");
    auto tungsten = material("straw-wire");
    auto copper = material("IT-Copper");
    std::mt19937_64 rng(242);
    double const path = 900.0;
    MatPaths const slab{{concrete.get(),path}};

    // stops near zero energy
    for(double len : {500.0,900.0,3000.0}) scanStops("mu CONCRETE_MARS",*concrete,mmu,len,20000,rng);
    struct Heavy { std::string name; double mass; };
    struct Named { std::string name; MatEnv::DetMaterial const* mat; };
    for(auto const& heavy : {Heavy{"pi",mpi},Heavy{"K",mk},Heavy{"p",mp},Heavy{"d",md}})
      for(auto const& mat : {Named{"CsI",csi.get()},Named{"W (straw-wire)",tungsten.get()},Named{"Cu (IT-Copper)",copper.get()}})
        scanStops(heavy.name + " " + mat.name,*mat.mat,heavy.mass,300.0,5000,rng);

    // several materials: vacuum ahead of the concrete and the concrete in three pieces scatter as the concrete alone
    {
      auto one = effects(slab,1000.0,mmu,TimeDir::forwards);
      auto vac = effects(MatPaths{{vacuum.get(),path},{concrete.get(),path}},1000.0,mmu,TimeDir::forwards);
      auto split = effects(MatPaths{{concrete.get(),path/3},{concrete.get(),path/3},{concrete.get(),path/3}},1000.0,mmu,TimeDir::forwards);
      reportRatio("vacuum + concrete / concrete: displacement variance",vac.posvar,one.posvar,5.0e-3);
      reportRatio("vacuum + concrete / concrete: angle variance",vac.angvar,one.angvar,5.0e-3);
      reportRatio("3 x 300 mm / 900 mm concrete: angle variance",split.angvar,one.angvar,5.0e-3);
    }

    // the cache follows a change of materials
    {
      TestXing xing(particle(1000.0,mmu),MatPaths{{concrete.get(),400.0},{aluminum.get(),100.0}});
      xing.volumeEffects(TimeDir::forwards);
      xing.setMaterials(MatPaths{{concrete.get(),100.0},{aluminum.get(),400.0}});
      double const cached = xing.volumeEffects(TimeDir::forwards).dmom;
      double const fresh = xing.integrateVolume(TimeDir::forwards).dmom;
      reportRatio("cache after a material swap: momentum change",cached,fresh,1.0e-9);
    }

    // straggling against the fine-step sum
    for(double mom : {1000.0,600.0}){
      double const fine = fineStraggling(*concrete,path,mom,mmu);
      auto veff = effects(slab,mom,mmu,TimeDir::forwards);
      reportRatio("mu " + std::to_string(static_cast<int>(mom)) + " MeV/c fwd: straggling variance / fine-step sum",veff.paramomvar,fine,2.0e-3);
    }

    // far-end moments against the Monte Carlo
    struct Point { double mom; TimeDir tdir; double momtol; };
    for(auto const& point : {Point{1000.0,TimeDir::forwards,5.0e-3},Point{1000.0,TimeDir::backwards,5.0e-3},Point{5000.0,TimeDir::backwards,5.0e-3},Point{520.0,TimeDir::forwards,3.0e-2}}){
      auto veff = effects(slab,point.mom,mmu,point.tdir);
      auto mc = toy(slab,point.mom,mmu,point.tdir,5000,true,false,rng);
      std::string const name = "mu " + std::to_string(static_cast<int>(point.mom)) + " MeV/c " + (point.tdir == TimeDir::forwards ? "fwd" : "bwd") + ": ";
      reportRatio(name + "far-end momentum",veff.mom,mc.mom,point.momtol);
      reportRatio(name + "displacement variance",veff.posvar,mc.posvar,0.06);
      reportRatio(name + "displacement-angle covariance",veff.posangcov,mc.posangcov,0.06);
      reportRatio(name + "angle variance",veff.angvar,mc.angvar,0.06);
      reportRatio(name + "sigma(p)",std::sqrt(veff.paramomvar),std::sqrt(mc.momvar),0.06);
      // with kicks at each particle's momentum the scattering of slow particles grows with their momentum spread (1/(beta p)^2 is convex),
      // which the mean-path integration leaves out; it is a few percent unless the particle nearly stops
      auto mcpp = toy(slab,point.mom,mmu,point.tdir,5000,true,true,rng);
      double const pptol = point.momtol > 1.0e-2 ? 0.12 : 0.06;
      reportRatio(name + "displacement variance, kicks at each particle's momentum",veff.posvar,mcpp.posvar,pptol);
      reportRatio(name + "angle variance, kicks at each particle's momentum",veff.angvar,mcpp.angvar,pptol);
    }

    // straggling near the end of the range: muons leaving 900 mm of concrete with low momentum
    {
      RangeTable table(*concrete,mmu);
      double const plo = table.momentumForRange(path);
      for(double pexit : {215.0,139.0,105.0,94.0,80.0,61.0,47.0,27.0}){
        double const pin = entryMomentum(slab,mmu,pexit,plo,2000.0);
        auto veff = effects(slab,pin,mmu,TimeDir::forwards);
        auto mc = toy(slab,pin,mmu,TimeDir::forwards,5000,false,false,rng);
        char name[100];
        std::snprintf(name,sizeof(name),"mu %.2f MeV/c leaving at %.0f MeV/c (%.0f%% out): sigma(p)",pin,pexit,100.0*mc.fout);
        reportRatio(name,std::sqrt(veff.paramomvar),std::sqrt(mc.momvar),0.2);
      }
    }

    unsigned nfail(0);
    std::printf("%-78s %12s %12s %12s %21s  %s\n","check","KinKal","reference","value","allowed","result");
    for(auto const& row : rows){
      bool const pass = row.value >= row.lo && row.value <= row.hi;
      if(!pass) ++nfail;
      std::printf("%-78s %12.6g %12.6g %12.6g [%9.6g,%9.6g]  %s\n",row.check.c_str(),row.kinkal,row.ref,row.value,row.lo,row.hi,pass ? "pass" : "FAIL");
    }
    std::printf("VolumeXingValidation: %zu checks, %u failed\n",rows.size(),nfail);
    return nfail == 0 ? 0 : 1;
  } catch(std::exception const& error) {
    std::cerr << "VolumeXingValidation: " << error.what() << std::endl;
    return 1;
  }
}
