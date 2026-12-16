//
// test basic functions of MatEnv and materials
//
#include "KinKal/MatEnv/MatDBInfo.hh"
#include "KinKal/MatEnv/DetMaterial.hh"
#include "KinKal/MatEnv/MaterialSum.hh"
#include "KinKal/MatEnv/SimpleFileFinder.hh"

#include <iostream>
#include <cstdio>
#include <iomanip>
#include <iostream>
#include <getopt.h>
#include <memory>

#include "TH1F.h"
#include "TSystem.h"
#include "THelix.h"
#include "TFile.h"
#include "TPolyLine3D.h"
#include "TAxis3D.h"
#include "TCanvas.h"
#include "TStyle.h"
#include "TVector3.h"
#include "TPolyLine3D.h"
#include "TPolyMarker3D.h"
#include "TLegend.h"
#include "TGraph.h"
#include "TRandom3.h"
#include "TH2F.h"
#include "TDirectory.h"
#include "TProfile.h"
#include "TProfile2D.h"

using namespace std;
using namespace MatEnv;

void print_usage() {
  printf("Usage: MatEnv --material c --particle i --momstart f --momend f --thickness f\n");
}

int main(int argc, char **argv) {

  string matname("straw-wall");
  double momstart(10.0), momend(200.0);
  double thickness(0.015);
  int imass(0);
  double masses[5]={0.511,105.66,139.57, 493.68, 938.0};
  const char* pnames[5] = {"electron","muon","pion","kaon","proton"};
  double pmass;
  string pname;

  static struct option long_options[] = {
    {"material",     required_argument, 0, 'c'  },
    {"particle",     required_argument, 0, 'p'  },
    {"momstart",     required_argument, 0, 's'  },
    {"momend",     required_argument, 0, 'e'  },
    {"thickness",     required_argument, 0, 't'  },
  };

  int long_index =0;
  int opt;

  while ((opt = getopt_long_only(argc, argv,"", long_options, &long_index )) != -1) {
    switch (opt) {
      case 'c' :
        matname = string(optarg);
        break;
      case 'p' :
        imass =atoi(optarg);
        break;
      case 's' :
        momstart = atof(optarg);
        break;
      case 'e' :
        momend = atof(optarg);
        break;
      case 't' :
        thickness = atof(optarg);
        break;
      default: print_usage();
               exit(EXIT_FAILURE);
    }
  }
  pmass = masses[imass];
  pname = pnames[imass];
  cout << "Test for particle " << pname  << " mass " << pmass << endl;
  cout << "Searching for material " << matname << endl;
  MatEnv::SimpleFileFinder sfinder;
  DetMaterialConfig dmconf;
  dmconf.elossmode_ = MatEnv::DetMaterial::moyalmean;
  dmconf.scatterfrac_ = 0.995;
  dmconf.ebrehmsfrac_mean_ = 0.04;
  dmconf.ebrehmsfrac_var_ = 0.03; // different from the mean cutoff, to test that each moment uses its own

  MatDBInfo matdbinfo(sfinder,dmconf);
  const std::shared_ptr<DetMaterial> dmat = matdbinfo.findDetMaterial(matname);
  if(dmat != 0){
    cout << "Found DetMaterial " << dmat->name() << endl;

    // ---- issue #221: per-material unrestricted (Bethe) energy-loss mean testbench ----
    // Demonstrates (a) per-material eloss selection (CONCRETE_MARS is tagged 'bethemean' in the
    // data file, overriding the global moyalmean default; an untagged material falls back to the
    // global default), and (b) that for a thick slab the unrestricted Bethe mean is the largest
    // loss estimator (relativistic rise), matching PDG RPP eqs. 34.4-34.5. Validate the table by
    // hand: <dE> = xi*[ln(2 me bg2/I) + ln(Tmax/I) - 2 beta^2 - delta - 2 shell], xi=(K/2)(Z/A)(rho x/beta^2).
    auto modeName = [](DetMaterial::energylossmode m)->const char*{
      switch(m){
        case DetMaterial::mpv: return "mpv";
        case DetMaterial::moyalmean: return "moyalmean";
        case DetMaterial::bethemean: return "bethemean";
        default: return "unknown";
      } };
    cout << "\n==== per-material ionization energy loss (issue #221) ====" << endl;
    cout << "global default eloss mode (dmconf): " << modeName(dmconf.elossmode_) << endl;
    cout << "requested material '" << dmat->name() << "' resolved eloss mode: "
         << modeName(dmat->elossMode()) << endl;
    const std::shared_ptr<DetMaterial> dmc = matdbinfo.findDetMaterial("CONCRETE_MARS");
    const std::shared_ptr<DetMaterial> dmu = matdbinfo.findDetMaterial("Target"); // untagged Al
    if(dmc) cout << "  CONCRETE_MARS (tagged bethemean) -> elossMode() = " << modeName(dmc->elossMode()) << endl;
    if(dmu) cout << "  Target (untagged Al)             -> elossMode() = " << modeName(dmu->elossMode())
                 << " (== global default, proving the fallback)" << endl;
    if(dmc){
      double slab = 447.0; // mm, ExtShield crossbar concrete thickness
      cout << "\nthick concrete slab " << slab << " mm, particle " << pname
           << " (mass " << pmass << " MeV) -- energy loss in MeV (more negative = larger loss):" << endl;
      printf("  %10s %12s %12s %12s %14s\n","p[MeV/c]","MPV","moyalmean","bethemean","dispatched");
      double testmom[6] = {100.,300.,1000.,3000.,10000.,30000.};
      for(double tp : testmom){
        double xi   = dmc->eloss_xi(tp, slab, pmass);
        double mpvv = dmc->ionizationEnergyLossMPV(tp, slab, pmass);
        double moyv = dmc->moyalMean(mpvv, xi);
        double betv = dmc->ionizationEnergyLossBetheMean(tp, slab, pmass);
        double disp = dmc->ionizationEnergyLoss(tp, slab, pmass); // routes to bethemean via the tag
        printf("  %10.0f %12.4f %12.4f %12.4f %14.4f\n", tp, mpvv, moyv, betv, disp);
      }
    }
    cout << "==========================================================\n" << endl;
    // ---- end issue #221 testbench ----

    // truncated bremsstrahlung moments: photon emission below the cutoff y = k/E < ymax is a compound Poisson process,
    // so both the mean and the variance of the radiated energy are linear in the path length (in radiation lengths),
    // with coefficients the integrals of y and y^2 times the low-y photon spectrum (4/3 - 4y/3 + y^2)/y
    {
      double ymax = dmconf.ebrehmsfrac_mean_;
      double yvmax = dmconf.ebrehmsfrac_var_;
      double cmean = 4.0*ymax/3.0 - 2.0*pow(ymax,2)/3.0 + pow(ymax,3)/3.0;
      double cvar = 2.0*pow(yvmax,2)/3.0 - 4.0*pow(yvmax,3)/9.0 + pow(yvmax,4)/4.0;
      double rmom(100.0), rlen(thickness);
      double emass = DetMaterial::e_mass_;
      double loss1 = dmat->radiationEnergyLoss(rmom,rlen,emass);
      double loss2 = dmat->radiationEnergyLoss(rmom,2*rlen,emass);
      double var1 = dmat->radiationEnergyLossVar(rmom,rlen,emass);
      double var2 = dmat->radiationEnergyLossVar(rmom,2*rlen,emass);
      double x0frac = dmat->radiationFraction(rlen);
      auto close = [](double a, double b){ return fabs(a-b) <= 1e-10*std::max(fabs(a),fabs(b)); };
      bool ok = close(loss1,-rmom*x0frac*cmean) && close(var1,rmom*rmom*x0frac*cvar) &&
        close(loss2,2*loss1) && close(var2,2*var1) &&
        dmat->radiationEnergyLoss(rmom,rlen,105.66) == 0.0 && dmat->radiationEnergyLossVar(rmom,rlen,105.66) == 0.0;
      cout << "radiation moments for " << rlen << " mm (" << x0frac << " X0), p = " << rmom << " MeV/c, ymax mean " << ymax << " var " << yvmax
        << ": mean " << loss1 << " MeV, sigma " << sqrt(var1) << " MeV " << (ok ? "OK" : "FAILED") << endl;
      if(!ok){
        cout << "radiation moments failed: expected mean " << -rmom*x0frac*cmean << " var " << rmom*rmom*x0frac*cvar
          << " got " << loss1 << " " << var1 << "; 2x path " << loss2 << " " << var2 << endl;
        exit(EXIT_FAILURE);
      }
    }

    // MaterialSum: for N equal slabs of one material the Landau convolution MPV and the Lynch-Dahl mixture variance of
    // the sum are those of the total thickness; the moments must agree with the individual DetMaterial functions
    {
      double smom(100.0), slen(thickness);
      unsigned nslab(10);
      double dn(nslab);
      auto im = dmat->ionizationMoments(smom,slen,pmass);
      auto close = [](double a, double b){ return fabs(a-b) <= 1e-10*std::max(fabs(a),fabs(b)); };
      bool ok = close(im.mpv_,dmat->ionizationEnergyLossMPV(smom,slen,pmass)) &&
        close(im.eloss_,dmat->ionizationEnergyLoss(smom,slen,pmass)) &&
        close(im.var_,dmat->ionizationEnergyLossVar(smom,slen,pmass)) &&
        close(im.xi_,dmat->eloss_xi(smom,slen,pmass));
      MaterialSum msum;
      for(unsigned islab=0;islab<nslab;++islab) msum.add(*dmat,smom,slen,pmass);
      double mpvtot = -dmat->ionizationEnergyLossMPV(smom,dn*slen,pmass);
      double scattot = dmat->scatterAngleVar(smom,dn*slen,pmass);
      ok = ok && msum.nXings() == nslab && close(msum.xi(),dn*im.xi_) && close(msum.sumMPV(),-dn*im.mpv_) &&
        close(msum.sumELoss(),-dn*im.eloss_) && close(msum.sumELossVar(),dn*im.var_) &&
        close(msum.sumScatterVar(),dn*dmat->scatterAngleVar(smom,slen,pmass)) &&
        close(msum.landauMPV(),mpvtot) && close(msum.scatterVar(),scattot) && close(msum.scatterFraction(),dmat->scatterFraction());
      cout << "MaterialSum of " << nslab << " x " << slen << " mm, p = " << smom << " MeV/c: Landau MPV " << msum.landauMPV()
        << " (sum " << msum.sumMPV() << ") MeV, scattering sigma " << sqrt(msum.scatterVar())
        << " (sum " << sqrt(msum.sumScatterVar()) << ") " << (ok ? "OK" : "FAILED") << endl;
      if(!ok){
        cout << std::setprecision(17) << "MaterialSum failed: moments " << im.mpv_ << " " << dmat->ionizationEnergyLossMPV(smom,slen,pmass)
          << " " << im.eloss_ << " " << dmat->ionizationEnergyLoss(smom,slen,pmass) << " " << im.var_ << " " << dmat->ionizationEnergyLossVar(smom,slen,pmass)
          << " " << im.xi_ << " " << dmat->eloss_xi(smom,slen,pmass) << "; sums " << msum.nXings() << " " << msum.xi()/nslab
          << " " << msum.sumMPV()/nslab << " " << msum.sumELoss()/nslab << " " << msum.sumELossVar()/nslab << " " << msum.sumScatterVar()/nslab
          << " " << dmat->scatterAngleVar(smom,slen,pmass) << "; Landau MPV " << msum.landauMPV() << " expected " << mpvtot
          << " scatter var " << msum.scatterVar() << " expected " << scattot << endl;
        exit(EXIT_FAILURE);
      }
    }

    unsigned nstep(100);
    double momstep = (momend-momstart)/(nstep-1);
    TGraph* geloss = new TGraph(nstep);
    string title = string("Eloss vs Momentum ")
      + dmat->name() + string(" ") + pname
      + string(";Mom (MeV/c);MeV");
    geloss->SetTitle(title.c_str());
    TGraph* gelossrms = new TGraph(nstep);
    title = string("Eloss RMS vs Momentum ")
      + dmat->name() + string(" ") + pname
      + string(";Mom (MeV/c);MeV");
    gelossrms->SetTitle(title.c_str());
    TGraph* gascat = new TGraph(nstep);
    title = string("Scattering RMS vs Momentum ")
      + dmat->name() + string(" ") + pname
      + string(";Mom (MeV/c);Radians");
    gascat->SetTitle(title.c_str());
    TGraph* gbetagamma = new TGraph(nstep);
    title = string("Particle #beta#gamma vs Momentum ")
      + dmat->name() + string(" ") + pname
      + string(";Mom (MeV/c);#beta#gamma");
    gbetagamma->SetTitle(title.c_str());
    for(unsigned istep = 0;istep < nstep; istep++){
      double mom = momstart + istep*momstep;
      double eloss = dmat->energyLoss(mom,thickness,pmass);
      geloss->SetPoint(istep,mom,eloss);
      double elossrms = dmat->energyLossRMS(mom,thickness,pmass);
      gelossrms->SetPoint(istep,mom,elossrms);
      double ascat = dmat->scatterAngleRMS(mom,thickness,pmass);
      gascat->SetPoint(istep,mom,ascat);
      double betagamma = dmat->particleBetaGamma(mom,pmass);
      gbetagamma->SetPoint(istep,mom,betagamma);
    }
    TFile mefile("MatEnv.root","RECREATE");
    TCanvas* matcan = new TCanvas("matcan","MatEnv",1000,1000);
    matcan->Divide(2,2);
    matcan->cd(1);
    geloss->Draw("AC*");
    matcan->cd(2);
    gelossrms->Draw("AC*");
    matcan->cd(3);
    gascat->Draw("AC*");
    matcan->cd(4);
    gbetagamma->Draw("AC*");
    matcan->Write();
    mefile.Write();
    mefile.Close();
  }
}
