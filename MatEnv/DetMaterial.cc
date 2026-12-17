// ------------------------------------------------------------------------------
// File and Version Information:
//      $Id: DetMaterial.cc,v 1.35 2008/09/08 22:04:29 brownd Exp $
//
//  Description:
//  This class defines the standard values and formulas for particles interacting
//  with matter.  It is used in the DetectorModel description heirarchy.
//
//
// Copyright Information:
//      Copyright (C) 1996      Lawrence Berkeley Laboratory
//
//  Authors: Dave Brown, 11/21/96
//           Matthias Steinke 04/09/99
//           Orion Ning, 01/12/21
//------------------------------------------------------------------------------
#include "KinKal/MatEnv/DetMaterial.hh"
#include <iostream>
#include <cfloat>
#include <string>
#include <vector>
using std::endl;
using std::ostream;
//
// setup the static members
//
//  The multiple scattering constant has an effective thickness
//  for the logrithmic term in the scattering formula corresponding to
//  the average material interior to the tracking volume at dip=~30 degrees
//
namespace MatEnv {

  double DetMaterial::_dgev = 0.153536e2;
  // if the materials are very thin.
  const double bg2lim = 0.0169;
  const double taulim = 8.4146e-3 ;
  const double twoln10 = 2.0*log(10.);
  // should be from a physics class
  const double DetMaterial::_alpha(1.0/137.036);

  //
  //  Constructor
  //

  double cm(10.0); // convert cm to mm
  DetMaterial::DetMaterial(const char* detMatName, const MtrPropObj* detMtrProp, DetMaterialConfig const& dmconf):
    // per-material eloss mode if the material specifies one (>=0), else the global default
    _elossmode(detMtrProp->getElossMode() >= 0 ?
        (energylossmode)detMtrProp->getElossMode() : dmconf.elossmode_),
    _name(detMatName),
    _za(detMtrProp->getZ()/detMtrProp->getA()),
    _zeff(detMtrProp->getZ()),
    _aeff(detMtrProp->getA()),
    _radthick(detMtrProp->getRadLength()/cm/cm),
    _intLength(detMtrProp->getIntLength()/detMtrProp->getDensity()),
    _eexc(detMtrProp->getMeanExciEnergy()),
    _x0(detMtrProp->getX0density()),
    _x1(detMtrProp->getX1density()),
    _delta0(detMtrProp->getDEdxFactor()),
    _afactor(detMtrProp->getAdensity()),
    _mpower(detMtrProp->getMdensity()),
    _bigc(detMtrProp->getCdensity()),
    _density(detMtrProp->getDensity()/cm/cm/cm),
    _noem(detMtrProp->getNumberOfElements()),
    _taul(detMtrProp->getTaul())
  {
    _shellCorrectionVector =
      new std::vector< double >(detMtrProp->getShellCorrectionVector());
    // compute cached values; these are used in detailed scattering models
    _invx0 = _density/_radthick;
    _chic2 = 1.57e1*_zeff*(_zeff+1)/_aeff;
    _chia2_1 = 2.007e-5*pow(_zeff,2.0/3.0);
    _chia2_2 = 3.34*pow(_zeff*_alpha,2);

    _scatterfrac = dmconf.scatterfrac_;
    // compute the sum radiated photons*energy for the given cuttoff. The mean and variance use separate cutoffs, as the
    // effective cutoff applied by track reconstruction is not a sharp cut in y (see DetMaterialConfig)
    double ymax = dmconf.ebrehmsfrac_mean_;
    // energy loss through 1 radiation length of this materialv
    _erad = (_density/_radthick)*(4.0*ymax/3.0 -2.0*pow(ymax,2)/3.0 + pow(ymax,3)/3.0); // energy loss per length (MeV/mm)
    // photon emission is a compound Poisson process, so the variance of the energy radiated below the cutoff is the
    // integral of y^2 times the photon spectrum, and is linear in the path length (in radiation lengths), like the mean
    double yvmax = dmconf.ebrehmsfrac_var_;
    _eradvar = (_density/_radthick)*(2.0*pow(yvmax,2)/3.0 - 4.0*pow(yvmax,3)/9.0 + pow(yvmax,4)/4.0); // energy variance per length (MeV^2/mm)
  }

  DetMaterial::~DetMaterial()
  {
    delete _shellCorrectionVector;
  }

  //
  //  Multiple scattering function
  //
  double DetMaterial::scatterAngleVar(double mom, double pathlen,double mass) const {
    // DNB 20/1/2011  Updated to use Dahl-Lynch formula from  NIMB58 (1991)
    if(mom>0.0)
      return lynchDahlVar(scatterChic2(mom,pathlen,mass),scatterChia2(mom,mass),_scatterfrac);
    else
      return 1.0; // 'infinite' scattering
  }

  double DetMaterial::scatterChic2(double mom, double pathlen, double mass) const {
    double invmom2 = 1.0/pow(mom,2);
    double invb2 = 1.0/pow(particleBeta(mom,mass),2);
    double path = fabs(pathlen)*_density; // path in gm/cm^2
    return _chic2*path*invb2*invmom2;
  }

  double DetMaterial::scatterChia2(double mom, double mass) const {
    double invmom2 = 1.0/pow(mom,2);
    double invb2 = 1.0/pow(particleBeta(mom,mass),2);
    return _chia2_1*(1.0 + _chia2_2*invb2)*invmom2;
  }
  // Lynch-Dahl NIM B58 (1991) 6, eqs. 7-9: the variance (rad^2) of the projected (planar) scattering angle,
  // sigma^2 = chi_c^2/(1+F^2) [ (1+v)/v ln(1+v) - 1 ], v = Omega/(2(1-F)), Omega = chi_c^2/chi_a^2
  double DetMaterial::lynchDahlVar(double chic2, double chia2, double scatfrac) {
    if(chic2 <= 0.0 || chia2 <= 0.0) return 0.0;
    double omega = chic2/chia2;
    double vfactor = 0.5/(1-scatfrac);
    double v = vfactor*omega;
    double sig2factor = 1.0/(1+scatfrac*scatfrac);
    double sig2 = sig2factor*chic2*( (1+v)*log(1+v)/v - 1);
    // protect against underflow
    return std::max(0.0,sig2);
  }

  double DetMaterial::energyLoss(double mom,double pathlen,double mass) const {
    double retval = ionizationEnergyLoss(mom,pathlen,mass);
    retval += radiationEnergyLoss(mom,pathlen,mass);
    return retval;
  }

  double DetMaterial::energyLossVar(double mom,double pathlen,double mass) const {
    double retval = ionizationEnergyLossVar(mom,pathlen,mass);
    retval += radiationEnergyLossVar(mom,pathlen,mass);
    return retval;
  }

  DetMaterial::IonizationKinematics DetMaterial::ionizationKinematics(double mom, double pathlen, double mass) const {
    IonizationKinematics ik;
    double beta  = particleBeta(mom,mass) ;
    ik.gamma_ = particleGamma(mom,mass) ;
    ik.beta2_ = beta*beta ;
    ik.bg2_ = ik.beta2_*(ik.gamma_*ik.gamma_) ; // (beta*gamma)^2
    ik.tau_ = ik.gamma_-1;
    ik.xi_ = xiBeta2(ik.beta2_, pathlen); // (K/2)(Z/A)(rho x / beta^2)
    ik.delta_ = densityCorrection(ik.bg2_); // density correction
    ik.sh_ = shellCorrection(ik.bg2_, ik.tau_); // shell correction
    return ik;
  }

  //Most probable energy loss from https://pdg.lbl.gov/2019/reviews/rpp2018-rev-passage-particles-matter.pdf
  double DetMaterial::mpvLoss(IonizationKinematics const& ik) const {
    static const double j = 0.200 ;
    double deltap = log(2.*e_mass_*ik.bg2_/_eexc) + log(ik.xi_/_eexc);
    deltap -= ik.beta2_ ;
    deltap += j ;
    deltap -= ik.delta_ + ik.sh_ ;
    deltap *= -ik.xi_ ; // This is the most probable energy loss
    return deltap;
  }

  //Unrestricted Bethe-Bloch MEAN ionization energy loss (PDG RPP eq. 34.5), NOT the most-probable value.
  //With xi == (K/2)(Z/A)(rho x / beta^2) as used throughout this class, the standard mean stopping power
  //  -dE/dx = K (Z/A)(1/beta^2) [ 0.5 ln(2 me c^2 beta^2 gamma^2 Tmax / I^2) - beta^2 - delta/2 - C/Z ]
  //multiplied by the traversed grammage rho*x becomes
  //  <dE> = xi [ ln(2 me c^2 beta^2 gamma^2 / I) + ln(Tmax / I) - 2 beta^2 - delta - 2 sh ],
  //where Tmax is the maximum single-collision energy transfer, delta the density-effect correction and sh the
  //shell correction (the same terms the MPV uses). Unlike the MPV this is additive in path
  //length, so integrating it over sub-steps of a decelerating track yields an unbiased mean.
  double DetMaterial::betheMeanLoss(IonizationKinematics const& ik, double mass) const {
    // maximum kinetic energy transferable to a free electron in a single collision (PDG RPP eq. 34.4)
    double Tmax  = 2.*e_mass_*ik.bg2_ / (1. + 2.*ik.gamma_*e_mass_/mass + (e_mass_/mass)*(e_mass_/mass)) ;
    double meanloss = log(2.*e_mass_*ik.bg2_/_eexc) + log(Tmax/_eexc) - 2.*ik.beta2_ - ik.delta_ - 2.*ik.sh_ ;
    meanloss *= -ik.xi_ ; // sign convention: energy loss is returned as a NEGATIVE energy change
    return meanloss;
  }

  DetMaterial::IonizationMoments DetMaterial::ionizationMoments(double mom, double pathlen, double mass) const {
    IonizationMoments im;
    if(mom>0.0){
      auto ik = ionizationKinematics(mom,pathlen,mass);
      im.xi_ = ik.xi_;
      im.mpv_ = mpvLoss(ik);
      //configured loss: see end of file for more information
      if(_elossmode == moyalmean)
        im.eloss_ = moyalMean(im.mpv_, im.xi_);
      else if(_elossmode == bethemean)
        im.eloss_ = betheMeanLoss(ik,mass);
      else
        im.eloss_ = im.mpv_;
      //Moyal variance, from https://reference.wolfram.com/language/ref/MoyalDistribution.html
      constexpr static double pisqrt2 = M_PI/M_SQRT2 ;
      double mrms = pisqrt2 * im.xi_;
      im.var_ = mrms*mrms;
    }
    return im;
  }

  double DetMaterial::ionizationEnergyLoss(double mom, double pathlen, double mass) const {
    return ionizationMoments(mom,pathlen,mass).eloss_;
  }

  double DetMaterial::ionizationEnergyLossBetheMean(double mom, double pathlen, double mass) const {
    if(mom>0.0)
      return betheMeanLoss(ionizationKinematics(mom,pathlen,mass),mass);
    else
      return 0.0;
  }

  double DetMaterial::maxEnergyTransfer(double mom, double mass) {
    double gamma = particleGamma(mom,mass);
    double bg2 = pow(particleBetaGamma(mom,mass),2);
    return 2.*e_mass_*bg2 / (1. + 2.*gamma*e_mass_/mass + (e_mass_/mass)*(e_mass_/mass));
  }

  double DetMaterial::ionizationEnergyLossGaussVar(double mom, double pathlen, double mass) const {
    if(mom>0.0){
      auto ik = ionizationKinematics(mom,pathlen,mass);
      return ik.xi_*maxEnergyTransfer(mom,mass)*(1.0 - 0.5*ik.beta2_);
    } else
      return 0.0;
  }

  double DetMaterial::ionizationEnergyLossMPV(double mom, double pathlen, double mass) const {
    if(mom>0.0)
      return mpvLoss(ionizationKinematics(mom,pathlen,mass));
    else
      return 0.0;
  }

  double DetMaterial::radiationEnergyLoss(double mom,double pathlen, double mass) const {
    // truncated average bremhsstrahlung radiation energy loss
    // Based on integrating the 'low-y' approximation of the brehms cross-section from 0 to ymax, using
    // equation 34.29 of the RPP 'Passage of particles through matter', Phys. Rev. D 110, 030001 (2024)
    double retval(0.0);
    static const double small(1e-3);
    if(fabs(mass-e_mass_)<small){ // crude test to select electrons; should be replaced by a propoer particle enum TODO
      retval = -mom*fabs(pathlen)*_erad;
    }
    return retval;
  }
  double DetMaterial::radiationEnergyLossVar(double mom,double pathlen, double mass) const {
    double retval(0.0);
    static const double small(1e-3);
    if(fabs(mass-e_mass_)<small){ // crude test to select electrons; should be replaced by a propoer particle enum TODO
      retval = mom*mom*fabs(pathlen)*_eradvar;
    }
    return retval;
  }


  //////////////////////////////////////////////////////////

  //// Calculate Moyal mean
  double DetMaterial::moyalMean(double deltap, double xi) const{
    //getting most probable energy loss, or mpv:
    double energylossmpv = fabs(deltap);

    //declare moyalsigma for sanity check
    double moyalsigma = xi;

    //forming the Moyal Mean

    //note: when this is moved to c++20, the eulergamma constant should be replaced by 'egamma_v' in #include <numbers>
    constexpr static double moyalmeanfactor = 0.57721566490153286 + M_LN2 ; //approximate Euler-Mascheroni (also known as gamma) constant (0.577...), see https://mathworld.wolfram.com/Euler-MascheroniConstant.html, added to log(2). This sum is used for the calculation of the closed-form Moyal mean below
    double mmean = energylossmpv + moyalsigma * moyalmeanfactor; //formula from https://reference.wolfram.com/language/ref/MoyalDistribution.html, see end of file for more information

    return -1.0 * mmean;
  }

  ////Calculate density correction for energy loss
  double DetMaterial::densityCorrection(double bg2) const {
    // density correction
    double x = 0;
    double delta = 0;
    x = log(bg2)/twoln10 ;
    if ( x < _x0 ) {
      if(_delta0 > 0) {
        delta = _delta0*pow(10.0,2*(x-_x0));
      }
      else {
        delta = 0.;
      }
    } else {
      delta = twoln10*x - _bigc;
      if ( x < _x1 )
        delta += _afactor * pow((_x1 - x), _mpower);
    }
    return delta;
  }

  //// Caluclate shell correction for energy loss
  double DetMaterial::shellCorrection(double bg2, double tau) const {
    double sh = 0;
    double x = 1;
    // shell correction
    if ( bg2 > bg2lim ) {
      //sh = 0. ;
      //x = 1. ;
      for (int k=0; k<=2; k++) {
        x *= bg2 ;
        sh += (*_shellCorrectionVector)[k]/x;
      }
    }
    else {
      //sh = 0. ;
      //x = 1. ;
      for (int k=0; k<2; k++) {
        x *= bg2lim ;
        sh += (*_shellCorrectionVector)[k]/x;
      }
      sh *= log(tau/_taul)/log(taulim/_taul);
    }
    return sh;
  }

  double DetMaterial::ionizationEnergyLossRMS(double mom,double pathlen,double mass) const {
    if(mom>0.0){
      //forming the Moyal RMS
      constexpr static double pisqrt2 = M_PI/M_SQRT2 ; //constant that is used to calculate the Moyal closed-form RMS: pi/sqrt(2), approx.
      return pisqrt2 * eloss_xi(mom, pathlen, mass) ; //from https://reference.wolfram.com/language/ref/MoyalDistribution.html
    } else {
      return 0.0 ;
    }
  }


  double DetMaterial::eloss_xi(double mom,double pathlen,double mass) const{
    double beta = particleBeta(mom,mass);
    return xiBeta2(beta*beta,pathlen);
  }

  void DetMaterial::print(ostream& os) const {
    os << "Material " << _name << endl;
  }

  void DetMaterial::printAll(ostream& os) const {
    os << "Material " << _name << " has properties : " << endl
      << "  Effective Z = " << _zeff << endl
      << "  Effective A = " << _aeff << endl
      << "  Density (g/mm^3) = " << _density*cm*cm*cm  << endl
      << "  Radiation Length (g/mm^2) = " << _radthick*cm*cm << endl
      << "  Interaction Length (g/mm^2) = " << _intLength << endl
      << "  Mean Ionization energy (MeV) = " << _eexc << endl;
  }


  // note the scaterring momentum here is hard-coded to the simplified Highland formula,
  // this should only be used as a reference, not as a real estimate of the scattering sigma!!!!!
  double DetMaterial::highlandSigma(double mom,double pathlen, double mass) const {
    if(mom>0.0){
      double radfrac = _invx0*fabs(pathlen);
      return 15*sqrt(radfrac)/(mom*particleBeta(mom,mass));
    } else
      return 1.0;
  }



  //Information about the Moyal Distribution Approx.:

  //The Moyal distribution is an approximation for the ionization energy loss distribution. Unlike the Landau distribution is provides a closed-form energy loss mean and RMS. Code above uses the closed-form Moyal RMS for RMS, and allows the option of choosing the closed-form Moyal mean for the total energy loss parameter, which utilizes the most probable energy loss function. The energy-loss parameter returned by ionizationEnergyLoss is toggled with the DetMaterial class member '_elossmode': 'mpv' (most probable value), 'moyalmean' (closed-form Moyal mean of the restricted loss), or 'bethemean'.
  //'bethemean' returns the unrestricted Bethe-Bloch MEAN (ionizationEnergyLossBetheMean): the full mean energy loss including the energy carried away by energetic delta-rays. The Moyal/MPV values track only the locally-deposited (restricted) loss, whose dE/dx saturates at the Fermi plateau; the unrestricted mean keeps rising (the relativistic rise), so for a thick absorber it is the correct estimate of the momentum the particle actually loses. It is additive in path length (integrable over sub-steps), whereas the MPV is not. See PDG RPP 'Passage of particles through matter' eqs. 34.4-34.5.
  //reference for Moyal dist.: Theory of Ionization Fluctuation by J. E. Moyal, Phil. Mag. 46 (1955) 263
  //more useful references: https://reference.wolfram.com/language/ref/MoyalDistribution.html, http://www.stat.rice.edu/~dobelman/textfiles/DistributionsHandbook.pdf, and https://arxiv.org/pdf/1702.06655.pdf
  //Radiative energy loss effects for electrons are handled in dedicated functions, independent of the Moyal (ionization) energy loss functions.
  //Useful reference which expands on this (sections 2.2, 2.3): Matthews, J. L., D. J. S. Findlay, and R. O. Owens. "The distribution of electron energy losses in thin absorbers." Nuclear Instruments and Methods 180.2-3 (1981): 573-579.

}
