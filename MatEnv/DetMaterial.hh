// File and Version Information:
//      $Id: DetMaterial.hh,v 1.35 2008/07/21 23:33:11 brownd Exp $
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
//           Orion Ning, 01/12/21
//------------------------------------------------------------------------------
#ifndef DETECTORMATERIAL_HH
#define DETECTORMATERIAL_HH
//
//  Babar includes
//
#include "KinKal/MatEnv/MtrPropObj.hh"
#include <iostream>
#include <string>
#include <vector>
#include <math.h>
#include <algorithm>
#include <memory>

namespace MatEnv {
  struct DetMaterialConfig;
  class DetMaterial{
    public:
 //Energy Loss model: choose 'mpv' for the Most Probable Energy Loss, 'moyalmean' for the (restricted) mean
 //calculated via the Moyal Distribution approximation, or 'bethemean' for the unrestricted Bethe-Bloch mean
 //(the full mean loss including energy carried off by delta-rays); see end of file for more information
      enum energylossmode {mpv=0, moyalmean, bethemean};
      //
      //  Constructor
      // new style
      DetMaterial(const char* detName, const MtrPropObj* detMtrProp, DetMaterialConfig const& dmconf);

      ~DetMaterial();
      //
      //  Access
      //
      std::string const& name() const {return _name;}

      //
      //  comparison function
      //
      bool operator == (const DetMaterial& other) const {
        return _name == other._name; }

      // total energy loss (ionization and radiation) and variance
      double energyLoss(double mom,double pathlen,double mass) const;
      double energyLossVar(double mom,double pathlen,double mass) const;
      double energyLossRMS(double mom,double pathlen,double mass) const {
        return sqrt(energyLossVar(mom,pathlen,mass));
      }

      // all the ionization energy loss moments of a crossing, computed together (the kinematic terms are shared).
      // Energy losses are negative energy changes, as for the individual functions below
      struct IonizationMoments {
        double xi_ = 0.0; // Landau width parameter (MeV)
        double mpv_ = 0.0; // most probable energy loss
        double eloss_ = 0.0; // energy loss in the configured mode (see elossMode)
        double var_ = 0.0; // energy loss variance (Moyal RMS^2, MeV^2)
      };
      IonizationMoments ionizationMoments(double mom,double pathlen,double mass) const;
      // ionization energy loss functions using closed-form Moyal calculations, see end of DetMaterial.cc for more information
      double ionizationEnergyLoss(double mom,double pathlen,double mass) const;
      // most probable value of energy loss
      double ionizationEnergyLossMPV(double mom,double pathlen,double mass) const;
      // unrestricted Bethe-Bloch MEAN ionization energy loss (the full mean, including the energy carried off by
      // energetic delta-rays; PDG RPP eq. 34.5). Unlike ionizationEnergyLossMPV it is additive in path length, so
      // integrating it over sub-steps of a decelerating track gives an unbiased mean. Selected by elossmode==bethemean.
      double ionizationEnergyLossBetheMean(double mom,double pathlen,double mass) const;
      double ionizationEnergyLossRMS(double mom,double pathlen,double mass) const;
      // Bohr ionization energy-loss variance xi Tmax (1 - beta^2/2), the second moment of the knock-on electron spectrum (PDG RPP eq. 34.9),
      // additive in path length like ionizationEnergyLossBetheMean.  It is the variance of the loss, not the width of its core: the
      // distribution keeps a tail even in thick absorbers, so its central 68% is narrower.  Tmax is that of a heavy particle (maxEnergyTransfer)
      double ionizationEnergyLossGaussVar(double mom,double pathlen,double mass) const;
      // maximum kinetic energy transferable to a free electron in a single collision by a heavy particle (PDG RPP eq. 34.4); for an electron
      // the largest transfer is half its kinetic energy, which this doesn't describe
      static double maxEnergyTransfer(double mom,double mass);
      double ionizationEnergyLossVar(double mom,double pathlen,double mass) const {
        double elrms = ionizationEnergyLossRMS(mom,pathlen,mass);
        return elrms*elrms;
      }
      // radiation (brehmsstrahlung) energy loss calculation. This is relevant only for electrons
      //
      double radiationEnergyLoss(double mom,double pathlen, double mass) const;
      double radiationEnergyLossVar(double mom,double pathlen, double mass) const;
      // Single Gaussian approximation
      double scatterAngleVar(double mom,double pathlen,double mass) const;
      double scatterAngleRMS(double mom,double pathlen,double mass) const {
        return sqrt(scatterAngleVar(mom,pathlen,mass));
      }
      // Lynch-Dahl (NIM B58 (1991) 6) scattering parameters: the characteristic angle^2 chi_c^2 (linear in path length)
      // and the screening angle^2 chi_a^2. A mixture of materials (or a sequence of crossings) is described by
      // chi_c^2 = sum_i chi_c^2_i, ln chi_a^2 = sum_i chi_c^2_i ln chi_a^2_i / chi_c^2 (see MaterialSum)
      double scatterChic2(double mom,double pathlen,double mass) const;
      double scatterChia2(double mom,double mass) const;
      // Lynch-Dahl Gaussian variance for the given chi_c^2, chi_a^2 and scattering fraction
      static double lynchDahlVar(double chic2, double chia2, double scatfrac);

      double highlandSigma(double mom,double pathlen, double mass) const;

      static double particleEnergy(double mom,double mass) {
        return sqrt(pow(mom,2)+pow(mass,2)); }

      static double particleMomentum(double energy,double mass) {
        return sqrt(particleMom2(energy,mass)); }

      static double particleMom2(double energy,double mass)  {
        return std::max(pow(energy,2)-pow(mass,2),0.0); }

      static double particleBeta(double mom,double mass) {
        return mom/particleEnergy(mom,mass); }

      static double particleGamma(double mom,double mass)  {
        return particleEnergy(mom,mass)/mass; }

      static double particleKinEnergy(double E, double mass)  {
        return E - mass; }

      static double particleBetaGamma(double mom,double mass) {
        return mom/mass; }

      //
      //  functions used to compute energy loss
      //
      // Landau width parameter xi = (K/2)(Z/A)(rho x / beta^2) (MeV)
      double eloss_xi(double mom,double pathlen,double mass) const;
      double densityCorrection(double bg2) const;
      double shellCorrection(double bg2, double tau) const;
      double moyalMean(double deltap, double xi) const;
    protected:
      // kinematic terms shared by the ionization energy loss functions
      struct IonizationKinematics {
        double beta2_, gamma_, bg2_, tau_, xi_, delta_, sh_;
      };
      IonizationKinematics ionizationKinematics(double mom,double pathlen,double mass) const;
      double xiBeta2(double beta2, double pathlen) const { return _dgev*_za*_density*fabs(pathlen)/beta2; } // Landau xi given beta^2
      double mpvLoss(IonizationKinematics const& ik) const; // most probable loss (negative)
      double betheMeanLoss(IonizationKinematics const& ik, double mass) const; // unrestricted Bethe-Bloch mean loss (negative)
      static double maxEnergyTransfer(double bg2, double gamma, double mass); // maxEnergyTransfer from (beta gamma)^2 and gamma
      //
      //  Constants used in material calculations
      //
      static double _dgev; // energy characterizing energy loss
      static const double _alpha; // fine structure constant
      energylossmode _elossmode;
      double _scatterfrac; // fraction of scattering distribution to include in RMS
      double _erad; // bremsstrahlong fractional energy loss scale (uses the mean cutoff)
      double _eradvar; // bremsstrahlong fractional energy loss variance scale, linear in path length (uses the variance cutoff)
      //
      //  Specific data for this material
      //
      std::string _name;
      double _za; // ratio atomic number to atomic weight
      double _zeff; // effective Z of our material
      double _aeff; // effective Z of our material
      double _radthick; // radiation thickness in g/cm**2
      double _intLength; // ineraction length from MatMtrObj in g/cm**2
      double _eexc; // mean ionization energy loss for new e_loss routine
      double _x0; /*  The following specify parameters for energy loss. see
                      Sternheimer etal,'Atomic Data and
                      Nuclear Data Tables', 1984 (40) 267 */
      double _x1;
      double _delta0;
      double _afactor;
      double _mpower;
      double _bigc;
      double _density;

      int _noem;
      std::vector< double >* _shellCorrectionVector;
      double _taul;

      // cached values to speed calculations
      double _invx0;
      double _chic2;
      double _chia2_1;
      double _chia2_2;

    public:
      // baseic accessors
      double ZA()const {return _za;}
      double zeff() const { return _zeff;}
      double aeff() const { return _aeff;}
      double radiationLength()const {return _radthick;}
      double intLength()const {return _intLength;}
      double eexc() const { return _eexc; }
      double X0()const {return _x0;}
      double X1()const {return _x1;}
      double delta0()const {return _delta0;}
      double aFactor()const {return _afactor;}
      double mPower()const {return _mpower;}
      double bigC()const {return _bigc;}
      double density()const {return _density;}
      double inverseX0() const { return _invx0; }
      // returns fraction of radiation lengths traversed for a given
      // physical distance through this material
      double radiationFraction(double pathlen) const {
        return _density*pathlen/_radthick; }
      void print(std::ostream& os) const;
      void printAll(std::ostream& os ) const;

      // ionization energy loss mode in effect for this material (per-material if the
      // material specified one, otherwise the global DetMaterialConfig default)
      energylossmode elossMode() const { return _elossmode; }
      // parameters used in ionization energy loss randomization
      // scattering parameter
      double scatterFraction() const { return _scatterfrac;}
      static constexpr double e_mass_ = 5.10998910E-01; // electron mass in MeVC^2
  };

  struct DetMaterialConfig {
    DetMaterial::energylossmode elossmode_ = DetMaterial::moyalmean; // ionization energy loss mode
    // Lynch-Dahl (NIM B58 (1991) 6) scattering fraction F: the fraction of the scattering angle distribution described by the
    // Gaussian variance. It describes the fit's treatment of the scattering tail, not the material, so a single value is used
    // for all materials. This also makes the Lynch-Dahl variance of a mixture of materials (MaterialSum) unambiguous.
    double scatterfrac_ = 0.9999999;
    // electron Brehmsstrahlung photon energy fraction cutoffs (y = k/E < ymax) used for the truncated radiation energy
    // loss mean and variance. They can differ: the effective cutoff applied by track reconstruction (radiation that
    // the fit absorbs vs. radiation that produces a kink and is rejected or fit separately) is not a sharp cut in y,
    // so it affects the different moments of the photon spectrum differently.
    double ebrehmsfrac_mean_ = 0.04; // cutoff for the mean radiation energy loss
    double ebrehmsfrac_var_ = 0.04; // cutoff for the radiation energy loss variance
  };

}
#endif

