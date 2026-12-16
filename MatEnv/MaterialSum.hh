#ifndef MatEnv_MaterialSum_hh
#define MatEnv_MaterialSum_hh
//
//  Sum the material effects of a set of material crossings (pieces of material traversed in sequence by a particle, or a
//  mixture), and compute the properties of the total, which differ from the sums of the per-crossing values for the
//  non-additive quantities:
//
//   - the most probable ionization energy loss of the total (Landau convolution: the widths xi add, the MPV shifts)
//     MPV_T = sum_i [MPV_i + xi_i ln(xi_T/xi_i)],  xi_T = sum_i xi_i
//   - the Lynch-Dahl (NIM B58 (1991) 6) Gaussian scattering variance of the total, using the Lynch-Dahl mixture rule
//     chi_c^2_T = sum_i chi_c^2_i,  ln chi_a^2_T = sum_i chi_c^2_i ln chi_a^2_i / chi_c^2_T
//     with the scattering fraction F of the materials (DetMaterialConfig::scatterfrac_, common to all materials; if the
//     materials have different F, the chi_c^2-weighted mean is used, which does not depend on the order of the crossings;
//     a common F is returned exactly, as the fit is sensitive to rounding of 1-F)
//
//  The sums of the per-crossing values (configured ionization energy loss, its variance and the scattering variance)
//  are also provided, so that per-crossing values can be scaled to the total.  Energy losses are stored as POSITIVE values
//  (unlike DetMaterial, which returns negative energy changes).  The particle is assumed to have the same momentum
//  in all crossings.
//
#include "KinKal/MatEnv/DetMaterial.hh"
namespace MatEnv {
  class MaterialSum {
    public:
      // add a crossing of the given material with the given path length (mm), for a particle of the given momentum and mass
      void add(DetMaterial const& dmat, double mom, double pathlen, double mass);
      unsigned nXings() const { return nxing_; }
      // sum of Landau width parameters xi (MeV)
      double xi() const { return xi_; }
      // sums of the per-crossing ionization MPV, configured energy loss (see DetMaterial::elossMode) (MeV) and variance (MeV^2)
      double sumMPV() const { return mpv_; }
      double sumELoss() const { return eloss_; }
      double sumELossVar() const { return elossvar_; }
      // sum of the per-crossing scattering angle variances (DetMaterial::scatterAngleVar)
      double sumScatterVar() const { return scatvar_; }
      // most probable ionization energy loss of the total (MeV)
      double landauMPV() const;
      // Lynch-Dahl scattering parameters, scattering fraction and Gaussian (planar) variance of the total
      double chic2() const { return chic2_; }
      double chia2() const;
      double scatterFraction() const;
      double scatterVar() const;
    private:
      unsigned nxing_ = 0;
      double xi_ = 0.0, xilnxi_ = 0.0; // sum xi_i, sum xi_i ln(xi_i)
      double mpv_ = 0.0, eloss_ = 0.0, elossvar_ = 0.0;
      double scatvar_ = 0.0;
      double chic2_ = 0.0, chic2lnchia2_ = 0.0, chic2F_ = 0.0; // Lynch-Dahl mixture sums
      double fmin_ = 1.0, fmax_ = 0.0; // range of the material scattering fractions
  };
}
#endif
