#ifndef KinKal_MaterialScale_hh
#define KinKal_MaterialScale_hh
//
//  Scale factors applied to the ionization energy loss and its variance (straggling), and to the multiple scattering
//  angle variance, of an ElementXing (see ElementXing::materialEffects). These allow corrections that depend on the
//  whole track rather than on a single element crossing. The ionization loss (Landau) and scattering distributions are
//  non-Gaussian, and their per-crossing moments don't add over many thin crossings: the most probable ionization loss
//  and its width, and the scattering width, all differ from the sums of the per-crossing values.
//  The truncated radiation (bremsstrahlung) energy loss mean and variance are additive over crossings (photon emission
//  below the cutoff is a compound Poisson process), so they aren't scaled.
//  The default (all 1) leaves the material effects unchanged.
//  It is typically computed per track by a TrackUpdater (see Fit/TrackUpdater.hh) and passed to the xings as a
//  payload in that track's copy of the MetaIterConfig. Subclasses of MaterialScale (with no extra content) can be used
//  as distinct payload types, so that different ElementXing types can receive different scales.
//
#include <ostream>
namespace KinKal {
  struct MaterialScale {
    double ionization_eloss_ = 1.0; // scale of the ionization energy loss
    double ionization_elossvar_ = 1.0; // scale of the ionization energy loss variance
    double scatvar_ = 1.0; // scale of the multiple scattering angle variance
    bool isDefault() const { return ionization_eloss_ == 1.0 && ionization_elossvar_ == 1.0 && scatvar_ == 1.0; }
  };
  inline std::ostream& operator <<(std::ostream& ost, MaterialScale const& mscale) {
    ost << "MaterialScale ionization eloss " << mscale.ionization_eloss_ << " var " << mscale.ionization_elossvar_
      << " scatvar " << mscale.scatvar_;
    return ost;
  }
}
#endif
