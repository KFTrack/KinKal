#ifndef KinKal_MaterialScale_hh
#define KinKal_MaterialScale_hh
//
//  Scale factors applied separately to the ionization and the radiation (bremsstrahlung) energy loss and their variances
//  (straggling), and to the multiple scattering angle variance, of an ElementXing (see ElementXing::materialEffects).
//  These allow corrections that depend on the whole track rather than on a single element crossing. Both energy loss
//  distributions are non-Gaussian, and their per-crossing moments don't add over many thin crossings: the ionization most
//  probable loss and width (Landau), the scattering width, and the truncated bremsstrahlung mean and variance (whose
//  per-crossing variance scales as the square of the path length) all differ from the sums of the per-crossing values.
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
    double radiation_eloss_ = 1.0; // scale of the radiation (bremsstrahlung) energy loss
    double radiation_elossvar_ = 1.0; // scale of the radiation energy loss variance
    double scatvar_ = 1.0; // scale of the multiple scattering angle variance
    bool isDefault() const { return ionization_eloss_ == 1.0 && ionization_elossvar_ == 1.0 &&
      radiation_eloss_ == 1.0 && radiation_elossvar_ == 1.0 && scatvar_ == 1.0; }
  };
  inline std::ostream& operator <<(std::ostream& ost, MaterialScale const& mscale) {
    ost << "MaterialScale ionization eloss " << mscale.ionization_eloss_ << " var " << mscale.ionization_elossvar_
      << " radiation eloss " << mscale.radiation_eloss_ << " var " << mscale.radiation_elossvar_ << " scatvar " << mscale.scatvar_;
    return ost;
  }
}
#endif
