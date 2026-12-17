#ifndef KinKal_LamellarMaterialScale_hh
#define KinKal_LamellarMaterialScale_hh
//
//  Scale factors for the non-additive effects of a material divided into many thin layers (lamellae), such as the walls,
//  gas and wires of the straws crossed by a track. They scale the ionization energy loss and its variance (straggling),
//  and the multiple scattering angle variance, of each ElementXing (see ElementXing::materialEffects), so that the sums
//  over the layers reproduce the effects of the total material. The ionization loss (Landau) and scattering distributions
//  are non-Gaussian, and their per-layer moments don't add: the most probable ionization loss and its width, and the
//  scattering width, of the total all differ from the sums of the per-layer values. The correction depends on the whole
//  set of layers crossed by the track, not on a single crossing.
//  The truncated radiation (bremsstrahlung) energy loss mean and variance are additive over layers (photon emission
//  below the cutoff is a compound Poisson process), so they aren't scaled.
//  The default (all 1) leaves the material effects unchanged.
//  This object is typically computed per track by a LamellarMaterialUpdater (see Fit/LamellarMaterialUpdater.hh) and passed to
//  the xings as a payload in that track's copy of the MetaIterConfig. Subclasses of LamellarMaterialScale (with no extra
//  content) can be used as distinct payload types, so that different ElementXing types (different layered materials)
//  can receive different scales.
//
#include <ostream>
namespace KinKal {
  struct LamellarMaterialScale {
    double ionization_eloss_ = 1.0; // scale of the ionization energy loss
    double ionization_elossvar_ = 1.0; // scale of the ionization energy loss variance
    double scatvar_ = 1.0; // scale of the multiple scattering angle variance
    bool isDefault() const { return ionization_eloss_ == 1.0 && ionization_elossvar_ == 1.0 && scatvar_ == 1.0; }
  };
  inline std::ostream& operator <<(std::ostream& ost, LamellarMaterialScale const& mscale) {
    ost << "LamellarMaterialScale ionization eloss " << mscale.ionization_eloss_ << " var " << mscale.ionization_elossvar_
      << " scatvar " << mscale.scatvar_;
    return ost;
  }
}
#endif
