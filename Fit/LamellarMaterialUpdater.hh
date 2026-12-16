#ifndef KinKal_LamellarMaterialUpdater_hh
#define KinKal_LamellarMaterialUpdater_hh
//
//  TrackUpdater implementing track-level corrections for the non-additive effects of a material divided into many thin
//  layers (lamellae), such as the straws of a tracker (see TrackUpdater.hh and Detector/LamellarMaterialScale.hh).
//  The ionization energy loss (Landau) and multiple scattering distributions of many thin layers don't add:
//  the most probable loss, its width, and the scattering width of the total are not the sums of the per-layer values.
//  This updater sums the material of the selected crossings of the track (MatEnv::MaterialSum), and computes the
//  factors scaling the per-crossing values so that their sums equal the values for the total material:
//
//   ionization_eloss_    = E_T / sum_i E_i,  E_T = MPV_T + k_loc xi_T,  MPV_T = sum_i [MPV_i + xi_i ln(xi_T/xi_i)]  (Landau convolution)
//   ionization_elossvar_ = (k_w xi_T)^2 / sum_i Var_i
//   scatvar_             = sigma^2_LD(total) / sum_i sigma^2_LD(i)
//
//  where xi is the Landau width parameter (DetMaterial::eloss_xi), MPV_i, E_i and Var_i the per-crossing ionization most
//  probable value, configured energy loss and variance, and sigma^2_LD the Lynch-Dahl scattering variance, with the total
//  material described by the Lynch-Dahl mixture rule (see MatEnv/MaterialSum.hh), all with the same scattering fraction
//  F (MatEnv::DetMaterialConfig::scatterfrac_). k_loc = 0 gives the total-thickness MPV, k_loc = 0.5772+ln2 the total-thickness Moyal mean, k_loc = 0.62
//  the mean of a Gaussian fit to the Landau core; k_w = 1.72 is the sigma of that fit (FWHM = 4.02 xi).
//  The (truncated) radiation energy loss mean and variance are additive, so are not scaled.
//
//  The scale is stored as a SCALE (LamellarMaterialScale or a subclass) payload in the track's copy of the meta-iteration
//  configuration; the ElementXings that read that payload type (ElementXing::findMaterialScale<SCALE>) apply it.
//  If fewer than minxings_ crossings are selected the scale is the default (no scaling).
//  Subclasses select the crossings by overriding materialXings; by default all active crossings with material are used.
//
#include "KinKal/Fit/TrackUpdater.hh"
#include "KinKal/Fit/LamellarMaterialUpdaterConfig.hh"
#include "KinKal/Fit/Track.hh"
#include "KinKal/Fit/MetaIterConfig.hh"
#include "KinKal/Detector/ElementXing.hh"
#include "KinKal/Detector/MaterialXing.hh"
#include "KinKal/Detector/LamellarMaterialScale.hh"
#include "KinKal/MatEnv/MaterialSum.hh"
#include <cmath>
#include <iostream>
#include <vector>
namespace KinKal {
  // summary of the selected layered material crossed by a track
  struct LamellarMaterialSummary {
    unsigned nxings_ = 0; // number of selected element crossings
    MatEnv::MaterialSum matsum_; // sums over the material crossings of the selected element crossings
    double totalScatterVar() const { return matsum_.scatterVar(); } // Lynch-Dahl variance of the total
  };

  template <class KTRAJ, class SCALE=LamellarMaterialScale> class LamellarMaterialUpdater : public TrackUpdater<KTRAJ> {
    public:
      using EXING = ElementXing<KTRAJ>;
      explicit LamellarMaterialUpdater(LamellarMaterialUpdaterConfig const& config) : config_(config) {}
      void update(Track<KTRAJ> const& track, MetaIterConfig& miconfig) const override;
      // sum the selected material of the track and compute the scale; also used for diagnostics
      SCALE materialScale(Track<KTRAJ> const& track, MetaIterConfig const& miconfig, LamellarMaterialSummary& summary) const;
      // the scale for a given material summary
      static SCALE materialScale(LamellarMaterialSummary const& summary, LamellarMaterialUpdaterConfig const& config);
      auto const& config() const { return config_; }
    protected:
      // select an element crossing: return its material crossings, or nullptr to skip it. buffer can hold material
      // crossings computed for the selection (for instance for a crossing not yet updated). The default selects active crossings
      virtual MaterialXingCol const* materialXings(EXING const& exing, MetaIterConfig const& miconfig, MaterialXingCol& buffer) const;
    private:
      LamellarMaterialUpdaterConfig config_;
  };

  template <class KTRAJ, class SCALE> MaterialXingCol const* LamellarMaterialUpdater<KTRAJ,SCALE>::materialXings(EXING const& exing,
      MetaIterConfig const&, MaterialXingCol&) const {
    return exing.active() ? &exing.matXings() : nullptr;
  }

  template <class KTRAJ, class SCALE> SCALE LamellarMaterialUpdater<KTRAJ,SCALE>::materialScale(LamellarMaterialSummary const& summary, LamellarMaterialUpdaterConfig const& config) {
    SCALE scale;
    auto const& ms = summary.matsum_;
    if(summary.nxings_ >= config.minxings_ && ms.xi() > 0.0){
      if(ms.sumELoss() > 0.0)
        scale.ionization_eloss_ = (ms.landauMPV() + config.kloc_*ms.xi())/ms.sumELoss();
      if(ms.sumELossVar() > 0.0)
        scale.ionization_elossvar_ = std::pow(config.kwidth_*ms.xi(),2)/ms.sumELossVar();
      double totscat = summary.totalScatterVar();
      if(ms.sumScatterVar() > 0.0 && totscat > 0.0)
        scale.scatvar_ = totscat/ms.sumScatterVar();
    }
    return scale;
  }

  template <class KTRAJ, class SCALE> SCALE LamellarMaterialUpdater<KTRAJ,SCALE>::materialScale(Track<KTRAJ> const& track,
      MetaIterConfig const& miconfig, LamellarMaterialSummary& summary) const {
    summary = LamellarMaterialSummary();
    MaterialXingCol buffer;
    for(auto const& exing : track.exings()){
      buffer.clear();
      auto const* mxings = materialXings(*exing,miconfig,buffer);
      if(mxings == nullptr || mxings->empty()) continue;
      ++summary.nxings_;
      auto const& ref = exing->referenceTrajectory();
      double mom = ref.momentum(), mass = ref.mass();
      for(auto const& mx : *mxings) summary.matsum_.add(mx.dmat_,mom,mx.plen_,mass);
    }
    return materialScale(summary,config_);
  }

  template <class KTRAJ, class SCALE> void LamellarMaterialUpdater<KTRAJ,SCALE>::update(Track<KTRAJ> const& track, MetaIterConfig& miconfig) const {
    LamellarMaterialSummary summary;
    auto scale = materialScale(track,miconfig,summary);
    // always replace, so that a default scale resets any previous one
    miconfig.replaceUpdater(scale);
    if(config_.diag_ > 0){
      auto const& ms = summary.matsum_;
      std::cout << "LamellarMaterialUpdater meta-iteration temperature " << miconfig.temperature() << " nxings " << summary.nxings_
        << " xi_T " << ms.xi() << " sum MPV " << ms.sumMPV() << " MPV corr " << ms.landauMPV()-ms.sumMPV() << " sum Eloss " << ms.sumELoss()
        << " sum Var " << ms.sumELossVar() << " sum scatvar " << ms.sumScatterVar() << " total scatvar " << summary.totalScatterVar()
        << " F " << ms.scatterFraction() << " : " << static_cast<LamellarMaterialScale const&>(scale) << std::endl;
    }
  }
}
#endif
