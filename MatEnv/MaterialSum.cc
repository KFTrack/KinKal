#include "KinKal/MatEnv/MaterialSum.hh"
#include <cmath>
#include <algorithm>
namespace MatEnv {
  void MaterialSum::add(DetMaterial const& dmat, double mom, double pathlen, double mass) {
    if(mom <= 0.0) return;
    ++nxing_;
    auto im = dmat.ionizationMoments(mom,pathlen,mass);
    xi_ += im.xi_;
    if(im.xi_ > 0.0) xilnxi_ += im.xi_*std::log(im.xi_);
    mpv_ -= im.mpv_; // losses as positive values
    eloss_ -= im.eloss_;
    elossvar_ += im.var_;
    scatvar_ += dmat.scatterAngleVar(mom,pathlen,mass);
    double chic2 = dmat.scatterChic2(mom,pathlen,mass);
    chic2_ += chic2;
    chic2lnchia2_ += chic2*std::log(dmat.scatterChia2(mom,mass));
    double scatfrac = dmat.scatterFraction();
    chic2F_ += chic2*scatfrac;
    fmin_ = std::min(fmin_,scatfrac);
    fmax_ = std::max(fmax_,scatfrac);
  }

  double MaterialSum::landauMPV() const {
    // sum_i xi_i ln(xi_T/xi_i) = xi_T ln(xi_T) - sum_i xi_i ln(xi_i)
    return xi_ > 0.0 ? mpv_ + xi_*std::log(xi_) - xilnxi_ : mpv_;
  }

  double MaterialSum::chia2() const {
    return chic2_ > 0.0 ? std::exp(chic2lnchia2_/chic2_) : 0.0;
  }

  double MaterialSum::scatterFraction() const {
    if(chic2_ <= 0.0) return 0.0;
    return fmin_ == fmax_ ? fmin_ : chic2F_/chic2_;
  }

  double MaterialSum::scatterVar() const {
    double scatfrac = scatterFraction();
    if(chic2_ <= 0.0 || scatfrac >= 1.0) return 0.0;
    return DetMaterial::lynchDahlVar(chic2_,chia2(),scatfrac);
  }
}
