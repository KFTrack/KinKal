#ifndef KinKal_LamellarMaterialUpdaterConfig_hh
#define KinKal_LamellarMaterialUpdaterConfig_hh
//
//  Configuration of a LamellarMaterialUpdater (see LamellarMaterialUpdater.hh), which scales the non-additive effects of
//  a material divided into many thin layers
//
namespace KinKal {
  struct LamellarMaterialUpdaterConfig {
    double kloc_ = 0.62; // total ionization energy loss WRT the total-thickness MPV, in units of xi_T (Landau core mean computed over +- 2 kwidth around MPV )
    double kwidth_ = 1.72; // total ionization energy loss sigma, in units of xi_T (Landau core sigma = FWHM 4.02 xi / 2.355)
    unsigned minxings_ = 5; // minimum number of selected crossings to scale
    int diag_ = 0; // diagnostic print level
  };
}
#endif
