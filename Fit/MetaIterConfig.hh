#ifndef KinKal_MetaIterConfig_hh
#define KinKal_MetaIterConfig_hh
//
// struct to define a single meta-iteration of the KKTrk fit.  Each meta-iteration configuration is held
// constant until the algebraic iteration implicit in the extended Kalman fit methodology converges.
//
#include "KinKal/General/RefPieceStrategy.hh"
#include <vector>
#include <any>
#include <ostream>
#include <typeinfo>
#include <iomanip>
namespace KinKal {
  class MetaIterConfig {
    public:
      MetaIterConfig() : temp_(0.0) {}
      MetaIterConfig(double temp) : temp_(temp) {}
      // add updater
      void addUpdater(std::any const& updater) { updaters_.push_back(updater); }
      // replace any existing updater of this type with the given one (or add it if there is none)
      template<class UPDATER> void replaceUpdater(UPDATER const& updater);
      // set how hits and material crossings choose their reference trajectory piece
      void setHitRefPiece(RefPieceStrategy strategy) { hitref_ = strategy; }
      void setXingRefPiece(RefPieceStrategy strategy) { xingref_ = strategy; }
      // maximum number of piece moves in a DOCA closest-approach search
      void setMaxPieceIter(unsigned maxiter) { maxpieceiter_ = maxiter; }
      // accessors
      double temperature() const { return temp_; } // dimensionless parameter interpreted Additively, scaled by the relevant parameter error
      double varianceScale() const { return (1.0+temp_)*(1.0+temp_); } // variance scaling factor
      size_t nUpdaters() const { return updaters_.size(); }
      std::vector<std::any> const& updaters() const { return updaters_; }
      RefPieceStrategy hitRefPiece() const { return hitref_; }
      RefPieceStrategy xingRefPiece() const { return xingref_; }
      unsigned maxPieceIter() const { return maxpieceiter_; }
      // closest-approach maxiter for hits and material crossings: 0 for TOCA (stay on the hint piece), maxPieceIter() for DOCA
      unsigned hitPieceIter() const { return hitref_ == RefPieceStrategy::TOCA ? 0 : maxpieceiter_; }
      unsigned xingPieceIter() const { return xingref_ == RefPieceStrategy::TOCA ? 0 : maxpieceiter_; }
      // find a particular updater: note that at most 1 of a type is allowed for a given meta-iteration
      template<class UPDATER> const UPDATER* findUpdater() const;
    private:
      double temp_; // 'temperature' to use in the simulated annealing (dimensionless, roughly equivalent to 'sigma')
      RefPieceStrategy hitref_ = RefPieceStrategy::DOCA; // reference piece strategy for hits
      RefPieceStrategy xingref_ = RefPieceStrategy::DOCA; // reference piece strategy for material crossings
      unsigned maxpieceiter_ = 10; // maximum number of piece moves in a DOCA closest-approach search
      // payload for effects needing special updating; specific Effect subclasses can find their particular updater inside the vector
      std::vector<std::any> updaters_;
  };
  template<class UPDATER> const UPDATER* MetaIterConfig::findUpdater() const {
    const UPDATER* retval(nullptr);
    for(auto const& updater : updaters_){
      auto const* myupdater = std::any_cast<UPDATER>(&updater);
      if(myupdater != 0){
        char line[100];
        if(retval != nullptr){
          snprintf(line,100,"Multiple Updaters of type %s found",typeid(UPDATER).name());
          throw std::invalid_argument(line);
        }
        retval = myupdater;
      }
    }
    return retval;
  }
  template<class UPDATER> void MetaIterConfig::replaceUpdater(UPDATER const& updater) {
    std::erase_if(updaters_,[](std::any const& upd){ return std::any_cast<UPDATER>(&upd) != nullptr; });
    updaters_.emplace_back(updater);
  }
  std::ostream& operator <<(std::ostream& os, MetaIterConfig const& miconfig );
}
#endif
