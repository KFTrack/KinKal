#ifndef KinKal_TrackUpdater_hh
#define KinKal_TrackUpdater_hh
//
//  Interface for updaters that depend on the state of the whole track, rather than on a single effect.
//  A TrackUpdater is added to a meta-iteration of the schedule as
//    miconfig.addUpdater(std::any(TrackUpdater<KTRAJ>::PTR(std::make_shared<MyUpdater>(...))));
//  (the std::any must hold exactly TrackUpdater<KTRAJ>::PTR, the shared pointer to the const base class).
//  At the start of that meta-iteration, before its first iteration, Track::fit calls update with the track, in the state
//  (and fitStatus) reached at the end of the previous meta-iteration (or the seed state for the first meta-iteration of a
//  new fit), and
//  with this track's own copy of the meta-iteration configuration. update can add payloads to that copy (addUpdater or
//  replaceUpdater), which the effects then find (MetaIterConfig::findUpdater) in their updateState calls in that meta-iteration.
//  The payloads are thus fixed during the meta-iteration, and lag the track state by one meta-iteration.
//  The updater object is shared by all the tracks using the configuration: it must be stateless (update is const), and
//  all the per-track results must be stored in the configuration copy. An exception thrown by update fails the fit, with
//  the exception message as the status comment.
//
#include "KinKal/Fit/MetaIterConfig.hh"
#include <memory>
namespace KinKal {
  template <class KTRAJ> class Track;
  template <class KTRAJ> class TrackUpdater {
    public:
      using PTR = std::shared_ptr<const TrackUpdater<KTRAJ>>;
      virtual ~TrackUpdater() = default;
      virtual void update(Track<KTRAJ> const& track, MetaIterConfig& miconfig) const = 0;
  };
}
#endif
