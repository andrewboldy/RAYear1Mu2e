//----------------------------------------------------------------------------------
//
// ProductionFoilTruthRecoMatch_module.cc
//
// Purpose:
//   Audit saved reconstructed intersections on each selected electron's MC
//   production foil. The module reads existing KalSeeds and truth associations,
//   resolves a unique birth foil using the stopping-target geometry, and counts
//   stored ST_Foils records with that exact foil index.
//
// Selection and matching:
//   A selected track has reconstructed electron hypothesis and downstream
//   tracker direction. Truth resolution is a separate requirement for evaluating
//   its production-foil match. Fit quality is recorded for diagnosis.
//   Raw matches retain all saved entries on the production foil; usable matches
//   additionally require an in-bounds entry that is not marked as a gap.
//
// Output conventions:
//   events  -> one row per event, with aligned pft_* vectors for all input tracks
//   summary -> aggregate counts written when endJob is reached
//   runs    -> aggregate counts for each processed run in this job
//   foils   -> global geometry used for each run's production-foil assignment
//
//   Unknown counts stay at -1; measured zeros are assigned only after a unique
//   production foil is resolved. anyMatched requires one selected matched track;
//   allMatched requires at least one selected track and every selected track
//   evaluable and matched. Events with zero selected tracks are retained.
//
// Usage:
//   Build in Offline and run ProductionFoilTruthRecoMatch.fcl, or use
//   run_production_foil_match.py to retain per-input configuration and logs.
//   The input job's geometry and conditions must match this analysis job.
//
//----------------------------------------------------------------------------------

// ProductionFoilTruthRecoMatch: a read-only audit of SAVED KalIntersections.
// Install this file in Offline/Analyses/src/. No new ART product/dictionary.
// It never extrapolates a helix or treats a missing record as proof of a miss.
// Units: mm, MeV/c, ns. Birth coordinates below are GLOBAL MU2E coordinates.
#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Services/Registry/ServiceHandle.h"
#include "art_root_io/TFileService.h"
#include "canvas/Persistency/Common/Ptr.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/ParameterSet.h"
#include "cetlib_except/exception.h"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/Analyses/inc/ProductionFoilTruthRecoMatchUtils.hh"
#include "Offline/MCDataProducts/inc/KalSeedMC.hh"
#include "Offline/MCDataProducts/inc/SurfaceStep.hh"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/StoppingTargetGeom/inc/StoppingTarget.hh"
#include "TTree.h"
#include "TNamed.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace mu2e {
namespace {
//============================================================================
// Missing Values, Truth Status, and Reconstructed Direction Helpers
//============================================================================

constexpr double missing = std::numeric_limits<double>::quiet_NaN();
// A stable diagnostic status, NOT a selection bit or ART exception code.
// Status 0 alone permits interpreting pft_has_saved as a yes/no result.
enum TruthStatus { valid=0, noAssociation=1, multipleAssociations=2,
  unavailableMC=3, emptyMC=4, nonElectronMC=5, invalidBirth=6,
  outsideFoils=7, ambiguousFoil=8 };

// Same float representation as SimPartStub; prevents key-only matching to a
// different SimParticle collection. A stub carries a key but no ProductID.
bool sameParticle(SimParticle const& sp, SimPartStub const& stub) {
  auto const p=sp.startPosition(); auto const m=sp.startMomentum();
  return sp.pdgId()==stub._pdg &&
    float(p.x())==stub._pos.x() && float(p.y())==stub._pos.y() &&
    float(p.z())==stub._pos.z() && sp.startGlobalTime()==stub._pos.t() &&
    float(m.px())==stub._mom.px() && float(m.py())==stub._mom.py() &&
    float(m.pz())==stub._mom.pz();
}

// Direction means the reconstructed physical direction IN THE TRACKER,
// not the direction at birth (reflected electrons may be born upstream).
// Prefer a stored tracker-surface state nearest the active-hit time center.
// Fall back to a stored segment containing that time; never propagate it.
// Return +1 downstream, -1 upstream, 0 unknown. source: 1 surface, 2 segment.
int trackerDirection(KalSeed const& k, int& source) {
  // Use the range of finite active-hit times to locate the fitted track in
  // the tracker. Birth momentum can point elsewhere for reflected particles.
  double lo=std::numeric_limits<double>::infinity(), hi=-lo;
  for(auto const& h:k.hits()) if(h.flag().hasAllProperties(StrawHitFlag::active)
      && std::isfinite(h._ptoca)) { lo=std::min(lo,double(h._ptoca)); hi=std::max(hi,double(h._ptoca)); }
  double ref=std::isfinite(lo) ? 0.5*(lo+hi) : missing;
  double best=std::numeric_limits<double>::infinity(), pz=missing;
  // Prefer the nearest valid tracker-surface time. Without a finite hit-time
  // reference, the smallest stored eligible intersection time wins instead.
  for(auto const& x:k.intersections()) {
    auto id=x.surfaceId().id();
    bool tracker=id==SurfaceIdDetail::TT_Front || id==SurfaceIdDetail::TT_Mid ||
      id==SurfaceIdDetail::TT_Back || id==SurfaceIdDetail::TT_Inner || id==SurfaceIdDetail::TT_Outer;
    if(!tracker || !std::isfinite(x.time()) || !std::isfinite(x.momentum3().Z()) || x.gap()) continue;
    double d=std::isfinite(ref)?std::abs(x.time()-ref):x.time();
    if(d<best) { best=d; pz=x.momentum3().Z(); source=1; }
  }
  if(!std::isfinite(pz) && std::isfinite(ref)) {
    // Only inspect already saved segment states covering the reference time.
    // No new trajectory propagation is performed by this fallback.
    for(auto const& s:k.segments()) if(ref>=s.tmin() && ref<=s.tmax()) {
      double d=std::abs(s.tref()-ref);
      if(d<best && std::isfinite(s.momentum3().Z())) { best=d; pz=s.momentum3().Z(); source=2; }
    }
  }
  return std::isfinite(pz) ? (pz>0 ? 1 : (pz<0 ? -1 : 0)) : 0;
}
}

//============================================================================
// Aligned Track Payload and Analyzer State
//============================================================================

// One row per event, with aligned vectors: element i always refers to the
// same input track in ALL pft_* vectors. This avoids repeating event IDs for
// each track, and retains events with zero tracks. No custom ROOT dictionary.
// The macro list is only a declaration/booking/reset list, not hidden physics.
#define PFT_INT_FIELDS(X) \
 X(input_slot) /* index into KalSeedTags */ \
 X(reco_pdg) /* reconstruction mass/charge hypothesis; electron = +11 */ \
 X(direction) /* +1 downstream, -1 upstream, 0 unknown */ \
 X(direction_source) /* 1 tracker intersection, 2 saved tracker-time segment */ \
 X(selected) /* reco_pdg==11 AND direction==+1; no fit-quality cut */ \
 X(nactive) /* reconstructed active straw hits */ \
 X(ndof) /* fit degrees of freedom */ \
 X(fit_ok) /* FitOK flag, stored for diagnostics only */ \
 X(n_intersections) /* ALL stored surface records, including non-target */ \
 X(n_stored_foil) /* ALL ST_Foils records, repeated passages retained */ \
 X(n_unique_foil) /* distinct ST_Foils indices stored */ \
 X(n_invalid_foil_index) /* records with index outside current geometry */ \
 X(truth_status) /* enum documented above and in README */ \
 X(mc_pdg) /* leading associated MC contributor's PDG */ \
 X(mc_nactive) /* active hits credited to that contributor */ \
 X(birth_source) /* 0 unavailable, 1 stub, 2 resolved origin SimParticle */ \
 X(sim_identity_status) /* 0 unavailable, 1 verified, 2 fingerprint mismatch, 3 unavailable continuation */ \
 X(production_foil) /* geometry VECTOR index, -1 when unresolved */ \
 X(n_foil_candidates) /* birth point compatible with this many foil slabs */ \
 X(n_saved) /* raw entries with exact ST_Foils + production index; -1 unknown */ \
 X(n_inbounds) /* matching entries with inBounds()==true */ \
 X(n_usable) /* matching entries in bounds AND !gap() */ \
 X(has_saved) /* -1 unknown, 0 none, 1 one or more raw matches */ \
 X(has_usable) /* -1 unknown, 0 none, 1 one or more usable matches */ \
 X(mc_step_status) /* 0 disabled/missing, 1 available + verified identity, 2 unresolved identity */ \
 X(n_mc_production_steps) /* saved SurfaceSteps for SAME matched particle and birth foil; -1 unavailable */
#define PFT_DOUBLE_FIELDS(X) \
 X(chisq) /* fit chi square */ \
 X(fitcon) /* fit consistency */ \
 X(mc_active_fraction) /* matched MC active hits / reco active hits, NaN if zero */ \
 X(birth_x) /* global Mu2e birth coordinate, mm */ \
 X(birth_y) /* global Mu2e birth coordinate, mm */ \
 X(birth_z) /* global Mu2e birth coordinate, mm */ \
 X(birth_pz) /* initial physical momentum, MeV/c; separates direct/reflected birth */

class ProductionFoilTruthRecoMatch : public art::EDAnalyzer {
public:
  explicit ProductionFoilTruthRecoMatch(fhicl::ParameterSet const&);
  void beginJob() override;
  void beginRun(art::Run const&) override;
  void analyze(art::Event const&) override;
  void endJob() override;
private:
  // Explicit tags avoid accidentally collecting every mass/direction hypothesis.
  std::vector<art::InputTag> trackTags_;
  art::InputTag assnTag_, simTag_, stepTag_;
  double tolerance_; // mm added to slab thickness and radial bounds; no nearest-foil guessing
  bool allowMissing_; // false => missing configured track collection is a configuration error
  std::string inputFile_, config_; // provenance supplied by runner; expanded module settings
  TTree *events_=nullptr, *summary_=nullptr, *runs_=nullptr, *geometry_=nullptr;
  UInt_t run_=0, subrun_=0; ULong64_t event_=0;
  Int_t nTracks_=0, nSelected_=0, nEvaluable_=0, nMatched_=0, nUsable_=0;
  Int_t nMissingInputs_=0, nDuplicatePtrs_=0, assnsAvailable_=0;
  Int_t anyMatched_=0, allMatched_=0; // all requires >=1 selected and ALL selected evaluable+matched
  // ProductID plus key identifies an ART pointer within its event. The MC
  // stub key alone is insufficient to establish identity across collections.
  std::vector<ULong64_t> trackKey_, mcKey_;
  std::vector<std::string> trackProduct_; // ART ProductID, qualified by event and input source
#define DECLARE_INT(name) std::vector<int> name##_;
  PFT_INT_FIELDS(DECLARE_INT)
#undef DECLARE_INT
#define DECLARE_DOUBLE(name) std::vector<double> name##_;
  PFT_DOUBLE_FIELDS(DECLARE_DOUBLE)
#undef DECLARE_DOUBLE
  // Counters are job-local processed counts, NOT generated-event exposure/POT.
  struct Counts { ULong64_t events=0, tracks=0, selected=0, evaluable=0, matched=0,
    usable=0, missingInputs=0, zeroSelected=0, anyMatched=0, allMatched=0; } total_, row_;
  std::map<unsigned,Counts> byRun_;
  UInt_t summaryRun_=0;
  Int_t foilIndex_=0, foilId_=0;
  Double_t gx_=0,gy_=0,gz_=0,nx_=0,ny_=0,nz_=0,rin_=0,rout_=0,half_=0;
};

//============================================================================
// Configuration and Product Consumption
//============================================================================

ProductionFoilTruthRecoMatch::ProductionFoilTruthRecoMatch(fhicl::ParameterSet const& p):
 art::EDAnalyzer(p), assnTag_(p.get<std::string>("KalSeedMCAssnsTag","SelectReco")),
 simTag_(p.get<std::string>("SimParticleTag","compressRecoMCs")),
 stepTag_(p.get<std::string>("SurfaceStepTag","compressRecoMCs")),
 tolerance_(p.get<double>("BirthToleranceMM",0.01)),
 allowMissing_(p.get<bool>("AllowMissingTrackCollections",false)),
 inputFile_(p.get<std::string>("InputFile","unspecified")), config_(p.to_string()) {
  auto tags=p.get<std::vector<std::string>>("KalSeedTags",{"KKDe"});
  if(tags.empty() || !std::isfinite(tolerance_) || tolerance_<0)
    throw cet::exception("CONFIG") << "Need nonempty KalSeedTags and finite nonnegative BirthToleranceMM";
  for(auto const& s:tags) { trackTags_.emplace_back(s);
    mayConsume<KalSeedCollection>(trackTags_.back());
    mayConsume<KalSeedPtrCollection>(trackTags_.back()); }
  mayConsume<KalSeedMCAssns>(assnTag_);
  if(!simTag_.label().empty()) mayConsume<SimParticleCollection>(simTag_);
  if(!stepTag_.label().empty()) mayConsume<SurfaceStepCollection>(stepTag_);
}

//============================================================================
// ROOT Trees, Provenance, and Run Geometry
//============================================================================

void ProductionFoilTruthRecoMatch::beginJob() {
  // TFileService owns the trees and metadata. The runner controls its output
  // filename through mu2e -T, keeping file ownership outside this module.
  art::ServiceHandle<art::TFileService> fs;
  fs->make<TNamed>("schema_version","1");
  fs->make<TNamed>("configuration",config_.c_str());
  fs->make<TNamed>("input_file",inputFile_.c_str());
  fs->make<TNamed>("definition","Raw count of saved ST_Foils entries at matched electron birth foil; no propagation, time matching, or deduplication of intersections.");
  events_=fs->make<TTree>("events","One entry per processed event; aligned pft vectors per input track");
  events_->Branch("run",&run_); events_->Branch("subrun",&subrun_); events_->Branch("event",&event_);
  events_->Branch("n_tracks",&nTracks_); events_->Branch("n_downstream_electrons",&nSelected_);
  events_->Branch("n_evaluable",&nEvaluable_); events_->Branch("n_matched",&nMatched_);
  events_->Branch("n_usable_matched",&nUsable_); events_->Branch("n_missing_inputs",&nMissingInputs_);
  events_->Branch("n_duplicate_ptrs",&nDuplicatePtrs_); events_->Branch("assns_available",&assnsAvailable_);
  events_->Branch("pft_any_matched",&anyMatched_); events_->Branch("pft_all_matched",&allMatched_);
  events_->Branch("pft_track_key",&trackKey_); events_->Branch("pft_track_product",&trackProduct_);
  events_->Branch("pft_mc_key",&mcKey_);
  // Reuse the same field lists for booking, clearing, and per-track defaults.
  // This keeps each vector's row count synchronized through early exits.
#define BOOK_INT(name) events_->Branch("pft_" #name,&name##_);
  PFT_INT_FIELDS(BOOK_INT)
  PFT_DOUBLE_FIELDS(BOOK_INT)
#undef BOOK_INT
  summary_=fs->make<TTree>("summary","One record per successfully finished job (add counts after merging)");
  runs_=fs->make<TTree>("runs","One record per run per job, not experiment-wide run exposure");
  runs_->Branch("run",&summaryRun_);
  // Both summary trees use the same counter layout. Counts can be summed
  // across job rows after ROOT merging before downstream fractions are formed.
  for(auto t:{summary_,runs_}) {
#define COUNT(name) t->Branch(#name,&row_.name);
    COUNT(events) COUNT(tracks) COUNT(selected) COUNT(evaluable) COUNT(matched)
    COUNT(usable) COUNT(missingInputs) COUNT(zeroSelected) COUNT(anyMatched) COUNT(allMatched)
#undef COUNT
  }
  geometry_=fs->make<TTree>("foils","Actual geometry used to assign birth foils; one row per run/foil");
  geometry_->Branch("run",&run_); geometry_->Branch("index",&foilIndex_); geometry_->Branch("id",&foilId_);
  geometry_->Branch("x_global_mm",&gx_); geometry_->Branch("y_global_mm",&gy_); geometry_->Branch("z_global_mm",&gz_);
  geometry_->Branch("normal_x",&nx_); geometry_->Branch("normal_y",&ny_); geometry_->Branch("normal_z",&nz_);
  geometry_->Branch("r_inner_mm",&rin_); geometry_->Branch("r_outer_mm",&rout_); geometry_->Branch("half_thickness_mm",&half_);
}
void ProductionFoilTruthRecoMatch::beginRun(art::Run const& r) {
  // Preserve the actual geometry for every run, including the distinction
  // between a foil's vector index (used by SurfaceId) and its geometry ID.
  run_=r.id().run(); GeomHandle<StoppingTarget> target;
  for(foilIndex_=0;foilIndex_<target->nFoils();++foilIndex_) {
    auto const& f=target->foil(foilIndex_); foilId_=f.id();
    auto c=f.centerInMu2e(); auto n=f.normal().unit();
    gx_=c.x();gy_=c.y();gz_=c.z();nx_=n.x();ny_=n.y();nz_=n.z();
    rin_=f.rIn();rout_=f.rOut();half_=f.halfThickness(); geometry_->Fill();
  }
}

//============================================================================
// Event Inputs and Distinct Reconstructed Track Pointers
//============================================================================

void ProductionFoilTruthRecoMatch::analyze(art::Event const& e) {
  // Clear every event payload before reading input. Even an event containing
  // no tracks must write its own empty vectors and zero scalar track counts.
  run_=e.id().run();subrun_=e.id().subRun();event_=e.id().event();
  nTracks_=nSelected_=nEvaluable_=nMatched_=nUsable_=nMissingInputs_=nDuplicatePtrs_=0;
  trackKey_.clear();trackProduct_.clear();mcKey_.clear();
#define CLEAR(name) name##_.clear();
  PFT_INT_FIELDS(CLEAR) PFT_DOUBLE_FIELDS(CLEAR)
#undef CLEAR
  // Missing truth inputs are represented by diagnostic status values. Track
  // collection availability follows the separate allowMissing_ policy below.
  art::Handle<KalSeedMCAssns> assns; e.getByLabel(assnTag_,assns);
  assnsAvailable_=assns.isValid();
  art::Handle<SimParticleCollection> sims;
  if(!simTag_.label().empty()) e.getByLabel(simTag_,sims);
  art::Handle<SurfaceStepCollection> steps;
  if(!stepTag_.label().empty()) e.getByLabel(stepTag_,steps);
  // Match by complete ART pointer identity. Collection ordering is irrelevant.
  std::map<KalSeedPtr,std::set<art::Ptr<KalSeedMC>>> matches;
  if(assns.isValid()) for(auto const& a:*assns) if(a.first.isNonnull()) matches[a.first].insert(a.second);
  std::set<KalSeedPtr> seen; GeomHandle<StoppingTarget> target;
  for(size_t slot=0;slot<trackTags_.size();++slot) {
    // Accept either an owning KalSeedCollection or a selected pointer list
    // under each configured tag, preserving the original pointer identity.
    std::vector<KalSeedPtr> ptrs;
    art::Handle<KalSeedCollection> ks; e.getByLabel(trackTags_[slot],ks);
    if(ks.isValid()) for(size_t i=0;i<ks->size();++i) ptrs.emplace_back(ks,i);
    else { art::Handle<KalSeedPtrCollection> kp; e.getByLabel(trackTags_[slot],kp);
      if(kp.isValid()) ptrs.assign(kp->begin(),kp->end());
      else { ++nMissingInputs_; if(!allowMissing_) throw cet::exception("INPUT")
          << "Missing KalSeed or KalSeedPtr collection " << trackTags_[slot].encode(); continue; }
    }
    for(auto const& ptr:ptrs) {
      // The same pointer may occur in several configured lists. Count it once
      // per event; distinct fits to the same MC particle remain distinct tracks.
      if(ptr.isNull() || !ptr.isAvailable()) throw cet::exception("INPUT") << "Unavailable configured KalSeed pointer";
      if(!seen.insert(ptr).second) { ++nDuplicatePtrs_; continue; }
      auto const& k=*ptr; ++nTracks_;
      // Append defaults to every vector before checking truth availability.
      // Each continue below leaves a complete diagnostic row for this track.
#define ADD_INT(name) name##_.push_back(-1);
      PFT_INT_FIELDS(ADD_INT)
#undef ADD_INT
#define ADD_DOUBLE(name) name##_.push_back(missing);
      PFT_DOUBLE_FIELDS(ADD_DOUBLE)
#undef ADD_DOUBLE
      trackKey_.push_back(ptr.key()); mcKey_.push_back(std::numeric_limits<ULong64_t>::max());
      std::ostringstream pid;pid<<ptr.id();trackProduct_.push_back(pid.str());
      input_slot_.back()=slot;reco_pdg_.back()=int(k.particle());
      // Selection is reconstructed-only and independent of truth association.
      // A selected track with unresolved truth stays in nSelected_.
      int src=0; direction_.back()=trackerDirection(k,src); direction_source_.back()=src;
      bool selected=k.particle()==PDGCode::e_minus && direction_.back()==1;
      selected_.back()=selected; nSelected_+=selected;
      nactive_.back()=k.nHits(); ndof_.back()=k.nDOF();chisq_.back()=k.chisquared();fitcon_.back()=k.fitConsistency();
      fit_ok_.back()=k.status().hasAllProperties(TrkFitFlag::FitOK);
      n_intersections_.back()=k.intersections().size(); n_stored_foil_.back()=n_invalid_foil_index_.back()=0;
      std::set<int> indices;
      // Audit all saved foil records before resolving the production foil.
      // The set counts distinct indices, while n_stored_foil_ retains repeats.
      for(auto const& x:k.intersections()) if(x.surfaceId().id()==SurfaceIdDetail::ST_Foils) {
        ++n_stored_foil_.back();int idx=x.surfaceId().index();indices.insert(idx);
        if(idx<0 || idx>=target->nFoils()) ++n_invalid_foil_index_.back();
      }
      n_unique_foil_.back()=indices.size(); birth_source_.back()=sim_identity_status_.back()=0;
      mc_step_status_.back()=steps.isValid()?2:0; n_foil_candidates_.back()=0;
      // Record all input tracks for auditing, but primary totals select reco e- downstream.
      // The association map stores unique MC pointers. Several distinct
      // associated KalSeedMC objects are reported rather than ranked here.
      auto m=matches.find(ptr);
      truth_status_.back()=noAssociation;
      if(m==matches.end() || m->second.empty()) continue;
      if(m->second.size()!=1) { truth_status_.back()=multipleAssociations;continue; }
      auto mc=*m->second.begin();
      if(mc.isNull() || !mc.isAvailable()) { truth_status_.back()=unavailableMC;continue; }
      if(mc->simParticles().empty()) { truth_status_.back()=emptyMC;continue; }
      // Same leading-contributor convention as EventNtuple InfoMCStructHelper.
      auto const& stub=mc->simParticles().front(); mc_pdg_.back()=stub._pdg;
      mcKey_.back()=stub._spkey.asUint();mc_nactive_.back()=stub._nactive;
      if(k.nHits()>0) mc_active_fraction_.back()=double(stub._nactive)/k.nHits();
      if(stub._pdg!=PDGCode::e_minus) { truth_status_.back()=nonElectronMC;continue; }
      CLHEP::Hep3Vector birth(stub._pos.x(),stub._pos.y(),stub._pos.z());
      birth_pz_.back()=stub._mom.pz();birth_source_.back()=1;
      art::Ptr<SimParticle> matched;
      // Begin with the contributor stub's birth. Use the optional full
      // collection only after verifying its candidate against that stub.
      if(sims.isValid() && sims->find(stub._spkey)!=sims->end()) {
        auto candidate=stub.simParticle(sims);
        if(candidate.isAvailable() && sameParticle(*candidate,stub)) {
          matched=candidate;sim_identity_status_.back()=1;
          // Follow only simulation-stage continuation (selfParent), never physics ancestors.
          auto origin=candidate; bool complete=true;
          std::set<art::Ptr<SimParticle>> visited;
          // A cycle or unavailable continuation prevents a reliable origin.
          // Track visited pointers to avoid looping through malformed ancestry.
          while(origin->selfParent()) {
            if(!visited.insert(origin).second || origin->parent().isNull() || !origin->parent().isAvailable()) { complete=false;break; }
            origin=origin->parent();
          }
          if(complete) { birth=origin->startPosition();birth_pz_.back()=origin->startMomentum().pz();birth_source_.back()=2; }
          else { sim_identity_status_.back()=3; truth_status_.back()=invalidBirth;continue; }
        } else { sim_identity_status_.back()=2; }
      }
      birth_x_.back()=birth.x();birth_y_.back()=birth.y();birth_z_.back()=birth.z();
      if(!std::isfinite(birth.x()) || !std::isfinite(birth.y()) || !std::isfinite(birth.z())) {
        truth_status_.back()=invalidBirth;continue;
      }
      // Birth is inside a finite foil slab, NOT necessarily on its midplane.
      // Geometry uses GLOBAL centers here, so no DetectorSystem translation is needed.
      // SurfaceId index is the foil VECTOR index; foil.id() is recorded separately.
      // Test every foil because tolerance can make several slabs compatible.
      // A nearest-center choice would hide that ambiguity from downstream users.
      for(int fi=0;fi<target->nFoils();++fi) {
        auto const& f=target->foil(fi);auto c=f.centerInMu2e();auto n=f.normal();
        if(production_foil::contains({birth.x(),birth.y(),birth.z()},
            {c.x(),c.y(),c.z()},{n.x(),n.y(),n.z()},f.rIn(),f.rOut(),f.halfThickness(),tolerance_)) {
          ++n_foil_candidates_.back();production_foil_.back()=fi;
        }
      }
      if(n_foil_candidates_.back()!=1) {
        truth_status_.back()=n_foil_candidates_.back()==0?outsideFoils:ambiguousFoil;
        production_foil_.back()=-1;continue;
      }
      // Only this uniquely resolved case turns unknown (-1) into measured
      // counts. Raw entries need neither inBounds() nor a non-gap flag.
      truth_status_.back()=valid;n_saved_.back()=n_inbounds_.back()=n_usable_.back()=0;
      SurfaceId wanted(SurfaceIdDetail::ST_Foils,production_foil_.back());
      for(auto const& x:k.intersections()) if(production_foil::exactSurface(x.surfaceId().id(),x.surfaceId().index(),wanted.id(),wanted.index())) {
        ++n_saved_.back(); if(x.inBounds()) { ++n_inbounds_.back();if(!x.gap()) ++n_usable_.back(); }
      }
      has_saved_.back()=n_saved_.back()>0;has_usable_.back()=n_usable_.back()>0;
      // Track-level scalar totals use Boolean presence, not entry multiplicity.
      if(selected) { ++nEvaluable_;nMatched_+=has_saved_.back();nUsable_+=has_usable_.back(); }
      // Optional independent MC surface-record count. Full pointer equality, not key only.
      // Zero is meaningful only when collection AND particle identity are available.
      // This is a record count, not a time-matched passage-efficiency denominator.
      if(steps.isValid() && matched.isNonnull()) {
        mc_step_status_.back()=1;n_mc_production_steps_.back()=0;
        for(auto const& ss:*steps) if(ss.simParticle()==matched && production_foil::exactSurface(ss.surfaceId().id(),ss.surfaceId().index(),wanted.id(),wanted.index())) ++n_mc_production_steps_.back();
      }
    }
  }
  // Derive event flags only after every input track has been examined. The
  // nonempty requirement avoids treating zero-selected events as all matched.
  anyMatched_=nMatched_>0;allMatched_=nSelected_>0 && nMatched_==nSelected_;
  events_->Fill();
  // Add the identical contribution to job and run totals. These unweighted
  // counts describe processed inputs and do not estimate generated exposure.
  for(auto c:{&total_,&byRun_[run_]}) {
    ++c->events;c->tracks+=nTracks_;c->selected+=nSelected_;c->evaluable+=nEvaluable_;
    c->matched+=nMatched_;c->usable+=nUsable_;c->missingInputs+=nMissingInputs_;
    c->zeroSelected+=(nSelected_==0);c->anyMatched+=anyMatched_;c->allMatched+=allMatched_;
  }
}

//============================================================================
// Completed-Job Summary
//============================================================================

void ProductionFoilTruthRecoMatch::endJob() {
  // The Python reader compares these totals with those recomputed from events.
  // Missing summary entries can therefore flag a job that did not finish.
  row_=total_;summary_->Fill();
  for(auto const& r:byRun_) { summaryRun_=r.first;row_=r.second;runs_->Fill(); }
}
#undef PFT_INT_FIELDS
#undef PFT_DOUBLE_FIELDS
}
DEFINE_ART_MODULE(mu2e::ProductionFoilTruthRecoMatch)

