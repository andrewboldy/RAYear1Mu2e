#ifndef FOIL_PRESENCE_REPORT_H
#define FOIL_PRESENCE_REPORT_H
#include "TFile.h"
#include "TNamed.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <array>
#include <algorithm>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

struct FoilPlots {
  struct Track { int birth; bool known; Long64_t mc=0, reco=0; };
  bool hasPresence=false;
  int maxFoil=0;
  std::map<int,Long64_t> birthEvents;
  // Saved MC records, usable reco records, MC presence, reco presence, matched, missed.
  std::map<int,std::array<Long64_t,6>> counts;
  std::vector<Track> tracks;
  // These legacy measurements cover only the track's true production foil.
  std::vector<Track> birthOnly;
};

inline std::string foilPresenceReport(TFile& input, FoilPlots* plots=nullptr) {
  const std::string path="ProductionFoilTruthRecoMatch/";
  auto table=input.Get<TTree>((path+"foil_presence").c_str());
  auto version=input.Get<TNamed>((path+"foil_presence_version").c_str());
  auto geometry=input.Get<TTree>((path+"foils").c_str());
  if(plots && geometry && geometry->GetEntries())
    plots->maxFoil=std::max(plots->maxFoil, int(geometry->GetMaximum("index")));
  if(!table) {
    if(version) throw std::runtime_error("Foil presence metadata exists but its table is missing");
    return "All-foil presence unavailable: input predates foil_presence.\nRebuild/rerun the foil EDAnalyzer on ART events for all-foil detail.\n";
  }
  if(version && std::string(version->GetTitle())!="1") throw std::runtime_error("Unsupported foil presence schema");
  if(plots) plots->hasPresence=true;
  auto events=input.Get<TTree>((path+"events").c_str());
  if(!geometry || !events) throw std::runtime_error("Missing all-foil geometry/events");
  auto require=[](TTree* tree,const char* name) {
    if(!tree->GetBranch(name)) throw std::runtime_error(std::string("All-foil missing branch: ")+name);
    return name;
  };
  std::map<UInt_t,std::set<int>> byRun;
  TTreeReader gr(geometry);
  TTreeReaderValue<UInt_t> gRun(gr,require(geometry,"run"));
  TTreeReaderValue<int> gIndex(gr,require(geometry,"index"));
  Long64_t geometryRows=0;
  while(gr.Next()) { if(*gIndex<0) throw std::runtime_error("Negative geometry foil index"); byRun[*gRun].insert(*gIndex); ++geometryRows; }
  if(geometryRows!=geometry->GetEntries()) throw std::runtime_error("Incomplete geometry read");
  using Key=std::tuple<UInt_t,UInt_t,ULong64_t,int>;
  struct State { int available; ULong64_t key; std::string product; std::set<int> seen; FoilPlots::Track totals; };
  std::map<Key,State> expected;
  Long64_t known=0,unknown=0;
  TTreeReader er(events);
  TTreeReaderValue<UInt_t> eRun(er,require(events,"run")),eSubrun(er,require(events,"subrun"));
  TTreeReaderValue<ULong64_t> eEvent(er,require(events,"event"));
  TTreeReaderValue<std::vector<int>> selection(er,require(events,"pft_selected"));
  TTreeReaderValue<std::vector<int>> birth(er,require(events,"pft_production_foil"));
  TTreeReaderValue<std::vector<int>> truth(er,require(events,"pft_truth_status"));
  TTreeReaderValue<std::vector<int>> availability(er,require(events,"pft_foil_mc_available"));
  TTreeReaderValue<std::vector<int>> expectedRows(er,require(events,"pft_n_foil_presence_rows"));
  TTreeReaderValue<std::vector<ULong64_t>> keys(er,require(events,"pft_track_key"));
  TTreeReaderValue<std::vector<std::string>> products(er,require(events,"pft_track_product"));
  Long64_t eventRows=0;
  while(er.Next()) {
    ++eventRows;
    auto n=selection->size();
    if(birth->size()!=n || truth->size()!=n || availability->size()!=n || expectedRows->size()!=n || keys->size()!=n || products->size()!=n)
      throw std::runtime_error("Misaligned all-foil track metadata");
    for(size_t i=0;i<n;++i) {
      const int selected=(*selection)[i],available=(*availability)[i];
      if((selected!=0 && selected!=1) || (available!=0 && available!=1)) throw std::runtime_error("Invalid all-foil availability/selection");
      if(selected && byRun[*eRun].empty()) throw std::runtime_error("Selected track has no saved foil geometry");
      if((*expectedRows)[i]!=(selected?int(byRun[*eRun].size()):0)) throw std::runtime_error("All-foil row count disagrees with geometry/selection");
      if(!selected) continue;
      if(!expected.emplace(Key{*eRun,*eSubrun,*eEvent,int(i)},State{available,(*keys)[i],(*products)[i],{}, {(*truth)[i]==0 ? (*birth)[i] : -1, bool(available)}}).second)
        throw std::runtime_error("Duplicate all-foil input track identity");
      if(available) ++known; else ++unknown;
    }
  }
  if(eventRows!=events->GetEntries()) throw std::runtime_error("Incomplete all-foil event read");
  TTreeReader reader(table);
  TTreeReaderValue<UInt_t> run(reader,require(table,"run")),subrun(reader,require(table,"subrun"));
  TTreeReaderValue<ULong64_t> event(reader,require(table,"event")),trackKey(reader,require(table,"track_key"));
  TTreeReaderValue<std::string> product(reader,require(table,"track_product"));
#define FP_READ(name) TTreeReaderValue<int> name(reader,require(table,#name));
  FP_READ(track_index) FP_READ(foil_index) FP_READ(selected) FP_READ(mc_available)
  FP_READ(mc_records) FP_READ(reco_raw_records) FP_READ(reco_usable_records)
  FP_READ(mc_present) FP_READ(reco_present) FP_READ(matched) FP_READ(missed)
#undef FP_READ
  Long64_t rows=0,mc=0,reco=0,matches=0,misses=0;
  while(reader.Next()) {
    auto it=expected.find({*run,*subrun,*event,*track_index});
    if(it==expected.end()) throw std::runtime_error("Unexpected all-foil track identity");
    auto& state=it->second;
    if(!byRun[*run].count(*foil_index) || !state.seen.insert(*foil_index).second || *selected!=1 ||
       *mc_available!=state.available || *trackKey!=state.key || *product!=state.product)
      throw std::runtime_error("Duplicate, misidentified or out-of-geometry foil presence row");
    if(*reco_usable_records<0 || *reco_raw_records<*reco_usable_records || *reco_present!=int(*reco_usable_records>0))
      throw std::runtime_error("Invalid usable reco foil presence");
    if(state.available) {
      if(*mc_records<0 || *mc_present!=int(*mc_records>0) ||
         *matched!=int(*mc_records>0 && *reco_usable_records>0) || *missed!=int(*mc_records>0 && *reco_usable_records==0))
        throw std::runtime_error("Invalid MC/matched/missed foil presence");
    } else if(*mc_records!=-1 || *mc_present!=-1 || *matched!=-1 || *missed!=-1)
      throw std::runtime_error("Unavailable MC was treated as a measured result");
    if(plots) {
      auto& counts=plots->counts[*foil_index];
      if(state.available) {
        counts[0]+=*mc_records;
        counts[2]+=*mc_present;
        counts[4]+=*matched;
        counts[5]+=*missed;
        state.totals.mc+=*mc_records;
      }
      counts[1]+=*reco_usable_records;
      counts[3]+=*reco_present;
      state.totals.reco+=*reco_usable_records;
    }
    ++rows; mc+=*mc_present==1;reco+=*reco_present==1;matches+=*matched==1;misses+=*missed==1;
  }
  if(rows!=table->GetEntries()) throw std::runtime_error("Incomplete all-foil table read");
  for(auto const& entry:expected) if(entry.second.seen!=byRun[std::get<0>(entry.first)])
    throw std::runtime_error("Incomplete all-foil track/geometry coverage");
  if(plots) for(auto const& entry:expected) plots->tracks.push_back(entry.second.totals);
  std::ostringstream report;
  report<<"All-foil presence (once per selected track/foil)\n"
        <<"  Selected tracks with MC records available: "<<known<<"\n"
        <<"  Selected tracks with MC records unavailable: "<<unknown<<"\n"
        <<"  MC / usable reco / matched / missed: "<<mc<<" / "<<reco<<" / "<<matches<<" / "<<misses<<"\n";
  return report.str();
}
#endif

