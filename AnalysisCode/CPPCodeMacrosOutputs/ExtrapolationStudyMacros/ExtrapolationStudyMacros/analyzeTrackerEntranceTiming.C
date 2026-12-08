// Read the same-plane timing rows produced by TrackerEntranceTimeCompare.
// Every track contributes a status. A finite raw time is still informative
// when clocks are missing. Corrected timing statistics require status zero.
#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TH1D.h"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <map>
#include <stdexcept>
#include <tuple>
#include <vector>

Long64_t analyzeTrackerEntranceTiming(TFile& input, TDirectory& output) {
  const std::string path="TrackerEntranceTimeCompare/";
  auto events=input.Get<TTree>((path+"events").c_str());
  auto tracks=input.Get<TTree>((path+"tracks").c_str());
  if(!events || !tracks) throw std::runtime_error("Missing entrance events or tracks tree");
  auto branch=[&](TTree* tree,const char* name) {
    if(!tree->GetBranch(name)) throw std::runtime_error(path+tree->GetName()+" missing "+name);
    return name;
  };
  // Track and event trees can be read in different orders. Check each event's
  // denominator, including events that contributed no reconstructed tracks.
  using Key=std::tuple<UInt_t,UInt_t,ULong64_t>;
  std::map<Key,std::pair<int,int>> remaining;
  TTreeReader er(events);
  TTreeReaderValue<UInt_t> e_run(er,branch(events,"run"));
  TTreeReaderValue<UInt_t> e_subrun(er,branch(events,"subrun"));
  TTreeReaderValue<ULong64_t> e_event(er,branch(events,"event"));
  TTreeReaderValue<int> e_n_tracks(er,branch(events,"n_tracks"));
  TTreeReaderValue<int> e_n_usable(er,branch(events,"n_usable"));
  while(er.Next()) {
    Key id{*e_run,*e_subrun,*e_event};
    if(*e_n_tracks<0 || *e_n_usable<0 || *e_n_usable>*e_n_tracks ||
       !remaining.emplace(id,std::make_pair(*e_n_tracks,*e_n_usable)).second)
      throw std::runtime_error("Duplicate timing event or invalid event counts");
  }
  if(Long64_t(remaining.size())!=events->GetEntries()) throw std::runtime_error("Incomplete timing event read");
  TTreeReader reader(tracks);
  TTreeReaderValue<UInt_t> run(reader,branch(tracks,"run"));
  TTreeReaderValue<UInt_t> subrun(reader,branch(tracks,"subrun"));
  TTreeReaderValue<ULong64_t> event(reader,branch(tracks,"event"));
  TTreeReaderValue<int> schema_version(reader,branch(tracks,"schema_version"));
  TTreeReaderValue<int> status(reader,branch(tracks,"status"));
  TTreeReaderValue<int> birth_direction(reader,branch(tracks,"birth_direction"));
  TTreeReaderValue<int> n_mc_entrances(reader,branch(tracks,"n_mc_entrances"));
  TTreeReaderValue<int> n_reco_entrances(reader,branch(tracks,"n_reco_entrances"));
  TTreeReaderValue<int> clocks_available(reader,branch(tracks,"clocks_available"));
  TTreeReaderValue<int> period_valid(reader,branch(tracks,"period_valid"));
  TTreeReaderValue<int> period_index(reader,branch(tracks,"period_index"));
  TTreeReaderValue<double> mc_time(reader,branch(tracks,"mc_time"));
  TTreeReaderValue<double> reco_time(reader,branch(tracks,"reco_time"));
  TTreeReaderValue<double> raw_dt(reader,branch(tracks,"raw_dt"));
  TTreeReaderValue<double> clock_difference(reader,branch(tracks,"clock_difference"));
  TTreeReaderValue<double> clock_corrected_dt(reader,branch(tracks,"clock_corrected_dt"));
  TTreeReaderValue<double> corrected_dt(reader,branch(tracks,"corrected_dt"));
  TTreeReaderValue<double> bunch_reco_ns(reader,branch(tracks,"bunch_reco_ns"));
  TTreeReaderValue<double> bunch_mc_ns(reader,branch(tracks,"bunch_mc_ns"));
  TTreeReaderValue<double> bunch_period_ns(reader,branch(tracks,"bunch_period_ns"));
  TTreeReaderValue<double> surface_tolerance_mm(reader,branch(tracks,"surface_tolerance_mm"));
  TTreeReaderValue<double> segment_begin(reader,branch(tracks,"segment_begin"));
  TTreeReaderValue<double> segment_end(reader,branch(tracks,"segment_end"));
  TTreeReaderValue<double> mc_z(reader,branch(tracks,"mc_z"));
  TTreeReaderValue<double> reco_z(reader,branch(tracks,"reco_z"));
  TTreeReaderValue<double> mc_x(reader,branch(tracks,"mc_x"));
  TTreeReaderValue<double> mc_y(reader,branch(tracks,"mc_y"));
  TTreeReaderValue<double> reco_x(reader,branch(tracks,"reco_x"));
  TTreeReaderValue<double> reco_y(reader,branch(tracks,"reco_y"));
  TTreeReaderValue<double> mc_pz(reader,branch(tracks,"mc_pz"));
  TTreeReaderValue<double> reco_pz(reader,branch(tracks,"reco_pz"));
  TDirectory::TContext context(&output);
  TH1D statuses("status","All fitted tracks;Terminal status;Tracks",12,-0.5,11.5);
  const char* labels[]={"usable","not electron","no association","multiple associations","unavailable truth",
    "no MC entrance","multiple MC entrances","unsupported fit","no reco entrance","multiple reco entrances","crossing failure","missing clock"};
  for(int i=0;i<12;++i) statuses.GetXaxis()->SetBinLabel(i+1,labels[i]);
  TH1D raw("raw_dt","Raw entrance residual;Reco - MC [ns];Tracks",800,-2000,2000);
  TH1D unwrapped("clock_corrected_dt","Clock-corrected before folding;Residual [ns];Usable tracks",800,-2000,2000);
  TH1D folded("corrected_dt","Clock and period corrected;Residual [ns];Usable tracks",400,-10,10);
  // Retain unbinned residuals to include histogram under/overflow in quantiles.
  std::map<std::string,std::vector<double>> samples{{"all",{}},{"direct",{}},{"reflected",{}},{"unknown birth direction",{}}};
  Long64_t rows=0;
  auto near=[](double a,double b){return std::isfinite(a) && std::isfinite(b) && std::abs(a-b)<=1.e-9;};
  while(reader.Next()) {
    ++rows;
    auto fail=[&](const char* why){throw std::runtime_error(path+"tracks entry "+
                                          std::to_string(reader.GetCurrentEntry())+" "+why);};
    auto it=remaining.find({*run,*subrun,*event});
    if(it==remaining.end() || --it->second.first<0) fail("unexpected track");
    if(*schema_version!=1 || *status<0 || *status>11) fail("unsupported schema/status");
    statuses.Fill(*status);
    if(std::isfinite(*raw_dt)) {
      if(!near(*raw_dt,*reco_time-*mc_time)) fail("inconsistent raw residual");
      raw.Fill(*raw_dt);
    }
    if(*status!=0) continue;
    --it->second.second;
    if(*n_mc_entrances!=1 || *n_reco_entrances!=1 || !(*mc_pz>0 && *reco_pz>0) ||
       !(*segment_begin<=*reco_time && *reco_time<=*segment_end) ||
       !(std::abs(*mc_z-*reco_z)<=*surface_tolerance_mm) ||
       !std::isfinite(*mc_x) || !std::isfinite(*mc_y) || !std::isfinite(*reco_x) || !std::isfinite(*reco_y))
      fail("invalid same-plane forward crossing");
    if(*clocks_available!=1 || *period_valid!=1 || !(*bunch_period_ns>0) ||
       !near(*raw_dt,*reco_time-*mc_time) ||
       !near(*clock_difference,*bunch_reco_ns-*bunch_mc_ns) ||
       !near(*clock_corrected_dt,*raw_dt+*clock_difference) ||
       *period_index!=std::round(*clock_corrected_dt / *bunch_period_ns) ||
       !near(*corrected_dt,*clock_corrected_dt-*period_index * *bunch_period_ns))
      fail("invalid clock or period correction");
    unwrapped.Fill(*clock_corrected_dt); folded.Fill(*corrected_dt);
    samples["all"].push_back(*corrected_dt);
    auto group=*birth_direction>0 ? "direct" : (*birth_direction<0 ? "reflected" : "unknown birth direction");
    samples[group].push_back(*corrected_dt);
  }
  if(rows!=tracks->GetEntries()) throw std::runtime_error("Incomplete timing track read");
  for(auto const& entry:remaining) if(entry.second.first || entry.second.second)
    throw std::runtime_error("Timing tracks disagree with event counts");
  auto stored=input.Get<TH1>((path+"status").c_str());
  if(!stored || stored->GetNbinsX()!=12) throw std::runtime_error("Missing or invalid input status histogram");
  for(int bin=0;bin<=13;++bin) if(stored->GetBinContent(bin)!=statuses.GetBinContent(bin))
    throw std::runtime_error("Timing status histogram disagrees with track rows");

  raw.Write(); unwrapped.Write(); folded.Write(); statuses.Write();
  std::string group; Long64_t n;
  double mean,sigma,median,q16,q84;
  TTree summary("summary","Unbinned corrected entrance time residuals in ns");
  summary.Branch("group",&group); summary.Branch("tracks",&n); summary.Branch("mean_ns",&mean);
  summary.Branch("population_sd_ns",&sigma); summary.Branch("median_ns",&median);
  summary.Branch("q16_ns",&q16); summary.Branch("q84_ns",&q84);
  std::cout<<"Entrance timing: "<<events->GetEntries()<<" events, "<<samples["all"].size()<<"/"<<rows<<" usable tracks\n";
  for(auto& entry:samples) {
    group=entry.first; auto& values=entry.second; n=values.size();
    mean=sigma=median=q16=q84=std::numeric_limits<double>::quiet_NaN();
    if(n) {
      std::sort(values.begin(),values.end());
      auto quantile=[&](double p){
        double rank=p*(n-1); size_t lo=size_t(rank), hi=size_t(std::ceil(rank));
        return values[lo]+(rank-lo)*(values[hi]-values[lo]);
      };
      double sum=0,squares=0;
      for(double x:values) sum+=x;
      mean=sum/n;
      for(double x:values) squares+=(x-mean)*(x-mean);
      sigma=std::sqrt(squares/n); median=quantile(.5); q16=quantile(.16); q84=quantile(.84);
    }
    summary.Fill();
    std::cout<<"  "<<group<<": N="<<n<<", mean="<<mean<<", SD="<<sigma<<", median="<<median
             <<", 16th to 84th percentiles=["<<q16<<", "<<q84<<"] ns\n";
  }
  summary.Write();
  return events->GetEntries();
}
