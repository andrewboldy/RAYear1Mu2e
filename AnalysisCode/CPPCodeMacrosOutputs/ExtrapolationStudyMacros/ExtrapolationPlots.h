#ifndef EXTRAPOLATION_PLOTS_H
#define EXTRAPOLATION_PLOTS_H
#include "TCanvas.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1D.h"
#include "TH2D.h"
#include "TText.h"
#include "TLine.h"
#include "TSystem.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <algorithm>
#include <array>
#include <cmath>
#include <map>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>
#if __has_include("../ProductionFoilTruthRecoMatch/FoilPresenceReport.h")
#include "../ProductionFoilTruthRecoMatch/FoilPresenceReport.h"
#else
#include "FoilPresenceReport.h"
#endif

namespace extrapolation {
using Event = std::tuple<UInt_t,UInt_t,ULong64_t>;
struct Sample { Event event; double value; };
using Samples = std::vector<Sample>;
struct Axis { int bins; double low, high; };

inline Axis integerAxis(double lo,double hi) {
  // Keep half-integer edges; group large multiplicities into at most 100 bins.
  double width=std::max(1.,std::ceil((hi-lo+1)/100.));
  int bins=int(std::ceil((hi-lo+1)/width));
  return {bins,lo-.5,lo-.5+bins*width};
}

inline Axis axisFor(const Samples& values,bool integer,bool symmetric) {
  double lo=0,hi=0;
  if(!values.empty()) {
    auto edges=std::minmax_element(values.begin(),values.end(),
      [](const Sample& a,const Sample& b){return a.value<b.value;});
    lo=edges.first->value; hi=edges.second->value;
  }
  if(symmetric) {
    hi=std::max(std::abs(lo),std::abs(hi)); lo=-hi;
  }
  if(integer && symmetric) {
    int width=std::max(1,int(std::ceil((2*hi+1)/99.)));
    if(width%2==0) ++width;
    int halfBins=int(std::floor(hi/width+.5));
    double edge=(halfBins+.5)*width;
    return {2*halfBins+1,-edge,edge};
  }
  if(integer) return integerAxis(std::min(0.,lo),std::max(0.,hi));
  double pad=hi==lo ? std::max(.5,std::abs(hi)*.01) : (hi-lo)*.015;
  return {61,lo-pad,hi+pad};
}

enum class Unit { Events, Tracks };

// Event distributions measure occupancy: each event contributes at most once
// to each numerical bin, even when multiple qualified tracks land there.
inline size_t fill(TH1D& hist,const Samples& values,Unit unit) {
  if(unit==Unit::Tracks) {
    for(const auto& s:values) hist.Fill(s.value);
    return values.size();
  }
  std::map<Event,std::set<int>> occupied;
  for(const auto& s:values)
    if(occupied[s.event].insert(hist.FindFixBin(s.value)).second) hist.Fill(s.value);
  return occupied.size();
}

class Book {
  TCanvas canvas_;
  std::string pdf_, source_;
  TDirectory& output_;
  int page_=0;
  void label(double x,double y,const std::string& value,double size,int font=42) {
    TText text; text.SetNDC(); text.SetTextFont(font); text.SetTextSize(size);
    text.DrawText(x,y,value.c_str());
  }
  void header(const std::string& title,const std::string& note) {
    label(.09,.935,title,.043,62);
    label(.09,.875,note,.026);
    label(.09,.013,source_,.020);
    label(.93,.94,std::to_string(++page_),.025);
  }
public:
  Book(const std::string& pdf,TDirectory& output,const char* input)
    :canvas_("extrapolation_pdf","Extrapolation analysis",1020,720),pdf_(pdf),source_(gSystem->BaseName(input)),output_(output) {
    if(source_.size()>110) source_="..."+source_.substr(source_.size()-107);
    source_="Input file: "+source_;
    canvas_.SetFillColor(0);
    canvas_.Print((pdf_+"[").c_str());
  }
  ~Book() { canvas_.Print((pdf_+"]").c_str()); }

  void plot(TH1& hist,const std::string& note,const std::string& caption,bool zero=false) {
    hist.SetDirectory(nullptr);
    hist.SetStats(false);
    bool heat=hist.GetDimension()==2;
    canvas_.Clear(); canvas_.SetMargin(.135,heat?.18:.065,.18,.18);
    canvas_.SetTicks(1,1);
    for(auto a:{hist.GetXaxis(),hist.GetYaxis(),hist.GetZaxis()}) {
      a->SetTitleFont(42); a->SetLabelFont(42); a->SetTitleSize(.036); a->SetLabelSize(.031);
      a->SetNdivisions(508);
    }
    hist.GetYaxis()->SetTitleOffset(1.4);
    hist.GetXaxis()->SetTitleOffset(1.15);
    hist.GetZaxis()->SetTitleOffset(1.55);
    hist.SetLineColor(kBlue+2); hist.SetLineWidth(2);
    if(!heat) {
      hist.SetFillColor(kAzure-9); hist.SetMinimum(0);
      hist.SetMaximum(std::max(1.,hist.GetMaximum()*1.16));
    }
    if(output_.WriteTObject(&hist)<=0) throw std::runtime_error("Cannot save histogram "+std::string(hist.GetName()));
    std::string title=hist.GetTitle(); hist.SetTitle("");
    hist.Draw(heat?"COLZ":"HIST");
    header(title,note);
    TLine line;
    if(zero) {
      line.SetLineStyle(2); line.SetLineColor(kGray+2);
      line.DrawLine(0,0,0,hist.GetMaximum());
    }
    if(hist.GetEntries()==0) label(.35,.50,"No qualifying measurements",.032);
    label(.09,.047,caption,.025);
    canvas_.Print(pdf_.c_str());
    canvas_.Clear();
  }

  void distribution(const char* name,const std::string& title,const std::string& x,
                    const std::string& note,const Samples& values,Unit unit=Unit::Events,
                    bool integer=false,bool symmetric=false) {
    auto a=axisFor(values,integer,symmetric);
    TH1D hist(name,title.c_str(),a.bins,a.low,a.high); hist.SetDirectory(nullptr);
    hist.GetXaxis()->SetTitle(x.c_str());
    bool events=unit==Unit::Events;
    hist.GetYaxis()->SetTitle(events?"Distinct events per bin":"Tracks per bin");
    auto n=fill(hist,values,unit);
    std::string caption=events ? "Distinct events = "+std::to_string(n)+". Measurements = "+
      std::to_string(values.size())+". Each event counts once per occupied bin." :
      "Track measurements = "+std::to_string(n)+".";
    if(integer && a.bins<=15)
      for(int bin=1;bin<=a.bins;++bin)
        hist.GetXaxis()->SetBinLabel(bin,std::to_string(std::llround(hist.GetBinCenter(bin))).c_str());
    plot(hist,note,caption,symmetric);
  }

  void textPage(const std::string& title,const std::string& note,const std::string& body) {
    canvas_.Clear(); header(title,note);
    std::istringstream lines(body); std::string text; double y=.805;
    while(std::getline(lines,text)) { label(.10,y,text,.026); y-=.034; }
    canvas_.Print(pdf_.c_str()); canvas_.Clear();
  }
};

inline void foilPages(Book& b,const FoilPlots& data,const std::string& terminal) {
  const std::string index="Stopping-target foil index";
  if(data.maxFoil>100000) throw std::runtime_error("Invalid geometry foil index");
  auto byIndex=[&](const char* name,const char* title,const char* y,const char* note,
                   const std::map<int,Long64_t>& counts) {
    TH1D hist(name,title,data.maxFoil+1,-.5,data.maxFoil+.5);
    Long64_t total=0;
    for(const auto& c:counts) { hist.SetBinContent(c.first+1,c.second); total+=c.second; }
    hist.SetEntries(total);
    hist.GetXaxis()->SetTitle(index.c_str()); hist.GetYaxis()->SetTitle(y);
    b.plot(hist,note,"Total across foil indices = "+std::to_string(total));
  };
  byIndex("birth_events","Events by MC production foil","Distinct events per foil",
          "Resolved birth of a selected downstream electron. An event counts once per occupied foil.",data.birthEvents);
  if(data.hasPresence) {
    const char* names[]={"mc_records","reco_records","mc_presence","reco_presence","matched","missed"};
    const char* titles[]={"Saved MC foil intersections","Usable reconstructed foil intersections",
      "Foils crossed by the MC contributor","Foils intersected by the fitted track",
      "Matching MC and reco foil indices","Missed MC foil indices"};
    const char* notes[]={"Every saved SurfaceStep of the verified contributor, including repeated records.",
      "Every in-bounds, non-gap KalIntersection, including repeated records.",
      "One count per selected track and foil with at least one saved MC step.",
      "One count per selected track and foil with at least one usable reco intersection.",
      "One count per track and foil with both a saved MC step and a usable reco intersection.",
      "One count per track and foil with a saved MC step and zero usable reco intersections."};
    for(size_t i=0;i<6;++i) {
      std::map<int,Long64_t> counts;
      for(const auto& row:data.counts) counts[row.first]=row.second[i];
      byIndex(names[i],titles[i],i<2?"Intersection records per foil":"Track-foil pairs per foil",notes[i],counts);
    }
  } else {
    b.textPage("All-foil intersections unavailable","The input predates the foil_presence table.",
      "The next two maps count intersections at each track's own production foil only.\n"
      "Totals over all foils require running the updated analyzer on the original ART input.");
  }

  // A map entry is a track, including a measured zero. Unknown MC and
  // unresolved birth indices cannot be assigned a coordinate in the MC map.
  const auto& tracks=data.hasPresence ? data.tracks : data.birthOnly;
  for(bool mc:{true,false}) {
    Samples values;
    std::vector<std::pair<int,double>> resolved;
    double maxCount=0;
    for(const auto& t:tracks) {
      if(mc && !t.known) continue;
      double n=mc?t.mc:t.reco;
      values.push_back({{},n});
      if(t.birth>=0) {
        resolved.emplace_back(t.birth,n);
        maxCount=std::max(maxCount,n);
      }
    }
    std::string side=mc?"MC":"Reco";
    std::string quantity=mc?"Saved MC steps":"Usable reco intersections";
    if(data.hasPresence)
      b.distribution(mc?"mc_per_track":"reco_per_track",side+" foil intersections per selected track",
        quantity+" across all foils per track",mc?"Verified contributor with available MC steps. Zero is a measured count.":
        "All selected tracks. Repeated in-bounds, non-gap records count separately.",values,Unit::Tracks,true);
    auto a=integerAxis(0,maxCount);
    const char* name=data.hasPresence ? (mc?"mc_vs_birth":"reco_vs_birth") :
                                       (mc?"mc_birth_only_vs_birth":"reco_birth_only_vs_birth");
    std::string scope=data.hasPresence?"All foils":"Production foil only";
    TH2D hist(name,(scope+" | "+quantity+" per track").c_str(),
              data.maxFoil+1,-.5,data.maxFoil+.5,a.bins,a.low,a.high);
    hist.GetXaxis()->SetTitle("True production foil index");
    hist.GetYaxis()->SetTitle((quantity+" per track").c_str());
    hist.GetZaxis()->SetTitle("Tracks per bin");
    for(auto const& point:resolved) hist.Fill(point.first,point.second);
    // Multiplicities are integers. Label small ranges at the bin centers.
    if(a.bins<=12) {
      for(int bin=1;bin<=a.bins;++bin)
        hist.GetYaxis()->SetBinLabel(bin,std::to_string(bin-1).c_str());
    }
    b.plot(hist,mc?"Verified MC contributor. Repeated saved steps count separately. Measured zeros are included.":
                   "In-bounds, non-gap fit intersections. Repeated records count separately. Measured zeros are included.",
           "Selected tracks with resolved production foil and measured count = "+std::to_string(resolved.size()));
  }
  b.textPage("Foil terminal summary","Birth-foil match counts use saved reco records. Usable records also pass bounds and gap checks.",terminal);
}

struct EventReader {
  TTreeReaderValue<UInt_t> run,subrun;
  TTreeReaderValue<ULong64_t> event;
  explicit EventReader(TTreeReader& r):run(r,"run"),subrun(r,"subrun"),event(r,"event") {}
  Event id() { return {*run,*subrun,*event}; }
};

inline void add(Samples& dst,const Event& id,double value) {
  if(std::isfinite(value)) dst.push_back({id,value});
}

struct RegionSamples {
  Samples mc,reco,pairedMC,pairedReco,residual,mcCount,recoCount,countResidual;
};
struct LengthData {
  std::array<RegionSamples,3> regions;
  Samples birth,flight;
  bool available=false,usesDiskFront=false;
};

inline LengthData readRegions(TTree* tree) {
  LengthData data;
  if(!tree) return data;
  data.available=true;
  data.usesDiskFront=tree->GetBranch("reco_bridged_gaps")!=nullptr;
  TTreeReader r(tree); EventReader ids(r);
  TTreeReaderValue<int> region(r,"region"),valid(r,"valid"),mcN(r,"mc_segment_count"),recoN(r,"reco_segment_count");
  TTreeReaderValue<double> mc(r,"mc_length_mm"),reco(r,"reco_length_mm"),mb(r,"mc_begin_ns"),
    me(r,"mc_end_ns"),rb(r,"reco_begin_ns"),re(r,"reco_end_ns");
  Long64_t rows=0;
  while(r.Next()) {
    ++rows;
    if(*region<0 || *region>2) throw std::runtime_error("Invalid length region");
    Event id=ids.id();
    if(*region==1) {
      add(data.birth,id,*mb);
      if(std::isfinite(*mb) && std::isfinite(*rb) && *me>*mb && *re>*rb)
        add(data.flight,id,(*me-*mb)-(*re-*rb));
    }
    // Both schema versions store NaN for a failed side. The original file
    // already has complete standalone lengths for some unpaired tracks.
    auto& d=data.regions[*region];
    if(std::isfinite(*mc)&&*mc>0) { add(d.mc,id,*mc); add(d.mcCount,id,*mcN); }
    if(std::isfinite(*reco)&&*reco>0) { add(d.reco,id,*reco); add(d.recoCount,id,*recoN); }
    if(*valid) {
      add(d.pairedMC,id,*mc); add(d.pairedReco,id,*reco);
      add(d.residual,id,*mc-*reco);
      add(d.countResidual,id,double(*mcN)-*recoN);
    }
  }
  if(rows!=tree->GetEntries()) throw std::runtime_error("Incomplete read of length regions");
  return data;
}

inline void lengthPages(Book& b,const LengthData& data) {
  const char* regions[]={"Detector interval","Pre-tracker extrapolation","Full measured interval"};
  const char* notes[]={data.usesDiskFront?"Entrance to last active straw or matched calorimeter disk front.":
    "Entrance to the last active tracker or calorimeter constraint.",
    "Production plane to the unique forward tracker entrance.",
    data.usesDiskFront?"Production plane to last active straw or matched calorimeter disk front.":
    "Production plane to the last active tracker or calorimeter constraint."};
  for(int i:{2,0,1}) {
    const auto& d=data.regions[i]; std::string prefix=std::string(regions[i])+" | ";
    std::string suffix="_"+std::to_string(i);
    std::string note=notes[i];
    b.distribution(("mc_length"+suffix).c_str(),prefix+"MC polyline length","MC length [mm]",note,d.mc,Unit::Events);
    b.distribution(("reco_length"+suffix).c_str(),prefix+"Reconstructed arc length","Reco length [mm]",note,d.reco,Unit::Events);
    b.distribution(("paired_mc_length"+suffix).c_str(),prefix+"MC length on paired tracks","MC length [mm]",note,d.pairedMC,Unit::Events);
    b.distribution(("paired_reco_length"+suffix).c_str(),prefix+"Reco length on paired tracks","Reco length [mm]",note,d.pairedReco,Unit::Events);
    b.distribution(("length_residual"+suffix).c_str(),prefix+"Length residual","MC - reco [mm]",note,d.residual,Unit::Events,false,true);
    // Preserve the original full-interval object names for existing ROOT clients.
    auto countSuffix=i==2?std::string{}:suffix;
    b.distribution(("mc_segments"+countSuffix).c_str(),prefix+"MC chords","Original MC chords",note,d.mcCount,Unit::Tracks,true);
    b.distribution(("reco_segments"+countSuffix).c_str(),prefix+"Reco pieces","Saved fitted pieces",note,d.recoCount,Unit::Tracks,true);
    b.distribution(("segment_residual"+countSuffix).c_str(),prefix+"Segment-count residual","MC chords - reco pieces",note,d.countResidual,Unit::Tracks,true,true);
  }
}

inline void timingPages(Book& b,TTree& tree,const LengthData& lengths) {
  Samples mcTimes,recoTimes,raw,corrected;
  TTreeReader r(&tree); EventReader ids(r);
  TTreeReaderValue<double> mc(r,"mc_time"),reco(r,"reco_time"),dt(r,"corrected_dt");
  TTreeReaderValue<int> status(r,"status");
  Long64_t rows=0;
  while(r.Next()) {
    ++rows; Event id=ids.id();
    add(mcTimes,id,*mc); add(recoTimes,id,*reco); add(raw,id,*mc-*reco);
    if(*status==0) add(corrected,id,-*dt);
  }
  if(rows!=tree.GetEntries()) throw std::runtime_error("Incomplete timing track read");
  if(lengths.available) b.distribution("mc_production_time","MC production time","SimParticle start global time [ns]",
    "Matched particles with a finite pre-tracker MC start time in the length analyzer.",lengths.birth);
  else b.textPage("MC production time unavailable","This file has no TrajectoryLengthCompare/regions tree.",
                  "The timing tree stores entrance times. MC production time requires the pre-tracker region.");
  b.distribution("mc_arrival","MC arrival at the tracker entrance","MC entrance VD step time [ns]",
    "Unique forward MC entrance step. Includes measured MC arrivals when the fit has no crossing.",mcTimes);
  b.distribution("reco_arrival","Reco arrival at the MC entrance plane","Reco crossing time at the MC step z [ns]",
    "Unique forward fitted crossing at the MC step z. The nominal saved TT_Front is a separate surface.",recoTimes);
  if(lengths.available) b.distribution("flight_residual","Production-to-entrance flight-time residual",
    "MC flight time - reco flight time [ns]","Each flight time is entrance time minus production-plane time on its own trajectory.",
    lengths.flight,Unit::Events,false,true);
  else b.textPage("Flight-time residual unavailable","This file has no TrajectoryLengthCompare/regions tree.",
                  "Both production and entrance endpoints are needed for each trajectory.");
  b.distribution("arrival_residual","Same-plane arrival-time residual","MC arrival time - reco arrival time [ns]",
    "Finite paired forward crossings at the MC entrance z, using the stored clocks without correction.",raw,Unit::Events,false,true);
  b.distribution("corrected_arrival_residual","Clock-corrected arrival-time residual","Corrected MC - reco arrival time [ns]",
    "Usable paired crossings, with bunch clock offsets applied and the nearest bunch period removed.",corrected,Unit::Events,false,true);
}
} // namespace extrapolation
#endif

