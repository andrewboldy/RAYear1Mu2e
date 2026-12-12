//----------------------------------------------------------------------------------
// ROOT-native summary for the new independent length analyzer.
// Called by Master/analyzeExtrapolation.C. Python's analyze_trajectory_length.py
// supplies the more extensive accounting checks and optional PDF/CSV/JSON output.
// Histogram flow bins are retained when copying the analyzer's distributions.
//----------------------------------------------------------------------------------
#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include <array>
#include <cmath>
#include "TH1D.h"
#include <iostream>
#include <memory>
#include <stdexcept>
#include <string>
Long64_t analyzeTrajectoryLength(TFile& input,TDirectory& output) {
  auto events=dynamic_cast<TTree*>(input.Get("TrajectoryLengthCompare/events"));
  auto tracks=dynamic_cast<TTree*>(input.Get("TrajectoryLengthCompare/tracks"));
  auto regions=dynamic_cast<TTree*>(input.Get("TrajectoryLengthCompare/regions"));
  if(!events||!tracks||!regions) throw std::runtime_error("Missing length trees");
  if(regions->GetEntries()!=3*tracks->GetEntries()) throw std::runtime_error("Bad length regional accounting");
  TDirectory::TContext current(&output);
  for(auto region:{"detector","extrapolation","total"}) for(auto metric:{"delta_length","delta_segments"}) {
    std::string name=std::string(region)+"_"+metric;
    auto histogram=dynamic_cast<TH1D*>(input.Get(("TrajectoryLengthCompare/"+name).c_str()));
    if(!histogram) throw std::runtime_error("Missing length histogram "+name);
    std::unique_ptr<TH1D> copy(static_cast<TH1D*>(histogram->Clone()));
    copy->SetDirectory(nullptr); copy->Write();
  }
  // Legacy and current files both store finite positive lengths only for
  // completed sides. Count standalone and paired measurements independently.
  std::array<Long64_t,3> mc{},reco{},paired{};
  TTreeReader reader(regions);
  TTreeReaderValue<int> code(reader,"region"),valid(reader,"valid");
  TTreeReaderValue<double> m(reader,"mc_length_mm"),r(reader,"reco_length_mm");
  Long64_t read=0;
  while(reader.Next()) {
    if(*code<0||*code>2) throw std::runtime_error("Unknown length region");
    ++read;
    mc[*code]+=std::isfinite(*m)&&*m>0;
    reco[*code]+=std::isfinite(*r)&&*r>0;
    paired[*code]+=*valid==1;
  }
  if(read!=regions->GetEntries()) throw std::runtime_error("Incomplete length tree read");
  const char* labels[]={"Detector","Extrapolation","Total"};
  for(int i=0;i<3;++i) std::cout<<labels[i]<<" length measurements: MC="<<mc[i]
    <<", reco="<<reco[i]<<", paired="<<paired[i]<<std::endl;
  std::cout<<"Trajectory length: "<<events->GetEntries()<<" events, "<<tracks->GetEntries()<<" input tracks\n";
  return events->GetEntries();
}

