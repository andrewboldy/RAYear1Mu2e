//----------------------------------------------------------------------------------
// ROOT-native summary for the new independent length analyzer.
// Called by Master/analyzeExtrapolation.C. Python's analyze_trajectory_length.py
// supplies the more extensive accounting checks and optional PDF/CSV/JSON output.
// Histogram flow bins are retained when copying the analyzer's distributions.
//----------------------------------------------------------------------------------
#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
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
  std::cout<<"Trajectory length: "<<events->GetEntries()<<" events, "<<tracks->GetEntries()<<" input tracks\n";
  return events->GetEntries();
}
