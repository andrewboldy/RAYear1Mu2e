//----------------------------------------------------------------------------------
// Master ROOT macro for the TFileService ext.*.art produced by extrapolationAnalysis.fcl.
// From this directory: root -l -b -q 'analyzeExtrapolation.C("ext.sample.art")'
// Optional arguments: foil, timing, ROOT output name, length, unused legacy switch, PDF directory.
// This lightweight ROOT report complements the full Python master checker.
// New studies add one include, one default switch and one call in the dispatch below.
//----------------------------------------------------------------------------------
#if __has_include("../ProductionFoilTruthRecoMatch/analyzeFoilIntersections.C")
#include "../ProductionFoilTruthRecoMatch/analyzeFoilIntersections.C"
#include "../TrackerEntranceTimeCompare/analyzeTrackerEntranceTiming.C"
#include "../TrajectoryLengthCompare/analyzeTrajectoryLength.C"
#else
#include "analyzeFoilIntersections.C"
#include "analyzeTrackerEntranceTiming.C"
#include "analyzeTrajectoryLength.C"
#endif
#include "TSystem.h"
#include "TMemFile.h"
#include "TKey.h"
#include "ExtrapolationPlots.h"
#include <memory>

constexpr bool DO_FOIL_INTERSECTIONS = true;
constexpr bool DO_TRACK_ENT_TIMING = true;
constexpr bool DO_TRAJECTORY_LENGTH = true;

void analyzeExtrapolation(const char* filename, bool foil=DO_FOIL_INTERSECTIONS,
                          bool timing=DO_TRACK_ENT_TIMING, const char* outputName="",
                          bool length=DO_TRAJECTORY_LENGTH, bool /*legacyUnused*/=false, const char* pdfDirectory="Outputs") {
  std::cout<<"Extrapolation analysis [three-study-v4]\n"
           <<"Source: "<<__FILE__<<"\n"
           <<"Working directory: "<<gSystem->WorkingDirectory()<<"\n"
           <<"Enabled: foil="<<(foil?"true":"false")
           <<", timing="<<(timing?"true":"false")
           <<", length="<<(length?"true":"false")<<"\n";
  if(!foil && !timing && !length) { std::cout<<"All analyses disabled.\n"; return; }
  std::unique_ptr<TFile> input(TFile::Open(filename,"READ"));
  if(!input || input->IsZombie()) throw std::runtime_error(std::string("Cannot read ")+filename);
  std::string name=outputName;
  if(name.empty()) name=std::string(filename)+".analysis.root";
  // Keep the small summary objects in memory until every enabled check passes.
  TMemFile reports("extrapolation-reports","RECREATE");
  auto folder=[&](const char* label)->TDirectory& {
    auto dir=reports.mkdir(label);
    if(!dir) throw std::runtime_error(std::string("Cannot create report folder ")+label);
    return *dir;
  };
  Long64_t foilEvents=-1, timingEvents=-1;
  if(foil) foilEvents=analyzeFoilIntersections(*input,folder("FoilIntersections"));
  if(timing) timingEvents=analyzeTrackerEntranceTiming(*input,folder("TrackerEntranceTiming"));
  if(foil && timing && foilEvents!=timingEvents) throw std::runtime_error("Analyzer event totals disagree");
  Long64_t lengthEvents=-1;
  if(length) lengthEvents=analyzeTrajectoryLength(*input,folder("TrajectoryLength"));
  Long64_t expected=-1;
  for(auto count:{foilEvents,timingEvents,lengthEvents}) if(count>=0) {
    if(expected>=0 && count!=expected) throw std::runtime_error("Analyzer event totals disagree");
    expected=count;
  }
  reports.Write();
  std::unique_ptr<TFile> out(TFile::Open(name.c_str(),"CREATE"));
  if(!out || out->IsZombie()) throw std::runtime_error("Cannot create new report "+name);
  try {
    TIter folders(reports.GetList());
    while(auto item=folders()) {
      auto src=dynamic_cast<TDirectory*>(item);
      if(!src) continue;
      auto dst=out->mkdir(src->GetName());
      if(!dst) throw std::runtime_error("Cannot create output directory");
      TDirectory::TContext current(dst);
      TIter next(src->GetListOfKeys());
      while(auto key=static_cast<TKey*>(next())) {
        std::unique_ptr<TObject> object(key->ReadObj());
        if(!object) throw std::runtime_error("Cannot read summary object");
        if(auto tree=dynamic_cast<TTree*>(object.get())) {
          std::unique_ptr<TTree> copy(tree->CloneTree(-1,"fast"));
          if(!copy || copy->Write()<=0) throw std::runtime_error("Cannot write summary tree");
        } else if(object->Write()<=0) throw std::runtime_error("Cannot write report object");
      }
    }
    out->Close();
    if(out->TestBit(TFile::kWriteError)) throw std::runtime_error("ROOT report write error");
  } catch(...) {
    out.reset(); gSystem->Unlink(name.c_str()); throw;
  }
  std::vector<std::string> studies;
  if(foil) studies.push_back("foil");
  if(timing) studies.push_back("timing");
  if(length) studies.push_back("length");
  if(gSystem->AccessPathName(pdfDirectory) && gSystem->mkdir(pdfDirectory,true)!=0)
    throw std::runtime_error("Cannot create PDF output directory");
  writeExtrapolationPDFs(*input,pdfDirectory,studies);
  std::cout<<"Saved "<<name<<" and PDFs in "<<pdfDirectory<<"\n";
}
