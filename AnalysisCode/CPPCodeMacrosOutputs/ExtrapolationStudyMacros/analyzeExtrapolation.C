//----------------------------------------------------------------------------------
// Master ROOT macro for the TFileService ext.*.root produced by extrapolationAnalysis.fcl.
// From this directory: root -l -b -q 'analyzeExtrapolation.C("ext.sample.root")'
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
#include "TUUID.h"
#include "ExtrapolationPlots.h"
#include <memory>

constexpr bool DO_FOIL_INTERSECTIONS = true;
constexpr bool DO_TRACK_ENT_TIMING = true;
constexpr bool DO_TRAJECTORY_LENGTH = true;

namespace {
// The regional reader supports older files by recognizing completed lengths.
// Check the corresponding producer flags when available, before filling PDFs.
// This keeps standalone length/count pages independent of paired residuals.
void checkLengthPopulations(TTree& tree,const extrapolation::LengthData& data) {
  bool versionTwo=tree.GetBranch("pair_valid")||tree.GetBranch("mc_valid")||tree.GetBranch("reco_valid");
  if(versionTwo) {
    for(auto branch:{"mc_valid","reco_valid","pair_valid"})
      if(!tree.GetBranch(branch)) throw std::runtime_error(std::string("Incomplete length schema: ")+branch);
    TTreeReader reader(&tree);
    TTreeReaderValue<int> mc(reader,"mc_valid"),reco(reader,"reco_valid"),
      pair(reader,"pair_valid"),valid(reader,"valid");
    TTreeReaderValue<double> m(reader,"mc_length_mm"),r(reader,"reco_length_mm");
    Long64_t checked=0;
    while(reader.Next()) {
      ++checked;
      if(*mc!=(std::isfinite(*m)&&*m>0) || *reco!=(std::isfinite(*r)&&*r>0) ||
         *pair!=*valid || (*pair&&(!*mc||!*reco)))
        throw std::runtime_error("Length validity flags disagree with regional measurements");
    }
    if(checked!=tree.GetEntries()) throw std::runtime_error("Incomplete length validity branches");
  }

  // Each accepted pair contributes one entry to both paired length plots,
  // the length residual, and the native segment-count residual.
  for(int code=0;code<3;++code) {
    auto const& region=data.regions[code];
    std::string selection="region=="+std::to_string(code)+"&&valid==1";
    auto expected=tree.GetEntries(selection.c_str());
    for(auto n:{region.pairedMC.size(),region.pairedReco.size(),region.residual.size(),region.countResidual.size()})
      if(static_cast<Long64_t>(n)!=expected) throw std::runtime_error("Incomplete paired length histogram population");
  }
}
}

void analyzeExtrapolation(const char* filename, bool foil=DO_FOIL_INTERSECTIONS,
                          bool timing=DO_TRACK_ENT_TIMING, const char* outputName="",
                          bool length=DO_TRAJECTORY_LENGTH, bool /*legacyUnused*/=false, const char* pdfDirectory="Outputs") {
  std::cout<<"Extrapolation analysis [three-study-v6]\n"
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
  // Timing also uses regional endpoints for the production-to-entrance flight
  // time. Its timing-only mode can still report files without a length tree.
  extrapolation::LengthData regional;
  if(timing || length) {
    auto tree=input->Get<TTree>("TrajectoryLengthCompare/regions");
    if(length && !tree) throw std::runtime_error("Missing TrajectoryLengthCompare/regions");
    regional=extrapolation::readRegions(tree);
    if(length) checkLengthPopulations(*tree,regional);
  }
  // Keep the small summary objects in memory until every enabled check passes.
  TMemFile reports("extrapolation-reports","RECREATE");
  auto folder=[&](const char* label)->TDirectory& {
    auto dir=reports.mkdir(label);
    if(!dir) throw std::runtime_error(std::string("Cannot create report folder ")+label);
    return *dir;
  };
  std::string foilTerminal;
  FoilPlots foilPlots;
  Long64_t foilEvents=-1, timingEvents=-1;
  if(foil) foilEvents=analyzeFoilIntersections(*input,folder("FoilIntersections"),&foilTerminal,&foilPlots);
  if(timing) timingEvents=analyzeTrackerEntranceTiming(*input,folder("TrackerEntranceTiming"));
  if(foil && timing && foilEvents!=timingEvents) throw std::runtime_error("Analyzer event totals disagree");
  Long64_t lengthEvents=-1;
  if(length) lengthEvents=analyzeTrajectoryLength(*input,folder("TrajectoryLength"));
  Long64_t expected=-1;
  for(auto count:{foilEvents,timingEvents,lengthEvents}) if(count>=0) {
    if(expected>=0 && count!=expected) throw std::runtime_error("Analyzer event totals disagree");
    expected=count;
  }
  if(gSystem->AccessPathName(pdfDirectory) && gSystem->mkdir(pdfDirectory,true)!=0)
    throw std::runtime_error("Cannot create PDF output directory");
  std::vector<std::string> names;
  if(foil) names.emplace_back("foils");
  if(timing) names.emplace_back("timing");
  if(length) names.emplace_back("length");
  std::vector<std::string> staged, outputs, published;
  std::string token=TUUID().AsString();
  for(const auto& study:names) {
    std::string base=std::string(pdfDirectory)+"/"+study;
    outputs.push_back(base+".pdf");
    if(!gSystem->AccessPathName(outputs.back().c_str()))
      throw std::runtime_error("PDF already exists: "+outputs.back());
    staged.push_back(base+"."+token+".pdf");
  }
  std::unique_ptr<TFile> out(TFile::Open(name.c_str(),"CREATE"));
  if(!out || out->IsZombie()) throw std::runtime_error("Cannot create new report "+name);
  try {
    for(size_t i=0;i<names.size();++i) {
      const auto& study=names[i];
      if(study=="foils") {
        extrapolation::Book book(staged[i],*reports.GetDirectory("FoilIntersections"),filename);
        extrapolation::foilPages(book,foilPlots,foilTerminal);
      } else if(study=="timing") {
        extrapolation::Book book(staged[i],*reports.GetDirectory("TrackerEntranceTiming"),filename);
        extrapolation::timingPages(book,*input->Get<TTree>("TrackerEntranceTimeCompare/tracks"),regional);
      } else if(study=="length") {
        // Eight track distributions per region, including independent lengths
        // and native segment counts. All length residuals use reco minus MC.
        extrapolation::Book book(staged[i],*reports.GetDirectory("TrajectoryLength"),filename);
        extrapolation::lengthPages(book,regional);
      }
    }
    reports.Write();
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
    for(size_t i=0;i<staged.size();++i) {
      // Publish each complete PDF without replacing an existing report.
      if(gSystem->Link(staged[i].c_str(),outputs[i].c_str())!=0)
        throw std::runtime_error("Cannot publish PDF "+outputs[i]);
      published.push_back(outputs[i]);
      gSystem->Unlink(staged[i].c_str());
    }
  } catch(...) {
    for(const auto& pdf:staged) gSystem->Unlink(pdf.c_str());
    for(const auto& pdf:published) gSystem->Unlink(pdf.c_str());
    out.reset(); gSystem->Unlink(name.c_str()); throw;
  }
  std::cout<<"Saved "<<name<<" and PDFs in "<<pdfDirectory<<"\n";
}

