// Production-foil audit of one ext.*.root file. Called once by the master.
// The event vectors are aligned by track index. A saved entry is a raw match.
// Usable entries also pass the producer's bounds and gap checks.
#include "TFile.h"
#include "TDirectory.h"
#include "TTree.h"
#include "TTreeReader.h"
#include "TTreeReaderValue.h"
#include "TNamed.h"
#include "FoilPresenceReport.h"
#include <array>
#include <map>
#include <cmath>
#include <limits>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>
#include <sstream>

Long64_t analyzeFoilIntersections(TFile& input, TDirectory& output, std::string* terminalText=nullptr,
                                  FoilPlots* plots=nullptr) {
  std::ostringstream printed;
  const std::string path = "ProductionFoilTruthRecoMatch/";
  auto tree = input.Get<TTree>((path+"events").c_str());
  if (!tree) throw std::runtime_error("Missing "+path+"events");
  auto version = input.Get<TNamed>((path+"schema_version").c_str());
  if (version && std::string(version->GetTitle()) != "1")
    throw std::runtime_error("Unsupported foil schema");
  // Older files can omit schema metadata. Always check the actual branches.
  TTreeReader reader(tree);
  auto requireBranch = [&](const char* name) {
    if (!tree->GetBranch(name)) throw std::runtime_error(path+"events missing "+name);
    return name;
  };
  TTreeReaderValue<UInt_t> run(reader, requireBranch("run"));
  TTreeReaderValue<int> n_tracks(reader, requireBranch("n_tracks"));
  TTreeReaderValue<int> n_downstream_electrons(reader, requireBranch("n_downstream_electrons"));
  TTreeReaderValue<int> n_evaluable(reader, requireBranch("n_evaluable"));
  TTreeReaderValue<int> n_matched(reader, requireBranch("n_matched"));
  TTreeReaderValue<int> n_usable_matched(reader, requireBranch("n_usable_matched"));
  TTreeReaderValue<int> n_missing_inputs(reader, requireBranch("n_missing_inputs"));
  TTreeReaderValue<int> pft_any_matched(reader, requireBranch("pft_any_matched"));
  TTreeReaderValue<int> pft_all_matched(reader, requireBranch("pft_all_matched"));
  TTreeReaderValue<int> n_duplicate_ptrs(reader, requireBranch("n_duplicate_ptrs"));
  TTreeReaderValue<int> assns_available(reader, requireBranch("assns_available"));
  TTreeReaderValue<std::vector<int>> pft_selected(reader, requireBranch("pft_selected"));
  TTreeReaderValue<std::vector<int>> pft_reco_pdg(reader, requireBranch("pft_reco_pdg"));
  TTreeReaderValue<std::vector<int>> pft_direction(reader, requireBranch("pft_direction"));
  TTreeReaderValue<std::vector<int>> pft_truth_status(reader, requireBranch("pft_truth_status"));
  TTreeReaderValue<std::vector<int>> pft_production_foil(reader, requireBranch("pft_production_foil"));
  TTreeReaderValue<std::vector<int>> pft_n_saved(reader, requireBranch("pft_n_saved"));
  TTreeReaderValue<std::vector<int>> pft_n_inbounds(reader, requireBranch("pft_n_inbounds"));
  TTreeReaderValue<std::vector<int>> pft_n_usable(reader, requireBranch("pft_n_usable"));
  TTreeReaderValue<std::vector<int>> pft_has_saved(reader, requireBranch("pft_has_saved"));
  TTreeReaderValue<std::vector<int>> pft_has_usable(reader, requireBranch("pft_has_usable"));
  TTreeReaderValue<std::vector<int>> pft_n_stored_foil(reader, requireBranch("pft_n_stored_foil"));
  TTreeReaderValue<std::vector<int>> pft_n_invalid_foil_index(reader, requireBranch("pft_n_invalid_foil_index"));
  TTreeReaderValue<std::vector<int>> pft_sim_identity_status(reader, requireBranch("pft_sim_identity_status"));
  TTreeReaderValue<std::vector<int>> pft_birth_source(reader, requireBranch("pft_birth_source"));
  TTreeReaderValue<std::vector<int>> pft_mc_step_status(reader, requireBranch("pft_mc_step_status"));
  TTreeReaderValue<std::vector<int>> pft_n_mc_production_steps(reader, requireBranch("pft_n_mc_production_steps"));
  TTreeReaderValue<std::vector<double>> pft_mc_active_fraction(reader, requireBranch("pft_mc_active_fraction"));

  // The same counter order is used for job totals, run totals and the producer
  // summary check. Sum counts first so every event carries equal weight.
  using Counts = std::array<Long64_t,10>;
  const char* countNames[] = {"events","tracks","selected","evaluable","matched","usable",
                              "missingInputs","zeroSelected","anyMatched","allMatched"};
  Counts totals{};
  std::map<UInt_t,Counts> byRun;
  std::map<int,std::array<Long64_t,3>> byFoil;
  std::map<int,Long64_t> truthStatuses, multiplicities;
  std::map<std::string,Long64_t> diagnostics;
  const bool needBirthOnly=plots && !input.Get<TTree>((path+"foil_presence").c_str());
  while (reader.Next()) {
    auto check = [&](bool ok, const char* reason) {
      if (!ok) throw std::runtime_error(path+"events entry "+
        std::to_string(reader.GetCurrentEntry())+" "+reason);
    };
    const int size = *n_tracks;
    check(size >= 0,"negative track count");
    check(pft_selected->size()==size_t(size),"misaligned pft_selected");
    check(pft_reco_pdg->size()==size_t(size),"misaligned pft_reco_pdg");
    check(pft_direction->size()==size_t(size),"misaligned pft_direction");
    check(pft_truth_status->size()==size_t(size),"misaligned pft_truth_status");
    check(pft_production_foil->size()==size_t(size),"misaligned pft_production_foil");
    check(pft_n_saved->size()==size_t(size),"misaligned pft_n_saved");
    check(pft_n_inbounds->size()==size_t(size),"misaligned pft_n_inbounds");
    check(pft_n_usable->size()==size_t(size),"misaligned pft_n_usable");
    check(pft_has_saved->size()==size_t(size),"misaligned pft_has_saved");
    check(pft_has_usable->size()==size_t(size),"misaligned pft_has_usable");
    check(pft_n_stored_foil->size()==size_t(size),"misaligned pft_n_stored_foil");
    check(pft_n_invalid_foil_index->size()==size_t(size),"misaligned pft_n_invalid_foil_index");
    check(pft_sim_identity_status->size()==size_t(size),"misaligned pft_sim_identity_status");
    check(pft_birth_source->size()==size_t(size),"misaligned pft_birth_source");
    check(pft_mc_step_status->size()==size_t(size),"misaligned pft_mc_step_status");
    check(pft_n_mc_production_steps->size()==size_t(size),"misaligned pft_n_mc_production_steps");
    check(pft_mc_active_fraction->size()==size_t(size),"misaligned pft_mc_active_fraction");
    std::set<int> birthFoils;
    int selected=0, evaluable=0, matched=0, usable=0;
    for (int i=0; i<size; ++i) {
      bool electron = (*pft_reco_pdg)[i]==11;
      int direction = (*pft_direction)[i];
      bool keep = electron && direction==1;
      check((*pft_selected)[i]==int(keep),"inconsistent selection");
      diagnostics["upstream electrons"] += electron && direction==-1;
      diagnostics["electrons with unknown direction"] += electron && direction==0;
      int status=(*pft_truth_status)[i], saved=(*pft_n_saved)[i];
      int inside=(*pft_n_inbounds)[i], usableEntries=(*pft_n_usable)[i];
      if (status==0) {
        check(0<=usableEntries && usableEntries<=inside && inside<=saved,"invalid counts");
        check((*pft_has_saved)[i]==int(saved>0) && (*pft_has_usable)[i]==int(usableEntries>0),
              "invalid presence flags");
      } else check(saved==-1 && (*pft_has_saved)[i]==-1,"unresolved foil has measured count");
      if (!keep) continue;
      ++selected;
      ++truthStatuses[status];
      diagnostics["selected without stored foils"] += (*pft_n_stored_foil)[i]==0;
      diagnostics["selected with invalid foil indices"] += (*pft_n_invalid_foil_index)[i]>0;
      diagnostics["selected with identity mismatch"] += (*pft_sim_identity_status)[i]==2;
      diagnostics["selected with stub birth"] += (*pft_birth_source)[i]==1;
      diagnostics["selected with active fraction above one"] += (*pft_mc_active_fraction)[i]>1;
      if (status!=0) continue; // Remains in the selected denominator.
      const int birth=(*pft_production_foil)[i];
      check(birth>=0,"resolved production foil has negative index");
      birthFoils.insert(birth);
      if(needBirthOnly) {
        bool known=(*pft_mc_step_status)[i]==1;
        int steps=(*pft_n_mc_production_steps)[i];
        check(!known || steps>=0,"negative measured birth-foil MC count");
        plots->birthOnly.push_back({birth,known,steps,usableEntries});
      }
      ++evaluable;
      matched += saved>0;
      usable += usableEntries>0;
      ++multiplicities[saved];
      auto& foil = byFoil[(*pft_production_foil)[i]];
      ++foil[0]; foil[1] += saved>0; foil[2] += usableEntries>0;
      diagnostics["raw match with no usable entry"] += saved>0 && usableEntries==0;
      if ((*pft_mc_step_status)[i]==1) {
        ++diagnostics["MC steps available"];
        ++diagnostics[(*pft_n_mc_production_steps)[i]>0 ? "positive MC steps" : "zero MC steps"];
      }
    }
    if(plots) for(int birth:birthFoils) {
      ++plots->birthEvents[birth];
      plots->maxFoil=std::max(plots->maxFoil,birth);
    }
    bool any = matched>0, all = selected>0 && matched==selected;
    check(selected==*n_downstream_electrons && evaluable==*n_evaluable &&
          matched==*n_matched && usable==*n_usable_matched &&
          any==*pft_any_matched && all==*pft_all_matched,"stored event counters disagree");
    Counts event{1,size,selected,evaluable,matched,usable,*n_missing_inputs,selected==0,any,all};
    for (size_t k=0; k<event.size(); ++k) {
      totals[k]+=event[k]; byRun[*run][k]+=event[k];
    }
    diagnostics["duplicate pointers removed"] += *n_duplicate_ptrs;
    diagnostics["events missing associations"] += *assns_available==0;
  }
  if (totals[0]!=tree->GetEntries()) throw std::runtime_error("Incomplete foil event read");

  // Independent totals from endJob. A merged file can have several summary rows.
  auto summary=input.Get<TTree>((path+"summary").c_str());
  if (summary && summary->GetEntries()>0) {
    for (size_t k=0;k<totals.size();++k) {
      TTreeReader sr(summary);
      TTreeReaderValue<ULong64_t> value(sr,countNames[k]);
      ULong64_t sum=0; Long64_t rows=0;
      while (sr.Next()) { sum+=*value; ++rows; }
      if (rows!=summary->GetEntries() || sum!=ULong64_t(totals[k]))
        throw std::runtime_error(std::string("Foil summary mismatch: ")+countNames[k]);
    }
  } else std::cerr<<"Foil audit: no completed-job summary; reporting available events only.\n";

  TDirectory::TContext context(&output);
  // A long-form table preserves integer numerator/denominator and an undefined
  // fraction (NaN) for empty selections. This is also the printed report.
  std::string metric;
  Long64_t numerator, denominator;
  double fraction;
  TTree rates("proportions","Track and event fractions");
  rates.Branch("metric",&metric); rates.Branch("numerator",&numerator);
  rates.Branch("denominator",&denominator); rates.Branch("fraction",&fraction);
  auto rate=[&](std::string name,Long64_t n,Long64_t d) {
    metric=name; numerator=n; denominator=d;
    fraction=d ? double(n)/d : std::numeric_limits<double>::quiet_NaN();
    rates.Fill();
    printed<<"  "<<name<<" = "<<n<<"/"<<d<<" ("<<100*fraction<<"%)\n";
  };
  printed<<"Production foil intersections\n";
  rate("matched / selected tracks",totals[4],totals[2]);
  rate("matched / evaluable tracks",totals[4],totals[3]);
  rate("usable / evaluable tracks",totals[5],totals[3]);
  Long64_t selectedEvents=totals[0]-totals[7];
  for (bool selectedOnly:{true,false}) {
    Long64_t d=selectedOnly ? selectedEvents : totals[0];
    std::string suffix=selectedOnly ? " / selected events" : " / all events";
    rate("any match"+suffix,totals[8],d); rate("all matched"+suffix,totals[9],d);
    rate("some but not all"+suffix,totals[8]-totals[9],d);
    rate("no match"+suffix,d-totals[8],d);
  }
  rates.Write();
  // Each category row stores an exact integer count, including multiplicities
  // above any fixed histogram range. The run and foil indices are in the key.
  TTree counts("counts","Foil counts by category and index");
  std::string category,key; Long64_t count;
  counts.Branch("category",&category); counts.Branch("key",&key); counts.Branch("count",&count);
  auto save=[&](std::string group,std::string label,Long64_t n){
    category=group; key=label; count=n; counts.Fill();
  };
  for(size_t k=0;k<totals.size();++k) {
    save("total",countNames[k],totals[k]);
    for(auto const& r:byRun) save("run "+std::to_string(r.first),countNames[k],r.second[k]);
  }
  for(auto const& f:byFoil) for(int k=0;k<3;++k)
    save("foil "+std::to_string(f.first),countNames[3+k],f.second[k]);
  for(auto const& v:truthStatuses) save("selected truth status",std::to_string(v.first),v.second);
  for(auto const& v:multiplicities) save("saved multiplicity",std::to_string(v.first),v.second);
  for(auto const& v:diagnostics) save("diagnostic",v.first,v.second);
  counts.Write();
  printed<<"\n"<<foilPresenceReport(input,plots);
  std::cout<<printed.str();
  if(terminalText) *terminalText=printed.str();
  return totals[0];
}

