#ifndef EXTRAPOLATION_PLOTS_H
#define EXTRAPOLATION_PLOTS_H
#include "TCanvas.h"
#include "TFile.h"
#include "TSystem.h"
#include <cmath>
#include <memory>
#include <stdexcept>
#include <string>
#include <vector>
#include "TH1D.h"
#include "TLatex.h"
#include "TROOT.h"
#include "TTree.h"
#include <algorithm>
#include <fstream>
#include <map>
#include <sstream>

// The TSV is installed next to this header and shared with Python. No shell calls.
inline void writeExtrapolationPDFs(TFile& input, const std::string& directory,
                                   const std::vector<std::string>& studies) {
  std::string header=__FILE__;
  auto slash=header.find_last_of("/\\");
  std::string config=(slash==std::string::npos ? "" : header.substr(0,slash+1))+"extrapolation_histograms.tsv";
  std::ifstream stream(config);
  if(!stream) throw std::runtime_error("Cannot read histogram definitions: "+config);
  std::vector<std::vector<std::string>> specs;
  std::string line;
  while(std::getline(stream,line)) {
    if(line.empty() || line[0]=='#') continue;
    std::stringstream row(line); std::vector<std::string> fields; std::string field;
    while(std::getline(row,field,'\t')) fields.push_back(field);
    if(fields.size()!=7) throw std::runtime_error("Malformed histogram definition");
    specs.push_back(fields);
  }
  for(auto const& study:studies) {
    std::string pdf=directory+"/"+study+".pdf";
    if(!gSystem->AccessPathName(pdf.c_str())) throw std::runtime_error("PDF already exists: "+pdf);
  }
  for(auto const& study:studies) {
    std::string pdf=directory+"/"+study+".pdf";
    TCanvas canvas("extrapolation_pdf","Extrapolation histograms",1000,700);
    canvas.Print((pdf+"[").c_str());
    try {
      for(auto const& spec:specs) {
        if(spec[0]!=study) continue;
        auto tree=input.Get<TTree>(spec[1].c_str());
        if(!tree) throw std::runtime_error("Missing histogram tree "+spec[1]);
        const auto oldEstimate=tree->GetEstimate();
        std::string selection="TMath::Finite("+spec[2]+")";
        if(!spec[3].empty()) selection+="&&("+spec[3]+")";
        auto n=tree->Draw(spec[2].c_str(),selection.c_str(),"goff");
        if(n>=tree->GetEstimate()) {
          tree->SetEstimate(n+1);
          n=tree->Draw(spec[2].c_str(),selection.c_str(),"goff");
        }
        if(n<0) { tree->SetEstimate(oldEstimate); throw std::runtime_error("Invalid histogram expression: "+spec[2]); }
        std::vector<double> values;
        if(n) values.assign(tree->GetV1(),tree->GetV1()+n);
        tree->SetEstimate(oldEstimate);
        canvas.Clear();
        canvas.SetBottomMargin(.18);
        std::unique_ptr<TH1D> hist;
        if(spec[6]=="category" && n) {
          std::map<double,Long64_t> counts;
          for(auto v:values) ++counts[v];
          hist.reset(new TH1D("extrapolation_plot",spec[4].c_str(),counts.size(),0,counts.size()));
          int bin=0;
          for(auto const& item:counts) {
            ++bin; hist->SetBinContent(bin,item.second);
            hist->GetXaxis()->SetBinLabel(bin,std::to_string(static_cast<Long64_t>(item.first)).c_str());
          }
        } else {
          double lo=0,hi=1;
          if(n) {
            auto range=std::minmax_element(values.begin(),values.end()); lo=*range.first; hi=*range.second;
            double pad=hi>lo ? (hi-lo)*.01 : std::max(1.,std::abs(lo)*.01);
            lo-=pad; hi+=pad;
          }
          hist.reset(new TH1D("extrapolation_plot",spec[4].c_str(),60,lo,hi));
          for(auto v:values) hist->Fill(v);
        }
        hist->SetDirectory(nullptr); hist->SetStats(false);
        hist->GetXaxis()->SetTitle(spec[5].c_str());
        hist->GetYaxis()->SetTitle(("Entries (finite selected N="+std::to_string(n)+")").c_str());
        hist->Draw("HIST");
        TLatex caption; caption.SetNDC(); caption.SetTextSize(.022);
        caption.DrawLatex(.12,.025,("Selection: "+(spec[3].empty()?"all rows":spec[3])).c_str());
        if(!n) caption.DrawLatex(.3,.5,"No finite selected entries");
        canvas.Print(pdf.c_str());
      }
    } catch(...) { canvas.Print((pdf+"]").c_str()); gSystem->Unlink(pdf.c_str()); throw; }
    canvas.Print((pdf+"]").c_str());
  }
}
#endif
