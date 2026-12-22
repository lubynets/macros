//
// Created by oleksii on 03.07.25.
//
#include "HelperGeneral.hpp"
#include "HelperMath.hpp"
#include "HelperPlot.hpp"

#include <TGraphErrors.h>
#include <TH1.h>
#include <TStyle.h>

#include <algorithm>
#include <iostream>
#include <numeric>
#include <utility>

using namespace HelperGeneral;
using namespace HelperMath;
using namespace HelperPlot;

std::pair<double, double> EvaluateAverageExcludingOutliers(const std::vector<double>& values, const std::vector<double>& errors, double chi2Max = 1.);
std::pair<double, double> EvaluateAverageExcludingOutliers(const TGraphErrors* graph, double from=-1e9, double to=1e9, double chi2Max=1.);

std::pair<double, double> EvaluateMedian(const std::vector<double>& values, const std::vector<double>& errors);
std::pair<double, double> EvaluateMedian(const TGraphErrors* graph, double from=-1e9, double to=1e9);

// const std::string sliceVarName{"pT"}; const std::string sliceVarUnit{"GeV/c"};
const std::string sliceVarName{"t"}; const std::string sliceVarUnit{"ps"};

void complex_vs_bdt_pdfer(const std::string& fileNameTemplate, const std::string& targetSignal, const std::string& wise){
  LoadMacro("styles/mc_qa2.style.cc");
  gStyle->SetMarkerSize(0.6);
  gStyle->SetNdivisions(315, "X");
  gStyle->SetLineWidth(1);
  gStyle->SetPadGridX(true);
  //=================================================================
  std::vector<double> bdtScores{/*0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90*/};
  for(int i=1; i<=99; i++) {
    bdtScores.emplace_back(0.01*i);
  }
  //=================================================================

  std::vector<std::string> variables {
   "RawYieldsSignal",
   "RawYieldsSignalCounted",
   "RawYieldsSigma",
   "RawYieldsMean",
   "RawYieldsSignificance",
   "RawYieldsSgnOverBkg",
   "RawYieldsBkg",
   "RawYieldsChiSquareBkg",
   "RawYieldsChiSquareTotal",
   "RawYieldsDscbAlphaL",
   "RawYieldsDscbAlphaR",
   "RawYieldsDscbNL",
   "RawYieldsDscbNR"
  };

  TFile* fileMarkup = OpenFileWithNullptrCheck(fileNameTemplate + "." + targetSignal + "gt" + to_string_with_precision(bdtScores.at(0), 2) + ".root");
  TH1* histoMarkup = GetObjectWithNullptrCheck<TH1>(fileMarkup, "h" + variables.at(0));
  std::vector<float> lifeTimeRanges;
  for(int iBin=1; iBin<=histoMarkup->GetNbinsX()+1; ++iBin) {
    lifeTimeRanges.emplace_back(histoMarkup->GetBinLowEdge(iBin));
  }

  HelperMath::tensor2<TGraphErrors*> graphVar = HelperMath::make_tensor<TGraphErrors*, 2>({variables.size(), lifeTimeRanges.size()-1}, nullptr);
  HelperMath::tensor2<TGraphErrors*> graphErr = HelperMath::make_tensor<TGraphErrors*, 2>({variables.size(), lifeTimeRanges.size()-1}, nullptr);
  int iExistingVar{0};
  for(int iVar=0, nVars=variables.size(); iVar<nVars; ++iVar) {
    histoMarkup = fileMarkup->Get<TH1>(("h" + variables.at(iExistingVar)).c_str());
    if(histoMarkup == nullptr) {
      variables.erase(variables.begin() + iExistingVar);
      continue;
    }
    const std::string& yAxisTitle = histoMarkup->GetYaxis()->GetTitle();
    for(int iT=0, nTs=lifeTimeRanges.size()-1; iT<nTs; ++iT) {
      auto& gra = graphVar.at(iExistingVar).at(iT);
      gra = new TGraphErrors();
      gra->SetName(("gr" + variables.at(iExistingVar) + "_" + + "_" + sliceVarName + std::to_string(iT)).c_str());
      gra->SetTitle(("bin #" + std::to_string(iT+1) + "#; " + sliceVarName + "#in (" + to_string_with_precision(lifeTimeRanges.at(iT), 2) + "#; " + to_string_with_precision(lifeTimeRanges.at(iT+1), 2) + ") " + sliceVarUnit).c_str());
      gra->GetXaxis()->SetTitle(("bdt score " + targetSignal).c_str());
      gra->GetYaxis()->SetTitle(yAxisTitle.c_str());

      auto& gre = graphErr.at(iExistingVar).at(iT);
      gre = new TGraphErrors();
      gre->SetName(("grErr" + variables.at(iExistingVar) + "_" + + "_T" + std::to_string(iT)).c_str());
      gre->SetTitle(("bin #" + std::to_string(iT+1) + "#; " + sliceVarName + "#in (" + to_string_with_precision(lifeTimeRanges.at(iT), 2) + "#; " + to_string_with_precision(lifeTimeRanges.at(iT+1), 2) + ") " + sliceVarUnit).c_str());
      gre->GetXaxis()->SetTitle(("bdt score " + targetSignal).c_str());
      gre->GetYaxis()->SetTitle((yAxisTitle + " error").c_str());
    } // lifeTimeRanges
    ++iExistingVar;
  } // variables
  fileMarkup->Close();

  for(const auto& score : bdtScores) {
    TFile* fileIn = OpenFileWithNullptrCheck(fileNameTemplate + "." + targetSignal + "gt" + to_string_with_precision(score, 2) + ".root");
    for(int iVar=0, nVars=variables.size(); iVar<nVars; ++iVar) {
      TH1* histoVar = GetObjectWithNullptrCheck<TH1>(fileIn, "h" + variables.at(iVar));
      for(int iT=0, nTs=lifeTimeRanges.size()-1; iT<nTs; ++iT) {
        auto gra = graphVar.at(iVar).at(iT);
        gra->SetPoint(gra->GetN(), score, histoVar->GetBinContent(iT+1));
        gra->SetPointError(gra->GetN()-1, 0, histoVar->GetBinError(iT+1));
        graphErr.at(iVar).at(iT)->SetPoint(gra->GetN()-1, score, histoVar->GetBinError(iT+1));
      } // lifetimeRanges
    } // variables
    fileIn->Close();
  } // bdtScores

  std::string priBra, ccName;

  TFile* fileOutFix = TFile::Open((fileNameTemplate + "." + targetSignal + "_fix.root").c_str(), "recreate");
  for(int iVar=0, nVars=variables.size(); iVar<nVars; ++iVar) {
    TH1* hFix = new TH1F(("h" + variables.at(iVar)).c_str(), ("h" + variables.at(iVar)).c_str(), lifeTimeRanges.size()-1, lifeTimeRanges.data());
    for(int iT=0, nTs=lifeTimeRanges.size()-1; iT<nTs; ++iT) {
      if(wise == "var") {
        priBra = lifeTimeRanges.size()-1 == 1 ? "" : iT == 0 ? "(" : iT == lifeTimeRanges.size()-2 ? ")" : "";
        ccName = variables.at(iVar) + "_vs_" + targetSignal;
      } else {
        priBra = variables.size() == 1 ? "" : iVar == 0 ? "(" : iVar == variables.size()-1 ? ")" : "";
        ccName = "T_" + to_string_with_precision(lifeTimeRanges.at(iT), 2) + "_vs_" + targetSignal;
      }
      TCanvas ccVar("ccVar", "");
      ccVar.SetCanvasSize(1200, 800);
      const auto gra = graphVar.at(iVar).at(iT);
      gra->Draw("APE");
      TCanvas ccErr("ccErr", "");
      ccErr.SetCanvasSize(1200, 800);
      graphErr.at(iVar).at(iT)->Draw("AP");

      if(variables.at(iVar) == "RawYieldsMean") HorizontalLine4Graph(massLambdaC, gra)->Draw("same");

      if(variables.at(iVar) == "RawYieldsMean" ||
         variables.at(iVar) == "RawYieldsSigma" ||
         variables.at(iVar) == "RawYieldsDscbAlphaL" ||
         variables.at(iVar) == "RawYieldsDscbAlphaR" ||
         variables.at(iVar) == "RawYieldsDscbNL" ||
         variables.at(iVar) == "RawYieldsDscbNR") {
//         const auto ave = EvaluateAverageExcludingOutliers(gra, -0.01, 0.101);
        const auto ave = EvaluateMedian(gra, -0.01, 0.101);
        auto aveLine = HorizontalLine4Graph(ave.first, gra);
        auto errUpLine = HorizontalLine4Graph(ave.first + ave.second, gra);
        auto errDownLine = HorizontalLine4Graph(ave.first - ave.second, gra);
        aveLine->SetLineStyle(1);
        errUpLine->SetLineStyle(7);
        errDownLine->SetLineStyle(7);
        ccVar.cd();
        for(const auto& line : {aveLine, errUpLine, errDownLine}) {
          line->SetLineColor(kBlack);
          line->Draw("same");
        }
        hFix->SetBinContent(iT+1, ave.first);
        hFix->SetBinError(iT+1, ave.second);
      }

      ccVar.Print((ccName + ".pdf" + priBra).c_str(), "pdf");
      ccErr.Print(("err." + ccName + ".pdf" + priBra).c_str(), "pdf");
    } // lifeTimeRanges
    if(variables.at(iVar) == "RawYieldsMean" ||
       variables.at(iVar) == "RawYieldsSigma" ||
       variables.at(iVar) == "RawYieldsDscbAlphaL" ||
       variables.at(iVar) == "RawYieldsDscbAlphaR" ||
       variables.at(iVar) == "RawYieldsDscbNL" ||
       variables.at(iVar) == "RawYieldsDscbNR") {
      hFix->Write();
    }
    delete hFix;
  } // variables
  fileOutFix->Close();
}

std::pair<double, double> EvaluateAverageExcludingOutliers(const std::vector<double>& values, const std::vector<double>& errors, double chi2Max) {
  if(values.size() != errors.size()) throw std::runtime_error("EvaluateAverageExcludingOutliers() - values.size() != errors.size()");
  const double averageValuePreliminary = std::accumulate(values.begin(), values.end(), 0.) / values.size();
  const double averageErrorPreliminary = std::accumulate(errors.begin(), errors.end(), 0.) / errors.size();
  double sumValues{0.};
  double sumErrors{0.};
  int count{0};
  for(int iEl=0, nEls=values.size(); iEl<nEls; ++iEl) {
    if(std::fabs(values.at(iEl) - averageValuePreliminary) / errors.at(iEl) > std::sqrt(chi2Max)) continue;
    sumValues += values.at(iEl);
    sumErrors += errors.at(iEl);
    ++count;
  }

  return count > 0 ? std::make_pair(sumValues/count, sumErrors/count) : std::make_pair(averageValuePreliminary, averageErrorPreliminary);
}

std::pair<double, double> EvaluateAverageExcludingOutliers(const TGraphErrors* graph, double from, double to, double chi2Max) {
  std::vector<double> values, errors;
  for(int iPoint=0, nPoints=graph->GetN(); iPoint<nPoints; ++iPoint) {
    const double x = graph->GetPointX(iPoint);
    if(x<from || x>to) continue;
    values.emplace_back(graph->GetPointY(iPoint));
    errors.emplace_back(graph->GetErrorY(iPoint));
  }

  return EvaluateAverageExcludingOutliers(values, errors, chi2Max);
}

std::pair<double, double> EvaluateMedian(const std::vector<double>& values, const std::vector<double>& errors) {
  if(values.size() != errors.size()) throw std::runtime_error("EvaluateMedian() - values.size() != errors.size()");
  if(values.empty()) throw std::runtime_error("EvaluateMedian() - values.empty()");

  std::vector<double> sortedValues = values;
  std::vector<double> sortedErrors = errors;

  std::sort(sortedValues.begin(), sortedValues.end());
  std::sort(sortedErrors.begin(), sortedErrors.end());

  const size_t nEls = values.size();
  const size_t iMid = nEls/2;

  const double medianValue = nEls%2 == 0 ? (sortedValues.at(iMid-1) + sortedValues.at(iMid))/2. : sortedValues.at(iMid);
  const double medianError = nEls%2 == 0 ? (sortedErrors.at(iMid-1) + sortedErrors.at(iMid))/2. : sortedErrors.at(iMid);

  return std::make_pair(medianValue, medianError);
}

std::pair<double, double> EvaluateMedian(const TGraphErrors* graph, double from, double to) {
  std::vector<double> values, errors;
  for(int iPoint=0, nPoints=graph->GetN(); iPoint<nPoints; ++iPoint) {
    const double x = graph->GetPointX(iPoint);
    if(x<from || x>to) continue;
    values.emplace_back(graph->GetPointY(iPoint));
    errors.emplace_back(graph->GetErrorY(iPoint));
  }

  return EvaluateMedian(values, errors);
}

int main(int argc, char* argv[]) {
  if (argc < 2) {
    std::cout << "Error! Please use " << std::endl;
    std::cout << " ./complex_vs_bdt_pdfer fileNameTemplate (targetSignal=NP wise=var)" << std::endl;
    exit(EXIT_FAILURE);
  }

  const std::string fileNameTemplate = argv[1];
  const std::string targetSignal = argc > 2 ? argv[2] : "NP";
  const std::string wise = argc > 3 ? argv[3] : "var";
  if(targetSignal != "P" && targetSignal != "NP") throw std::runtime_error("main(): targetSignal must be either 'P' or 'NP'");
  if(wise != "var" && wise != sliceVarName) throw std::runtime_error("main(): wise must be either 'var' or 'T'");

  complex_vs_bdt_pdfer(fileNameTemplate, targetSignal, wise);

  return 0;
}
