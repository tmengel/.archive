// -- c++ includes --
#include <iostream>
#include <memory>
#include <string>
#include <format>

// -- root includes --
#include <TFile.h>
#include <TSystem.h>

#include <calib_emc_pi0/pi0EtaByEta.h>
R__LOAD_LIBRARY(libcalibCaloEmc_pi0.so)

void doFitAndCalibUpdate(const std::string &hist_fname = "/sphenix/user/tmengel/AuAu-Dijets/skimmer/rootfiles/54912_new.root")
{
  std::unique_ptr<pi0EtaByEta> caFit = std::make_unique<pi0EtaByEta>("calomodulename", "bla.root");

  auto f = TFile::Open(hist_fname.c_str(), "UPDATE");
  TH1F * h1_invmass = (TH1F*) f->Get("h_InvMass");
  if (!h1_invmass)
  {
      std::cerr << "Error: Could not find histogram 'h_InvMass' in file: " << hist_fname << std::endl;
      gSystem->Exit(1);
  }

  auto h1_fit = (TH1F*)caFit->fitHistogram(h1_invmass);
  auto c = new TCanvas("c", "c", 1200, 800);
  gPad->SetLeftMargin(0.15);
  gPad->SetBottomMargin(0.15);
  gPad->SetTopMargin(0.05);
  gPad->SetRightMargin(0.05);
  h1_invmass->SetLineColor(kBlack);

  h1_invmass->SetMarkerColor(kBlack);
  h1_invmass->SetMarkerStyle(20);
  h1_invmass->SetMarkerSize(1.2);
  h1_invmass->SetLineWidth(2);
  h1_invmass->GetXaxis()->SetTitle("M_{#gamma#gamma} [GeV]");
  h1_invmass->GetYaxis()->SetTitle("Counts");
  h1_invmass->GetYaxis()->SetTitleOffset(1.5);
  float max_y = h1_invmass->GetMaximum() * 1.2;

  h1_invmass->GetYaxis()->SetRangeUser(0, max_y);
  h1_invmass->Draw("P");
  h1_fit->SetLineColor(kRed);
  h1_fit->SetLineWidth(2);
  h1_fit->Draw("SAME");
  c->SaveAs("invmass_fit.png");

  f->cd();
  f->Close();
  gSystem->Exit(0);
  
}