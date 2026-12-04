#include <vector>
#include <iostream>

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 25.0;
const float PT2_THRES = 8.0;
const double cent_bins[] = { 0, 10, 30, 50, 100 };
const int n_cent_bins = sizeof(cent_bins) / sizeof(double) - 1;

void myText( double x, double y, int color, const char * text, float size = 0.04 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

int plot_cent(
  const int CENT = 0,
  const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/results/dr_04_grl_v4/analyze_output.root",
  const std::string & infile_mode = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/results/dr_03_grl_v2/analyze_output.root",
  const std::string & outdir = "plots_comp"
) 
{

  SetsPhenixStyle();
  gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );

  auto f = new TFile( infile.c_str(), "READ" );
  if ( !f || f->IsZombie() ) {
    std::cerr << " failed to open file " << infile << std::endl;
    return -1;
  }
  
  auto h2_cent_sumet = (TH2D*) f->Get("h2_cent_sumet") -> Clone("h2_cent_sumet");
  auto h1_cent = (TH1D*) f->Get("h1_cent") -> Clone("h1_cent");

  auto h1_dphi_cent = (TH1D*) f->Get( Form("h1_dphi_cent%d",CENT) ) -> Clone( Form("h1_dphi_cent%d",CENT) );
  auto h1_dphi_cent_nassoc1 = (TH1D*) f->Get( Form("h1_dphi_cent%d_nassoc1",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc1",CENT) );
  auto h1_dphi_cent_nassoc2 = (TH1D*) f->Get( Form("h1_dphi_cent%d_nassoc2",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc2",CENT) );
  auto h1_dphi_cent_nassoc2_near = (TH1D*) f->Get( Form("h1_dphi_cent%d_nassoc2_near",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc2_near",CENT) );

  auto h1_dR_cent = (TH1D*) f->Get( Form("h1_dR_cent%d",CENT) ) -> Clone( Form("h1_dR_cent%d",CENT) );
  auto h1_dR_cent_nassoc1 = (TH1D*) f->Get( Form("h1_dR_cent%d_nassoc1",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc1",CENT) );
  auto h1_dR_cent_nassoc2 = (TH1D*) f->Get( Form("h1_dR_cent%d_nassoc2",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc2",CENT) );
  auto h1_dR_cent_nassoc2_near = (TH1D*) f->Get( Form("h1_dR_cent%d_nassoc2_near",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc2_near",CENT) );

  auto h2_dphi_cent = (TH2D*) f->Get( Form("h2_dphi_cent%d",CENT) ) -> Clone( Form("h2_dphi_cent%d",CENT) );
  auto h2_dphi_cent_near = (TH2D*) f->Get( Form("h2_dphi_cent%d_near",CENT) ) -> Clone( Form("h2_dphi_cent%d_near",CENT) );

  auto h2_eta_phi_cent = (TH2D*) f->Get( Form("h2_eta_phi_cent%d",CENT) ) -> Clone( Form("h2_eta_phi_cent%d",CENT) );
  auto h2_eta_phi_cent_near = (TH2D*) f->Get( Form("h2_eta_phi_cent%d_near",CENT) ) -> Clone( Form("h2_eta_phi_cent%d_near",CENT) );

  auto h2_dphi_sub_cent = (TH2D*) f->Get( Form("h2_dphi_sub_cent%d",CENT) ) -> Clone( Form("h2_dphi_sub_cent%d",CENT) );
  
  h2_cent_sumet->SetDirectory(0);
  h1_cent->SetDirectory(0);
  h1_dphi_cent->SetDirectory(0);
  h1_dphi_cent_nassoc1->SetDirectory(0);
  h1_dphi_cent_nassoc2->SetDirectory(0);
  h1_dphi_cent_nassoc2_near->SetDirectory(0);
  h1_dR_cent->SetDirectory(0);
  h1_dR_cent_nassoc1->SetDirectory(0);
  h1_dR_cent_nassoc2->SetDirectory(0);
  h1_dR_cent_nassoc2_near->SetDirectory(0);
  h2_dphi_cent->SetDirectory(0);
  h2_dphi_cent_near->SetDirectory(0);
  h2_eta_phi_cent->SetDirectory(0);
  h2_eta_phi_cent_near->SetDirectory(0);
  h2_dphi_sub_cent->SetDirectory(0);
  std::cout << " selected events = " << h2_cent_sumet->Integral();
  f -> Close();
  auto f_mode = new TFile( infile_mode.c_str(), "READ" );
  if ( !f_mode || f_mode->IsZombie() ) {
    std::cerr << " failed to open file " << infile_mode << std::endl;
    return -1;
  }
  auto h2_cent_sumet_mod = (TH2D*) f_mode->Get("h2_cent_sumet") -> Clone("h2_cent_sumet_mod");
  auto h1_dphi_cent_mod = (TH1D*) f_mode->Get( Form("h1_dphi_cent%d",CENT) ) -> Clone( Form("h1_dphi_cent%d_mod",CENT) );
  auto h1_dphi_cent_nassoc1_mod = (TH1D*) f_mode->Get( Form("h1_dphi_cent%d_nassoc1",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc1_mod",CENT) );
  auto h1_dphi_cent_nassoc2_mod = (TH1D*) f_mode->Get( Form("h1_dphi_cent%d_nassoc2",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc2_mod",CENT) );
  auto h1_dphi_cent_nassoc2_near_mod = (TH1D*) f_mode->Get( Form("h1_dphi_cent%d_nassoc2_near",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc2_near_mod",CENT) );
  
  auto h1_dR_cent_mod = (TH1D*) f_mode->Get( Form("h1_dR_cent%d",CENT) ) -> Clone( Form("h1_dR_cent%d_mod",CENT) );
  auto h1_dR_cent_nassoc1_mod = (TH1D*) f_mode->Get( Form("h1_dR_cent%d_nassoc1",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc1_mod",CENT) );
  auto h1_dR_cent_nassoc2_mod = (TH1D*) f_mode->Get( Form("h1_dR_cent%d_nassoc2",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc2_mod",CENT) );
  auto h1_dR_cent_nassoc2_near_mod = (TH1D*) f_mode->Get( Form("h1_dR_cent%d_nassoc2_near",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc2_near_mod",CENT) );
  h2_cent_sumet_mod->SetDirectory(0);
  h1_dphi_cent_mod->SetDirectory(0);
  h1_dphi_cent_nassoc1_mod->SetDirectory(0);
  h1_dphi_cent_nassoc2_mod->SetDirectory(0);
  h1_dphi_cent_nassoc2_near_mod->SetDirectory(0);
  h1_dR_cent_mod->SetDirectory(0);
  h1_dR_cent_nassoc1_mod->SetDirectory(0);
  h1_dR_cent_nassoc2_mod->SetDirectory(0);
  h1_dR_cent_nassoc2_near_mod->SetDirectory(0);

  std::cout << " selected events (mode) = " << h2_cent_sumet_mod->Integral() << std::endl;

  // float nlead = h2_cent_sumet ->Integral( h2_cent_sumet->GetXaxis()->FindBin(cent_bins[CENT]+0.1), h2_cent_sumet->GetXaxis()->FindBin(cent_bins[CENT+1]-0.1) );
  // float nlead_mod = h2_cent_sumet_mod ->Integral( h2_cent_sumet_mod->GetXaxis()->FindBin(cent_bins[CENT]+0.1), h2_cent_sumet_mod->GetXaxis()->FindBin(cent_bins[CENT+1]-0.1) );
  h2_cent_sumet -> GetXaxis() -> SetRangeUser( cent_bins[CENT], cent_bins[CENT+1] );
  h2_cent_sumet_mod -> GetXaxis() -> SetRangeUser( cent_bins[CENT], cent_bins[CENT+1] );
  float nlead = h2_cent_sumet -> Integral();
  float nlead_mod = h2_cent_sumet_mod -> Integral();  
  if ( nlead_mod > 0 ) {
    h1_dphi_cent_mod -> Scale( 1.0 / nlead_mod , "width" );
    h1_dphi_cent_nassoc1_mod -> Scale( 1.0 / nlead_mod , "width" );
    h1_dphi_cent_nassoc2_mod -> Scale( 1.0 / nlead_mod , "width" );
    h1_dphi_cent_nassoc2_near_mod -> Scale( 1.0 / nlead_mod , "width" );
  }
  if ( nlead > 0 ) {
    h1_dphi_cent -> Scale( 1.0 / nlead , "width" );
    h1_dphi_cent_nassoc1 -> Scale( 1.0 / nlead , "width" );
    h1_dphi_cent_nassoc2 -> Scale( 1.0 / nlead , "width" );
    h1_dphi_cent_nassoc2_near -> Scale( 1.0 / nlead , "width" );
  }

  std::string SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}} #it{Internal}";
  std::string DATATAG = "2024 Au+Au #sqrt{#it{s}_{_{NN}}} = 200 GeV";
  std::string CENTTAG = Form("%d-%d%%", int(cent_bins[CENT]), int(cent_bins[CENT+1]) );
  std::string PT1TAG = Form("#it{p}_{T,1} #geq %.1f GeV", PT1_THRES);
  std::string PT2TAG = Form("#it{p}_{T}^{assoc.} #geq %.1f GeV", PT2_THRES);

  auto c = new TCanvas();

  float max_near =0 , max_away = 0;
  float max_near_nassoc1 = 0, max_away_nassoc1 = 0;
  float max_near_nassoc2 = 0, max_away_nassoc2 = 0;
  float max_near_nassoc2_near = 0, max_away_nassoc2_near = 0;
  float max_near_mod = 0, max_away_mod = 0;
  float max_near_nassoc1_mod = 0, max_away_nassoc1_mod = 0;
  float max_near_nassoc2_mod = 0, max_away_nassoc2_mod = 0;
  float max_near_nassoc2_near_mod = 0, max_away_nassoc2_near_mod = 0;
  const float near_min = 0.2, near_max = 1.0;
  const float away_min = TMath::Pi() - (near_max - near_min), away_max = TMath::Pi();
  {
    max_near = h1_dphi_cent -> Integral( h1_dphi_cent->GetXaxis()->FindBin(near_min), h1_dphi_cent->GetXaxis()->FindBin(near_max) );
    max_away = h1_dphi_cent -> Integral( h1_dphi_cent->GetXaxis()->FindBin(away_min), h1_dphi_cent->GetXaxis()->FindBin(away_max) );
    max_near_nassoc1 = h1_dphi_cent_nassoc1 -> Integral( h1_dphi_cent_nassoc1->GetXaxis()->FindBin(near_min), h1_dphi_cent_nassoc1->GetXaxis()->FindBin(near_max) );
    max_away_nassoc1 = h1_dphi_cent_nassoc1 -> Integral( h1_dphi_cent_nassoc1->GetXaxis()->FindBin(away_min), h1_dphi_cent_nassoc1->GetXaxis()->FindBin(away_max) );
    max_near_nassoc2 = h1_dphi_cent_nassoc2 -> Integral( h1_dphi_cent_nassoc2->GetXaxis()->FindBin(near_min), h1_dphi_cent_nassoc2->GetXaxis()->FindBin(near_max) );
    max_away_nassoc2 = h1_dphi_cent_nassoc2 -> Integral( h1_dphi_cent_nassoc2->GetXaxis()->FindBin(away_min), h1_dphi_cent_nassoc2->GetXaxis()->FindBin(away_max) );
    max_near_nassoc2_near = h1_dphi_cent_nassoc2_near -> Integral( h1_dphi_cent_nassoc2_near->GetXaxis()->FindBin(near_min), h1_dphi_cent_nassoc2_near->GetXaxis()->FindBin(near_max) );
    max_away_nassoc2_near = h1_dphi_cent_nassoc2_near -> Integral( h1_dphi_cent_nassoc2_near->GetXaxis()->FindBin(away_min), h1_dphi_cent_nassoc2_near->GetXaxis()->FindBin(away_max) );
    max_near_mod = h1_dphi_cent_mod -> Integral( h1_dphi_cent_mod->GetXaxis()->FindBin(near_min), h1_dphi_cent_mod->GetXaxis()->FindBin(near_max) );
    max_away_mod = h1_dphi_cent_mod -> Integral( h1_dphi_cent_mod->GetXaxis()->FindBin(away_min), h1_dphi_cent_mod->GetXaxis()->FindBin(away_max) );
    max_near_nassoc1_mod = h1_dphi_cent_nassoc1_mod -> Integral( h1_dphi_cent_nassoc1_mod->GetXaxis()->FindBin(near_min), h1_dphi_cent_nassoc1_mod->GetXaxis()->FindBin(near_max) );
    max_away_nassoc1_mod = h1_dphi_cent_nassoc1_mod -> Integral( h1_dphi_cent_nassoc1_mod->GetXaxis()->FindBin(away_min), h1_dphi_cent_nassoc1_mod->GetXaxis()->FindBin(away_max) );
    max_near_nassoc2_mod = h1_dphi_cent_nassoc2_mod -> Integral( h1_dphi_cent_nassoc2_mod->GetXaxis()->FindBin(near_min), h1_dphi_cent_nassoc2_mod->GetXaxis()->FindBin(near_max) );
    max_away_nassoc2_mod = h1_dphi_cent_nassoc2_mod -> Integral( h1_dphi_cent_nassoc2_mod->GetXaxis()->FindBin(away_min), h1_dphi_cent_nassoc2_mod->GetXaxis()->FindBin(away_max) );
    max_near_nassoc2_near_mod = h1_dphi_cent_nassoc2_near_mod -> Integral( h1_dphi_cent_nassoc2_near_mod->GetXaxis()->FindBin(near_min), h1_dphi_cent_nassoc2_near_mod->GetXaxis()->FindBin(near_max) );
    max_away_nassoc2_near_mod = h1_dphi_cent_nassoc2_near_mod -> Integral( h1_dphi_cent_nassoc2_near_mod->GetXaxis()->FindBin(away_min), h1_dphi_cent_nassoc2_near_mod->GetXaxis()->FindBin(away_max) );

    float tot = h1_dphi_cent -> Integral( );
    float tot_nassoc1 = h1_dphi_cent_nassoc1 -> Integral( );
    float tot_nassoc2 = h1_dphi_cent_nassoc2 -> Integral( );
    float tot_nassoc2_near = h1_dphi_cent_nassoc2_near -> Integral( );
    float tot_mod = h1_dphi_cent_mod -> Integral( );
    float tot_nassoc1_mod = h1_dphi_cent_nassoc1_mod -> Integral( );
    float tot_nassoc2_mod = h1_dphi_cent_nassoc2_mod -> Integral( );
    float tot_nassoc2_near_mod = h1_dphi_cent_nassoc2_near_mod -> Integral( );
   

    max_near/= tot;
    max_away/= tot;
    max_near_nassoc1/= tot_nassoc1;
    max_away_nassoc1/= tot_nassoc1;
    max_near_nassoc2/= tot_nassoc2;
    max_away_nassoc2/= tot_nassoc2;
    max_near_nassoc2_near/= tot_nassoc2_near;
    max_away_nassoc2_near/= tot_nassoc2_near;
    max_near_mod/= tot_mod;
    max_away_mod/= tot_mod;
    max_near_nassoc1_mod/= tot_nassoc1_mod;
    max_away_nassoc1_mod/= tot_nassoc1_mod;
    max_near_nassoc2_mod/= tot_nassoc2_mod;
    max_away_nassoc2_mod/= tot_nassoc2_mod;

    // auto
    //

    std::cout << " near side % = " << max_near * 100 << "%, away side % = " << max_away * 100 << "%" << std::endl;
    std::cout << " nassoc1 near side % = " << max_near_nassoc1 * 100 << "%, nassoc1 away side % = " << max_away_nassoc1 * 100 << "%" << std::endl;
    std::cout << " nassoc2 near side % = " << max_near_nassoc2 * 100 << "%, nassoc2 away side % = " << max_away_nassoc2 * 100 << "%" << std::endl;
    std::cout << " nassoc2 near side (near) % = " << max_near_nassoc2_near * 100 << "%, nassoc2 away side (near) % = " << max_away_nassoc2_near * 100 << "%" << std::endl;
    std::cout << " model near side % = " << max_near_mod * 100 << "%, model away side % = " << max_away_mod * 100 << "%" << std::endl;
    std::cout << " model nassoc1 near side % = " << max_near_nassoc1_mod * 100 << "%, model nassoc1 away side % = " << max_away_nassoc1_mod * 100 << "%" << std::endl;
    std::cout << " model nassoc2 near side % = " << max_near_nassoc2_mod * 100 << "%, model nassoc2 away side % = " << max_away_nassoc2_mod * 100 << "%" << std::endl;
    std::cout << " model nassoc2 near side (near) % = " << max_near_nassoc2_near_mod * 100 << "%, model nassoc2 away side (near) % = " << max_away_nassoc2_near_mod * 100 << "%" << std::endl;

    TGraphErrors * g = new TGraphErrors(2);
    g->SetPoint(0, 0.5, max_near * 100 );
    g->SetPoint(1, 1.5, max_away * 100 );
    g->SetPointError(0, 0, max_near * 100 * (1 - max_near) );
    g->SetPointError(1, 0, max_away * 100 * (1 - max_away) );
    g->SetMarkerStyle(20);
    g->SetMarkerSize(1.5);
    g->SetMarkerColor(kBlack);
    g->Draw("AP");
    TGraphErrors * g_nassoc1 = new TGraphErrors(2);
    g_nassoc1->SetPoint(0, 0.5, max_near_nassoc1 * 100 );
    g_nassoc1->SetPoint(1, 1.5, max_away_nassoc1 * 100 );
    g_nassoc1->SetPointError(0, 0, max_near_nassoc1 * 100 * (1 - max_near_nassoc1) );
    g_nassoc1->SetPointError(1, 0, max_away_nassoc1 * 100 * (1 - max_away_nassoc1) );
    g_nassoc1->SetMarkerStyle(20);
    g_nassoc1->SetMarkerSize(1.5);
    g_nassoc1->SetMarkerColor(kRed+2);
    g_nassoc1->Draw("P same");
    TGraphErrors * g_nassoc2 = new TGraphErrors(2);
    g_nassoc2->SetPoint(0, 0.5, max_near_nassoc2 * 100 );
    g_nassoc2->SetPoint(1, 1.5, max_away_nassoc2 * 100 );
    g_nassoc2->SetPointError(0, 0, max_near_nassoc2 * 100 * (1 - max_near_nassoc2) );
    g_nassoc2->SetPointError(1, 0, max_away_nassoc2 * 100 * (1 - max_away_nassoc2) );
    g_nassoc2->SetMarkerStyle(20);
    g_nassoc2->SetMarkerSize(1.5);
    g_nassoc2->SetMarkerColor(kAzure-2);
    g_nassoc2->Draw("P same");
    TGraphErrors * g_nassoc2_near = new TGraphErrors(2);
    g_nassoc2_near->SetPoint(0, 0.5, max_near_nassoc2_near * 100 );
    g_nassoc2_near->SetPoint(1, 1.5, max_away_nassoc2_near * 100 );
    g_nassoc2_near->SetPointError(0, 0, max_near_nassoc2_near * 100 * (1 - max_near_nassoc2_near) );
    g_nassoc2_near->SetPointError(1, 0, max_away_nassoc2_near * 100 * (1 - max_away_nassoc2_near) );
    g_nassoc2_near->SetMarkerStyle(20);
    g_nassoc2_near->SetMarkerSize(1.5);
    g_nassoc2_near->SetMarkerColor(kGreen+2);
    g_nassoc2_near->Draw("P same"); 

    //   SPHENIXTAG, DATATAG, CENTTAG,
    //   Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
    // };
    // double x = 0.35, y = 0.88, dy = 0.06;
    // for ( size_t i = 0; i < tags.size(); i++ ) {
    //   myText( x, y - i * dy, kBlack, tags[i].c_str() );
    // }

    myText( 0.5, 0.05, kBlack, "near side", 0.05 );
    myText( 1.5, 0.05, kBlack, "away side", 0.05 );
    c->SaveAs( Form("%s/cent%d_dphi_comparison.png", outdir.c_str(), CENT) );
  }
  
  //plot the % in near and away side for each distribution, to see if the model describes the data better in near or away side
  // dphi with nassoc selections
  {
    h1_dphi_cent -> SetLineColor(kBlack);
    h1_dphi_cent -> SetTitle( Form(";#Delta#phi;1/N_{trig}dN^{assoc}/d#Delta#phi") );
    h1_dphi_cent -> GetYaxis() -> SetRangeUser( 0, h1_dphi_cent->GetMaximum() * 1.5 );
    h1_dphi_cent -> Draw("HIST");
    double yield = h1_dphi_cent->Integral( h1_dphi_cent->GetXaxis()->FindBin(1.0), h1_dphi_cent->GetXaxis()->FindBin(1.5) );
    double yield_mod = h1_dphi_cent_mod->Integral( h1_dphi_cent_mod->GetXaxis()->FindBin(1.0), h1_dphi_cent_mod->GetXaxis()->FindBin(1.5) );
    double scale = yield_mod > 0 ? yield / yield_mod : 1.0;

    double yield_nassoc1 = h1_dphi_cent_nassoc1->Integral( h1_dphi_cent_nassoc1->GetXaxis()->FindBin(1.0), h1_dphi_cent_nassoc1->GetXaxis()->FindBin(1.5) );
    double yield_nassoc1_mod = h1_dphi_cent_nassoc1_mod->Integral( h1_dphi_cent_nassoc1_mod->GetXaxis()->FindBin(1.0), h1_dphi_cent_nassoc1_mod->GetXaxis()->FindBin(1.5) );
    double scale_nassoc1 = yield_nassoc1_mod > 0 ? yield_nassoc1 / yield_nassoc1_mod : 1.0;

    double yield_nassoc2 = h1_dphi_cent_nassoc2->Integral( h1_dphi_cent_nassoc2->GetXaxis()->FindBin(1.0), h1_dphi_cent_nassoc2->GetXaxis()->FindBin(1.5) );
    double yield_nassoc2_mod = h1_dphi_cent_nassoc2_mod->Integral( h1_dphi_cent_nassoc2_mod->GetXaxis()->FindBin(1.0), h1_dphi_cent_nassoc2_mod->GetXaxis()->FindBin(1.5) );
    double scale_nassoc2 = yield_nassoc2_mod > 0 ? yield_nassoc2 / yield_nassoc2_mod : 1.0;

    double yield_nassoc2_near = h1_dphi_cent_nassoc2_near->Integral( h1_dphi_cent_nassoc2_near->GetXaxis()->FindBin(1.0), h1_dphi_cent_nassoc2_near->GetXaxis()->FindBin(1.5) );
    double yield_nassoc2_near_mod = h1_dphi_cent_nassoc2_near_mod->Integral( h1_dphi_cent_nassoc2_near_mod->GetXaxis()->FindBin(1.0), h1_dphi_cent_nassoc2_near_mod->GetXaxis()->FindBin(1.5) );
    double scale_nassoc2_near = yield_nassoc2_near_mod > 0 ? yield_nassoc2_near / yield_nassoc2_near_mod : 1.0;

    // h1_dphi_cent_nassoc1 -> SetLineColor(kRed+2);
    // h1_dphi_cent_nassoc1 -> Draw("HIST same");
    // h1_dphi_cent_nassoc2 -> SetLineColor(kAzure-2);
    // h1_dphi_cent_nassoc2 -> Draw("HIST same");
    // h1_dphi_cent_nassoc2_near -> SetLineColor(kGreen+2);
    // h1_dphi_cent_nassoc2_near -> Draw("HIST same");

    h1_dphi_cent_mod -> SetLineColor(kBlack);
    h1_dphi_cent_mod -> Scale( scale );
    h1_dphi_cent_mod -> SetLineStyle(2);
    h1_dphi_cent_mod -> Draw("HIST same");
    
    // h1_dphi_cent_nassoc1_mod -> SetLineColor(kRed);
    // h1_dphi_cent_nassoc1_mod -> Scale( scale_nassoc1 );
    // h1_dphi_cent_nassoc1_mod -> SetLineStyle(2);
    // h1_dphi_cent_nassoc1_mod -> Draw("HIST same");

    // h1_dphi_cent_nassoc2_mod -> SetLineColor(kAzure-2);
    // h1_dphi_cent_nassoc2_mod -> SetLineColor(kAzure-2);
    // h1_dphi_cent_nassoc2_mod -> Scale( scale_nassoc2 );
    // h1_dphi_cent_nassoc2_mod -> SetLineStyle(2);
    // h1_dphi_cent_nassoc2_mod -> Draw("HIST same");
    
    // h1_dphi_cent_nassoc2_near_mod -> SetLineColor(kGreen+2);
    // h1_dphi_cent_nassoc2_near_mod -> Scale( scale_nassoc2_near );
    // h1_dphi_cent_nassoc2_near_mod -> SetLineStyle(2);
    // h1_dphi_cent_nassoc2_near_mod -> Draw("HIST same");

    std::vector<std::string> tags = { 
      SPHENIXTAG, DATATAG, CENTTAG,
      Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
    };
    double x = 0.35, y = 0.88, dy = 0.06;
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }


    y -= tags.size() * dy;
    // myText( x, y, kRed+2, "#it{N}_{assoc} = 1" );
    // myText( x, y - dy, kAzure-2, "#it{N}_{assoc} #geq 2" );
    // myText( x, y - 2*dy, kGreen+2, "#it{N}_{assoc} #geq 2  (#Delta#phi < 0.8)" );
    c->Print( Form("%s/h1_dphi_cent%d_nassoc.pdf", outdir.c_str(), CENT) );


  }

  return 0;

}

int compdr() 
{

  int CENT = 0;
  plot_cent( 0 );
  plot_cent( 1 );
  plot_cent( 2 ); 
  return 0;
  // return plot_cent( CENT );
}