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
  const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/calib_run2auau_preIS_2025_grl/analyze_output.root",
  const std::string & outdir = "plots"
) 
{

  bool is_dr04=true;
  if (infile.find("03") != std::string::npos) {
    is_dr04=false;
  }
  SetsPhenixStyle();
  gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );

  // TH2D * h2_cent_sumet = new TH2D("h2_cent_sumet",";Au+Au Centrality [%];Calo #Sigma #it{E}_{T} [GeV]",  101,-0.5,100.5, 210,-100,2000);
  // TH1D * h1_cent = new TH1D("h1_cent",";Au+Au Centrality [%];Counts", n_cent_bins, cent_bins); // helper

  // TH1D * h1_dphi_cent[n_cent_bins];
  // TH1D * h1_dphi_cent_nassoc1[n_cent_bins];
  // TH1D * h1_dphi_cent_nassoc2[n_cent_bins];
  // TH1D * h1_dphi_cent_nassoc2_near[n_cent_bins];
  
  // TH1D * h1_dR_cent[n_cent_bins];
  // TH1D * h1_dR_cent_nassoc1[n_cent_bins];
  // TH1D * h1_dR_cent_nassoc2[n_cent_bins];
  // TH1D * h1_dR_cent_nassoc2_near[n_cent_bins];

  // TH2D * h2_dphi_cent[n_cent_bins];
  // TH2D * h2_dphi_cent_near[n_cent_bins];

  // TH2D * h2_eta_phi_cent[n_cent_bins];
  // TH2D * h2_eta_phi_cent_near[n_cent_bins];

  // TH2D * h2_dphi_sub_cent[n_cent_bins];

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

  auto h1_dphi_cent_deta = (TH1D*) f->Get( Form("h1_dphi_cent%d_deta",CENT) ) -> Clone( Form("h1_dphi_cent%d_deta",CENT) );
  auto h1_dphi_cent_excl = (TH1D*) f->Get( Form("h1_dphi_cent%d_excl",CENT) ) -> Clone( Form("h1_dphi_cent%d_excl",CENT) );
  auto h1_dR_cent_deta = (TH1D*) f->Get( Form("h1_dR_cent%d_deta",CENT) ) -> Clone( Form("h1_dR_cent%d_deta",CENT) );
  auto h1_dR_cent_excl = (TH1D*) f->Get( Form("h1_dR_cent%d_excl",CENT) ) -> Clone( Form("h1_dR_cent%d_excl",CENT) );

  auto h2_dphi_cent = (TH2D*) f->Get( Form("h2_dphi_cent%d",CENT) ) -> Clone( Form("h2_dphi_cent%d",CENT) );
  auto h2_dphi_cent_near = (TH2D*) f->Get( Form("h2_dphi_cent%d_near",CENT) ) -> Clone( Form("h2_dphi_cent%d_near",CENT) );

  auto h2_eta_phi_cent = (TH2D*) f->Get( Form("h2_eta_phi_cent%d",CENT) ) -> Clone( Form("h2_eta_phi_cent%d",CENT) );
  auto h2_eta_phi_cent_near = (TH2D*) f->Get( Form("h2_eta_phi_cent%d_near",CENT) ) -> Clone( Form("h2_eta_phi_cent%d_near",CENT) );

  auto h2_dphi_sub_cent = (TH2D*) f->Get( Form("h2_dphi_sub_cent%d",CENT) ) -> Clone( Form("h2_dphi_sub_cent%d",CENT) );
  
  // detach all histograms from file to avoid issues with file closing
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
  
  h1_dphi_cent_deta->SetDirectory(0);
  h1_dphi_cent_excl->SetDirectory(0);
  h1_dR_cent_deta->SetDirectory(0);
  h1_dR_cent_excl->SetDirectory(0);

  h2_dphi_cent->SetDirectory(0);
  h2_dphi_cent_near->SetDirectory(0);
  h2_eta_phi_cent->SetDirectory(0);
  h2_eta_phi_cent_near->SetDirectory(0);
  h2_dphi_sub_cent->SetDirectory(0);

  std::cout << " selected events = " << h2_cent_sumet->Integral() << std::endl;
  
  f -> Close();

  std::string SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}} #it{Internal}";
  std::string DATATAG = "2024 Au+Au #sqrt{#it{s}_{_{NN}}} = 200 GeV";
  std::string CENTTAG = Form("%d-%d%%", int(cent_bins[CENT]), int(cent_bins[CENT+1]) );
  std::string PT1TAG = Form("#it{p}_{T,1} #geq %.1f GeV", PT1_THRES);
  std::string PT2TAG = Form("#it{p}_{T}^{assoc.} #geq %.1f GeV", PT2_THRES);
  std::string DRTAG = is_dr04 ? "Exclusion #DeltaR < 0.4" : "Area rho method";

  auto c = new TCanvas();
  gPad -> SetRightMargin( 0.12 );
  //h2_cent_sumet
  {
    h2_cent_sumet->Draw("colz");
    double x = 0.6, y = 0.88, dy = 0.06;
    std::vector<std::string> tags = { SPHENIXTAG, DATATAG, CENTTAG, PT1TAG };
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }
    c->Print( Form("%s/h2_cent_sumet.png", outdir.c_str()) );
  }
  // h2_dphi_cent
  {
    h2_dphi_cent->Draw("colz");
    double x = 0.4, y = 0.88, dy = 0.06;
    std::vector<std::string> tags = { SPHENIXTAG, DATATAG, CENTTAG, PT1TAG,  PT2TAG, DRTAG};
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }
    c->Print( Form("%s/h2_dphi_cent%d.png", outdir.c_str(), CENT) );
  }
  // h2_dphi_cent_near
  // {
  //   h2_dphi_cent_near->Draw("colz");
  //   h2_dphi_cent_near -> GetXaxis()->SetRangeUser(0, 1.0);
  //   h2_dphi_cent_near -> GetXaxis()->SetTitle( "|#Delta#phi|" );
  //   double x = 0.4, y = 0.88, dy = 0.06;
  //   std::vector<std::string> tags = { SPHENIXTAG, DATATAG, CENTTAG,  PT1TAG,  PT2TAG, "#Delta#phi < 0.8" };
  //   for ( size_t i = 0; i < tags.size(); i++ ) {
  //     myText( x, y - i * dy, kBlack, tags[i].c_str() );
  //   }
  //   c->Print( Form("%s/h2_dphi_cent%d_near.png", outdir.c_str(), CENT) );
  // }
  // h2_eta_phi_cent
  // {
  //   h2_eta_phi_cent->Draw("colz");
  //   double x = 0.4, y = 0.88, dy = 0.06;
  //   std::vector<std::string> tags = { SPHENIXTAG, DATATAG, CENTTAG, PT1TAG,  PT2TAG };
  //   for ( size_t i = 0; i < tags.size(); i++ ) {
  //     myText( x, y - i * dy, kBlack, tags[i].c_str() );
  //   }
  //   c->Print( Form("%s/h2_eta_phi_cent%d.png", outdir.c_str(), CENT) );
  // }
  // // h2_eta_phi_cent_near
  // {
  //   h2_eta_phi_cent_near->Draw("colz");
  //   // h2_eta_phi_cent_near->GetXaxis()->SetRangeUser(0, 1.0);
  //   double x = 0.4, y = 0.88, dy = 0.06;
  //   std::vector<std::string> tags = { SPHENIXTAG, DATATAG, CENTTAG, PT1TAG,  PT2TAG, "#Delta#phi < 0.8" };
  //   for ( size_t i = 0; i < tags.size(); i++ ) {
  //     myText( x, y - i * dy, kBlack, tags[i].c_str() );
  //   }
  //   c->Print( Form("%s/h2_eta_phi_cent%d_near.png", outdir.c_str(), CENT) );
  // }
  // h2_dphi_sub_cent
  {
    h2_dphi_sub_cent->Draw("colz");
    h2_dphi_sub_cent -> GetYaxis() -> SetRangeUser( 0, 75 );
    h2_dphi_sub_cent->ProfileX()->Draw("same");
    double x = 0.4, y = 0.88, dy = 0.06;
    std::vector<std::string> tags = { SPHENIXTAG, DATATAG, CENTTAG,PT1TAG,  PT2TAG ,DRTAG};
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }
    c->Print( Form("%s/h2_dphi_sub_cent%d.png", outdir.c_str(), CENT) );
  }


  gPad -> SetRightMargin( 0.05 );
  // {
  //   h1_dphi_cent -> SetLineColor(kBlack);
  //   h1_dphi_cent -> SetTitle( Form(";#Delta#phi;Counts") );
  //   h1_dphi_cent -> GetYaxis() -> SetRangeUser( 0, h1_dphi_cent->GetMaximum() * 1.5 );
  //   std::vector<std::string> tags = { 
  //     SPHENIXTAG, DATATAG, CENTTAG,
  //     "Inclusive #Delta#phi" , Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str()) };
  //   h1_dphi_cent -> Draw();
  //   double x = 0.4, y = 0.88, dy = 0.06;
  //   for ( size_t i = 0; i < tags.size(); i++ ) {
  //     myText( x, y - i * dy, kBlack, tags[i].c_str() );
  //   }
  //   c->Print( Form("%s/h1_dphi_cent%d.png", outdir.c_str(), CENT) );

  // }

  // dphi with nassoc selections
  {
    h1_dphi_cent -> SetLineColor(kBlack);
    h1_dphi_cent -> SetTitle( Form(";#Delta#phi;Counts") );
    h1_dphi_cent -> GetYaxis() -> SetRangeUser( 0, h1_dphi_cent->GetMaximum() * 1.5 );
    h1_dphi_cent -> Draw();
    h1_dphi_cent_nassoc1 -> SetLineColor(kRed+2);
    h1_dphi_cent_nassoc1 -> Draw("same");
    h1_dphi_cent_nassoc2 -> SetLineColor(kAzure-2);
    h1_dphi_cent_nassoc2 -> Draw("same");
    h1_dphi_cent_nassoc2_near -> SetLineColor(kGreen+2);
    h1_dphi_cent_nassoc2_near -> Draw("same");
    std::vector<std::string> tags = { 
      SPHENIXTAG, DATATAG, CENTTAG,DRTAG,
      Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
    };
    double x = 0.2, y = 0.88, dy = 0.06;
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }
    // y -= tags.size() * dy;
    x = 0.65;
    y = 0.88;
    myText( x, y, kRed+2, "#it{N}_{assoc} = 1" );
    myText( x, y - dy, kAzure-2, "#it{N}_{assoc} #geq 2" );
    myText( x, y - 2*dy, kGreen+2, "#it{N}_{assoc} #geq 2  (#Delta#phi < 0.8)" );
    c->Print( Form("%s/h1_dphi_cent%d_nassoc.png", outdir.c_str(), CENT) );


  }

  // dR with nassoc selections
  {
    h1_dR_cent -> SetLineColor(kBlack);
    h1_dR_cent -> SetTitle( Form(";#Delta#it{R};Counts") );
    h1_dR_cent -> GetYaxis() -> SetRangeUser( 0, h1_dR_cent->GetMaximum() * 1.2 );
    h1_dR_cent -> Draw();
    h1_dR_cent_nassoc1 -> SetLineColor(kRed+2);
    h1_dR_cent_nassoc1 -> Draw("same");
    h1_dR_cent_nassoc2 -> SetLineColor(kAzure-2);
    h1_dR_cent_nassoc2 -> Draw("same");
    h1_dR_cent_nassoc2_near -> SetLineColor(kGreen+2);
    h1_dR_cent_nassoc2_near -> Draw("same");
    std::vector<std::string> tags = { 
      SPHENIXTAG, DATATAG, CENTTAG,DRTAG,
      Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
    };
    double x = 0.2, y = 0.88, dy = 0.06;
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }
    // y -= tags.size() * dy;
    x = 0.65;
    y = 0.88;
    myText( x, y, kRed+2, "#it{N}_{assoc} = 1" );
    myText( x, y - dy, kAzure-2, "#it{N}_{assoc} #geq 2" );
    myText( x, y - 2*dy, kGreen+2, "#it{N}_{assoc} #geq 2  (#Delta#phi < 0.8)" );
    c->Print( Form("%s/h1_dR_cent%d_nassoc.png", outdir.c_str(), CENT) );

  }

  // plot dphi , dphi deta, dphi excl
  {
    h1_dphi_cent -> SetLineColor(kBlack);
    double yeild = h1_dphi_cent->Integral( h1_dphi_cent->FindBin(1.0), h1_dphi_cent->FindBin(1.5) );
    double yeild_deta = h1_dphi_cent_deta->Integral( h1_dphi_cent_deta->FindBin(1.0), h1_dphi_cent_deta->FindBin(1.5) );
    double yeild_excl = h1_dphi_cent_excl->Integral( h1_dphi_cent_excl->FindBin(1.0), h1_dphi_cent_excl->FindBin(1.5) );
    double scale_deta = yeild_deta > 0 ? yeild / yeild_deta : 1.0;
    double scale_excl = yeild_excl > 0 ? yeild / yeild_excl : 1.0;
    // h1_dphi_cent_deta -> Scale( scale_deta );
    // h1_dphi_cent_excl -> Scale( scale_excl );
    
    h1_dphi_cent -> SetTitle( Form(";#Delta#phi;Counts") );
    h1_dphi_cent -> GetYaxis() -> SetRangeUser( 0, h1_dphi_cent->GetMaximum() * 1.2 );
    h1_dphi_cent -> Draw();
    h1_dphi_cent_deta -> SetLineColor(kRed+2);

    h1_dphi_cent_deta -> Draw("same");
    h1_dphi_cent_excl -> SetLineColor(kAzure-2);
    h1_dphi_cent_excl -> Draw("same");

    auto h1_dphi_cent_deta_scaled = (TH1D*) h1_dphi_cent_deta->Clone( Form("h1_dphi_cent%d_deta_scaled",CENT) );
    auto h1_dphi_cent_excl_scaled = (TH1D*) h1_dphi_cent_excl->Clone( Form("h1_dphi_cent%d_excl_scaled",CENT) );
    h1_dphi_cent_deta_scaled -> Scale( scale_deta );
    h1_dphi_cent_excl_scaled -> Scale( scale_excl );
    h1_dphi_cent_deta_scaled -> SetLineColor(kRed+2);
    h1_dphi_cent_deta_scaled -> SetLineStyle(2);
    // h1_dphi_cent_deta_scaled -> Draw("HIST same");
    h1_dphi_cent_excl_scaled -> SetLineColor(kAzure-2);
    h1_dphi_cent_excl_scaled -> SetLineStyle(2);
    // h1_dphi_cent_excl_scaled -> Draw("HIST same");
    std::vector<std::string> tags = { 
      SPHENIXTAG, DATATAG, CENTTAG, DRTAG,
      Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
    };
    double x = 0.2, y = 0.88, dy = 0.06;
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }
    x = 0.65;
    y = 0.88;
    // y -= tags.size() * dy;
    myText( x, y, kBlack, "Inclusive #Delta#phi" );
    myText( x, y - dy, kRed+2, "|#Delta#eta| > 0.8" );
    myText( x, y - 2*dy, kAzure-2, "Exclusive #Delta#phi" );
    // myText( x, y - 3*dy, kBlack, "Scaled Yield (1.0 < #Delta#phi < 1.5) Dashed" );
    c->Print( Form("%s/h1_dphi_cent%d_deta_excl.png", outdir.c_str(), CENT) );

  }


  
  return 0;

}

int plot(const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/calib_run2auau_preIS_2025_grl/analyze_output.root") 
{

  std::string outdir = infile;
  size_t pos = outdir.find_last_of("/");
  if ( pos != std::string::npos ) {
    outdir = outdir.substr(0, pos);
  }
  for ( int cent = 0; cent < n_cent_bins; cent++ ) 
  {
    std::string outdir_cent = Form("%s/plots_cent%d", outdir.c_str(), cent);
    system( Form("mkdir -p %s", outdir_cent.c_str()) );
    std::cout << " plotting cent " << cent << " with infile " << infile << std::endl;
    int ret = plot_cent( cent, infile, outdir_cent );
    if ( ret != 0 ) {
      std::cerr << " failed to plot cent " << cent << std::endl;
      return ret;
    }
  }
  std::cout << " all done! plots saved in " << outdir << std::endl;
  return 0;
}