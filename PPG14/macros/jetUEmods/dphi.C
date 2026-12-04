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
  const std::string & outdir = "plots_dphi"
) 
{

    SetsPhenixStyle();
    gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );

    const std::vector< std::string > files = {
        "/sphenix/user/tmengel/PPG14/macros/jetUEmods/results/dr_04_grl_v4/analyze_output.root",
        // "/sphenix/user/tmengel/PPG14/macros/jetUEmods/results/dr_03_grl_v2/analyze_output.root",
        "/sphenix/user/tmengel/PPG14/macros/jetUEmods/results/dr_03_grl_v2_mult/analyze_output.root",
        // "/sphenix/user/tmengel/PPG14/macros/jetUEmods/results/dr_03_grl_v2_area/analyze_output.root"
    };
    const std::vector< std::string > names = {
        "dr_04_grl_v4",
        // "dr_03_grl_v2",
        "dr_03_grl_v2_mult",
        // "dr_03_grl_v2_area"
    };
    const std::vector< std::string > leglabs = {
        "#DeltaR_{excl} < 0.4",
        // "#DeltaR_{excl} < 0.3",
        "Multiplicity",
        // "Area"
    };
    const std::map< std::string, int > name_to_idx = {
        { "dr_04_grl_v4", 0 },
        // { "dr_03_grl_v2", 1 },
        { "dr_03_grl_v2_mult", 2 },
        // { "dr_03_grl_v2_area", 3 }
    };
    const std::vector<int> colors = { kRed+2, kAzure-2, kGreen+2, kMagenta+2 };

    const int n_files = files.size();
    TH2D * h2_cent_sumet[n_files];
    
    TH1D * h1_dphi_cent[n_files];
    TH1D * h1_dphi_cent_nassoc1[n_files];
    TH1D * h1_dphi_cent_nassoc2[n_files];
    TH1D * h1_dphi_cent_nassoc2_near[n_files];

    TH1D * h1_dphi_cent_deta[n_files];
    TH1D * h1_dphi_cent_excl[n_files];

    TH1D * h1_dR_cent[n_files];
    TH1D * h1_dR_cent_nassoc1[n_files];
    TH1D * h1_dR_cent_nassoc2[n_files];
    TH1D * h1_dR_cent_nassoc2_near[n_files];

    double nleads[n_files];
    memset( nleads, 0, sizeof(nleads) );

    for ( int ifile = 0; ifile < n_files; ifile++ ) 
    {
        auto f = new TFile( files[ifile].c_str(), "READ" );
        if ( !f || f->IsZombie() ) 
        {
            std::cerr << " failed to open file " << files[ifile] << std::endl;
            return -1;
        }
        h2_cent_sumet[ifile] = (TH2D*) f->Get("h2_cent_sumet") -> Clone( Form("h2_cent_sumet_%s", names[ifile].c_str()) );
        h2_cent_sumet[ifile] -> GetXaxis() -> SetRangeUser( cent_bins[CENT], cent_bins[CENT+1] );
        nleads[ifile] = (double) h2_cent_sumet[ifile]->Integral();
        std::cout << " file " << files[ifile] << " selected events = " << nleads[ifile] << std::endl;
        h1_dphi_cent[ifile] = (TH1D*) f->Get( Form("h1_dphi_cent%d",CENT) ) -> Clone( Form("h1_dphi_cent%d_%s",CENT, names[ifile].c_str()) );
        h1_dphi_cent_nassoc1[ifile] = (TH1D*) f->Get( Form("h1_dphi_cent%d_nassoc1",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc1_%s",CENT, names[ifile].c_str()) );
        h1_dphi_cent_nassoc2[ifile] = (TH1D*) f->Get( Form("h1_dphi_cent%d_nassoc2",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc2_%s",CENT, names[ifile].c_str()) );
        h1_dphi_cent_nassoc2_near[ifile] = (TH1D*) f->Get( Form("h1_dphi_cent%d_nassoc2_near",CENT) ) -> Clone( Form("h1_dphi_cent%d_nassoc2_near_%s",CENT, names[ifile].c_str()) );

        h1_dphi_cent_deta[ifile] = (TH1D*) f->Get( Form("h1_dphi_cent%d_deta",CENT) ) -> Clone( Form("h1_dphi_cent%d_deta_%s",CENT, names[ifile].c_str()) );
        h1_dphi_cent_excl[ifile] = (TH1D*) f->Get( Form("h1_dphi_cent%d_excl",CENT) ) -> Clone( Form("h1_dphi_cent%d_excl_%s",CENT, names[ifile].c_str()) );

        h1_dR_cent[ifile] = (TH1D*) f->Get( Form("h1_dR_cent%d",CENT) ) -> Clone( Form("h1_dR_cent%d_%s",CENT, names[ifile].c_str()) );
        h1_dR_cent_nassoc1[ifile] = (TH1D*) f->Get( Form("h1_dR_cent%d_nassoc1",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc1_%s",CENT, names[ifile].c_str()) );
        h1_dR_cent_nassoc2[ifile] = (TH1D*) f->Get( Form("h1_dR_cent%d_nassoc2",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc2_%s",CENT, names[ifile].c_str()) );
        h1_dR_cent_nassoc2_near[ifile] = (TH1D*) f->Get( Form("h1_dR_cent%d_nassoc2_near",CENT) ) -> Clone( Form("h1_dR_cent%d_nassoc2_near_%s",CENT, names[ifile].c_str()) );

        // detached from file
        h2_cent_sumet[ifile]->SetDirectory(0);
        h1_dphi_cent[ifile]->SetDirectory(0);
        h1_dphi_cent_nassoc1[ifile]->SetDirectory(0);
        h1_dphi_cent_nassoc2[ifile]->SetDirectory(0);
        h1_dphi_cent_nassoc2_near[ifile]->SetDirectory(0);
        h1_dphi_cent_deta[ifile]->SetDirectory(0);
        h1_dphi_cent_excl[ifile]->SetDirectory(0);
        h1_dR_cent[ifile]->SetDirectory(0);
        h1_dR_cent_nassoc1[ifile]->SetDirectory(0);
        h1_dR_cent_nassoc2[ifile]->SetDirectory(0);
        h1_dR_cent_nassoc2_near[ifile]->SetDirectory(0);
        f -> Close();
        std::cout << " file " << files[ifile] << " loaded successfully" << std::endl;
    }
    std::cout << " all files loaded successfully" << std::endl;

    // format and normalize histograms
    for ( int ifile = 0; ifile < n_files; ifile++ ) 
    {
        h1_dphi_cent[ifile]->SetLineColor( colors[ifile] );
        h1_dphi_cent_nassoc1[ifile]->SetLineColor( colors[ifile] );
        h1_dphi_cent_nassoc2[ifile]->SetLineColor( colors[ifile] );
        h1_dphi_cent_nassoc2_near[ifile]->SetLineColor( colors[ifile] );

        h1_dphi_cent[ifile]-> SetLineWidth(2);
        h1_dphi_cent_nassoc1[ifile]-> SetLineWidth(2);
        h1_dphi_cent_nassoc2[ifile]-> SetLineWidth(2);
        h1_dphi_cent_nassoc2_near[ifile]-> SetLineWidth(2);

        h1_dphi_cent_deta[ifile]->SetLineColor( colors[ifile] );
        h1_dphi_cent_excl[ifile]->SetLineColor( colors[ifile] );

        h1_dphi_cent_deta[ifile]-> SetLineWidth(2);
        h1_dphi_cent_excl[ifile]-> SetLineWidth(2);

        h1_dR_cent[ifile]->SetLineColor( colors[ifile] );
        h1_dR_cent_nassoc1[ifile]->SetLineColor( colors[ifile] );
        h1_dR_cent_nassoc2[ifile]->SetLineColor( colors[ifile] );
        h1_dR_cent_nassoc2_near[ifile]->SetLineColor( colors[ifile] );

        h1_dR_cent[ifile]-> SetLineWidth(2);
        h1_dR_cent_nassoc1[ifile]-> SetLineWidth(2);
        h1_dR_cent_nassoc2[ifile]-> SetLineWidth(2);
        h1_dR_cent_nassoc2_near[ifile]-> SetLineWidth(2);

        h1_dphi_cent[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        h1_dphi_cent_nassoc1[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        h1_dphi_cent_nassoc2[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        h1_dphi_cent_nassoc2_near[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );

        h1_dphi_cent_deta[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        h1_dphi_cent_excl[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        
        h1_dR_cent[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        h1_dR_cent_nassoc1[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        h1_dR_cent_nassoc2[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );
        h1_dR_cent_nassoc2_near[ifile]-> Scale( 1.0 / nleads[ifile] , "width" );

        std::string ylab = "1/#it{N}_{trig} d#it{N}_{assoc}/d|#Delta#varphi|";
        std::string xlab = "|#Delta#varphi|";

        h1_dphi_cent[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dphi_cent[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dphi_cent_nassoc1[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dphi_cent_nassoc1[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dphi_cent_nassoc2[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dphi_cent_nassoc2[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dphi_cent_nassoc2_near[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dphi_cent_nassoc2_near[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dphi_cent_deta[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dphi_cent_deta[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dphi_cent_excl[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dphi_cent_excl[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
         
        xlab = "#DeltaR";
        ylab = "1/#it{N}_{trig} d#it{N}_{assoc}/d|#DeltaR|";
        h1_dR_cent[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dR_cent[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dR_cent_nassoc1[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dR_cent_nassoc1[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dR_cent_nassoc2[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dR_cent_nassoc2[ifile]->GetXaxis()->SetTitle( xlab.c_str() );
        h1_dR_cent_nassoc2_near[ifile]->GetYaxis()->SetTitle( ylab.c_str() );
        h1_dR_cent_nassoc2_near[ifile]->GetXaxis()->SetTitle( xlab.c_str() );

    }
    std::cout << " histograms formatted and normalized" << std::endl;

    std::string SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}} #it{Internal}";
    std::string DATATAG = "2024 Au+Au #sqrt{#it{s}_{_{NN}}} = 200 GeV";
    std::string CENTTAG = Form("%d-%d%%", int(cent_bins[CENT]), int(cent_bins[CENT+1]) );
    std::string PT1TAG = Form("#it{p}_{T,1} #geq %.1f GeV", PT1_THRES);
    std::string PT2TAG = Form("#it{p}_{T,2} #geq %.1f GeV", PT2_THRES);

    auto c = new TCanvas();
    std::vector<std::string> tags = { 
      SPHENIXTAG, 
      Form("%s, %s", DATATAG.c_str(), CENTTAG.c_str()),
      Form("%s, %s", PT1TAG.c_str(), PT2TAG.c_str()),
      "Exclusive #Delta#varphi"
    };
    double x = 0.2, y = 0.88, dy = 0.06;
    double xl = 0.7, yl = 0.88, dyl = 0.06;
    for ( int ifile = 0; ifile < n_files; ifile++ ) 
    {
        h1_dphi_cent_excl[ifile] -> GetYaxis() -> SetRangeUser( 0, h1_dphi_cent_excl[ifile]->GetMaximum() * 2.0 );
        h1_dphi_cent_excl[ifile]->Draw( ifile == 0 ? "HIST" : "HIST same" );
    }
    for ( size_t i = 0; i < tags.size(); i++ ) {
      myText( x, y - i * dy, kBlack, tags[i].c_str() );
    }
    for ( int ifile = 0; ifile < n_files; ifile++ ) 
    {
      myText( xl, yl - ifile * dyl, colors[ifile], leglabs[ifile].c_str() );
    }
    c->Print( Form("%s/h1_dphi_cent_excl%d.pdf", outdir.c_str(), CENT) );
  

    return 0;

}

int dphi() 
{

  plot_cent( 0 );
  plot_cent( 1 );
  plot_cent( 2 ); 
  return 0;
}