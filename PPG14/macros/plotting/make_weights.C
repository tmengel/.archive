#ifndef __MAKE_WEIGHTS_C__
#define __MAKE_WEIGHTS_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <vector>

#include <iostream>

R__LOAD_LIBRARY( libmyana.so )


const float PT1_THRES = 25.0;
const double CENT_BINS[] = { 0, 10, 30, 50, 100 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;
const bool OMIT_LEAD2_RECO = true;
const double SUMET_BINS[] = {
    300,  500, 
    600, 800, 1000,
    1100, 1300, 1500
};
const double PT1_BINS[] = { 10.0 , 20.0, 25.0, 30.0 };
const int NPT1_BINS = sizeof(PT1_BINS) / sizeof(double) - 1;

const int NSUMET_BINS = sizeof(SUMET_BINS) / sizeof(double) - 1;

inline double flowFunc( double * x, double * par ) {  return par[0] * ( 1 + 2 * par[1] * TMath::Cos( 2*x[0] ) + 2 * par[2] * TMath::Cos( 3*x[0] ) + 2 * par[3] * TMath::Cos( 4*x[0] ) ); }

void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

int make_weights( const std::string & infile ="/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/merged_v2/run31_scaled_march17_jets.root", const std::string & outfile  = "dpsi.root")
{
    
    auto fin = TFile::Open( infile.c_str(), "READ" );
    if  ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
    auto t = (TTree*)fin -> Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }

    float zvrtx;
    int cent;
    
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchAddress( "cent", &cent );
    
    float psi2 = 0.0;
    float b = 0.0;
    float ep_angle = 0.0;
    t -> SetBranchAddress( "psi2", &psi2 );
    t -> SetBranchAddress( "b", &b );
    t -> SetBranchAddress( "ep_angle", &ep_angle );
   
    double this_weight = 1.0;
    double this_t_pt_min = -1.0;
    double this_t_pt_max = 200.0;
    t -> SetBranchAddress( "weight", &this_weight );
    t -> SetBranchAddress( "t_pt_min", &this_t_pt_min );
    t -> SetBranchAddress( "t_pt_max", &this_t_pt_max );

    float sumeT_all = 0.0, sumeT_cemc = 0.0, sumeT_hcalin = 0.0, sumeT_hcalout = 0.0;
    t -> SetBranchAddress( "sumeT_all", &sumeT_all );
    t -> SetBranchAddress( "sumeT_cemc", &sumeT_cemc );
    t -> SetBranchAddress( "sumeT_hcalin", &sumeT_hcalin );
    t -> SetBranchAddress( "sumeT_hcalout", &sumeT_hcalout );

    bool has_tjets = true;
    if ( !t -> GetBranch("tj_e") )  
    {
        std::cerr << "Error: No truth jet branches found. Check input file." << std::endl;
        has_tjets = false;
        return -1;
    }

    std::vector< float > * tjet_e = 0;
    std::vector< float > * tjet_pt = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;
    t -> SetBranchAddress("tj_e", &tjet_e);
    t -> SetBranchAddress("tj_pt", &tjet_pt);
    t -> SetBranchAddress("tj_eta", &tjet_eta);
    t -> SetBranchAddress("tj_phi", &tjet_phi);

    std::vector< float > * rj_e = 0;
    std::vector< float > * rj_pt = 0;
    std::vector< float > * rj_eta = 0;
    std::vector< float > * rj_phi = 0;
    std::vector< float > * rj_unsub_e = 0;
    std::vector< float > * rj_unsub_pt = 0;
    std::vector< float > * rj_tj_dr = 0;
    std::vector< float > * rj_tj_id = 0;
    
    t -> SetBranchAddress( "rj_e", &rj_e );
    t -> SetBranchAddress( "rj_pt", &rj_pt );
    t -> SetBranchAddress( "rj_eta", &rj_eta );
    t -> SetBranchAddress( "rj_phi", &rj_phi );
    t -> SetBranchAddress( "rj_unsub_e", &rj_unsub_e );
    t -> SetBranchAddress( "rj_unsub_pt", &rj_unsub_pt );
    t -> SetBranchAddress( "rj_tj_dr", &rj_tj_dr );
    t -> SetBranchAddress( "rj_tj_id", &rj_tj_id );
    SetsPhenixStyle();

    TH1D * h1_dpsi2_sumeT_tjets[ NPT1_BINS ][ NSUMET_BINS ];
    TH1D * h1_dpsi2_sumeT_rjets[ NPT1_BINS ][ NSUMET_BINS ];
    for ( int i = 0; i < NSUMET_BINS; i++ )
    {
        for ( int j = 0; j < NPT1_BINS; j++ )
        {
            h1_dpsi2_sumeT_tjets[j][i] = new TH1D( Form("h1_dpsi2_sumeT_tjets_pt1_%d_sumet_%d", j, i), Form("h1_dpsi2_sumeT_tjets_pt1_%d_sumet_%d", j, i), 16, 0, TMath::Pi()/2.0 );
            h1_dpsi2_sumeT_rjets[j][i] = new TH1D( Form("h1_dpsi2_sumeT_rjets_pt1_%d_sumet_%d", j, i), Form("h1_dpsi2_sumeT_rjets_pt1_%d_sumet_%d", j, i), 16, 0, TMath::Pi()/2.0 );
        }
    }
    // helpers 
    TH1D * h1_sumeT = new TH1D( "h1_sumeT", "h1_sumeT", NSUMET_BINS, SUMET_BINS );
    TH1D * h1_pt1 = new TH1D( "h1_pt1", "h1_pt1", NPT1_BINS, PT1_BINS );

    // fill histograms
    for ( int e = 0; e < nentries; e++ )
    {
        if ( ( e % ( nentries / 10 ) ) == 0 ){ std::cout << "Processing entry " << e << " / " << nentries << std::endl; }
        
        t -> GetEntry(e);
        if ( std::abs(zvrtx) > 100.0) continue; // sanity check on z vertex

        float sumeet =sumeT_all;
        int sumeT_bin = h1_sumeT -> FindBin(  sumeet ) - 1;
        if ( sumeT_bin < 0 || sumeT_bin >= NSUMET_BINS )
        {
            // std::cout << "Warning: sumeT_all = " << sumeT_all << " out of range for entry " << e << std::endl;
            continue;
        }
        h1_sumeT -> Fill(sumeet);
       
       
        // loop over reco jets and fill dpsi2 vs sumeT histograms
        for ( size_t i = 0; i < rj_pt -> size(); ++i )
        {
            if ( rj_tj_id -> at(i) >= 0 )
            { 
                // is matched
                float rphi = rj_phi -> at(i);
                float tphi = tjet_phi -> at( static_cast<int>( rj_tj_id -> at(i) ) );
                float dpsi2 = AnaUtils::get_dpsi2( ep_angle, rphi );
                float r_pt = rj_pt -> at(i);
                for ( int j = 0; j < NPT1_BINS; j++ )
                {
                    if ( r_pt > PT1_BINS[j] )
                    {
                        h1_dpsi2_sumeT_rjets[j][sumeT_bin] -> Fill( dpsi2  , this_weight );
                    }
                }
               
                // int pt1_bin = h1_pt1 -> FindBin( r_pt ) - 1;
                // if ( pt1_bin < 0 || pt1_bin >= NPT1_BINS )
                // {
                //     continue;
                // }
                // h1_dpsi2_sumeT_rjets[pt1_bin][sumeT_bin] -> Fill( dpsi2, this_weight );
            }   
        }
        // loop over truth jets and fill dpsi2 vs sumeT histograms
        for ( size_t i = 0; i < tjet_pt -> size(); ++i )
        {
            float tphi = tjet_phi -> at(i);
            float dpsi2 = AnaUtils::get_dpsi2( psi2, tphi );
            float t_pt = tjet_pt -> at(i);
            for ( int j = 0; j < NPT1_BINS; j++ )
            {
                if ( t_pt > PT1_BINS[j] )
                {
                    h1_dpsi2_sumeT_tjets[j][sumeT_bin] -> Fill( dpsi2  , this_weight );
                }
            }
            h1_pt1 -> Fill( t_pt );
            // h1_dpsi2_sumeT_tjets[pt1_bin][sumeT_bin] -> Fill( dpsi2, this_weight );
        }
        // done
    }

    std::cout << "Finished filling histograms." << std::endl;

    TGraphErrors * g1_dpsi_v2_tjets[ NPT1_BINS ];
    TGraphErrors * g1_dpsi_v2_rjets[ NPT1_BINS ];
    

    auto c = new TCanvas( "c", "c", 1200, 1200 );
    c -> cd();
    std::string plotdir="dpsi2_plots";
    gSystem -> Exec( Form("mkdir -p %s", plotdir.c_str() ) );
    
    int colors[] = { kRed, kBlue, kGreen+2, kMagenta+2, kCyan+2 };
    for ( int j = 0; j < NPT1_BINS; j++ )
    {
        g1_dpsi_v2_tjets[j] = new TGraphErrors( NSUMET_BINS );
        g1_dpsi_v2_tjets[j] -> SetName( Form("g1_dpsi_v2_tjets_pt1_%d", j) );
        g1_dpsi_v2_rjets[j] = new TGraphErrors( NSUMET_BINS );
        g1_dpsi_v2_rjets[j] -> SetName( Form("g1_dpsi_v2_rjets_pt1_%d", j) );
        for ( int i = 0; i < NSUMET_BINS; i++ )
        {
            double sumet_center = h1_sumeT -> GetBinCenter( i+1 );
            double sumet_err = h1_sumeT -> GetBinWidth( i+1 ) / 2.0;
            h1_dpsi2_sumeT_tjets[j][i] -> Scale( 1.0 / h1_dpsi2_sumeT_tjets[j][i] -> Integral() );
            h1_dpsi2_sumeT_rjets[j][i] -> Scale( 1.0 / h1_dpsi2_sumeT_rjets[j][i] -> Integral()  );
            // fit the dpsi2 distribution for truth jets
            auto f1 = new TF1( Form("f1_tjets_pt1_%d_sumet_%d", j, i), flowFunc, 0, TMath::Pi(), 4 );
            f1 -> SetParameters( 1.0, 0.01, 0.01, 0.01 ); // initial parameters for fit
            h1_dpsi2_sumeT_tjets[j][i] -> Fit( f1, "R", "", 0, TMath::Pi()/2.0 );
            double v2_tjets = f1 -> GetParameter(1);
            double v2_tjets_err = f1 -> GetParError(1);
            g1_dpsi_v2_tjets[j] -> SetPoint( i, sumet_center, v2_tjets );
            g1_dpsi_v2_tjets[j] -> SetPointError( i, sumet_err, v2_tjets_err );

            // fit the dpsi2 distribution for reco jets
            auto f2 = new TF1( Form("f2_rjets_pt1_%d_sumet_%d", j, i), flowFunc, 0, TMath::Pi(), 2 );
            f2 -> SetParameters( 1.0, 0.01 ); // initial parameters for fit
            h1_dpsi2_sumeT_rjets[j][i] -> Fit( f2, "R", "", 0, TMath::Pi()/2.0 );
            double v2_rjets = f2 -> GetParameter(1);
            double v2_rjets_err = f2 -> GetParError(1);
            g1_dpsi_v2_rjets[j] -> SetPoint( i, sumet_center, v2_rjets );
            g1_dpsi_v2_rjets[j] -> SetPointError( i, sumet_err, v2_rjets_err );

            g1_dpsi_v2_tjets[j] -> SetLineColor( colors[j] );
            g1_dpsi_v2_tjets[j] -> SetMarkerColor( colors[j] );
            g1_dpsi_v2_tjets[j] -> SetMarkerStyle( 20+j );
            g1_dpsi_v2_rjets[j] -> SetLineColor( colors[j] );
            g1_dpsi_v2_rjets[j] -> SetMarkerColor( colors[j] );
            g1_dpsi_v2_rjets[j] -> SetMarkerStyle( 20+j );

            c -> Clear();
            h1_dpsi2_sumeT_tjets[j][i] -> GetXaxis() -> SetTitle( "|#phi_{jet} - #Psi_{2}|" );
            h1_dpsi2_sumeT_tjets[j][i] -> GetYaxis() -> SetTitle( "1/N dN/d|#phi_{jet} - #Psi_{2}|" );
            h1_dpsi2_sumeT_tjets[j][i] -> SetLineColor( kBlack );
            h1_dpsi2_sumeT_rjets[j][i] -> SetLineColor( kRed );
            h1_dpsi2_sumeT_tjets[j][i] -> GetYaxis() -> SetRangeUser( 0, h1_dpsi2_sumeT_tjets[j][i] -> GetMaximum() * 2.0 );
            h1_dpsi2_sumeT_tjets[j][i] -> Draw("HIST");
            h1_dpsi2_sumeT_rjets[j][i] -> Draw("HIST SAME");
            // draw fit functions
            f1 -> SetLineColor( kBlack );
            f2 -> SetLineColor( kRed );
            // f1 -> Draw("SAME");
            f2 -> Draw("SAME");
            myText( 0.5, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
            myText( 0.5, 0.80, kBlack, "Run 31 HIJING + PYTHIA8", 0.04 );
            myText( 0.5, 0.75, kBlack, Form("%.0f < #SigmaE_{T} < %.0f GeV", SUMET_BINS[i], SUMET_BINS[i+1]), 0.04 );
            myText( 0.2, 0.85, kRed, Form("p_{T}^{reco} > %.0f GeV", PT1_BINS[j]), 0.035 );
            myText( 0.2, 0.80, kRed, Form("v_{2} = %.3f #pm %.3f", v2_rjets, v2_rjets_err), 0.035 );
            myText( 0.2, 0.75, kBlack, Form("p_{T}^{truth} > %.0f GeV", PT1_BINS[j]), 0.035 );
            // myText( 0.2, 0.70, kBlack, Form("v_{2} = %.3f #pm %.3f", v2_tjets, v2_tjets_err), 0.035 );
            c -> SaveAs( Form("%s/dpsi2_sumeT_pt1_%d_sumet_%d.png", plotdir.c_str(), j, i) );
        }

    }
    {
        c -> Clear();
        g1_dpsi_v2_rjets[0] -> GetXaxis() -> SetTitle( "#SigmaE_{T} (GeV)" );
        g1_dpsi_v2_rjets[0] -> GetYaxis() -> SetTitle( "v_{2}^{reco}" );
        g1_dpsi_v2_rjets[0] -> GetYaxis() -> SetRangeUser( 0, 0.5 );
        g1_dpsi_v2_rjets[0] -> Draw("AP");
        g1_dpsi_v2_rjets[0] -> SetLineColor( colors[0] );
        g1_dpsi_v2_rjets[0] -> SetMarkerColor( colors[0] );
         g1_dpsi_v2_rjets[0] ->SetLineWidth(2);
         g1_dpsi_v2_rjets[0] ->SetMarkerStyle( 20 );
         g1_dpsi_v2_rjets[0] ->SetMarkerSize(1.5);
        for ( int j = 1; j < NPT1_BINS; j++ )
        {
            g1_dpsi_v2_rjets[j] -> SetLineColor( colors[j] );
            g1_dpsi_v2_rjets[j] -> SetMarkerColor( colors[j] );
            g1_dpsi_v2_rjets[j] -> SetLineWidth(2);
            g1_dpsi_v2_rjets[j] -> SetMarkerStyle( 20 );
            g1_dpsi_v2_rjets[j] -> SetMarkerSize(1.5);
            g1_dpsi_v2_rjets[j] -> Draw("P SAME");

        }
        myText( 0.5, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
        myText( 0.5, 0.80, kBlack, "Run 31 HIJING + PYTHIA8", 0.04 );
        
        myText( 0.2, 0.85, colors[0], Form("p_{T}^{reco} > %.0f GeV", PT1_BINS[0]), 0.04 );
        for ( int j = 1; j < NPT1_BINS; j++ )
        {
            myText( 0.2, 0.85 - j*0.05, colors[j], Form("p_{T}^{reco} > %.0f GeV", PT1_BINS[j]), 0.04 );
        }
        c -> SaveAs( Form("%s/dpsi2_v2_comparison.png", plotdir.c_str() ) );
    }


    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    // write graphs
    for ( int j = 0; j < NPT1_BINS; j++ )
    {
        g1_dpsi_v2_tjets[j] -> Write();
        g1_dpsi_v2_rjets[j] -> Write();
    }
    for ( int i = 0; i < NSUMET_BINS; i++ )
    {
        for ( int j = 0; j < NPT1_BINS; j++ )
        {
            h1_dpsi2_sumeT_tjets[j][i] -> Write();
            h1_dpsi2_sumeT_rjets[j][i] -> Write();
        }
    }
    
    h1_sumeT -> Write();
    {
        c -> Clear();
        h1_sumeT -> GetXaxis() -> SetTitle( "#SigmaE_{T} (GeV)" );
        h1_sumeT -> GetYaxis() -> SetTitle( "Counts" );
        h1_sumeT -> SetLineColor( kBlack );
        h1_sumeT -> Draw("HIST");
        myText( 0.6, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
        myText( 0.6, 0.80, kBlack, "Run 31 HIJING + PYTHIA8", 0.04 );
        c -> SaveAs( Form("%s/sumeT_distribution.png", plotdir.c_str() ) );

    }
    h1_pt1 -> Write();
    {
        c -> Clear();
        h1_pt1 -> GetXaxis() -> SetTitle( "Leading Jet p_{T} (GeV)" );
        h1_pt1 -> GetYaxis() -> SetTitle( "Counts" );
        h1_pt1 -> SetLineColor( kBlack );
        h1_pt1 -> Draw("HIST");
        myText( 0.6, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
        myText( 0.6, 0.80, kBlack, "Run 31 HIJING + PYTHIA8", 0.04 );
        c -> SaveAs( Form("%s/pt1_distribution.png", plotdir.c_str() ) );
    }
    std::cout << "Finished writing output file: " << outfile << std::endl;
    fout -> Close();
    fin -> Close();

    return 0;

    

}

#endif