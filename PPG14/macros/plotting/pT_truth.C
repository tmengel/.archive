#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

int pT_truth()
{
    auto f = TFile::Open( "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/merged_v2/run31_march17_jets.root" , "READ" );
    auto t = (TTree*)f -> Get("T");
    
    int cent = -1;
    std::vector< float > * tjet_pt = 0;
    double weight = 1.0;
    t -> SetBranchAddress("weight", &weight);
    t -> SetBranchAddress("cent", &cent);
    t -> SetBranchAddress("tj_pt", &tjet_pt);


    auto nentries = t -> GetEntries();
    auto h1_tjet_pt = new TH1F( "h1_tjet_pt", "h1_tjet_pt", 100, 0, 50 );
    auto h1_tjet_pt_w = new TH1F( "h1_tjet_pt_w", "h1_tjet_pt_w", 100, 0, 50 );
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( cent < 10 )
        {
            for ( auto pt : *tjet_pt )
            {
                h1_tjet_pt -> Fill( pt );
                h1_tjet_pt_w -> Fill( pt, weight );
            }
        }
    }
    SetsPhenixStyle();
    auto c = new TCanvas();
    c -> SetLogy();
    h1_tjet_pt -> SetLineColor( kBlack );
    h1_tjet_pt_w -> SetLineColor( kRed+2 );
    h1_tjet_pt -> SetLineWidth(2);
    h1_tjet_pt_w -> SetLineWidth(2);
    // h1_tjet_pt -> Scale( 1.0 / h1_tjet_pt -> Integral() );
    // h1_tjet_pt_w -> Scale( 1.0 / h1_tjet_pt_w -> Integral() );
    // h1_tjet_pt -> Draw("hist");
    h1_tjet_pt_w -> Draw("hist");
    // h1_tjet_pt -> Draw("hist same");
    h1_tjet_pt -> GetXaxis() -> SetTitle( "Truth jet p_{T} (GeV)" );
    h1_tjet_pt -> GetYaxis() -> SetTitle( "Entries" );
    c -> SaveAs( "h1_tjet_pt_comparison.png" );

    auto fout = TFile::Open( "h1_tjet_pt_comparison.root", "RECREATE" );
    fout -> cd();
    h1_tjet_pt -> Write();
    h1_tjet_pt_w -> Write();
    fout -> Close();
    std::cout << "Output file written and closed successfully." << std::endl;
    f -> Close();
    return 0;
}