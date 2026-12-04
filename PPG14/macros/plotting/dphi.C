#ifndef __DPHI_C__
#define __DPHI_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 25.0;
const float PT2_THRES = 8.0;


const double CENT_BINS[] = { 0, 10, 30, 50, 100 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;



int dphi()
{

    std::string fileA = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/rootfiles/dphi_files/cent_0_10/dr_04_grl_v4_pt1_25gev_dphi_cent0_10_data.root";
    std::string fileB = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/rootfiles/dphi_files/cent_0_10/run31_matched_pt1_25gev_dr_04_grl_v4_pt1_25gev_dphi_cent0_10_sim.root";
    std::string fileC = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/rootfiles/dphi_files/cent_0_10/run31_scaled_pt1_25gev_dr_04_grl_v4_pt1_25gev_dphi_cent0_10_sim.root";

    auto finA = TFile::Open( fileA.c_str(), "READ" );
    auto finB = TFile::Open( fileB.c_str(), "READ" );
    auto finC = TFile::Open( fileC.c_str(), "READ" );

    auto h1_dphi_A = (TH1D*)finA -> Get("h1_dphi") -> Clone("h1_dphi_A");
    float n_A = h1_dphi_A -> GetEntries();
    std::cout << "Entries in data dphi histogram: " << n_A << std::endl;
    auto h1_dphi_B = (TH1D*)finB -> Get("h1_dphi") -> Clone("h1_dphi_B");
    float n_B = h1_dphi_B -> GetEntries();
    h1_dphi_B -> Scale( n_A / n_B ); // scale to data entries for shape comparison
    std::cout << "Entries in matched sim dphi histogram: " << n_B << std::endl;
    auto h1_dphi_C = (TH1D*)finC -> Get("h1_dphi") -> Clone("h1_dphi_C");
    float n_C = h1_dphi_C -> GetEntries();
    h1_dphi_C -> Scale( n_A / n_C ); // scale to data entries for shape comparison
    std::cout << "Entries in scaled sim dphi histogram: " << n_C << std::endl;

    const double nevents = 2184801.0 + 2126361.0 + 2071435.0;

    h1_dphi_B -> Scale( 1.0 / nevents );
    h1_dphi_C -> Scale( 1.0 / nevents );


    SetsPhenixStyle();
    TCanvas * c = new TCanvas();
    gPad -> SetRightMargin( 0.05 );

    h1_dphi_A -> SetLineColor( kBlack );
    h1_dphi_B -> SetLineColor( kRed+2 );
    h1_dphi_C -> SetLineColor( kAzure - 2 );
    // h1_dphi_A -> Draw("hist");
    h1_dphi_B -> Draw("hist");
    h1_dphi_C -> Draw("hist same");

    c -> SaveAs( "dphi_comparison.png" );


    return 0;
}

#endif