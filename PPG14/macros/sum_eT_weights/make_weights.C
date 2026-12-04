#ifndef _MAKE_WEIGHTS_C_
#define _MAKE_WEIGHTS_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

int make_weights(
    const std::string & mc_infile          = "/sphenix/user/tmengel/PPG14/macros/rootfiles/pt1_selected/pt1_25GeV_run31_hijing_jet20_towerE_111_r03_skimmed_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root",
    const std::string & data_infile        = "/sphenix/user/tmengel/PPG14/macros/rootfiles/pt1_selected/pt1_25GeV_run2auau_ana509_2024p022_v001_grl_r03_skimmed_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root",
    const std::string & mc_outfile         = "pt1_25GeV_run31_hijing_jet20_towerE_111_w_pt1_25GeV_run2auau_ana509_2024p022_v001_grl_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root"
)
{

    const float cent_bins[] = { 0 , 10 , 30, 50, 100  };
    const int n_cent_bins = sizeof(cent_bins) / sizeof(float) - 1;

    std::cout << "Starting make_weights()" << std::endl;
    std::cout << "\tMC input file: " << mc_infile << std::endl;
    std::cout << "\tData input file: " << data_infile << std::endl;
    std::cout << "\tMC output file: " << mc_outfile << std::endl;

    auto fin_data = TFile::Open( data_infile.c_str(), "READ" );
    
    auto h1_sumeT_data = (TH1F*)fin_data->Get("h1_sumeT");
    h1_sumeT_data -> Scale( 1.0 / h1_sumeT_data->Integral() );
    h1_sumeT_data -> SetDirectory(0); // detach from file to keep in memory after file is closed
    
    auto h2_sumeT_cent_data = (TH2F*)fin_data->Get("h2_sumeT_cent");    
    h2_sumeT_cent_data -> SetDirectory(0); // detach from file to keep in memory after file is closed

    TH1F * h1_sumeT_cent_data[n_cent_bins];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h2_sumeT_cent_data -> GetXaxis()->SetRange( h2_sumeT_cent_data->GetXaxis()->FindBin(cent_bins[i]), h2_sumeT_cent_data->GetXaxis()->FindBin(cent_bins[i+1]) );
        h1_sumeT_cent_data[i] = (TH1F*)h2_sumeT_cent_data->ProjectionY( Form("h1_sumeT_cent_data_%d", i) );
        h1_sumeT_cent_data[i] -> Scale( 1.0 / h1_sumeT_cent_data[i]->Integral() );
        h1_sumeT_cent_data[i] -> SetDirectory(0); // detach from file to keep in memory after file is closed
    }
    // now normalize 2d histogram 
    for ( int ix = 1; ix <= h2_sumeT_cent_data->GetNbinsX(); ++ix )
    {
        float x_bin_content = h2_sumeT_cent_data->ProjectionY("", ix, ix)->Integral();
        if ( x_bin_content > 0 )
        {
            for ( int iy = 1; iy <= h2_sumeT_cent_data->GetNbinsY(); ++iy )
            {
                float content = h2_sumeT_cent_data->GetBinContent( ix, iy );
                h2_sumeT_cent_data->SetBinContent( ix, iy, content / x_bin_content );
            }
        }
    }

    fin_data -> Close();

    // Now open MC file and create output file
    auto fin_mc = TFile::Open( mc_infile.c_str(), "READ" );

    auto h1_sumeT_mc = (TH1F*)fin_mc->Get("h1_sumeT") -> Clone("h1_sumeT_mc");
    h1_sumeT_mc -> SetDirectory(0); // detach from file to keep
    // normalize MC sumeT distribution to data
    h1_sumeT_mc -> Scale( 1.0 / h1_sumeT_mc->Integral() );
    
    
    auto h2_sumeT_cent_mc = (TH2F*)fin_mc->Get("h2_sumeT_cent") -> Clone("h2_sumeT_cent_mc");
    h2_sumeT_cent_mc -> SetDirectory(0); // detach from file to keep in memory after file is closed
    // normalize 2d histogram
    for ( int ix = 1; ix <= h2_sumeT_cent_mc->GetNbinsX(); ++ix )
    {
        float x_bin_content = h2_sumeT_cent_mc->ProjectionY("", ix, ix)->Integral();
        if ( x_bin_content > 0 )
        {
            for ( int iy = 1; iy <= h2_sumeT_cent_mc->GetNbinsY(); ++iy )
            {
                float content = h2_sumeT_cent_mc->GetBinContent( ix, iy );
                h2_sumeT_cent_mc->SetBinContent( ix, iy, content / x_bin_content );
            }   
        }
    }

    // create actually weights
    auto h1_weight = (TH1F*)h1_sumeT_data->Clone("h1_weight");
    auto h2_weight  = (TH2F*)h2_sumeT_cent_data->Clone("h2_weight");
    TH1F * h1_weight_cent[n_cent_bins];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h1_weight_cent[i] = (TH1F*)h1_sumeT_cent_data[i]->Clone( Form("h1_weight_cent_%d", i) );
    }
    
    h1_weight -> Divide( h1_sumeT_mc );
    h2_weight -> Divide( h2_sumeT_cent_mc );
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h1_weight_cent[i] -> Divide( h1_sumeT_mc );
    }

    std::cout << "Finished calculating weights." << std::endl;

    // load the tree from MC file, create new tree with weights, and save to output file
    auto t = (TTree*)fin_mc->Get("T");
    // event info
    float zvrtx;
    int cent;
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchAddress( "cent", &cent );
    float b = 0, psi2 = -999; // hijing only
    if ( t -> GetBranch("b") != nullptr )
    {
        t -> SetBranchAddress( "b", &b );
    }
    if ( t -> GetBranch("psi2") != nullptr )
    {
        t -> SetBranchAddress( "psi2", &psi2 );
    }
 
    float mbd_q_N, mbd_q_S;
    float mbd_t_N, mbd_t_S;
    t -> SetBranchAddress( "mbd_q_N", &mbd_q_N );
    t -> SetBranchAddress( "mbd_q_S", &mbd_q_S );
    t -> SetBranchAddress( "mbd_t_N", &mbd_t_N );
    t -> SetBranchAddress( "mbd_t_S", &mbd_t_S );

    // calorimeter sums
    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    t -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
    t -> SetBranchAddress( "sum_eT_cemc", &sum_eT_cemc );
    t -> SetBranchAddress( "sum_eT_hcalin", &sum_eT_hcalin );
    t -> SetBranchAddress( "sum_eT_hcalout", &sum_eT_hcalout );
    
    // jets
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_eta = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_unsub_pT = 0;
    t -> SetBranchAddress("jet_E", &jet_E);
    t -> SetBranchAddress("jet_pT", &jet_pT);
    t -> SetBranchAddress("jet_eta", &jet_eta);
    t -> SetBranchAddress("jet_phi", &jet_phi);
    t -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
    t -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);

    // truth jets (if they exist)
    std::vector< float > * tjet_E = 0;
    std::vector< float > * tjet_pT = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;
    bool has_truthjets = false;
    if ( t -> GetBranch("truth_jet_E") != nullptr ) 
    {
        has_truthjets = true;
        t -> SetBranchAddress("truth_jet_E", &tjet_E);
        t -> SetBranchAddress("truth_jet_pT", &tjet_pT);
        t -> SetBranchAddress("truth_jet_eta", &tjet_eta);
        t -> SetBranchAddress("truth_jet_phi", &tjet_phi);
        std::cout << "Truth jets found in TTree." << std::endl;
    }

    // create output file and tree
    auto fout = TFile::Open( mc_outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T", "T");
    float weight_1D = 1.0, weight_2D = 1.0;
    float weight_cent_1D[n_cent_bins];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        weight_cent_1D[i] = 1.0;
    }
    tout -> Branch("weight_1D", &weight_1D, "weight_1D/F");
    tout -> Branch("weight_2D", &weight_2D, "weight_2D/F");
    tout -> Branch("weight_cent_1D", &weight_cent_1D, Form("weight_cent_1D[%d]/F", n_cent_bins) );
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    if ( t -> GetBranch("b") != nullptr )
    {
        tout -> Branch("b", &b, "b/F");
    }
    if ( t -> GetBranch("psi2") != nullptr )
    {
        tout -> Branch("psi2", &psi2, "psi2/F");
    }
    tout -> Branch("mbd_q_N", &mbd_q_N, "mbd_q_N/F");
    tout -> Branch("mbd_q_S", &mbd_q_S, "mbd_q_S/F");
    tout -> Branch("mbd_t_N", &mbd_t_N, "mbd_t_N/F");
    tout -> Branch("mbd_t_S", &mbd_t_S, "mbd_t_S/F");
    tout -> Branch("sum_eT_all", &sum_eT_all, "sum_eT_all/F");
    tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    tout -> Branch("jet_E", &jet_E);
    tout -> Branch("jet_pT", &jet_pT);
    tout -> Branch("jet_eta", &jet_eta);
    tout -> Branch("jet_phi", &jet_phi);
    tout -> Branch("jet_unsub_E", &jet_unsub_E);
    tout -> Branch("jet_unsub_pT", &jet_unsub_pT);
    if ( has_truthjets )    {
        tout -> Branch("truth_jet_E", &tjet_E);
        tout -> Branch("truth_jet_pT", &tjet_pT);
        tout -> Branch("truth_jet_eta", &tjet_eta);
        tout -> Branch("truth_jet_phi", &tjet_phi);
    }
    std::cout << "Output tree created with branches." << std::endl;

    // do loop over events, calculate weights, and fill tree
    std::cout << "Beginning event loop over " << t->GetEntries() << " entries..." << std::endl;
    int nentries = t -> GetEntries();
    for ( int ientry = 0; ientry < nentries; ++ientry )
    {
        if ( ientry % 10000 == 0 )
        {
            std::cout << "Processing entry " << ientry << " / " << nentries << std::endl;
        }
        t -> GetEntry(ientry);

        // calculate weights
        weight_1D = h1_weight -> GetBinContent( h1_weight->FindBin(sum_eT_all) );
        weight_2D = h2_weight -> GetBinContent( h2_weight->FindBin(cent, sum_eT_all) );
        for ( int i = 0; i < n_cent_bins; ++i )
        {
            weight_cent_1D[i] = h1_weight_cent[i] -> GetBinContent( h1_weight_cent[i]->FindBin(sum_eT_all) );
        }

        // fill tree
        tout -> Fill();
        
    }
    std::cout << "Finished event loop." << std::endl;

    fout -> cd();
    // write all the trees and histograms to output file
    tout -> Write();
    h1_weight -> Write();
    h2_weight -> Write();
    for ( int i = 0; i < n_cent_bins; ++i )    {
        h1_weight_cent[i] -> Write();
    }
    h1_sumeT_data -> Write();
    h2_sumeT_cent_data -> Write();
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h1_sumeT_cent_data[i] -> Write();
    }
    h1_sumeT_mc -> Write();
    h2_sumeT_cent_mc -> Write();
    fout -> Close();

    std::cout << "Output file saved: " << mc_outfile << std::endl;

    return 0;   
}


# endif // _MAKE_WEIGHTS_C_