#ifndef _PT1_SELECT_C_
#define _PT1_SELECT_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

int pt1_select( 
    const std::string & infile          = "pre_is_grl_run2auau.root",
    const std::string & outfile         = "calib_pre_is_grl_run2auau.root",
    const float pt1_min                  = 8.0, 
    const float pt1_max                  = 1e6
) 
{
    
    std::cout << "Starting clean_ttree()" << std::endl;
    std::cout << "\tInput file: " << infile << std::endl;
    std::cout << "\tOutput file: " << outfile << std::endl;
    std::cout << "\tpt1_min: " << pt1_min << std::endl;
    std::cout << "\tpt1_max: " << pt1_max << std::endl;
    
    auto fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || !fin->IsOpen() )
    {
        std::cerr << "Error: Could not open input file: " << infile << std::endl;
        return -1;
    }
    auto t = (TTree*)fin->Get("T");
    if ( !t )
    {
        std::cerr << "Error: Could not find T in file: " << infile << std::endl;
        return -1;
    }
    int nentries = t -> GetEntries();
    if ( nentries < 1 )
    {
        std::cerr << "Error: No entries in TTree." << std::endl;
        return -1;
    }
    t -> SetBranchStatus("*", false); // disable all branches
    
    // event info
    float zvrtx;
    int cent;
    
    t -> SetBranchStatus( "zvrtx", true );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchStatus( "cent", true );
    t -> SetBranchAddress( "cent", &cent );
    
    float b = 0, psi2 = -999; // hijing only
    if ( t -> GetBranch("b") != nullptr )
    {
        t -> SetBranchStatus( "b", true );
        t -> SetBranchAddress( "b", &b );
    }
    if ( t -> GetBranch("psi2") != nullptr )
    {
        t -> SetBranchStatus( "psi2", true );
        t -> SetBranchAddress( "psi2", &psi2 );
    }
 
    float mbd_q_N, mbd_q_S;
    float mbd_t_N, mbd_t_S;
    t -> SetBranchStatus( "mbd_q_N", true );
    t -> SetBranchStatus( "mbd_q_S", true );
    t -> SetBranchStatus( "mbd_t_N", true );
    t -> SetBranchStatus( "mbd_t_S", true );
    t -> SetBranchAddress( "mbd_q_N", &mbd_q_N );
    t -> SetBranchAddress( "mbd_q_S", &mbd_q_S );
    t -> SetBranchAddress( "mbd_t_N", &mbd_t_N );
    t -> SetBranchAddress( "mbd_t_S", &mbd_t_S );

    // calorimeter sums
    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    t -> SetBranchStatus( "sum_eT_all", true );
    t -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
    t -> SetBranchStatus( "sum_eT_cemc", true );
    t -> SetBranchAddress( "sum_eT_cemc", &sum_eT_cemc );
    t -> SetBranchStatus( "sum_eT_hcalin", true );
    t -> SetBranchAddress( "sum_eT_hcalin", &sum_eT_hcalin );
    t -> SetBranchStatus( "sum_eT_hcalout", true );
    t -> SetBranchAddress( "sum_eT_hcalout", &sum_eT_hcalout );
    
    // jets
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_eta = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_unsub_pT = 0;
    t -> SetBranchStatus("jet_E", true);
    t -> SetBranchStatus("jet_pT", true);
    t -> SetBranchStatus("jet_eta", true);
    t -> SetBranchStatus("jet_phi", true);
    t -> SetBranchStatus("jet_unsub_E", true);
    t -> SetBranchStatus("jet_unsub_pT", true);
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
        t -> SetBranchStatus("truth_jet_E", true);
        t -> SetBranchStatus("truth_jet_pT", true);
        t -> SetBranchStatus("truth_jet_eta", true);
        t -> SetBranchStatus("truth_jet_phi", true);
        t -> SetBranchAddress("truth_jet_E", &tjet_E);
        t -> SetBranchAddress("truth_jet_pT", &tjet_pT);
        t -> SetBranchAddress("truth_jet_eta", &tjet_eta);
        t -> SetBranchAddress("truth_jet_phi", &tjet_phi);
        std::cout << "Truth jets found in TTree." << std::endl;
    }

    // binning
    const float min_cent = -0.5;
    const float max_cent = 99.5;
    const float cent_bin_width = 1.0;
    const int n_cent_bins = static_cast<int>( ( max_cent - min_cent ) / cent_bin_width );
    float cent_bins[n_cent_bins + 1];
    for ( int i = 0; i <= n_cent_bins; ++i )  { cent_bins[i] = min_cent + i * cent_bin_width; }

    const float sumeT_bin_width = 10.0;

    const float min_sumeT_all = -100.0;
    const float max_sumeT_all = 2000.0;
    const int n_sumeT_all_bins = static_cast<int>( ( max_sumeT_all - min_sumeT_all ) / sumeT_bin_width );
    float sumeT_all_bins[n_sumeT_all_bins + 1];
    for ( int i = 0; i <= n_sumeT_all_bins; ++i )  { sumeT_all_bins[i] = min_sumeT_all + i * sumeT_bin_width; }

   
    auto p_sumeT_cent = new TProfile( "p_sumeT_cent", "p_sumeT_cent", n_cent_bins, cent_bins, "s" );    
    auto h2_sumeT_cent = new TH2F( "h2_sumeT_cent", "h2_sumeT_cent", n_cent_bins, cent_bins, n_sumeT_all_bins, sumeT_all_bins);
    auto h1_cent = new TH1F( "h1_cent", "h1_cent", n_cent_bins, cent_bins );
    auto h1_sumeT = new TH1F( "h1_sumeT", "h1_sumeT", n_sumeT_all_bins, sumeT_all_bins );
    auto h1_pT1 = new TH1F( "h1_pT1", "h1_pT1", 150, 0 , 150 );

    auto fout = TFile::Open(outfile.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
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

    if ( t -> GetBranch("truth_jet_E") != nullptr ) 
    {
        tout -> Branch("truth_jet_E", &tjet_E);
        tout -> Branch("truth_jet_pT", &tjet_pT);
        tout -> Branch("truth_jet_eta", &tjet_eta);
        tout -> Branch("truth_jet_phi", &tjet_phi);
    }

    std::cout << "Beginning event loop over " << nentries << " entries..." << std::endl;
    int n_accepted = 0;
    for ( int ientry = 0; ientry < nentries; ++ientry )
    {
        if ( ientry % ( nentries / 10 ) == 0 ) 
        {
            std::cout << "Preliminary loop: Processing entry " << ientry  << " / " << nentries << std::endl;
        }

        t -> GetEntry(ientry);

        int n_jets_reco = static_cast<int>( jet_pT->size() );
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        for ( int ijet = 0; 
            ijet < n_jets_reco; 
            ++ijet 
        ) 
        {
            accepted_reco_jets.emplace_back( ijet, jet_pT->at(ijet) );
        }
        std::sort( accepted_reco_jets.begin(), 
            accepted_reco_jets.end(), 
            []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
            {
                return a.second > b.second;
            } 
        );
        float pT1 = ( n_jets_reco > 0 ) ? jet_pT->at( accepted_reco_jets[0].first ) : -1;

        if ( pT1 < pt1_min || pT1 > pt1_max )
        {
            continue;
        }
        n_accepted++;
       
        h2_sumeT_cent -> Fill( cent, sum_eT_all );
        p_sumeT_cent -> Fill( cent, sum_eT_all );
        h1_cent -> Fill( cent );
        h1_sumeT -> Fill( sum_eT_all );
        h1_pT1 -> Fill( pT1 );

        // fill tree
        tout -> Fill();

    } // end preliminary event loop

    std::cout << "Number of accepted events: " << n_accepted << " / " << nentries << std::endl;
    
    fout -> cd();
    tout -> Write();
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> Write();
    h1_cent -> Write();
    h1_sumeT -> Write();
    h1_pT1 -> Write();

    std::string histonly_file = outfile;
    histonly_file.replace( histonly_file.find(".root"), 5, "_histsonly.root" );
    auto fout_histsonly = TFile::Open( histonly_file.c_str(), "RECREATE" );
    fout_histsonly -> cd();
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> Write();
    h1_cent -> Write();
    h1_sumeT -> Write();
    h1_pT1 -> Write();
    fout_histsonly -> Close();

    std::cout << "Finished writing output files." << std::endl;
    std::cout << "clean_ttree() complete." << std::endl;
    fout -> Close();
    fin -> Close();

    return 0;
  
}

#endif // _PT1_SELECT_C_