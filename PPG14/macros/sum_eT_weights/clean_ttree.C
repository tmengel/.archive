#ifndef _CLEAN_TTREE_C_
#define _CLEAN_TTREE_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

int clean_ttree( 
    const std::string & infile          = "pre_is_grl_run2auau.root",
    const std::string & outfile         = "calib_pre_is_grl_run2auau.root",
    const float pt_min                  = 8.0, 
    const float e_min                   = 0.0,
    const float z_max                   = 100.0,
    const float jet_R                   = 0.3,
    const bool apply_sumeT_outlier_cut  = true,
    const float sumeT_sigma_thres       = 3.5,
    const int  omit_n_reco_jet_sumeT    = 0
) 
{
    
    std::cout << "Starting clean_ttree()" << std::endl;
    std::cout << "\tInput file: " << infile << std::endl;
    std::cout << "\tOutput file: " << outfile << std::endl;
    std::cout << "\tpt_min: " << pt_min << std::endl;
    std::cout << "\te_min: " << e_min << std::endl;
    std::cout << "\tz_max: " << z_max << std::endl;
    std::cout << "\tjet_R: " << jet_R << std::endl;
    if ( apply_sumeT_outlier_cut ) 
    {
        std::cout << "\tApplying sum_eT outlier cut." << std::endl;
    }
    if ( omit_n_reco_jet_sumeT > 0 )
    {
        std::cout << "\tOmitting " << omit_n_reco_jet_sumeT << " leading reco jets from sum_eT." << std::endl;
    }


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

    const float min_sumeT_cemc = -100.0;
    const float max_sumeT_cemc = 1500.0;
    const int n_sumeT_cemc_bins = static_cast<int>( ( max_sumeT_cemc - min_sumeT_cemc ) / sumeT_bin_width );
    float sumeT_cemc_bins[n_sumeT_cemc_bins + 1];
    for ( int i = 0; i <= n_sumeT_cemc_bins; ++i )  { sumeT_cemc_bins[i] = min_sumeT_cemc + i * sumeT_bin_width; }

    const float min_sumeT_hcalin = -100.0;
    const float max_sumeT_hcalin = 500.0;
    const int n_sumeT_hcalin_bins = static_cast<int>( ( max_sumeT_hcalin - min_sumeT_hcalin ) / sumeT_bin_width );
    float sumeT_hcalin_bins[n_sumeT_hcalin_bins + 1];
    for ( int i = 0; i <= n_sumeT_hcalin_bins; ++i )  { sumeT_hcalin_bins[i] = min_sumeT_hcalin + i * sumeT_bin_width; }

    const float min_sumeT_hcalout = -100.0;
    const float max_sumeT_hcalout = 1000.0;
    const int n_sumeT_hcalout_bins = static_cast<int>( ( max_sumeT_hcalout - min_sumeT_hcalout ) / sumeT_bin_width );
    float sumeT_hcalout_bins[n_sumeT_hcalout_bins + 1];
    for ( int i = 0; i <= n_sumeT_hcalout_bins; ++i )  { sumeT_hcalout_bins[i] = min_sumeT_hcalout + i * sumeT_bin_width; }

    const float min_mbdQ = -100.0;
    const float max_mbdQ = 2200.0;
    const int n_mbdQ_bins = static_cast<int>( ( max_mbdQ - min_mbdQ ) / sumeT_bin_width );
    float mbdQ_bins[n_mbdQ_bins + 1];
    for ( int i = 0; i <= n_mbdQ_bins; ++i )  { mbdQ_bins[i] = min_mbdQ + i * sumeT_bin_width; }

    auto p_sumeT_cent = new TProfile( "p_sumeT_cent", "p_sumeT_cent", n_cent_bins, cent_bins, "s" );
    auto p_sumeT_cemc_cent = new TProfile( "p_sumeT_cemc_cent", "p_sumeT_cemc_cent", n_cent_bins, cent_bins, "s" );
    auto p_sumeT_hcalin_cent = new TProfile( "p_sumeT_hcalin_cent", "p_sumeT_hcalin_cent", n_cent_bins, cent_bins, "s" );
    auto p_sumeT_hcalout_cent = new TProfile( "p_sumeT_hcalout_cent", "p_sumeT_hcalout_cent", n_cent_bins, cent_bins, "s" );
    auto p_mbdQ_cent = new TProfile( "p_mbdQ_cent", "p_mbdQ_cent", n_cent_bins, cent_bins, "s" );
    
    auto h2_sumeT_cent = new TH2F( "h2_sumeT_cent", "h2_sumeT_cent", n_cent_bins, cent_bins, n_sumeT_all_bins, sumeT_all_bins);
    auto h2_sumeT_cemc_cent = new TH2F( "h2_sumeT_cemc_cent", "h2_sumeT_cemc_cent", n_cent_bins, cent_bins, n_sumeT_cemc_bins, sumeT_cemc_bins);
    auto h2_sumeT_hcalin_cent = new TH2F( "h2_sumeT_hcalin_cent", "h2_sumeT_hcalin_cent", n_cent_bins, cent_bins, n_sumeT_hcalin_bins, sumeT_hcalin_bins);
    auto h2_sumeT_hcalout_cent = new TH2F( "h2_sumeT_hcalout_cent", "h2_sumeT_hcalout_cent", n_cent_bins, cent_bins, n_sumeT_hcalout_bins, sumeT_hcalout_bins);
    auto h2_mbdQ_cent = new TH2F( "h2_mbdQ_cent", "h2_mbdQ_cent", n_cent_bins, cent_bins, n_mbdQ_bins, mbdQ_bins);

    auto h1_cent = new TH1F( "h1_cent", "h1_cent", n_cent_bins, cent_bins );
    auto h1_sumeT = new TH1F( "h1_sumeT", "h1_sumeT", n_sumeT_all_bins, sumeT_all_bins );
    auto h1_sumeT_cemc = new TH1F( "h1_sumeT_cemc", "h1_sumeT_cemc", n_sumeT_cemc_bins, sumeT_cemc_bins );
    auto h1_sumeT_hcalin = new TH1F( "h1_sumeT_hcalin", "h1_sumeT_hcalin", n_sumeT_hcalin_bins, sumeT_hcalin_bins );
    auto h1_sumeT_hcalout = new TH1F( "h1_sumeT_hcalout", "h1_sumeT_hcalout", n_sumeT_hcalout_bins, sumeT_hcalout_bins );
    auto h1_mbdQ = new TH1F( "h1_mbdQ", "h1_mbdQ", n_mbdQ_bins, mbdQ_bins );

    auto h1_zvrtx = new TH1F( "h1_zvrtx", "h1_zvrtx", 200, -100, 100 );
    std::cout << "Beginning preliminary event loop over " << nentries << " entries..." << std::endl;
    
    // make preliminary histograms
    for ( int ientry = 0; ientry < nentries; ++ientry )
    {
        if ( ientry % ( nentries / 10 ) == 0 ) 
        {
            std::cout << "Preliminary loop: Processing entry " << ientry  << " / " << nentries << std::endl;
        }

        t -> GetEntry(ientry);

        h1_zvrtx -> Fill( zvrtx );
        if ( TMath::Abs(zvrtx) > z_max )
        {
            continue;
        }

        int n_jets_reco = static_cast<int>( jet_pT->size() );
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        for ( int ijet = 0; 
            ijet < n_jets_reco; 
            ++ijet 
        ) 
        {
            if ( jet_pT->at(ijet) < pt_min
                || jet_E->at(ijet) < e_min
                || !AnaUtils::accept_jet_eta( jet_eta->at(ijet), zvrtx, jet_R )
            ) 
            {
                continue;
            } 
            accepted_reco_jets.push_back( std::make_pair( ijet, jet_E->at(ijet) / cosh(jet_eta->at(ijet)) ) );
        }

        float sumeT_corr = sum_eT_all;
        if ( omit_n_reco_jet_sumeT > 0 ) 
        {
            // sort by pT descending
            std::sort( accepted_reco_jets.begin(), 
                accepted_reco_jets.end(), 
                []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
                {
                    return a.second > b.second;
                } 
            );
    
            int n_accepted_reco = static_cast<int>( accepted_reco_jets.size() );   
            for ( int ijet_omit = 0; ijet_omit < omit_n_reco_jet_sumeT; ++ijet_omit ) 
            {
                if ( ijet_omit >= n_accepted_reco ) { break; }
                sumeT_corr -= accepted_reco_jets[ijet_omit].second;
            }
        }
    
        // fill preliminary histograms
        p_sumeT_cent -> Fill( cent, sumeT_corr );
        p_sumeT_cemc_cent -> Fill( cent, sum_eT_cemc );
        p_sumeT_hcalin_cent -> Fill( cent, sum_eT_hcalin );
        p_sumeT_hcalout_cent -> Fill( cent, sum_eT_hcalout );
        p_mbdQ_cent -> Fill( cent, mbd_q_N + mbd_q_S );

        h2_sumeT_cent -> Fill( cent, sumeT_corr );
        h2_sumeT_cemc_cent -> Fill( cent, sum_eT_cemc );
        h2_sumeT_hcalin_cent -> Fill( cent, sum_eT_hcalin );
        h2_sumeT_hcalout_cent -> Fill( cent, sum_eT_hcalout );
        h2_mbdQ_cent -> Fill( cent, mbd_q_N + mbd_q_S );

        h1_cent -> Fill( cent );
        h1_sumeT -> Fill( sumeT_corr );
        h1_sumeT_cemc -> Fill( sum_eT_cemc );
        h1_sumeT_hcalin -> Fill( sum_eT_hcalin );
        h1_sumeT_hcalout -> Fill( sum_eT_hcalout );
        h1_mbdQ -> Fill( mbd_q_N + mbd_q_S );

    } // end preliminary event loop

    std::cout << "Preliminary loop complete." << std::endl;
    
    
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

    float sum_eT_corr = 0;
    tout -> Branch("sum_eT_all", &sum_eT_corr, "sum_eT_all/F");
    tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");

    std::vector< float > jet_E_acc {};
    std::vector< float > jet_pT_acc {};
    std::vector< float > jet_eta_acc {};
    std::vector< float > jet_phi_acc {};
    std::vector< float > jet_unsub_E_acc {};
    std::vector< float > jet_unsub_pT_acc {};
    tout -> Branch("jet_E", &jet_E_acc);
    tout -> Branch("jet_pT", &jet_pT_acc);
    tout -> Branch("jet_eta", &jet_eta_acc);
    tout -> Branch("jet_phi", &jet_phi_acc);
    tout -> Branch("jet_unsub_E", &jet_unsub_E_acc);
    tout -> Branch("jet_unsub_pT", &jet_unsub_pT_acc);    
    // don't cut tjets
    if ( t -> GetBranch("truth_jet_E") != nullptr ) 
    {
        tout -> Branch("truth_jet_E", &tjet_E);
        tout -> Branch("truth_jet_pT", &tjet_pT);
        tout -> Branch("truth_jet_eta", &tjet_eta);
        tout -> Branch("truth_jet_phi", &tjet_phi);
    }

    std::cout << "Beginning event loop over " << nentries << " entries..." << std::endl;

    
    // declare post cleaning histograms here so that they can be filled in the event loop
    auto h2_sumeT_cent_acc = new TH2F( "h2_sumeT_cent_acc", "h2_sumeT_cent_acc", n_cent_bins, cent_bins, n_sumeT_all_bins, sumeT_all_bins);
    auto h2_sumeT_cemc_cent_acc = new TH2F( "h2_sumeT_cemc_cent_acc", "h2_sumeT_cemc_cent_acc", n_cent_bins, cent_bins, n_sumeT_cemc_bins, sumeT_cemc_bins);
    auto h2_sumeT_hcalin_cent_acc = new TH2F( "h2_sumeT_hcalin_cent_acc", "h2_sumeT_hcalin_cent_acc", n_cent_bins, cent_bins, n_sumeT_hcalin_bins, sumeT_hcalin_bins);
    auto h2_sumeT_hcalout_cent_acc = new TH2F( "h2_sumeT_hcalout_cent_acc", "h2_sumeT_hcalout_cent_acc", n_cent_bins, cent_bins, n_sumeT_hcalout_bins, sumeT_hcalout_bins);
    auto h2_mbdQ_cent_acc = new TH2F( "h2_mbdQ_cent_acc", "h2_mbdQ_cent_acc", n_cent_bins, cent_bins, n_mbdQ_bins, mbdQ_bins);
    
    auto h1_cent_acc = new TH1F( "h1_cent_acc", "h1_cent_acc", n_cent_bins, cent_bins );
    auto h1_sumeT_acc = new TH1F( "h1_sumeT_acc", "h1_sumeT_acc", n_sumeT_all_bins, sumeT_all_bins );
    auto h1_sumeT_cemc_acc = new TH1F( "h1_sumeT_cemc_acc", "h1_sumeT_cemc_acc", n_sumeT_cemc_bins, sumeT_cemc_bins );
    auto h1_sumeT_hcalin_acc = new TH1F( "h1_sumeT_hcalin_acc", "h1_sumeT_hcalin_acc", n_sumeT_hcalin_bins, sumeT_hcalin_bins );
    auto h1_sumeT_hcalout_acc = new TH1F( "h1_sumeT_hcalout_acc", "h1_sumeT_hcalout_acc", n_sumeT_hcalout_bins, sumeT_hcalout_bins );
    auto h1_mbdQ_acc = new TH1F( "h1_mbdQ_acc", "h1_mbdQ_acc", n_mbdQ_bins, mbdQ_bins );

    auto h1_jet_pT_acc = new TH1F( "h1_jet_pT_acc", "h1_jet_pT_acc", 150, 0, 150 );
    auto h1_jet_eta_acc = new TH1F( "h1_jet_eta_acc", "h1_jet_eta_acc", 100, -2, 2 );
    auto h1_zvrtx_acc = new TH1F( "h1_zvrtx_acc", "h1_zvrtx_acc", 200, -200, 200 );

    auto h2_sumeT_cent_rej = new TH2F( "h2_sumeT_cent_rej", "h2_sumeT_cent_rej", n_cent_bins, cent_bins, n_sumeT_all_bins, sumeT_all_bins);
    auto h2_sumeT_cemc_cent_rej = new TH2F( "h2_sumeT_cemc_cent_rej", "h2_sumeT_cemc_cent_rej", n_cent_bins, cent_bins, n_sumeT_cemc_bins, sumeT_cemc_bins);
    auto h2_sumeT_hcalin_cent_rej = new TH2F( "h2_sumeT_hcalin_cent_rej", "h2_sumeT_hcalin_cent_rej", n_cent_bins, cent_bins, n_sumeT_hcalin_bins, sumeT_hcalin_bins);
    auto h2_sumeT_hcalout_cent_rej = new TH2F( "h2_sumeT_hcalout_cent_rej", "h2_sumeT_hcalout_cent_rej", n_cent_bins, cent_bins, n_sumeT_hcalout_bins, sumeT_hcalout_bins);
    auto h2_mbdQ_cent_rej = new TH2F( "h2_mbdQ_cent_rej", "h2_mbdQ_cent_rej", n_cent_bins, cent_bins, n_mbdQ_bins, mbdQ_bins);

    auto h1_cent_rej = new TH1F( "h1_cent_rej", "h1_cent_rej", n_cent_bins, cent_bins );
    auto h1_sumeT_rej = new TH1F( "h1_sumeT_rej", "h1_sumeT_rej", n_sumeT_all_bins, sumeT_all_bins );
    auto h1_sumeT_cemc_rej = new TH1F( "h1_sumeT_cemc_rej", "h1_sumeT_cemc_rej", n_sumeT_cemc_bins, sumeT_cemc_bins );
    auto h1_sumeT_hcalin_rej = new TH1F( "h1_sumeT_hcalin_rej", "h1_sumeT_hcalin_rej", n_sumeT_hcalin_bins, sumeT_hcalin_bins );
    auto h1_sumeT_hcalout_rej = new TH1F( "h1_sumeT_hcalout_rej", "h1_sumeT_hcalout_rej", n_sumeT_hcalout_bins, sumeT_hcalout_bins );
    auto h1_mbdQ_rej = new TH1F( "h1_mbdQ_rej", "h1_mbdQ_rej", n_mbdQ_bins, mbdQ_bins );

    auto h1_jet_pT_rej = new TH1F( "h1_jet_pT_rej", "h1_jet_pT_rej", 150, 0, 150 );
    auto h1_jet_eta_rej = new TH1F( "h1_jet_eta_rej", "h1_jet_eta_rej", 100, -2, 2 );
    auto h1_zvrtx_rej = new TH1F( "h1_zvrtx_rej", "h1_zvrtx_rej", 200, -200, 200 );

    int n_accepted = 0;
    for ( int ientry = 0; ientry < nentries; ++ientry )
    {
        if ( ientry % ( nentries / 10 ) == 0 ) 
        {
            std::cout << "Preliminary loop: Processing entry " << ientry  << " / " << nentries << std::endl;
        }

        t -> GetEntry(ientry);

        float sumeT_corr = sum_eT_all;
        
        int n_jets_reco = static_cast<int>( jet_pT->size() );
        std::vector< std::pair< int, float > > accepted_reco_jets_eT {};
        std::vector< std::pair< int, float > > accepted_reco_jets_pT {};
        for ( int ijet = 0; 
            ijet < n_jets_reco; 
            ++ijet 
        ) 
        {
            if ( jet_pT->at(ijet) < pt_min
                || jet_E->at(ijet) < e_min
                || !AnaUtils::accept_jet_eta( jet_eta->at(ijet), zvrtx, jet_R )
            ) 
            {
                h1_jet_pT_rej -> Fill( jet_pT->at(ijet) );
                h1_jet_eta_rej -> Fill( jet_eta->at(ijet) );
                continue;
            } 
            accepted_reco_jets_eT.push_back( std::make_pair( ijet, jet_E->at(ijet) / cosh(jet_eta->at(ijet)) ) );
            accepted_reco_jets_pT.push_back( std::make_pair( ijet, jet_pT->at(ijet) ) );
        }   
        if ( omit_n_reco_jet_sumeT > 0 ) 
        {
            // sort by pT descending
            std::sort( accepted_reco_jets_eT.begin(), 
                accepted_reco_jets_eT.end(), 
                []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
                {
                    return a.second > b.second;
                } 
            );
    
            int n_accepted_reco = static_cast<int>( accepted_reco_jets_eT.size() );   
            for ( int ijet_omit = 0; ijet_omit < omit_n_reco_jet_sumeT; ++ijet_omit ) 
            {
                if ( ijet_omit >= n_accepted_reco ) { break; }
                sumeT_corr -= accepted_reco_jets_eT[ijet_omit].second;
            }
        }

        auto mean_eT = p_sumeT_cent -> GetBinContent( p_sumeT_cent -> FindBin( cent ) );
        auto sigma_eT = p_sumeT_cent -> GetBinError( p_sumeT_cent -> FindBin( cent ) );
        auto lower_cut = mean_eT - ( sumeT_sigma_thres * sigma_eT );
        auto upper_cut = mean_eT + ( sumeT_sigma_thres * sigma_eT );

        bool pass_sumeT_cut = ( sumeT_corr >= lower_cut ) && ( sumeT_corr <= upper_cut );
        bool pass_zvrtx_cut = TMath::Abs(zvrtx) <= z_max;
        // bool has_accepted_jets = !accepted_reco_jets_eT.empty();

        if ( !pass_zvrtx_cut 
            || !pass_sumeT_cut 
            // || !has_accepted_jets
        ) // event rejected if it fails any of the cuts
        {
            h2_sumeT_cent_rej -> Fill( cent, sumeT_corr );
            h2_sumeT_cemc_cent_rej -> Fill( cent, sum_eT_cemc );
            h2_sumeT_hcalin_cent_rej -> Fill( cent, sum_eT_hcalin );
            h2_sumeT_hcalout_cent_rej -> Fill( cent, sum_eT_hcalout );
            h2_mbdQ_cent_rej -> Fill( cent, mbd_q_N + mbd_q_S );
            h1_cent_rej -> Fill( cent );
            h1_sumeT_rej -> Fill( sumeT_corr );
            h1_sumeT_cemc_rej -> Fill( sum_eT_cemc );
            h1_sumeT_hcalin_rej -> Fill( sum_eT_hcalin );
            h1_sumeT_hcalout_rej -> Fill( sum_eT_hcalout );
            h1_mbdQ_rej -> Fill( mbd_q_N + mbd_q_S );
            h1_zvrtx_rej -> Fill( zvrtx );
            for ( int ijet = 0; ijet < n_jets_reco; ++ijet )
            { // all jets go in the rejected jet histograms since the event is rejected
                h1_jet_pT_rej -> Fill( jet_pT->at(ijet) );
                h1_jet_eta_rej -> Fill( jet_eta->at(ijet) );
            }


            continue;
    
        }


        // accepted event
        ++n_accepted;
        h2_sumeT_cent_acc -> Fill( cent, sumeT_corr );
        h2_sumeT_cemc_cent_acc -> Fill( cent, sum_eT_cemc );
        h2_sumeT_hcalin_cent_acc -> Fill( cent, sum_eT_hcalin );
        h2_sumeT_hcalout_cent_acc -> Fill( cent, sum_eT_hcalout );
        h2_mbdQ_cent_acc -> Fill( cent, mbd_q_N + mbd_q_S );
        h1_cent_acc -> Fill( cent );
        h1_sumeT_acc -> Fill( sumeT_corr );
        h1_sumeT_cemc_acc -> Fill( sum_eT_cemc );
        h1_sumeT_hcalin_acc -> Fill( sum_eT_hcalin );
        h1_sumeT_hcalout_acc -> Fill( sum_eT_hcalout );
        h1_mbdQ_acc -> Fill( mbd_q_N + mbd_q_S );
        h1_zvrtx_acc -> Fill( zvrtx );
       
        sum_eT_corr = sumeT_corr; // assign to branch variable for tree
        jet_E_acc.clear();
        jet_pT_acc.clear();
        jet_eta_acc.clear();
        jet_phi_acc.clear();
        jet_unsub_E_acc.clear();
        jet_unsub_pT_acc.clear();
        
        // sort by pT descending for filling tree branches (not strictly necessary, but can be useful for later analysis)
        std::sort( accepted_reco_jets_pT.begin(), 
            accepted_reco_jets_pT.end(),
            []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
            {
                return a.second > b.second;
            }

        );
        
        // fill accepted jets into branch vectors

        for ( const auto& jet_pair : accepted_reco_jets_pT )
        {            
            int ijet = jet_pair.first;
            jet_E_acc.push_back( jet_E->at(ijet) );
            jet_pT_acc.push_back( jet_pT->at(ijet) );
            jet_eta_acc.push_back( jet_eta->at(ijet) );
            jet_phi_acc.push_back( jet_phi->at(ijet) );
            jet_unsub_E_acc.push_back( jet_unsub_E->at(ijet) );
            jet_unsub_pT_acc.push_back( jet_unsub_pT->at(ijet) );
            h1_jet_pT_acc -> Fill( jet_pT->at(ijet) );
            h1_jet_eta_acc -> Fill( jet_eta->at(ijet) );
        }

        // fill tree branches for accepted event
        tout -> Fill();

    } // end event loop
    std::cout << "Event loop complete. Accepted " << n_accepted << " events out of " << nentries << " total." << std::endl;


    fout -> cd();
    tout -> Write();
    p_sumeT_cent -> SetName( "p_sumeT_cent_before" );
    p_sumeT_cemc_cent -> SetName( "p_sumeT_cemc_cent_before" );
    p_sumeT_hcalin_cent -> SetName( "p_sumeT_hcalin_cent_before" );
    p_sumeT_hcalout_cent -> SetName( "p_sumeT_hcalout_cent_before" );
    p_mbdQ_cent -> SetName( "p_mbdQ_cent_before" );
    h2_sumeT_cent -> SetName( "h2_sumeT_cent_before" );
    h2_sumeT_cemc_cent -> SetName( "h2_sumeT_cemc_cent_before" );
    h2_sumeT_hcalin_cent -> SetName( "h2_sumeT_hcalin_cent_before" );
    h2_sumeT_hcalout_cent -> SetName( "h2_sumeT_hcalout_cent_before" );
    h2_mbdQ_cent -> SetName( "h2_mbdQ_cent_before" );
    h1_cent -> SetName( "h1_cent_before" );
    h1_sumeT -> SetName( "h1_sumeT_before" );
    h1_sumeT_cemc -> SetName( "h1_sumeT_cemc_before" );
    h1_sumeT_hcalin -> SetName( "h1_sumeT_hcalin_before" );
    h1_sumeT_hcalout -> SetName( "h1_sumeT_hcalout_before" );
    h1_mbdQ -> SetName( "h1_mbdQ_before" );
    h1_zvrtx -> SetName( "h1_zvrtx_before" );

    p_sumeT_cent -> Write();
    p_sumeT_cemc_cent -> Write();
    p_sumeT_hcalin_cent -> Write();
    p_sumeT_hcalout_cent -> Write();
    p_mbdQ_cent -> Write();
    h2_sumeT_cent -> Write();
    h2_sumeT_cemc_cent -> Write();
    h2_sumeT_hcalin_cent -> Write();
    h2_sumeT_hcalout_cent -> Write();
    h2_mbdQ_cent -> Write();
    h1_cent -> Write();
    h1_sumeT -> Write();
    h1_sumeT_cemc -> Write();
    h1_sumeT_hcalin -> Write();
    h1_sumeT_hcalout -> Write();
    h1_mbdQ -> Write();
    h1_zvrtx -> Write();
    
    h2_sumeT_cent_acc -> Write();
    h2_sumeT_cemc_cent_acc -> Write();
    h2_sumeT_hcalin_cent_acc -> Write();
    h2_sumeT_hcalout_cent_acc -> Write();
    h2_mbdQ_cent_acc -> Write();
    h1_cent_acc -> Write();
    h1_sumeT_acc -> Write();
    h1_sumeT_cemc_acc -> Write();
    h1_sumeT_hcalin_acc -> Write();
    h1_sumeT_hcalout_acc -> Write();
    h1_mbdQ_acc -> Write();
    h1_jet_pT_acc -> Write();
    h1_jet_eta_acc -> Write();
    h1_zvrtx_acc -> Write();
  
    h2_sumeT_cent_rej -> Write();
    h2_sumeT_cemc_cent_rej -> Write();
    h2_sumeT_hcalin_cent_rej -> Write();
    h2_sumeT_hcalout_cent_rej -> Write();
    h2_mbdQ_cent_rej -> Write();
    h1_cent_rej -> Write();
    h1_sumeT_rej -> Write();
    h1_sumeT_cemc_rej -> Write();
    h1_sumeT_hcalin_rej -> Write();
    h1_sumeT_hcalout_rej -> Write();
    h1_mbdQ_rej -> Write();
    h1_jet_pT_rej -> Write();
    h1_jet_eta_rej -> Write();
    h1_zvrtx_rej -> Write();

    std::string histonly_file = outfile;
    histonly_file.replace( histonly_file.find(".root"), 5, "_histsonly.root" );
    auto fout_histsonly = TFile::Open( histonly_file.c_str(), "RECREATE" );
    fout_histsonly -> cd();
    p_sumeT_cent -> Write();
    p_sumeT_cemc_cent -> Write();
    p_sumeT_hcalin_cent -> Write();
    p_sumeT_hcalout_cent -> Write();
    p_mbdQ_cent -> Write();
    h2_sumeT_cent -> Write();
    h2_sumeT_cemc_cent -> Write();
    h2_sumeT_hcalin_cent -> Write();
    h2_sumeT_hcalout_cent -> Write();
    h2_mbdQ_cent -> Write();
    h1_cent -> Write();
    h1_sumeT -> Write();
    h1_sumeT_cemc -> Write();
    h1_sumeT_hcalin -> Write();
    h1_sumeT_hcalout -> Write();
    h1_mbdQ -> Write();
    h1_zvrtx -> Write();
    
    h2_sumeT_cent_acc -> Write();
    h2_sumeT_cemc_cent_acc -> Write();
    h2_sumeT_hcalin_cent_acc -> Write();
    h2_sumeT_hcalout_cent_acc -> Write();
    h2_mbdQ_cent_acc -> Write();
    h1_cent_acc -> Write();
    h1_sumeT_acc -> Write();
    h1_sumeT_cemc_acc -> Write();
    h1_sumeT_hcalin_acc -> Write();
    h1_sumeT_hcalout_acc -> Write();
    h1_mbdQ_acc -> Write();
    h1_jet_pT_acc -> Write();
    h1_jet_eta_acc -> Write();
    h1_zvrtx_acc -> Write();
  
    h2_sumeT_cent_rej -> Write();
    h2_sumeT_cemc_cent_rej -> Write();
    h2_sumeT_hcalin_cent_rej -> Write();
    h2_sumeT_hcalout_cent_rej -> Write();
    h2_mbdQ_cent_rej -> Write();
    h1_cent_rej -> Write();
    h1_sumeT_rej -> Write();
    h1_sumeT_cemc_rej -> Write();
    h1_sumeT_hcalin_rej -> Write();
    h1_sumeT_hcalout_rej -> Write();
    h1_mbdQ_rej -> Write();
    h1_jet_pT_rej -> Write();
    h1_jet_eta_rej -> Write();
    h1_zvrtx_rej -> Write();

    fout_histsonly -> Close();
    fout -> Close();
    std::cout << "Wrote full output file: " << outfile << std::endl;
    std::cout << "Wrote histograms only file: " << histonly_file << std::endl;

    fin -> Close();
    std::cout << "clean_ttree() complete." << std::endl;
    return 0;
}

#endif // _CLEAN_TTREE_C_