inline float dphi_wrap( const float phi1, const float phi2 ) 
{
    float dphi = phi2-phi1;
    if (dphi > TMath::Pi())
    {
        dphi -= 2 * TMath::Pi();
    }
    if (dphi < -TMath::Pi())
    {
        dphi += 2 * TMath::Pi();
    }
    return fabs(dphi);
}

inline float deta_abs( const float eta1, const float eta2 ) 
{ 
    return fabs(eta2 - eta1); 
}

inline bool accept_jet_eta( const float jeteta, const float zvrtx, const float jet_R  = 0.3 )
{
    const float CALO_ABS_Z[3] = {130.23, 170.299, 301.683};
    const float CALO_RADIUS[3] = {93.5, 127.503, 225.87};
    float min_eta = -999, MAX_eta = 999;
    for (int i=0; i<3; i++) 
    {
       float min_z = -1.0*CALO_ABS_Z[i];
       float max_z = CALO_ABS_Z[i];
       float z_l = min_z - zvrtx;
       float z_h = max_z - zvrtx;
       float r = CALO_RADIUS[i];
       float eta_min = asinh( z_l / r );
       float eta_max = asinh( z_h / r );
       if ( eta_min > min_eta ) { min_eta = eta_min; }
       if ( eta_max < MAX_eta ) { MAX_eta = eta_max; }
    }
    min_eta += jet_R;
    MAX_eta -= jet_R;
    return (jeteta >= min_eta && jeteta <= MAX_eta);
}

inline float calc_dr( const float eta1, const float phi1, const float eta2, const float phi2 ) 
{
    float dphi = dphi_wrap( phi1, phi2 );
    float deta = deta_abs( eta1, eta2 );
    return sqrt( dphi*dphi + deta*deta );
}

int makeWeights( 
    const std::string & infile = "/sphenix/user/tmengel/JSTG-TF-03/macros/mdc2-scaling/haddedv2/jet20_all.root",
    const std::string & output_file = "testv2.root"
) 
{

    std::cout << "USINING TRUTH JET CORRECTION" << std::endl;

    std::cout << "Starting processData()" << std::endl;
    std::cout << "Input fole: " << infile << std::endl;
    std::cout << "Output directory: " << output_file << std::endl;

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
    float b = 0, psi2 = -999; // hijing only

    t -> SetBranchStatus( "zvrtx", true );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchStatus( "cent", true );
    t -> SetBranchAddress( "cent", &cent );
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
    float dpsi2 = -999, dpsi2_truth = -999;
    if ( t -> GetBranch("dpsi2") != nullptr )
    {
        t -> SetBranchStatus( "dpsi2", true );
        t -> SetBranchAddress( "dpsi2", &dpsi2 );
    }
    if ( t -> GetBranch("dpsi2_truth") != nullptr )
    {
        t -> SetBranchStatus( "dpsi2_truth", true );
        t -> SetBranchAddress( "dpsi2_truth", &dpsi2_truth );
    }
    // t -> SetBranchStatus( "dpsi2", true );
    // t -> SetBranchAddress( "dpsi2", &dpsi2 );
    // t -> SetBranchStatus( "dpsi2_truth", true );
    // t -> SetBranchAddress( "dpsi2_truth", &dpsi2_truth );
    // MBD
    float mbd_q_N, mbd_q_S;
    float mbd_t_N, mbd_t_S;
    // float mbd_n_N, mbd_n_S;
    // t -> SetBranchStatus( "mbd_q_N", true );
    // t -> SetBranchStatus( "mbd_q_S", true );
    // t -> SetBranchStatus( "mbd_t_N", true );
    // t -> SetBranchStatus( "mbd_t_S", true );
    // t -> SetBranchAddress( "mbd_q_N", &mbd_q_N );
    // t -> SetBranchAddress( "mbd_q_S", &mbd_q_S );
    // t -> SetBranchAddress( "mbd_t_N", &mbd_t_N );
    // t -> SetBranchAddress( "mbd_t_S", &mbd_t_S );

    // calorimeter towers
    const int n_eta = 24;
    const int n_phi = 64;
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
    float jet_R = 0.3;  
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
    }

    TProfile * p_sumeT_cent = new TProfile( "p_sumeT_cent", "p_sumeT_cent", 100, 0, 100 , "s" );    
    TProfile * p_sumeT_cemc_cent = new TProfile( "p_sumeT_cemc_cent", "p_sumeT_cemc_cent", 100, 0, 100 , "s" );
    TProfile * p_sumeT_hcalin_cent = new TProfile( "p_sumeT_hcalin_cent", "p_sumeT_hcalin_cent", 100, 0, 100 , "s" );
    TProfile * p_sumeT_hcalout_cent = new TProfile( "p_sumeT_hcalout_cent", "p_sumeT_hcalout_cent", 100, 0, 100 , "s" );
    TProfile * p_mbdQ_cent = new TProfile( "p_mbdQ_cent", "p_mbdQ_cent", 100, 0, 100 , "s" );

    TH2F * h2_sumeT_cent = new TH2F( "h2_sumeT_cent", "h2_sumeT_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_cemc_cent = new TH2F( "h2_sumeT_cemc_cent", "h2_sumeT_cemc_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_hcalin_cent = new TH2F( "h2_sumeT_hcalin_cent", "h2_sumeT_hcalin_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_hcalout_cent = new TH2F( "h2_sumeT_hcalout_cent", "h2_sumeT_hcalout_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_mbdQ_cent = new TH2F( "h2_mbdQ_cent", "h2_mbdQ_cent", 100, 0, 100, 210, -100, 2000);

    TH1F * h1_cent = new TH1F( "h1_cent", "h1_cent", 100, 0, 100 );
    std::cout << "Beginning preliminary event loop over " << nentries << " entries..." << std::endl;
    
    // make preliminary histograms
    for ( int ientry = 0; 
        ientry < nentries; 
        ++ientry )
    {
        if ( ientry % (nentries/10) == 0 ) 
        {
            std::cout << "Preliminary loop: Processing entry " << ientry
                      << " / " << nentries << std::endl;
        }

        // get leading reco jet info for event selection
        float leading_jet_pT = -1;
        float subleading_jet_pT = -1;
        float leading_jet_eta = -999;
        float subleading_jet_eta = -999;
        float leading_E = -1;
        float subleading_E = -1;
        for ( size_t i = 0; i < jet_pT->size(); ++i )
        {
            if ( (*jet_pT)[i] > leading_jet_pT )
            {
                subleading_jet_pT = leading_jet_pT;
                subleading_jet_eta = leading_jet_eta;
                subleading_E = leading_E;
                leading_jet_pT = (*jet_pT)[i];
                leading_jet_eta = (*jet_eta)[i];
                leading_E = (*jet_E)[i];
            }
            else if ( (*jet_pT)[i] > subleading_jet_pT )
            {
                subleading_jet_pT = (*jet_pT)[i];
                subleading_jet_eta = (*jet_eta)[i];
                subleading_E = (*jet_E)[i];
            }
        }

        float sumet = sum_eT_all;
        if ( leading_jet_pT > 0 && leading_jet_eta > -999 )
        {
            sumet-= leading_E/cosh(leading_jet_eta);
        }
        if ( subleading_jet_pT > 0 && subleading_jet_eta > -999 )
        {
            sumet-= subleading_E/cosh(subleading_jet_eta);
        }

        t -> GetEntry(ientry);
        p_sumeT_cent -> Fill( cent-0.5, sumet );
        p_sumeT_cemc_cent -> Fill( cent-0.5, sum_eT_cemc );
        p_sumeT_hcalin_cent -> Fill( cent-0.5, sum_eT_hcalin );
        p_sumeT_hcalout_cent -> Fill( cent-0.5, sum_eT_hcalout );
        p_mbdQ_cent -> Fill( cent-0.5, mbd_q_N + mbd_q_S );
        h2_sumeT_cent -> Fill( cent - 0.5, sumet );
        h2_sumeT_cemc_cent -> Fill( cent - 0.5, sum_eT_cemc );
        h2_sumeT_hcalin_cent -> Fill( cent - 0.5, sum_eT_hcalin );
        h2_sumeT_hcalout_cent -> Fill( cent - 0.5, sum_eT_hcalout );
        h2_mbdQ_cent -> Fill( cent - 0.5, mbd_q_N + mbd_q_S );
        h1_cent -> Fill( cent );
    } // end preliminary event loop

    std::cout << "Preliminary loop complete." << std::endl;
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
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
    tout -> Branch("dpsi2", &dpsi2, "dpsi2/F");
    if ( t -> GetBranch("dpsi2_truth") != nullptr ) 
    {
        tout -> Branch("dpsi2_truth", &dpsi2_truth, "dpsi2_truth/F");
    }
    tout -> Branch("mbd_q_N", &mbd_q_N, "mbd_q_N/F");
    tout -> Branch("mbd_q_S", &mbd_q_S, "mbd_q_S/F");
    tout -> Branch("mbd_t_N", &mbd_t_N, "mbd_t_N/F");
    tout -> Branch("mbd_t_S", &mbd_t_S, "mbd_t_S/F");
    tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    float sumet = 0;
    tout -> Branch("sum_eT_all", &sumet, "sum_eT_all/F");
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

    int events_total[100] = {0};
    int events_passed[100] = {0};
    int events_failed[100] = {0};

    TH1F * h_sumeT = new TH1F( "h_sumeT", "h_sumeT", 210, -100, 2000 );
    TH1F * h_sumeT_cemc = new TH1F( "h_sumeT_cemc", "h_sumeT_cemc", 210, -100, 2000 );
    TH1F * h_sumeT_hcalin = new TH1F( "h_sumeT_hcalin", "h_sumeT_hcalin", 210, -100, 2000 );
    TH1F * h_sumeT_hcalout = new TH1F( "h_sumeT_hcalout", "h_sumeT_hcalout", 210, -100, 2000 );
    TH1F * h_mbdQ = new TH1F( "h_mbdQ", "h_mbdQ", 210, -100, 2000 );
    TH1F * h_zvrtx = new TH1F( "h_zvrtx", "h_zvrtx", 200, -100, 100 );
    TH1F * h_cent = new TH1F( "h_cent", "h_cent", 100, 0, 100 );

    for ( int ientry = 0; 
        ientry < nentries; 
        ++ientry )
    {
        if ( ientry % (nentries/10) == 0 ) 
        {
            std::cout << "Processing entry " << ientry
                      << " / " << nentries << std::endl;
        }

        t -> GetEntry(ientry);

        // leading jet selection
        float leading_jet_pT = -1;
        float subleading_jet_pT = -1;
        float leading_jet_eta = -999;
        float subleading_jet_eta = -999;
        float leading_E = -1;
        float subleading_E = -1;
        for ( size_t i = 0; i < jet_pT->size(); ++i )
        {
            if ( (*jet_pT)[i] > leading_jet_pT )
            {
                subleading_jet_pT = leading_jet_pT;
                subleading_jet_eta = leading_jet_eta;
                subleading_E = leading_E;
                leading_jet_pT = (*jet_pT)[i];
                leading_jet_eta = (*jet_eta)[i];
                leading_E = (*jet_E)[i];
            }
            else if ( (*jet_pT)[i] > subleading_jet_pT )
            {
                subleading_jet_pT = (*jet_pT)[i];
                subleading_jet_eta = (*jet_eta)[i];
                subleading_E = (*jet_E)[i];
            }
        }

        float sumet = sum_eT_all;
        if ( leading_jet_pT > 0 && leading_jet_eta > -999 )
        {
            sumet-= leading_E/cosh(leading_jet_eta);
        }
        if ( subleading_jet_pT > 0 && subleading_jet_eta > -999 )
        {
            sumet-= subleading_E/cosh(subleading_jet_eta);
        }



        auto mean_eT = p_sumeT_cent -> GetBinContent( cent );
        auto sigma_eT = p_sumeT_cent -> GetBinError( cent );
        auto lower_cut = mean_eT - 3.5 * sigma_eT;
        auto upper_cut = mean_eT + 3.5 * sigma_eT;
        events_total[ cent - 1 ]++;
        if ( sumet < lower_cut || sumet > upper_cut )
        {
            events_failed[ cent - 1 ]++;
            continue;
        }
        events_passed[ cent - 1 ]++;

        h_sumeT -> Fill( sumet );
        h_sumeT_cemc -> Fill( sum_eT_cemc );
        h_sumeT_hcalin -> Fill( sum_eT_hcalin );
        h_sumeT_hcalout -> Fill( sum_eT_hcalout );
        h_mbdQ -> Fill( mbd_q_N + mbd_q_S );
        h_zvrtx -> Fill( zvrtx );
        h_cent -> Fill( cent );

        tout -> Fill();

    } // end event loop

    auto h_eff = new TH1F( "h_eff", "h_eff", 100, 0, 100 );
    for ( int i = 0; i < 100; ++i )
    {
        double eff = 0;
        if ( events_total[i] > 0 )
        {
            eff = static_cast<double>( events_passed[i] ) / static_cast<double>( events_total[i] );
        }
        h_eff -> SetBinContent( i+1, eff );
    }
    

    TCanvas * c;

    fout -> cd();
    tout -> Write();
    h_sumeT -> GetXaxis() -> SetTitle("Sum E_{T} [GeV]");
    h_sumeT -> GetYaxis() -> SetTitle("Counts");
    h_sumeT -> Write();
    h_sumeT_cemc -> GetXaxis() -> SetTitle("Sum E_{T}^{CEMC} [GeV]");
    h_sumeT_cemc -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_cemc -> Write();
    h_sumeT_hcalin -> GetXaxis() -> SetTitle("Sum E_{T}^{HCALin} [GeV]");
    h_sumeT_hcalin -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_hcalin -> Write();
    h_sumeT_hcalout -> GetXaxis() -> SetTitle("Sum E_{T}^{HCALout} [GeV]");
    h_sumeT_hcalout -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_hcalout -> Write();
    h_cent -> Write();
    h1_cent -> Write();
    h_mbdQ -> GetXaxis() -> SetTitle("Q_{MBD} [ADC]");
    h_mbdQ -> GetYaxis() -> SetTitle("Counts");
    h_mbdQ -> Write();
    h_zvrtx -> GetXaxis() -> SetTitle("Z_{vtx} [cm]");
    h_zvrtx -> GetYaxis() -> SetTitle("Counts");
    h_zvrtx -> Write();
    {
        c = new TCanvas( "c_sumeT", "c_sumeT", 800, 600 );
        h_sumeT -> Draw("E");
        c -> SaveAs( "sumeT.png" );
        delete c;
    }

    h_eff -> GetXaxis() -> SetTitle("Centrality [%]");
    h_eff -> GetYaxis() -> SetTitle("Eff.");
    h_eff -> Write();
    {
        c = new TCanvas( "c_eff", "c_eff", 800, 600 );
        h_eff -> Draw("E");
        c -> SaveAs( "efficiency_vs_cent.png" );
        delete c;
    }

    p_sumeT_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T} #rangle [GeV]");
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_cent -> GetYaxis() -> SetTitle("Sum E_{T} [GeV]");
    h2_sumeT_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_cent", "c_sumeT_cent", 800, 600 );
        h2_sumeT_cent -> Draw("colz");
        p_sumeT_cent -> SetLineColor(kRed+2);
        p_sumeT_cent -> SetLineWidth(2);
        p_sumeT_cent -> Draw("same E");
        c -> SaveAs( "sumeT_vs_cent.png" );
        delete c;
    }

    p_sumeT_cemc_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_cemc_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{CEMC} #rangle [GeV]");
    p_sumeT_cemc_cent -> Write();
    h2_sumeT_cemc_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_cemc_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{CEMC} [GeV]");
    h2_sumeT_cemc_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_cemc_cent", "c_sumeT_cemc_cent", 800, 600 );
        h2_sumeT_cemc_cent -> Draw("colz");
        p_sumeT_cemc_cent -> SetLineColor(kRed+2);
        p_sumeT_cemc_cent -> SetLineWidth(2);
        p_sumeT_cemc_cent -> Draw("same E");
        c -> SaveAs( "sumeT_cemc_vs_cent.png" );
        delete c;
    }

    p_sumeT_hcalin_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_hcalin_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{HCALin} #rangle [GeV]");
    p_sumeT_hcalin_cent -> Write();
    h2_sumeT_hcalin_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_hcalin_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{HCALin} [GeV]");
    h2_sumeT_hcalin_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_hcalin_cent", "c_sumeT_hcalin_cent", 800, 600 );
        h2_sumeT_hcalin_cent -> Draw("colz");
        p_sumeT_hcalin_cent -> SetLineColor(kRed+2);
        p_sumeT_hcalin_cent -> SetLineWidth(2);
        p_sumeT_hcalin_cent -> Draw("same E");
        c -> SaveAs( "sumeT_hcalin_vs_cent.png" );
        delete c;
    }

    p_sumeT_hcalout_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_hcalout_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{HCALout} #rangle [GeV]");
    p_sumeT_hcalout_cent -> Write();
    h2_sumeT_hcalout_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_hcalout_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{HCALout} [GeV]");
    h2_sumeT_hcalout_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_hcalout_cent", "c_sumeT_hcalout_cent", 800, 600 );
        h2_sumeT_hcalout_cent -> Draw("colz");
        p_sumeT_hcalout_cent -> SetLineColor(kRed+2);
        p_sumeT_hcalout_cent -> SetLineWidth(2);
        p_sumeT_hcalout_cent -> Draw("same E");
        c -> SaveAs( "sumeT_hcalout_vs_cent.png" );
        delete c;
    }

    p_mbdQ_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_mbdQ_cent -> GetYaxis() -> SetTitle("#langle Q_{MBD} #rangle [ADC]");
    p_mbdQ_cent -> Write();
    h2_mbdQ_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_mbdQ_cent -> GetYaxis() -> SetTitle("Q_{MBD} [ADC]");
    h2_mbdQ_cent -> Write();
    {
        c = new TCanvas( "c_mbdQ_cent", "c_mbdQ_cent", 800, 600 );
        h2_mbdQ_cent -> Draw("colz");
        p_mbdQ_cent -> SetLineColor(kRed+2);
        p_mbdQ_cent -> SetLineWidth(2);
        p_mbdQ_cent -> Draw("same E");
        c -> SaveAs( "mbdQ_vs_cent.png" );
        delete c;
    }

    // fout -> Close();
    
    std::string histonly_file = output_file;
    histonly_file.replace( histonly_file.find(".root"), 5, "_histsonly.root" );

    auto fout_histsonly = TFile::Open( histonly_file.c_str(), "RECREATE" );
    fout_histsonly -> cd();
    h_sumeT -> Write();
    h_sumeT_cemc -> Write();
    h_sumeT_hcalin -> Write();
    h_sumeT_hcalout -> Write();
    h_mbdQ -> Write();
    h_zvrtx -> Write();
    h_eff -> Write();
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> Write();
    p_sumeT_cemc_cent -> Write();
    h2_sumeT_cemc_cent -> Write();
    p_sumeT_hcalin_cent -> Write();
    h2_sumeT_hcalin_cent -> Write();
    p_sumeT_hcalout_cent -> Write();
    h2_sumeT_hcalout_cent -> Write();
    p_mbdQ_cent -> Write();
    h2_mbdQ_cent -> Write();
    fout_histsonly -> Close();
    std::cout << "Wrote histograms only file: " << histonly_file << std::endl;

    
    fin -> Close();
    std::cout << "processData() complete." << std::endl;
    return 0;
}
