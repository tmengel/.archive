inline float correctCaloEta( const float eta0, const float zvrtx, const float R )
{
    double z0 = sinh(eta0) * R;
    double z1 = z0 - zvrtx;
    double eta1 = asinh( z1 / R );
    return eta1;
}



int skimFile( 
    const std::string & input_file = "/sphenix/tg/tg01/jets/tmengel/mdc2/run31/MB_scaled/AnaTree_run31_hijing-00000031-00010.root",
    const std::string & output_file = "test_hijing.root",
    const int JETR = 3,
    const float MINJETPT = 3.0f,
    const int pThat = -1
)
{
    std::cout << "Starting skimData()" << std::endl;
    std::cout << "\tInput file: " << input_file << std::endl;   
    std::cout << "\tOutput file: " << output_file << std::endl;
    std::cout << "\tJet radius: " << JETR << std::endl;

    const float CEMC_RADII = 93.5;
    const float HCALIN_RADII = 127.503;
    const float HCALOUT_RADII = 225.87;
    const int n_eta = 24;
    const int n_phi = 64;

    // OPEN and init -------------------------------------------
    auto fin = TFile::Open( input_file.c_str(), "READ" );
    if ( !fin || !fin->IsOpen() ) 
    {
        std::cerr << "Error: Could not open input file: " << input_file << std::endl;
        return -1;
    }

    auto EventTree = (TTree*)fin->Get("EventTree");
    if (!EventTree) 
    {
        std::cerr << "Error: Could not find EventTree in file: " << input_file << std::endl;
        return -1;
    }
    EventTree->SetBranchStatus("*", false); // disable all branches
 
    auto AntiKt_TowerInfo_Sub1 = (TTree*)fin->Get( Form("AntiKt_TowerInfo_r0%d_Sub1", JETR) );
    if (!AntiKt_TowerInfo_Sub1) 
    {
        std::cerr << "Error: Could not find " << Form("AntiKt_TowerInfo_r0%d_Sub1", JETR) << " in file: " << input_file << std::endl;
        return -1;
    }
    AntiKt_TowerInfo_Sub1->SetBranchStatus("*", false); // disable all branches

    auto AntiKt_Truth = (TTree*)fin->Get( Form("AntiKt_Truth_r0%d", JETR) );
    bool hasTruth = true;
    if (!AntiKt_Truth) 
    {
        std::cout << "Warning: Could not find " << Form("AntiKt_Truth_r0%d", JETR) << " in file: " << input_file << std::endl;
        hasTruth = false;
    }
    else
    {
        AntiKt_Truth->SetBranchStatus("*", false); // disable all branches
    }

    // event info
    int event_id = -1;
    float zvrtx;
    int cent;
    float b = 0, psi2 = -999; // hijing only
    
    EventTree -> SetBranchStatus( "event_id", true );
    EventTree -> SetBranchAddress( "event_id", &event_id );
    EventTree -> SetBranchStatus( "zvrtx", true );
    EventTree -> SetBranchAddress( "zvrtx", &zvrtx );
    EventTree -> SetBranchStatus( "cent", true );
    EventTree -> SetBranchAddress( "cent", &cent );
    if ( EventTree->GetBranch("b") != nullptr )
    {
        EventTree -> SetBranchStatus( "b", true );
        EventTree -> SetBranchAddress( "b", &b );
    }
    if ( EventTree->GetBranch("psi2") != nullptr )
    {
        EventTree -> SetBranchStatus( "psi2", true );
        EventTree -> SetBranchAddress( "psi2", &psi2 );
    }

    // sEPD (data only)
    std::vector< float > * sepd_E = nullptr;
    std::vector< float > * sepd_phi = nullptr;
    std::vector< float > * sepd_R = nullptr;
    std::vector< int >   * sepd_arm = nullptr;
    std::vector< int >   * sepd_isgood = nullptr;
    if ( EventTree->GetBranch("sepd_energy") != nullptr ) 
    {
        EventTree -> SetBranchStatus( "sepd_energy", true );
        EventTree -> SetBranchStatus( "sepd_phi", true );
        EventTree -> SetBranchStatus( "sepd_radius", true );
        EventTree -> SetBranchStatus( "sepd_arm", true );
        EventTree -> SetBranchStatus( "sepd_isgood", true );
        EventTree -> SetBranchAddress( "sepd_energy", &sepd_E );
        EventTree -> SetBranchAddress( "sepd_phi", &sepd_phi );
        EventTree -> SetBranchAddress( "sepd_radius", &sepd_R );
        EventTree -> SetBranchAddress( "sepd_arm", &sepd_arm );
        EventTree -> SetBranchAddress( "sepd_isgood", &sepd_isgood );
    }

    // MBD
    float mbd_q_N, mbd_q_S;
    float mbd_t_N, mbd_t_S;
    float mbd_n_N, mbd_n_S;
    EventTree -> SetBranchStatus( "mbd_q_N", true );
    EventTree -> SetBranchStatus( "mbd_q_S", true );
    EventTree -> SetBranchStatus( "mbd_t_N", true );
    EventTree -> SetBranchStatus( "mbd_t_S", true );
    EventTree -> SetBranchStatus( "mbd_n_N", true );
    EventTree -> SetBranchStatus( "mbd_n_S", true );
    EventTree -> SetBranchAddress( "mbd_q_N", &mbd_q_N );
    EventTree -> SetBranchAddress( "mbd_q_S", &mbd_q_S );
    EventTree -> SetBranchAddress( "mbd_t_N", &mbd_t_N );
    EventTree -> SetBranchAddress( "mbd_t_S", &mbd_t_S );
    EventTree -> SetBranchAddress( "mbd_n_N", &mbd_n_N );
    EventTree -> SetBranchAddress( "mbd_n_S", &mbd_n_S );

    // calorimeter towers
    float cemc_E[n_eta][n_phi], cemc_sub1_E[n_eta][n_phi];
    float cemc_time[n_eta][n_phi];
    float cemc_eta[n_eta][n_phi];
    float cemc_phi[n_eta][n_phi];
    float cemc_isgood[n_eta][n_phi];
    EventTree -> SetBranchStatus( "cemc_E", true );
    EventTree -> SetBranchStatus( "cemc_sub1_E", true );
    EventTree -> SetBranchStatus( "cemc_time", true );
    EventTree -> SetBranchStatus( "cemc_isgood", true );
    EventTree -> SetBranchStatus( "cemc_eta", true );
    EventTree -> SetBranchStatus( "cemc_phi", true );
    EventTree -> SetBranchAddress( "cemc_E", cemc_E );
    EventTree -> SetBranchAddress( "cemc_sub1_E", cemc_sub1_E );
    EventTree -> SetBranchAddress( "cemc_time", cemc_time );
    EventTree -> SetBranchAddress( "cemc_isgood", cemc_isgood );
    EventTree -> SetBranchAddress( "cemc_eta", cemc_eta );
    EventTree -> SetBranchAddress( "cemc_phi", cemc_phi );

    float hcalin_E[n_eta][n_phi], hcalin_sub1_E[n_eta][n_phi];
    float hcalin_time[n_eta][n_phi];
    float hcalin_isgood[n_eta][n_phi];
    float hcalin_eta[n_eta][n_phi];
    float hcalin_phi[n_eta][n_phi];
    EventTree -> SetBranchStatus( "hcalin_E", true );
    EventTree -> SetBranchStatus( "hcalin_sub1_E", true );
    EventTree -> SetBranchStatus( "hcalin_time", true );
    EventTree -> SetBranchStatus( "hcalin_isgood", true );
    EventTree -> SetBranchStatus( "hcalin_eta", true );
    EventTree -> SetBranchStatus( "hcalin_phi", true );
    EventTree -> SetBranchAddress( "hcalin_E", hcalin_E );
    EventTree -> SetBranchAddress( "hcalin_sub1_E", hcalin_sub1_E );
    EventTree -> SetBranchAddress( "hcalin_time", hcalin_time );
    EventTree -> SetBranchAddress( "hcalin_isgood", hcalin_isgood );
    EventTree -> SetBranchAddress( "hcalin_eta", hcalin_eta );
    EventTree -> SetBranchAddress( "hcalin_phi", hcalin_phi );

    float hcalout_E[n_eta][n_phi] , hcalout_sub1_E[n_eta][n_phi];
    float hcalout_time[n_eta][n_phi];
    float hcalout_isgood[n_eta][n_phi];
    float hcalout_eta[n_eta][n_phi];
    float hcalout_phi[n_eta][n_phi];
    EventTree -> SetBranchStatus( "hcalout_E", true );
    EventTree -> SetBranchStatus( "hcalout_sub1_E", true );
    EventTree -> SetBranchStatus( "hcalout_time", true );
    EventTree -> SetBranchStatus( "hcalout_isgood", true );
    EventTree -> SetBranchStatus( "hcalout_eta", true );
    EventTree -> SetBranchStatus( "hcalout_phi", true );
    EventTree -> SetBranchAddress( "hcalout_E", hcalout_E );
    EventTree -> SetBranchAddress( "hcalout_sub1_E", hcalout_sub1_E );
    EventTree -> SetBranchAddress( "hcalout_time", hcalout_time );
    EventTree -> SetBranchAddress( "hcalout_isgood", hcalout_isgood );
    EventTree -> SetBranchAddress( "hcalout_eta", hcalout_eta );
    EventTree -> SetBranchAddress( "hcalout_phi", hcalout_phi );
    
    int nentries = EventTree->GetEntries();
    if ( nentries < 1 ) 
    {
        std::cerr << "Error: No entries in EventTree in file: " << input_file << std::endl;
        return -1;
    }

    std::cout << "Number of entries in tree EventTree: " << nentries << std::endl;

    float jet_R = 0.3;  
    int jet_sub1_event_id = -1;
    std::vector<float> * jet_sub1_E = 0;
    std::vector<float> * jet_sub1_pT = 0;
    std::vector<float> * jet_sub1_eta = 0;
    std::vector<float> * jet_sub1_phi = 0;
    std::vector<float> * jet_sub1_unsub_E = 0;
    std::vector<float> * jet_sub1_unsub_pT = 0;
    std::vector<std::vector<int>> * jet_sub1_comp_ieta = 0;
    std::vector<std::vector<int>> * jet_sub1_comp_iphi = 0;
    std::vector<std::vector<int>> * jet_sub1_comp_layer = 0;
    AntiKt_TowerInfo_Sub1->SetBranchStatus("event_id", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_E", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_pT", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_eta", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_phi", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_unsub_E", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_unsub_pT", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_comp_ieta", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_comp_iphi", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_comp_caloid", true);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("event_id", &jet_sub1_event_id);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_E", &jet_sub1_E);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_pT", &jet_sub1_pT);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_eta", &jet_sub1_eta);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_phi", &jet_sub1_phi);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_unsub_E", &jet_sub1_unsub_E);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_unsub_pT", &jet_sub1_unsub_pT);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_comp_ieta", &jet_sub1_comp_ieta);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_comp_iphi", &jet_sub1_comp_iphi);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_comp_caloid", &jet_sub1_comp_layer);
    int nentries_jet_sub1 = AntiKt_TowerInfo_Sub1->GetEntries();
    std::cout << "Number of entries in tree " << Form("AntiKt_TowerInfo_r0%d_Sub1", JETR) << ": " << nentries_jet_sub1 << std::endl;

    // truth info (if available)
    int truth_event_id = -1;
    std::vector<float> * truth_jet_E = 0;
    std::vector<float> * truth_jet_pT = 0;
    std::vector<float> * truth_jet_eta = 0;
    std::vector<float> * truth_jet_phi = 0;
    int nentries_truth = 0;
    if ( hasTruth )
    {
        AntiKt_Truth->SetBranchStatus("event_id", true);
        AntiKt_Truth->SetBranchStatus("jet_E", true);
        AntiKt_Truth->SetBranchStatus("jet_pT", true);
        AntiKt_Truth->SetBranchStatus("jet_eta", true);
        AntiKt_Truth->SetBranchStatus("jet_phi", true);
        AntiKt_Truth->SetBranchAddress("event_id", &truth_event_id);
        AntiKt_Truth->SetBranchAddress("jet_E", &truth_jet_E);
        AntiKt_Truth->SetBranchAddress("jet_pT", &truth_jet_pT);
        AntiKt_Truth->SetBranchAddress("jet_eta", &truth_jet_eta);
        AntiKt_Truth->SetBranchAddress("jet_phi", &truth_jet_phi);
        nentries_truth = AntiKt_Truth->GetEntries();
        std::cout << "Number of entries in tree " << Form("AntiKt_Truth_r0%d", JETR) << ": " << nentries_truth << std::endl;
    }

    std::cout << "Input file and trees successfully initialized." << std::endl;


    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout->Branch("cent", &cent, "cent/I");
    if ( EventTree->GetBranch("b") != nullptr ) 
    {
        tout->Branch("b", &b, "b/F");
    }
    if ( EventTree->GetBranch("psi2") != nullptr ) 
    {
        tout->Branch("psi2", &psi2, "psi2/F");
    }
    if ( EventTree->GetBranch("sepd_energy") != nullptr ) 
    {
        tout->Branch("sepd_E", &sepd_E);
        tout->Branch("sepd_phi", &sepd_phi);
        tout->Branch("sepd_R", &sepd_R);
        tout->Branch("sepd_arm", &sepd_arm);
        tout->Branch("sepd_isgood", &sepd_isgood);
    }
    tout->Branch("mbd_q_N", &mbd_q_N, "mbd_q_N/F");
    tout->Branch("mbd_q_S", &mbd_q_S, "mbd_q_S/F");
    tout->Branch("mbd_t_N", &mbd_t_N, "mbd_t_N/F");
    tout->Branch("mbd_t_S", &mbd_t_S, "mbd_t_S/F");
    tout->Branch("mbd_n_N", &mbd_n_N, "mbd_n_N/F");
    tout->Branch("mbd_n_S", &mbd_n_S, "mbd_n_S/F");

    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    float cemc_eT[n_eta][n_phi], hcalin_eT[n_eta][n_phi], hcalout_eT[n_eta][n_phi];
    tout->Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout->Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout->Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    tout->Branch("sum_eT_all", &sum_eT_all, "sum_eT_all/F");

    tout->Branch("cemc_eT", cemc_eT, Form("cemc_eT[%d][%d]/F", n_eta, n_phi));
    tout->Branch("cemc_E", cemc_E, Form("cemc_E[%d][%d]/F", n_eta, n_phi));
    tout->Branch("cemc_time", cemc_time, Form("cemc_time[%d][%d]/F", n_eta, n_phi));
    tout->Branch("cemc_isgood", cemc_isgood, Form("cemc_isgood[%d][%d]/F", n_eta, n_phi));
    
    tout->Branch("hcalin_eT", hcalin_eT, Form("hcalin_eT[%d][%d]/F", n_eta, n_phi));
    tout->Branch("hcalin_E", hcalin_E, Form("hcalin_E[%d][%d]/F", n_eta, n_phi));
    tout->Branch("hcalin_time", hcalin_time, Form("hcalin_time[%d][%d]/F", n_eta, n_phi));
    tout->Branch("hcalin_isgood", hcalin_isgood, Form("hcalin_isgood[%d][%d]/F", n_eta, n_phi));

    tout->Branch("hcalout_eT", hcalout_eT, Form("hcalout_eT[%d][%d]/F", n_eta, n_phi));
    tout->Branch("hcalout_E", hcalout_E, Form("hcalout_E[%d][%d]/F", n_eta, n_phi));
    tout->Branch("hcalout_time", hcalout_time, Form("hcalout_time[%d][%d]/F", n_eta, n_phi));
    tout->Branch("hcalout_isgood", hcalout_isgood, Form("hcalout_isgood[%d][%d]/F", n_eta, n_phi));

    std::vector<float> o_jet_E{};
    std::vector<float> o_jet_pT{};
    std::vector<float> o_jet_eta{};
    std::vector<float> o_jet_phi{};
    std::vector<float> o_jet_unsub_E{};
    std::vector<float> o_jet_unsub_pT{};
    std::vector<std::vector<int>> o_jet_comp_ieta{};
    std::vector<std::vector<int>> o_jet_comp_iphi{};
    std::vector<std::vector<int>> o_jet_comp_layer{};
    tout->Branch("jet_R", &jet_R, "jet_R/F");
    tout->Branch("jet_E", &o_jet_E);
    tout->Branch("jet_pT", &o_jet_pT);
    tout->Branch("jet_eta", &o_jet_eta);
    tout->Branch("jet_phi", &o_jet_phi);
    tout->Branch("jet_unsub_E", &o_jet_unsub_E);
    tout->Branch("jet_unsub_pT", &o_jet_unsub_pT);
    // tout->Branch("jet_comp_ieta", &o_jet_comp_ieta);
    // tout->Branch("jet_comp_iphi", &o_jet_comp_iphi);
    // tout->Branch("jet_comp_layer", &o_jet_comp_layer);

    std::vector<float> o_truth_jet_E{};
    std::vector<float> o_truth_jet_pT{};
    std::vector<float> o_truth_jet_eta{};
    std::vector<float> o_truth_jet_phi{};
    if ( hasTruth )
    {
        tout->Branch("truth_jet_E", &o_truth_jet_E);
        tout->Branch("truth_jet_pT", &o_truth_jet_pT);
        tout->Branch("truth_jet_eta", &o_truth_jet_eta);
        tout->Branch("truth_jet_phi", &o_truth_jet_phi);
    }

    std::cout << "Output file and tree successfully initialized." << std::endl;

    std::cout << "Beginning event loop..." << std::endl;
    int nSkippedEvents = 0;
    for (
        int ientry = 0;
        ientry < nentries;
        ++ientry
    )
    {
        if ( ientry % (nentries/10) == 0 ) 
        {
            std::cout << "Processing entry " << ientry
                      << " / " << nentries << std::endl;
        }

        EventTree->GetEntry(ientry);
        AntiKt_TowerInfo_Sub1->GetEntry(ientry); // just to sync the trees

        if ( event_id != jet_sub1_event_id ) 
        {
            std::cerr << "Warning: event_id mismatch between EventTree and AntiKt_TowerInfo_r0" << JETR << "_Sub1 for entry " << ientry << ". Skipping event." << std::endl;
            break;
        }

        // truth jets
        o_truth_jet_E.clear();
        o_truth_jet_pT.clear();
        o_truth_jet_eta.clear();
        o_truth_jet_phi.clear();
        float lead_truth_jet_pT = -1;
        if ( hasTruth )
        {
            AntiKt_Truth->GetEntry(ientry); // just to sync the trees
            if ( event_id != truth_event_id ) 
            {
                std::cerr << "Warning: event_id mismatch between EventTree and AntiKt_Truth_r0" << JETR << " for entry " << ientry << ". Skipping truth jets." << std::endl;
            }
            else
            {
            
                for ( size_t itjet = 0; 
                    itjet < truth_jet_pT->size(); 
                    ++itjet 
                )
                {
                    if ( truth_jet_pT->at(itjet) > lead_truth_jet_pT )
                    {
                        lead_truth_jet_pT = truth_jet_pT->at(itjet);
                    }
                    o_truth_jet_E.push_back( truth_jet_E->at(itjet) );
                    o_truth_jet_pT.push_back( truth_jet_pT->at(itjet) );
                    o_truth_jet_eta.push_back( truth_jet_eta->at(itjet) );
                    o_truth_jet_phi.push_back( truth_jet_phi->at(itjet) );
                } // end loop over truth jets
            }
        }
        // if ( pThat == 10 && hasTruth )
        // {
        //     if (  lead_truth_jet_pT < 13 ||  lead_truth_jet_pT > 21  )
        //     {
        //         continue; // skip events where leading truth jet is below threshold
        //         nSkippedEvents++;
        //     }
        // }
        // if ( pThat == 20 && hasTruth )
        // {
        //     if (  lead_truth_jet_pT < 16 ||  lead_truth_jet_pT > 33  )
        //     {
        //         continue; // skip events where leading truth jet is below threshold
        //         nSkippedEvents++;
        //     }
        // }
        // if ( pThat == 30 && hasTruth )
        // {
        //     if (  lead_truth_jet_pT < 33 ||  lead_truth_jet_pT > 51  )
        //     {
        //         continue; // skip events where leading truth jet is below threshold
        //         nSkippedEvents++;
        //     }
        // }
        

        sum_eT_cemc = 0;
        sum_eT_hcalin = 0;
        sum_eT_hcalout = 0;
        sum_eT_all = 0;
        memset( cemc_eT, 0, sizeof(cemc_eT) );
        memset( hcalin_eT, 0, sizeof(hcalin_eT) );
        memset( hcalout_eT, 0, sizeof(hcalout_eT) );
        for ( int ieta = 0; ieta < n_eta; ++ieta ) 
        {
            for ( int iphi = 0; iphi < n_phi; ++iphi ) 
            {
                // CEMC
                if ( cemc_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = correctCaloEta( cemc_eta[ieta][iphi], zvrtx, CEMC_RADII );
                    float eT = cemc_E[ieta][iphi] / cosh( eta_corr );
                    cemc_eT[ieta][iphi] = eT;
                    sum_eT_cemc += eT;
                }
                // HCALIN
                if ( hcalin_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = correctCaloEta( hcalin_eta[ieta][iphi], zvrtx, HCALIN_RADII );
                    float eT = hcalin_E[ieta][iphi] / cosh( eta_corr );
                    hcalin_eT[ieta][iphi] = eT;
                    sum_eT_hcalin += eT;
                }
                // HCALOUT
                if ( hcalout_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = correctCaloEta( hcalout_eta[ieta][iphi], zvrtx, HCALOUT_RADII );
                    float eT = hcalout_E[ieta][iphi] / cosh( eta_corr );
                    hcalout_eT[ieta][iphi] = eT;
                    sum_eT_hcalout += eT;   
                }
            } // end iphi
        } // end ieta
        sum_eT_all = sum_eT_cemc + sum_eT_hcalin + sum_eT_hcalout;

        // get jets for this event
        o_jet_E.clear();
        o_jet_pT.clear();
        o_jet_eta.clear();
        o_jet_phi.clear();
        o_jet_unsub_E.clear();
        o_jet_unsub_pT.clear();
        o_jet_comp_ieta.clear();
        o_jet_comp_iphi.clear();
        o_jet_comp_layer.clear();
        for ( size_t ijet = 0; 
            ijet < jet_sub1_pT->size(); 
            ++ijet 
        )
        {
            if ( jet_sub1_pT->at(ijet) < MINJETPT ){ continue; }

            o_jet_E.push_back( jet_sub1_E->at(ijet) );
            o_jet_pT.push_back( jet_sub1_pT->at(ijet) );
            o_jet_eta.push_back( jet_sub1_eta->at(ijet) );
            o_jet_phi.push_back( jet_sub1_phi->at(ijet) );
            o_jet_unsub_E.push_back( jet_sub1_unsub_E->at(ijet) );
            o_jet_unsub_pT.push_back( jet_sub1_unsub_pT->at(ijet) );

            std::vector<int> comp_ieta = jet_sub1_comp_ieta->at(ijet);
            std::vector<int> comp_iphi = jet_sub1_comp_iphi->at(ijet);
            std::vector<int> comp_layer = jet_sub1_comp_layer->at(ijet);
            o_jet_comp_ieta.push_back( comp_ieta );
            o_jet_comp_iphi.push_back( comp_iphi );
            o_jet_comp_layer.push_back( comp_layer );
        } // end loop over jets

        tout->Fill();
    } // end event loop

    std::cout << "Event loop complete. Number of skipped events due to leading truth jet pT cut: " << nSkippedEvents << std::endl;
    std::cout << "Event loop complete. Writing output file..." << std::endl;
    fout->cd();
    tout->Write();
    std::cout << "Output file written: " << output_file << std::endl;
    fout->Close();

    fin -> Close();

    std::cout << "Input file closed. Exiting skimData()." << std::endl;

    return 0;

}

int skimData(
    // const std::string & inlist = "/sphenix/user/tmengel/JSTG-TF-03/macros/jetv2_reweight/preprocess/lists/run2auau/run2auau-000.list",
    const std::string & inlist = "/sphenix/user/tmengel/JSTG-TF-03/macros/jetv2_reweight/preprocess/lists/run31_MB/run31_MB-000.list",
    const int pThat = 10,
    const int JETR = 3,
    const float MINJETPT = 3.0f
)
{

    bool isdata = false;
    // look for run2auau in the input list name to set isdata
    if ( inlist.find("run2auau") != std::string::npos )
    {
        isdata = true;
    }
    std::cout << "Starting skimData()" << std::endl;
    std::cout << "\tInput list: " << inlist << std::endl;
    std::cout << "\tpThat: " << pThat << std::endl;
    std::cout << "\tInput list: " << inlist << std::endl;   
    std::cout << "\tJet radius: " << JETR << std::endl;
    std::cout << "\tMinimum jet pT: " << MINJETPT << " GeV/c" << std::endl;
    if ( isdata )
    {
        std::cout << "\tData mode enabled." << std::endl;
    }
    else
    {
        std::cout << "\tMC mode enabled." << std::endl;
    }


    auto filelist = getFilelist( inlist );
    std::cout << "Number of files in input list: " << filelist.size() << std::endl;

    std::string outdir = "/sphenix/tg/tg01/jets/tmengel";
    if ( isdata )
    {
        outdir += "/run2auau/ana509_2024p022_v001/preisgrl/cleaned";
    }
    else
    {
        // outdir += "/mdc2/run31/scaled/jet20_skimmed";
        outdir += Form("/mdc2/run31/scaled/jet%d_skimmed", pThat);
    }

    
    for ( const auto & infile : filelist ) 
    {
        std::string outputfile = outdir;
       
        // get basename of infile
        size_t last_slash = infile.find_last_of("/");
        std::string basename = infile.substr( last_slash + 1 );
       
        if ( isdata )
        {
            int run_number = -1;
            // get run number from basename AnaTree_run2auau_ana509_2024p022_v001-00054128-00000.root 000<runnumber>-<segment 5 digits>.root
            sscanf( basename.c_str(), "AnaTree_run2auau_ana509_2024p022_v001-000%d-", &run_number );
            outputfile += Form("/%05d/", run_number );
        }
        else
        {
            outputfile += "/"; // already created
        }
        
        gSystem->Exec( Form("mkdir -p %s", outputfile.c_str()) );
        outputfile += basename;
        std::cout << "Processing file: " << infile << std::endl;
        std::cout << "Output file: " << outputfile << std::endl;
        
        skimFile( infile, outputfile, JETR, MINJETPT, pThat );
        // break; // for testing only process one file
    }

    std::cout << "All files processed. Exiting skimData()." << std::endl;

    return 0;

}


