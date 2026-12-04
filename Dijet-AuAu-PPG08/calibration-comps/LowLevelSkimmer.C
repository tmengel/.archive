#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

const float radius_EM = 93.5;
const float minz_EM = -130.23;
const float maxz_EM = 130.23;

const float radius_IH = 127.503;
const float minz_IH = -170.299;
const float maxz_IH = 170.299;

const float radius_OH = 225.87;
const float minz_OH = -301.683;
const float maxz_OH = 301.683;

float get_emcal_mineta_zcorrected( float zvertex ) {
    float z = minz_EM - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_EM);
    return eta_zcorrected;
}

float get_emcal_maxeta_zcorrected(float zvertex) {
    float z = maxz_EM - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_EM);
    return eta_zcorrected;
}

float get_ihcal_mineta_zcorrected(float zvertex) {
    float z = minz_IH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_IH);
    return eta_zcorrected;
}

float get_ihcal_maxeta_zcorrected(float zvertex) {
    float z = maxz_IH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_IH);
    return eta_zcorrected;
}

float get_ohcal_mineta_zcorrected(float zvertex) {
    float z = minz_OH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_OH);
    return eta_zcorrected;
}

float get_ohcal_maxeta_zcorrected(float zvertex) {
    float z = maxz_OH - zvertex;
    float eta_zcorrected = asinh(z / (float)radius_OH);
    return eta_zcorrected;
}

bool is_bad_jet_eta(float jet_eta, float zertex, float jet_radius) {

    float emcal_mineta = get_emcal_mineta_zcorrected(zertex);
    float emcal_maxeta = get_emcal_maxeta_zcorrected(zertex);
    float ihcal_mineta = get_ihcal_mineta_zcorrected(zertex);
    float ihcal_maxeta = get_ihcal_maxeta_zcorrected(zertex);
    float ohcal_mineta = get_ohcal_mineta_zcorrected(zertex);
    float ohcal_maxeta = get_ohcal_maxeta_zcorrected(zertex);
    float minlimit = emcal_mineta;
    if (ihcal_mineta > minlimit) { minlimit = ihcal_mineta; }
    if (ohcal_mineta > minlimit) { minlimit = ohcal_mineta; }
    float maxlimit = emcal_maxeta;
    if (ihcal_maxeta < maxlimit) { maxlimit = ihcal_maxeta; }
    if (ohcal_maxeta < maxlimit) { maxlimit = ohcal_maxeta; }
    minlimit += jet_radius;
    maxlimit -= jet_radius;
    return (jet_eta < minlimit || jet_eta > maxlimit);
}

const float MIN_PT_MAX =  5.0; // GeV

void LowLevelSkimmer( 
    const std::string &input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/data_skimmed_ana/DST_SKIMMED_new_newcdbtag_v007-00054915-00000.root",
    const std:: string &output_file = "output_skimmer.root"
) 
{
    

    // OPEN and init -------------------------------------------
        std::cout << "Skimmer: Starting with input file: " << input_file << std::endl;
        auto fin = TFile::Open(input_file.c_str(), "READ");
        if (!fin || !fin->IsOpen()) {
            std::cerr << "Error: Could not open input file: " << input_file << std::endl;
            exit(-1);
        }
        
    // OPEN and init done -------------------------------------------

    // TTree Init ------------------------------------------------

        auto EventTree = (TTree*)fin->Get("EventTree");
        auto UE = (TTree*)fin->Get("UE");
        auto AntiKt_TowerInfo_r03_Sub1 = (TTree*)fin->Get("AntiKt_TowerInfo_r03_Sub1");
        auto AntiKt_TowerInfo_r03 = (TTree*)fin->Get("AntiKt_TowerInfo_r03"); // unsubtracted jets
        auto RhoTree = (TTree*)fin->Get("RhoTree");
        auto RandomCone_r03 = (TTree*)fin->Get("RandomCone_r03");
        auto RandomCone_r03_Sub1 = (TTree*)fin->Get("RandomCone_r03_Sub1");
        auto AntiKt_TowerInfo_HIRecoSeedsRaw_r02 = (TTree*)fin->Get("AntiKt_TowerInfo_HIRecoSeedsRaw_r02");
        auto AntiKt_TowerInfo_HIRecoSeedsSub_r02 = (TTree*)fin->Get("AntiKt_TowerInfo_HIRecoSeedsSub_r02");

        if (   !EventTree 
            || !UE  
            || !AntiKt_TowerInfo_r03_Sub1 
            || !AntiKt_TowerInfo_r03
            || !RhoTree
            || !RandomCone_r03
            || !RandomCone_r03_Sub1
            || !AntiKt_TowerInfo_HIRecoSeedsRaw_r02
            || !AntiKt_TowerInfo_HIRecoSeedsSub_r02
        ) {
            std::cerr << "Error: Could not find one or more trees in the input file." << std::endl;
            exit(-1);
        }

        // EventTree branches
        float zvrtx;
        int centrality;
        int global_event_id = -1;
        EventTree->SetBranchAddress("event_id", &global_event_id);
        EventTree->SetBranchAddress("zvrtx", &zvrtx);
        EventTree->SetBranchAddress("centrality", &centrality);
        int nentries_EventTree = EventTree->GetEntries();
        std::cout << "Number of entries in EventTree: " << nentries_EventTree << std::endl;

        int  AntiKt_TowerInfo_r03_Sub1_entry, 
             AntiKt_TowerInfo_r03_entry, UE_entry, 
             RhoTree_entry, 
             RandomCone_r03_entry, 
             RandomCone_r03_Sub1_entry,
             AntiKt_TowerInfo_HIRecoSeedsRaw_r02_entry,
             AntiKt_TowerInfo_HIRecoSeedsSub_r02_entry;
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("event_id", &AntiKt_TowerInfo_r03_Sub1_entry);
        AntiKt_TowerInfo_r03->SetBranchAddress("event_id", &AntiKt_TowerInfo_r03_entry);
        UE->SetBranchAddress("event_id", &UE_entry);
        RhoTree->SetBranchAddress("event_id", &RhoTree_entry);
        RandomCone_r03->SetBranchAddress("event_id", &RandomCone_r03_entry);
        RandomCone_r03_Sub1->SetBranchAddress("event_id", &RandomCone_r03_Sub1_entry);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("event_id", &AntiKt_TowerInfo_HIRecoSeedsRaw_r02_entry);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("event_id", &AntiKt_TowerInfo_HIRecoSeedsSub_r02_entry);


        // AntiKt_TowerInfo_r03_Sub1 branches
        std::vector <float> * jet_pT_Sub1 = 0;
        std::vector <float> * jet_eta_Sub1 = 0;
        std::vector <float> * jet_phi_Sub1 = 0;
        std::vector <float> * jet_energy_Sub1 = 0;
        std::vector <float> * jet_energy_hcalin_Sub1 = 0;
        std::vector <float> * jet_energy_hcalout_Sub1 = 0;
        std::vector <float> * jet_energy_cemc_Sub1 = 0;
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_pT", &jet_pT_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_eta", &jet_eta_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_phi", &jet_phi_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_energy", &jet_energy_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_energy_hcalin", &jet_energy_hcalin_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_energy_hcalout", &jet_energy_hcalout_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_energy_cemc", &jet_energy_cemc_Sub1);
        int nentries_AntiKt_TowerInfo_r03_Sub1 = AntiKt_TowerInfo_r03_Sub1->GetEntries();
        std::cout << "Number of entries in AntiKt_TowerInfo_r03_Sub1: " << nentries_AntiKt_TowerInfo_r03_Sub1 << std::endl;

        // AntiKt_TowerInfo_r03 branches
        std::vector <float> * jet_pT = 0;
        std::vector <float> * jet_eta = 0;
        std::vector <float> * jet_phi = 0;
        std::vector <float> * jet_energy = 0;
        std::vector <float> * jet_energy_hcalin = 0;
        std::vector <float> * jet_energy_hcalout = 0;
        std::vector <float> * jet_energy_cemc = 0;
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_pT", &jet_pT);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_eta", &jet_eta);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_phi", &jet_phi);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_energy", &jet_energy);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_energy_hcalin", &jet_energy_hcalin);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_energy_hcalout", &jet_energy_hcalout);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_energy_cemc", &jet_energy_cemc);
        int nentries_AntiKt_TowerInfo_r03 = AntiKt_TowerInfo_r03->GetEntries();
        std::cout << "Number of entries in AntiKt_TowerInfo_r03: " << nentries_AntiKt_TowerInfo_r03 << std::endl;
        
        // UE branches
        std::vector <std::vector<float>> * tower_background_sub1 = 0;    
        std::vector <std::vector<float>> * tower_background_sub2 = 0; 
        UE->SetBranchAddress("tower_background_sub1", &tower_background_sub1); 
        UE->SetBranchAddress("tower_background_sub2", &tower_background_sub2);
        int nentries_UE = UE->GetEntries();
        std::cout << "Number of entries in UE: " << nentries_UE << std::endl;
        
        // RhoTree branches
        float rho_M_cemc, rho_M_hcalin, rho_M_hcalout;
        float rho_A_cemc, rho_A_hcalin, rho_A_hcalout;
        float rho_M, rho_M_sigma;
        float rho_A, rho_A_sigma;
        RhoTree->SetBranchAddress("TowerRho_MULT_CEMC", &rho_M_cemc);
        RhoTree->SetBranchAddress("TowerRho_MULT_HCALIN", &rho_M_hcalin);
        RhoTree->SetBranchAddress("TowerRho_MULT_HCALOUT", &rho_M_hcalout);
        RhoTree->SetBranchAddress("TowerRho_AREA_CEMC", &rho_A_cemc);
        RhoTree->SetBranchAddress("TowerRho_AREA_HCALIN", &rho_A_hcalin);
        RhoTree->SetBranchAddress("TowerRho_AREA_HCALOUT", &rho_A_hcalout);
        RhoTree->SetBranchAddress("TowerRho_MULT", &rho_M);
        RhoTree->SetBranchAddress("TowerRho_MULT_std", &rho_M_sigma);
        RhoTree->SetBranchAddress("TowerRho_AREA", &rho_A);
        RhoTree->SetBranchAddress("TowerRho_AREA_std", &rho_A_sigma);
        int nentries_RhoTree = RhoTree->GetEntries();
        std::cout << "Number of entries in RhoTree: " << nentries_RhoTree << std::endl;

        // RandomCone_r03 branches
        float rc_eta, rc_phi, rc_energy;
        float rc_energy_hcalin, rc_energy_hcalout, rc_energy_cemc;
        RandomCone_r03->SetBranchAddress("random_cone_energy", &rc_energy);
        RandomCone_r03->SetBranchAddress("random_cone_eta", &rc_eta);
        RandomCone_r03->SetBranchAddress("random_cone_phi", &rc_phi);
        RandomCone_r03->SetBranchAddress("random_cone_energy_hcalin", &rc_energy_hcalin);
        RandomCone_r03->SetBranchAddress("random_cone_energy_hcalout", &rc_energy_hcalout);
        RandomCone_r03->SetBranchAddress("random_cone_energy_cemc", &rc_energy_cemc);
        int nentries_RandomCone_r03 = RandomCone_r03->GetEntries();
        std::cout << "Number of entries in RandomCone_r03: " << nentries_RandomCone_r03 << std::endl;

        // RandomCone_r03_Sub1 branches
        float rc_eta_Sub1, rc_phi_Sub1, rc_energy_Sub1;
        float rc_energy_hcalin_Sub1, rc_energy_hcalout_Sub1, rc_energy_cemc_Sub1;
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy", &rc_energy_Sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_eta", &rc_eta_Sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_phi", &rc_phi_Sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy_hcalin", &rc_energy_hcalin_Sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy_hcalout", &rc_energy_hcalout_Sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy_cemc", &rc_energy_cemc_Sub1);
        int nentries_RandomCone_r03_Sub1 = RandomCone_r03_Sub1->GetEntries();
        std::cout << "Number of entries in RandomCone_r03_Sub1: " << nentries_RandomCone_r03_Sub1 << std::endl;

        // AntiKt_TowerInfo_HIRecoSeedsRaw_r02 branches
        int nseeds_raw = 0;
        std::vector <float> * seed_pT_raw = 0;
        std::vector <float> * seed_eta_raw = 0;
        std::vector <float> * seed_phi_raw = 0;
        std::vector <float> * seed_energy_raw = 0;
        std::vector <float> * seed_energy_hcalin_raw = 0;
        std::vector <float> * seed_energy_hcalout_raw = 0;
         std::vector <std::vector<float>> * seed_energy_cemc_raw = 0; // this is a fuckup each vector only has one float
        std::vector <std::vector<float>> * seed_tower_energy = 0;
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("num_seeds", &nseeds_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_pT", &seed_pT_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_eta", &seed_eta_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_phi", &seed_phi_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_energy", &seed_energy_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_energy_hcalin", &seed_energy_hcalin_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_energy_hcalout", &seed_energy_hcalout_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_energy_cemc", &seed_energy_cemc_raw);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("seed_tower_energy", &seed_tower_energy);
        int nentries_AntiKt_TowerInfo_HIRecoSeedsRaw_r02 = AntiKt_TowerInfo_HIRecoSeedsRaw_r02->GetEntries();
        std::cout << "Number of entries in AntiKt_TowerInfo_HIRecoSeedsRaw_r02: " << nentries_AntiKt_TowerInfo_HIRecoSeedsRaw_r02 << std::endl;

        // AntiKt_TowerInfo_HIRecoSeedsSub_r02 branches
        int nseeds_sub = 0;
        std::vector <float> * seed_pT_sub = 0;
        std::vector <float> * seed_eta_sub = 0;
        std::vector <float> * seed_phi_sub = 0;
        std::vector <float> * seed_energy_sub = 0;
        std::vector <float> * seed_energy_hcalin_sub = 0;
        std::vector <float> * seed_energy_hcalout_sub = 0;
        std::vector <std::vector<float>> * seed_energy_cemc_sub = 0; // this is a fuckup each vector only has one float
        std::vector <std::vector<float>> * seed_tower_energy_sub = 0;
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("num_seeds", &nseeds_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_pT", &seed_pT_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_eta", &seed_eta_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_phi", &seed_phi_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_energy", &seed_energy_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_energy_hcalin", &seed_energy_hcalin_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_energy_hcalout", &seed_energy_hcalout_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_energy_cemc", &seed_energy_cemc_sub);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("seed_tower_energy", &seed_tower_energy_sub);
        int nentries_AntiKt_TowerInfo_HIRecoSeedsSub_r02 = AntiKt_TowerInfo_HIRecoSeedsSub_r02->GetEntries();
        std::cout << "Number of entries in AntiKt_TowerInfo_HIRecoSeedsSub_r02: " << nentries_AntiKt_TowerInfo_HIRecoSeedsSub_r02 << std::endl; 

        


    // TTree Init done ------------------------------------------------

    std::cout << "Skimmer: Processing input file..." << std::endl;

    // Output and init -------------------------------------------
        auto fout = TFile::Open(output_file.c_str(), "RECREATE");

        int n_accepted_events = 0;
        int run_number = 0;

        auto tout_run = new TTree("run", "run");
        tout_run->Branch("n_accepted_events", &n_accepted_events, "n_accepted_events/I");
        tout_run->Branch("run_number", &run_number, "run_number/I");


        auto tout = new TTree("T", "T");
        tout->Branch("event_id", &global_event_id, "event_id/I");
        tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
        tout->Branch("centrality", &centrality, "centrality/I");

        float lead_jet_pT = -1;
        float lead_jet_energy = -1;
        int lead_jet_index = -1;
        tout->Branch("lead_jet_pT", &lead_jet_pT, "lead_jet_pT/F");
        tout->Branch("lead_jet_energy", &lead_jet_energy, "lead_jet_energy/F");
        tout->Branch("lead_jet_index", &lead_jet_index, "lead_jet_index/I");

        int n_accepted_jets_Sub1 = 0;
        std::vector< float > accepted_jet_pT_Sub1{};
        std::vector< float > accepted_jet_eta_Sub1{};
        std::vector< float > accepted_jet_phi_Sub1{};
        std::vector< float > accepted_jet_energy_Sub1{};
        std::vector< float > accepted_jet_energy_hcalin_Sub1{};
        std::vector< float > accepted_jet_energy_hcalout_Sub1{};
        std::vector< float > accepted_jet_energy_cemc_Sub1{};
        std::vector< int >   accepted_matched_raw_index{};
        std::vector< float > accepted_jet_subbed_pT{};
        tout->Branch("n_jets_Sub1", &n_accepted_jets_Sub1, "n_jets_Sub1/I");
        tout->Branch("jet_pT_Sub1", &accepted_jet_pT_Sub1);
        tout->Branch("jet_eta_Sub1", &accepted_jet_eta_Sub1);
        tout->Branch("jet_phi_Sub1", &accepted_jet_phi_Sub1);
        tout->Branch("jet_energy_Sub1", &accepted_jet_energy_Sub1);
        tout->Branch("jet_energy_hcalin_Sub1", &accepted_jet_energy_hcalin_Sub1);
        tout->Branch("jet_energy_hcalout_Sub1", &accepted_jet_energy_hcalout_Sub1);
        tout->Branch("jet_energy_cemc_Sub1", &accepted_jet_energy_cemc_Sub1);
        tout->Branch("matched_raw_index", &accepted_matched_raw_index);
        tout->Branch("jet_subbed_pT", &accepted_jet_subbed_pT);

        int n_negative_jets_Sub1 = 0;
        std::vector< float > accepted_negative_jet_pT_Sub1{};
        std::vector< float > accepted_negative_jet_eta_Sub1{};
        std::vector< float > accepted_negative_jet_phi_Sub1{};
        std::vector< float > accepted_negative_jet_energy_Sub1{};
        std::vector< float > accepted_negative_jet_energy_hcalin_Sub1{};
        std::vector< float > accepted_negative_jet_energy_hcalout_Sub1{};
        std::vector< float > accepted_negative_jet_energy_cemc_Sub1{};
        tout->Branch("n_negative_jets_Sub1", &n_negative_jets_Sub1, "n_negative_jets_Sub1/I");
        tout->Branch("negative_jet_pT_Sub1", &accepted_negative_jet_pT_Sub1);
        tout->Branch("negative_jet_eta_Sub1", &accepted_negative_jet_eta_Sub1);
        tout->Branch("negative_jet_phi_Sub1", &accepted_negative_jet_phi_Sub1);
        tout->Branch("negative_jet_energy_Sub1", &accepted_negative_jet_energy_Sub1);
        tout->Branch("negative_jet_energy_hcalin_Sub1", &accepted_negative_jet_energy_hcalin_Sub1);
        tout->Branch("negative_jet_energy_hcalout_Sub1", &accepted_negative_jet_energy_hcalout_Sub1);
        tout->Branch("negative_jet_energy_cemc_Sub1", &accepted_negative_jet_energy_cemc_Sub1);


        int n_accepted_jets = 0;
        std::vector< float > accepted_jet_pT{};
        std::vector< float > accepted_jet_eta{};
        std::vector< float > accepted_jet_phi{};
        std::vector< float > accepted_jet_energy{};
        std::vector< float > accepted_jet_energy_hcalin{};
        std::vector< float > accepted_jet_energy_hcalout{};
        std::vector< float > accepted_jet_energy_cemc{};
        tout->Branch("n_jets", &n_accepted_jets, "n_jets/I");
        tout->Branch("jet_pT", &accepted_jet_pT);
        tout->Branch("jet_eta", &accepted_jet_eta);
        tout->Branch("jet_phi", &accepted_jet_phi);
        tout->Branch("jet_energy", &accepted_jet_energy);
        tout->Branch("jet_energy_hcalin", &accepted_jet_energy_hcalin);
        tout->Branch("jet_energy_hcalout", &accepted_jet_energy_hcalout);
        tout->Branch("jet_energy_cemc", &accepted_jet_energy_cemc);


        std::vector< float > tower_background_sub1_cemc{};
        std::vector< float > tower_background_sub1_hcalin{};
        std::vector< float > tower_background_sub1_hcalout{};
        std::vector< float > tower_background_sub2_cemc{};
        std::vector< float > tower_background_sub2_hcalin{};
        std::vector< float > tower_background_sub2_hcalout{};
        tout->Branch("ue_sub1_cemc", &tower_background_sub1_cemc);
        tout->Branch("ue_sub1_hcalin", &tower_background_sub1_hcalin);
        tout->Branch("ue_sub1_hcalout", &tower_background_sub1_hcalout);
        tout->Branch("ue_sub2_cemc", &tower_background_sub2_cemc);
        tout->Branch("ue_sub2_hcalin", &tower_background_sub2_hcalin);
        tout->Branch("ue_sub2_hcalout", &tower_background_sub2_hcalout);

        // save all rho values for cross-checks
        tout->Branch("rho_M_cemc", &rho_M_cemc, "rho_M_cemc/F");
        tout->Branch("rho_M_hcalin", &rho_M_hcalin, "rho_M_hcalin/F");
        tout->Branch("rho_M_hcalout", &rho_M_hcalout, "rho_M_hcalout/F");
        tout->Branch("rho_A_cemc", &rho_A_cemc, "rho_A_cemc/F");    
        tout->Branch("rho_A_hcalin", &rho_A_hcalin, "rho_A_hcalin/F");
        tout->Branch("rho_A_hcalout", &rho_A_hcalout, "rho_A_hcalout/F");
        tout->Branch("rho_M", &rho_M, "rho_M/F");
        tout->Branch("rho_M_sigma", &rho_M_sigma, "rho_M_sigma/F");
        tout->Branch("rho_A", &rho_A, "rho_A/F");
        tout->Branch("rho_A_sigma", &rho_A_sigma, "rho_A_sigma/F");

        // save rc 
        tout->Branch("rc_energy", &rc_energy, "rc_energy/F");
        tout->Branch("rc_eta", &rc_eta, "rc_eta/F");
        tout->Branch("rc_phi", &rc_phi, "rc_phi/F");
        tout->Branch("rc_energy_hcalin", &rc_energy_hcalin, "rc_energy_hcalin/F");
        tout->Branch("rc_energy_hcalout", &rc_energy_hcalout, "rc_energy_hcalout/F");
        tout->Branch("rc_energy_cemc", &rc_energy_cemc, "rc_energy_cemc/F");
        tout->Branch("rc_energy_Sub1", &rc_energy_Sub1, "rc_energy_Sub1/F");
        tout->Branch("rc_eta_Sub1", &rc_eta_Sub1, "rc_eta_Sub1/F");
        tout->Branch("rc_phi_Sub1", &rc_phi_Sub1, "rc_phi_Sub1/F");
        tout->Branch("rc_energy_hcalin_Sub1", &rc_energy_hcalin_Sub1, "rc_energy_hcalin_Sub1/F");
        tout->Branch("rc_energy_hcalout_Sub1", &rc_energy_hcalout_Sub1, "rc_energy_hcalout_Sub1/F");
        tout->Branch("rc_energy_cemc_Sub1", &rc_energy_cemc_Sub1, "rc_energy_cemc_Sub1/F");
        
        int nseeds_accepted_raw = 0;
        int nseeds_accepted_sub = 0;
        std::vector <float> accepted_seed_pT_raw{};
        std::vector <float> accepted_seed_eta_raw{};
        std::vector <float> accepted_seed_phi_raw{};
        std::vector <float> accepted_seed_energy_raw{};
        std::vector <float> accepted_seed_pT_sub{};
        std::vector <float> accepted_seed_eta_sub{};
        std::vector <float> accepted_seed_phi_sub{};
        std::vector <float> accepted_seed_energy_sub{};
        tout->Branch("n_seeds_raw", &nseeds_accepted_raw, "n_seeds_raw/I");
        tout->Branch("seed_pT_raw", &accepted_seed_pT_raw);
        tout->Branch("seed_eta_raw", &accepted_seed_eta_raw);
        tout->Branch("seed_phi_raw", &accepted_seed_phi_raw);
        tout->Branch("seed_energy_raw", &accepted_seed_energy_raw);
        tout->Branch("n_seeds_sub", &nseeds_accepted_sub, "n_seeds_sub/I");
        tout->Branch("seed_pT_sub", &accepted_seed_pT_sub);
        tout->Branch("seed_eta_sub", &accepted_seed_eta_sub);
        tout->Branch("seed_phi_sub", &accepted_seed_phi_sub);
        tout->Branch("seed_energy_sub", &accepted_seed_energy_sub); 

        float avg_seed_energy_cemc_raw = 0;
        float avg_seed_energy_hcalin_raw = 0;
        float avg_seed_energy_hcalout_raw = 0;
        float avg_seed_energy_cemc_sub = 0;
        float avg_seed_energy_hcalin_sub = 0;
        float avg_seed_energy_hcalout_sub = 0;
        tout->Branch("avg_seed_energy_cemc_raw", &avg_seed_energy_cemc_raw, "avg_seed_energy_cemc_raw/F");
        tout->Branch("avg_seed_energy_hcalin_raw", &avg_seed_energy_hcalin_raw, "avg_seed_energy_hcalin_raw/F");
        tout->Branch("avg_seed_energy_hcalout_raw", &avg_seed_energy_hcalout_raw, "avg_seed_energy_hcalout_raw/F");
        tout->Branch("avg_seed_energy_cemc_sub", &avg_seed_energy_cemc_sub, "avg_seed_energy_cemc_sub/F");
        tout->Branch("avg_seed_energy_hcalin_sub", &avg_seed_energy_hcalin_sub, "avg_seed_energy_hcalin_sub/F");
        tout->Branch("avg_seed_energy_hcalout_sub", &avg_seed_energy_hcalout_sub, "avg_seed_energy_hcalout_sub/F");

        std::vector <float> raw_tower_energies{};
        std::vector <float> sub_tower_energies{};
        tout->Branch("raw_tower_energies", &raw_tower_energies);
        tout->Branch("sub_tower_energies", &sub_tower_energies);

        
    // Output and init done -------------------------------------------

    // TTree processing -------------------------------------
    std::cout << "Starting event loop..." << std::endl;
    int nAcceptedEvents = 0;
    for (int i = 0; i < nentries_EventTree; ++i) 
    {

        if (i % 10000 == 0) 
        {
            std::cout << "Processing entry " << i << " of " << nentries_EventTree << std::endl;
        }

        EventTree->GetEntry(i);
        AntiKt_TowerInfo_r03_Sub1->GetEntry(i);
        AntiKt_TowerInfo_r03->GetEntry(i);
        UE->GetEntry(i);
        RhoTree->GetEntry(i);
        RandomCone_r03->GetEntry(i);
        RandomCone_r03_Sub1->GetEntry(i);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->GetEntry(i);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->GetEntry(i);

        if (UE_entry != global_event_id) 
        {
            std::cerr << "Error: UE_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (AntiKt_TowerInfo_r03_entry != global_event_id) 
        {
            std::cerr << "Error: AntiKt_TowerInfo_r03_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (AntiKt_TowerInfo_r03_Sub1_entry != global_event_id) 
        {
            std::cerr << "Error: AntiKt_TowerInfo_r03_Sub1_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (RhoTree_entry != global_event_id) 
        {
            std::cerr << "Error: RhoTree_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (RandomCone_r03_entry != global_event_id) 
        {
            std::cerr << "Error: RandomCone_r03_entry does not match global_event_id at entry " << i << std::endl;
            continue;   
        }
        if (RandomCone_r03_Sub1_entry != global_event_id) 
        {
            std::cerr << "Error: RandomCone_r03_Sub1_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }     
        if (AntiKt_TowerInfo_HIRecoSeedsRaw_r02_entry != global_event_id) 
        {
            std::cerr << "Error: AntiKt_TowerInfo_HIRecoSeedsRaw_r02_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (AntiKt_TowerInfo_HIRecoSeedsSub_r02_entry != global_event_id) 
        {
            std::cerr << "Error: AntiKt_TowerInfo_HIRecoSeedsSub_r02_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }

        // Clear output vectors
        accepted_jet_pT_Sub1.clear();
        accepted_jet_eta_Sub1.clear();
        accepted_jet_phi_Sub1.clear();
        accepted_jet_energy_Sub1.clear();
        accepted_jet_energy_hcalin_Sub1.clear();
        accepted_jet_energy_hcalout_Sub1.clear();
        accepted_jet_energy_cemc_Sub1.clear();
        accepted_matched_raw_index.clear();
        accepted_jet_subbed_pT.clear();
        n_accepted_jets_Sub1 = 0;
        accepted_jet_pT.clear();
        accepted_jet_eta.clear();
        accepted_jet_phi.clear();
        accepted_jet_energy.clear();
        accepted_jet_energy_hcalin.clear();
        accepted_jet_energy_hcalout.clear();
        accepted_jet_energy_cemc.clear();
        n_accepted_jets = 0;
        tower_background_sub1_cemc.clear();
        tower_background_sub1_hcalin.clear();
        tower_background_sub1_hcalout.clear();
        tower_background_sub2_cemc.clear();
        tower_background_sub2_hcalin.clear();
        tower_background_sub2_hcalout.clear();
        nseeds_accepted_raw = 0;
        accepted_seed_pT_raw.clear();
        accepted_seed_eta_raw.clear();
        accepted_seed_phi_raw.clear();
        accepted_seed_energy_raw.clear();
        nseeds_accepted_sub = 0;
        accepted_seed_pT_sub.clear();
        accepted_seed_eta_sub.clear();
        accepted_seed_phi_sub.clear();
        accepted_seed_energy_sub.clear();
        avg_seed_energy_cemc_raw = 0;
        avg_seed_energy_hcalin_raw = 0;
        avg_seed_energy_hcalout_raw = 0;
        avg_seed_energy_cemc_sub = 0;
        avg_seed_energy_hcalin_sub = 0;
        avg_seed_energy_hcalout_sub = 0;
        raw_tower_energies.clear();
        sub_tower_energies.clear();
        lead_jet_pT = -1;
        lead_jet_energy = -1;
        lead_jet_index = -1;
        n_negative_jets_Sub1 = 0;
        accepted_negative_jet_pT_Sub1.clear();
        accepted_negative_jet_eta_Sub1.clear();
        accepted_negative_jet_phi_Sub1.clear();
        accepted_negative_jet_energy_Sub1.clear();
        accepted_negative_jet_energy_hcalin_Sub1.clear();
        accepted_negative_jet_energy_hcalout_Sub1.clear();
        accepted_negative_jet_energy_cemc_Sub1.clear();

        
        // fill easy ones
        tower_background_sub1_cemc = tower_background_sub1->at(0);
        tower_background_sub1_hcalin = tower_background_sub1->at(1);
        tower_background_sub1_hcalout = tower_background_sub1->at(2);
        tower_background_sub2_cemc = tower_background_sub2->at(0);
        tower_background_sub2_hcalin = tower_background_sub2->at(1);
        tower_background_sub2_hcalout = tower_background_sub2->at(2);



        // seeds raw
        int ncemc = 0, nhcalin = 0, nhcalout = 0;
        for (int iseed = 0; iseed < seed_pT_raw->size(); ++iseed)
        {
            accepted_seed_pT_raw.push_back( seed_pT_raw->at(iseed) );
            accepted_seed_eta_raw.push_back( seed_eta_raw->at(iseed) );
            accepted_seed_phi_raw.push_back( seed_phi_raw->at(iseed) );
            accepted_seed_energy_raw.push_back( seed_energy_raw->at(iseed) );
            if ( seed_energy_cemc_raw->at(iseed).size() > 0 ) 
            {
                avg_seed_energy_cemc_raw += seed_energy_cemc_raw->at(iseed).at(0);
                ncemc++;
            }
            avg_seed_energy_hcalin_raw += seed_energy_hcalin_raw->at(iseed);
            nhcalin++;
            avg_seed_energy_hcalout_raw += seed_energy_hcalout_raw->at(iseed);
            nhcalout++;
            nseeds_accepted_raw++;
            for (unsigned int itower = 0; itower < seed_tower_energy->at(iseed).size(); ++itower) 
            {
                raw_tower_energies.push_back( seed_tower_energy->at(iseed).at(itower) );
            }
        }
        if ( nseeds_accepted_raw > 0 ) 
        {
            if ( ncemc > 0 ) 
            {
                avg_seed_energy_cemc_raw /= ncemc;
            }
            if ( nhcalin > 0 ) 
            {
                avg_seed_energy_hcalin_raw /= nhcalin;  
            }
            if ( nhcalout > 0 ) 
            {
                avg_seed_energy_hcalout_raw /= nhcalout;
            }
        }

        // seeds sub
        ncemc = 0; nhcalin = 0; nhcalout = 0;
        for (int iseed = 0; iseed < seed_pT_sub->size(); ++iseed)
        {
            accepted_seed_pT_sub.push_back( seed_pT_sub->at(iseed) );
            accepted_seed_eta_sub.push_back( seed_eta_sub->at(iseed) );
            accepted_seed_phi_sub.push_back( seed_phi_sub->at(iseed) );
            accepted_seed_energy_sub.push_back( seed_energy_sub->at(iseed) );
            if ( seed_energy_cemc_sub->at(iseed).size() > 0 ) 
            {
                avg_seed_energy_cemc_sub += seed_energy_cemc_sub->at(iseed).at(0);
                ncemc++;
            }
            avg_seed_energy_hcalin_sub += seed_energy_hcalin_sub->at(iseed);
            nhcalin++;
            avg_seed_energy_hcalout_sub += seed_energy_hcalout_sub->at(iseed);
            nhcalout++;
            nseeds_accepted_sub++;
            for (unsigned int itower = 0; itower < seed_tower_energy_sub->at(iseed).size(); ++itower) 
            {
                sub_tower_energies.push_back( seed_tower_energy_sub->at(iseed).at(itower) );
            }
        }
        if ( nseeds_accepted_sub > 0 ) 
        {
            if ( ncemc > 0 ) 
            {
                avg_seed_energy_cemc_sub /= ncemc;
            }
            if ( nhcalin > 0 ) 
            {
                avg_seed_energy_hcalin_sub /= nhcalin;  
            }
            if ( nhcalout > 0 ) 
            {
                avg_seed_energy_hcalout_sub /= nhcalout;
            }
        }

        // now jets
        for (unsigned int ijet = 0; ijet < jet_pT_Sub1->size(); ++ijet) 
        {
            if ( jet_pT_Sub1->at(ijet) < MIN_PT_MAX ) 
            { // Skip jets below the pT cut
                continue;
            }
            if ( jet_energy_Sub1->at(ijet) < 0.0 ) 
            { 
                n_negative_jets_Sub1++;
                accepted_negative_jet_pT_Sub1.push_back( jet_pT_Sub1->at(ijet) );
                accepted_negative_jet_eta_Sub1.push_back( jet_eta_Sub1->at(ijet) );
                accepted_negative_jet_phi_Sub1.push_back( jet_phi_Sub1->at(ijet) );
                accepted_negative_jet_energy_Sub1.push_back( jet_energy_Sub1->at(ijet) );
                accepted_negative_jet_energy_hcalin_Sub1.push_back( jet_energy_hcalin_Sub1->at(ijet) );
                accepted_negative_jet_energy_hcalout_Sub1.push_back( jet_energy_hcalout_Sub1->at(ijet) );
                accepted_negative_jet_energy_cemc_Sub1.push_back( jet_energy_cemc_Sub1->at(ijet) );
                
                // Skip jets with negative energy
                // continue;
            }
        
            // if ( is_bad_jet_eta( jet_eta_Sub1->at(ijet), zvrtx, 0.3 ) ) 
            // {  // Apply eta cut
            //     continue; 
            // } 
            // Jet passes all cuts, add to accepted jets
            accepted_jet_pT_Sub1.push_back( jet_pT_Sub1->at(ijet) );
            accepted_jet_eta_Sub1.push_back( jet_eta_Sub1->at(ijet) );
            accepted_jet_phi_Sub1.push_back( jet_phi_Sub1->at(ijet) );
            accepted_jet_energy_Sub1.push_back( jet_energy_Sub1->at(ijet) );
            accepted_jet_energy_hcalin_Sub1.push_back( jet_energy_hcalin_Sub1->at(ijet) );
            accepted_jet_energy_hcalout_Sub1.push_back( jet_energy_hcalout_Sub1->at(ijet) );
            accepted_jet_energy_cemc_Sub1.push_back( jet_energy_cemc_Sub1->at(ijet) );
            // Find matched raw jet index
            int matched_index = -1;
            float min_deltaR = 0.75*0.3;
            float this_dR = 100;
            for (unsigned int jjet = 0; jjet < jet_pT->size(); ++jjet) 
            {
                float delta_eta = jet_eta_Sub1->at(ijet) - jet_eta->at(jjet);
                float delta_phi = jet_phi_Sub1->at(ijet) - jet_phi->at(jjet);
                if ( delta_phi > TMath::Pi() ) 
                { 
                    delta_phi -= 2 * TMath::Pi(); 
                }
                if ( delta_phi < -TMath::Pi() ) 
                { 
                    delta_phi += 2 * TMath::Pi(); 
                }
                float deltaR = std::sqrt(delta_eta * delta_eta + delta_phi * delta_phi);
                if ( deltaR < min_deltaR ) 
                {
                    min_deltaR = deltaR;
                    this_dR = deltaR;
                    matched_index = jjet;
                }
            }
            accepted_matched_raw_index.push_back( matched_index );
            if ( matched_index >= 0 ) 
            {
                float subbed_pT = jet_pT_Sub1->at(ijet);
                float raw_pT = jet_pT->at(matched_index);
                float delta_UE = raw_pT - subbed_pT;
                accepted_jet_subbed_pT.push_back( delta_UE );
            } 
            else 
            {
                accepted_jet_subbed_pT.push_back( -1.0 ); // No matched raw jet
            }

            if ( jet_pT_Sub1->at(ijet) > lead_jet_pT ) 
            {
                lead_jet_pT = jet_pT_Sub1->at(ijet);
                lead_jet_energy = jet_energy_Sub1->at(ijet);
                lead_jet_index = ijet;
            }

            n_accepted_jets_Sub1++;
        }
        for (unsigned int ijet = 0; ijet < jet_pT->size(); ++ijet) 
        {
            if ( jet_energy->at(ijet) < 0.0 ) 
            { // Skip jets with negative energy
                continue;
            }
            if ( jet_pT->at(ijet) < MIN_PT_MAX ) 
            { // Skip jets below the pT cut
                continue;
            }
            // if ( is_bad_jet_eta( jet_eta->at(ijet), zvrtx, 0.3 ) ) 
            // {  // Apply eta cut
            //     continue; 
            // } 
            // Jet passes all cuts, add to accepted jets
            accepted_jet_pT.push_back( jet_pT->at(ijet) );
            accepted_jet_eta.push_back( jet_eta->at(ijet) );
            accepted_jet_phi.push_back( jet_phi->at(ijet) );
            accepted_jet_energy.push_back( jet_energy->at(ijet) );
            accepted_jet_energy_hcalin.push_back( jet_energy_hcalin->at(ijet) );
            accepted_jet_energy_hcalout.push_back( jet_energy_hcalout->at(ijet) );
            accepted_jet_energy_cemc.push_back( jet_energy_cemc->at(ijet) );
            n_accepted_jets++;
        }


        nAcceptedEvents++;
        tout->Fill();
        

    } // End of event loop

    n_accepted_events = nAcceptedEvents;
    // get run number from filename
    std::string filename = input_file;
    size_t pos1 = filename.find("-000");
    size_t pos2 = filename.find(".root");
    if ( pos1 != std::string::npos && pos2 != std::string::npos && pos2 > pos1 ) 
    {
        std::string run_str = filename.substr(pos1 + 1, pos2 - pos1 - pos1);
        try 
        {
            run_number = std::stoi(run_str);
        }
        catch (const std::invalid_argument& e) 
        {
            std::cerr << "Error: Unable to convert run number substring to integer: " << run_str << std::endl;
            run_number = 0;
        }
    }
    else 
    {
        std::cerr << "Warning: Unable to extract run number from filename: " << filename << std::endl;
        run_number = 0;
    }
    tout_run->Fill();

    std::cout << "Finished processing " << nentries_EventTree << " entries." << std::endl;
    std::cout << "Accepted " << nAcceptedEvents << " events." << std::endl;

    // END of TTree processing -------------------------------------
        fout->cd();
        tout_run->Write();
        tout->Write();
        fout->Close();


    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------

}
