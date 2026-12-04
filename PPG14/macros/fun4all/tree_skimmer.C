#ifndef _TREE_SKIMMER_C_
#define _TREE_SKIMMER_C_

#include <AnaUtils.h>
#include <cppBash.h>
#include <jetbase/Jetv2.h>

R__LOAD_LIBRARY( libmyana.so )
R__LOAD_LIBRARY( libjetbase.so )

int tree_skimmer( 
    const std::string & input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr03/54264/anatree__CALOFITTING_run2auau_ana509_2024p022_v001-00054264-00000.root",
    const std::string & output_file = "test.root",
    const int JET_R_IDX = 3,
    const float MIN_JET_PT = 5.0f,
    const float MAX_ABS_ZVRTX = 100.0f
)
{
    std::cout << "Starting tree_skimmer()" << std::endl;
    std::cout << "\tInput file: " << input_file << std::endl;   
    std::cout << "\tOutput file: " << output_file << std::endl;
    std::cout << "\tJet radius: 0." << JET_R_IDX << std::endl;

    const float jet_R = 0.1f * JET_R_IDX;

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
    if ( !EventTree ) 
    {
        std::cerr << "Error: Could not find EventTree in file: " << input_file << std::endl;
        return -1;
    }
    EventTree->SetBranchStatus("*", false); // disable all branches
 
    auto AntiKt_TowerInfo_Sub1 = (TTree*)fin->Get( Form("AntiKt_TowerInfo_r0%d_Sub1", JET_R_IDX) );
    if ( !AntiKt_TowerInfo_Sub1 ) 
    {
        std::cerr << "Error: Could not find " << Form("AntiKt_TowerInfo_r0%d_Sub1", JET_R_IDX) << " in file: " << input_file << std::endl;
        return -1;
    }
    AntiKt_TowerInfo_Sub1->SetBranchStatus("*", false); // disable all branches

    auto AntiKt_TowerInfo = (TTree*)fin->Get( Form("AntiKt_TowerInfo_r0%d", JET_R_IDX) );
    if ( !AntiKt_TowerInfo ) 
    {
        std::cerr << "Error: Could not find " << Form("AntiKt_TowerInfo_r0%d", JET_R_IDX) << " in file: " << input_file << std::endl;
        return -1;
    }
    AntiKt_TowerInfo->SetBranchStatus("*", false); // disable all branches

    auto AntiKt_TowerInfo_HIRecoSeedsSub_r02 = (TTree*)fin->Get( "AntiKt_TowerInfo_HIRecoSeedsSub_r02" );
    if ( !AntiKt_TowerInfo_HIRecoSeedsSub_r02 ) 
    {
        std::cerr << "Error: Could not find AntiKt_TowerInfo_HIRecoSeedsSub_r02 in file: " << input_file << std::endl;
        return -1;
    }
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchStatus("*", false); // disable all branches


    // event info
    int event_id = -1;
    float zvrtx;
    int cent;
    EventTree -> SetBranchStatus( "event_id", true );
    EventTree -> SetBranchAddress( "event_id", &event_id );
    EventTree -> SetBranchStatus( "zvrtx", true );
    EventTree -> SetBranchAddress( "zvrtx", &zvrtx );
    EventTree -> SetBranchStatus( "cent", true );
    EventTree -> SetBranchAddress( "cent", &cent );
    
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

    float rhoM_cemc, rhoM_hcalin, rhoM_hcalout, rhoM, rhoM_cemc_std, rhoM_hcalin_std, rhoM_hcalout_std;
    float rhoA_cemc, rhoA_hcalin, rhoA_hcalout, rhoA;
    EventTree -> SetBranchStatus( "TowerRho_MULT_CEMC", true );
    EventTree -> SetBranchStatus( "TowerRho_MULT_HCALIN", true );
    EventTree -> SetBranchStatus( "TowerRho_MULT_HCALOUT", true );
    EventTree -> SetBranchStatus( "TowerRho_MULT", true );
    EventTree -> SetBranchStatus( "TowerRho_MULT_CEMC_std", true );
    EventTree -> SetBranchStatus( "TowerRho_MULT_HCALIN_std", true );
    EventTree -> SetBranchStatus( "TowerRho_MULT_HCALOUT_std", true );
    
    EventTree -> SetBranchStatus( "TowerRho_AREA_CEMC", true );
    EventTree -> SetBranchStatus( "TowerRho_AREA_HCALIN", true );
    EventTree -> SetBranchStatus( "TowerRho_AREA_HCALOUT", true );
    EventTree -> SetBranchStatus( "TowerRho_AREA", true );
    EventTree -> SetBranchAddress( "TowerRho_MULT_CEMC", &rhoM_cemc );
    EventTree -> SetBranchAddress( "TowerRho_MULT_HCALIN", &rhoM_hcalin );
    EventTree -> SetBranchAddress( "TowerRho_MULT_HCALOUT", &rhoM_hcalout );
    EventTree -> SetBranchAddress( "TowerRho_MULT", &rhoM );
    EventTree -> SetBranchAddress( "TowerRho_MULT_CEMC_std", &rhoM_cemc_std );
    EventTree -> SetBranchAddress( "TowerRho_MULT_HCALIN_std", &rhoM_hcalin_std );
    EventTree -> SetBranchAddress( "TowerRho_MULT_HCALOUT_std", &rhoM_hcalout_std );
    
    EventTree -> SetBranchAddress( "TowerRho_AREA_CEMC", &rhoA_cemc );
    EventTree -> SetBranchAddress( "TowerRho_AREA_HCALIN", &rhoA_hcalin );
    EventTree -> SetBranchAddress( "TowerRho_AREA_HCALOUT", &rhoA_hcalout );
    EventTree -> SetBranchAddress( "TowerRho_AREA", &rhoA );
    
    float sub1_towerbkgd_cemc[n_eta], sub1_towerbkgd_hcalin[n_eta], sub1_towerbkgd_hcalout[n_eta];
    float sub2_towerbkgd_cemc[n_eta], sub2_towerbkgd_hcalin[n_eta], sub2_towerbkgd_hcalout[n_eta];
    EventTree -> SetBranchStatus( "sub1_towerbkgd_cemc", true );
    EventTree -> SetBranchStatus( "sub1_towerbkgd_hcalin", true );
    EventTree -> SetBranchStatus( "sub1_towerbkgd_hcalout", true );
    EventTree -> SetBranchStatus( "sub2_towerbkgd_cemc", true );
    EventTree -> SetBranchStatus( "sub2_towerbkgd_hcalin", true );
    EventTree -> SetBranchStatus( "sub2_towerbkgd_hcalout", true );
    EventTree -> SetBranchAddress( "sub1_towerbkgd_cemc", sub1_towerbkgd_cemc );
    EventTree -> SetBranchAddress( "sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin );
    EventTree -> SetBranchAddress( "sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout );
    EventTree -> SetBranchAddress( "sub2_towerbkgd_cemc", sub2_towerbkgd_cemc );
    EventTree -> SetBranchAddress( "sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin );
    EventTree -> SetBranchAddress( "sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout );

    std::vector<float>  * raw_seed_E = nullptr;
    std::vector<float>  * raw_seed_phi = nullptr;
    std::vector<float>  * raw_seed_eta = nullptr;
    std::vector<float>  * raw_seed_pT = nullptr;
    std::vector<float>  * raw_seed_avg_super_E = nullptr;
    std::vector<float>  * raw_seed_max_super_E = nullptr;
    EventTree -> SetBranchStatus( "raw_seed_E", true );
    EventTree -> SetBranchStatus( "raw_seed_phi", true );
    EventTree -> SetBranchStatus( "raw_seed_eta", true );
    EventTree -> SetBranchStatus( "raw_seed_pT", true );
    EventTree -> SetBranchStatus( "raw_seed_avg_super_E", true );
    EventTree -> SetBranchStatus( "raw_seed_max_super_E", true );
    EventTree -> SetBranchAddress( "raw_seed_E", &raw_seed_E );
    EventTree -> SetBranchAddress( "raw_seed_phi", &raw_seed_phi );
    EventTree -> SetBranchAddress( "raw_seed_eta", &raw_seed_eta );
    EventTree -> SetBranchAddress( "raw_seed_pT", &raw_seed_pT );
    EventTree -> SetBranchAddress( "raw_seed_avg_super_E", &raw_seed_avg_super_E );
    EventTree -> SetBranchAddress( "raw_seed_max_super_E", &raw_seed_max_super_E );
    int nentries = EventTree -> GetEntries();
    if ( nentries < 1 ) 
    {
        std::cerr << "Error: No entries in EventTree in file: " << input_file << std::endl;
        return -1;
    }
    std::cout << "Number of entries in tree EventTree: " << nentries << std::endl;

    int jet_sub1_event_id = -1;
    std::vector<float> * jet_sub1_E = 0;
    std::vector<float> * jet_sub1_pT = 0;
    std::vector<float> * jet_sub1_eta = 0;
    std::vector<float> * jet_sub1_phi = 0;
    std::vector<float> * jet_sub1_unsub_E = 0;
    std::vector<float> * jet_sub1_unsub_pT = 0;
    AntiKt_TowerInfo_Sub1->SetBranchStatus("event_id", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_E", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_pT", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_eta", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_phi", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_unsub_E", true);
    AntiKt_TowerInfo_Sub1->SetBranchStatus("jet_unsub_pT", true);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("event_id", &jet_sub1_event_id);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_E", &jet_sub1_E);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_pT", &jet_sub1_pT);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_eta", &jet_sub1_eta);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_phi", &jet_sub1_phi);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_unsub_E", &jet_sub1_unsub_E);
    AntiKt_TowerInfo_Sub1->SetBranchAddress("jet_unsub_pT", &jet_sub1_unsub_pT);
    int nentries_jet_sub1 = AntiKt_TowerInfo_Sub1 -> GetEntries();
    if ( nentries_jet_sub1 < 1 ) 
    {
        std::cerr << "Error: No entries in tree " << Form("AntiKt_TowerInfo_r0%d_Sub1", JET_R_IDX) << " in file: " << input_file << std::endl;
        return -1;
    }
    std::cout << "Number of entries in tree " << Form("AntiKt_TowerInfo_r0%d_Sub1", JET_R_IDX) << ": " << nentries_jet_sub1 << std::endl;

    int jet_event_id = -1;
    std::vector<float> * jet_E = 0;
    std::vector<float> * jet_pT = 0;
    std::vector<float> * jet_eta = 0;
    std::vector<float> * jet_phi = 0;
    std::vector<std::vector<int>> * jet_comp_ieta = 0;
    std::vector<std::vector<int>> * jet_comp_iphi = 0;
    std::vector<std::vector<int>> * jet_comp_layer = 0;
    AntiKt_TowerInfo->SetBranchStatus("event_id", true);
    AntiKt_TowerInfo->SetBranchStatus("jet_E", true);
    AntiKt_TowerInfo->SetBranchStatus("jet_pT", true);
    AntiKt_TowerInfo->SetBranchStatus("jet_eta", true);
    AntiKt_TowerInfo->SetBranchStatus("jet_phi", true);
    AntiKt_TowerInfo->SetBranchStatus("jet_comp_ieta", true);
    AntiKt_TowerInfo->SetBranchStatus("jet_comp_iphi", true);
    AntiKt_TowerInfo->SetBranchStatus("jet_comp_caloid", true);
    AntiKt_TowerInfo->SetBranchAddress("event_id", &jet_event_id);
    AntiKt_TowerInfo->SetBranchAddress("jet_E", &jet_E);
    AntiKt_TowerInfo->SetBranchAddress("jet_pT", &jet_pT);
    AntiKt_TowerInfo->SetBranchAddress("jet_eta", &jet_eta);
    AntiKt_TowerInfo->SetBranchAddress("jet_phi", &jet_phi);
    AntiKt_TowerInfo->SetBranchAddress("jet_comp_ieta", &jet_comp_ieta);
    AntiKt_TowerInfo->SetBranchAddress("jet_comp_iphi", &jet_comp_iphi);
    AntiKt_TowerInfo->SetBranchAddress("jet_comp_caloid", &jet_comp_layer);
    int nentries_jet = AntiKt_TowerInfo -> GetEntries();
    if ( nentries_jet < 1 ) 
    {
        std::cerr << "Error: No entries in tree " << Form("AntiKt_TowerInfo_r0%d", JET_R_IDX) << " in file: " << input_file << std::endl;
        return -1;
    }
    std::cout << "Number of entries in tree " << Form("AntiKt_TowerInfo_r0%d", JET_R_IDX) << ": " << nentries_jet << std::endl;

    int sub_seed_event_id = -1;
    std::vector<float> * sub_seed_E = nullptr;
    std::vector<float> * sub_seed_phi = nullptr;
    std::vector<float> * sub_seed_eta = nullptr;
    std::vector<float> * sub_seed_pT = nullptr;
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchStatus("event_id", true);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchStatus("jet_E", true);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchStatus("jet_phi", true);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchStatus("jet_eta", true);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchStatus("jet_pT", true);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("event_id", &sub_seed_event_id);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("jet_E", &sub_seed_E);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("jet_phi", &sub_seed_phi);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("jet_eta", &sub_seed_eta);
    AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("jet_pT", &sub_seed_pT);
    int nentries_sub_seed = AntiKt_TowerInfo_HIRecoSeedsSub_r02 -> GetEntries();
    if ( nentries_sub_seed < 1 ) 
    {
        std::cerr << "Error: No entries in tree AntiKt_TowerInfo_HIRecoSeedsSub_r02 in file: " << input_file << std::endl;
        return -1;
    }

    std::cout << "Input file and trees successfully initialized." << std::endl;


    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    tout -> Branch("mbd_q_N", &mbd_q_N, "mbd_q_N/F");
    tout -> Branch("mbd_q_S", &mbd_q_S, "mbd_q_S/F");
    tout -> Branch("mbd_t_N", &mbd_t_N, "mbd_t_N/F");
    tout -> Branch("mbd_t_S", &mbd_t_S, "mbd_t_S/F");
    // tout -> Branch("mbd_n_N", &mbd_n_N, "mbd_n_N/F");
    // tout -> Branch("mbd_n_S", &mbd_n_S, "mbd_n_S/F");

    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    tout -> Branch("sum_eT_all", &sum_eT_all, "sum_eT_all/F");
    tout -> Branch("rhoM_cemc", &rhoM_cemc, "rhoM_cemc/F");
    tout -> Branch("rhoM_hcalin", &rhoM_hcalin, "rhoM_hcalin/F");
    tout -> Branch("rhoM_hcalout", &rhoM_hcalout, "rhoM_hcalout/F");
    tout -> Branch("rhoM", &rhoM, "rhoM/F");
    // tout -> Branch("rhoA_cemc", &rhoA_cemc, "rhoA_cemc/F");
    // tout -> Branch("rhoA_hcalin", &rhoA_hcalin, "rhoA_hcalin/F");
    // tout -> Branch("rhoA_hcalout", &rhoA_hcalout, "rhoA_hcalout/F");
    tout -> Branch("rhoA", &rhoA, "rhoA/F");
    tout -> Branch("sub1_towerbkgd_cemc", sub1_towerbkgd_cemc, Form("sub1_towerbkgd_cemc[%d]/F", n_eta) );
    tout -> Branch("sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin, Form("sub1_towerbkgd_hcalin[%d]/F", n_eta) );
    tout -> Branch("sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout, Form("sub1_towerbkgd_hcalout[%d]/F", n_eta) );
    tout -> Branch("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc, Form("sub2_towerbkgd_cemc[%d]/F", n_eta) );
    tout -> Branch("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin, Form("sub2_towerbkgd_hcalin[%d]/F", n_eta) );
    tout -> Branch("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout, Form("sub2_towerbkgd_hcalout[%d]/F", n_eta) );
   
    std::vector<float> acc_sub1_jet_E{};
    std::vector<float> acc_sub1_jet_pT{};
    std::vector<float> acc_sub1_jet_eta{};
    std::vector<float> acc_sub1_jet_phi{};
    std::vector<float> acc_sub1_jet_unsub_E{};
    std::vector<float> acc_sub1_jet_unsub_pT{};

    std::vector<float> acc_jet_E{};
    std::vector<float> acc_jet_pT{};
    std::vector<float> acc_jet_eta{};
    std::vector<float> acc_jet_phi{};

    std::vector<float> area_jet_E{};
    std::vector<float> area_jet_pT{};
    std::vector<float> area_jet_eta{};
    std::vector<float> area_jet_phi{};

    std::vector<float> mult_jet_E{};
    std::vector<float> mult_jet_pT{};
    std::vector<float> mult_jet_eta{};
    std::vector<float> mult_jet_phi{};

    std::vector<float> acc_seed_E{};
    std::vector<float> acc_seed_pT{};   
    std::vector<float> acc_seed_eta{};
    std::vector<float> acc_seed_phi{};
    std::vector<float> acc_seed_avg_super_E{};
    std::vector<float> acc_seed_max_super_E{};

    std::vector<float> acc_sub_seed_E{};
    std::vector<float> acc_sub_seed_pT{};
    std::vector<float> acc_sub_seed_eta{};
    std::vector<float> acc_sub_seed_phi{};

    tout -> Branch("jet_E", &acc_sub1_jet_E);
    tout -> Branch("jet_pT", &acc_sub1_jet_pT);
    tout -> Branch("jet_eta", &acc_sub1_jet_eta);
    tout -> Branch("jet_phi", &acc_sub1_jet_phi);
    tout -> Branch("jet_unsub_E", &acc_sub1_jet_unsub_E);
    tout -> Branch("jet_unsub_pT", &acc_sub1_jet_unsub_pT);

    tout -> Branch("iter1_seed_E", &acc_seed_E);
    tout -> Branch("iter1_seed_pT", &acc_seed_pT);
    tout -> Branch("iter1_seed_eta", &acc_seed_eta);
    tout -> Branch("iter1_seed_phi", &acc_seed_phi);
    tout -> Branch("iter1_seed_avg_super_E", &acc_seed_avg_super_E);
    tout -> Branch("iter1_seed_max_super_E", &acc_seed_max_super_E);
    
    tout -> Branch("iter2_seed_E", &acc_sub_seed_E);
    tout -> Branch("iter2_seed_pT", &acc_sub_seed_pT);
    tout -> Branch("iter2_seed_eta", &acc_sub_seed_eta);
    tout -> Branch("iter2_seed_phi", &acc_sub_seed_phi);
    
    tout -> Branch("raw_jet_E", &acc_jet_E);
    tout -> Branch("raw_jet_pT", &acc_jet_pT);
    tout -> Branch("raw_jet_eta", &acc_jet_eta);
    tout -> Branch("raw_jet_phi", &acc_jet_phi);

    tout -> Branch("area_jet_E", &area_jet_E);
    tout -> Branch("area_jet_pT", &area_jet_pT);
    tout -> Branch("area_jet_eta", &area_jet_eta);
    tout -> Branch("area_jet_phi", &area_jet_phi);

    tout -> Branch("mult_jet_E", &mult_jet_E);
    tout -> Branch("mult_jet_pT", &mult_jet_pT);
    tout -> Branch("mult_jet_eta", &mult_jet_eta);
    tout -> Branch("mult_jet_phi", &mult_jet_phi);

    std::cout << "Output file and tree successfully initialized." << std::endl;

    std::cout << "Beginning event loop..." << std::endl;
    // for jet stuff
    const float AREA_PER_TOWER = (2.0*TMath::Pi()*2.2)/( n_eta * n_phi ); // full phi, 2.2 in eta for now, will be different for subtracted towers
    float cemc_eT[n_eta][n_phi], hcalin_eT[n_eta][n_phi], hcalout_eT[n_eta][n_phi];
    const float TOWER_PER_LAYER_PER_JET = (TMath::Pi() * jet_R * jet_R) / AREA_PER_TOWER; 
    const float BACKGROUND_FRAC = 1.0f;
    const float MULT_THRES_VAL = TMath::Sqrt( 2.0* BACKGROUND_FRAC * TOWER_PER_LAYER_PER_JET );
    TH1F * h_pt_sub1 = new TH1F("h_pt_sub1", "h_pt_sub1", 100, 0, 100);
    TH1F * h_pt_area = new TH1F("h_pt_area", "h_pt_area", 100, 0, 100);
    TH1F * h_pt_mult = new TH1F("h_pt_mult", "h_pt_mult", 100, 0, 100);

    int n_skipped_events = 0;
    for (
        int ientry = 0;
        ientry < nentries;
        ++ientry
    )
    {
        if ( ientry % (nentries/10) == 0 ) 
        {
            std::cout << "Processing entry " << ientry << " / " << nentries << std::endl;
        }

        EventTree->GetEntry(ientry);
        AntiKt_TowerInfo_Sub1->GetEntry(ientry); // just to sync the trees
        AntiKt_TowerInfo->GetEntry(ientry); // just to sync the trees
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->GetEntry(ientry); // just to sync the trees
        if ( event_id != jet_sub1_event_id || event_id != jet_event_id || event_id != sub_seed_event_id )
        {
            std::cerr << "Warning: event_id mismatch between EventTree and AntiKt_TowerInfo_r0" << JET_R_IDX << "_Sub1 for entry " << ientry << ". Skipping event." << std::endl;
            break;
        }
        if (TMath::Abs(zvrtx) > MAX_ABS_ZVRTX) 
        {
            // std::cerr << "Warning: |zvrtx| = " << TMath::Abs(zvrtx) << " > " << MAX_ABS_ZVRTX << " for entry " << ientry << ". Skipping event." << std::endl;
            ++n_skipped_events;
        }

        // clear jet and seed vectors for this event
        acc_sub1_jet_E.clear();
        acc_sub1_jet_pT.clear();
        acc_sub1_jet_eta.clear();
        acc_sub1_jet_phi.clear();
        acc_sub1_jet_unsub_E.clear();
        acc_sub1_jet_unsub_pT.clear();

        acc_jet_E.clear();
        acc_jet_pT.clear();
        acc_jet_eta.clear();
        acc_jet_phi.clear();

        acc_seed_E.clear();
        acc_seed_pT.clear();
        acc_seed_eta.clear();
        acc_seed_phi.clear();
        acc_seed_avg_super_E.clear();
        acc_seed_max_super_E.clear();

        acc_sub_seed_E.clear();
        acc_sub_seed_pT.clear();
        acc_sub_seed_eta.clear();
        acc_sub_seed_phi.clear();

        area_jet_E.clear();
        area_jet_pT.clear();
        area_jet_eta.clear();
        area_jet_phi.clear();

        mult_jet_E.clear();
        mult_jet_pT.clear();
        mult_jet_eta.clear();
        mult_jet_phi.clear();

        sum_eT_cemc = 0;
        sum_eT_hcalin = 0;
        sum_eT_hcalout = 0;
        sum_eT_all = 0;
        memset(cemc_eT, 0, sizeof(cemc_eT));
        memset(hcalin_eT, 0, sizeof(hcalin_eT));
        memset(hcalout_eT, 0, sizeof(hcalout_eT));
        for ( int ieta = 0; ieta < n_eta; ++ieta ) 
        {
            for ( int iphi = 0; iphi < n_phi; ++iphi ) 
            {
                // CEMC
                if ( cemc_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = AnaUtils::correct_calo_eta( cemc_eta[ieta][iphi], zvrtx, CEMC_RADII );
                    float eT = cemc_E[ieta][iphi] / cosh( eta_corr );
                    sum_eT_cemc += eT;
                    cemc_eT[ieta][iphi] = eT;

                }
                // HCALIN
                if ( hcalin_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = AnaUtils::correct_calo_eta( hcalin_eta[ieta][iphi], zvrtx, HCALIN_RADII );
                    float eT = hcalin_E[ieta][iphi] / cosh( eta_corr );
                    sum_eT_hcalin += eT;
                    hcalin_eT[ieta][iphi] = eT;
                }
                // HCALOUT
                if ( hcalout_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = AnaUtils::correct_calo_eta( hcalout_eta[ieta][iphi], zvrtx, HCALOUT_RADII );
                    float eT = hcalout_E[ieta][iphi] / cosh( eta_corr );
                    sum_eT_hcalout += eT;   
                    hcalout_eT[ieta][iphi] = eT;
                }
            } // end iphi
        } // end ieta
        sum_eT_all = sum_eT_cemc + sum_eT_hcalin + sum_eT_hcalout;


        // loop over raw jets 
        for ( size_t ijet = 0; 
            ijet < jet_E->size(); 
            ++ijet 
        )
        {
            // this jet 
            float pt = jet_pT->at(ijet);
            float eta = jet_eta->at(ijet);
            float phi = jet_phi->at(ijet);
            float E = jet_E->at(ijet);

            if ( pt < MIN_JET_PT 
                || E <= 0.0 
                ||  !AnaUtils::accept_jet_eta( eta, zvrtx , jet_R )
            )
            {
                continue;
            }


            auto comp_ieta = jet_comp_ieta->at(ijet);
            auto comp_iphi = jet_comp_iphi->at(ijet);
            auto comp_layer = jet_comp_layer->at(ijet);

            float _pxA = 0, _pyA = 0, _pzA = 0, _eA = 0;
            float _pxM = 0, _pyM = 0, _pzM = 0, _eM = 0;
            for ( size_t icomp = 0; icomp < comp_ieta.size(); ++icomp )
            {
                int ieta_comp = comp_ieta.at(icomp);
                int iphi_comp = comp_iphi.at(icomp);
                int layer_comp = comp_layer.at(icomp);

                float pT_comp = 0;
                float eta_comp = 0;
                float phi_comp = 0;

                float pT_area = 0;
                float pT_mult = 0;

               
                if ( layer_comp == 28 || layer_comp == 29 )
                {
                    pT_comp = cemc_eT[ieta_comp][iphi_comp];
                    eta_comp = AnaUtils::correct_calo_eta( cemc_eta[ieta_comp][iphi_comp], zvrtx, CEMC_RADII );
                    phi_comp = cemc_phi[ieta_comp][iphi_comp];
                    
                    pT_area = rhoA_cemc;
                    if( std::abs(pT_comp) < MULT_THRES_VAL*rhoM_cemc )
                    {
                        pT_mult = rhoM_cemc;
                    }
            
                }
                else if ( layer_comp == 26 || layer_comp == 30 )
                { 
                    pT_comp = hcalin_eT[ieta_comp][iphi_comp];
                    eta_comp = AnaUtils::correct_calo_eta( hcalin_eta[ieta_comp][iphi_comp], zvrtx, HCALIN_RADII );
                    phi_comp = hcalin_phi[ieta_comp][iphi_comp];
                    
                    pT_area = rhoA_hcalin;
                    if( std::abs(pT_comp) < MULT_THRES_VAL*rhoM_hcalin )
                    {
                        pT_mult = rhoM_hcalin;
                    }
                }
                else if ( layer_comp == 27 || layer_comp == 31 )
                {
                    pT_comp = hcalout_eT[ieta_comp][iphi_comp];
                    eta_comp = AnaUtils::correct_calo_eta( hcalout_eta[ieta_comp][iphi_comp], zvrtx, HCALOUT_RADII );
                    phi_comp = hcalout_phi[ieta_comp][iphi_comp];

                    pT_area = rhoA_hcalout;
                    if( std::abs(pT_comp) < MULT_THRES_VAL*rhoM_hcalout )
                    {
                        pT_mult = rhoM_hcalout;
                    }
                }

                if ( pT_comp == 0 )
                {
                    continue;
                }

                float E_UE_A = pT_area * AREA_PER_TOWER * cosh( eta_comp );
                float E_UE_M = pT_mult  * cosh( eta_comp );
                float E_raw = pT_comp * cosh( eta_comp );

                float E_subA = E_raw - E_UE_A;
                float E_subM = E_raw - E_UE_M;
                float pT_subA = E_subA / cosh( eta_comp );
                float pT_subM = E_subM / cosh( eta_comp );

                float px_subA = pT_subA * cos( phi_comp );
                float py_subA = pT_subA * sin( phi_comp );
                float pz_subA = pT_subA * sinh( eta_comp );
                float e_subA = E_subA;

                float px_subM = pT_subM * cos( phi_comp );
                float py_subM = pT_subM * sin( phi_comp );
                float pz_subM = pT_subM * sinh( eta_comp );
                float e_subM = E_subM;

                _pxA += px_subA;
                _pyA += py_subA;
                _pzA += pz_subA;
                _eA  += e_subA;
                _pxM += px_subM;
                _pyM += py_subM;
                _pzM += pz_subM;
                _eM  += e_subM;
                
                
            }

            auto j_area = new Jetv2();
            j_area -> set_px( _pxA );
            j_area -> set_py( _pyA );
            j_area -> set_pz( _pzA );
            j_area -> set_e( _eA );

            auto j_mult = new Jetv2();
            j_mult -> set_px( _pxM );
            j_mult -> set_py( _pyM );
            j_mult -> set_pz( _pzM );
            j_mult -> set_e( _eM );

            float pt_rhoA = j_area->get_pt();
            float eta_rhoA = j_area->get_eta();
            float phi_rhoA = j_area->get_phi();
            float E_rhoA = j_area->get_e();
            
            float pt_rhoM = j_mult->get_pt();
            float eta_rhoM = j_mult->get_eta();
            float phi_rhoM = j_mult->get_phi();
            float E_rhoM = j_mult->get_e();

            acc_jet_E.push_back( E );
            acc_jet_pT.push_back( pt );
            acc_jet_eta.push_back( eta );
            acc_jet_phi.push_back( phi );

            if ( pt_rhoA >= MIN_JET_PT 
                && E_rhoA > 0.0
                && AnaUtils::accept_jet_eta( eta_rhoA, zvrtx , jet_R ) 
            )
            {
                area_jet_E.push_back( E_rhoA );
                area_jet_pT.push_back( pt_rhoA );
                area_jet_eta.push_back( eta_rhoA );
                area_jet_phi.push_back( phi_rhoA );
                h_pt_area->Fill( pt_rhoA );
            }

            if ( pt_rhoM >= MIN_JET_PT 
                && E_rhoM > 0.0
                && AnaUtils::accept_jet_eta( eta_rhoM, zvrtx , jet_R ) 
            )
            {
                mult_jet_E.push_back( E_rhoM );
                mult_jet_pT.push_back( pt_rhoM );
                mult_jet_eta.push_back( eta_rhoM );
                mult_jet_phi.push_back( phi_rhoM );
                h_pt_mult->Fill( pt_rhoM );
            }
            
        } // end loop over raw jets

        // loop over raw seed
        for ( size_t iseed = 0; 
            iseed < raw_seed_E->size(); 
            ++iseed 
        )
        {
            if ( raw_seed_pT->at(iseed) < MIN_JET_PT ){ continue; }

            acc_seed_E.push_back( raw_seed_E->at(iseed) );
            acc_seed_pT.push_back( raw_seed_pT->at(iseed) );
            acc_seed_eta.push_back( raw_seed_eta->at(iseed) );
            acc_seed_phi.push_back( raw_seed_phi->at(iseed) );
            acc_seed_avg_super_E.push_back( raw_seed_avg_super_E->at(iseed) );
            acc_seed_max_super_E.push_back( raw_seed_max_super_E->at(iseed) );
        } // end loop over raw seeds

        // loop over sub seeds
        for ( size_t iseed = 0; 
            iseed < sub_seed_E->size(); 
            ++iseed 
        )
        {
            if ( sub_seed_pT->at(iseed) < MIN_JET_PT ){ continue; }

            acc_sub_seed_E.push_back( sub_seed_E->at(iseed) );
            acc_sub_seed_pT.push_back( sub_seed_pT->at(iseed) );
            acc_sub_seed_eta.push_back( sub_seed_eta->at(iseed) );
            acc_sub_seed_phi.push_back( sub_seed_phi->at(iseed) );
        } // end loop over sub seeds

        // loop over sub1 jets
        for ( size_t ijet = 0; 
            ijet < jet_sub1_pT->size(); 
            ++ijet 
        )
        {
            if ( jet_sub1_pT->at(ijet) < MIN_JET_PT 
            ||    jet_sub1_E->at(ijet) < 0.0
            ||  !AnaUtils::accept_jet_eta( jet_sub1_eta->at(ijet), zvrtx , jet_R ) )
            {
                continue;
            }

            h_pt_sub1->Fill( jet_sub1_pT->at(ijet) );
            acc_sub1_jet_E.push_back( jet_sub1_E->at(ijet) );
            acc_sub1_jet_pT.push_back( jet_sub1_pT->at(ijet) );
            acc_sub1_jet_eta.push_back( jet_sub1_eta->at(ijet) );
            acc_sub1_jet_phi.push_back( jet_sub1_phi->at(ijet) );
            acc_sub1_jet_unsub_E.push_back( jet_sub1_unsub_E->at(ijet) );
            acc_sub1_jet_unsub_pT.push_back( jet_sub1_unsub_pT->at(ijet) );

        } // end loop over jets

        tout -> Fill();
    } // end event loop
    std::cout << "Event loop complete. Number of skipped events due to vertex cut: " << n_skipped_events << std::endl;

    // auto c = new TCanvas("c", "c", 800, 600);
    // gPad->SetLogy();
    // h_pt_sub1->SetLineColor(kRed);
    // h_pt_area->SetLineColor(kBlue);
    // h_pt_mult->SetLineColor(kGreen);
    // h_pt_sub1->Draw("hist");
    // h_pt_area->Draw("hist same");
    // h_pt_mult->Draw("hist same");
    // auto legend = new TLegend(0.6, 0.7, 0.9, 0.9);
    // legend->AddEntry(h_pt_sub1, "Sub1", "l");
    // legend->AddEntry(h_pt_area, "Area", "l");
    // legend->AddEntry(h_pt_mult, "Mult", "l");
    // legend->Draw();
    // c->SaveAs("jet_pt_comparison.png");
    
    std::cout << "Event loop complete. Writing output file..." << std::endl;
    fout->cd();
    tout -> Write();
    std::cout << "Output file written: " << output_file << std::endl;
    fout->Close();
    fin -> Close();
    std::cout << "Input file closed. Exiting skimFile()." << std::endl;

  
    return 0;

}


#endif // __TREE_SKIMMER_C__