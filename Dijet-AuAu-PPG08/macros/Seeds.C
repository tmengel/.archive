#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

void Seeds( 
    const std::string &input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/datav2/AnaTree_new_newcdbtag_v007-00054263-00000.root",
    const std:: string &output_file = "output_Skimmer.root"
) 
{
    

    // OPEN and init -------------------------------------------
        std::cout << "PlotTrees: Starting with input file: " << input_file << std::endl;
        auto fin = TFile::Open(input_file.c_str(), "READ");
        if (!fin || !fin->IsOpen()) {
            std::cerr << "Error: Could not open input file: " << input_file << std::endl;
            exit(-1);
        }
        
    // OPEN and init done -------------------------------------------

    // TTree Init ------------------------------------------------

        auto EventTree = (TTree*)fin->Get("EventTree");
        auto RandomCone_r03_Sub1 = (TTree*)fin->Get("RandomCone_r03_Sub1");
        auto RandomCone_r03 = (TTree*)fin->Get("RandomCone_r03");
        auto UE = (TTree*)fin->Get("UE");
        auto AntiKt_TowerInfo_r03 = (TTree*)fin->Get("AntiKt_TowerInfo_r03");
        auto AntiKt_TowerInfo_r03_Sub1 = (TTree*)fin->Get("AntiKt_TowerInfo_r03_Sub1");
        auto AntiKt_TowerInfo_HIRecoSeedsRaw_r02 = (TTree*)fin->Get("AntiKt_TowerInfo_HIRecoSeedsRaw_r02");
        auto AntiKt_TowerInfo_HIRecoSeedsSub_r02 = (TTree*)fin->Get("AntiKt_TowerInfo_HIRecoSeedsSub_r02");
        if (!EventTree || !UE || !RandomCone_r03_Sub1 || !RandomCone_r03 || !AntiKt_TowerInfo_r03 || !AntiKt_TowerInfo_r03_Sub1 || !AntiKt_TowerInfo_HIRecoSeedsRaw_r02 || !AntiKt_TowerInfo_HIRecoSeedsSub_r02) {
            std::cerr << "Error: Could not find one or more trees in the input file." << std::endl;
            exit(-1);
        }

        float zvrtx;
        int centrality;
        int global_event_id = -1;
        EventTree->SetBranchAddress("event_id", &global_event_id);
        EventTree->SetBranchAddress("zvrtx", &zvrtx);
        EventTree->SetBranchAddress("centrality", &centrality);
        int nentries_EventTree = EventTree->GetEntries();
        std::cout << "Number of entries in EventTree: " << nentries_EventTree << std::endl;

        int RandomCone_r03_Sub1_entry, RandomCone_r03_entry, UE_Tree_entry, AntiKt_TowerInfo_r03_entry, AntiKt_TowerInfo_r03_Sub1_entry, 
            AntiKt_TowerInfo_HIRecoSeedsRaw_r02_entry, AntiKt_TowerInfo_HIRecoSeedsSub_r02_entry;
        RandomCone_r03_Sub1->SetBranchAddress("event_id", &RandomCone_r03_Sub1_entry);
        RandomCone_r03->SetBranchAddress("event_id", &RandomCone_r03_entry);        
        UE->SetBranchAddress("event_id", &UE_Tree_entry);
        AntiKt_TowerInfo_r03->SetBranchAddress("event_id", &AntiKt_TowerInfo_r03_entry);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("event_id", &AntiKt_TowerInfo_r03_Sub1_entry);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("event_id", &AntiKt_TowerInfo_HIRecoSeedsRaw_r02_entry);
        AntiKt_TowerInfo_HIRecoSeedsSub_r02->SetBranchAddress("event_id", &AntiKt_TowerInfo_HIRecoSeedsSub_r02_entry);
        
        // Random Cone
        float random_cone_R, random_cone_eta, random_cone_phi, random_cone_energy, random_cone_energy_cemc, random_cone_energy_hcalin, random_cone_energy_hcalout;
        RandomCone_r03->SetBranchAddress("random_cone_R", &random_cone_R);
        RandomCone_r03->SetBranchAddress("random_cone_eta", &random_cone_eta);
        RandomCone_r03->SetBranchAddress("random_cone_phi", &random_cone_phi);
        RandomCone_r03->SetBranchAddress("random_cone_energy", &random_cone_energy);
        RandomCone_r03->SetBranchAddress("random_cone_energy_cemc", &random_cone_energy_cemc);
        RandomCone_r03->SetBranchAddress("random_cone_energy_hcalin", &random_cone_energy_hcalin);
        RandomCone_r03->SetBranchAddress("random_cone_energy_hcalout", &random_cone_energy_hcalout);
        int nentries_RandomCone = RandomCone_r03->GetEntries();
        std::cout << "Number of entries in RandomCone_r03: " << nentries_RandomCone << std::endl;

        float random_cone_R_sub1, random_cone_eta_sub1, random_cone_phi_sub1, random_cone_energy_sub1, random_cone_energy_cemc_sub1, random_cone_energy_hcalin_sub1, random_cone_energy_hcalout_sub1;
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_R", &random_cone_R_sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_eta", &random_cone_eta_sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_phi", &random_cone_phi_sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy", &random_cone_energy_sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy_cemc", &random_cone_energy_cemc_sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy_hcalin", &random_cone_energy_hcalin_sub1);
        RandomCone_r03_Sub1->SetBranchAddress("random_cone_energy_hcalout", &random_cone_energy_hcalout_sub1);
        int nentries_RandomCone_Sub1 = RandomCone_r03_Sub1->GetEntries();
        std::cout << "Number of entries in RandomCone_r03_Sub1: " << nentries_RandomCone_Sub1 << std::endl;
        
        float v2_sub1, v2_sub2, psi2_sub1, psi2_sub2;
        int nstrips_sub1, nstrips_sub2;
        bool flowfail_sub1, flowfail_sub2;
        std::vector< std::vector <float> > * tower_background_sub1 = 0;
        std::vector< std::vector <float> > * tower_background_sub2 = 0;
        UE->SetBranchAddress("v2_sub1", &v2_sub1);
        UE->SetBranchAddress("psi2_sub1", &psi2_sub1);
        UE->SetBranchAddress("v2_sub2", &v2_sub2);
        UE->SetBranchAddress("psi2_sub2", &psi2_sub2);
        UE->SetBranchAddress("nstrips_sub1", &nstrips_sub1);
        UE->SetBranchAddress("nstrips_sub2", &nstrips_sub2);
        UE->SetBranchAddress("flowfail_sub1", &flowfail_sub1);
        UE->SetBranchAddress("flowfail_sub2", &flowfail_sub2);
        UE->SetBranchAddress("tower_background_sub1", &tower_background_sub1);
        UE->SetBranchAddress("tower_background_sub2", &tower_background_sub2);
        int nentries_UE = UE->GetEntries();
        std::cout << "Number of entries in UE: " << nentries_UE << std::endl;

        std::vector <float> * jet_pT = 0;
        std::vector <float> * jet_eta = 0;
        std::vector <float> * jet_phi = 0;
        std::vector <float> * jet_energy = 0;
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_pT", &jet_pT);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_eta", &jet_eta);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_phi", &jet_phi);
        AntiKt_TowerInfo_r03->SetBranchAddress("jet_energy", &jet_energy);
        int nentries_AntiKt_TowerInfo_r03 = AntiKt_TowerInfo_r03->GetEntries();
        std::cout << "Number of entries in AntiKt_TowerInfo_r03: " << nentries_AntiKt_TowerInfo_r03 << std::endl;

        std::vector <float> * jet_pT_Sub1 = 0;
        std::vector <float> * jet_eta_Sub1 = 0;
        std::vector <float> * jet_phi_Sub1 = 0;
        std::vector <float> * jet_energy_Sub1 = 0;
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_pT", &jet_pT_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_eta", &jet_eta_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_phi", &jet_phi_Sub1);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("jet_energy", &jet_energy_Sub1);
        int nentries_AntiKt_TowerInfo_r03_Sub1 = AntiKt_TowerInfo_r03_Sub1->GetEntries();
        std::cout << "Number of entries in AntiKt_TowerInfo_r03_Sub1: " << nentries_AntiKt_TowerInfo_r03_Sub1 << std::endl;

        std::vector <float> * jet_pT_HIRecoSeedsRaw_r02 = 0;
        std::vector <float> * jet_eta_HIRecoSeedsRaw_r02 = 0;
        std::vector <float> * jet_phi_HIRecoSeedsRaw_r02 = 0;
        std::vector <float> * jet_energy_HIRecoSeedsRaw_r02 = 0;
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("jet_pT", &jet_pT_HIRecoSeedsRaw_r02);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("jet_eta", &jet_eta_HIRecoSeedsRaw_r02);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("jet_phi", &jet_phi_HIRecoSeedsRaw_r02);
        AntiKt_TowerInfo_HIRecoSeedsRaw_r02->SetBranchAddress("jet_energy", &jet_energy_HIRecoSeedsRaw_r02);
        int nentries_AntiKt_TowerInfo_HIRecoSeedsRaw_r02 = AntiKt_TowerInfo_HIRecoSeedsRaw_r02->GetEntries();
        std::cout << "Number of entries in AntiKt_TowerInfo_HIRecoSeedsRaw_r02: " << nentries_AntiKt_TowerInfo_HIRecoSeedsRaw_r02 << std::endl;


    // TTree Init done ------------------------------------------------

    std::cout << "PlotTrees: Processing input file..." << std::endl;

    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout->Branch("event_id", &global_event_id, "event_id/I");
    tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout->Branch("centrality", &centrality, "centrality/I");
    tout->Branch("v2_sub1", &v2_sub1, "v2_sub1/F");
    tout->Branch("v2_sub2", &v2_sub2, "v2_sub2/F");
    tout->Branch("psi2_sub1", &psi2_sub1, "psi2_sub1/F");
    tout->Branch("psi2_sub2", &psi2_sub2, "psi2_sub2/F");
    tout->Branch("nstrips_sub1", &nstrips_sub1, "nstrips_sub1/I");
    tout->Branch("nstrips_sub2", &nstrips_sub2, "nstrips_sub2/I");
    tout->Branch("flowfail_sub1", &flowfail_sub1, "flowfail_sub1/O");
    tout->Branch("flowfail_sub2", &flowfail_sub2, "flowfail_sub2/O");
    tout->Branch("tower_background_sub1", &tower_background_sub1);
    tout->Branch("tower_background_sub2", &tower_background_sub2);
    tout->Branch("random_cone_R", &random_cone_R, "random_cone_R/F");
    tout->Branch("random_cone_eta", &random_cone_eta, "random_cone_eta/F");
    tout->Branch("random_cone_phi", &random_cone_phi, "random_cone_phi/F");
    tout->Branch("random_cone_energy", &random_cone_energy, "random_cone_energy/F");
    tout->Branch("random_cone_energy_cemc", &random_cone_energy_cemc, "random_cone_energy_cemc/F");
    tout->Branch("random_cone_energy_hcalin", &random_cone_energy_hcalin, "random_cone_energy_hcalin/F");
    tout->Branch("random_cone_energy_hcalout", &random_cone_energy_hcalout, "random_cone_energy_hcalout/F");
    tout->Branch("random_cone_eta_sub1", &random_cone_eta_sub1, "random_cone_eta_sub1/F");
    tout->Branch("random_cone_phi_sub1", &random_cone_phi_sub1, "random_cone_phi_sub1/F");
    tout->Branch("random_cone_energy_sub1", &random_cone_energy_sub1, "random_cone_energy_sub1/F");
    tout->Branch("random_cone_energy_cemc_sub1", &random_cone_energy_cemc_sub1, "random_cone_energy_cemc_sub1/F");
    tout->Branch("random_cone_energy_hcalin_sub1", &random_cone_energy_hcalin_sub1, "random_cone_energy_hcalin_sub1/F");
    tout->Branch("random_cone_energy_hcalout_sub1", &random_cone_energy_hcalout_sub1, "random_cone_energy_hcalout_sub1/F");
    tout->Branch("jet_pT", &jet_pT);
    tout->Branch("jet_eta", &jet_eta);
    tout->Branch("jet_phi", &jet_phi);
    tout->Branch("jet_energy", &jet_energy);
    tout->Branch("jet_pT_Sub1", &jet_pT_Sub1);
    tout->Branch("jet_eta_Sub1", &jet_eta_Sub1);
    tout->Branch("jet_phi_Sub1", &jet_phi_Sub1);
    tout->Branch("jet_energy_Sub1", &jet_energy_Sub1);

    for (int i = 0; i < nentries_EventTree; ++i) {

        if (i % 10000 == 0) {
            std::cout << "Processing entry " << i << " of " << nentries_EventTree << std::endl;
        }

        EventTree->GetEntry(i);
        UE->GetEntry(i);
        RandomCone_r03_Sub1->GetEntry(i);
        RandomCone_r03->GetEntry(i);
        AntiKt_TowerInfo_r03->GetEntry(i);
        AntiKt_TowerInfo_r03_Sub1->GetEntry(i);
        
        if ( UE_Tree_entry != global_event_id ){
            std::cerr << "Error: UE_Tree_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (RandomCone_r03_Sub1_entry != global_event_id) {
            std::cerr << "Error: RandomCone_r03_Sub1_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (RandomCone_r03_entry != global_event_id) {
            std::cerr << "Error: RandomCone_r03_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (AntiKt_TowerInfo_r03_entry != global_event_id) {
            std::cerr << "Error: AntiKt_TowerInfo_r03_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (AntiKt_TowerInfo_r03_Sub1_entry != global_event_id) {
            std::cerr << "Error: AntiKt_TowerInfo_r03_Sub1_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }

        
        // Fill the output tree
        tout->Fill();
        

    } // End of event loop
    std::cout << "Finished processing " << nentries_EventTree << " entries." << std::endl;

    // END of TTree processing -------------------------------------
    fout->cd();
    tout->Write();
    fout->Close();


    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------
}
