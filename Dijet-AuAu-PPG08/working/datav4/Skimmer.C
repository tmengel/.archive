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



void Skimmer( 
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
        auto UE = (TTree*)fin->Get("UE");
        auto AntiKt_TowerInfo_r03_Sub1 = (TTree*)fin->Get("AntiKt_TowerInfo_r03_Sub1");


        if (!EventTree || !UE  || !AntiKt_TowerInfo_r03_Sub1 ) {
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

        int UE_Tree_entry, AntiKt_TowerInfo_r03_Sub1_entry;
        UE->SetBranchAddress("event_id", &UE_Tree_entry);
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("event_id", &AntiKt_TowerInfo_r03_Sub1_entry);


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


    // TTree Init done ------------------------------------------------

    std::cout << "PlotTrees: Processing input file..." << std::endl;

    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout->Branch("event_id", &global_event_id, "event_id/I");
    tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout->Branch("centrality", &centrality, "centrality/I");
    tout->Branch("v2_sub1", &v2_sub1, "v2_sub1/F");
    tout->Branch("v2_sub2", &v2_sub2, "v2_sub2/F");
    tout->Branch("psi2_sub2", &psi2_sub2, "psi2_sub2/F");
    tout->Branch("nstrips_sub1", &nstrips_sub1, "nstrips_sub1/I");
    tout->Branch("nstrips_sub2", &nstrips_sub2, "nstrips_sub2/I");
    tout->Branch("flowfail_sub1", &flowfail_sub1, "flowfail_sub1/O");
    tout->Branch("flowfail_sub2", &flowfail_sub2, "flowfail_sub2/O");
    tout->Branch("tower_background_sub1", &tower_background_sub1);
    tout->Branch("tower_background_sub2", &tower_background_sub2);
    float leading_jet_pT = -1;
    float leading_jet_eta = -1;
    float leading_jet_phi = -1;
    std::vector<float> sublead_jet_pT{};
    std::vector<float> sublead_jet_eta{};
    std::vector<float> sublead_jet_phi{};
    std::vector<float> dphi{};
    std::vector<float> deta{};
    std::vector<float> xj{};
    tout->Branch("leading_jet_pT", &leading_jet_pT, "leading_jet_pT/F");
    tout->Branch("leading_jet_eta", &leading_jet_eta, "leading_jet_eta/F");
    tout->Branch("leading_jet_phi", &leading_jet_phi, "leading_jet_phi/F");
    tout->Branch("sublead_jet_pT", &sublead_jet_pT);
    tout->Branch("sublead_jet_eta", &sublead_jet_eta);
    tout->Branch("sublead_jet_phi", &sublead_jet_phi);
    tout->Branch("dphi", &dphi);
    tout->Branch("deta", &deta);
    tout->Branch("xj", &xj);
    for (int i = 0; i < nentries_EventTree; ++i) {

        if (i % 10000 == 0) {
            std::cout << "Processing entry " << i << " of " << nentries_EventTree << std::endl;
        }

        EventTree->GetEntry(i);
        UE->GetEntry(i);
        AntiKt_TowerInfo_r03_Sub1->GetEntry(i);
        
        if ( UE_Tree_entry != global_event_id ){
            std::cerr << "Error: UE_Tree_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }
        if (AntiKt_TowerInfo_r03_Sub1_entry != global_event_id) {
            std::cerr << "Error: AntiKt_TowerInfo_r03_Sub1_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }

        if( flowfail_sub1 || flowfail_sub2 ) {
            // Skip events with flow failure
            continue;
        }

        // Find leading and subleading jets
        leading_jet_pT = -1;
        leading_jet_eta = -1;
        leading_jet_phi = -1;
        sublead_jet_pT.clear();
        sublead_jet_eta.clear();
        sublead_jet_phi.clear();
        
        for (size_t j = 0; j < jet_pT_Sub1->size(); ++j) {
            if ( jet_energy_Sub1->at(j)> 0.0){
                if (jet_pT_Sub1->at(j) < 5 ) {continue; }// Apply pT cut
                if (is_bad_jet_eta(jet_eta_Sub1->at(j), zvrtx, 0.3)) { continue; } // Apply eta cut
                if (jet_pT_Sub1->at(j) > leading_jet_pT) {
                    // Update subleading jets
                    if (leading_jet_pT > 0) {
                        sublead_jet_pT.push_back(leading_jet_pT);
                        sublead_jet_eta.push_back(leading_jet_eta);
                        sublead_jet_phi.push_back(leading_jet_phi);
                    }
                    // Update leading jet
                    leading_jet_pT = jet_pT_Sub1->at(j);
                    leading_jet_eta = jet_eta_Sub1->at(j);
                    leading_jet_phi = jet_phi_Sub1->at(j);
                } else if (jet_pT_Sub1->at(j) < leading_jet_pT) {
                    // This jet is a candidate for subleading jets
                    sublead_jet_pT.push_back(jet_pT_Sub1->at(j));
                    sublead_jet_eta.push_back(jet_eta_Sub1->at(j));
                    sublead_jet_phi.push_back(jet_phi_Sub1->at(j));
                }
            }
        }

        if (leading_jet_pT < 25  || leading_jet_pT > 35 || sublead_jet_pT.size() == 0 ) {
            // Skip events without a valid leading jet
            continue;
        }
        dphi.clear();
        deta.clear();
        xj.clear();
        for (size_t j = 0; j < sublead_jet_pT.size(); ++j) {
            float dphi_ = leading_jet_phi - sublead_jet_phi[j];
            if (dphi_ > M_PI) dphi_ -= 2 * M_PI;
            if (dphi_ < -M_PI) dphi_ += 2 * M_PI;
            float deta_ = leading_jet_eta - sublead_jet_eta[j];
            // if (std::abs(deta_) < 0.8) { continue; } // Delta eta cut
            dphi.push_back(std::abs(dphi_));
            deta.push_back(std::abs(leading_jet_eta - sublead_jet_eta[j]));
            xj.push_back(sublead_jet_pT[j] / leading_jet_pT);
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
