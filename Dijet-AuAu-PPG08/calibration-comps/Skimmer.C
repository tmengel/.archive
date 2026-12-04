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

const float SUBLEAD_PT_CUT = 8.4; // GeV
const float LEADING_PT_MIN = 25.0; // GeV
const float LEADING_PT_MAX =  51.8; // GeV

void Skimmer( 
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


        if (   !EventTree 
            || !UE  
            || !AntiKt_TowerInfo_r03_Sub1 
        ) {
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

        int  AntiKt_TowerInfo_r03_Sub1_entry;
        AntiKt_TowerInfo_r03_Sub1->SetBranchAddress("event_id", &AntiKt_TowerInfo_r03_Sub1_entry);


       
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

    std::cout << "Skimmer: Processing input file..." << std::endl;

    // Output and init -------------------------------------------
        auto fout = TFile::Open(output_file.c_str(), "RECREATE");
        auto tout = new TTree("T", "T");
        tout->Branch("event_id", &global_event_id, "event_id/I");
        tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
        tout->Branch("centrality", &centrality, "centrality/I");
        float leading_jet_pT = -1;
        float leading_jet_eta = -1;
        float leading_jet_phi = -1;
        std::vector< float > sublead_jet_pT{};
        std::vector< float > sublead_jet_eta{};
        std::vector< float > sublead_jet_phi{};
        std::vector< float > deta {};
        std::vector< float > dphi {};
        std::vector< float > xj {};

        tout->Branch("leading_jet_pT", &leading_jet_pT, "leading_jet_pT/F");
        tout->Branch("leading_jet_eta", &leading_jet_eta, "leading_jet_eta/F");
        tout->Branch("leading_jet_phi", &leading_jet_phi, "leading_jet_phi/F");
        tout->Branch("sublead_jet_pT", &sublead_jet_pT);
        tout->Branch("sublead_jet_eta", &sublead_jet_eta);
        tout->Branch("sublead_jet_phi", &sublead_jet_phi);
        tout->Branch("deta", &deta);
        tout->Branch("dphi", &dphi);
        tout->Branch("xj", &xj);
        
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
        
        if (AntiKt_TowerInfo_r03_Sub1_entry != global_event_id) 
        {
            std::cerr << "Error: AntiKt_TowerInfo_r03_Sub1_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }

        // Find leading and subleading jets
        leading_jet_pT = -1;
        leading_jet_eta = -1;
        leading_jet_phi = -1;
        sublead_jet_pT.clear();
        sublead_jet_eta.clear();
        sublead_jet_phi.clear();
        deta.clear();
        dphi.clear();
        xj.clear();

        for (unsigned int ijet = 0; ijet < jet_pT_Sub1->size(); ++ijet) 
        {

            if ( jet_energy_Sub1->at(ijet) < 0.0 ) 
            { // Skip jets with negative energy
                continue;
            }


            if ( jet_pT_Sub1->at(ijet) < SUBLEAD_PT_CUT ) 
            { // Skip jets below the subleading pT cut
                continue;
            }
             
            
            if ( is_bad_jet_eta( jet_eta_Sub1->at(ijet), zvrtx, 0.3 ) ) 
            {  // Apply eta cut
                continue; 
            } 
            

            if ( jet_pT_Sub1->at(ijet) > leading_jet_pT ) 
            { // Update leading jets
                if ( leading_jet_pT > 0) 
                { // lead jet is already assigned
                    sublead_jet_pT.push_back( leading_jet_pT );
                    sublead_jet_eta.push_back( leading_jet_eta );
                    sublead_jet_phi.push_back( leading_jet_phi );
                }
                // Update leading jet
                leading_jet_pT = jet_pT_Sub1->at(ijet);
                leading_jet_eta = jet_eta_Sub1->at(ijet);
                leading_jet_phi = jet_phi_Sub1->at(ijet);
            } 
            else if ( jet_pT_Sub1->at(ijet) < leading_jet_pT) 
            { // This jet is a candidate for subleading jets
                sublead_jet_pT.push_back(jet_pT_Sub1->at(ijet));
                sublead_jet_eta.push_back(jet_eta_Sub1->at(ijet));
                sublead_jet_phi.push_back(jet_phi_Sub1->at(ijet));
            } // end of leading/subleading jet selection
        
        }// End of jet loop


        if ( leading_jet_pT < LEADING_PT_MIN || leading_jet_pT > LEADING_PT_MAX )
        { // Skip events with leading jet pT outside the defined range
            continue;
        }
        
        // if ( sublead_jet_pT.size() < 1 ) 
        // { // Skip events without subleading jets
        //     continue;
        // }       

        // cool now calculate deta, dphi and xj
        for (unsigned int isub = 0; isub < sublead_jet_pT.size(); ++isub) 
        {
            float deta_value = sublead_jet_eta[isub] - leading_jet_eta;
            float dphi_value = sublead_jet_phi[isub] - leading_jet_phi;
            if ( dphi_value > TMath::Pi() )
            { 
                dphi_value -= 2 * TMath::Pi(); 
            }
            if ( dphi_value < -TMath::Pi() )
            { 
                dphi_value += 2 * TMath::Pi(); 
            }
            float xj_value = sublead_jet_pT[isub] / leading_jet_pT;
            deta.push_back(deta_value);
            dphi.push_back(dphi_value);
            xj.push_back(xj_value);
        } // End of subleading jet loop

        // Fill the output tree
        nAcceptedEvents++;
        tout->Fill();
        

    } // End of event loop

    std::cout << "Finished processing " << nentries_EventTree << " entries." << std::endl;
    std::cout << "Accepted " << nAcceptedEvents << " events." << std::endl;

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
