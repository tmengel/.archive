#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>


void FlowSkimmer( 
    const std::string &input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/HIJING_PYTHIA/jet30fast/AnaTree_pythia8_jet30fast_sHijing_0_20fm_50kHz_bkg_0_20fm-0000000030-000001.root",
    const std:: string &output_file = "output_skimmer.root"
) 
{
    
    // OPEN and init -------------------------------------------
        std::cout << "Skimmer: Starting with input file: " << input_file << std::endl;
        auto fin = TFile::Open(input_file.c_str(), "READ");
        if (!fin || !fin->IsOpen()) 
        {
            std::cerr << "Error: Could not open input file: " << input_file << std::endl;
            exit(-1);
        }
        
    // OPEN and init done -------------------------------------------

    // TTree Init ------------------------------------------------

        auto EventTree = (TTree*)fin->Get("EventTree");
        auto G4TruthInfo = (TTree*)fin->Get("G4TruthInfo");
        auto EventHeader = (TTree*)fin->Get("EventHeader");
        if (!EventTree || !G4TruthInfo || !EventHeader)        
        { // required trees
            std::cerr << "Error: Could not find one or more trees in the input file." << std::endl;
            exit(-1);
        }


        // optional trees
        auto Flow = (TTree*)fin->Get("Flow");
        bool hasFlowTree = (Flow != nullptr);
        if (!hasFlowTree)
        {
            std::cout << "Warning: Flow tree not found in input file, proceeding without it." << std::endl;
        }

        auto EventPlaneInfo = (TTree*)fin->Get("EventPlaneInfo");
        bool hasEventPlaneInfo = (EventPlaneInfo != nullptr);
        if (!hasEventPlaneInfo)
        {
            std::cout << "Warning: EventPlaneInfo tree not found in input file, proceeding without it." << std::endl;
        }

        float zvrtx;
        int centrality;
        int global_event_id = -1;
        EventTree->SetBranchAddress("event_id", &global_event_id);
        EventTree->SetBranchAddress("zvrtx", &zvrtx);
        EventTree->SetBranchAddress("centrality", &centrality);
        int nentries_EventTree = EventTree->GetEntries();
        std::cout << "Number of entries in EventTree: " << nentries_EventTree << std::endl;
       

        // Event header
        int EventHeader_entry = -1;
        float impact_parameter = -1;
        float event_plane_angle = -1;
        float eccentricity = -1;
        EventHeader->SetBranchAddress("event_id", &EventHeader_entry);
        EventHeader->SetBranchAddress("impact_parameter", &impact_parameter);
        EventHeader->SetBranchAddress("event_plane_angle", &event_plane_angle);
        EventHeader->SetBranchAddress("eccentricity", &eccentricity);   
        int nentries_EventHeader = EventHeader->GetEntries();
        std::cout << "Number of entries in EventHeader: " << nentries_EventHeader << std::endl;


        // G4 truth
        int G4TruthInfo_entry = -1; 
        float m_truth_zvtx = 0;
        std::vector<float> * g4_truth_pt = 0;
        std::vector<float> * g4_truth_eta = 0;
        std::vector<float> * g4_truth_phi = 0;
        std::vector<float> * m_g4_truth_e = 0;
        std::vector<int> * m_g4_truth_pid = 0;
        std::vector<int> * m_g4_is_embedded = 0;
        G4TruthInfo -> SetBranchAddress("event_id", &G4TruthInfo_entry);
        G4TruthInfo->SetBranchAddress("m_truth_zvtx", &m_truth_zvtx);
        G4TruthInfo->SetBranchAddress("g4_truth_pt", &g4_truth_pt);
        G4TruthInfo->SetBranchAddress("g4_truth_eta", &g4_truth_eta);
        G4TruthInfo->SetBranchAddress("g4_truth_phi", &g4_truth_phi);
        G4TruthInfo->SetBranchAddress("g4_truth_e", &m_g4_truth_e);
        G4TruthInfo->SetBranchAddress("g4_truth_pid", &m_g4_truth_pid);
        G4TruthInfo->SetBranchAddress("g4_is_embedded", &m_g4_is_embedded);
        int nentries_G4TruthInfo = G4TruthInfo->GetEntries();
        std::cout << "Number of entries in G4TruthInfo: " << nentries_G4TruthInfo << std::endl;
        
        // Flow and EventPlaneInfo (if available)
        int Flow_entry = -1;
        int EventPlaneInfo_entry = -1;
        float psi2_truth_forward, psi3_truth_forward;
        float psi2_sepd_shifted, psi3_sepd_shifted;
        std::vector<float> * psi_shifted_NS = 0;
        int nentries_Flow = 0, nentries_EventPlaneInfo = 0;
        if ( hasFlowTree )
        {
            Flow->SetBranchAddress("event_id", &Flow_entry);            
            Flow->SetBranchAddress("psi2_truth", &psi2_truth_forward);
            Flow->SetBranchAddress("psi3_truth", &psi3_truth_forward);
            Flow->SetBranchAddress("psi2_sepdns_shifted", &psi2_sepd_shifted);
            Flow->SetBranchAddress("psi3_sepdns_shifted", &psi3_sepd_shifted);
            nentries_Flow = Flow->GetEntries();
            std::cout << "Number of entries in Flow: " << nentries_Flow << std::endl;

        }
        if ( hasEventPlaneInfo )
        {
            EventPlaneInfo->SetBranchAddress("event_id", &EventPlaneInfo_entry);
            EventPlaneInfo->SetBranchAddress("psi_shifted_NS", &psi_shifted_NS);
            nentries_EventPlaneInfo = EventPlaneInfo->GetEntries();
            std::cout << "Number of entries in EventPlaneInfo: " << nentries_EventPlaneInfo << std::endl;
        }

    // TTree Init done ------------------------------------------------

    // Output and init -------------------------------------------
        auto fout = TFile::Open(output_file.c_str(), "RECREATE");
        auto tout = new TTree("T", "T");
        std::vector<float> accepted_g4_truth_pt {};
        std::vector<float> accepted_g4_truth_eta {};
        std::vector<float> accepted_g4_truth_phi {};
        std::vector<int> accepted_g4_truth_pid {};
        std::vector<int> accepted_g4_is_embedded {};
        float psi2_NS_shifted = -999, psi3_NS_shifted = -999;
        float psi2_truth = -999, psi3_truth = -999;
        tout->Branch("event_id", &global_event_id, "event_id/I");
        tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
        tout->Branch("truth_zvtx", &m_truth_zvtx, "truth_zvtx/F");
        tout->Branch("centrality", &centrality, "centrality/I");
        tout->Branch("impact_parameter", &impact_parameter, "impact_parameter/F");
        tout->Branch("event_plane_angle", &event_plane_angle, "event_plane_angle/F");
        tout->Branch("psi2_truth", &psi2_truth, "psi2_truth/F");
        tout->Branch("psi3_truth", &psi3_truth, "psi3_truth/F");
        tout->Branch("psi2_truth_forward", &psi2_truth_forward, "psi2_truth_forward/F");
        tout->Branch("psi3_truth_forward", &psi3_truth_forward, "psi3_truth_forward/F");
        tout->Branch("psi2_NS_shifted", &psi2_NS_shifted, "psi2_NS_shifted/F");
        tout->Branch("psi3_NS_shifted", &psi3_NS_shifted, "psi3_NS_shifted/F");
        tout->Branch("g4_truth_pt", &accepted_g4_truth_pt);
        tout->Branch("g4_truth_eta", &accepted_g4_truth_eta);
        tout->Branch("g4_truth_phi", &accepted_g4_truth_phi);
        tout->Branch("g4_truth_pid", &accepted_g4_truth_pid);
        tout->Branch("g4_is_embedded", &accepted_g4_is_embedded);
    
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
        G4TruthInfo->GetEntry(i);
        EventHeader->GetEntry(i);
    
        if ( global_event_id != G4TruthInfo_entry  || global_event_id != EventHeader_entry )
        {
            std::cerr << "Error: RandomCone_r03_Sub1_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }        

        accepted_g4_truth_pt.clear();
        accepted_g4_truth_eta.clear();
        accepted_g4_truth_phi.clear();
        accepted_g4_truth_pid.clear();
        accepted_g4_is_embedded.clear();
        psi2_NS_shifted = -999;
        psi3_NS_shifted = -999;
        psi2_truth = -999;
        psi3_truth = -999;
        
        if ( hasFlowTree )
        {
        
            Flow->GetEntry(i);
            if (Flow_entry == global_event_id) 
            {
                psi2_truth = psi2_truth_forward;
                psi3_truth = psi3_truth_forward;
                psi2_NS_shifted = psi2_sepd_shifted;
                psi3_NS_shifted = psi3_sepd_shifted; 
            }
            else 
            {
                std::cout << "Warning: Flow_entry does not match global_event_id at entry " << i << std::endl;
            }
           
        }

        if ( hasEventPlaneInfo )
        {

            EventPlaneInfo->GetEntry(i);
            if (EventPlaneInfo_entry == global_event_id)
            {
                if (psi_shifted_NS->size() > 0)
                {
                    psi2_NS_shifted = psi_shifted_NS->at(0);
                }
                if (psi_shifted_NS->size() > 1)
                {
                    psi3_NS_shifted = psi_shifted_NS->at(1);
                }
            }


        }

        float hijing_Qx = 0.0, hijing_Qy = 0.0, hijing_Qx3 = 0.0, hijing_Qy3 = 0.0;
        for (size_t j = 0; j < g4_truth_pt->size(); ++j) 
        {   
            float pt = g4_truth_pt->at(j);
            float eta = g4_truth_eta->at(j);
            float phi = g4_truth_phi->at(j);
            float e = m_g4_truth_e->at(j);
            int pid = m_g4_truth_pid->at(j);
            int is_embedded = m_g4_is_embedded->at(j);
            

            if (std::abs(pid) != 211 && std::abs(pid) != 321 && std::abs(pid) != 2212)
            { // only p, pi, K
                continue;
            }        

            if (std::fabs(eta) > 1.1)
            {  // only consider particles in |eta| < 1.1
                continue; 
            }

            if (std::fabs(pt) < 0.15)
            { // only consider particles with pt > 0.15 GeV/c
                continue; 
            }

            accepted_g4_truth_pt.push_back(pt);
            accepted_g4_truth_eta.push_back(eta);
            accepted_g4_truth_phi.push_back(phi);
            accepted_g4_truth_pid.push_back(pid);
            accepted_g4_is_embedded.push_back(is_embedded);

            hijing_Qx += pt * std::cos(2 * phi);
            hijing_Qy += pt * std::sin(2 * phi);
            hijing_Qx3 += pt * std::cos(3 * phi);
            hijing_Qy3 += pt * std::sin(3 * phi);
        }
        
        psi2_truth = std::atan2(hijing_Qy, hijing_Qx) / 2.0;
        psi3_truth = std::atan2(hijing_Qy3, hijing_Qx3) / 3.0;

        if (accepted_g4_truth_pt.size() == 0 )
        {
            continue;
        }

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
