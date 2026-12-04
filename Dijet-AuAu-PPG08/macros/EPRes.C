#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>



void EPRes( 
    const std::string &input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/cdbscan/AnaTree_new_newcdbtag_v007-00054264-00000.root",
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
        auto EventPlaneInfo = (TTree*)fin->Get("EventPlaneInfo");

        if (!EventTree  || !EventPlaneInfo ) {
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

        int  EventPlaneInfo_entry;
        EventPlaneInfo->SetBranchAddress("event_id", &EventPlaneInfo_entry);


        std::vector <float> * m_psi_shifted_NS = 0;
        std::vector <float> * m_psi_shifted_S = 0;
        std::vector <float> * m_psi_shifted_N = 0;
        std::vector <float> * m_psi_NS = 0;
        std::vector <float> * m_psi_S = 0;
        std::vector <float> * m_psi_N = 0;
        EventPlaneInfo->SetBranchAddress("psi_shifted_NS", &m_psi_shifted_NS);
        EventPlaneInfo->SetBranchAddress("psi_shifted_S", &m_psi_shifted_S);
        EventPlaneInfo->SetBranchAddress("psi_shifted_N", &m_psi_shifted_N);
        EventPlaneInfo->SetBranchAddress("psi_NS", &m_psi_NS);
        EventPlaneInfo->SetBranchAddress("psi_S", &m_psi_S);
        EventPlaneInfo->SetBranchAddress("psi_N", &m_psi_N);
        int nentries_EventPlaneInfo = EventPlaneInfo->GetEntries();
        std::cout << "Number of entries in EventPlaneInfo: " << nentries_EventPlaneInfo << std::endl;

    // TTree Init done ------------------------------------------------

    std::cout << "PlotTrees: Processing input file..." << std::endl;

    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout->Branch("event_id", &global_event_id, "event_id/I");
    tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout->Branch("centrality", &centrality, "centrality/I");
    float psi2_NS = -999;
    float psi2_N = -999;
    float psi2_S = -999;
    float psi2_NS_raw = -999;
    float psi2_N_raw = -999;
    float psi2_S_raw = -999;
    tout->Branch("psi2_NS", &psi2_NS, "psi2_NS/F");
    tout->Branch("psi2_N", &psi2_N, "psi2_N/F");
    tout->Branch("psi2_S", &psi2_S, "psi2_S/F");
    tout->Branch("psi2_NS_raw", &psi2_NS_raw, "psi2_NS_raw/F");
    tout->Branch("psi2_N_raw", &psi2_N_raw, "psi2_N_raw/F");
    tout->Branch("psi2_S_raw", &psi2_S_raw, "psi2_S_raw/F");
    for (int i = 0; i < nentries_EventTree; ++i) {

        if (i % 10000 == 0) {
            std::cout << "Processing entry " << i << " of " << nentries_EventTree << std::endl;
        }

        EventTree->GetEntry(i);
        EventPlaneInfo->GetEntry(i);

        if ( EventPlaneInfo_entry != global_event_id ){
            std::cerr << "Error: EventPlaneInfo_entry does not match global_event_id at entry " << i << std::endl;
            continue;
        }


        if ( m_psi_shifted_NS->size() < 1 || m_psi_shifted_S->size() < 1 || m_psi_shifted_N->size() < 1 ) {
            std::cerr << "Error: Not enough entries in m_psi_shifted_NS, m_psi_shifted_S, or m_psi_shifted_N at entry " << i << std::endl;
            continue;
        }
        psi2_NS = m_psi_shifted_NS->at(0);
        psi2_N = m_psi_shifted_N->at(0);
        psi2_S = m_psi_shifted_S->at(0);
        if ( m_psi_NS->size() > 0 && m_psi_S->size() > 0 && m_psi_N->size() > 0 ) {
            std::cerr << "Error: Not enough entries in m_psi_NS, m_psi_S, or m_psi_N at entry " << i << std::endl;
            psi2_NS_raw = m_psi_NS->at(0);
            psi2_N_raw = m_psi_N->at(0);
            psi2_S_raw = m_psi_S->at(0);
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
