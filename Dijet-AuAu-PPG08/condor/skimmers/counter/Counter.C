#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

void Counter( 
    const std::string &input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/datav2/AnaTree_new_newcdbtag_v007-00054263-00000.root",
    const std::string &output_file = "output_Counter.root"
) 
{
    
    int run = -1, segment = -1;
    // Extract from the filename part only
    const std::string filename = input_file.substr(input_file.find_last_of('/') + 1);

    // Assumes filename contains -<run>-<segment>.root
    if (std::sscanf(filename.c_str(), "AnaTree_new_newcdbtag_v007-%d-%d.root", &run, &segment) == 2) {
        std::cout << "Run: " << run << ", Segment: " << segment << "\n";
    } else {
        std::cerr << "Failed to parse run and segment from filename.\n";
    }


    // OPEN and init -------------------------------------------
        std::cout << "PlotTrees: Starting with input file: " << input_file << std::endl;
        auto fin = TFile::Open(input_file.c_str(), "READ");
        if (!fin || !fin->IsOpen()) {
            std::cerr << "Error: Could not open input file: " << input_file << std::endl;
            exit(-1);
        }
        
    // OPEN and init done -------------------------------------------

    // TTree Init ------------------------------------------------
        auto t = (TTree*)fin->Get("T");
        if (!t) {
            std::cerr << "Error: Could not find tree T in the input file." << std::endl;
            exit(-1);
        }
        int global_event_id = -1;
        float zvrtx;
        int centrality;
        t->SetBranchAddress("event_id", &global_event_id);
        t->SetBranchAddress("zvrtx", &zvrtx);
        t->SetBranchAddress("centrality", &centrality);
        std::vector<float> * jet_pT_Sub1 = 0;
        std::vector<float> * jet_eta_Sub1 = 0;
        std::vector<float> * jet_phi_Sub1 = 0;
        std::vector<float> * jet_energy_Sub1 = 0;
        t->SetBranchAddress("jet_pT_Sub1", &jet_pT_Sub1);
        t->SetBranchAddress("jet_eta_Sub1", &jet_eta_Sub1);
        t->SetBranchAddress("jet_phi_Sub1", &jet_phi_Sub1); 
        t->SetBranchAddress("jet_energy_Sub1", &jet_energy_Sub1);
        int nentries = t->GetEntries();
        std::cout << "Number of entries in T: " << nentries << std::endl;

    // TTree Init done ------------------------------------------------


    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout->Branch("event_id", &global_event_id, "event_id/I");
    tout->Branch("run", &run, "run/I");
    tout->Branch("segment", &segment, "segment/I");
    tout->Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout->Branch("centrality", &centrality, "centrality/I");
    float lead_jet_pT = 0.0;
    tout->Branch("lead_jet_pT", &lead_jet_pT, "lead_jet_pT/F");

    for (int i = 0; i < nentries; ++i) {

        if (i % 10000 == 0) {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }

        t->GetEntry(i);
        lead_jet_pT = 0.0;
        for (size_t j = 0; j < jet_pT_Sub1->size(); ++j) {
            if(jet_energy_Sub1->at(j) > 0) { // Only consider jets with positive energy
                if (jet_pT_Sub1->at(j) > lead_jet_pT) {
                    lead_jet_pT = jet_pT_Sub1->at(j);
                }
            }
        }

        
        // Fill the output tree
        tout->Fill();
        

    } // End of event loop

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
