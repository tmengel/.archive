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

const float SUBLEAD_PT_CUT = 7.0; // GeV
const float LEADING_PT_MIN = 20.0; // GeV
const float LEADING_PT_MAX = 35.0; // GeV

void Skimmer( 
    const std::string &input_file = "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees/TREE_JET_v13_20_new_ProdA_2024-00000030.root",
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

        auto t = (TTree*)fin->Get("ttree");
        if (!t) {
            std::cerr << "Error: Could not find tree 'ttree' in the input file." << std::endl;
            exit(-1);
        }

        int centrality, minbias;
        float truth_vertex_z, mbd_vertex_z;
        std::vector <float> * truth_jet_pt_3 = 0;
        std::vector <float> * truth_jet_eta_3 = 0;
        std::vector <float> * truth_jet_phi_3 = 0;
        std::vector <float> * jet_pt_3_sub = 0;
        std::vector <float> * jet_e_3_sub = 0;
        std::vector <float> * jet_eta_3_sub = 0;
        std::vector <float> * jet_phi_3_sub = 0;
        t -> SetBranchAddress("centrality", &centrality);
        t -> SetBranchAddress("minbias", &minbias);
        t -> SetBranchAddress("truth_vertex_z", &truth_vertex_z);
        t -> SetBranchAddress("mbd_vertex_z", &mbd_vertex_z);
        t -> SetBranchAddress("truth_jet_pt_3", &truth_jet_pt_3);
        t -> SetBranchAddress("truth_jet_eta_3", &truth_jet_eta_3);
        t -> SetBranchAddress("truth_jet_phi_3", &truth_jet_phi_3);
        t -> SetBranchAddress("jet_pt_3_sub", &jet_pt_3_sub);
        t -> SetBranchAddress("jet_e_3_sub", &jet_e_3_sub);
        t -> SetBranchAddress("jet_eta_3_sub", &jet_eta_3_sub);
        t -> SetBranchAddress("jet_phi_3_sub", &jet_phi_3_sub);
        int nentries = t->GetEntries();
        std::cout << "Number of entries in tree t: " << nentries << std::endl;


    // TTree Init done ------------------------------------------------

    std::cout << "Skimmer: Processing input file..." << std::endl;

    // Output and init -------------------------------------------
        auto fout = TFile::Open(output_file.c_str(), "RECREATE");
        auto tout = new TTree("T", "T");
        int global_event_id = -1;
        tout -> Branch("event_id", &global_event_id, "event_id/I");
        tout -> Branch("zvrtx", &mbd_vertex_z, "zvrtx/F");
        tout -> Branch("centrality", &centrality, "centrality/I");
        float leading_jet_pT = -1;
        float leading_jet_eta = -1;
        float leading_jet_phi = -1;
        float leading_jet_pT_truth = -1;
        float leading_jet_eta_truth = -1;
        float leading_jet_phi_truth = -1;
        std::vector< float > sublead_jet_pT{};
        std::vector< float > sublead_jet_eta{};
        std::vector< float > sublead_jet_phi{};
        std::vector< float > sublead_jet_pT_truth{};
        std::vector< float > sublead_jet_eta_truth{};
        std::vector< float > sublead_jet_phi_truth{};
        std::vector< float > deta {};
        std::vector< float > dphi {};
        std::vector< float > xj {};

        tout -> Branch("leading_jet_pT", &leading_jet_pT, "leading_jet_pT/F");
        tout -> Branch("leading_jet_eta", &leading_jet_eta, "leading_jet_eta/F");
        tout -> Branch("leading_jet_phi", &leading_jet_phi, "leading_jet_phi/F");
        tout -> Branch("leading_jet_pT_truth", &leading_jet_pT_truth, "leading_jet_pT_truth/F");
        tout -> Branch("leading_jet_eta_truth", &leading_jet_eta_truth, "leading_jet_eta_truth/F");
        tout -> Branch("leading_jet_phi_truth", &leading_jet_phi_truth, "leading_jet_phi_truth/F");
        tout -> Branch("sublead_jet_pT", &sublead_jet_pT);
        tout -> Branch("sublead_jet_eta", &sublead_jet_eta);
        tout -> Branch("sublead_jet_phi", &sublead_jet_phi);
        tout -> Branch("sublead_jet_pT_truth", &sublead_jet_pT_truth);
        tout -> Branch("sublead_jet_eta_truth", &sublead_jet_eta_truth);
        tout -> Branch("sublead_jet_phi_truth", &sublead_jet_phi_truth);
        tout -> Branch("deta", &deta);
        tout -> Branch("dphi", &dphi);
        tout -> Branch("xj", &xj);
        
    // Output and init done -------------------------------------------

    // TTree processing -------------------------------------
    std::cout << "Starting event loop..." << std::endl;
    int nAcceptedEvents = 0;
    for (int i = 0; i < nentries; ++i) 
    {

        if (i % 100000 == 0) 
        {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }

        t->GetEntry(i);

        global_event_id = i; // Set the event ID to the current entry number
        if ( minbias != 1 )
        {
            continue; // Skip events that are not minbias
        }

        if ( std::fabs(mbd_vertex_z) > 60.0 )
        { // Skip events with vertex z outside the range
            continue;
        }


        // Find leading and subleading jets
        leading_jet_pT = -1;
        leading_jet_eta = -1;
        leading_jet_phi = -1;
        leading_jet_pT_truth = -1;
        leading_jet_eta_truth = -1;
        leading_jet_phi_truth = -1;
        sublead_jet_pT.clear();
        sublead_jet_eta.clear();
        sublead_jet_phi.clear();
        sublead_jet_pT_truth.clear();
        sublead_jet_eta_truth.clear();
        sublead_jet_phi_truth.clear();
        deta.clear();
        dphi.clear();
        xj.clear();

        

        for (unsigned int ijet = 0; ijet < jet_e_3_sub->size(); ++ijet) 
        {

            if ( jet_e_3_sub->at(ijet) < 0.0 ) 
            { // Skip jets with negative energy
                continue;
            }


            if ( jet_pt_3_sub->at(ijet) < SUBLEAD_PT_CUT ) 
            { // Skip jets below the subleading pT cut
                continue;
            }
             
            
            // int centrality, minbias;
            if ( is_bad_jet_eta( jet_eta_3_sub->at(ijet), mbd_vertex_z, 0.3 ) ) 
            {  // Apply eta cut
                continue; 
            } 
            

            if ( jet_pt_3_sub->at(ijet) > leading_jet_pT ) 
            { // Update leading jets
                if ( leading_jet_pT > 0) 
                { // lead jet is already assigned
                    sublead_jet_pT.push_back( leading_jet_pT );
                    sublead_jet_eta.push_back( leading_jet_eta );
                    sublead_jet_phi.push_back( leading_jet_phi );
                }
                // Update leading jet
                leading_jet_pT = jet_pt_3_sub->at(ijet);
                leading_jet_eta = jet_eta_3_sub->at(ijet);
                leading_jet_phi = jet_phi_3_sub->at(ijet);
            } 
            else if ( jet_pt_3_sub->at(ijet) < leading_jet_pT) 
            { // This jet is a candidate for subleading jets
                sublead_jet_pT.push_back( jet_pt_3_sub->at(ijet) );
                sublead_jet_eta.push_back( jet_eta_3_sub->at(ijet) );
                sublead_jet_phi.push_back( jet_phi_3_sub->at(ijet) );
            } // end of leading/subleading jet selection
        
        }// End of jet loop


        if ( leading_jet_pT < LEADING_PT_MIN || leading_jet_pT > LEADING_PT_MAX )
        { // Skip events with leading jet pT outside the defined range
            continue;
        }
        
       
        // now truth match all accepted jets
        float dR_lead = 999.0;
        const float dR_threshold = 1.5*0.3; // dR threshold for truth matching
        for (unsigned int ijet = 0; ijet < truth_jet_pt_3->size(); ++ijet) 
        {
            float dphi = leading_jet_phi - truth_jet_phi_3->at(ijet);
            if (dphi > TMath::Pi()) 
            { 
                dphi -= 2 * TMath::Pi(); 
            }
            if (dphi < -TMath::Pi()) 
            { 
                dphi += 2 * TMath::Pi(); 
            }
            float deta = leading_jet_eta - truth_jet_eta_3->at(ijet);
            float dR = sqrt(deta*deta + dphi*dphi);
            if (dR < dR_lead && dR < dR_threshold) 
            {
                dR_lead = dR;
                leading_jet_pT_truth = truth_jet_pt_3->at(ijet);
                leading_jet_eta_truth = truth_jet_eta_3->at(ijet);
                leading_jet_phi_truth = truth_jet_phi_3->at(ijet);
            }
        }

        for (unsigned int isub = 0; isub < sublead_jet_pT.size(); ++isub) 
        {
            float dR_sublead = 999.0;
            bool is_truth_matched = false;
            for (unsigned int ijet = 0; ijet < truth_jet_pt_3->size(); ++ijet)
            {
                float dphi = sublead_jet_phi[isub] - truth_jet_phi_3->at(ijet);
                if (dphi > TMath::Pi()) 
                { 
                    dphi -= 2 * TMath::Pi(); 
                }
                if (dphi < -TMath::Pi()) 
                { 
                    dphi += 2 * TMath::Pi(); 
                }
                float deta = sublead_jet_eta[isub] - truth_jet_eta_3->at(ijet);
                float dR = sqrt(deta*deta + dphi*dphi);
                if (dR < dR_sublead && dR < dR_threshold) 
                {
                    dR_sublead = dR;
                    is_truth_matched = true;
                    sublead_jet_pT_truth.push_back(truth_jet_pt_3->at(ijet));
                    sublead_jet_eta_truth.push_back(truth_jet_eta_3->at(ijet));
                    sublead_jet_phi_truth.push_back(truth_jet_phi_3->at(ijet));
                }
            }
            if (!is_truth_matched)
            {  // If no truth match found, push -1 for truth values
                sublead_jet_pT_truth.push_back(-1);
                sublead_jet_eta_truth.push_back(-1);
                sublead_jet_phi_truth.push_back(-1);
            }
        } // End of subleading jet truth matching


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

    std::cout << "Finished processing " << nentries << " entries." << std::endl;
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
