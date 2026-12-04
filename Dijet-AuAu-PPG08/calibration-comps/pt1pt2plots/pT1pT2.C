// #include <sPhenixStyle.C>

// #include <iostream>
// #include <string>
// #include <cstdio>

// void CompJetYeild(
//     const std::string & input_file = "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_newcalibv3/2024.root",
//     const std::string & output_file = "dummy.root",
//     const float CALIB_SCALE = 0.056
// )
// {
    
//     // silence warnings
//     gErrorIgnoreLevel = kWarning;

//     SetsPhenixStyle();
//     TH1::SetDefaultSumw2();
//     TH2::SetDefaultSumw2();
//     gStyle->SetOptStat(0);
//     gStyle->SetOptTitle(0);
//     gStyle->SetPalette(kBird);

//     // OPEN and init -------------------------------------------
//     std::cout << "pT1pT2: Starting with input file: " << input_file << std::endl;
//     auto fin = TFile::Open(input_file.c_str(), "READ");
//     if (!fin || !fin->IsOpen()) 
//     {
//         std::cerr << "Error: Could not open input file: " << input_file << std::endl;
//         exit(-1);
//     }
    
//     auto t = (TTree*)fin->Get("T");
//     if (!t) 
//     {
//         std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
//         exit(-1);
//     }
    
//     int event_id, centrality;
//     float zvrtx;
//     std::vector< float > * jet_pT_Sub1 = 0;
//     std::vector< float > * jet_eta_Sub1 = 0;
//     std::vector< float > * jet_phi_Sub1 = 0;
//     std::vector< float > * jet_energy_Sub1 = 0;
//     std::vector< float > * jet_energy_hcalin_Sub1 = 0;
//     std::vector< float > * jet_energy_hcalout_Sub1 = 0;
//     std::vector< float > * jet_energy_cemc_Sub1 = 0;
    
//     t->SetBranchAddress("event_id", &event_id);
//     t->SetBranchAddress("zvrtx", &zvrtx);
//     t->SetBranchAddress("centrality", &centrality);
   
//     t->SetBranchAddress("jet_pT_Sub1", &jet_pT_Sub1);
//     t->SetBranchAddress("jet_eta_Sub1", &jet_eta_Sub1);
//     t->SetBranchAddress("jet_phi_Sub1", &jet_phi_Sub1);
//     t->SetBranchAddress("jet_energy_Sub1", &jet_energy_Sub1);
//     t->SetBranchAddress("jet_energy_hcalin_Sub1", &jet_energy_hcalin_Sub1);
//     t->SetBranchAddress("jet_energy_hcalout_Sub1", &jet_energy_hcalout_Sub1);
//     t->SetBranchAddress("jet_energy_cemc_Sub1", &jet_energy_cemc_Sub1);
        
//     int nentries = t->GetEntries();
//     std::cout << "Number of entries in tree T: " << nentries << std::endl;

//     // TTree Init done ------------------------------------------------
      
//     std::cout << "dPhiEtaCuts: Processing input file..." << std::endl;
    
//     // Histograms ---------------------------------------------
//     const float CentBins[] = {0, 10, 30, 50, 90};
//     const int nCentBins = sizeof(CentBins) / sizeof(CentBins[0]) - 1;

//     const float PtBins[] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 }; 
//     const int nPtBins = sizeof(PtBins) / sizeof(PtBins[0]) - 1;

//     const std::pair<float, float>  pT1_range = std::make_pair(20.9, 51.8);
//     const std::pair<float, float>  pT2_range = std::make_pair(8.4, 51.8);

//     auto h1_cent = new TH1F("h1_cent", "h1_cent", nCentBins, CentBins);
//     auto h2_cent_pt1 = new TH2F("h2_cent_pt1", "h2_cent_pt1", nCentBins, CentBins, nPtBins, PtBins);
//     auto h2_cent_pt2 = new TH2F("h2_cent_pt2", "h2_cent_pt2", nCentBins, CentBins, nPtBins, PtBins);
//     auto h2_cent_pt = new TH2F("h2_cent_pt", "h2_cent_pt", nCentBins, CentBins, nPtBins, PtBins);
    
//     // counters
//     float nLeads[nCentBins] = {0};
//     float nExclusivePairs[nCentBins] = {0};
//     float nInclusivePairs[nCentBins] = {0};
//     float nJets[nCentBins] = {0};
//     float nEvents[nCentBins] = {0};
//     auto h1_nleads = new TH1F("h1_nleads", "h1_nleads", nCentBins, CentBins);
//     auto h1_nexclusive = new TH1F("h1_nexclusive", "h1_nexclusive", nCentBins, CentBins);
//     auto h1_ninclusive = new TH1F("h1_ninclusive", "h1_ninclusive", nCentBins, CentBins);
//     auto h1_njets = new TH1F("h1_njets", "h1_njets", nCentBins, CentBins);
//     auto h1_nevents = new TH1F("h1_nevents", "h1_nevents", nCentBins, CentBins); 

//     const float EnergyScale = ( 1.0 - CALIB_SCALE );
//     auto h1_energyscale = new TH1F("h1_energyscale", "h1_energyscale", 1, 0, 1);
//     h1_energyscale->SetBinContent(1, EnergyScale);

//     // TTree processing -------------------------------------
//     std::cout << "Starting event loop..." << std::endl;
//     for (int i = 0; i < nentries; ++i) 
//     {

//         if (i % 10000 == 0) 
//         {
//             std::cout << "Processing entry " << i << " of " << nentries << std::endl;
//         }

//         t->GetEntry(i);

//         int cent_bin = h1_cent->FindBin(centrality) - 1;
//         h1_cent->Fill(centrality);
//         if ( cent_bin < 0 || cent_bin >= nCentBins )
//         {
//             continue; // Skip events with out-of-range centrality
//         }

//         std::vector< float > jet_pT = {};
//         for ( int ij = 0; ij < jet_pT_Sub1->size(); ++ij )
//         {
//             // check if energy is negative
//             if ( jet_energy_Sub1-> at(ij) < 0 )
//             {
//                 continue;
//             }

//             float this_pt = jet_pT_Sub1->at(ij);
//             float this_en = jet_energy_Sub1->at(ij);
//             float this_en_cemc = jet_energy_cemc_Sub1->at(ij);
//             float this_cemc_frac = this_en_cemc / this_en;

//             float this_scaled_pt = this_pt * EnergyScale;

//             if( this_scaled_pt < PtBins[0] || this_scaled_pt >= PtBins[nPtBins] )
//             {
//                 continue; // skip jets below 8 GeV after scaling
//             }
//             jet_pT.push_back( this_scaled_pt );
//             h2_cent_pt->Fill( centrality, this_scaled_pt );

//         }

//         int njets = jet_pT.size();
//         if ( njets < 1 )
//         {
//             continue; // Skip events with no jets
//         }
//         nJets[cent_bin] += njets;
//         nEvents[cent_bin] += 1.0;

//         // sort jets by pT
//         std::sort( jet_pT.begin(), jet_pT.end() , std::greater<float>() );
//         bool has_lead = ( jet_pT.at(0) >= pT1_range.first && jet_pT.at(0) < pT1_range.second );
//         if ( !has_lead )
//         {
//             continue; // Skip events without a leading jet in the desired range
//         }
//         nLeads[cent_bin] += 1.0;
//         h2_cent_pt1->Fill( centrality, jet_pT.at(0) );

//         for ( int ij = 1; ij < jet_pT.size(); ++ij )
//         {
//             bool accept_sub = ( jet_pT.at(ij) >= pT2_range.first && jet_pT.at(ij) < pT2_range.second );
//             if ( !accept_sub )
//             {
//                 continue; // Skip subleading jets outside the desired range
//             }


//             if ( ij == 1 )
//             { // exclusive case 
//                 nExclusivePairs[cent_bin] += 1.0;
//             }
        
//             nInclusivePairs[cent_bin] += 1.0;
//             h2_cent_pt2->Fill( centrality, jet_pT.at(ij) );
            
//         }
        
//     } // End of event loop

//     // fill event counters
//     for ( int ic = 0; ic < nCentBins; ++ic )
//     {
//         h1_nleads->SetBinContent( ic+1, nLeads[ic] );
//         h1_nexclusive->SetBinContent( ic+1, nExclusivePairs[ic] );
//         h1_ninclusive->SetBinContent( ic+1, nInclusivePairs[ic] );
//         h1_njets->SetBinContent( ic+1, nJets[ic] );
//         h1_nevents->SetBinContent( ic+1, nEvents[ic] );
//     }
//     std::cout << "Event loop completed." << std::endl;
//     std::cout << "Summary:" << std::endl;
//     for ( int ic = 0; ic < nCentBins; ++ic )
//     {
//         std::cout << "Centrality bin " << ic << " (" << CentBins[ic] << "-" << CentBins[ic+1] << "%): "
//                   << "nLeads = " << nLeads[ic]
//                   << ", nExclusivePairs = " << nExclusivePairs[ic]
//                   << ", nInclusivePairs = " << nInclusivePairs[ic]
//                   << ", nJets = " << nJets[ic]
//                   << ", nEvents = " << nEvents[ic]
//                   << std::endl;
//     }

//     // Save histograms --------------------------------------
//     auto fout = TFile::Open(output_file.c_str(), "RECREATE");   
//     fout->cd();
//     h1_cent->Write();
//     h2_cent_pt1->Write();
//     h2_cent_pt2->Write();
//     h2_cent_pt->Write();
//     h1_nleads->Write();
//     h1_nexclusive->Write();
//     h1_ninclusive->Write();
//     h1_njets->Write();
//     h1_nevents->Write();
//     h1_energyscale->Write();
//     fout->Close();

//     std::cout << "Finished processing " << nentries << " entries." << std::endl;
  
//     // END ---------------------------------------------------------
//     fin->Close();
//     std::cout << "PlotTrees: Finished processing input file." << std::endl;
       
//     return;

// }

#include "plottingDefs.h"

doEtaCut = true;
doNegEnergyCut = true;
jetParameter = 0.3;

void CompJetYeild(
    const std::string & input_file,
    const std::string & output_file,
    const float CALIB_SCALE
)
{

    ROOT::EnableImplicitMT();
    
    // OPEN and init -------------------------------------------
    std::cout << "pT1pT2: Starting with input file: " << input_file << std::endl;
    auto fin = TFile::Open(input_file.c_str(), "READ");
    if (!fin || !fin->IsOpen()) 
    {
        std::cerr << "Error: Could not open input file: " << input_file << std::endl;
        exit(-1);
    }
    
    auto t = (TTree*)fin->Get("T");
    if (!t) 
    {
        std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
        exit(-1);
    }
    
    int event_id, centrality;
    float zvrtx;
    std::vector< float > * jet_pT_Sub1 = 0;
    std::vector< float > * jet_eta_Sub1 = 0;
    std::vector< float > * jet_phi_Sub1 = 0;
    std::vector< float > * jet_energy_Sub1 = 0;
    std::vector< float > * jet_energy_hcalin_Sub1 = 0;
    std::vector< float > * jet_energy_hcalout_Sub1 = 0;
    std::vector< float > * jet_energy_cemc_Sub1 = 0;
    
    t->SetBranchAddress("event_id", &event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("jet_pT_Sub1", &jet_pT_Sub1);
    t->SetBranchAddress("jet_eta_Sub1", &jet_eta_Sub1);
    t->SetBranchAddress("jet_phi_Sub1", &jet_phi_Sub1);
    t->SetBranchAddress("jet_energy_Sub1", &jet_energy_Sub1);
    t->SetBranchAddress("jet_energy_hcalin_Sub1", &jet_energy_hcalin_Sub1);
    t->SetBranchAddress("jet_energy_hcalout_Sub1", &jet_energy_hcalout_Sub1);
    t->SetBranchAddress("jet_energy_cemc_Sub1", &jet_energy_cemc_Sub1);
        
    int nentries = t->GetEntries();
    std::cout << "Number of entries in tree T: " << nentries << std::endl;
    // TTree Init done ------------------------------------------------
      
    
    // Histograms ---------------------------------------------
    auto h1_cent = new TH1F("h1_cent", "h1_cent", nCentBins, CentBins);
    auto h2_cent_pt1 = new TH2F("h2_cent_pt1", "h2_cent_pt1", nCentBins, CentBins, nPtBins, PtBins);
    auto h2_cent_pt2 = new TH2F("h2_cent_pt2", "h2_cent_pt2", nCentBins, CentBins, nPtBins, PtBins);
    auto h2_cent_pt = new TH2F("h2_cent_pt", "h2_cent_pt", nCentBins, CentBins, nPtBins, PtBins);
    
    // counters
    float nLeads[nCentBins] = {0};
    float nExclusivePairs[nCentBins] = {0};
    float nInclusivePairs[nCentBins] = {0};
    float nJets[nCentBins] = {0};
    float nEvents[nCentBins] = {0};
    auto h1_nleads = new TH1F("h1_nleads", "h1_nleads", nCentBins, CentBins);
    auto h1_nexclusive = new TH1F("h1_nexclusive", "h1_nexclusive", nCentBins, CentBins);
    auto h1_ninclusive = new TH1F("h1_ninclusive", "h1_ninclusive", nCentBins, CentBins);
    auto h1_njets = new TH1F("h1_njets", "h1_njets", nCentBins, CentBins);
    auto h1_nevents = new TH1F("h1_nevents", "h1_nevents", nCentBins, CentBins); 

    const float EnergyScale = ( 1.0 - CALIB_SCALE );
    auto h1_energyscale = new TH1F("h1_energyscale", "h1_energyscale", 1, 0, 1);
    h1_energyscale->SetBinContent(1, EnergyScale);

    // TTree processing -------------------------------------
    std::cout << "Starting event loop..." << std::endl;
    for (int i = 0; i < nentries; ++i) 
    {

        if (i % 10000 == 0) 
        {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }

        t->GetEntry(i);

        int cent_bin = h1_cent->FindBin(centrality) - 1;
        h1_cent->Fill(centrality);
        if ( cent_bin < 0 || cent_bin >= nCentBins )
        {
            continue; // Skip events with out-of-range centrality
        }

        std::vector< float > jet_pT = {};
        for ( int ij = 0; ij < jet_pT_Sub1->size(); ++ij )
        {
            float this_pt = jet_pT_Sub1->at(ij);
            float this_en = jet_energy_Sub1->at(ij);
            float this_en_cemc = jet_energy_cemc_Sub1->at(ij);
            float this_cemc_frac = this_en_cemc / this_en;
            float this_eta = jet_eta_Sub1->at(ij);
            float this_scaled_pt = this_pt * EnergyScale;

            if ( accept_jet( this_eta, zvrtx, this_scaled_pt, this_en ) )
            {
                jet_pT.push_back( this_scaled_pt );
                h2_cent_pt->Fill( centrality, this_scaled_pt );
            }
        }

        int njets = jet_pT.size();
        if ( njets < 1 )
        {
            continue; // Skip events with no jets
        }
        nJets[cent_bin] += njets;
        nEvents[cent_bin] += 1.0;

        // sort jets by pT
        std::sort( jet_pT.begin(), jet_pT.end() , std::greater<float>() );
        bool has_lead = ( jet_pT.at(0) >= pT1_range.first && jet_pT.at(0) < pT1_range.second );
        if ( !has_lead )
        {
            continue; // Skip events without a leading jet in the desired range
        }
        nLeads[cent_bin] += 1.0;
        h2_cent_pt1->Fill( centrality, jet_pT.at(0) );

        for ( int ij = 1; ij < jet_pT.size(); ++ij )
        {
            bool accept_sub = ( jet_pT.at(ij) >= pT2_range.first && jet_pT.at(ij) < pT2_range.second );
            if ( !accept_sub )
            {
                continue; // Skip subleading jets outside the desired range
            }


            if ( ij == 1 )
            { // exclusive case 
                nExclusivePairs[cent_bin] += 1.0;
            }
        
            nInclusivePairs[cent_bin] += 1.0;
            h2_cent_pt2->Fill( centrality, jet_pT.at(ij) );
            
        }
        
    } // End of event loop

    // fill event counters
    for ( int ic = 0; ic < nCentBins; ++ic )
    {
        h1_nleads->SetBinContent( ic+1, nLeads[ic] );
        h1_nexclusive->SetBinContent( ic+1, nExclusivePairs[ic] );
        h1_ninclusive->SetBinContent( ic+1, nInclusivePairs[ic] );
        h1_njets->SetBinContent( ic+1, nJets[ic] );
        h1_nevents->SetBinContent( ic+1, nEvents[ic] );
    }
    std::cout << "Event loop completed." << std::endl;
    std::cout << "Summary:" << std::endl;
    for ( int ic = 0; ic < nCentBins; ++ic )
    {
        std::cout << "Centrality bin " << ic << " (" << CentBins[ic] << "-" << CentBins[ic+1] << "%): "
                  << "nLeads = " << nLeads[ic]
                  << ", nExclusivePairs = " << nExclusivePairs[ic]
                  << ", nInclusivePairs = " << nInclusivePairs[ic]
                  << ", nJets = " << nJets[ic]
                  << ", nEvents = " << nEvents[ic]
                  << std::endl;
    }

    // Save histograms --------------------------------------
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");   
    fout->cd();
    h1_cent->Write();
    h2_cent_pt1->Write();
    h2_cent_pt2->Write();
    h2_cent_pt->Write();
    h1_nleads->Write();
    h1_nexclusive->Write();
    h1_ninclusive->Write();
    h1_njets->Write();
    h1_nevents->Write();
    h1_energyscale->Write();
    fout->Close();

    std::cout << "Finished processing " << nentries << " entries." << std::endl;
  
    // END ---------------------------------------------------------
    fin->Close();
    std::cout << "PlotTrees: Finished processing input file." << std::endl;
       
    ROOT::DisableImplicitMT();
    return;

}



int pT1pT2()
{

    setStyle();
    std::vector < std::string > files = {
        // "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_oldcalibv3/2024.root",
        "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_oldcalibv3/2024.root",
        // "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_newcalibv3/2024.root"
    };
    std::vector < std::string > outfiles = {
        // "pT1pT2_old.root",
        "pT1pT2_old_scaled.root",
        // "pT1pT2_new.root"
    };
    std::vector < float > scales = {
        // 0.0,
        0.146,
        // 0.0
    };

    for ( int i = 0; i < files.size(); ++i )
    {
        std::cout << "----------------------------------------" << std::endl;
        std::cout << "Running pT1pT2 for calibration set " << i+1 << " of " << files.size() << std::endl;
        std::cout << "Input file: " << files[i] << std::endl;
        std::cout << "Output file: " << outfiles[i] << std::endl;
        std::cout << "Calibration scale: " << scales[i] << std::endl;
        CompJetYeild( files[i], outfiles[i], scales[i] );
        std::cout << "----------------------------------------\n\n" << std::endl;
    }
   
    return 0;
}