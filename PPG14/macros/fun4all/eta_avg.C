#ifndef _TREE_SKIMMER_C_
#define _TREE_SKIMMER_C_

#include <AnaUtils.h>
#include <cppBash.h>
#include <jetbase/Jetv2.h>

R__LOAD_LIBRARY( libmyana.so )
R__LOAD_LIBRARY( libjetbase.so )

int eta_avg( 
    const std::string & input_file = "/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr03/54264/anatree__CALOFITTING_run2auau_ana509_2024p022_v001-00054264-00000.root",
    const std::string & output_file = "test.root",
    const float MAX_ABS_ZVRTX = 100.0f
)
{
    std::cout << "Starting tree_skimmer()" << std::endl;
    std::cout << "\tInput file: " << input_file << std::endl;   
    std::cout << "\tOutput file: " << output_file << std::endl;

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
    
    
    // calorimeter towers
    float cemc_E[n_eta][n_phi];
    float cemc_sub1_E[n_eta][n_phi];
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

    float hcalin_E[n_eta][n_phi];
    float hcalin_sub1_E[n_eta][n_phi];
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

    float hcalout_E[n_eta][n_phi] ;
    float hcalout_sub1_E[n_eta][n_phi];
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

   
    std::cout << "Input file and trees successfully initialized." << std::endl;
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    
    float cemc_eta_corr[n_eta], hcalin_eta_corr[n_eta], hcalout_eta_corr[n_eta];
    tout -> Branch("cemc_eta_corr", cemc_eta_corr, Form("cemc_eta_corr[%d]/F", n_eta) );
    tout -> Branch("hcalin_eta_corr", hcalin_eta_corr, Form("hcalin_eta_corr[%d]/F", n_eta) );
    tout -> Branch("hcalout_eta_corr", hcalout_eta_corr, Form("hcalout_eta_corr[%d]/F", n_eta) );

    float cemc_avg_E[n_eta], hcalin_avg_E[n_eta], hcalout_avg_E[n_eta];
    tout -> Branch("cemc_avg_E", cemc_avg_E, Form("cemc_avg_E[%d]/F", n_eta) );
    tout -> Branch("hcalin_avg_E", hcalin_avg_E, Form("hcalin_avg_E[%d]/F", n_eta) );
    tout -> Branch("hcalout_avg_E", hcalout_avg_E, Form("hcalout_avg_E[%d]/F", n_eta) );   
    
    float cemc_avg_E_sub1[n_eta], hcalin_avg_E_sub1[n_eta], hcalout_avg_E_sub1[n_eta];
    tout -> Branch("cemc_avg_E_sub1", cemc_avg_E_sub1, Form("cemc_avg_E_sub1[%d]/F", n_eta) );
    tout -> Branch("hcalin_avg_E_sub1", hcalin_avg_E_sub1, Form("hcalin_avg_E_sub1[%d]/F", n_eta) );
    tout -> Branch("hcalout_avg_E_sub1", hcalout_avg_E_sub1, Form("hcalout_avg_E_sub1[%d]/F", n_eta) );

    float cemc_avg_E_subrho[n_eta], hcalin_avg_E_subrho[n_eta], hcalout_avg_E_subrho[n_eta];
    tout -> Branch("cemc_avg_E_subrho", cemc_avg_E_subrho, Form("cemc_avg_E_subrho[%d]/F", n_eta) );
    tout -> Branch("hcalin_avg_E_subrho", hcalin_avg_E_subrho, Form("hcalin_avg_E_subrho[%d]/F", n_eta) );
    tout -> Branch("hcalout_avg_E_subrho", hcalout_avg_E_subrho, Form("hcalout_avg_E_subrho[%d]/F", n_eta) );

    float cemc_avg_eT[n_eta], hcalin_avg_eT[n_eta], hcalout_avg_eT[n_eta];
    tout -> Branch("cemc_avg_eT", cemc_avg_eT, Form("cemc_avg_eT[%d]/F", n_eta) );
    tout -> Branch("hcalin_avg_eT", hcalin_avg_eT, Form("hcalin_avg_eT[%d]/F", n_eta) );
    tout -> Branch("hcalout_avg_eT", hcalout_avg_eT, Form("hcalout_avg_eT[%d]/F", n_eta) );
    
    int n_cemc_towers[n_eta], n_hcalin_towers[n_eta], n_hcalout_towers[n_eta];
    tout -> Branch("n_cemc_towers", n_cemc_towers, Form("n_cemc_towers[%d]/I", n_eta) );
    tout -> Branch("n_hcalin_towers", n_hcalin_towers, Form("n_hcalin_towers[%d]/I", n_eta) );
    tout -> Branch("n_hcalout_towers", n_hcalout_towers, Form("n_hcalout_towers[%d]/I", n_eta) );

    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    tout -> Branch("sum_eT_all", &sum_eT_all, "sum_eT_all/F");

    tout -> Branch("rhoM_cemc", &rhoM_cemc, "rhoM_cemc/F");
    tout -> Branch("rhoM_hcalin", &rhoM_hcalin, "rhoM_hcalin/F");
    tout -> Branch("rhoM_hcalout", &rhoM_hcalout, "rhoM_hcalout/F");
    tout -> Branch("rhoM", &rhoM, "rhoM/F");
    tout -> Branch("rhoA_cemc", &rhoA_cemc, "rhoA_cemc/F");
    tout -> Branch("rhoA_hcalin", &rhoA_hcalin, "rhoA_hcalin/F");
    tout -> Branch("rhoA_hcalout", &rhoA_hcalout, "rhoA_hcalout/F");
    tout -> Branch("rhoA", &rhoA, "rhoA/F");

    tout -> Branch("sub1_towerbkgd_cemc", sub1_towerbkgd_cemc, Form("sub1_towerbkgd_cemc[%d]/F", n_eta) );
    tout -> Branch("sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin, Form("sub1_towerbkgd_hcalin[%d]/F", n_eta) );
    tout -> Branch("sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout, Form("sub1_towerbkgd_hcalout[%d]/F", n_eta) );
    tout -> Branch("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc, Form("sub2_towerbkgd_cemc[%d]/F", n_eta) );
    tout -> Branch("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin, Form("sub2_towerbkgd_hcalin[%d]/F", n_eta) );
    tout -> Branch("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout, Form("sub2_towerbkgd_hcalout[%d]/F", n_eta) );

    std::cout << "Output file and tree successfully initialized." << std::endl;

    int nentries = EventTree->GetEntries();
    std::cout << "Beginning event loop..." << std::endl;
    // for jet stuff
    float cemc_eT[n_eta][n_phi], hcalin_eT[n_eta][n_phi], hcalout_eT[n_eta][n_phi];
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
        if (TMath::Abs(zvrtx) > MAX_ABS_ZVRTX) 
        {
            ++n_skipped_events;
        }

      
        sum_eT_cemc = 0;
        sum_eT_hcalin = 0;
        sum_eT_hcalout = 0;
        sum_eT_all = 0;
        memset(cemc_eT, 0, sizeof(cemc_eT));
        memset(hcalin_eT, 0, sizeof(hcalin_eT));
        memset(hcalout_eT, 0, sizeof(hcalout_eT));

        memset(cemc_avg_E, 0, sizeof(cemc_avg_E));
        memset(hcalin_avg_E, 0, sizeof(hcalin_avg_E));
        memset(hcalout_avg_E, 0, sizeof(hcalout_avg_E));
        
        memset(cemc_avg_E_sub1, 0, sizeof(cemc_avg_E_sub1));
        memset(hcalin_avg_E_sub1, 0, sizeof(hcalin_avg_E_sub1));
        memset(hcalout_avg_E_sub1, 0, sizeof(hcalout_avg_E_sub1));
        
        memset(cemc_avg_eT, 0, sizeof(cemc_avg_eT));
        memset(hcalin_avg_eT, 0, sizeof(hcalin_avg_eT));
        memset(hcalout_avg_eT, 0, sizeof(hcalout_avg_eT));
        
        memset(n_cemc_towers, 0, sizeof(n_cemc_towers));
        memset(n_hcalin_towers, 0, sizeof(n_hcalin_towers));
        memset(n_hcalout_towers, 0, sizeof(n_hcalout_towers));

        memset(cemc_eta_corr, 0, sizeof(cemc_eta_corr));
        memset(hcalin_eta_corr, 0, sizeof(hcalin_eta_corr));
        memset(hcalout_eta_corr, 0, sizeof(hcalout_eta_corr));

        memset(cemc_avg_E_subrho, 0, sizeof(cemc_avg_E_subrho));
        memset(hcalin_avg_E_subrho, 0, sizeof(hcalin_avg_E_subrho));
        memset(hcalout_avg_E_subrho, 0, sizeof(hcalout_avg_E_subrho));

        for ( int ieta = 0; ieta < n_eta; ++ieta ) 
        {
            n_cemc_towers[ieta] = 0;
            n_hcalin_towers[ieta] = 0;
            n_hcalout_towers[ieta] = 0;
            for ( int iphi = 0; iphi < n_phi; ++iphi ) 
            {
                // CEMC
                if ( cemc_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = AnaUtils::correct_calo_eta( cemc_eta[ieta][iphi], zvrtx, CEMC_RADII );
                    float eT = cemc_E[ieta][iphi] / cosh( eta_corr );
                    sum_eT_cemc += eT;
                    cemc_eT[ieta][iphi] = eT;

                    cemc_avg_E[ieta] += cemc_E[ieta][iphi];
                    cemc_avg_E_sub1[ieta] += cemc_sub1_E[ieta][iphi];
                    cemc_avg_eT[ieta] += eT;
                    n_cemc_towers[ieta]++;
                    cemc_eta_corr[ieta] = eta_corr;
                    float subrho = (eT - rhoM_cemc) * cosh( eta_corr );
                    cemc_avg_E_subrho[ieta] += subrho;
                }
                // HCALIN
                if ( hcalin_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = AnaUtils::correct_calo_eta( hcalin_eta[ieta][iphi], zvrtx, HCALIN_RADII );
                    float eT = hcalin_E[ieta][iphi] / cosh( eta_corr );
                    sum_eT_hcalin += eT;
                    hcalin_eT[ieta][iphi] = eT;

                    hcalin_avg_E[ieta] += hcalin_E[ieta][iphi];
                    hcalin_avg_E_sub1[ieta] += hcalin_sub1_E[ieta][iphi];
                    hcalin_avg_eT[ieta] += eT;
                    n_hcalin_towers[ieta]++;
                    hcalin_eta_corr[ieta] = eta_corr;
                    float subrho = (eT - rhoM_hcalin) * cosh( eta_corr );
                    hcalin_avg_E_subrho[ieta] += subrho;
                }
                // HCALOUT
                if ( hcalout_isgood[ieta][iphi]  == 1 )
                {
                    float eta_corr = AnaUtils::correct_calo_eta( hcalout_eta[ieta][iphi], zvrtx, HCALOUT_RADII );
                    float eT = hcalout_E[ieta][iphi] / cosh( eta_corr );
                    sum_eT_hcalout += eT;   
                    hcalout_eT[ieta][iphi] = eT;

                    hcalout_avg_E[ieta] += hcalout_E[ieta][iphi];
                    hcalout_avg_E_sub1[ieta] += hcalout_sub1_E[ieta][iphi];
                    hcalout_avg_eT[ieta] += eT;
                    n_hcalout_towers[ieta]++;
                    hcalout_eta_corr[ieta] = eta_corr;
                    float subrho = (eT - rhoM_hcalout) * cosh( eta_corr );
                    hcalout_avg_E_subrho[ieta] += subrho;
                }
            } // end iphi
            if ( n_cemc_towers[ieta] > 0 ) 
            {
                cemc_avg_E[ieta] /= n_cemc_towers[ieta];
                cemc_avg_E_sub1[ieta] /= n_cemc_towers[ieta];
                cemc_avg_eT[ieta] /= n_cemc_towers[ieta];
                cemc_avg_E_subrho[ieta] /= n_cemc_towers[ieta];
            }
            if ( n_hcalin_towers[ieta] > 0 )
            {
                hcalin_avg_E[ieta] /= n_hcalin_towers[ieta];
                hcalin_avg_E_sub1[ieta] /= n_hcalin_towers[ieta];
                hcalin_avg_eT[ieta] /= n_hcalin_towers[ieta];
                hcalin_avg_E_subrho[ieta] /= n_hcalin_towers[ieta];
            }
            if ( n_hcalout_towers[ieta] > 0 )
            {
                hcalout_avg_E[ieta] /= n_hcalout_towers[ieta];
                hcalout_avg_E_sub1[ieta] /= n_hcalout_towers[ieta];
                hcalout_avg_eT[ieta] /= n_hcalout_towers[ieta];
                hcalout_avg_E_subrho[ieta] /= n_hcalout_towers[ieta];
            }
        } // end ieta
        sum_eT_all = sum_eT_cemc + sum_eT_hcalin + sum_eT_hcalout;

        tout -> Fill();
    } // end event loop
    std::cout << "Event loop complete. Number of skipped events due to vertex cut: " << n_skipped_events << std::endl;

    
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