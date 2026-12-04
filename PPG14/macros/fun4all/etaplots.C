int etaplots()
{
    const float CEMC_RADII = 93.5;
    const float HCALIN_RADII = 127.503;
    const float HCALOUT_RADII = 225.87;
    const int n_eta = 24;
    const int n_phi = 64;

    auto fin = TFile::Open("test.root", "READ");
    auto t = (TTree*) fin -> Get("T");

    int cent;
    float zvrtx;
    float cemc_avg_E[n_eta], hcalin_avg_E[n_eta], hcalout_avg_E[n_eta];
    float cemc_avg_E_sub1[n_eta], hcalin_avg_E_sub1[n_eta], hcalout_avg_E_sub1[n_eta];
    float cemc_avg_eT[n_eta], hcalin_avg_eT[n_eta], hcalout_avg_eT[n_eta];
    int n_cemc_towers[n_eta], n_hcalin_towers[n_eta], n_hcalout_towers[n_eta];
    float cemc_eta[n_eta], hcalin_eta[n_eta], hcalout_eta[n_eta];
    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    float rhoM_cemc = 0, rhoM_hcalin = 0, rhoM_hcalout = 0, rhoM = 0, rhoA_cemc = 0, rhoA_hcalin = 0, rhoA_hcalout = 0, rhoA = 0;
    float sub1_towerbkgd_cemc[n_eta], sub1_towerbkgd_hcalin[n_eta], sub1_towerbkgd_hcalout[n_eta];
    float sub2_towerbkgd_cemc[n_eta], sub2_towerbkgd_hcalin[n_eta], sub2_towerbkgd_hcalout[n_eta];
    float cemc_avg_E_subrho[n_eta], hcalin_avg_E_subrho[n_eta], hcalout_avg_E_subrho[n_eta];

    // set branch addresses
    t -> SetBranchAddress("cent", &cent);
    t -> SetBranchAddress("zvrtx", &zvrtx);

    t -> SetBranchAddress("cemc_eta_corr", cemc_eta);
    t -> SetBranchAddress("hcalin_eta_corr", hcalin_eta);
    t -> SetBranchAddress("hcalout_eta_corr", hcalout_eta);
    
    t -> SetBranchAddress("cemc_avg_E", cemc_avg_E);
    t -> SetBranchAddress("hcalin_avg_E", hcalin_avg_E);
    t -> SetBranchAddress("hcalout_avg_E", hcalout_avg_E);

    t -> SetBranchAddress("cemc_avg_E_sub1", cemc_avg_E_sub1);
    t -> SetBranchAddress("hcalin_avg_E_sub1", hcalin_avg_E_sub1);
    t -> SetBranchAddress("hcalout_avg_E_sub1", hcalout_avg_E_sub1);
    
    t -> SetBranchAddress("cemc_avg_eT", cemc_avg_eT);
    t -> SetBranchAddress("hcalin_avg_eT", hcalin_avg_eT);
    t -> SetBranchAddress("hcalout_avg_eT", hcalout_avg_eT);
    
    t -> SetBranchAddress("n_cemc_towers", n_cemc_towers);
    t -> SetBranchAddress("n_hcalin_towers", n_hcalin_towers);
    t -> SetBranchAddress("n_hcalout_towers", n_hcalout_towers);
   
    t -> SetBranchAddress("sub1_towerbkgd_cemc", sub1_towerbkgd_cemc);
    t -> SetBranchAddress("sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin);
    t -> SetBranchAddress("sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout);

    t -> SetBranchAddress("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc);
    t -> SetBranchAddress("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin);
    t -> SetBranchAddress("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout);

    t -> SetBranchAddress("cemc_avg_E_subrho", cemc_avg_E_subrho);
    t -> SetBranchAddress("hcalin_avg_E_subrho", hcalin_avg_E_subrho);
    t -> SetBranchAddress("hcalout_avg_E_subrho", hcalout_avg_E_subrho);

    t -> SetBranchAddress("sum_eT_cemc", &sum_eT_cemc);
    t -> SetBranchAddress("sum_eT_hcalin", &sum_eT_hcalin);
    t -> SetBranchAddress("sum_eT_hcalout", &sum_eT_hcalout);
    t -> SetBranchAddress("sum_eT_all", &sum_eT_all);
    t -> SetBranchAddress("rhoM_cemc", &rhoM_cemc);
    t -> SetBranchAddress("rhoM_hcalin", &rhoM_hcalin);
    t -> SetBranchAddress("rhoM_hcalout", &rhoM_hcalout);
    t -> SetBranchAddress("rhoM", &rhoM);
    t -> SetBranchAddress("rhoA_cemc", &rhoA_cemc);
    t -> SetBranchAddress("rhoA_hcalin", &rhoA_hcalin);
    t -> SetBranchAddress("rhoA_hcalout", &rhoA_hcalout);
    t -> SetBranchAddress("rhoA", &rhoA);
   
    int nentries = t -> GetEntries();

    std::cout << "Input file and tree successfully initialized." << std::endl;
    std::cout << "Beginning event loop..." << std::endl;


    TProfile * p_cemc_avg_E = new TProfile("p_cemc_avg_E", "p_cemc_avg_E", n_eta, -0.5, n_eta-0.5 , "s" ); // E
    TProfile * p_cemc_avg_eT = new TProfile("p_cemc_avg_eT", "p_cemc_avg_eT", n_eta, -0.5, n_eta-0.5 , "s" ); // eT
    TProfile * p_cemc_avg_E_sub1 = new TProfile("p_cemc_avg_E_sub1", "p_cemc_avg_E_sub1", n_eta, -0.5, n_eta-0.5 , "s" ); // E
    TProfile * p_cemc_avg_sub1 = new TProfile("p_cemc_avg_sub1", "p_cemc_avg_sub1", n_eta, -0.5, n_eta-0.5 , "s" );  //  E
    TProfile * p_cemc_avg_sub2 = new TProfile("p_cemc_avg_sub2", "p_cemc_avg_sub2", n_eta, -0.5, n_eta-0.5 , "s" ); // E 
    TProfile * p_cemc_rho = new TProfile("p_cemc_rho", "p_cemc_rho", n_eta, -0.5, n_eta-0.5 , "s" ); // pT 
    TProfile * p_cemc_rho_E = new TProfile("p_cemc_rho_E", "p_cemc_rho_E", n_eta, -0.5, n_eta-0.5 , "s" ); // pT vs E

    TProfile * p_cemc_subrho = new TProfile("p_cemc_subrho", "p_cemc_subrho", n_eta, -0.5, n_eta-0.5 , "s" ); // subrho vs eta
    TProfile * p_cemc_subrho_sub1_diff = new TProfile("p_cemc_subrho_sub1_diff", "p_cemc_subrho_sub1_diff", n_eta, -0.5, n_eta-0.5 , "s" ); // subrho - sub1 vs eta

    TProfile * p_cemc_rhosub = new TProfile("p_cemc_rhosub", "p_cemc_rhosub", n_eta, -0.5, n_eta-0.5 , "s" ); // rhoM - sub1 vs eta
    TProfile * p_cemc_rhosubE_subE_diff = new TProfile("p_cemc_rhosubE_subE_diff", "p_cemc_rhosubE_subE_diff", n_eta, -0.5, n_eta-0.5 , "s" ); // rhoM - sub1 vs eta
    TProfile * p_cemc_rhosubE_sub2UE_diff = new TProfile("p_cemc_rhosubE_sub2UE_diff", "p_cemc_rhosubE_sub2UE_diff", n_eta, -0.5, n_eta-0.5 , "s" ); // rhoM - sub2 vs eta

    TProfile * p_cemc_avg_E_corr = new TProfile("p_cemc_avg_E_corr", "p_cemc_avg_E_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_avg_eT_corr = new TProfile("p_cemc_avg_eT_corr", "p_cemc_avg_eT_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_avg_E_sub1_corr = new TProfile("p_cemc_avg_E_sub1_corr", "p_cemc_avg_E_sub1_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_avg_eT_sub1_corr = new TProfile("p_cemc_avg_eT_sub1_corr", "p_cemc_avg_eT_sub1_corr", 100, -1.5, 1.5, "s" );

    TProfile * p_cemc_avg_sub1_corr = new TProfile("p_cemc_avg_sub1_corr", "p_cemc_avg_sub1_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_avg_sub2_corr = new TProfile("p_cemc_avg_sub2_corr", "p_cemc_avg_sub2_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_avg_sub1_eT_corr = new TProfile("p_cemc_avg_sub1_eT_corr", "p_cemc_avg_sub1_eT_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_avg_sub2_eT_corr = new TProfile("p_cemc_avg_sub2_eT_corr", "p_cemc_avg_sub2_eT_corr", 100, -1.5, 1.5, "s" );
    
    TProfile * p_cemc_rho_corr = new TProfile("p_cemc_rho_corr", "p_cemc_rho_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_rhoE_corr = new TProfile("p_cemc_rhoE_corr", "p_cemc_rhoE_corr", 100, -1.5, 1.5, "s" );

    TProfile * p_cemc_subrho_corr = new TProfile("p_cemc_subrho_corr", "p_cemc_subrho_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_subrho_sub1_diff_corr = new TProfile("p_cemc_subrho_sub1_diff_corr", "p_cemc_subrho_sub1_diff_corr", 100, -1.5, 1.5, "s" );

    TProfile * p_cemc_rhoE_sub1E_diff = new TProfile("p_cemc_rhoE_sub1E_diff", "p_cemc_rhoE_sub1E_diff", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_rhoseT_sub2eT_diff = new TProfile("p_cemc_rhoseT_sub2eT_diff", "p_cemc_rhoseT_sub2eT_diff", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_rhosubE_corr = new TProfile("p_cemc_rhosubE_corr", "p_cemc_rhosubE_corr", 100, -1.5, 1.5, "s" );
    TProfile * p_cemc_rhosubeT_corr = new TProfile("p_cemc_rhosubeT_corr", "p_cemc_rhosubeT_corr", 100, -1.5, 1.5, "s" );

    TProfile * p_cemc_rhosubE_sub1E_diff = new TProfile("p_cemc_rhosubE_sub1E_diff", "p_cemc_rhosubE_sub1E_diff", 100, -1.5, 1.5, "s" );

    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        
        // if (zvrtx < -10 || zvrtx > 10) { continue; }

        for ( int ieta = 0; ieta < n_eta; ++ieta )
        {

            p_cemc_avg_E -> Fill(ieta, cemc_avg_E[ieta]);
            p_cemc_avg_eT -> Fill(ieta, cemc_avg_eT[ieta]);
            p_cemc_avg_E_sub1 -> Fill(ieta, cemc_avg_E_sub1[ieta]);
            
            p_cemc_avg_sub1 -> Fill(ieta, sub1_towerbkgd_cemc[ieta]);
            p_cemc_avg_sub2 -> Fill(ieta, sub2_towerbkgd_cemc[ieta]);
            
            p_cemc_rho -> Fill(ieta, rhoM_cemc );
            p_cemc_rho_E -> Fill(ieta, rhoM_cemc * cosh( cemc_eta[ieta] ) );


            p_cemc_rhosub -> Fill(ieta, cemc_avg_E[ieta] - (rhoM_cemc * cosh( cemc_eta[ieta] )) );
            p_cemc_rhosubE_subE_diff -> Fill(ieta, (cemc_avg_E[ieta] - (rhoM_cemc * cosh( cemc_eta[ieta] )) ) - cemc_avg_E_sub1[ieta] );
            p_cemc_rhosubE_sub2UE_diff -> Fill(ieta, (rhoM_cemc * cosh( cemc_eta[ieta] )) - sub2_towerbkgd_cemc[ieta] );

            p_cemc_subrho -> Fill(ieta, cemc_avg_E_subrho[ieta] );
            p_cemc_subrho_sub1_diff -> Fill(ieta, cemc_avg_E_subrho[ieta] - cemc_avg_E_sub1[ieta] );

            float eta_corr = cemc_eta[ieta];
            p_cemc_avg_E_corr -> Fill(cemc_eta[ieta], cemc_avg_E[ieta] );
            p_cemc_avg_eT_corr -> Fill(cemc_eta[ieta], cemc_avg_eT[ieta] );
            p_cemc_avg_E_sub1_corr -> Fill(cemc_eta[ieta], cemc_avg_E_sub1[ieta] );
            p_cemc_avg_eT_sub1_corr -> Fill(cemc_eta[ieta], cemc_avg_E_sub1[ieta] / cosh( eta_corr ) );

            p_cemc_avg_sub1_corr -> Fill(cemc_eta[ieta], sub1_towerbkgd_cemc[ieta]  );
            p_cemc_avg_sub2_corr -> Fill(cemc_eta[ieta], sub2_towerbkgd_cemc[ieta]  );
            p_cemc_avg_sub1_eT_corr -> Fill(cemc_eta[ieta], sub1_towerbkgd_cemc[ieta] / cosh( eta_corr ) );
            p_cemc_avg_sub2_eT_corr -> Fill(cemc_eta[ieta], sub2_towerbkgd_cemc[ieta] / cosh( eta_corr ) );

            p_cemc_rho_corr -> Fill(cemc_eta[ieta], rhoM_cemc );
            p_cemc_rhoE_corr -> Fill(cemc_eta[ieta], rhoM_cemc * cosh( eta_corr ) );

            p_cemc_rhoE_sub1E_diff -> Fill(cemc_eta[ieta], (rhoM_cemc * cosh( eta_corr )) - sub2_towerbkgd_cemc[ieta] );
            p_cemc_rhoseT_sub2eT_diff -> Fill(cemc_eta[ieta], (rhoM_cemc) - (sub2_towerbkgd_cemc[ieta] / cosh( eta_corr )) );
            p_cemc_rhosubE_corr -> Fill(cemc_eta[ieta], cemc_avg_E[ieta] - (rhoM_cemc * cosh( eta_corr ) ) );
            p_cemc_rhosubeT_corr -> Fill(cemc_eta[ieta], (cemc_avg_eT[ieta]) -  rhoM_cemc );

            p_cemc_rhosubE_sub1E_diff -> Fill(cemc_eta[ieta], (cemc_avg_E[ieta] - (rhoM_cemc * cosh( eta_corr )) ) - cemc_avg_E_sub1[ieta] );
            
            p_cemc_subrho_corr -> Fill(cemc_eta[ieta], cemc_avg_E_subrho[ieta] );
            p_cemc_subrho_sub1_diff_corr -> Fill(cemc_eta[ieta], cemc_avg_E_subrho[ieta] - cemc_avg_E_sub1[ieta] );

        }

        // do stuff
    }
    auto fout = TFile::Open("etaplots.root", "RECREATE");
    p_cemc_avg_E -> Write();
    p_cemc_avg_eT -> Write();
    p_cemc_avg_E_sub1 -> Write();
    p_cemc_avg_sub1 -> Write();
    p_cemc_avg_sub2 -> Write();
    p_cemc_rho -> Write();

    p_cemc_subrho -> Write();
    p_cemc_subrho_sub1_diff -> Write();

    p_cemc_rho_E -> Write();
    p_cemc_rhosub -> Write();
    p_cemc_rhosubE_subE_diff -> Write();
    p_cemc_rhosubE_sub2UE_diff -> Write();
    p_cemc_avg_E_corr -> Write();
    p_cemc_avg_eT_corr -> Write();
    p_cemc_avg_E_sub1_corr -> Write();
    p_cemc_avg_eT_sub1_corr -> Write();
    p_cemc_avg_sub1_corr -> Write();
    p_cemc_avg_sub2_corr -> Write();
    p_cemc_avg_sub1_eT_corr -> Write();
    p_cemc_avg_sub2_eT_corr -> Write();
    p_cemc_rho_corr -> Write();
    p_cemc_rhoE_corr -> Write();
    p_cemc_rhoE_sub1E_diff -> Write();
    p_cemc_rhoseT_sub2eT_diff -> Write();
    p_cemc_rhosubE_corr -> Write();
    p_cemc_rhosubeT_corr -> Write();
    p_cemc_rhosubE_sub1E_diff -> Write();

    p_cemc_subrho_corr -> Write();
    p_cemc_subrho_sub1_diff_corr -> Write();

    

    fout -> Close();

    fin -> Close();
    return 0;

}