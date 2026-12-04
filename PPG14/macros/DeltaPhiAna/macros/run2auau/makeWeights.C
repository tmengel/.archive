#ifndef _MAKE_WEIGHTS_C_
#define _MAKE_WEIGHTS_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

int makeJetWeights( 
    const std::string & infile = "/sphenix/user/tmengel/DeltaPhiAna/macros/pre_is_grl_run2auau.root",
    const std::string & output_file = "calib_pre_is_grl_run2auau.root",
    const float pt1_min         = 25.0, 
    const float pt1_max         = 1e6,
    const float pt2_min         = 8.0, 
    const float pt2_max         = 1e6,
    const float energy_min      = 0.0,
    const float deta_min        = 0.8,
    const float max_abs_zvrtx   = 100.0,
    const float jet_abs_eta_max = 1.1 - 0.3
) 
{
    std::cout << "USING TRUTH JET CORRECTION" << std::endl;
    std::cout << "Starting makeWeights()" << std::endl;
    std::cout << "Input file: " << infile << std::endl;
    std::cout << "Output file: " << output_file << std::endl;
    
     auto fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || !fin->IsOpen() )
    {
        std::cerr << "Error: Could not open input file: " << infile << std::endl;
        return -1;
    }
    auto t = (TTree*)fin->Get("T");
    if ( !t )
    {
        std::cerr << "Error: Could not find T in file: " << infile << std::endl;
        return -1;
    }
    int nentries = t -> GetEntries();
    if ( nentries < 1 )
    {
        std::cerr << "Error: No entries in TTree." << std::endl;
        return -1;
    }
    t -> SetBranchStatus("*", false); // disable all branches
    // event info
    float zvrtx;
    int cent;
    float b = 0, psi2 = -999; // hijing only
    t -> SetBranchStatus( "zvrtx", true );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchStatus( "cent", true );
    t -> SetBranchAddress( "cent", &cent );
    if ( t -> GetBranch("b") != nullptr )
    {
        t -> SetBranchStatus( "b", true );
        t -> SetBranchAddress( "b", &b );
    }
    if ( t -> GetBranch("psi2") != nullptr )
    {
        t -> SetBranchStatus( "psi2", true );
        t -> SetBranchAddress( "psi2", &psi2 );
    }
    float dpsi2 = -999, dpsi2_truth = -999;
    if ( t -> GetBranch("dpsi2") != nullptr )
    {
        t -> SetBranchStatus( "dpsi2", true );
        t -> SetBranchAddress( "dpsi2", &dpsi2 );
    }
    if ( t -> GetBranch("dpsi2_truth") != nullptr )
    {
        t -> SetBranchStatus( "dpsi2_truth", true );
        t -> SetBranchAddress( "dpsi2_truth", &dpsi2_truth );
    }
    // MBD
    float mbd_q_N, mbd_q_S;
    float mbd_t_N, mbd_t_S;
    // float mbd_n_N, mbd_n_S;
    t -> SetBranchStatus( "mbd_q_N", true );
    t -> SetBranchStatus( "mbd_q_S", true );
    t -> SetBranchStatus( "mbd_t_N", true );
    t -> SetBranchStatus( "mbd_t_S", true );
    t -> SetBranchAddress( "mbd_q_N", &mbd_q_N );
    t -> SetBranchAddress( "mbd_q_S", &mbd_q_S );
    t -> SetBranchAddress( "mbd_t_N", &mbd_t_N );
    t -> SetBranchAddress( "mbd_t_S", &mbd_t_S );

    // calorimeter towers
    const int n_eta = 24;
    const int n_phi = 64;
    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    t -> SetBranchStatus( "sum_eT_all", true );
    t -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
    t -> SetBranchStatus( "sum_eT_cemc", true );
    t -> SetBranchAddress( "sum_eT_cemc", &sum_eT_cemc );
    t -> SetBranchStatus( "sum_eT_hcalin", true );
    t -> SetBranchAddress( "sum_eT_hcalin", &sum_eT_hcalin );
    t -> SetBranchStatus( "sum_eT_hcalout", true );
    t -> SetBranchAddress( "sum_eT_hcalout", &sum_eT_hcalout );
    
    // jets
    float jet_R = 0.3;  
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_eta = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_unsub_pT = 0;
    t -> SetBranchStatus("jet_E", true);
    t -> SetBranchStatus("jet_pT", true);
    t -> SetBranchStatus("jet_eta", true);
    t -> SetBranchStatus("jet_phi", true);
    t -> SetBranchStatus("jet_unsub_E", true);
    t -> SetBranchStatus("jet_unsub_pT", true);
    t -> SetBranchAddress("jet_E", &jet_E);
    t -> SetBranchAddress("jet_pT", &jet_pT);
    t -> SetBranchAddress("jet_eta", &jet_eta);
    t -> SetBranchAddress("jet_phi", &jet_phi);
    t -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
    t -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);
    std::vector< float > * tjet_E = 0;
    std::vector< float > * tjet_pT = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;
    bool has_truthjets = false;
    if ( t -> GetBranch("truth_jet_E") != nullptr ) 
    {
        has_truthjets = true;
        t -> SetBranchStatus("truth_jet_E", true);
        t -> SetBranchStatus("truth_jet_pT", true);
        t -> SetBranchStatus("truth_jet_eta", true);
        t -> SetBranchStatus("truth_jet_phi", true);
        t -> SetBranchAddress("truth_jet_E", &tjet_E);
        t -> SetBranchAddress("truth_jet_pT", &tjet_pT);
        t -> SetBranchAddress("truth_jet_eta", &tjet_eta);
        t -> SetBranchAddress("truth_jet_phi", &tjet_phi);
    }

    TProfile * p_sumeT_cent = new TProfile( "p_sumeT_cent", "p_sumeT_cent", 100, 0, 100 , "s" );    
    TProfile * p_sumeT_cemc_cent = new TProfile( "p_sumeT_cemc_cent", "p_sumeT_cemc_cent", 100, 0, 100 , "s" );
    TProfile * p_sumeT_hcalin_cent = new TProfile( "p_sumeT_hcalin_cent", "p_sumeT_hcalin_cent", 100, 0, 100 , "s" );
    TProfile * p_sumeT_hcalout_cent = new TProfile( "p_sumeT_hcalout_cent", "p_sumeT_hcalout_cent", 100, 0, 100 , "s" );
    TProfile * p_mbdQ_cent = new TProfile( "p_mbdQ_cent", "p_mbdQ_cent", 100, 0, 100 , "s" );

    TH2F * h2_sumeT_cent = new TH2F( "h2_sumeT_cent", "h2_sumeT_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_cemc_cent = new TH2F( "h2_sumeT_cemc_cent", "h2_sumeT_cemc_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_hcalin_cent = new TH2F( "h2_sumeT_hcalin_cent", "h2_sumeT_hcalin_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_hcalout_cent = new TH2F( "h2_sumeT_hcalout_cent", "h2_sumeT_hcalout_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_mbdQ_cent = new TH2F( "h2_mbdQ_cent", "h2_mbdQ_cent", 100, 0, 100, 210, -100, 2000);

    TH1F * h1_cent = new TH1F( "h1_cent", "h1_cent", 100, 0, 100 );
    std::cout << "Beginning preliminary event loop over " << nentries << " entries..." << std::endl;
    
    // make preliminary histograms
    for ( int ientry = 0; 
        ientry < nentries; 
        ++ientry 
    )
    {
        if ( ientry % ( nentries/10 ) == 0 ) 
        {
            std::cout << "Preliminary loop: Processing entry " << ientry
                      << " / " << nentries << std::endl;
        }


        // z vertex cut only for preliminary histograms
        t -> GetEntry(ientry);
        if ( TMath::Abs(zvrtx) > max_abs_zvrtx )
        {
            continue;
        }


        // get the two leading truth jets and matched them to a reco jet
        float sumeT_corr = sum_eT_all;
        // if ( has_truthjets ) 
        // {
        
        //     std::vector< std::pair<int, float> > accepted_truth_jets {};
        //     for ( int ijet = 0; 
        //         ijet < static_cast<int>( tjet_pT->size() ); 
        //         ++ijet 
        //     ) 
        //     {
        //         if ( !AnaUtils::accept_jet_eta( tjet_eta->at(ijet), zvrtx, jet_R ) )
        //         { 
        //             continue; 
        //         } // eta acceptance cut
        //         accepted_truth_jets.push_back( std::make_pair( ijet, tjet_pT->at(ijet) ) );
        //     }
        //     std::sort( accepted_truth_jets.begin(), accepted_truth_jets.end(),
        //         []( const std::pair<int, float> & a, const std::pair<int, float> & b )
        //         {
        //             return a.second > b.second;
        //         } 
        //     );

        //     int n_matched = 0;
        //     for ( size_t itjet = 0; 
        //         itjet < accepted_truth_jets.size(); 
        //         ++itjet 
        //     ) 
        //     {
        //         float phit = tjet_phi->at( accepted_truth_jets.at(itjet).first );
        //         float etat = tjet_eta->at( accepted_truth_jets.at(itjet).first );
        //         float dr_min = 0.75*0.3; // 75% of jet R
        //         float reco_match_eT = 0.0;
        //         bool matched = false;
        //         for ( int ireco = 0; 
        //             ireco < static_cast<int>( jet_pT->size() ); 
        //             ++ireco 
        //         ) 
        //         {
        //             if ( jet_pT-> at(ireco) < 1.0 )
        //             { 
        //                 continue; 
        //             } // no jets below pt2_min
        //             if ( !AnaUtils::accept_jet_eta( jet_eta->at(ireco), zvrtx, jet_R ) )
        //             { 
        //                 continue; 
        //             } // eta acceptance cut

        //             float dr = AnaUtils::calc_dr( etat, phit, jet_eta->at(ireco), jet_phi->at(ireco) );
        //             if ( dr < dr_min )
        //             {
        //                 dr_min = dr;
        //                 reco_match_eT = jet_E->at(ireco) / cosh( jet_eta->at(ireco) );
        //                 matched = true;
        //             }
        //         } // end loop over reco jets

        //         if ( matched && n_matched < 2 )
        //         {
        //             sumeT_corr -= reco_match_eT;
        //             n_matched++;
        //         }
                
        //     }// end loop over truth jets
               

        // }
        // // cent is centity bin (1-100), shift down by 0.5 for profile filling

        // get leading and subleading reco 
        int n_jets_reco = 0;
        int n_accepted_reco = 0;
        float pT1_reco = -1;
        float pT2_reco = -1;
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        {
            n_jets_reco = static_cast<int>( jet_pT->size() );
            for ( int ijet = 0; 
                ijet < n_jets_reco; 
                ++ijet 
            ) 
            {
                if ( jet_pT->at(ijet) < pt2_min
                    || jet_E->at(ijet) < energy_min
                    || !AnaUtils::accept_jet_eta( jet_eta->at(ijet), zvrtx, jet_R )
                ) 
                { 
                    continue; 
                }
                accepted_reco_jets.push_back( std::make_pair( ijet, jet_pT->at(ijet) ) );
            }

            // sort by pT descending
            std::sort( accepted_reco_jets.begin(), 
                accepted_reco_jets.end(), 
                []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
                {
                    return a.second > b.second;
                } 
            );
        
            n_accepted_reco = static_cast<int>( accepted_reco_jets.size() );
            if ( n_accepted_reco > 0 ) 
            {
                int ijet1_reco = accepted_reco_jets[0].first;
                pT1_reco = jet_pT->at(ijet1_reco);
            }
            if ( n_accepted_reco > 1 ) 
            {
                int ijet2_reco = accepted_reco_jets[1].first;
                pT2_reco = jet_pT->at(ijet2_reco);
            }
        } // end reco jet

        if ( pT1_reco < pt1_min || pT1_reco >= pt1_max )
        { 
            continue; 
        }
        // if ( pT2_reco < pt2_min || pT2_reco >= pt2_max )
        // {
        //     continue;
        // }


        p_sumeT_cent -> Fill( cent-0.5, sumeT_corr );
        p_sumeT_cemc_cent -> Fill( cent-0.5, sum_eT_cemc );
        p_sumeT_hcalin_cent -> Fill( cent-0.5, sum_eT_hcalin );
        p_sumeT_hcalout_cent -> Fill( cent-0.5, sum_eT_hcalout );
        p_mbdQ_cent -> Fill( cent-0.5, mbd_q_N + mbd_q_S );
        h2_sumeT_cent -> Fill( cent - 0.5, sumeT_corr );
        h2_sumeT_cemc_cent -> Fill( cent - 0.5, sum_eT_cemc );
        h2_sumeT_hcalin_cent -> Fill( cent - 0.5, sum_eT_hcalin );
        h2_sumeT_hcalout_cent -> Fill( cent - 0.5, sum_eT_hcalout );
        h2_mbdQ_cent -> Fill( cent - 0.5, mbd_q_N + mbd_q_S );
        h1_cent -> Fill( cent );

    } // end preliminary event loop

    std::cout << "Preliminary loop complete." << std::endl;
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    if ( t -> GetBranch("b") != nullptr )
    {
        tout -> Branch("b", &b, "b/F");
    }
    if ( t -> GetBranch("psi2") != nullptr )
    {
        tout -> Branch("psi2", &psi2, "psi2/F");
    }
    tout -> Branch("dpsi2", &dpsi2, "dpsi2/F");
    if ( t -> GetBranch("dpsi2_truth") != nullptr ) 
    {
        tout -> Branch("dpsi2_truth", &dpsi2_truth, "dpsi2_truth/F");
    }
    tout -> Branch("mbd_q_N", &mbd_q_N, "mbd_q_N/F");
    tout -> Branch("mbd_q_S", &mbd_q_S, "mbd_q_S/F");
    tout -> Branch("mbd_t_N", &mbd_t_N, "mbd_t_N/F");
    tout -> Branch("mbd_t_S", &mbd_t_S, "mbd_t_S/F");
    tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    float sum_eT_corr = 0;
    tout -> Branch("sum_eT_all", &sum_eT_corr, "sum_eT_all/F");
    tout -> Branch("jet_E", &jet_E);
    tout -> Branch("jet_pT", &jet_pT);
    tout -> Branch("jet_eta", &jet_eta);
    tout -> Branch("jet_phi", &jet_phi);
    tout -> Branch("jet_unsub_E", &jet_unsub_E);
    tout -> Branch("jet_unsub_pT", &jet_unsub_pT);
    if ( t -> GetBranch("truth_jet_E") != nullptr ) 
    {
        tout -> Branch("truth_jet_E", &tjet_E);
        tout -> Branch("truth_jet_pT", &tjet_pT);
        tout -> Branch("truth_jet_eta", &tjet_eta);
        tout -> Branch("truth_jet_phi", &tjet_phi);
    }

    std::cout << "Beginning event loop over " << nentries << " entries..." << std::endl;

    int events_total[100] = {0};
    int events_passed[100] = {0};
    int events_failed[100] = {0};

    TH1F * h_sumeT = new TH1F( "h_sumeT", "h_sumeT", 210, -100, 2000 );
    TH1F * h_sumeT_cemc = new TH1F( "h_sumeT_cemc", "h_sumeT_cemc", 210, -100, 2000 );
    TH1F * h_sumeT_hcalin = new TH1F( "h_sumeT_hcalin", "h_sumeT_hcalin", 210, -100, 2000 );
    TH1F * h_sumeT_hcalout = new TH1F( "h_sumeT_hcalout", "h_sumeT_hcalout", 210, -100, 2000 );
    TH1F * h_mbdQ = new TH1F( "h_mbdQ", "h_mbdQ", 210, -100, 2000 );
    TH1F * h_zvrtx = new TH1F( "h_zvrtx", "h_zvrtx", 200, -100, 100 );
    TH1F * h_cent = new TH1F( "h_cent", "h_cent", 100, 0, 100 );
    TH1F * h_pt1 = new TH1F( "h_pt1", "h_pt1", 100, 0, 200 );


    for ( int ientry = 0; 
        ientry < nentries; 
        ++ientry )
    {
        if ( ientry % (nentries/10) == 0 ) 
        {
            std::cout << "Processing entry " << ientry
                      << " / " << nentries << std::endl;
        }

        t -> GetEntry(ientry);
        if ( TMath::Abs(zvrtx) > max_abs_zvrtx )
        {
            continue;
        }

        sum_eT_corr = sum_eT_all;
        // if ( has_truthjets ) 
        // {
        
        //     std::vector< std::pair<int, float> > accepted_truth_jets {};
        //     for ( int ijet = 0; 
        //         ijet < static_cast<int>( tjet_pT->size() ); 
        //         ++ijet 
        //     ) 
        //     {
        //         if ( !AnaUtils::accept_jet_eta( tjet_eta->at(ijet), zvrtx, jet_R ) )
        //         { 
        //             continue; 
        //         } // eta acceptance cut
        //         accepted_truth_jets.push_back( std::make_pair( ijet, tjet_pT->at(ijet) ) );
        //     }
        //     std::sort( accepted_truth_jets.begin(), accepted_truth_jets.end(),
        //         []( const std::pair<int, float> & a, const std::pair<int, float> & b )
        //         {
        //             return a.second > b.second;
        //         } 
        //     );

        //     int n_matched = 0;
        //     for ( size_t itjet = 0; 
        //         itjet < accepted_truth_jets.size(); 
        //         ++itjet 
        //     ) 
        //     {
        //         float phit = tjet_phi->at( accepted_truth_jets.at(itjet).first );
        //         float etat = tjet_eta->at( accepted_truth_jets.at(itjet).first );
        //         float dr_min = 0.75*0.3; // 75% of jet R
        //         float reco_match_eT = 0.0;
        //         bool matched = false;
        //         for ( int ireco = 0; 
        //             ireco < static_cast<int>( jet_pT->size() ); 
        //             ++ireco 
        //         ) 
        //         {
        //             if ( jet_pT-> at(ireco) < 1.0 )
        //             { 
        //                 continue; 
        //             } // no jets below pt2_min
        //             if ( !AnaUtils::accept_jet_eta( jet_eta->at(ireco), zvrtx, jet_R ) )
        //             { 
        //                 continue; 
        //             } // eta acceptance cut

        //             float dr = AnaUtils::calc_dr( etat, phit, jet_eta->at(ireco), jet_phi->at(ireco) );
        //             if ( dr < dr_min )
        //             {
        //                 dr_min = dr;
        //                 reco_match_eT = jet_E->at(ireco) / cosh( jet_eta->at(ireco) );
        //                 matched = true;
        //             }
        //         } // end loop over reco jets

        //         if ( matched && n_matched < 2 )
        //         {
        //             sum_eT_corr -= reco_match_eT;
        //             n_matched++;
        //         }
                
        //     }// end loop over truth jets
               

        // }
        // // cent is centity bin (1-100), shift down by 0.5 for profile filling

        int n_jets_reco = 0;
        int n_accepted_reco = 0;
        float pT1_reco = -1;
        float pT2_reco = -1;
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        {
            n_jets_reco = static_cast<int>( jet_pT->size() );
            for ( int ijet = 0; 
                ijet < n_jets_reco; 
                ++ijet 
            ) 
            {
                if ( jet_pT->at(ijet) < pt2_min
                    || jet_E->at(ijet) < energy_min
                    || !AnaUtils::accept_jet_eta( jet_eta->at(ijet), zvrtx, jet_R )
                ) 
                { 
                    continue; 
                }
                accepted_reco_jets.push_back( std::make_pair( ijet, jet_pT->at(ijet) ) );
            }

            // sort by pT descending
            std::sort( accepted_reco_jets.begin(), 
                accepted_reco_jets.end(), 
                []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
                {
                    return a.second > b.second;
                } 
            );
        
            n_accepted_reco = static_cast<int>( accepted_reco_jets.size() );
            if ( n_accepted_reco > 0 ) 
            {
                int ijet1_reco = accepted_reco_jets[0].first;
                pT1_reco = jet_pT->at(ijet1_reco);
            }
            if ( n_accepted_reco > 1 ) 
            {
                int ijet2_reco = accepted_reco_jets[1].first;
                pT2_reco = jet_pT->at(ijet2_reco);
            }
        } // end reco jet

        if ( pT1_reco < pt1_min || pT1_reco >= pt1_max )
        { 
            continue; 
        }
        // if ( pT2_reco < pt2_min || pT2_reco >= pt2_max )
        // {
        //     continue;
        // }

        h_pt1 -> Fill( pT1_reco );
        auto mean_eT = p_sumeT_cent -> GetBinContent( cent );
        auto sigma_eT = p_sumeT_cent -> GetBinError( cent );
        auto lower_cut = mean_eT - 3.5 * sigma_eT;
        auto upper_cut = mean_eT + 3.5 * sigma_eT;
        events_total[ cent - 1 ]++;
        if ( sum_eT_corr < lower_cut || sum_eT_corr > upper_cut )
        {
            events_failed[ cent - 1 ]++;
            continue;
        }
        events_passed[ cent - 1 ]++;

        h_sumeT -> Fill( sum_eT_corr );
        h_sumeT_cemc -> Fill( sum_eT_cemc );
        h_sumeT_hcalin -> Fill( sum_eT_hcalin );
        h_sumeT_hcalout -> Fill( sum_eT_hcalout );
        h_mbdQ -> Fill( mbd_q_N + mbd_q_S );
        h_zvrtx -> Fill( zvrtx );
        h_cent -> Fill( cent );

        tout -> Fill();

    } // end event loop

    auto h_eff = new TH1F( "h_eff", "h_eff", 100, 0, 100 );
    for ( int i = 0; i < 100; ++i )
    {
        double eff = 0;
        if ( events_total[i] > 0 )
        {
            eff = static_cast<double>( events_passed[i] ) / static_cast<double>( events_total[i] );
        }
        h_eff -> SetBinContent( i+1, eff );
    }
    

    TCanvas * c;

    fout -> cd();
    tout -> Write();
    h_sumeT -> GetXaxis() -> SetTitle("Sum E_{T} [GeV]");
    h_sumeT -> GetYaxis() -> SetTitle("Counts");
    h_sumeT -> Write();
    h_sumeT_cemc -> GetXaxis() -> SetTitle("Sum E_{T}^{CEMC} [GeV]");
    h_sumeT_cemc -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_cemc -> Write();
    h_sumeT_hcalin -> GetXaxis() -> SetTitle("Sum E_{T}^{HCALin} [GeV]");
    h_sumeT_hcalin -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_hcalin -> Write();
    h_sumeT_hcalout -> GetXaxis() -> SetTitle("Sum E_{T}^{HCALout} [GeV]");
    h_sumeT_hcalout -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_hcalout -> Write();
    h_cent -> Write();
    h1_cent -> Write();
    h_mbdQ -> GetXaxis() -> SetTitle("Q_{MBD} [ADC]");
    h_mbdQ -> GetYaxis() -> SetTitle("Counts");
    h_mbdQ -> Write();
    h_zvrtx -> GetXaxis() -> SetTitle("Z_{vtx} [cm]");
    h_zvrtx -> GetYaxis() -> SetTitle("Counts");
    h_zvrtx -> Write();
    h_pt1 -> GetXaxis() -> SetTitle("p_{T,1} [GeV]");
    h_pt1 -> GetYaxis() -> SetTitle("Counts");
    h_pt1 -> Write();
    {
        c = new TCanvas( "c_sumeT", "c_sumeT", 800, 600 );
        h_sumeT -> Draw("E");
        c -> SaveAs( "sumeT.png" );
        delete c;
    }

    h_eff -> GetXaxis() -> SetTitle("Centrality [%]");
    h_eff -> GetYaxis() -> SetTitle("Eff.");
    h_eff -> Write();
    {
        c = new TCanvas( "c_eff", "c_eff", 800, 600 );
        h_eff -> Draw("E");
        c -> SaveAs( "efficiency_vs_cent.png" );
        delete c;
    }

    p_sumeT_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T} #rangle [GeV]");
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_cent -> GetYaxis() -> SetTitle("Sum E_{T} [GeV]");
    h2_sumeT_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_cent", "c_sumeT_cent", 800, 600 );
        h2_sumeT_cent -> Draw("colz");
        p_sumeT_cent -> SetLineColor(kRed+2);
        p_sumeT_cent -> SetLineWidth(2);
        p_sumeT_cent -> Draw("same E");
        c -> SaveAs( "sumeT_vs_cent.png" );
        delete c;
    }

    p_sumeT_cemc_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_cemc_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{CEMC} #rangle [GeV]");
    p_sumeT_cemc_cent -> Write();
    h2_sumeT_cemc_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_cemc_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{CEMC} [GeV]");
    h2_sumeT_cemc_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_cemc_cent", "c_sumeT_cemc_cent", 800, 600 );
        h2_sumeT_cemc_cent -> Draw("colz");
        p_sumeT_cemc_cent -> SetLineColor(kRed+2);
        p_sumeT_cemc_cent -> SetLineWidth(2);
        p_sumeT_cemc_cent -> Draw("same E");
        c -> SaveAs( "sumeT_cemc_vs_cent.png" );
        delete c;
    }

    p_sumeT_hcalin_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_hcalin_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{HCALin} #rangle [GeV]");
    p_sumeT_hcalin_cent -> Write();
    h2_sumeT_hcalin_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_hcalin_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{HCALin} [GeV]");
    h2_sumeT_hcalin_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_hcalin_cent", "c_sumeT_hcalin_cent", 800, 600 );
        h2_sumeT_hcalin_cent -> Draw("colz");
        p_sumeT_hcalin_cent -> SetLineColor(kRed+2);
        p_sumeT_hcalin_cent -> SetLineWidth(2);
        p_sumeT_hcalin_cent -> Draw("same E");
        c -> SaveAs( "sumeT_hcalin_vs_cent.png" );
        delete c;
    }

    p_sumeT_hcalout_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_hcalout_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{HCALout} #rangle [GeV]");
    p_sumeT_hcalout_cent -> Write();
    h2_sumeT_hcalout_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_hcalout_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{HCALout} [GeV]");
    h2_sumeT_hcalout_cent -> Write();
    {
        c = new TCanvas( "c_sumeT_hcalout_cent", "c_sumeT_hcalout_cent", 800, 600 );
        h2_sumeT_hcalout_cent -> Draw("colz");
        p_sumeT_hcalout_cent -> SetLineColor(kRed+2);
        p_sumeT_hcalout_cent -> SetLineWidth(2);
        p_sumeT_hcalout_cent -> Draw("same E");
        c -> SaveAs( "sumeT_hcalout_vs_cent.png" );
        delete c;
    }

    p_mbdQ_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_mbdQ_cent -> GetYaxis() -> SetTitle("#langle Q_{MBD} #rangle [ADC]");
    p_mbdQ_cent -> Write();
    h2_mbdQ_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_mbdQ_cent -> GetYaxis() -> SetTitle("Q_{MBD} [ADC]");
    h2_mbdQ_cent -> Write();
    {
        c = new TCanvas( "c_mbdQ_cent", "c_mbdQ_cent", 800, 600 );
        h2_mbdQ_cent -> Draw("colz");
        p_mbdQ_cent -> SetLineColor(kRed+2);
        p_mbdQ_cent -> SetLineWidth(2);
        p_mbdQ_cent -> Draw("same E");
        c -> SaveAs( "mbdQ_vs_cent.png" );
        delete c;
    }

    // fout -> Close();
    
    std::string histonly_file = output_file;
    histonly_file.replace( histonly_file.find(".root"), 5, "_histsonly.root" );

    auto fout_histsonly = TFile::Open( histonly_file.c_str(), "RECREATE" );
    fout_histsonly -> cd();
    h_sumeT -> Write();
    h_sumeT_cemc -> Write();
    h_sumeT_hcalin -> Write();
    h_sumeT_hcalout -> Write();
    h_mbdQ -> Write();
    h_zvrtx -> Write();
    h_eff -> Write();
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> Write();
    p_sumeT_cemc_cent -> Write();
    h2_sumeT_cemc_cent -> Write();
    p_sumeT_hcalin_cent -> Write();
    h2_sumeT_hcalin_cent -> Write();
    p_sumeT_hcalout_cent -> Write();
    h2_sumeT_hcalout_cent -> Write();
    p_mbdQ_cent -> Write();
    h2_mbdQ_cent -> Write();
    fout_histsonly -> Close();
    std::cout << "Wrote histograms only file: " << histonly_file << std::endl;

    // 
    // fin -> Close();
    std::cout << "processData() complete." << std::endl;
    return 0;
}

int makeWeights( 
    const std::string & infile = "/sphenix/user/tmengel/DeltaPhiAna/macros/pre_is_grl_run2auau.list",
    const std::string & output_file = "calib_pre_is_grl_run2auau_mb.root",
    const float pt1_min         = 25.0, 
    const float pt1_max         = 1e6,
    const float pt2_min         = 8.0, 
    const float pt2_max         = 1e6,
    const float energy_min      = 0.0,
    const float deta_min        = 0.8,
    const float max_abs_zvrtx   = 100.0,
    const float jet_abs_eta_max = 1.1 - 0.3
) 
{
    std::cout << "USING TRUTH JET CORRECTION" << std::endl;
    std::cout << "Starting makeWeights()" << std::endl;
    std::cout << "Input list: " << infile << std::endl;
    std::cout << "Output file: " << output_file << std::endl;
   
    auto filelist = AnaUtils::getFilelist( infile );    
    std::cout << "Number of files in input list: " << filelist.size() << std::endl;

    auto t = new TChain("T");
    for ( const auto & file : filelist ) 
    {
        std::cout << "Adding file to chain: " << file << std::endl;
        t -> Add( file.c_str() );
    }

    int nentries = t -> GetEntries();
    if ( nentries < 1 )
    {
        std::cerr << "Error: No entries in TTree." << std::endl;
        return -1;
    }
    t -> SetBranchStatus("*", false); // disable all branches
  
    // event info
    float zvrtx;
    int cent;
    float b = 0, psi2 = -999; // hijing only
    t -> SetBranchStatus( "zvrtx", true );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchStatus( "cent", true );
    t -> SetBranchAddress( "cent", &cent );
    if ( t -> GetBranch("b") != nullptr )
    {
        t -> SetBranchStatus( "b", true );
        t -> SetBranchAddress( "b", &b );
    }
    if ( t -> GetBranch("psi2") != nullptr )
    {
        t -> SetBranchStatus( "psi2", true );
        t -> SetBranchAddress( "psi2", &psi2 );
    }
    float dpsi2 = -999, dpsi2_truth = -999;
    if ( t -> GetBranch("dpsi2") != nullptr )
    {
        t -> SetBranchStatus( "dpsi2", true );
        t -> SetBranchAddress( "dpsi2", &dpsi2 );
    }
    if ( t -> GetBranch("dpsi2_truth") != nullptr )
    {
        t -> SetBranchStatus( "dpsi2_truth", true );
        t -> SetBranchAddress( "dpsi2_truth", &dpsi2_truth );
    }
    
    // MBD
    float mbd_q_N, mbd_q_S;
    float mbd_t_N, mbd_t_S;
    // float mbd_n_N, mbd_n_S;
    t -> SetBranchStatus( "mbd_q_N", true );
    t -> SetBranchStatus( "mbd_q_S", true );
    t -> SetBranchStatus( "mbd_t_N", true );
    t -> SetBranchStatus( "mbd_t_S", true );
    t -> SetBranchAddress( "mbd_q_N", &mbd_q_N );
    t -> SetBranchAddress( "mbd_q_S", &mbd_q_S );
    t -> SetBranchAddress( "mbd_t_N", &mbd_t_N );
    t -> SetBranchAddress( "mbd_t_S", &mbd_t_S );

    // calorimeter towers
    const int n_eta = 24;
    const int n_phi = 64;
    float sum_eT_cemc = 0, sum_eT_hcalin = 0, sum_eT_hcalout = 0, sum_eT_all = 0;
    t -> SetBranchStatus( "sum_eT_all", true );
    t -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
    t -> SetBranchStatus( "sum_eT_cemc", true );
    t -> SetBranchAddress( "sum_eT_cemc", &sum_eT_cemc );
    t -> SetBranchStatus( "sum_eT_hcalin", true );
    t -> SetBranchAddress( "sum_eT_hcalin", &sum_eT_hcalin );
    t -> SetBranchStatus( "sum_eT_hcalout", true );
    t -> SetBranchAddress( "sum_eT_hcalout", &sum_eT_hcalout );
    
    // jets
    float jet_R = 0.3;  
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_eta = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_unsub_pT = 0;
    t -> SetBranchStatus("jet_E", true);
    t -> SetBranchStatus("jet_pT", true);
    t -> SetBranchStatus("jet_eta", true);
    t -> SetBranchStatus("jet_phi", true);
    t -> SetBranchStatus("jet_unsub_E", true);
    t -> SetBranchStatus("jet_unsub_pT", true);
    t -> SetBranchAddress("jet_E", &jet_E);
    t -> SetBranchAddress("jet_pT", &jet_pT);
    t -> SetBranchAddress("jet_eta", &jet_eta);
    t -> SetBranchAddress("jet_phi", &jet_phi);
    t -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
    t -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);
    std::vector< float > * tjet_E = 0;
    std::vector< float > * tjet_pT = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;
    bool has_truthjets = false;
    if ( t -> GetBranch("truth_jet_E") != nullptr ) 
    {
        has_truthjets = true;
        t -> SetBranchStatus("truth_jet_E", true);
        t -> SetBranchStatus("truth_jet_pT", true);
        t -> SetBranchStatus("truth_jet_eta", true);
        t -> SetBranchStatus("truth_jet_phi", true);
        t -> SetBranchAddress("truth_jet_E", &tjet_E);
        t -> SetBranchAddress("truth_jet_pT", &tjet_pT);
        t -> SetBranchAddress("truth_jet_eta", &tjet_eta);
        t -> SetBranchAddress("truth_jet_phi", &tjet_phi);
    }

    TProfile * p_sumeT_cent = new TProfile( "p_sumeT_cent", "p_sumeT_cent", 100, 0, 100 , "s" );    
    TProfile * p_sumeT_cemc_cent = new TProfile( "p_sumeT_cemc_cent", "p_sumeT_cemc_cent", 100, 0, 100 , "s" );
    TProfile * p_sumeT_hcalin_cent = new TProfile( "p_sumeT_hcalin_cent", "p_sumeT_hcalin_cent", 100, 0, 100 , "s" );
    TProfile * p_sumeT_hcalout_cent = new TProfile( "p_sumeT_hcalout_cent", "p_sumeT_hcalout_cent", 100, 0, 100 , "s" );
    TProfile * p_mbdQ_cent = new TProfile( "p_mbdQ_cent", "p_mbdQ_cent", 100, 0, 100 , "s" );

    TH2F * h2_sumeT_cent = new TH2F( "h2_sumeT_cent", "h2_sumeT_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_cemc_cent = new TH2F( "h2_sumeT_cemc_cent", "h2_sumeT_cemc_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_hcalin_cent = new TH2F( "h2_sumeT_hcalin_cent", "h2_sumeT_hcalin_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_sumeT_hcalout_cent = new TH2F( "h2_sumeT_hcalout_cent", "h2_sumeT_hcalout_cent", 100, 0, 100, 210, -100, 2000);
    TH2F * h2_mbdQ_cent = new TH2F( "h2_mbdQ_cent", "h2_mbdQ_cent", 100, 0, 100, 210, -100, 2000);

    TH1F * h1_cent = new TH1F( "h1_cent", "h1_cent", 100, 0, 100 );
    std::cout << "Beginning preliminary event loop over " << nentries << " entries..." << std::endl;
    
    // make preliminary histograms
    for ( int ientry = 0; 
        ientry < nentries; 
        ++ientry 
    )
    {
        if ( ientry % ( nentries/10 ) == 0 ) 
        {
            std::cout << "Preliminary loop: Processing entry " << ientry << " / " << nentries << std::endl;
        }

        // z vertex cut only for preliminary histograms
        t -> GetEntry(ientry);

        float sumeT_corr = sum_eT_all;
        int n_jets_reco = 0;
        int n_accepted_reco = 0;
        float eT1_reco = -1;
        float eT2_reco = -1;
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        {
            n_jets_reco = static_cast<int>( jet_pT->size() );
            for ( int ijet = 0; 
                ijet < n_jets_reco; 
                ++ijet 
            ) 
            {
                if ( jet_E->at(ijet) < energy_min || !AnaUtils::accept_jet_eta( jet_eta->at(ijet), zvrtx, jet_R ) ) 
                { 
                    continue; 
                }
                accepted_reco_jets.push_back( std::make_pair( ijet, jet_pT->at(ijet) ) );
            }

            // sort by pT descending
            std::sort( accepted_reco_jets.begin(), 
                accepted_reco_jets.end(), 
                []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
                {
                    return a.second > b.second;
                } 
            );
        
            n_accepted_reco = static_cast<int>( accepted_reco_jets.size() );
            if ( n_accepted_reco > 0 ) 
            {
                int ijet1_reco = accepted_reco_jets[0].first;
                eT1_reco = jet_E->at(ijet1_reco) / cosh( jet_eta->at(ijet1_reco) );
                sumeT_corr -= eT1_reco;
            }
            if ( n_accepted_reco > 1 ) 
            {
                int ijet2_reco = accepted_reco_jets[1].first;
                eT2_reco = jet_E->at(ijet2_reco) / cosh( jet_eta->at(ijet2_reco) );
                sumeT_corr -= eT2_reco;
            }
        } // end reco jet


        p_sumeT_cent -> Fill( cent-0.5, sumeT_corr );
        p_sumeT_cemc_cent -> Fill( cent-0.5, sum_eT_cemc );
        p_sumeT_hcalin_cent -> Fill( cent-0.5, sum_eT_hcalin );
        p_sumeT_hcalout_cent -> Fill( cent-0.5, sum_eT_hcalout );
        p_mbdQ_cent -> Fill( cent-0.5, mbd_q_N + mbd_q_S );
        h2_sumeT_cent -> Fill( cent - 0.5, sumeT_corr );
        h2_sumeT_cemc_cent -> Fill( cent - 0.5, sum_eT_cemc );
        h2_sumeT_hcalin_cent -> Fill( cent - 0.5, sum_eT_hcalin );
        h2_sumeT_hcalout_cent -> Fill( cent - 0.5, sum_eT_hcalout );
        h2_mbdQ_cent -> Fill( cent - 0.5, mbd_q_N + mbd_q_S );
        h1_cent -> Fill( cent );

    } // end preliminary event loop

    std::cout << "Preliminary loop complete." << std::endl;
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    auto tout = new TTree("T", "T");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    if ( t -> GetBranch("b") != nullptr )
    {
        tout -> Branch("b", &b, "b/F");
    }
    if ( t -> GetBranch("psi2") != nullptr )
    {
        tout -> Branch("psi2", &psi2, "psi2/F");
    }
    tout -> Branch("dpsi2", &dpsi2, "dpsi2/F");
    if ( t -> GetBranch("dpsi2_truth") != nullptr ) 
    {
        tout -> Branch("dpsi2_truth", &dpsi2_truth, "dpsi2_truth/F");
    }
    tout -> Branch("mbd_q_N", &mbd_q_N, "mbd_q_N/F");
    tout -> Branch("mbd_q_S", &mbd_q_S, "mbd_q_S/F");
    tout -> Branch("mbd_t_N", &mbd_t_N, "mbd_t_N/F");
    tout -> Branch("mbd_t_S", &mbd_t_S, "mbd_t_S/F");

    tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
    tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
    tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    
    float sum_eT_corr = 0;
    tout -> Branch("sum_eT_all", &sum_eT_corr, "sum_eT_all/F");
    tout -> Branch("jet_E", &jet_E);
    tout -> Branch("jet_pT", &jet_pT);
    tout -> Branch("jet_eta", &jet_eta);
    tout -> Branch("jet_phi", &jet_phi);
    tout -> Branch("jet_unsub_E", &jet_unsub_E);
    tout -> Branch("jet_unsub_pT", &jet_unsub_pT);
    if ( t -> GetBranch("truth_jet_E") != nullptr ) 
    {
        tout -> Branch("truth_jet_E", &tjet_E);
        tout -> Branch("truth_jet_pT", &tjet_pT);
        tout -> Branch("truth_jet_eta", &tjet_eta);
        tout -> Branch("truth_jet_phi", &tjet_phi);
    }

    std::cout << "Beginning event loop over " << nentries << " entries..." << std::endl;

    int events_total[100] = {0};
    int events_passed[100] = {0};
    int events_failed[100] = {0};

    TH1F * h_sumeT = new TH1F( "h_sumeT", "h_sumeT", 210, -100, 2000 );
    TH1F * h_sumeT_cemc = new TH1F( "h_sumeT_cemc", "h_sumeT_cemc", 210, -100, 2000 );
    TH1F * h_sumeT_hcalin = new TH1F( "h_sumeT_hcalin", "h_sumeT_hcalin", 210, -100, 2000 );
    TH1F * h_sumeT_hcalout = new TH1F( "h_sumeT_hcalout", "h_sumeT_hcalout", 210, -100, 2000 );
    TH1F * h_mbdQ = new TH1F( "h_mbdQ", "h_mbdQ", 210, -100, 2000 );
    TH1F * h_zvrtx = new TH1F( "h_zvrtx", "h_zvrtx", 200, -100, 100 );
    TH1F * h_cent = new TH1F( "h_cent", "h_cent", 100, 0, 100 );

    for ( int ientry = 0; 
        ientry < nentries; 
        ++ientry )
    {
        if ( ientry % (nentries/10) == 0 ) 
        {
            std::cout << "Processing entry " << ientry  << " / " << nentries << std::endl;
        }

        t -> GetEntry(ientry);

        sum_eT_corr = sum_eT_all;
        int n_jets_reco = 0;
        int n_accepted_reco = 0;
        float eT1_reco = -1;
        float eT2_reco = -1;
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        {
            n_jets_reco = static_cast<int>( jet_pT->size() );
            for ( int ijet = 0; 
                ijet < n_jets_reco; 
                ++ijet 
            ) 
            {
                if ( jet_E->at(ijet) < energy_min || !AnaUtils::accept_jet_eta( jet_eta->at(ijet), zvrtx, jet_R ) ) 
                { 
                    continue; 
                }
                accepted_reco_jets.push_back( std::make_pair( ijet, jet_pT->at(ijet) ) );
            }

            // sort by pT descending
            std::sort( accepted_reco_jets.begin(), 
                accepted_reco_jets.end(), 
                []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
                {
                    return a.second > b.second;
                } 
            );
        
            n_accepted_reco = static_cast<int>( accepted_reco_jets.size() );
            if ( n_accepted_reco > 0 ) 
            {
                int ijet1_reco = accepted_reco_jets[0].first;
                eT1_reco = jet_E->at(ijet1_reco) / cosh( jet_eta->at(ijet1_reco) );
                sum_eT_corr -= eT1_reco;
            }
            if ( n_accepted_reco > 1 ) 
            {
                int ijet2_reco = accepted_reco_jets[1].first;
                eT2_reco = jet_E->at(ijet2_reco) / cosh( jet_eta->at(ijet2_reco) );
                sum_eT_corr -= eT2_reco;
            }

        } // end reco jet


        auto mean_eT = p_sumeT_cent -> GetBinContent( cent );
        auto sigma_eT = p_sumeT_cent -> GetBinError( cent );
        auto lower_cut = mean_eT - 3.5 * sigma_eT;
        auto upper_cut = mean_eT + 3.5 * sigma_eT;
        events_total[ cent - 1 ]++;
        if ( sum_eT_corr < lower_cut || sum_eT_corr > upper_cut )
        {
            events_failed[ cent - 1 ]++;
            continue;
        }
        events_passed[ cent - 1 ]++;

        h_sumeT -> Fill( sum_eT_corr );
        h_sumeT_cemc -> Fill( sum_eT_cemc );
        h_sumeT_hcalin -> Fill( sum_eT_hcalin );
        h_sumeT_hcalout -> Fill( sum_eT_hcalout );
        h_mbdQ -> Fill( mbd_q_N + mbd_q_S );
        h_zvrtx -> Fill( zvrtx );
        h_cent -> Fill( cent );

        tout -> Fill();

    } // end event loop

    auto h_eff = new TH1F( "h_eff", "h_eff", 100, 0, 100 );
    for ( int i = 0; i < 100; ++i )
    {
        double eff = 0;
        if ( events_total[i] > 0 )
        {
            eff = static_cast<double>( events_passed[i] ) / static_cast<double>( events_total[i] );
        }
        h_eff -> SetBinContent( i+1, eff );
    }
    
    fout -> cd();
    tout -> Write();
    
    h_sumeT_cemc -> GetXaxis() -> SetTitle("Sum E_{T}^{CEMC} [GeV]");
    h_sumeT_cemc -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_cemc -> Write();
    
    h_sumeT_hcalin -> GetXaxis() -> SetTitle("Sum E_{T}^{HCALin} [GeV]");
    h_sumeT_hcalin -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_hcalin -> Write();
    
    h_sumeT_hcalout -> GetXaxis() -> SetTitle("Sum E_{T}^{HCALout} [GeV]");
    h_sumeT_hcalout -> GetYaxis() -> SetTitle("Counts");
    h_sumeT_hcalout -> Write();
    
    h_cent -> Write();
    h1_cent -> Write();
    
    h_mbdQ -> GetXaxis() -> SetTitle("Q_{MBD} [ADC]");
    h_mbdQ -> GetYaxis() -> SetTitle("Counts");
    h_mbdQ -> Write();

    h_zvrtx -> GetXaxis() -> SetTitle("Z_{vtx} [cm]");
    h_zvrtx -> GetYaxis() -> SetTitle("Counts");
    h_zvrtx -> Write();

    h_sumeT -> GetXaxis() -> SetTitle("Sum E_{T} [GeV]");
    h_sumeT -> GetYaxis() -> SetTitle("Counts");
    h_sumeT -> Write();
  
    h_eff -> GetXaxis() -> SetTitle("Centrality [%]");
    h_eff -> GetYaxis() -> SetTitle("Eff.");
    h_eff -> Write();
   
    p_sumeT_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T} #rangle [GeV]");
    p_sumeT_cent -> Write();
   
    h2_sumeT_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_cent -> GetYaxis() -> SetTitle("Sum E_{T} [GeV]");
    h2_sumeT_cent -> Write();
    
    p_sumeT_cemc_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_cemc_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{CEMC} #rangle [GeV]");
    p_sumeT_cemc_cent -> Write();
   
    h2_sumeT_cemc_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_cemc_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{CEMC} [GeV]");
    h2_sumeT_cemc_cent -> Write();
    
    p_sumeT_hcalin_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_hcalin_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{HCALin} #rangle [GeV]");
    p_sumeT_hcalin_cent -> Write();
   
    h2_sumeT_hcalin_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_hcalin_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{HCALin} [GeV]");
    h2_sumeT_hcalin_cent -> Write();
    
    p_sumeT_hcalout_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_sumeT_hcalout_cent -> GetYaxis() -> SetTitle("#langle #Sigma E_{T}^{HCALout} #rangle [GeV]");
    p_sumeT_hcalout_cent -> Write();
   
    h2_sumeT_hcalout_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_sumeT_hcalout_cent -> GetYaxis() -> SetTitle("Sum E_{T}^{HCALout} [GeV]");
    h2_sumeT_hcalout_cent -> Write();
    
    p_mbdQ_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    p_mbdQ_cent -> GetYaxis() -> SetTitle("#langle Q_{MBD} #rangle [ADC]");
    p_mbdQ_cent -> Write();
   
    h2_mbdQ_cent -> GetXaxis() -> SetTitle("Centrality [%]");
    h2_mbdQ_cent -> GetYaxis() -> SetTitle("Q_{MBD} [ADC]");
    h2_mbdQ_cent -> Write();
   
    std::string histonly_file = output_file;

    histonly_file.replace( histonly_file.find(".root"), 5, "_histsonly.root" );

    auto fout_histsonly = TFile::Open( histonly_file.c_str(), "RECREATE" );
    fout_histsonly -> cd();
    h_sumeT -> Write();
    h_sumeT_cemc -> Write();
    h_sumeT_hcalin -> Write();
    h_sumeT_hcalout -> Write();
    h_mbdQ -> Write();
    h_zvrtx -> Write();
    h_eff -> Write();
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> Write();
    p_sumeT_cemc_cent -> Write();
    h2_sumeT_cemc_cent -> Write();
    p_sumeT_hcalin_cent -> Write();
    h2_sumeT_hcalin_cent -> Write();
    p_sumeT_hcalout_cent -> Write();
    h2_sumeT_hcalout_cent -> Write();
    p_mbdQ_cent -> Write();
    h2_mbdQ_cent -> Write();
    fout_histsonly -> Close();
    fout -> Close();

    std::cout << "Wrote histograms only file: " << histonly_file << std::endl;
    std::cout << "makeWeights() complete." << std::endl;
    
    
    return makeJetWeights( 
        output_file, 
        "calib_pre_is_grl_run2auau.root",
        pt1_min, 
        pt1_max, 
        pt2_min, 
        pt2_max, 
        energy_min, 
        deta_min, 
        max_abs_zvrtx, 
        jet_abs_eta_max );
}






#endif // _MAKE_WEIGHTS_C_