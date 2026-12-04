#ifndef _CALC_DPHI_C_
#define _CALC_DPHI_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

int calc_dphi_cent( 
    const std::string & infile = "/sphenix/user/tmengel/JSTG-TF-03/macros/jetv2_reweight/calibs/calib_run31_MB_scaled111_jets.root",
    const std::string & outfile = "test.root",
    const std::string & wfile   = "/sphenix/user/tmengel/JSTG-TF-03/macros/jetv2_reweight/calibs/calib_run2auau_preIS_2025_grl.root",
    const float pt1_min         = 8.0, 
    const float pt1_max         = 1e6,
    const float pt2_min         = 8.0, 
    const float pt2_max         = 1e6,
    const float energy_min      = 0.0,
    const float deta_min        = 0.8,
    const float max_abs_zvrtx   = 100.0,
    const float jet_abs_eta_max = 1.1 - 0.3
) 
{

    float jetpT_reco_max = 120.0;
    float jetE_reco_min = energy_min;
    float jetpT_reco_min = 8.0;
    float jetpT_truth_min = 5.0;
    
    bool do_sumeT_weights = ( wfile != "" );
    bool has_truth_jets = false;
    bool has_dpsi2 = false;

    // print input parameters
    {
        std::cout << "calc_dphi_debug calc_dphi()" << std::endl;
        std::cout << "Input file: " << infile << std::endl;
        std::cout << "Output directory: " << outfile << std::endl;
        
        if ( do_sumeT_weights ) 
        {
            std::cout << "\tUsing sum_eT weights from file: " << wfile << std::endl;
        } 
        else
        {
            std::cout << "\tNo sum_eT weight file provided, proceeding without weights." << std::endl;
        }
        if ( pt1_min >= 0 )
        {
            if ( pt1_max != 1e6 ) 
            {
                std::cout << "\t" << pt1_min << " < pT1 <= " << pt1_max << " GeV" << std::endl;
            }
            else 
            {
                std::cout << "\tpT1 >= " << pt1_min << " GeV" << std::endl;
            }
        }
        if ( pt2_min >= 0 )
        {
            if ( pt2_max != 1e6 ) 
            {
                std::cout << "\t" << pt2_min << " < pT2 <= " << pt2_max << " GeV" << std::endl;
            }
            else 
            {
                std::cout << "\tpT2 >= " << pt2_min << " GeV" << std::endl;
            }
        }
        std::cout << "\tMinimum jet pT (reco): " << jetpT_reco_min << " GeV" << std::endl;
        std::cout << "\tMinimum jet E (reco): " << jetE_reco_min << " GeV" << std::endl;
        std::cout << "\tMinimum jet pT (truth): " << jetpT_truth_min << " GeV" << std::endl;
        std::cout << "\tMax |jet eta| (reco): " << jet_abs_eta_max << std::endl;
        if ( deta_min >= 0 ) 
        {
            std::cout << "\tMinimum |deta| between jets: " << deta_min << std::endl;
        }
        if ( max_abs_zvrtx < 1e6 ) 
        {
            std::cout << "\tMaximum |zvrtx| cut: " << max_abs_zvrtx << " cm" << std::endl;
        }
     
    }        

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
    std::cout << "\tTotal number of events in TTree: " << nentries << std::endl;
    if ( nentries < 1 )
    {
        std::cerr << "Error: No entries in TTree." << std::endl;
        return -1;
    }
    t -> SetBranchStatus("*", false); // disable all branches

    int cent = -1;
    float zvrtx = 0; 
    float b = 0; 
    float psi2 = -999;  
    float sum_eT_cemc = 0;
    float sum_eT_hcalin = 0;
    float sum_eT_hcalout = 0; 
    float sum_eT_all = 0;
    const float jet_R = 0.3;  
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_eta = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * tjet_E = 0;
    std::vector< float > * tjet_pT = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;

    // initialize branches
    {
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
            has_dpsi2 = true;
            std::cout << "\tFound psi2 branch." << std::endl;
        }
       

        t -> SetBranchStatus( "sum_eT_all", true );
        t -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
        t -> SetBranchStatus( "sum_eT_cemc", true );
        t -> SetBranchAddress( "sum_eT_cemc", &sum_eT_cemc );
        t -> SetBranchStatus( "sum_eT_hcalin", true );
        t -> SetBranchAddress( "sum_eT_hcalin", &sum_eT_hcalin );
        t -> SetBranchStatus( "sum_eT_hcalout", true );
        t -> SetBranchAddress( "sum_eT_hcalout", &sum_eT_hcalout );

        t -> SetBranchStatus("jet_E", true);
        t -> SetBranchStatus("jet_pT", true);
        t -> SetBranchStatus("jet_eta", true);
        t -> SetBranchStatus("jet_phi", true);
        t -> SetBranchAddress("jet_E", &jet_E);
        t -> SetBranchAddress("jet_pT", &jet_pT);
        t -> SetBranchAddress("jet_eta", &jet_eta);
        t -> SetBranchAddress("jet_phi", &jet_phi);

        if ( t -> GetBranch("truth_jet_E") != nullptr )
        {
            t -> SetBranchStatus("truth_jet_E", true);
            t -> SetBranchStatus("truth_jet_pT", true);
            t -> SetBranchStatus("truth_jet_eta", true);
            t -> SetBranchStatus("truth_jet_phi", true);
            t -> SetBranchAddress("truth_jet_E", &tjet_E);
            t -> SetBranchAddress("truth_jet_pT", &tjet_pT);
            t -> SetBranchAddress("truth_jet_eta", &tjet_eta);
            t -> SetBranchAddress("truth_jet_phi", &tjet_phi);
            has_truth_jets = true;
            std::cout << "\tFound truth jet branches." << std::endl;
        }
        else if( t -> GetBranch("tjet_E") != nullptr )
        {
            t -> SetBranchStatus("tjet_E", true);
            t -> SetBranchStatus("tjet_pT", true);
            t -> SetBranchStatus("tjet_eta", true);
            t -> SetBranchStatus("tjet_phi", true);
            t -> SetBranchAddress("tjet_E", &tjet_E);
            t -> SetBranchAddress("tjet_pT", &tjet_pT);
            t -> SetBranchAddress("tjet_eta", &tjet_eta);
            t -> SetBranchAddress("tjet_phi", &tjet_phi);
            has_truth_jets = true;
            std::cout << "\tFound tjet branches." << std::endl;
        }

    }

    TH2F * h2_all = nullptr;
    TH2F * h2_targ = nullptr;


    TH2F * h2_sumeT_cent_original = nullptr;
    TH2F * h2_sumeT_cent_target = nullptr;
    TH2F * h2_sumeT_cent_weights = nullptr;
    {
        h2_sumeT_cent_original = (TH2F*) fin->Get("h2_sumeT_cent") -> Clone("h2_sumeT_cent_original");
        h2_sumeT_cent_original -> SetDirectory(0); // detach from file
        h2_all = (TH2F*) fin->Get("h2_sumeT_cent") -> Clone("h2_all");
        h2_all -> SetDirectory(0);

        auto p_sumeT_cent_original = (TProfile*) fin->Get("p_sumeT_cent") -> Clone("p_sumeT_cent_original");
        p_sumeT_cent_original -> SetDirectory(0);
        for ( int i = 1; i <= h2_sumeT_cent_original->GetNbinsX(); ++i )
        {
            float mean = p_sumeT_cent_original -> GetBinContent( i );
            float sigma = p_sumeT_cent_original -> GetBinError( i );
            float min_val = mean - 3.5 * sigma;
            float max_val = mean + 3.5 * sigma;
            for ( int j = 1; j <= h2_sumeT_cent_original->GetNbinsY(); ++j )
            {
                float val = h2_sumeT_cent_original -> GetYaxis() -> GetBinCenter( j );
                if ( val < min_val || val > max_val )
                {
                    h2_sumeT_cent_original -> SetBinContent( i, j, 0 );
                }
            }
        }
        
        if ( do_sumeT_weights )
        {
            std::cout << "Initalizing sum_eT vs cent weights from file: " << wfile << std::endl;
            auto fw = TFile::Open( wfile.c_str(), "READ" );
            if ( !fw || !fw->IsOpen() )
            {
                std::cerr << "Error: Could not open weight file: " << wfile << std::endl;
                return -1;
            }
            
            h2_sumeT_cent_target = (TH2F*) fw->Get("h2_sumeT_cent") -> Clone("h2_sumeT_cent_target");
            auto p_sumeT_cent_target = (TProfile*) fw->Get("p_sumeT_cent") -> Clone("p_sumeT_cent_target");
            h2_sumeT_cent_weights = (TH2F*) h2_sumeT_cent_target -> Clone("h2_sumeT_cent_weights");
            h2_targ = (TH2F*) fw->Get("h2_sumeT_cent") -> Clone("h2_targ");

           
            h2_sumeT_cent_target -> SetDirectory(0); // detach from file
            h2_sumeT_cent_weights -> SetDirectory(0);
            p_sumeT_cent_target -> SetDirectory(0);
            h2_targ -> SetDirectory(0);
            fw -> Close();

            // zero out target h2 values outside of +- 3.5 sigma of mean 
            // for ( int i = 1; i <= h2_sumeT_cent_target->GetNbinsX(); ++i )
            // {
            //     float mean = p_sumeT_cent_target -> GetBinContent( i );
            //     float sigma = p_sumeT_cent_target -> GetBinError( i );
            //     float min_val = mean - 3.5 * sigma;
            //     float max_val = mean + 3.5 * sigma;
            //     for ( int j = 1; j <= h2_sumeT_cent_target->GetNbinsY(); ++j )
            //     {
            //         float val = h2_sumeT_cent_target -> GetYaxis() -> GetBinCenter( j );
            //         if ( val < min_val || val > max_val )
            //         {
            //             h2_sumeT_cent_target -> SetBinContent( i, j, 0 );
            //         }
            //     }
            // }

            std::cout << "\tWeight histogram loaded from file." << std::endl;
            
            auto htmp = (TH2F*) h2_sumeT_cent_original -> Clone("h2_tmp");
            htmp -> Scale( 1.0 / htmp->Integral() );
            h2_sumeT_cent_weights -> Scale( 1.0 / h2_sumeT_cent_weights->Integral() );
            h2_sumeT_cent_weights -> Divide( htmp );
            delete htmp;
            std::cout << "\tWeights calculated." << std::endl;
            // for each x bin, normalize all y bins by integral in that x bin 
            // for ( int icent = 1; 
            //     icent <= h2_sumeT_cent_weights->GetNbinsX();
            //     ++icent 
            // )
            // {
            //     h2_sumeT_cent_original -> GetXaxis() -> SetRange( icent, icent );
            //     h2_sumeT_cent_target -> GetXaxis() -> SetRange( icent, icent );

            //     auto h_slice_org = (TH1F*) h2_sumeT_cent_original -> ProjectionY( "_slice_org", icent, icent );
            //     auto h_slice_tgt = (TH1F*) h2_sumeT_cent_target -> ProjectionY( "_slice_tgt", icent, icent );

            //     h_slice_org -> Scale( 1.0 / h_slice_org -> Integral() );
            //     h_slice_tgt -> Scale( 1.0 / h_slice_tgt -> Integral() );
            //     h_slice_tgt -> Divide( h_slice_org );
            //     // the values in h_slice_tgt are now the weights for this cent bin, set these in the weights histogram
            //     for ( int isumeT = 1;
            //         isumeT <= h2_sumeT_cent_weights->GetNbinsY();
            //         ++isumeT
            //     )
            //     {
            //         float weight = h_slice_tgt -> GetBinContent( isumeT );
            //         if ( !std::isfinite(weight) || weight < 0 )
            //         {
            //             weight = 0;
            //         }
            //         h2_sumeT_cent_weights -> SetBinContent( icent, isumeT, weight );
            //     }

            //     delete h_slice_org;
            //     delete h_slice_tgt;   
           
            //     // reset x axis range
            //     h2_sumeT_cent_original -> GetXaxis() -> SetRange( 1, h2_sumeT_cent_weights->GetNbinsX() );
            //     h2_sumeT_cent_target -> GetXaxis() -> SetRange( 1, h2_sumeT_cent_weights->GetNbinsX() );
           
            // } // end loop over cent bins to calculate weights
           

        } // end if do_sumeT_weights
        else 
        {
            std::cout << "\tNo weight file provided, proceeding without weights." << std::endl;
            h2_sumeT_cent_target = (TH2F*) h2_sumeT_cent_original -> Clone("h2_sumeT_cent_target");
            h2_sumeT_cent_weights = (TH2F*) h2_sumeT_cent_original -> Clone("h2_sumeT_cent_weights");
            for ( int i = 1; i <= h2_sumeT_cent_weights->GetNbinsX(); ++i )
            {
                for ( int j = 1; j <= h2_sumeT_cent_weights->GetNbinsY(); ++j )
                {
                    h2_sumeT_cent_weights->SetBinContent( i, j, 1.0 );
                }
            }
        } // end if do_sumeT_weights
    }

    TH1F * h1_sumeT_original = nullptr;
    TH1F * h1_sumeT_target = nullptr;
    TH1F * h1_sumeT_weights = nullptr;
    {
        h1_sumeT_original = (TH1F*) fin->Get("h_sumeT") -> Clone("h1_sumeT_original");
        h1_sumeT_original -> SetDirectory(0); // detach from file
        if ( do_sumeT_weights )
        {
            std::cout << "Initalizing sum_eT weights from file: " << wfile << std::endl;
            auto fw = TFile::Open( wfile.c_str(), "READ" );
            if ( !fw || !fw->IsOpen() )
            {
                std::cerr << "Error: Could not open weight file: " << wfile << std::endl;
                return -1;
            }
            
            h1_sumeT_target = (TH1F*) fw->Get("h_sumeT") -> Clone("h1_sumeT_target");
            h1_sumeT_weights = (TH1F*) h1_sumeT_target -> Clone("h1_sumeT_weights");

            h1_sumeT_target -> SetDirectory(0); // detach from file
            h1_sumeT_weights -> SetDirectory(0);

            fw -> Close();
            std::cout << "\tWeight histogram loaded from file." << std::endl;
            
            // divide by input sumeT to get weights
            h1_sumeT_weights -> Scale( 1.0 / h1_sumeT_weights->Integral() );
            auto htmp = (TH1F*) h1_sumeT_original -> Clone("h1_tmp");
            htmp -> Scale( 1.0 / htmp->Integral() );
            h1_sumeT_weights -> Divide( htmp );
            delete htmp;
            std::cout << "\tWeights calculated." << std::endl;
        }
        else 
        {
            std::cout << "\tNo weight file provided, proceeding without weights." << std::endl;
            h1_sumeT_target = (TH1F*) h1_sumeT_original -> Clone("h1_sumeT_target");
            h1_sumeT_weights  =(TH1F*)  h1_sumeT_original -> Clone("h1_sumeT_weights");
            for ( int i = 1; i <= h1_sumeT_weights->GetNbinsX(); ++i )  { h1_sumeT_weights->SetBinContent( i, 1.0 ); }
        }
    }

    const float cent_bins[] = { 0 , 10 , 30, 50, 100  };
    const int n_cent_bins = sizeof(cent_bins) / sizeof(float) - 1;
    TH1F * h1_ww[ n_cent_bins ];
    TH1F * h1_all = (TH1F*) h2_all -> ProjectionY("h1_all");
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h2_targ -> GetXaxis() -> SetRange( h2_targ->GetXaxis()->FindBin( cent_bins[i] ) , h2_targ->GetXaxis()->FindBin( cent_bins[i+1] ) - 1 );
        h1_ww[i] = (TH1F*) h2_targ -> ProjectionY( Form("h1_ww_cent_%d_%d", (int)cent_bins[i], (int)cent_bins[i+1]) );
        h1_ww[i] -> Divide( h1_all );
    }

    const int n_sumeT_bins = 210;
    const float sumeT_min = -100;
    const float sumeT_max = 2000;
    float sumeT_bins[ n_sumeT_bins + 1 ];
    for ( int i = 0; i <= n_sumeT_bins; ++i )
    {
        sumeT_bins[i] = sumeT_min + i * (sumeT_max - sumeT_min) / n_sumeT_bins;
    }

    const int n_dphi_bins = 32;
    const float dphi_min = 0;
    const float dphi_max = TMath::Pi();
    float dphi_bins[ n_dphi_bins + 1 ];
    for ( int i = 0; i <= n_dphi_bins; ++i )
    {
        dphi_bins[i] = dphi_min + i * (dphi_max - dphi_min) / n_dphi_bins;
    }

    const int n_phi_bins = 64;
    const float phi_min = -TMath::Pi();
    const float phi_max = TMath::Pi();
    float phi_bins[ n_phi_bins + 1 ];
    for ( int i = 0; i <= n_phi_bins; ++i )
    {
        phi_bins[i] = phi_min + i * (phi_max - phi_min) / n_phi_bins;
    }

    const int n_eta_bins = 50;
    const float eta_min = -1.5;
    const float eta_max = 1.5;
    float eta_bins[ n_eta_bins + 1 ];
    for ( int i = 0; i <= n_eta_bins; ++i )
    {
        eta_bins[i] = eta_min + i * (eta_max - eta_min) / n_eta_bins;
    }

    const int n_dpsi_bins = 16;
    const float dpsi_min = 0;
    const float dpsi_max = TMath::Pi()/2;
    float dpsi_bins[ n_dpsi_bins + 1 ];
    for ( int i = 0; i <= n_dpsi_bins; ++i )
    {
        dpsi_bins[i] = dpsi_min + i * (dpsi_max - dpsi_min) / n_dpsi_bins;
    }

    // const int n_cent_bins = 100;
    // const float cent_min = 0;
    // const float cent_max = 100;
    // float cent_bins[ n_cent_bins + 1 ];
    // for ( int i = 0; i <= n_cent_bins; ++i )
    // {
    //     cent_bins[i] = cent_min + i * (cent_max - cent_min) / n_cent_bins;
    // }

    const int n_pT_bins = 100;
    const float pT_min = 0;
    const float pT_max = 100;
    float pT_bins[ n_pT_bins + 1 ];
    for ( int i = 0; i <= n_pT_bins; ++i )
    {
        pT_bins[i] = pT_min + i * (pT_max - pT_min) / n_pT_bins;
    }

    const int n_weight_bins = 100;
    const float weight_min = 0;
    const float weight_max = 2;
    float weight_bins[ n_weight_bins + 1 ];
    for ( int i = 0; i <= n_weight_bins; ++i )
    {
        weight_bins[i] = weight_min + i * (weight_max - weight_min) / n_weight_bins;
    }

    // histograms dphi
    auto h2_dphi_sumeT_incl = new TH2F( "h2_dphi_sumeT_incl", "h2_dphi_sumeT_incl", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins);
    auto h2_dphi_sumeT_incl_deta = new TH2F( "h2_dphi_sumeT_incl_deta", "h2_dphi_sumeT_incl_deta", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins);
    auto h2_dphi_sumeT_excl = new TH2F( "h2_dphi_sumeT_excl", "h2_dphi_sumeT_excl", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins);

    auto h2_dphi_cent_incl = new TH2F( "h2_dphi_cent_incl", "h2_dphi_cent_incl", n_dphi_bins, dphi_bins, n_cent_bins, cent_bins);
    auto h2_dphi_cent_incl_deta = new TH2F( "h2_dphi_cent_incl_deta", "h2_dphi_cent_incl_deta", n_dphi_bins, dphi_bins, n_cent_bins, cent_bins);
    auto h2_dphi_cent_excl = new TH2F( "h2_dphi_cent_excl", "h2_dphi_cent_excl", n_dphi_bins, dphi_bins, n_cent_bins, cent_bins);
    
    auto h3_dphi_sumeT_cent_incl = new TH3F( "h3_dphi_sumeT_cent_incl", "h3_dphi_sumeT_cent_incl", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins, n_cent_bins, cent_bins);
    auto h3_dphi_sumeT_cent_incl_deta = new TH3F( "h3_dphi_sumeT_cent_incl_deta", "h3_dphi_sumeT_cent_incl_deta", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins, n_cent_bins, cent_bins);
    auto h3_dphi_sumeT_cent_excl = new TH3F( "h3_dphi_sumeT_cent_excl", "h3_dphi_sumeT_cent_excl", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins, n_cent_bins, cent_bins);
    
    // histograms for normalization
    auto h1_nlead_sumeT = new TH1F( "h1_nlead_sumeT", "h1_nlead_sumeT", n_sumeT_bins, sumeT_bins); // for normalization later
    auto h1_nlead_cent = new TH1F( "h1_nlead_cent", "h1_nlead_cent", n_cent_bins, cent_bins); // for normalization later
    auto h2_nlead_sumeT_cent = new TH2F( "h2_nlead_sumeT_cent", "h2_nlead_sumeT_cent", n_sumeT_bins, sumeT_bins, n_cent_bins, cent_bins); // for normalization later

    auto h1_nevents_sumeT = new TH1F( "h1_nevents_sumeT", "h1_nevents_sumeT", n_sumeT_bins, sumeT_bins); // to count events per sumeT bin
    auto h1_nevents_cent = new TH1F( "h1_nevents_cent", "h1_nevents_cent", n_cent_bins, cent_bins); // to count events per cent bin
    auto h2_nevents_sumeT_cent = new TH2F( "h2_nevents_sumeT_cent", "h2_nevents_sumeT_cent", n_sumeT_bins, sumeT_bins, n_cent_bins, cent_bins); // to count events per sumeT and cent bin

    auto h2_nevents_njets_sumeT = new TH2F( "h2_nevents_njets_sumeT", "h2_nevents_njets_sumeT", n_pT_bins, pT_bins, n_sumeT_bins, sumeT_bins); // to count events per n_jets and sumeT bin
    auto h2_nevents_njets_cent = new TH2F( "h2_nevents_njets_cent", "h2_nevents_njets_cent", n_pT_bins, pT_bins, n_cent_bins, cent_bins); // to count events per n_jets and cent bin

    auto h1_pT1 = new TH1F( "h1_pT1", "h1_pT1", n_pT_bins, pT_bins );
    auto h1_sumeT = new TH1F( "h1_sumeT", "h1_sumeT", n_sumeT_bins, sumeT_bins );
    auto h1_sumeT_org = new TH1F( "h1_sumeT_org", "h1_sumeT_org", n_sumeT_bins, sumeT_bins );

    auto h2_sumeT_cent = new TH2F( "h_sumeT_cent", "h_sumeT_cent", n_sumeT_bins, sumeT_bins, n_cent_bins, cent_bins );
    auto h2_sumeT_cent_org = new TH2F( "h2_sumeT_cent_org", "h2_sumeT_cent_org", n_sumeT_bins, sumeT_bins, n_cent_bins, cent_bins );

    auto h1_cent = new TH1F( "h1_cent", "h1_cent", n_cent_bins, cent_bins );

    // dpsi histograms
    auto h1_dpsi = new TH1F( "h1_dpsi", "h1_dpsi", n_dpsi_bins, dpsi_bins );
    auto h2_njets_dpsi2_sumeT = new TH2F( "h2_njets_dpsi2_sumeT", "h2_njets_dpsi2_sumeT", n_dpsi_bins, dpsi_bins, n_sumeT_bins, sumeT_bins );
    auto h2_nlead_dpsi2_sumeT = new TH2F( "h2_nlead_dpsi2_sumeT", "h2_nlead_dpsi2_sumeT", n_dpsi_bins, dpsi_bins, n_sumeT_bins, sumeT_bins );

    // geometry histograms
    auto h3_phi1_jetpT_sumeT = new TH3F( "h3_phi1_jetpT_sumeT", "h3_phi1_jetpT_sumeT", n_phi_bins, phi_bins, n_pT_bins, pT_bins, n_sumeT_bins, sumeT_bins );
    auto h3_eta1_jetpT_sumeT = new TH3F( "h3_eta1_jetpT_sumeT", "h3_eta1_jetpT_sumeT", n_eta_bins, eta_bins, n_pT_bins, pT_bins, n_sumeT_bins, sumeT_bins );
    auto h3_phi1_jetpT_cent = new TH3F( "h3_phi1_jetpT_cent", "h3_phi1_jetpT_cent", n_phi_bins, phi_bins, n_pT_bins, pT_bins, n_cent_bins, cent_bins );
    auto h3_eta1_jetpT_cent = new TH3F( "h3_eta1_jetpT_cent", "h3_eta1_jetpT_cent", n_eta_bins, eta_bins, n_pT_bins, pT_bins, n_cent_bins, cent_bins );
    
    auto h3_phi_jetpT_sumeT = new TH3F( "h3_phi_jetpT_sumeT", "h3_phi_jetpT_sumeT", n_phi_bins, phi_bins, n_pT_bins, pT_bins, n_sumeT_bins, sumeT_bins );
    auto h3_eta_jetpT_sumeT = new TH3F( "h3_eta_jetpT_sumeT", "h3_eta_jetpT_sumeT", n_eta_bins, eta_bins, n_pT_bins, pT_bins, n_sumeT_bins, sumeT_bins );
    auto h3_phi_jetpT_cent = new TH3F( "h3_phi_jetpT_cent", "h3_phi_jetpT_cent", n_phi_bins, phi_bins, n_pT_bins, pT_bins, n_cent_bins, cent_bins );
    auto h3_eta_jetpT_cent = new TH3F( "h3_eta_jetpT_cent", "h3_eta_jetpT_cent", n_eta_bins, eta_bins, n_pT_bins, pT_bins, n_cent_bins, cent_bins );

    auto h2_dphi_sumeT_incl_phi1_top = new TH2F( "h2_dphi_sumeT_incl_phi1_top", "h2_dphi_sumeT_incl_phi1_top", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins );
    auto h2_dphi_sumeT_incl_phi1_bottom = new TH2F( "h2_dphi_sumeT_incl_phi1_bottom", "h2_dphi_sumeT_incl_phi1_bottom", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins );
    auto h2_dphi_sumeT_incl_phi1_west = new TH2F( "h2_dphi_sumeT_incl_phi1_west", "h2_dphi_sumeT_incl_phi1_west", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins );
    auto h2_dphi_sumeT_incl_phi1_east = new TH2F( "h2_dphi_sumeT_incl_phi1_east", "h2_dphi_sumeT_incl_phi1_east", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins );

    auto h1_phi_top = new TH1F( "h1_phi_top", "h1_phi_top", n_phi_bins, phi_bins );
    auto h1_phi_bottom = new TH1F( "h1_phi_bottom", "h1_phi_bottom", n_phi_bins, phi_bins );
    auto h1_phi_west = new TH1F( "h1_phi_west", "h1_phi_west", n_phi_bins, phi_bins );
    auto h1_phi_east = new TH1F( "h1_phi_east", "h1_phi_east", n_phi_bins, phi_bins );
   
    auto h2_phi_dijet_sumeT = new TH2F( "h2_phi_dijet_sumeT", "h2_phi_dijet_sumeT", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins );
    auto h2_phi_dijet_cent = new TH2F( "h2_phi_dijet_cent", "h2_phi_dijet_cent", n_dphi_bins, dphi_bins, n_cent_bins, cent_bins );
    auto h2_dphi_sumeT_incl_phi1_vert = new TH2F( "h2_dphi_sumeT_incl_phi1_vert", "h2_dphi_sumeT_incl_phi1_vert", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins );
    auto h2_dphi_sumeT_incl_phi1_horz = new TH2F( "h2_dphi_sumeT_incl_phi1_horz", "h2_dphi_sumeT_incl_phi1_horz", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins );

    auto h2_dphi_sumeT_incl_eta1_neg = new TH2F( "h2_dphi_sumeT_incl_eta1_neg", "h2_dphi_sumeT_incl_eta1_neg", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins);
    auto h2_dphi_sumeT_incl_eta1_pos = new TH2F( "h2_dphi_sumeT_incl_eta1_pos", "h2_dphi_sumeT_incl_eta1_pos", n_dphi_bins, dphi_bins, n_sumeT_bins, sumeT_bins);

    auto h1_eta_neg = new TH1F( "h1_eta_neg", "h1_eta_neg", n_eta_bins, eta_bins );
    auto h1_eta_pos = new TH1F( "h1_eta_pos", "h1_eta_pos", n_eta_bins, eta_bins );

    // weight histograms
    auto h1_WsumeT = new TH1F( "h1_WsumeT", "h1_WsumeT", n_weight_bins, weight_bins );
    auto p1_WsumeT_sumeT = new TProfile( "p1_WsumeT_sumeT", "p1_WsumeT_sumeT", n_sumeT_bins, sumeT_bins );
    auto p1_WsumeT_dpsi = new TProfile( "p1_WsumeT_dpsi", "p1_WsumeT_dpsi", n_dpsi_bins, dpsi_bins );
    auto p1_WsumeT_dphi = new TProfile( "p1_WsumeT_dphi", "p1_WsumeT_dphi", n_dphi_bins, dphi_bins );
    auto p1_WsumeT_cent = new TProfile( "p1_WsumeT_cent", "p1_WsumeT_cent", n_cent_bins, cent_bins );
    
    
    std::cout << "Beginning event loop over " << nentries << " entries..." << std::endl;
    
    static bool first = true;

    
    auto get_sumeT_weight = [&]( const float sumeT , const int cent ) -> float 
    {
        int centbin = h2_
        // if ( !do_sumeT_weights || !h2_sumeT_cent_weights ) 
        // {
        //     return 1.0;
        // }
        // int icent = h2_sumeT_cent_weights -> GetXaxis() -> FindBin( cent - 0.5 );
        // int isumeT = h2_sumeT_cent_weights -> GetYaxis() -> FindBin( sumeT );
        // if ( icent < 1 
        //     || icent > h2_sumeT_cent_weights -> GetNbinsX() 
        //     || isumeT < 1 
        //     || isumeT > h2_sumeT_cent_weights -> GetNbinsY()
        // )
        // {
        //     std::cerr << "Warning: sum_eT weight out of range for cent = " << cent << ", sum_eT = " << sumeT << ", setting weight to 1.0" << std::endl;
        //     return 1.0;
        // }
        // double weight = h2_sumeT_cent_weights -> GetBinContent( icent, isumeT );
        // if ( weight < 0 
        //     || !std::isfinite(weight) )
        // {            
        //     std::cerr << "Warning: sum_eT weight <= 0 or not finite for cent = " << cent << ", sum_eT = " << sumeT << ", setting weight to 1.0" << std::endl;
        //     weight = 1.0;
        // }
        // return weight;
    };
    
    auto get_sumeT_weight_1D = [&]( const float sumeT ) 
    {
        if ( !do_sumeT_weights || !h1_sumeT_weights ) 
        {
            return 1.0;
        }
        int bin = h1_sumeT_weights -> FindBin( sumeT );
        if ( bin < 1 || bin > h1_sumeT_weights -> GetNbinsX() ) 
        {
            return 0.0;
        }
        double weight = h1_sumeT_weights -> GetBinContent( bin );
        if ( weight <= 0 ) 
        {
            std::cerr << "Warning: sum_eT weight <= 0 for sum_eT = " << sumeT << ", setting weight to 1.0" << std::endl;
            weight = 0.0;
        }
        return weight;
    };
    
    for ( int ientry = 0; 
        ientry < nentries; 
        ++ientry 
    )
    {
        if ( ientry % ( nentries /10 ) == 0 ) 
        {
            std::cout << "Processing entry " << ientry << " / " << nentries << std::endl;
        }

        t -> GetEntry(ientry);

        if ( TMath::Abs(zvrtx) > max_abs_zvrtx )  
        { 
            continue; 
        }

        // weights
        double w = get_sumeT_weight( sum_eT_all, cent );
        // double w = get_sumeT_weight_1D( sum_eT_all );
        // if ( w < 0 ) 
        // {
        //     continue;
        // }
        
        h1_nevents_sumeT -> Fill( sum_eT_all , w );
        h1_nevents_cent -> Fill( cent , w );
        h2_nevents_sumeT_cent -> Fill( sum_eT_all, cent, w );

        int njets_above_thresh = 0;

        // truth jets if available
        int n_jets_truth = 0;
        int n_accepted_truth = 0;
        float pT1_truth = -1;
        float eta1_truth = -999;
        float phi1_truth = -999;
        float dpsi2_truth = -999;
        std::vector< std::pair< int, float > > accepted_truth_jets {};
        if ( has_truth_jets )
        {
            n_jets_truth = static_cast<int>( tjet_pT->size() );
            for ( int ijet = 0; 
                ijet < n_jets_truth; 
                ++ijet 
            ) 
            {
                if ( std::fabs( tjet_eta->at(ijet) ) > jet_abs_eta_max 
                    || tjet_pT->at(ijet) < jetpT_truth_min 
                )
                { 
                    continue; 
                }
                accepted_truth_jets.push_back( std::make_pair( ijet, tjet_pT->at(ijet) ) );
            }

            // sort by pT descending
            std::sort( accepted_truth_jets.begin(), 
                accepted_truth_jets.end(), 
                []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
                {
                    return a.second > b.second;
                } 
            );

            n_accepted_truth = static_cast<int>( accepted_truth_jets.size() );
            if ( n_accepted_truth > 0 ) 
            {
                int ijet1_truth = accepted_truth_jets[0].first;
                phi1_truth = tjet_phi->at(ijet1_truth);
                eta1_truth = tjet_eta->at(ijet1_truth);
                pT1_truth = tjet_pT->at(ijet1_truth);
                dpsi2_truth = AnaUtils::get_dpsi2( psi2 , phi1_truth );
            }
        
        } // end truth jets

        int n_jets_reco = 0;
        int n_accepted_reco = 0;
        float pT1_reco = -1;
        float eta1_reco = -999;
        float phi1_reco = -999;
        float dpsi2_reco = -999;
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        {
            n_jets_reco = static_cast<int>( jet_pT->size() );
            for ( int ijet = 0; 
                ijet < n_jets_reco; 
                ++ijet 
            ) 
            {
                if ( jet_pT->at(ijet) < jetpT_reco_min 
                    || jet_pT->at(ijet) > jetpT_reco_max 
                    || jet_E->at(ijet) < jetE_reco_min
                    || std::fabs( jet_eta->at(ijet) ) > jet_abs_eta_max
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
                phi1_reco = jet_phi->at(ijet1_reco);
                eta1_reco = jet_eta->at(ijet1_reco);
                pT1_reco = jet_pT->at(ijet1_reco);
                dpsi2_reco = AnaUtils::get_dpsi2( psi2 , phi1_reco );
            }
        
        } // end reco jets
   
        // no jets above threshold, skip event
        if ( n_accepted_reco == 0 ) 
        { 
            continue; 
        }

        h2_nevents_njets_sumeT -> Fill( 1.0*n_accepted_reco, sum_eT_all, w );
        h2_nevents_njets_cent -> Fill( 1.0*n_accepted_reco, cent, w );
        h1_sumeT -> Fill( sum_eT_all , w );
        h1_sumeT_org -> Fill( sum_eT_all );
        h2_sumeT_cent_org -> Fill( sum_eT_all, cent );

        h2_sumeT_cent -> Fill( sum_eT_all, cent , w );
        h1_cent -> Fill( cent , w );

        if ( pT1_reco < pt1_min || pT1_reco > pt1_max )
        { 
            continue; 
        }

        h1_pT1 -> Fill( pT1_reco , w );
        h1_nlead_sumeT -> Fill( sum_eT_all , w );
        h1_nlead_cent -> Fill( cent , w );
        h2_nlead_sumeT_cent -> Fill( sum_eT_all, cent , w );        
        
        float dpsi_used = -999;
        {
            if ( has_truth_jets && has_dpsi2 )
            {
                dpsi_used = dpsi2_truth; 
                if ( first ) 
                {
                    std::cout << "Using truth jet dpsi2 for events with truth jets." << std::endl;
                    first = false;
                }
            }
            else if ( has_dpsi2 )
            { 
                dpsi_used = dpsi2_reco; 
                if ( first ) 
                {
                    std::cout << "Using reco jet dpsi2 for events without truth jets." << std::endl;
                    first = false;
                }
            }

        }
       
        h1_WsumeT -> Fill( w );
        p1_WsumeT_sumeT -> Fill( sum_eT_all, w );
        p1_WsumeT_dpsi -> Fill( dpsi_used, w );
        p1_WsumeT_cent -> Fill( cent, w );

        h1_dpsi -> Fill( dpsi_used , w );
        h2_njets_dpsi2_sumeT -> Fill( dpsi_used, sum_eT_all , w );
        h2_nlead_dpsi2_sumeT -> Fill( dpsi_used, sum_eT_all , w );

        // geometry histograms for leading jet
        bool t1 = AnaUtils::phi_top( phi1_reco );
        bool b1 = AnaUtils::phi_bottom( phi1_reco );
        bool w1 = AnaUtils::phi_west( phi1_reco );
        bool e1 = AnaUtils::phi_east( phi1_reco );
        bool eta1_neg = AnaUtils::eta_neg( eta1_reco );
        bool eta1_pos = AnaUtils::eta_pos( eta1_reco );
        bool vert1 = (t1 || b1 );
        bool horz1 = (w1 || e1 );
   
        if ( t1 )
        {
            h1_phi_top -> Fill( phi1_reco , w );
        }
        if ( b1 )
        {
            h1_phi_bottom -> Fill( phi1_reco , w );
        }
        if ( w1 )
        {
            h1_phi_west -> Fill( phi1_reco , w );
        }
        if ( e1 )
        {
            h1_phi_east -> Fill( phi1_reco , w );
        }
        if ( eta1_neg )
        {
            h1_eta_neg -> Fill( eta1_reco , w );
        }
        if ( eta1_pos )
        {
            h1_eta_pos -> Fill( eta1_reco , w );
        }

        h3_phi1_jetpT_sumeT -> Fill( phi1_reco, pT1_reco, sum_eT_all , w );
        h3_eta1_jetpT_sumeT -> Fill( eta1_reco, pT1_reco, sum_eT_all , w );
        h3_phi1_jetpT_cent -> Fill( phi1_reco, pT1_reco, cent , w );
        h3_eta1_jetpT_cent -> Fill( eta1_reco, pT1_reco, cent , w );
        h3_phi_jetpT_sumeT -> Fill( phi1_reco, pT1_reco, sum_eT_all , w );
        h3_eta_jetpT_sumeT -> Fill( eta1_reco, pT1_reco, sum_eT_all , w );
        h3_phi_jetpT_cent -> Fill( phi1_reco, pT1_reco, cent , w );
        h3_eta_jetpT_cent -> Fill( eta1_reco, pT1_reco, cent , w );
        
        for ( int isub = 1; 
            isub < n_accepted_reco; 
            ++isub 
        ) 
        {
            
            int   jjet   = accepted_reco_jets[isub].first;
            float jphi   = jet_phi -> at( jjet );
            float jpT    = jet_pT  -> at( jjet );
            float jeta   = jet_eta -> at( jjet );
           
            float jdphi  = AnaUtils::dphi_wrap( phi1_reco, jphi );
            float jdeta  = AnaUtils::deta_abs( eta1_reco, jeta );
            float jdpsi2 = AnaUtils::get_dpsi2( psi2, jphi );

            h3_phi_jetpT_sumeT -> Fill( jphi, jpT, sum_eT_all , w );
            h3_eta_jetpT_sumeT -> Fill( jeta, jpT, sum_eT_all , w );
            h3_phi_jetpT_cent -> Fill( jphi, jpT, cent , w );
            h3_eta_jetpT_cent -> Fill( jeta, jpT, cent , w );
            h2_njets_dpsi2_sumeT -> Fill( jdpsi2, sum_eT_all , w );

            if ( jpT < pt2_min || jpT >= pt2_max ) 
            { 
                continue; 
            } 

            p1_WsumeT_dphi -> Fill( jdphi, w );

            // see if back-to-back with leading jet
            if ( jdphi >= (7.0/8.0) * TMath::Pi() ) 
            { 
                float dijet_axis = phi1_reco;
                if ( dijet_axis < 0 ) 
                {
                    dijet_axis = jphi;
                }

                h2_phi_dijet_sumeT -> Fill( dijet_axis, sum_eT_all , w );
                h2_phi_dijet_cent -> Fill( dijet_axis, cent , w );
            }

            if ( vert1 )
            {
                h2_dphi_sumeT_incl_phi1_vert -> Fill( jdphi, sum_eT_all, w );
            }
            if ( horz1 )
            {
                h2_dphi_sumeT_incl_phi1_horz -> Fill( jdphi, sum_eT_all, w );
            }
            if ( t1 )
            {
                h2_dphi_sumeT_incl_phi1_top -> Fill( jdphi, sum_eT_all, w );
            }
            if ( b1 )
            {
                h2_dphi_sumeT_incl_phi1_bottom -> Fill( jdphi, sum_eT_all, w );
            }
            if ( w1 )
            {
                h2_dphi_sumeT_incl_phi1_west -> Fill( jdphi , sum_eT_all, w );
            }
            if ( e1 )
            {
                h2_dphi_sumeT_incl_phi1_east -> Fill( jdphi, sum_eT_all, w );
            }
            if ( eta1_neg )
            {
                h2_dphi_sumeT_incl_eta1_neg -> Fill( jdphi, sum_eT_all, w );
            }
            if ( eta1_pos )
            {
                h2_dphi_sumeT_incl_eta1_pos -> Fill( jdphi, sum_eT_all, w );
            }

            if ( isub == 1 ) // first sublead 
            {
                h2_dphi_sumeT_excl -> Fill( jdphi, sum_eT_all , w );
                h2_dphi_cent_excl -> Fill( jdphi, cent , w );
                h3_dphi_sumeT_cent_excl -> Fill( jdphi, sum_eT_all, cent , w );
            }

            h2_dphi_sumeT_incl -> Fill( jdphi, sum_eT_all, w );
            h2_dphi_cent_incl -> Fill( jdphi, cent , w );
            h3_dphi_sumeT_cent_incl -> Fill( jdphi, sum_eT_all, cent , w );

            if ( jdeta >= deta_min ) 
            {   
                h2_dphi_sumeT_incl_deta -> Fill( jdphi, sum_eT_all, w );
                h2_dphi_cent_incl_deta -> Fill( jdphi, cent , w );
                h3_dphi_sumeT_cent_incl_deta -> Fill( jdphi, sum_eT_all, cent , w );
            }
                   
        } // end loop over subleading jets

    } // end event loop

    std::cout << "\tEvent loop complete, writing output file..." << std::endl;

    {
        auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
        fout -> cd();
        h2_dphi_sumeT_incl -> Write();
        h2_dphi_sumeT_incl_deta -> Write();
        h2_dphi_sumeT_excl -> Write();

        h2_dphi_cent_incl -> Write();
        h2_dphi_cent_incl_deta -> Write();
        h2_dphi_cent_excl -> Write();

        h3_dphi_sumeT_cent_incl -> Write();
        h3_dphi_sumeT_cent_incl_deta -> Write();
        h3_dphi_sumeT_cent_excl -> Write();

        h1_nlead_sumeT -> Write();
        h1_nlead_cent -> Write();
        h2_nlead_sumeT_cent -> Write();

        h1_nevents_sumeT -> Write();
        h1_nevents_cent -> Write();
        h2_nevents_sumeT_cent -> Write();

        h2_nevents_njets_sumeT -> Write();
        h2_nevents_njets_cent -> Write();

        h1_pT1 -> Write();
        h1_sumeT -> Write();
        h2_sumeT_cent -> Write();
        h1_cent -> Write();
        h1_sumeT_org -> Write();
        h2_sumeT_cent_org -> Write();

        h1_dpsi -> Write();
        h2_njets_dpsi2_sumeT -> Write();
        h2_nlead_dpsi2_sumeT -> Write();

        h3_phi1_jetpT_sumeT -> Write();
        h3_eta1_jetpT_sumeT -> Write();
        h3_phi1_jetpT_cent -> Write();
        h3_eta1_jetpT_cent -> Write();

        h3_phi_jetpT_sumeT -> Write();
        h3_eta_jetpT_sumeT -> Write();
        h3_phi_jetpT_cent -> Write();
        h3_eta_jetpT_cent -> Write();

        h2_dphi_sumeT_incl_phi1_top -> Write();
        h2_dphi_sumeT_incl_phi1_bottom -> Write();
        h2_dphi_sumeT_incl_phi1_west -> Write();
        h2_dphi_sumeT_incl_phi1_east -> Write();

        h1_phi_top -> Write();
        h1_phi_bottom -> Write();
        h1_phi_west -> Write();
        h1_phi_east -> Write();


        h2_phi_dijet_sumeT -> Write();
        h2_phi_dijet_cent -> Write();
        h2_dphi_sumeT_incl_phi1_vert -> Write();
        h2_dphi_sumeT_incl_phi1_horz -> Write();

        h2_dphi_sumeT_incl_eta1_neg -> Write();
        h2_dphi_sumeT_incl_eta1_pos -> Write();
  
        h1_eta_neg -> Write();
        h1_eta_pos -> Write();

        h1_WsumeT -> Write();
        p1_WsumeT_sumeT -> Write();
        p1_WsumeT_dpsi -> Write();
        p1_WsumeT_dphi -> Write();
        p1_WsumeT_cent -> Write();

        h2_sumeT_cent_original -> Write();
        h2_sumeT_cent_target -> Write();
        h2_sumeT_cent_weights -> Write();

        fout -> Close();
    }
    std::cout << "\tOutput file written to: " << outfile << std::endl;
    std::cout << "calc_dphi() complete." << std::endl;

    fin -> Close();
    return 0;

}

struct pt1pt2Parms
{
    float pt1_min;
    float pt1_max;
    float pt2_min;
    float pt2_max;
};


int calc_dphi(const int jobid = 0)
{

    // constants
    const float energy_min      = 0.0;
    const float deta_min        = 0.8;
    const float max_abs_zvrtx   = 100.0;
    const float jet_abs_eta_max = 1.1 - 0.3;
    const float pt1_min           = 25.0;
    const float pt1_max           = 1e6;
    const float pt2_min           = 8.0;
    const float pt2_max           = 1e6;
    const std::string outdir = "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_cent_v5";
    gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );
   
    const std::string infile = "/sphenix/user/tmengel/DeltaPhiAna/macros/run2auau/calib_pre_is_grl_run2auau.root";
    const std::string wfile = "";
    const std::string outfile = Form( "%s/dphi_pre_is_grl_run2auau_w_none_pt1_%.0f-%.0f_pt2_%.0f-%.0f_z%d_deta%.0f_minJetE%d_absEta%.0f.root", 
        outdir.c_str(), 
        10*pt1_min, 10*pt1_max,
        10*pt2_min, 10*pt2_max,
        static_cast<int>(max_abs_zvrtx), 10*deta_min, static_cast<int>(energy_min), 10*jet_abs_eta_max );


    std::cout << "Output file: " << outfile << std::endl;
    std::cout << "Input file: " << infile << std::endl;
    std::cout << "Weight file: " << wfile << std::endl;
    int ret = calc_dphi_cent( 
        infile,
        outfile,  
        wfile, 
        pt1_min,
        pt1_max,
        pt2_min,
        pt2_max,
        energy_min,
        deta_min,
        max_abs_zvrtx,
        jet_abs_eta_max
    );
    if ( ret != 0 ) 
    {
        std::cerr << "Error in calc_dphi_cent with infile: " << infile << ", outfile: " << outfile << ", wfile: " << wfile << std::endl;
        return ret;
    }

    const std::string infile2 = "/sphenix/user/tmengel/DeltaPhiAna/macros/calib_jet20_all.root";
    const std::string wfile2 = "/sphenix/user/tmengel/DeltaPhiAna/macros/run2auau/calib_pre_is_grl_run2auau.root";
    const std::string outfile2 = Form( "%s/dphi_jet20_all_w_pre_is_grl_run2auau_pt1_%.0f-%.0f_pt2_%.0f-%.0f_z%d_deta%.0f_minJetE%d_absEta%.0f.root", 
        outdir.c_str(), 
        10*pt1_min, 10*pt1_max,
        10*pt2_min, 10*pt2_max,
        static_cast<int>(max_abs_zvrtx), 10*deta_min, static_cast<int>(energy_min), 10*jet_abs_eta_max );
    return calc_dphi_cent( 
        infile2,
        outfile2,  
        wfile2, 
        pt1_min,
        pt1_max,
        pt2_min,
        pt2_max,
        energy_min,
        deta_min,
        max_abs_zvrtx,
        jet_abs_eta_max
    );

}
// int calc_dphi(const int jobid = 0)
// {

//     // constants
//     const float energy_min      = 0.0;
//     const float deta_min        = 0.8;
//     const float max_abs_zvrtx   = 100.0;
//     const float jet_abs_eta_max = 1.1 - 0.3;

//     const std::string datdir = "/sphenix/user/tmengel/JSTG-TF-03/macros/jetv2_reweight/calibs";
//     const std::string outdir = "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d";
//     gSystem -> Exec( Form( "mkdir -p %s", outdir.c_str() ) );

//     const std::vector< std::string > mc_samples = {
//         "run31_MB_scaled111_jets",
//         "run31_MB_unscaled_jets",
//         "overlay_scaled111",
//         "Jet30_scaled_clean_hadded_v2",
//     };
//     const std::vector< std::string > data_samples = {
//         "run2auau_ana509_2024p022_v001_grl",
//         "run2auau_preIS_2025_grl"
//     };
//     std::vector < std::pair< std::string, std::string > > samples {};

    
//     for ( const auto& mc : mc_samples ) 
//     {
//         for ( const auto& data : data_samples ) 
//         {
//             samples.push_back( std::make_pair( mc.c_str(), data.c_str() ) );
//         }
//     }
//     for ( const auto& data : data_samples ) 
//     {
//         // don't reweight data to itself
//         samples.push_back( std::make_pair( data, "" ) );
//     }
//     const int n_samples = static_cast<int>( samples.size() );
   
//     const std::vector< pt1pt2Parms > pt1pt2_vec = {
//         { 8.0, 1e6, 8.0, 1e6 },
//         { 25.0, 1e6, 8.0, 1e6 },
//         { 25.0, 1e6, 10.1, 1e6 },
//         { 25.0, 35.0, 10.1, 1e6 },
//         { 25.0*(1 - 0.06), 35.0*(1 - 0.06), 10.1*(1 - 0.06), 1e6 },
//     };
//     const int n_pt1pt2 = static_cast<int>( pt1pt2_vec.size() );

//     const int n_jobs = n_samples * n_pt1pt2;
//     if ( jobid < 0 || jobid >= n_jobs ) 
//     {
//         std::cerr << "Error: jobid " << jobid << " is out of range [0, " << n_jobs-1 << "]" << std::endl;
//         return 1;
//     }

//     const int sample_index = jobid / n_pt1pt2;
//     const int pt1pt2_index = jobid % n_pt1pt2;

//     // const int pt1pt2_index = 4;
//     // const int sample_index = 9;
//     std::cout << "Job ID: " << jobid << " / " << n_jobs << std::endl;
//     std::cout << "Processing sample pair index: " << sample_index << " / " << n_samples << std::endl;
//     std::cout << "Processing pt1/pt2 cut index: " << pt1pt2_index << " / " << n_pt1pt2 << std::endl;
//     std::cout << "Sample pair: " << samples[sample_index].first << " (MC) and " << samples[sample_index].second << " (Data)" << std::endl;
//     std::cout << "pt1 cut: " << pt1pt2_vec[pt1pt2_index].pt1_min << " - " << pt1pt2_vec[pt1pt2_index].pt1_max << " GeV" << std::endl;
//     std::cout << "pt2 cut: " << pt1pt2_vec[pt1pt2_index].pt2_min << " - " << pt1pt2_vec[pt1pt2_index].pt2_max << " GeV" << std::endl;

//     //  "/sphenix/user/tmengel/JSTG-TF-03/macros/mdc2-scaling/haddedv2/jet20_all.root"
//     // std::string outfile = Form( "%s/dphi_%s_w_%s_pt1_%.0f-%.0f_pt2_%.0f-%.0f_z%d_deta%.0f_minJetE%d_absEta%.0f.root", 
//     //     outdir.c_str(), 
//     //     samples[sample_index].first.c_str(), 
//     //     samples[sample_index].second.empty() ? "none" : samples[sample_index].second.c_str(),
//     //     10*pt1pt2_vec[pt1pt2_index].pt1_min, 10*pt1pt2_vec[pt1pt2_index].pt1_max, 
//     //     10*pt1pt2_vec[pt1pt2_index].pt2_min, 10*pt1pt2_vec[pt1pt2_index].pt2_max, 
//     //     static_cast<int>(max_abs_zvrtx), 10*deta_min, static_cast<int>(energy_min), 10*jet_abs_eta_max );
//     // std::string infile = Form( "%s/calib_%s.root", datdir.c_str(), samples[sample_index].first.c_str() );
//     // std::string wfile = samples[sample_index].second.empty() ? "" : Form( "%s/calib_%s.root", datdir.c_str(), samples[sample_index].second.c_str() );


//     std::string outfile = Form( "%s/dphi_%s_w_%s_pt1_%.0f-%.0f_pt2_%.0f-%.0f_z%d_deta%.0f_minJetE%d_absEta%.0f.root", 
//         outdir.c_str(), 
//         samples[sample_index].first.c_str(), 
//         samples[sample_index].second.empty() ? "none" : samples[sample_index].second.c_str(),
//         10*pt1pt2_vec[pt1pt2_index].pt1_min, 10*pt1pt2_vec[pt1pt2_index].pt1_max, 
//         10*pt1pt2_vec[pt1pt2_index].pt2_min, 10*pt1pt2_vec[pt1pt2_index].pt2_max, 
//         static_cast<int>(max_abs_zvrtx), 10*deta_min, static_cast<int>(energy_min), 10*jet_abs_eta_max );
//     std::string infile = "/sphenix/user/tmengel/JSTG-TF-03/macros/mdc2-scaling/haddedv2/jet20_all.root";
//     std::string wfile = samples[sample_index].second.empty() ? "" : Form( "%s/calib_%s.root", datdir.c_str(), samples[sample_index].second.c_str() );


//     std::cout << "Output file: " << outfile << std::endl;
//     std::cout << "Input file: " << infile << std::endl;
//     std::cout << "Weight file: " << wfile << std::endl;
//     return calc_dphi_cent( 
//         infile,
//         outfile,  
//         wfile, 
//         pt1pt2_vec[pt1pt2_index].pt1_min, 
//         pt1pt2_vec[pt1pt2_index].pt1_max, 
//         pt1pt2_vec[pt1pt2_index].pt2_min, 
//         pt1pt2_vec[pt1pt2_index].pt2_max,
//         energy_min,
//         deta_min,
//         max_abs_zvrtx,
//         jet_abs_eta_max
//     );

// }


#endif // calc_dphi_C