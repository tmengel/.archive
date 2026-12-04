#ifndef _SKIM_JET_C_
#define _SKIM_JET_C_

#include <AnaUtils.h>

#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

inline const double get_weight( const int pthat , const int nevents_gen ) {
    const std::vector< double > k_weights  =  { 3.997e+06 , 6.218e+04 , 2.502e+03 }; 
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    return ( k_weights.at(pthat_idx) / static_cast<double>(nevents_gen) );
}

inline const std::pair<double, double> get_pt_cuts( const int jetR, const int pthat ) {
    int jetr_idx = jetR - 2;
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    const std::vector< std::vector< double > > k_ptbounds =  { { 10, 20, 30, 60 }, { 10, 21, 32, 60 }, { 10, 21, 32, 60 } }; 
    return std::make_pair( k_ptbounds.at(jetr_idx).at(pthat_idx), k_ptbounds.at(jetr_idx).at(pthat_idx + 1) );
}

inline const float get_jetR( const int jetR ) {
    const std::vector< float > k_jetRs = { 0.2f, 0.3f, 0.4f };
    int jetr_idx = jetR - 2;
    return k_jetRs.at(jetr_idx);
}

inline int skim_sample( const std::string & infile, const std::string & outfile,  const int jetptHat, const int jetR ) {
    std::cout << "Skimming jets with pT hat " << jetptHat << " and jetR " << jetR << std::endl;
    const float jetR_float = get_jetR(jetR);
    const float dR_min = 0.75 * jetR_float;
    const auto [ pt_cut_min, pt_cut_max ] = get_pt_cuts( jetR, jetptHat );
    double weight = get_weight( jetptHat, 3000000 ); // using 3M as a placeholder for number of generated events, will be updated with actual number later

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
    t -> SetBranchStatus( "zvrtx", true );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchStatus( "cent", true );
    t -> SetBranchAddress( "cent", &cent );
    
    float psi2 = 0.0;
    float b = 0.0;
    float ep_angle = 0.0;
    t -> SetBranchStatus( "psi2", true );
    t -> SetBranchAddress( "psi2", &psi2 );
    t -> SetBranchStatus( "b", true );
    t -> SetBranchAddress( "b", &b );
    t -> SetBranchStatus( "ep_angle", true );
    t -> SetBranchAddress( "ep_angle", &ep_angle );

    std::vector< float > * psi_shifted_NS = nullptr;
    float m_g4truth_v2reco, m_g4truth_v3reco;
    t -> SetBranchStatus( "psi_shifted_NS", true );
    t -> SetBranchAddress( "psi_shifted_NS", &psi_shifted_NS );
    t -> SetBranchStatus( "g4truth_v2reco", true );
    t -> SetBranchAddress( "g4truth_v2reco", &m_g4truth_v2reco );
    
    float m_sumeT_cemc { 0.0 };
    float m_sumeT_hcalin { 0.0 };
    float m_sumeT_hcalout { 0.0 };
    t -> SetBranchStatus( "sumeT_cemc", true );
    t -> SetBranchAddress( "sumeT_cemc", &m_sumeT_cemc );
    t -> SetBranchStatus( "sumeT_hcalin", true );
    t -> SetBranchAddress( "sumeT_hcalin", &m_sumeT_hcalin );
    t -> SetBranchStatus( "sumeT_hcalout", true );
    t -> SetBranchAddress( "sumeT_hcalout", &m_sumeT_hcalout );
  
    // jets
    std::vector< float > * rj_e = nullptr;
    std::vector< float > * rj_pt = nullptr;
    std::vector< float > * rj_eta = nullptr;
    std::vector< float > * rj_phi = nullptr;
    std::vector< float > * rj_unsub_pt = nullptr;
    std::vector< float > * rj_unsub_e = nullptr;
    std::vector< float > * tj_e = 0;
    std::vector< float > * tj_pt = 0;
    std::vector< float > * tj_eta = 0;
    std::vector< float > * tj_phi = 0;
    t -> SetBranchStatus( "rj_e", true );
    t -> SetBranchAddress( "rj_e", &rj_e );
    t -> SetBranchStatus( "rj_pt", true );
    t -> SetBranchAddress( "rj_pt", &rj_pt );
    t -> SetBranchStatus( "rj_eta", true );
    t -> SetBranchAddress( "rj_eta", &rj_eta );
    t -> SetBranchStatus( "rj_phi", true );
    t -> SetBranchAddress( "rj_phi", &rj_phi );
    t -> SetBranchStatus( "rj_unsub_pt", true );
    t -> SetBranchAddress( "rj_unsub_pt", &rj_unsub_pt );
    t -> SetBranchStatus( "rj_unsub_e", true );
    t -> SetBranchAddress( "rj_unsub_e", &rj_unsub_e );
    t -> SetBranchStatus( "tj_e", true );
    t -> SetBranchAddress( "tj_e", &tj_e );
    t -> SetBranchStatus( "tj_pt", true );
    t -> SetBranchAddress( "tj_pt", &tj_pt );
    t -> SetBranchStatus( "tj_eta", true );
    t -> SetBranchAddress( "tj_eta", &tj_eta );
    t -> SetBranchStatus( "tj_phi", true );
    t -> SetBranchAddress( "tj_phi", &tj_phi );

    float psi2_sepd = 0.0;
    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T", "T");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    tout -> Branch("weight", &weight, "weight/D");
    tout -> Branch("ep_angle", &ep_angle, "ep_angle/F");
    tout -> Branch("psi2_sepd", &psi2_sepd, "psi2_sepd/F");
    tout -> Branch("psi2_truth", &psi2, "psi2_truth/F");
    tout -> Branch("b", &b, "b/F");
    tout -> Branch("v2_truth", &m_g4truth_v2reco, "v2_truth/F");
    tout -> Branch( "sumeT_cemc", &m_sumeT_cemc, "sumeT_cemc/F" );
    tout -> Branch( "sumeT_hcalin", &m_sumeT_hcalin, "sumeT_hcalin/F" );
    tout -> Branch( "sumeT_hcalout", &m_sumeT_hcalout, "sumeT_hcalout/F" );
    
    std::vector< float > tjet_e_acc {};
    std::vector< float > tjet_pT_acc {};
    std::vector< float > tjet_eta_acc {};
    std::vector< float > tjet_phi_acc {};
    std::vector< int > tjet_rjet_id {};
    tout -> Branch("tj_e", &tjet_e_acc);
    tout -> Branch("tj_pt", &tjet_pT_acc);
    tout -> Branch("tj_eta", &tjet_eta_acc);
    tout -> Branch("tj_phi", &tjet_phi_acc);
    tout -> Branch("tj_rj_id", &tjet_rjet_id);

    std::vector< float > rjet_e_acc {};
    std::vector< float > rjet_pT_acc {};
    std::vector< float > rjet_eta_acc {};
    std::vector< float > rjet_phi_acc {};
    std::vector< float > rjet_unsub_pT_acc {};
    std::vector< float > rjet_unsub_E_acc {};
    std::vector< int > rjet_tj_id_acc {};
    tout -> Branch("rj_e", &rjet_e_acc);
    tout -> Branch("rj_pt", &rjet_pT_acc);
    tout -> Branch("rj_eta", &rjet_eta_acc);
    tout -> Branch("rj_phi", &rjet_phi_acc);
    tout -> Branch("rj_unsub_pt", &rjet_unsub_pT_acc);
    tout -> Branch("rj_unsub_e", &rjet_unsub_E_acc);
    tout -> Branch("rj_tj_id", &rjet_tj_id_acc);

    int truth_nmatched = 0;
    int truth_nunmatched = 0;
    int truth_njets = 0;


    int reco_nmatched = 0;
    int reco_nunmatched = 0;
    int reco_njets = 0;

    int nevents_accepted = 0;
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( i % (nentries / 10) == 0 ) { std::cout << "Processing entry " << i << " / " << nentries << std::endl; }
        
        // clear vectors
        tjet_e_acc.clear();
        tjet_pT_acc.clear();
        tjet_eta_acc.clear();
        tjet_phi_acc.clear();
        tjet_rjet_id.clear();

        rjet_e_acc.clear();
        rjet_pT_acc.clear();
        rjet_eta_acc.clear();
        rjet_phi_acc.clear();
        rjet_unsub_pT_acc.clear();
        rjet_unsub_E_acc.clear();
        rjet_tj_id_acc.clear();
        
        int n_jets_truth = static_cast<int>( tj_pt->size() );
        std::vector< std::pair< int, float > > accepted_truth_jets {};
        for ( int itjet = 0;
            itjet < n_jets_truth;
            ++itjet 
        )
        {
            if ( tj_pt->at(itjet) < 1.0 )
            {
                continue;
            }
            accepted_truth_jets.push_back( std::make_pair( itjet, tj_pt->at(itjet) ) );
        }
        std::sort( accepted_truth_jets.begin(), 
            accepted_truth_jets.end(), 
            []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
            {
                return a.second > b.second;
            } 
        );
        n_jets_truth = static_cast<int>( accepted_truth_jets.size() );
        
        if ( n_jets_truth == 0 )
        {
            continue;
        }

        if ( tj_pt->at( accepted_truth_jets.at(0).first ) < pt_cut_min || tj_pt->at( accepted_truth_jets.at(0).first ) >= pt_cut_max )
        {
            continue;
        }

        int n_jets_reco = static_cast<int>( rj_pt->size() );
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        for ( int ijet = 0; 
            ijet < n_jets_reco; 
            ++ijet ) 
        {
            if ( rj_pt->at(ijet) < 5.0
                || rj_e->at(ijet) <= 0.0
                || !AnaUtils::accept_jet_eta( rj_eta->at(ijet), zvrtx, jetR_float )) 
            {
                continue;
            } 
            accepted_reco_jets.push_back( std::make_pair( ijet, rj_pt->at(ijet) ) );
        }
        std::sort( accepted_reco_jets.begin(), 
            accepted_reco_jets.end(), 
            []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
            {
                return a.second > b.second;
            } 
        );
        n_jets_reco = static_cast<int>( accepted_reco_jets.size() );

        if ( n_jets_reco == 0 )
        {
            continue;
        }

        nevents_accepted++;

        // fill accepted truth jets
        for ( const auto& jet_pair : accepted_truth_jets )
        {
            int itjet = jet_pair.first;
            tjet_e_acc.push_back( tj_e->at(itjet) );
            tjet_pT_acc.push_back( tj_pt->at(itjet) );
            tjet_eta_acc.push_back( tj_eta->at(itjet) );
            tjet_phi_acc.push_back( tj_phi->at(itjet) );
            tjet_rjet_id.push_back( -1 ); 
            truth_njets++;
        }


        // fill accepted reco jets
        for ( const auto& jet_pair : accepted_reco_jets )
        {
            int ijet = jet_pair.first;
            rjet_e_acc.push_back( rj_e->at(ijet) );
            rjet_pT_acc.push_back( rj_pt->at(ijet) );
            rjet_eta_acc.push_back( rj_eta->at(ijet) );
            rjet_phi_acc.push_back( rj_phi->at(ijet) );
            rjet_unsub_pT_acc.push_back( rj_unsub_pt->at(ijet) );
            rjet_unsub_E_acc.push_back( rj_unsub_e->at(ijet) );
            rjet_tj_id_acc.push_back( -1 );
            reco_njets++;
        }
       
        psi2_sepd = -999.0;
        if ( psi_shifted_NS -> size() > 0 )
        {
            psi2_sepd = psi_shifted_NS -> at(0);
        }
        
        // match truth
        for ( int itjet = 0; itjet < tjet_eta_acc.size(); ++itjet )
        {
            float teta = tjet_eta_acc[itjet];
            float tphi = tjet_phi_acc[itjet];
            float this_dr = dR_min; // starting
            int matched_irjet = -1;
            for ( int irjet = 0; irjet < rjet_eta_acc.size(); ++irjet )
            {
                float reta = rjet_eta_acc[irjet];
                float rphi = rjet_phi_acc[irjet];
                float dR = AnaUtils::calc_dr( teta, tphi, reta, rphi );
                if ( dR < this_dr )                
                {
                    this_dr = dR;
                    matched_irjet = irjet;
                }
            }
            // set match info for this truth jet
            tjet_rjet_id[itjet] = matched_irjet;
            if ( matched_irjet == -1 )
            {
                truth_nunmatched++;
            }
            else
            {
                truth_nmatched++;
            }
        }
        // match reco
        for ( int irjet = 0; irjet < rjet_eta_acc.size(); ++irjet )
        {
            float reta = rjet_eta_acc[irjet];
            float rphi = rjet_phi_acc[irjet];
            float this_dr = dR_min; // starting
            int matched_itjet = -1;
            for ( int itjet = 0; itjet < tjet_eta_acc.size(); ++itjet )
            {
                float teta = tjet_eta_acc[itjet];
                float tphi = tjet_phi_acc[itjet];
                float dR = AnaUtils::calc_dr( teta, tphi, reta, rphi );
                if ( dR < this_dr )                
                {
                    this_dr = dR;
                    matched_itjet = itjet;
                }
            }
            rjet_tj_id_acc[irjet] = matched_itjet;
            if ( matched_itjet == -1 )
            {
                reco_nunmatched++;
            }
            else
            {
                reco_nmatched++;
            }

        }

        tout -> Fill();
    

    } // end event loop

    std::cout << "Total truth jets: " << truth_njets << std::endl;
    std::cout << "Matched truth jets: " << truth_nmatched << std::endl;
    std::cout << "Unmatched truth jets: " << truth_nunmatched << std::endl;
    std::cout << "Fraction matched: " << static_cast<float>(truth_nmatched) / static_cast<float>(truth_njets) << std::endl;
    std::cout << "Fraction unmatched: " << static_cast<float>(truth_nunmatched) / static_cast<float>(truth_njets) << std::endl;
    
    std::cout << "Total reco jets: " << reco_njets << std::endl;
    std::cout << "Matched reco jets: " << reco_nmatched << std::endl;
    std::cout << "Unmatched reco jets: " << reco_nunmatched << std::endl;
    std::cout << "Fraction matched: " << static_cast<float>(reco_nmatched) / static_cast<float>(reco_njets) << std::endl;   
    std::cout << "Fraction unmatched: " << static_cast<float>(reco_nunmatched) / static_cast<float>(reco_njets) << std::endl;

    std::cout << "Total events: " << nentries << std::endl;
    std::cout << "Accepted events: " << nevents_accepted << std::endl;
    std::cout << "Fraction accepted: " << static_cast<float>(nevents_accepted) / static_cast<float>(nentries) << std::endl; 

    fout -> cd();
    tout -> Write();
    fout -> Close();
    std::cout << "Output saved to " << outfile << std::endl;
    fin -> Close();
    return 0;
}

inline int merge_all(const std::vector< std::string > & infiles, const std::string & outfile , const bool truth_2_reco ) {
    if ( infiles.size() == 0 )
    {
        std::cerr << "Error: No input files provided for merging." << std::endl;
        return -1;
    }
    TChain * t = new TChain("T");
    for ( const auto& infile : infiles )    {
        t -> Add( infile.c_str() );
        std::cout << "Added file to chain: " << infile << std::endl;
    }
    int nentries = t -> GetEntries();
    std::cout << "Total entries in merged chain: " << nentries << std::endl;

    double weight       = 0.0;
    
    int cent            = -1;
    float zvrtx         = 0.0;

    float b             = 0.0;
    float ep_angle      = 0.0;

    float psi2_truth    = 0.0;
    float psi2_sepd     = 0.0;
    float v2_truth      = 0.0;
    
    float sumeT_cemc    = 0.0;
    float sumeT_hcalin  = 0.0;
    float sumeT_hcalout = 0.0;

    std::vector< float > * tj_e         = nullptr;
    std::vector< float > * tj_pt        = nullptr;
    std::vector< float > * tj_eta       = nullptr;
    std::vector< float > * tj_phi       = nullptr;
    std::vector< int >   * tj_rj_id     = nullptr;

    std::vector< float > * rj_e         = nullptr;
    std::vector< float > * rj_pt        = nullptr;
    std::vector< float > * rj_eta       = nullptr;
    std::vector< float > * rj_phi       = nullptr;
    std::vector< float > * rj_un_pt     = nullptr;
    std::vector< float > * rj_un_e      = nullptr;
    std::vector< int >   * rj_tj_id     = nullptr;

    t -> SetBranchAddress( "weight", &weight );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchAddress( "cent", &cent );
    t -> SetBranchAddress( "b", &b );
    t -> SetBranchAddress( "ep_angle", &ep_angle );
    t -> SetBranchAddress( "psi2_truth", &psi2_truth );
    t -> SetBranchAddress( "psi2_sepd", &psi2_sepd );
    t -> SetBranchAddress( "v2_truth", &v2_truth );
    t -> SetBranchAddress( "sumeT_cemc", &sumeT_cemc );
    t -> SetBranchAddress( "sumeT_hcalin", &sumeT_hcalin );
    t -> SetBranchAddress( "sumeT_hcalout", &sumeT_hcalout );
    t -> SetBranchAddress( "rj_e", &rj_e );
    t -> SetBranchAddress( "rj_pt", &rj_pt );
    t -> SetBranchAddress( "rj_eta", &rj_eta );
    t -> SetBranchAddress( "rj_phi", &rj_phi );
    t -> SetBranchAddress( "rj_unsub_pt", &rj_un_pt );
    t -> SetBranchAddress( "rj_unsub_e", &rj_un_e );
    t -> SetBranchAddress( "rj_tj_id", &rj_tj_id );
    t -> SetBranchAddress( "tj_e", &tj_e );
    t -> SetBranchAddress( "tj_pt", &tj_pt );
    t -> SetBranchAddress( "tj_eta", &tj_eta );
    t -> SetBranchAddress( "tj_phi", &tj_phi );
    t -> SetBranchAddress( "tj_rj_id", &tj_rj_id );

    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    TTree * tout = new TTree("T", "T");
    tout -> Branch("weight", &weight, "weight/D");

    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");

    tout -> Branch("ep_angle", &ep_angle, "ep_angle/F");
    tout -> Branch("psi2_truth", &psi2_truth, "psi2_truth/F");
    tout -> Branch("psi2_sepd", &psi2_sepd, "psi2_sepd/F");

    float sumeT = 0.0;
    tout -> Branch("sumeT" , &sumeT, "sumeT/F");

    std::vector< float > tj_matched_pt {};
    std::vector< float > tj_matched_eta {};
    std::vector< float > tj_matched_phi {};
    std::vector< float > tj_matched_e {};

    std::vector< float > tj_matched_dpsi2_truth {};
    std::vector< float > tj_matched_dpsi2_sepd {};

    std::vector< float > rj_matched_pt {};
    std::vector< float > rj_matched_eta {};
    std::vector< float > rj_matched_phi {};
    std::vector< float > rj_matched_e {};
    std::vector< float > rj_matched_un_pt {};
    std::vector< float > rj_matched_un_e {};
    
    std::vector< float > rj_matched_dpsi2_truth {};
    std::vector< float > rj_matched_dpsi2_sepd {};

    tout -> Branch("tj_pt", &tj_matched_pt);
    tout -> Branch("tj_eta", &tj_matched_eta);
    tout -> Branch("tj_phi", &tj_matched_phi);
    tout -> Branch("tj_e", &tj_matched_e);
    tout -> Branch("tj_dpsi2_truth", &tj_matched_dpsi2_truth);
    tout -> Branch("tj_dpsi2_sepd", &tj_matched_dpsi2_sepd);
    tout -> Branch("rj_pt", &rj_matched_pt);
    tout -> Branch("rj_eta", &rj_matched_eta);
    tout -> Branch("rj_phi", &rj_matched_phi);
    tout -> Branch("rj_e", &rj_matched_e);
    tout -> Branch("rj_un_pt", &rj_matched_un_pt);
    tout -> Branch("rj_un_e", &rj_matched_un_e);
    tout -> Branch("rj_dpsi2_truth", &rj_matched_dpsi2_truth);
    tout -> Branch("rj_dpsi2_sepd", &rj_matched_dpsi2_sepd);

    // loop over entries and fill matched info
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( i % (nentries / 10) == 0 ) { std::cout << "Merging entry " << i << " / " << nentries << std::endl; }

        sumeT = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;

        tj_matched_pt.clear();
        tj_matched_eta.clear();
        tj_matched_phi.clear();
        tj_matched_e.clear();
        tj_matched_dpsi2_truth.clear();
        tj_matched_dpsi2_sepd.clear();

        rj_matched_pt.clear();
        rj_matched_eta.clear();
        rj_matched_phi.clear();
        rj_matched_e.clear();
        rj_matched_un_pt.clear();
        rj_matched_un_e.clear();
        rj_matched_dpsi2_truth.clear();
        rj_matched_dpsi2_sepd.clear();

        if ( psi2_truth < -900.0 || psi2_sepd < -900.0 )
        {
            continue;
        }

        if ( truth_2_reco )
        {
            for ( int itjet = 0; itjet < tj_pt->size(); ++itjet )
            {
                int matched_irjet = tj_rj_id->at(itjet);
                if ( matched_irjet != -1 )
                {
                    tj_matched_pt.push_back( tj_pt->at(itjet) );
                    tj_matched_eta.push_back( tj_eta->at(itjet) );
                    tj_matched_phi.push_back( tj_phi->at(itjet) );
                    tj_matched_e.push_back( tj_e->at(itjet) );
                    tj_matched_dpsi2_truth.push_back( AnaUtils::get_dpsi2( psi2_truth, tj_phi->at(itjet) ) );
                    tj_matched_dpsi2_sepd.push_back( AnaUtils::get_dpsi2( psi2_sepd, tj_phi->at(itjet) ) );
                    
                    rj_matched_pt.push_back( rj_pt->at(matched_irjet) );
                    rj_matched_eta.push_back( rj_eta->at(matched_irjet) );
                    rj_matched_phi.push_back( rj_phi->at(matched_irjet) );
                    rj_matched_e.push_back( rj_e->at(matched_irjet) );
                    rj_matched_un_pt.push_back( rj_un_pt->at(matched_irjet) );
                    rj_matched_un_e.push_back( rj_un_e->at(matched_irjet) );
                    rj_matched_dpsi2_truth.push_back( AnaUtils::get_dpsi2( psi2_truth, rj_phi->at(matched_irjet) ) );
                    rj_matched_dpsi2_sepd.push_back( AnaUtils::get_dpsi2( psi2_sepd, rj_phi->at(matched_irjet) ) );
                }
            }
        }
        else
        {
            for ( int irjet = 0; irjet < rj_pt->size(); ++irjet )
            {
                int matched_itjet = rj_tj_id->at(irjet);
                if ( matched_itjet != -1 )
                {
                    tj_matched_pt.push_back( tj_pt->at(matched_itjet) );
                    tj_matched_eta.push_back( tj_eta->at(matched_itjet) );
                    tj_matched_phi.push_back( tj_phi->at(matched_itjet) );
                    tj_matched_e.push_back( tj_e->at(matched_itjet) );
                    tj_matched_dpsi2_truth.push_back( AnaUtils::get_dpsi2( psi2_truth, tj_phi->at(matched_itjet) ) );
                    tj_matched_dpsi2_sepd.push_back( AnaUtils::get_dpsi2( psi2_sepd, tj_phi->at(matched_itjet) ) );
                    
                    rj_matched_pt.push_back( rj_pt->at(irjet) );
                    rj_matched_eta.push_back( rj_eta->at(irjet) );
                    rj_matched_phi.push_back( rj_phi->at(irjet) );
                    rj_matched_e.push_back( rj_e->at(irjet) );
                    rj_matched_un_pt.push_back( rj_un_pt->at(irjet) );
                    rj_matched_un_e.push_back( rj_un_e->at(irjet) );
                    rj_matched_dpsi2_truth.push_back( AnaUtils::get_dpsi2( psi2_truth, rj_phi->at(irjet) ) );
                    rj_matched_dpsi2_sepd.push_back( AnaUtils::get_dpsi2( psi2_sepd, rj_phi->at(irjet) ) );
                }
            }
        }

        if ( tj_matched_pt.size() == 0 || rj_matched_pt.size() == 0 )
        {
            continue;
        }

        tout -> Fill();
    }
    std::cout << "Merging complete. Total entries in merged tree: " << tout->GetEntries() << std::endl;
    fout -> cd();
    tout -> Write();
    fout -> Close();

    std::cout << "Merged output saved to " << outfile << std::endl;
    return 0;
}

inline int proc_flow( const int flowidx, const std::string & indir, const std::string & outdir,  const int jetR ) {
    
    
    std::cout << "Skimming jets with flow index " << flowidx << " and jetR " << jetR << std::endl;
   
    std::vector< std::string > skimmed_files {};
    for ( int pthat = 10; pthat <= 30; pthat += 10 )
    {
        std::string infile = indir + "/run31_jet" + std::to_string(pthat) + "_april24_flow" + std::to_string(flowidx) + "_matched_v2/all.root";
        std::string outfile = outdir + "/run31_jet" + std::to_string(pthat) + "_april24_flow" + std::to_string(flowidx) + "_matched_v2_skimmed.root";
        int ret = skim_sample( infile, outfile, pthat, jetR );
        if ( ret != 0 )
        {
            std::cerr << "Error processing sample with pthat " << pthat << std::endl;
            return ret;
        }
        skimmed_files.push_back( outfile );
    }
    if ( merge_all( skimmed_files, outdir + "/run31_april24_flow" + std::to_string(flowidx) + "_matched_v2_truth2reco.root", true ) != 0 )
    {
        std::cerr << "Error merging skimmed files." << std::endl;
        return -1;
    }
    if ( merge_all( skimmed_files, outdir + "/run31_april24_flow" + std::to_string(flowidx) + "_matched_v2_reco2truth.root", false ) != 0 )
    {
        std::cerr << "Error merging skimmed files." << std::endl;
        return -1;
    }
    std::cout << "All samples processed successfully." << std::endl;
    return 0;
}

int skim_jet(
    const std::string & indir   = "/sphenix/tg/tg01/jets/tmengel/mdc2/april24/hadded_v5",
    const std::string & outdir  = "/sphenix/user/tmengel/PPG14/macros/truthjet/rootfiles_v2",
    const int jetR              = 3 ) 
{ 

    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    std::cout << "Output directory: " << outdir << std::endl;
    std::cout << "Input directory: " << indir << std::endl;
    std::cout << "Jet R: " << get_jetR(jetR) << std::endl;

    for ( const auto & flowidx : { 0, 3, 4 } )
    {
        int ret = proc_flow( flowidx, indir, outdir, jetR );
        if ( ret != 0 )
        {
            std::cerr << "Error processing flow index " << flowidx << std::endl;
            return ret;
        }
    }
    std::cout << "All flow indices processed successfully." << std::endl;
    return 0;
}

#endif // _SKIM_JET_C_