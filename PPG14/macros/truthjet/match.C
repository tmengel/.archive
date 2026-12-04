#ifndef _MATCH_C_
#define _MATCH_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

int match(
    const std::string & infile          = "/sphenix/user/tmengel/JSTG-TF-03/macros/mdc2-scaling/hadded/jet20_all.root",
    const std::string & outfile         = "hadded_jet20_all.root"
)
{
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
    
    float m_sumeT_cemc { 0.0 };
    float m_sumeT_hcalin { 0.0 };
    float m_sumeT_hcalout { 0.0 };
    float m_sumeT_cemc_sub1 { 0.0 };
    float m_sumeT_hcalin_sub1 { 0.0 };
    float m_sumeT_hcalout_sub1 { 0.0 };
    // might not be needed, but just in case
    float m_sumeT_cemc_org { 0.0 };
    float m_sumeT_hcalin_org { 0.0 };
    float m_sumeT_hcalout_org { 0.0 };
    t -> SetBranchStatus( "sumeT_cemc", true );
    t -> SetBranchAddress( "sumeT_cemc", &m_sumeT_cemc );
    t -> SetBranchStatus( "sumeT_hcalin", true );
    t -> SetBranchAddress( "sumeT_hcalin", &m_sumeT_hcalin );
    t -> SetBranchStatus( "sumeT_hcalout", true );
    t -> SetBranchAddress( "sumeT_hcalout", &m_sumeT_hcalout );
    t -> SetBranchStatus( "sumeT_cemc_sub1", true );
    t -> SetBranchAddress( "sumeT_cemc_sub1", &m_sumeT_cemc_sub1 );
    t -> SetBranchStatus( "sumeT_hcalin_sub1", true );
    t -> SetBranchAddress( "sumeT_hcalin_sub1", &m_sumeT_hcalin_sub1 );
    t -> SetBranchStatus( "sumeT_hcalout_sub1", true );
    t -> SetBranchAddress( "sumeT_hcalout_sub1", &m_sumeT_hcalout_sub1 );
    t -> SetBranchStatus( "sumeT_cemc_org", true );
    t -> SetBranchAddress( "sumeT_cemc_org", &m_sumeT_cemc_org );
    t -> SetBranchStatus( "sumeT_hcalin_org", true );
    t -> SetBranchAddress( "sumeT_hcalin_org", &m_sumeT_hcalin_org );
    t -> SetBranchStatus( "sumeT_hcalout_org", true );
    t -> SetBranchAddress( "sumeT_hcalout_org", &m_sumeT_hcalout_org );

    // jets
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
    t -> SetBranchStatus("truth_jet_E", true);
    t -> SetBranchStatus("truth_jet_pT", true);
    t -> SetBranchStatus("truth_jet_eta", true);
    t -> SetBranchStatus("truth_jet_phi", true);
    t -> SetBranchAddress("truth_jet_E", &tjet_E);
    t -> SetBranchAddress("truth_jet_pT", &tjet_pT);
    t -> SetBranchAddress("truth_jet_eta", &tjet_eta);
    t -> SetBranchAddress("truth_jet_phi", &tjet_phi);


    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T", "T");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    tout -> Branch( "sumeT_cemc", &m_sumeT_cemc, "sumeT_cemc/F" );
    tout -> Branch( "sumeT_hcalin", &m_sumeT_hcalin, "sumeT_hcalin/F" );
    tout -> Branch( "sumeT_hcalout", &m_sumeT_hcalout, "sumeT_hcalout/F" );
    tout -> Branch( "sumeT_cemc_sub1", &m_sumeT_cemc_sub1, "sumeT_cemc_sub1/F" );
    tout -> Branch( "sumeT_hcalin_sub1", &m_sumeT_hcalin_sub1, "sumeT_hcalin_sub1/F" );
    tout -> Branch( "sumeT_hcalout_sub1", &m_sumeT_hcalout_sub1, "sumeT_hcalout_sub1/F" );
    tout -> Branch( "sumeT_cemc_org", &m_sumeT_cemc_org, "sumeT_cemc_org/F" );
    tout -> Branch( "sumeT_hcalin_org", &m_sumeT_hcalin_org, "sumeT_hcalin_org/F" );
    tout -> Branch( "sumeT_hcalout_org", &m_sumeT_hcalout_org, "sumeT_hcalout_org/F" );
    

    std::vector< float > tjet_e_acc {};
    std::vector< float > tjet_pT_acc {};
    std::vector< float > tjet_eta_acc {};
    std::vector< float > tjet_phi_acc {};
    std::vector< float > tjet_near_rjet_dR {};
    std::vector< float > tjet_near_rjet_id {};

    std::vector< float > rjet_e_acc {};
    std::vector< float > rjet_pT_acc {};
    std::vector< float > rjet_eta_acc {};
    std::vector< float > rjet_phi_acc {};
    std::vector< float > rjet_unsub_pT_acc {};
    std::vector< float > rjet_unsub_E_acc {};

    std::vector< float > rjet_near_tjet_dR {};
    std::vector< float > rjet_near_tjet_id {};

    tout -> Branch("tj_e", &tjet_e_acc);
    tout -> Branch("tj_pt", &tjet_pT_acc);
    tout -> Branch("tj_eta", &tjet_eta_acc);
    tout -> Branch("tj_phi", &tjet_phi_acc);
    tout -> Branch("tj_rj_dr", &tjet_near_rjet_dR);
    tout -> Branch("tj_rj_id", &tjet_near_rjet_id);
    tout -> Branch("rj_e", &rjet_e_acc);
    tout -> Branch("rj_pt", &rjet_pT_acc);
    tout -> Branch("rj_eta", &rjet_eta_acc);
    tout -> Branch("rj_phi", &rjet_phi_acc);
    tout -> Branch("rj_unsub_pt", &rjet_unsub_pT_acc);
    tout -> Branch("rj_unsub_e", &rjet_unsub_E_acc);
    tout -> Branch("rj_tj_dr", &rjet_near_tjet_dR);
    tout -> Branch("rj_tj_id", &rjet_near_tjet_id);

    int truth_nmatched = 0;
    int truth_nunmatched = 0;
    int truth_njets = 0;
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( i % (nentries / 10) == 0 ) { std::cout << "Processing entry " << i << " / " << nentries << std::endl; }
        
        // clear vectors
        tjet_e_acc.clear();
        tjet_pT_acc.clear();
        tjet_eta_acc.clear();
        tjet_phi_acc.clear();
        tjet_near_rjet_dR.clear();
        tjet_near_rjet_id.clear();  

        rjet_e_acc.clear();
        rjet_pT_acc.clear();
        rjet_eta_acc.clear();
        rjet_phi_acc.clear();
        rjet_unsub_pT_acc.clear();
        rjet_unsub_E_acc.clear();
        rjet_near_tjet_dR.clear();
        rjet_near_tjet_id.clear();

        int n_jets_reco = static_cast<int>( jet_pT->size() );
        std::vector< std::pair< int, float > > accepted_reco_jets {};
        for ( int ijet = 0; 
            ijet < n_jets_reco; 
            ++ijet ) 
        {
            if ( jet_pT->at(ijet) < 5.0
                || jet_E->at(ijet) < 0.0
                || !AnaUtils::accept_jet_eta( jet_eta->at(ijet), zvrtx, 0.3 )) 
            {
                continue;
            } 
            accepted_reco_jets.push_back( std::make_pair( ijet, jet_pT->at(ijet) ) );
        }
    
        // sort accepted reco jets by pT
        std::sort( accepted_reco_jets.begin(), 
            accepted_reco_jets.end(), 
            []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
            {
                return a.second > b.second;
            } 
        );
        n_jets_reco = static_cast<int>( accepted_reco_jets.size() );
        for ( const auto& jet_pair : accepted_reco_jets )
        {
            int ijet = jet_pair.first;
            rjet_e_acc.push_back( jet_E->at(ijet) );
            rjet_pT_acc.push_back( jet_pT->at(ijet) );
            rjet_eta_acc.push_back( jet_eta->at(ijet) );
            rjet_phi_acc.push_back( jet_phi->at(ijet) );
            rjet_unsub_pT_acc.push_back( jet_unsub_pT->at(ijet) );
            rjet_unsub_E_acc.push_back( jet_unsub_E->at(ijet) );
            rjet_near_tjet_dR.push_back( -1.0 );
            rjet_near_tjet_id.push_back( -1.0 );
        }
        // 

        int n_jets_truth = static_cast<int>( tjet_pT->size() );
        std::vector< std::pair< int, float > > accepted_truth_jets {};
        for ( int itjet = 0;
            itjet < n_jets_truth;
            ++itjet )
        {
            if ( tjet_pT->at(itjet) < 5.0 )
            {
                continue;
            }
            accepted_truth_jets.push_back( std::make_pair( itjet, tjet_pT->at(itjet) ) );
        }
    
        std::sort( accepted_truth_jets.begin(), 
            accepted_truth_jets.end(), 
            []( const std::pair<int, float>& a, const std::pair<int, float>& b ) 
            {
                return a.second > b.second;
            } 
        );
        n_jets_truth = static_cast<int>( accepted_truth_jets.size() );
        for ( const auto& jet_pair : accepted_truth_jets )
        {
            int itjet = jet_pair.first;
            tjet_e_acc.push_back( tjet_E->at(itjet) );
            tjet_pT_acc.push_back( tjet_pT->at(itjet) );
            tjet_eta_acc.push_back( tjet_eta->at(itjet) );
            tjet_phi_acc.push_back( tjet_phi->at(itjet) );
            tjet_near_rjet_dR.push_back( -1.0 );
            tjet_near_rjet_id.push_back( -1.0 );
        }
        truth_njets += n_jets_truth;

        // match truth jets to reco jets 
        for ( int itjet = 0; itjet < n_jets_truth; ++itjet )
        {
            float teta = tjet_eta_acc[itjet];
            float tphi = tjet_phi_acc[itjet];
            float this_dr = 0.75*0.3; // starting
            int matched_ijet = -1;
            for ( int ijet = 0; ijet < n_jets_reco; ++ijet )
            {
                float reta = rjet_eta_acc[ijet];
                float rphi = rjet_phi_acc[ijet];
                float dR = AnaUtils::calc_dr( teta, tphi, reta, rphi );
                if ( dR < this_dr )
                {
                    this_dr = dR;
                    matched_ijet = ijet;
                }
            }
            // set match info for this truth jet
            tjet_near_rjet_dR[itjet] = this_dr;
            tjet_near_rjet_id[itjet] = matched_ijet;
            if ( matched_ijet >= 0 )
            {
                truth_nmatched++;
            }
            else
            {
                truth_nunmatched++;
            }
        }   
        // match reco jets to truth jets
        for ( int ijet = 0; ijet < n_jets_reco; ++ijet )
        {
            float reta = rjet_eta_acc[ijet];
            float rphi = rjet_phi_acc[ijet];
            float this_dr = 0.75*0.3; // starting
            int matched_itjet = -1;
            for ( int itjet = 0; itjet < n_jets_truth; ++itjet )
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
            // set match info for this reco jet
            rjet_near_tjet_dR[ijet] = this_dr;
            rjet_near_tjet_id[ijet] = matched_itjet;

        }
        tout -> Fill();
    

    } // end event loop
    std::cout << "Total truth jets: " << truth_njets << std::endl;
    std::cout << "Matched truth jets: " << truth_nmatched << std::endl;
    std::cout << "Unmatched truth jets: " << truth_nunmatched << std::endl;
    std::cout << "Fraction matched: " << static_cast<float>(truth_nmatched) / static_cast<float>(truth_njets) << std::endl;

    fout -> cd();
    tout -> Write();
    fout -> Close();
    std::cout << "Output saved to " << outfile << std::endl;
    fin -> Close();
    return 0;
}

#endif // _MATCH_C_