#ifndef _MERGE_SIM_C_
#define _MERGE_SIM_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const std::vector< double > weights = { 
    3.997e+06 , 
    6.218e+04 , 
    2.502e+03 };
// const std::vector< double > t_pt_min = { 13, 21, 31 };
// const std::vector< double > t_pt_max = { 21, 31, 41 };
const std::vector< double > t_pt_min = { -1, -1, -1 };
const std::vector< double > t_pt_max = { 200, 200, 200 };
const std::vector< std::string > sample_names = { "jet10", "jet20", "jet30" };

int proc_file(
    const std::string & infile          = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/test_run31_hijing-00000031-00000.root",
    const std::string & outfile         = "hadded_jet20_all.root",
    const std::string & sample_name     = ""
)
{

    double this_weight = 1.0;
    double this_t_pt_min = -1.0;
    double this_t_pt_max = 200.0;

    if ( sample_name.empty() )
    {
        // mb 
    }
    else
    {
        int sample_index = -1;
        for ( size_t i = 0; i < sample_names.size(); ++i )
        {
            if ( sample_name == sample_names[i] )
            {
                sample_index = i;
                break;
            }
        }
        if ( sample_index == -1 )
        {
            std::cerr << "Error: Sample name not found in list: " << sample_name << std::endl;
            return -1;
        }
        this_weight = weights[sample_index];
        
        this_t_pt_min = t_pt_min[sample_index];
        this_t_pt_max = t_pt_max[sample_index];
    }

    std::cout << "Processing file: " << infile << std::endl;
    std::cout << "Weight: " << this_weight << std::endl;
    std::cout << "Truth jet pT range: [" << this_t_pt_min << ", " << this_t_pt_max << "]" << std::endl;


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

    float rhoM_cemc, rhoM_hcalin, rhoM_hcalout, rhoM;
    float rhoA_cemc, rhoA_hcalin, rhoA_hcalout, rhoA;
    bool save_rho = false;
    if ( save_rho ) 
    {
        t -> SetBranchStatus( "rhoM_cemc", true );
        t -> SetBranchAddress( "rhoM_cemc", &rhoM_cemc );
        t -> SetBranchStatus( "rhoM_hcalin", true );
        t -> SetBranchAddress( "rhoM_hcalin", &rhoM_hcalin );
        t -> SetBranchStatus( "rhoM_hcalout", true );
        t -> SetBranchAddress( "rhoM_hcalout", &rhoM_hcalout );
        t -> SetBranchStatus( "rhoM", true );
        t -> SetBranchAddress( "rhoM", &rhoM );
        t -> SetBranchStatus( "rhoA_cemc", true );
        t -> SetBranchAddress( "rhoA_cemc", &rhoA_cemc );
        t -> SetBranchStatus( "rhoA_hcalin", true );
        t -> SetBranchAddress( "rhoA_hcalin", &rhoA_hcalin );
        t -> SetBranchStatus( "rhoA_hcalout", true );
        t -> SetBranchAddress( "rhoA_hcalout", &rhoA_hcalout );
        t -> SetBranchStatus( "rhoA", true );
        t -> SetBranchAddress( "rhoA", &rhoA );
    }

    const int n_eta = 24;
    const int n_phi = 64;
    float sub1_towerbkgd_cemc[n_eta], sub1_towerbkgd_hcalin[n_eta], sub1_towerbkgd_hcalout[n_eta];
    float sub2_towerbkgd_cemc[n_eta], sub2_towerbkgd_hcalin[n_eta], sub2_towerbkgd_hcalout[n_eta];
    bool save_bkgd = false;
    if ( save_bkgd ) 
    {
        t -> SetBranchStatus( "sub1_towerbkgd_cemc", true );
        t -> SetBranchAddress( "sub1_towerbkgd_cemc", sub1_towerbkgd_cemc );
        t -> SetBranchStatus( "sub1_towerbkgd_hcalin", true );
        t -> SetBranchAddress( "sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin );
        t -> SetBranchStatus( "sub1_towerbkgd_hcalout", true );
        t -> SetBranchAddress( "sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout );
        t -> SetBranchStatus( "sub2_towerbkgd_cemc", true );
        t -> SetBranchAddress( "sub2_towerbkgd_cemc", sub2_towerbkgd_cemc );
        t -> SetBranchStatus( "sub2_towerbkgd_hcalin", true );
        t -> SetBranchAddress( "sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin );
        t -> SetBranchStatus( "sub2_towerbkgd_hcalout", true );
        t -> SetBranchAddress( "sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout );  
    }
  
    float m_sumeT_cemc { 0.0 };
    float m_sumeT_hcalin { 0.0 };
    float m_sumeT_hcalout { 0.0 };
    float m_sumeT_cemc_sub1 { 0.0 };
    float m_sumeT_hcalin_sub1 { 0.0 };
    float m_sumeT_hcalout_sub1 { 0.0 };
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

    std::vector< float > * mjet_E = 0;
    std::vector< float > * mjet_pT = 0;
    std::vector< float > * mjet_eta = 0;
    std::vector< float > * mjet_phi = 0;
    t -> SetBranchStatus("mult_jet_E", true);
    t -> SetBranchStatus("mult_jet_pT", true);
    t -> SetBranchStatus("mult_jet_eta", true);
    t -> SetBranchStatus("mult_jet_phi", true);
    t -> SetBranchAddress("mult_jet_E", &mjet_E);
    t -> SetBranchAddress("mult_jet_pT", &mjet_pT);
    t -> SetBranchAddress("mult_jet_eta", &mjet_eta);
    t -> SetBranchAddress("mult_jet_phi", &mjet_phi);
    

    std::vector< float > * ujet_E = 0;
    std::vector< float > * ujet_pT = 0;
    std::vector< float > * ujet_eta = 0;
    std::vector< float > * ujet_phi = 0;
    t -> SetBranchStatus("raw_jet_E", true);
    t -> SetBranchStatus("raw_jet_pT", true);
    t -> SetBranchStatus("raw_jet_eta", true);
    t -> SetBranchStatus("raw_jet_phi", true);
    t -> SetBranchAddress("raw_jet_E", &ujet_E);
    t -> SetBranchAddress("raw_jet_pT", &ujet_pT);
    t -> SetBranchAddress("raw_jet_eta", &ujet_eta);
    t -> SetBranchAddress("raw_jet_phi", &ujet_phi);

    std::vector< float > * tjet_E = 0;
    std::vector< float > * tjet_pT = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;
    bool has_tjets = true;
    if ( !t -> GetBranch("truth_jet_E") )  
    {
        std::cerr << "Error: No truth jet branches found. Check input file." << std::endl;
        has_tjets = false;
    }
    if ( has_tjets )
    {   
        t -> SetBranchStatus("truth_jet_E", true);
        t -> SetBranchStatus("truth_jet_pT", true);
        t -> SetBranchStatus("truth_jet_eta", true);
        t -> SetBranchStatus("truth_jet_phi", true);
        t -> SetBranchAddress("truth_jet_E", &tjet_E);
        t -> SetBranchAddress("truth_jet_pT", &tjet_pT);
        t -> SetBranchAddress("truth_jet_eta", &tjet_eta);
        t -> SetBranchAddress("truth_jet_phi", &tjet_phi);
    }


    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T", "T");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
    tout -> Branch("cent", &cent, "cent/I");
    tout -> Branch("weight", &this_weight, "weight/D");
    tout -> Branch("min_tjet_pT", &this_t_pt_min, "min_tjet_pT/D");
    tout -> Branch("max_tjet_pT", &this_t_pt_max, "max_tjet_pT/D");
    tout -> Branch("psi2", &psi2, "psi2/F");
    tout -> Branch("b", &b, "b/F");
    tout -> Branch("ep_angle", &ep_angle, "ep_angle/F");

    if ( save_rho )
    {
        tout -> Branch("rhoM_cemc", &rhoM_cemc, "rhoM_cemc/F");
        tout -> Branch("rhoM_hcalin", &rhoM_hcalin, "rhoM_hcalin/F");
        tout -> Branch("rhoM_hcalout", &rhoM_hcalout, "rhoM_hcalout/F");
        tout -> Branch("rhoM", &rhoM, "rhoM/F");
        tout -> Branch("rhoA_cemc", &rhoA_cemc, "rhoA_cemc/F");
        tout -> Branch("rhoA_hcalin", &rhoA_hcalin, "rhoA_hcalin/F");
        tout -> Branch("rhoA_hcalout", &rhoA_hcalout, "rhoA_hcalout/F");
        tout -> Branch("rhoA", &rhoA, "rhoA/F");
    }
    if ( save_bkgd )
    {
        tout -> Branch("sub1_towerbkgd_cemc", sub1_towerbkgd_cemc, "sub1_towerbkgd_cemc[n_eta]/F");
        tout -> Branch("sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin, "sub1_towerbkgd_hcalin[n_eta]/F");
        tout -> Branch("sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout, "sub1_towerbkgd_hcalout[n_eta]/F");
        tout -> Branch("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc, "sub2_towerbkgd_cemc[n_eta]/F");
        tout -> Branch("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin, "sub2_towerbkgd_hcalin[n_eta]/F");
        tout -> Branch("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout, "sub2_towerbkgd_hcalout[n_eta]/F");    
    }

    float sumeT_all = 0.0;

    tout -> Branch( "sumeT_all", &sumeT_all, "sumeT_all/F" );
    tout -> Branch( "sumeT_cemc", &m_sumeT_cemc, "sumeT_cemc/F" );
    tout -> Branch( "sumeT_hcalin", &m_sumeT_hcalin, "sumeT_hcalin/F" );
    tout -> Branch( "sumeT_hcalout", &m_sumeT_hcalout, "sumeT_hcalout/F" );
    tout -> Branch( "sumeT_cemc_sub1", &m_sumeT_cemc_sub1, "sumeT_cemc_sub1/F" );
    tout -> Branch( "sumeT_hcalin_sub1", &m_sumeT_hcalin_sub1, "sumeT_hcalin_sub1/F" );
    tout -> Branch( "sumeT_hcalout_sub1", &m_sumeT_hcalout_sub1, "sumeT_hcalout_sub1/F" );
    tout -> Branch( "sumeT_cemc_org", &m_sumeT_cemc_org, "sumeT_cemc_org/F" );
    tout -> Branch( "sumeT_hcalin_org", &m_sumeT_hcalin_org, "sumeT_hcalin_org/F" );
    tout -> Branch( "sumeT_hcalout_org", &m_sumeT_hcalout_org, "sumeT_hcalout_org/F" );
    
    std::vector< float > rjet_e_acc {};
    std::vector< float > rjet_pT_acc {};
    std::vector< float > rjet_eta_acc {};
    std::vector< float > rjet_phi_acc {};
    std::vector< float > rjet_unsub_pT_acc {};
    std::vector< float > rjet_unsub_E_acc {};
    std::vector< float > rjet_near_tjet_dR {};
    std::vector< float > rjet_near_tjet_id {};

    std::vector< float > mjet_e_acc {};
    std::vector< float > mjet_pT_acc {};
    std::vector< float > mjet_eta_acc {};
    std::vector< float > mjet_phi_acc {};
    std::vector< float > mjet_near_tjet_dR {};
    std::vector< float > mjet_near_tjet_id {};

    std::vector< float > ujet_e_acc {};
    std::vector< float > ujet_pT_acc {};
    std::vector< float > ujet_eta_acc {};
    std::vector< float > ujet_phi_acc {};
    std::vector< float > ujet_near_tjet_dR {};
    std::vector< float > ujet_near_tjet_id {};

    std::vector< float > tjet_e_acc {};
    std::vector< float > tjet_pT_acc {};
    std::vector< float > tjet_eta_acc {};
    std::vector< float > tjet_phi_acc {};


    if ( has_tjets )
    {
        tout -> Branch("tj_e", &tjet_e_acc);
        tout -> Branch("tj_pt", &tjet_pT_acc);
        tout -> Branch("tj_eta", &tjet_eta_acc);
        tout -> Branch("tj_phi", &tjet_phi_acc);
    }
 

    tout -> Branch("rj_e", &rjet_e_acc);
    tout -> Branch("rj_pt", &rjet_pT_acc);
    tout -> Branch("rj_eta", &rjet_eta_acc);
    tout -> Branch("rj_phi", &rjet_phi_acc);
    tout -> Branch("rj_unsub_pt", &rjet_unsub_pT_acc);
    tout -> Branch("rj_unsub_e", &rjet_unsub_E_acc);
    if ( has_tjets )
    {
        tout -> Branch("rj_tj_dr", &rjet_near_tjet_dR);
        tout -> Branch("rj_tj_id", &rjet_near_tjet_id);
    }

    tout -> Branch("mj_e", &mjet_e_acc);
    tout -> Branch("mj_pt", &mjet_pT_acc);
    tout -> Branch("mj_eta", &mjet_eta_acc);
    tout -> Branch("mj_phi", &mjet_phi_acc);
    if ( has_tjets )
    {
        tout -> Branch("mj_tj_dr", &mjet_near_tjet_dR);
        tout -> Branch("mj_tj_id", &mjet_near_tjet_id);
    }

    tout -> Branch("uj_e", &ujet_e_acc);
    tout -> Branch("uj_pt", &ujet_pT_acc);
    tout -> Branch("uj_eta", &ujet_eta_acc);
    tout -> Branch("uj_phi", &ujet_phi_acc);
    if ( has_tjets )
    {
        tout -> Branch("uj_tj_dr", &ujet_near_tjet_dR);
        tout -> Branch("uj_tj_id", &ujet_near_tjet_id);
    }

    auto h3_sumeT_cent_pt1 = new TH3D( "h3_sumeT_cent_pt1", "h3_sumeT_cent_pt1", 210, -100, 2000, 100, 0, 100, 100, 0, 100 );
    auto h3_sumeT_all_cent_pt1 = new TH3D( "h3_sumeT_all_cent_pt1", "h3_sumeT_all_cent_pt1", 210, -100, 2000, 100, 0, 100, 100, 0, 100 );
   

    int truth_nmatched = 0;
    int truth_nunmatched = 0;

    int truth_nmatched_m = 0;
    int truth_nunmatched_m = 0;

    int truth_nmatched_u = 0;
    int truth_nunmatched_u = 0;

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

        rjet_e_acc.clear();
        rjet_pT_acc.clear();
        rjet_eta_acc.clear();
        rjet_phi_acc.clear();
        rjet_unsub_pT_acc.clear();
        rjet_unsub_E_acc.clear();
        rjet_near_tjet_dR.clear();
        rjet_near_tjet_id.clear();

        mjet_e_acc.clear();
        mjet_pT_acc.clear();
        mjet_eta_acc.clear();
        mjet_phi_acc.clear();
        mjet_near_tjet_dR.clear();
        mjet_near_tjet_id.clear();

        ujet_e_acc.clear();
        ujet_pT_acc.clear();
        ujet_eta_acc.clear();
        ujet_phi_acc.clear();
        ujet_near_tjet_dR.clear();
        ujet_near_tjet_id.clear();

        bool accept_event = true;
        if ( has_tjets )
        {
            // apply truth jet pT cut
            float max_tjet_pT_in_event = -1.0;
            for ( size_t itj = 0; itj < tjet_pT->size(); ++itj )
            {                
                if ( tjet_pT->at(itj) > max_tjet_pT_in_event )
                {
                    max_tjet_pT_in_event = tjet_pT->at(itj);
                }
            }
            if ( max_tjet_pT_in_event < this_t_pt_min || max_tjet_pT_in_event > this_t_pt_max )
            {
                accept_event = false;
            }
        }
        if ( !accept_event )
        {
            continue;
        }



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

        // get two highest reco jets
        // sumeT_all = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
        float reco1_eT = 0.0;
        float reco2_eT = 0.0;
        if ( rjet_pT_acc.size() > 0 ) { reco1_eT = rjet_e_acc[0] / cosh(rjet_eta_acc[0]); }
        if ( rjet_pT_acc.size() > 1 ) { reco2_eT = rjet_e_acc[1] / cosh(rjet_eta_acc[1]); }
        float reco12_eT_sum = reco1_eT + reco2_eT;
        sumeT_all = m_sumeT_cemc +  m_sumeT_hcalin + m_sumeT_hcalout - reco12_eT_sum;

        float pT1reco = 0.0;
        if ( rjet_pT_acc.size() > 0 ) { pT1reco = rjet_pT_acc[0]; }
        h3_sumeT_cent_pt1 -> Fill( sumeT_all, cent, pT1reco , this_weight );
        h3_sumeT_all_cent_pt1 -> Fill( m_sumeT_cemc +  m_sumeT_hcalin + m_sumeT_hcalout, cent, pT1reco , this_weight );

        int n_mjets_reco = static_cast<int>( mjet_pT->size() );
        std::vector< std::pair< int, float > > accepted_mjets {};
        for ( int ijet = 0;
            ijet < n_mjets_reco;
            ++ijet )
        {
            if ( mjet_pT->at(ijet) < 5.0
                || mjet_E->at(ijet) < 0.0
                || !AnaUtils::accept_jet_eta( mjet_eta->at(ijet), zvrtx, 0.3 ) )
            {
                continue;
            }
            accepted_mjets.push_back( std::make_pair( ijet, mjet_pT->at(ijet) ) );
        }
        std::sort( accepted_mjets.begin(),
            accepted_mjets.end(),
            []( const std::pair<int, float>& a, const std::pair<int, float>& b )
            {
                return a.second > b.second;
            }
        );
        n_mjets_reco = static_cast<int>( accepted_mjets.size() );
        for ( const auto& jet_pair : accepted_mjets )
        {
            int ijet = jet_pair.first;
            mjet_e_acc.push_back( mjet_E->at(ijet) );
            mjet_pT_acc.push_back( mjet_pT->at(ijet) );
            mjet_eta_acc.push_back( mjet_eta->at(ijet) );
            mjet_phi_acc.push_back( mjet_phi->at(ijet) );
            mjet_near_tjet_dR.push_back( -1.0 );
            mjet_near_tjet_id.push_back( -1.0 );
        }

        int n_ujets_reco = static_cast<int>( ujet_pT->size() );
        std::vector< std::pair< int, float > > accepted_ujets {};
        for ( int ijet = 0;
            ijet < n_ujets_reco;
            ++ijet )        {
            if ( ujet_pT->at(ijet) < 5.0
                || ujet_E->at(ijet) < 0.0
                || !AnaUtils::accept_jet_eta( ujet_eta->at(ijet), zvrtx, 0.3 ) )
            {
                continue;
            }
            accepted_ujets.push_back( std::make_pair( ijet, ujet_pT->at(ijet) ) );
        }
        std::sort( accepted_ujets.begin(),
            accepted_ujets.end(),
            []( const std::pair<int, float>& a, const std::pair<int, float>& b )
            {
                return a.second > b.second;
            }
        );
        n_ujets_reco = static_cast<int>( accepted_ujets.size() );
        for ( const auto& jet_pair : accepted_ujets )
        {
            int ijet = jet_pair.first;
            ujet_e_acc.push_back( ujet_E->at(ijet) );
            ujet_pT_acc.push_back( ujet_pT->at(ijet) );
            ujet_eta_acc.push_back( ujet_eta->at(ijet) );
            ujet_phi_acc.push_back( ujet_phi->at(ijet) );
            ujet_near_tjet_dR.push_back( -1.0 );
            ujet_near_tjet_id.push_back( -1.0 );
        }   
        
        if ( !has_tjets )
        {
            tout -> Fill();
            continue;
        }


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
        }
        truth_njets += n_jets_truth;

        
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
            if ( matched_itjet == -1 )
            {
                truth_nunmatched++;
            }
            else
            {
                truth_nmatched++;
            }

        }
        // match mult jets to truth jets
        for ( int ijet = 0; ijet < n_mjets_reco; ++ijet )
        {
            float reta = mjet_eta_acc[ijet];
            float rphi = mjet_phi_acc[ijet];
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
            if ( matched_itjet == -1 )
            {
                truth_nunmatched_m++;
            }
            else
            {
                truth_nmatched_m++;
            }
            // set match info for this mult jet
            mjet_near_tjet_dR[ijet] = this_dr;
            mjet_near_tjet_id[ijet] = matched_itjet;
        }
        // match un-subtracted jets to truth jets
        for ( int ijet = 0; ijet < n_ujets_reco; ++ijet )
        {
            float reta = ujet_eta_acc[ijet];
            float rphi = ujet_phi_acc[ijet];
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
            if ( matched_itjet == -1 )
            {
                truth_nunmatched_u++;
            }
            else
            {
                truth_nmatched_u++;
            }
            // set match info for this un-subtracted jet
            ujet_near_tjet_dR[ijet] = this_dr;
            ujet_near_tjet_id[ijet] = matched_itjet;
        }


        tout -> Fill();
    

    } // end event loop
    std::cout << "Total truth jets: " << truth_njets << std::endl;
    std::cout << "Matched truth jets: " << truth_nmatched << std::endl;
    std::cout << "Unmatched truth jets: " << truth_nunmatched << std::endl;
    std::cout << "Fraction matched: " << static_cast<float>(truth_nmatched) / static_cast<float>(truth_njets) << std::endl;
    std::cout << "Matched truth jets (mult): " << truth_nmatched_m << std::endl;
    std::cout << "Unmatched truth jets (mult): " << truth_nunmatched_m << std::endl;
    std::cout << "Fraction matched (mult): " << static_cast<float>(truth_nmatched_m) / static_cast<float>(truth_njets) << std::endl;
    std::cout << "Matched truth jets (unsub): " << truth_nmatched_u << std::endl;
    std::cout << "Unmatched truth jets (unsub): " << truth_nunmatched_u << std::endl;
    std::cout << "Fraction matched (unsub): " << static_cast<float>(truth_nmatched_u) / static_cast<float>(truth_njets) << std::endl;
    fout -> cd();
    tout -> Write();
    h3_sumeT_cent_pt1 -> Write();
    h3_sumeT_all_cent_pt1 -> Write();
    fout -> Close();
    std::cout << "Output saved to " << outfile << std::endl;
    fin -> Close();
    return 0;
}

int merge_sim(
    const std::string & indir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v2",
    const std::string & outdir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/merged_v2",
    const int run_number = 31,
    const std::string & sample = "march17"
)
{
    std::cout << "Merging files for run " << run_number << ", sample " << sample << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    std::string outdir_samp = Form("%s/run%d_%s", outdir.c_str(), run_number, sample.c_str());
    gSystem -> Exec( Form("mkdir -p %s", outdir_samp.c_str()) );

    std::vector< std::string > jetfiles {};
    for ( const auto & jetsample : { "jet10", "jet20", "jet30" } )
    {
        std::string infile = Form("%s/full_run%d_%s_%s.root", indir.c_str(), run_number, jetsample, sample.c_str());
        std::string outfile = Form("%s/run%d_%s_%s.root", outdir_samp.c_str(), run_number, jetsample, sample.c_str());
        int ret = proc_file( infile, outfile, jetsample );
        if ( ret != 0 )
        {
            std::cerr << "Error processing file: " << infile << std::endl;
            return ret;
        }
        jetfiles.push_back( outfile );
    }
    // mb 
    std::string infile = Form("%s/full_run%d_mb_%s.root", indir.c_str(), run_number, sample.c_str());
    std::string outfile = Form("%s/run%d_mb_%s.root", outdir.c_str(), run_number, sample.c_str());
    int ret = proc_file( infile, outfile, "" );
    if ( ret != 0 )
    {
        std::cerr << "Error processing file: " << infile << std::endl;
        return ret;
    }


    // hadd the jet files together
    std::string hadd_cmd = Form("hadd -k -f %s/run%d_%s_jets.root %s/run%d_jet*%s.root", outdir.c_str(), run_number, sample.c_str(), outdir_samp.c_str(), run_number, sample.c_str());
    std::cout << "Running hadd command: " << hadd_cmd << std::endl;
    gSystem -> Exec( hadd_cmd.c_str() );
    return 0;
    
}
#endif // _MERGE_SIM_C_