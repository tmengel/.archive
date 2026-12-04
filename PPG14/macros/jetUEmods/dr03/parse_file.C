#ifndef _MERGER_C_
#define _MERGER_C_

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const bool  SAVE_MBD         = false;
const bool  SAVE_SUMET_CALO  = false;
const bool  SAVE_RHO         = true;
const bool  SAVE_TOWERBKGD   = false;
const bool  SAVE_SUB1_JET    = true;
const bool  SAVE_SEED1       = false;
const bool  SAVE_SEED2       = true;
const bool  SAVE_RAW_JET     = false;
const bool  SAVE_MULT_JET    = true;
const bool  SAVE_AREA_JET    = true;

const float MIN_JET_PT       = 5.0f;
const float MIN_JET_E        = 0.0f;
const float MAX_ABS_ZVERTX   = 100.0f;

const bool  APPLY_SUMET_CUT  = true;
const float SIGMA_SUMET_CUT  = 3.5f;


int parse_file(
    const std::string & infile  = "/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/anatrees_dr03_merged/54266/54266.root",
    const std::string & outfile = "detadphi.root"
)
{

    auto fin = TFile::Open( infile.c_str(), "READ" );
    auto t = (TTree*)fin->Get("T");
    if ( !t )
    {
        std::cerr << "Error: Could not find T in file: " << std::endl;
        return -1;
    }
    int nentries = t -> GetEntries();
    t -> SetBranchStatus("*", false); // disable all branches

    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T", "T");
    
    // declare sumeT vs cent histogram
    auto p_sumeT_cent = new TProfile("p_sumeT_cent", "p_sumeT_cent", 50, 0, 100, "s");
    
    int cent;
    float zvrtx;
    float sum_eT_all;
    t -> SetBranchStatus("sum_eT_all", true);
    t -> SetBranchStatus("cent", true);
    t -> SetBranchStatus("zvrtx", true);
    t -> SetBranchAddress("sum_eT_all", &sum_eT_all);
    t -> SetBranchAddress("cent", &cent);
    t -> SetBranchAddress("zvrtx", &zvrtx);
    tout -> Branch("cent", &cent, "cent/I");
    tout -> Branch("sum_eT_all", &sum_eT_all, "sum_eT_all/F");
    tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");


    std::cout << "Computing sum_eT vs centrality profile..." << std::endl;
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( std::abs(zvrtx) > MAX_ABS_ZVERTX ) continue;
        p_sumeT_cent -> Fill(cent, sum_eT_all);
    }
    std::cout << "Filled p_sumeT_cent" << std::endl;


    float sum_eT_cemc, sum_eT_hcalin, sum_eT_hcalout;
    if ( SAVE_SUMET_CALO )
    {
        t -> SetBranchStatus("sum_eT_cemc", true);
        t -> SetBranchStatus("sum_eT_hcalin", true);
        t -> SetBranchStatus("sum_eT_hcalout", true);
        t -> SetBranchAddress("sum_eT_cemc", &sum_eT_cemc);
        t -> SetBranchAddress("sum_eT_hcalin", &sum_eT_hcalin);
        t -> SetBranchAddress("sum_eT_hcalout", &sum_eT_hcalout);
        tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
        tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
        tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
    }

    float mbd_q_N, mbd_q_S;
    float mbd_t_N, mbd_t_S;
    if ( SAVE_MBD )
    {
        t -> SetBranchStatus("mbd_q_N", true);
        t -> SetBranchStatus("mbd_q_S", true);
        t -> SetBranchStatus("mbd_t_N", true);
        t -> SetBranchStatus("mbd_t_S", true);
        t -> SetBranchAddress("mbd_q_N", &mbd_q_N);
        t -> SetBranchAddress("mbd_q_S", &mbd_q_S);
        t -> SetBranchAddress("mbd_t_N", &mbd_t_N);
        t -> SetBranchAddress("mbd_t_S", &mbd_t_S);
        tout -> Branch("mbd_q_N", &mbd_q_N, "mbd_q_N/F");
        tout -> Branch("mbd_q_S", &mbd_q_S, "mbd_q_S/F");
        tout -> Branch("mbd_t_N", &mbd_t_N, "mbd_t_N/F");
        tout -> Branch("mbd_t_S", &mbd_t_S, "mbd_t_S/F");
    }

    float rhoM_cemc, rhoM_hcalin, rhoM_hcalout, rhoM;
    float rhoA;
    if ( SAVE_RHO )
    {
        t -> SetBranchStatus("rhoM_cemc", true);
        t -> SetBranchStatus("rhoM_hcalin", true);
        t -> SetBranchStatus("rhoM_hcalout", true);
        t -> SetBranchStatus("rhoM", true);
        t -> SetBranchStatus("rhoA", true);
        t -> SetBranchAddress("rhoM_cemc", &rhoM_cemc);
        t -> SetBranchAddress("rhoM_hcalin", &rhoM_hcalin);
        t -> SetBranchAddress("rhoM_hcalout", &rhoM_hcalout);
        t -> SetBranchAddress("rhoM", &rhoM);
        t -> SetBranchAddress("rhoA", &rhoA);
        tout -> Branch("rhoM_cemc", &rhoM_cemc, "rhoM_cemc/F");
        tout -> Branch("rhoM_hcalin", &rhoM_hcalin, "rhoM_hcalin/F");
        tout -> Branch("rhoM_hcalout", &rhoM_hcalout, "rhoM_hcalout/F");
        tout -> Branch("rhoM", &rhoM, "rhoM/F");
        tout -> Branch("rhoA", &rhoA, "rhoA/F");
    }

    const int N_ETA = 24;
    float sub1_towerbkgd_cemc[N_ETA], sub1_towerbkgd_hcalin[N_ETA], sub1_towerbkgd_hcalout[N_ETA];
    float sub2_towerbkgd_cemc[N_ETA], sub2_towerbkgd_hcalin[N_ETA], sub2_towerbkgd_hcalout[N_ETA];
    if ( SAVE_TOWERBKGD )
    {
        t -> SetBranchStatus("sub1_towerbkgd_cemc", true);
        t -> SetBranchStatus("sub1_towerbkgd_hcalin", true);
        t -> SetBranchStatus("sub1_towerbkgd_hcalout", true);
        t -> SetBranchStatus("sub2_towerbkgd_cemc", true);
        t -> SetBranchStatus("sub2_towerbkgd_hcalin", true);
        t -> SetBranchStatus("sub2_towerbkgd_hcalout", true);
        t -> SetBranchAddress("sub1_towerbkgd_cemc", sub1_towerbkgd_cemc);
        t -> SetBranchAddress("sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin);
        t -> SetBranchAddress("sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout);
        t -> SetBranchAddress("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc);
        t -> SetBranchAddress("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin);
        t -> SetBranchAddress("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout);
        tout -> Branch("sub1_towerbkgd_cemc", sub1_towerbkgd_cemc, Form("sub1_towerbkgd_cemc[%d]/F", N_ETA) );
        tout -> Branch("sub1_towerbkgd_hcalin", sub1_towerbkgd_hcalin, Form("sub1_towerbkgd_hcalin[%d]/F", N_ETA) );
        tout -> Branch("sub1_towerbkgd_hcalout", sub1_towerbkgd_hcalout, Form("sub1_towerbkgd_hcalout[%d]/F", N_ETA) );
        tout -> Branch("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc, Form("sub2_towerbkgd_cemc[%d]/F", N_ETA) );
        tout -> Branch("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin, Form("sub2_towerbkgd_hcalin[%d]/F", N_ETA) );
        tout -> Branch("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout, Form("sub2_towerbkgd_hcalout[%d]/F", N_ETA) );
    }
    
    std::vector< float > * jet_E = nullptr;
    std::vector< float > * jet_pT = nullptr;
    std::vector< float > * jet_eta = nullptr;
    std::vector< float > * jet_phi = nullptr;
    std::vector< float > * jet_unsub_E = nullptr;
    std::vector< float > * jet_unsub_pT = nullptr;
    std::vector< float > acc_jet_E{};
    std::vector< float > acc_jet_pT{};
    std::vector< float > acc_jet_eta{};
    std::vector< float > acc_jet_phi{};
    std::vector< float > acc_jet_unsub_E{};
    std::vector< float > acc_jet_unsub_pT{};
    if ( SAVE_SUB1_JET )
    {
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
        tout -> Branch("jet_E", &acc_jet_E);
        tout -> Branch("jet_pT", &acc_jet_pT);
        tout -> Branch("jet_eta", &acc_jet_eta);
        tout -> Branch("jet_phi", &acc_jet_phi);
        tout -> Branch("jet_unsub_E", &acc_jet_unsub_E);
        tout -> Branch("jet_unsub_pT", &acc_jet_unsub_pT);
    }
    auto clear_jet_vectors = [&]() -> void
    {
        acc_jet_E.clear();
        acc_jet_pT.clear();
        acc_jet_eta.clear();
        acc_jet_phi.clear();
        acc_jet_unsub_E.clear();
        acc_jet_unsub_pT.clear();
    };


    std::vector< float > * iter1_seed_E = nullptr;
    std::vector< float > * iter1_seed_phi = nullptr;
    std::vector< float > * iter1_seed_eta = nullptr;
    std::vector< float > * iter1_seed_pT = nullptr;
    std::vector< float > * iter1_seed_avg_super_E = nullptr;
    std::vector< float > * iter1_seed_max_super_E = nullptr;
    std::vector< float > acc_iter1_seed_E{};
    std::vector< float > acc_iter1_seed_phi{};
    std::vector< float > acc_iter1_seed_eta{};
    std::vector< float > acc_iter1_seed_pT{};
    std::vector< float > acc_iter1_seed_avg_super_E{};
    std::vector< float > acc_iter1_seed_max_super_E{};
    if ( SAVE_SEED1 )
    {
        t -> SetBranchStatus("iter1_seed_E", true);
        t -> SetBranchStatus("iter1_seed_phi", true);
        t -> SetBranchStatus("iter1_seed_eta", true);
        t -> SetBranchStatus("iter1_seed_pT", true);
        t -> SetBranchStatus("iter1_seed_avg_super_E", true);
        t -> SetBranchStatus("iter1_seed_max_super_E", true);
        t -> SetBranchAddress("iter1_seed_E", &iter1_seed_E);
        t -> SetBranchAddress("iter1_seed_phi", &iter1_seed_phi);
        t -> SetBranchAddress("iter1_seed_eta", &iter1_seed_eta);
        t -> SetBranchAddress("iter1_seed_pT", &iter1_seed_pT);
        t -> SetBranchAddress("iter1_seed_avg_super_E", &iter1_seed_avg_super_E);
        t -> SetBranchAddress("iter1_seed_max_super_E", &iter1_seed_max_super_E);
        tout -> Branch("iter1_seed_E", &acc_iter1_seed_E);
        tout -> Branch("iter1_seed_phi", &acc_iter1_seed_phi);
        tout -> Branch("iter1_seed_eta", &acc_iter1_seed_eta);
        tout -> Branch("iter1_seed_pT", &acc_iter1_seed_pT);
        tout -> Branch("iter1_seed_avg_super_E", &acc_iter1_seed_avg_super_E);
        tout -> Branch("iter1_seed_max_super_E", &acc_iter1_seed_max_super_E);

    }
    auto clear_seed1_vectors = [&]() -> void
    {
        acc_iter1_seed_E.clear();
        acc_iter1_seed_phi.clear();
        acc_iter1_seed_eta.clear();
        acc_iter1_seed_pT.clear();
        acc_iter1_seed_avg_super_E.clear();
        acc_iter1_seed_max_super_E.clear();
    };

    std::vector< float > * iter2_seed_E = nullptr;
    std::vector< float > * iter2_seed_phi = nullptr;
    std::vector< float > * iter2_seed_eta = nullptr;
    std::vector< float > * iter2_seed_pT = nullptr;
    std::vector< float > acc_iter2_seed_E{};
    std::vector< float > acc_iter2_seed_phi{};
    std::vector< float > acc_iter2_seed_eta{};
    std::vector< float > acc_iter2_seed_pT{};
    if ( SAVE_SEED2 )
    {
        t -> SetBranchStatus("iter2_seed_E", true);
        t -> SetBranchStatus("iter2_seed_phi", true);
        t -> SetBranchStatus("iter2_seed_eta", true);
        t -> SetBranchStatus("iter2_seed_pT", true);
        t -> SetBranchAddress("iter2_seed_E", &iter2_seed_E);
        t -> SetBranchAddress("iter2_seed_phi", &iter2_seed_phi);
        t -> SetBranchAddress("iter2_seed_eta", &iter2_seed_eta);
        t -> SetBranchAddress("iter2_seed_pT", &iter2_seed_pT);
        tout -> Branch("iter2_seed_E", &acc_iter2_seed_E);
        tout -> Branch("iter2_seed_phi", &acc_iter2_seed_phi);
        tout -> Branch("iter2_seed_eta", &acc_iter2_seed_eta);
        tout -> Branch("iter2_seed_pT", &acc_iter2_seed_pT);
    }
    auto clear_seed2_vectors = [&]() -> void
    {
        acc_iter2_seed_E.clear();
        acc_iter2_seed_phi.clear();
        acc_iter2_seed_eta.clear();
        acc_iter2_seed_pT.clear();
    };
    
    std::vector< float > * raw_jet_E = nullptr;
    std::vector< float > * raw_jet_pT = nullptr;
    std::vector< float > * raw_jet_eta = nullptr;
    std::vector< float > * raw_jet_phi = nullptr;
    std::vector< float > acc_raw_jet_E{};
    std::vector< float > acc_raw_jet_pT{};
    std::vector< float > acc_raw_jet_eta{};
    std::vector< float > acc_raw_jet_phi{};
    if ( SAVE_RAW_JET )
    {
        t -> SetBranchStatus("raw_jet_E", true);
        t -> SetBranchStatus("raw_jet_pT", true);
        t -> SetBranchStatus("raw_jet_eta", true);
        t -> SetBranchStatus("raw_jet_phi", true);
        t -> SetBranchAddress("raw_jet_E", &raw_jet_E);
        t -> SetBranchAddress("raw_jet_pT", &raw_jet_pT);
        t -> SetBranchAddress("raw_jet_eta", &raw_jet_eta);
        t -> SetBranchAddress("raw_jet_phi", &raw_jet_phi);
        tout -> Branch("raw_jet_E", &acc_raw_jet_E);
        tout -> Branch("raw_jet_pT", &acc_raw_jet_pT);
        tout -> Branch("raw_jet_eta", &acc_raw_jet_eta);
        tout -> Branch("raw_jet_phi", &acc_raw_jet_phi);
    }
    auto clear_raw_jet_vectors = [&]() -> void
    {
        acc_raw_jet_E.clear();
        acc_raw_jet_pT.clear();
        acc_raw_jet_eta.clear();
        acc_raw_jet_phi.clear();
    };
    
    std::vector< float > * area_jet_E = nullptr;
    std::vector< float > * area_jet_pT = nullptr;
    std::vector< float > * area_jet_eta = nullptr;
    std::vector< float > * area_jet_phi = nullptr;
    std::vector< float > acc_area_jet_E{};
    std::vector< float > acc_area_jet_pT{};
    std::vector< float > acc_area_jet_eta{};
    std::vector< float > acc_area_jet_phi{};
    if ( SAVE_AREA_JET )
    {
        t -> SetBranchStatus("area_jet_E", true);
        t -> SetBranchStatus("area_jet_pT", true);
        t -> SetBranchStatus("area_jet_eta", true);
        t -> SetBranchStatus("area_jet_phi", true); 
        t -> SetBranchAddress("area_jet_E", &area_jet_E);
        t -> SetBranchAddress("area_jet_pT", &area_jet_pT);
        t -> SetBranchAddress("area_jet_eta", &area_jet_eta);
        t -> SetBranchAddress("area_jet_phi", &area_jet_phi);
        tout -> Branch("area_jet_E", &acc_area_jet_E);
        tout -> Branch("area_jet_pT", &acc_area_jet_pT);
        tout -> Branch("area_jet_eta", &acc_area_jet_eta);
        tout -> Branch("area_jet_phi", &acc_area_jet_phi);
    }
    auto clear_area_jet_vectors = [&]() -> void
    {
        acc_area_jet_E.clear();
        acc_area_jet_pT.clear();
        acc_area_jet_eta.clear();
        acc_area_jet_phi.clear();
    };


    std::vector< float > * mult_jet_E = nullptr;
    std::vector< float > * mult_jet_pT = nullptr;
    std::vector< float > * mult_jet_eta = nullptr;
    std::vector< float > * mult_jet_phi = nullptr;
    std::vector< float > acc_mult_jet_E{};
    std::vector< float > acc_mult_jet_pT{};
    std::vector< float > acc_mult_jet_eta{};
    std::vector< float > acc_mult_jet_phi{};
    if ( SAVE_MULT_JET )
    {
        t -> SetBranchStatus("mult_jet_E", true);
        t -> SetBranchStatus("mult_jet_pT", true);
        t -> SetBranchStatus("mult_jet_eta", true);
        t -> SetBranchStatus("mult_jet_phi", true);
        t -> SetBranchAddress("mult_jet_E", &mult_jet_E);
        t -> SetBranchAddress("mult_jet_pT", &mult_jet_pT);
        t -> SetBranchAddress("mult_jet_eta", &mult_jet_eta);
        t -> SetBranchAddress("mult_jet_phi", &mult_jet_phi);
        tout -> Branch("mult_jet_E", &acc_mult_jet_E);
        tout -> Branch("mult_jet_pT", &acc_mult_jet_pT);
        tout -> Branch("mult_jet_eta", &acc_mult_jet_eta);
        tout -> Branch("mult_jet_phi", &acc_mult_jet_phi);
    }
    auto clear_mult_jet_vectors = [&]() -> void
    {
        acc_mult_jet_E.clear();
        acc_mult_jet_pT.clear();
        acc_mult_jet_eta.clear();
        acc_mult_jet_phi.clear();
    };
    
    auto clear_event_vectors = [&]() -> void
    {
        clear_jet_vectors();
        clear_seed1_vectors();
        clear_seed2_vectors();
        clear_raw_jet_vectors();
        clear_area_jet_vectors();
        clear_mult_jet_vectors();
    };
   
    std::cout << "Finished setting branch addresses, starting event loop..." << std::endl;


    // define event acceptance lambda
    auto accept_event = [&]( float zvrtx, int cent, float sum_eT_all ) -> bool 
    {
        if ( std::abs(zvrtx) > MAX_ABS_ZVERTX ) return false;
        if ( APPLY_SUMET_CUT )
        {
            auto mu = p_sumeT_cent -> GetBinContent( p_sumeT_cent -> FindBin(cent) );
            auto sigma = p_sumeT_cent -> GetBinError( p_sumeT_cent -> FindBin(cent) );
            if ( sum_eT_all > mu + SIGMA_SUMET_CUT * sigma  || sum_eT_all < mu - SIGMA_SUMET_CUT * sigma ) return false;
        }
        return true;
    };

    auto h2_sumeT_cent = new TH2F("h2_sum_eT_cent", "h2_sum_eT_cent", 100, 0, 100, 210, -100, 2000 );
    auto p_cent_eff = new TProfile("p_cent_eff", "p_cent_eff", 100, 0, 100, "s"); // fill with 1 for accepted events, 0 for rejected events, vs cent
   
    int n_rej = 0;
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( i % (nentries / 10) == 0 ) std::cout << "Processing event " << i << " / " << nentries << std::endl;
    
        clear_event_vectors();

        if ( !accept_event(zvrtx, cent, sum_eT_all) ) 
        {
            p_cent_eff -> Fill(cent, 0);
            ++n_rej;
            continue;
        }
        p_cent_eff -> Fill(cent, 1);

        h2_sumeT_cent -> Fill(cent, sum_eT_all);
        
        // fill jet vectors for accepted events
        if ( SAVE_SUB1_JET )
        {
            for ( size_t j = 0; j < jet_E -> size(); ++j )
            {
                if ( AnaUtils::accept_jet_eta( jet_eta -> at(j) , zvrtx, 0.3 ) 
                    && jet_pT -> at(j) >= MIN_JET_PT 
                    && jet_E -> at(j) >= MIN_JET_E 
                )
                {      
                    acc_jet_E.push_back( jet_E -> at(j) );
                    acc_jet_pT.push_back( jet_pT -> at(j) );
                    acc_jet_eta.push_back( jet_eta -> at(j) );
                    acc_jet_phi.push_back( jet_phi -> at(j) );
                    acc_jet_unsub_E.push_back( jet_unsub_E -> at(j) );
                    acc_jet_unsub_pT.push_back( jet_unsub_pT -> at(j) );
                }
            }
        }

        if ( SAVE_SEED1 )
        {
            for ( size_t j = 0; j < iter1_seed_E -> size(); ++j )
            {
                if ( AnaUtils::accept_jet_eta( iter1_seed_eta -> at(j) , zvrtx, 0.2 ) 
                    && iter1_seed_pT -> at(j) >= MIN_JET_PT 
                    && iter1_seed_E -> at(j) >= MIN_JET_E 
                )
                {      
                    acc_iter1_seed_E.push_back( iter1_seed_E -> at(j) );
                    acc_iter1_seed_phi.push_back( iter1_seed_phi -> at(j) );
                    acc_iter1_seed_eta.push_back( iter1_seed_eta -> at(j) );
                    acc_iter1_seed_pT.push_back( iter1_seed_pT -> at(j) );
                    acc_iter1_seed_avg_super_E.push_back( iter1_seed_avg_super_E -> at(j) );
                    acc_iter1_seed_max_super_E.push_back( iter1_seed_max_super_E -> at(j) );
                }
            }
        }

        if ( SAVE_SEED2 )
        {
            for ( size_t j = 0; j < iter2_seed_E -> size(); ++j )
            {
                if ( AnaUtils::accept_jet_eta( iter2_seed_eta -> at(j) , zvrtx, 0.2 ) 
                    && iter2_seed_pT -> at(j) >= MIN_JET_PT 
                    && iter2_seed_E -> at(j) >= MIN_JET_E 
                )
                {      
                    acc_iter2_seed_E.push_back( iter2_seed_E -> at(j) );
                    acc_iter2_seed_phi.push_back( iter2_seed_phi -> at(j) );
                    acc_iter2_seed_eta.push_back( iter2_seed_eta -> at(j) );
                    acc_iter2_seed_pT.push_back( iter2_seed_pT -> at(j) );
                }
            }
        }

        if ( SAVE_RAW_JET )
        {
            for ( size_t j = 0; j < raw_jet_E -> size(); ++j )
            {
                if ( AnaUtils::accept_jet_eta( raw_jet_eta -> at(j) , zvrtx, 0.3 ) 
                    && raw_jet_pT -> at(j) >= MIN_JET_PT 
                    && raw_jet_E -> at(j) >= MIN_JET_E 
                )
                {      
                    acc_raw_jet_E.push_back( raw_jet_E -> at(j) );
                    acc_raw_jet_pT.push_back( raw_jet_pT -> at(j) );
                    acc_raw_jet_eta.push_back( raw_jet_eta -> at(j) );
                    acc_raw_jet_phi.push_back( raw_jet_phi -> at(j) );
                }
            }
        }
       
        if ( SAVE_AREA_JET )
        {
            for ( size_t j = 0; j < area_jet_E -> size(); ++j )
            {
                if ( AnaUtils::accept_jet_eta( area_jet_eta -> at(j) , zvrtx, 0.3 ) 
                    && area_jet_pT -> at(j) >= MIN_JET_PT 
                    && area_jet_E -> at(j) >= MIN_JET_E 
                )
                {      
                    acc_area_jet_E.push_back( area_jet_E -> at(j) );
                    acc_area_jet_pT.push_back( area_jet_pT -> at(j) );
                    acc_area_jet_eta.push_back( area_jet_eta -> at(j) );
                    acc_area_jet_phi.push_back( area_jet_phi -> at(j) );
                }
            }
        }

        if ( SAVE_MULT_JET )
        {
            for ( size_t j = 0; j < mult_jet_E -> size(); ++j )
            {
                if ( AnaUtils::accept_jet_eta( mult_jet_eta -> at(j) , zvrtx, 0.3 ) 
                    && mult_jet_pT -> at(j) >= MIN_JET_PT 
                    && mult_jet_E -> at(j) >= MIN_JET_E 
                )
                {      
                    acc_mult_jet_E.push_back( mult_jet_E -> at(j) );
                    acc_mult_jet_pT.push_back( mult_jet_pT -> at(j) );
                    acc_mult_jet_eta.push_back( mult_jet_eta -> at(j) );
                    acc_mult_jet_phi.push_back( mult_jet_phi -> at(j) );
                }
            }
        }

        tout -> Fill();
        clear_event_vectors();
    } // end of event loop
    std::cout << "Finished event loop, writing output..." << std::endl;
    std::cout << "Total events: " << nentries << ", Rejected events: " << n_rej << ", Efficiency: " << 1.0f - (float)n_rej / nentries << std::endl;


    fout -> cd();
    tout -> Write();
    p_sumeT_cent -> Write();
    h2_sumeT_cent -> Write();
    p_cent_eff -> Write();
    fout -> Close();

    std::cout << "Done!" << std::endl;
    fin -> Close();
    return 0;

}

#endif // _MERGER_C_