#include <AnaUtils.h>

#include <PlotUtils.h>

#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

struct InTree {
 
 public:
 
    int pthat;
    int jetR;
    int flow_mode;
    
    float zvrtx;
    float b;
    int cent;

    std::vector< float > * psi_shifted_NS = nullptr;
    float psi2_truth, psi2_sped;
    
    float g4truth_v2, g4truth_v3;

    float sub2_towerbkgd_cemc[24], sub2_towerbkgd_hcalin[24], sub2_towerbkgd_hcalout[24];
    float sub2_v2, sub1_v2;
    float sub2_psi2, sub1_psi2;

    float sum_eT_cemc, sum_eT_hcalin, sum_eT_hcalout;
    float sum_eT_cemc_sub1, sum_eT_hcalin_sub1, sum_eT_hcalout_sub1;
    
    std::vector< float > * rj_pt = nullptr;
    std::vector< float > * rj_eta = nullptr;
    std::vector< float > * rj_phi = nullptr;
    std::vector< float > * rj_e = nullptr;
    std::vector< float > * rj_unsub_pt = nullptr;
    std::vector< float > * rj_unsub_e = nullptr;

    std::vector< float > * tj_pt = nullptr;
    std::vector< float > * tj_eta = nullptr;
    std::vector< float > * tj_phi = nullptr;
    std::vector< float > * tj_e = nullptr;

    int nentries = 0;
    TFile * fin = nullptr;
    TTree * t = nullptr;

    InTree( 
        const std::string & infile, 
        const int _pthat = -1,
        const int _jetR  = -1,
        const int _flow_mode = -1 
    ) 
    {
        pthat = _pthat;
        jetR = _jetR;
        flow_mode = _flow_mode;

        std::cout << "Opening file: " << infile << std::endl;
        std::cout << "pthat: " << pthat << ", jetR: " << jetR << ", flow_mode: " << flow_mode << std::endl;

        fin = TFile::Open( infile.c_str(), "READ" );
        if ( !fin || fin->IsZombie() ) { std::cerr << "Error opening input file: " << infile << std::endl; throw std::runtime_error("Failed to open input file"); }
        t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: TTree 'T' not found in file: " << infile << std::endl; throw std::runtime_error("TTree not found in input file"); }
        nentries = t->GetEntries();
        std::cout << "Number of entries in TTree: " << nentries << std::endl;
        t -> SetBranchStatus("*", false);
        if ( true ) 
        {
            t -> SetBranchStatus("zvrtx", true);
            t -> SetBranchStatus("b", true);
            t -> SetBranchStatus("psi2", true);
            t -> SetBranchStatus("cent", true);
            t -> SetBranchStatus("psi_shifted_NS", true);
            t -> SetBranchStatus("g4truth_v2reco", true);
            t -> SetBranchStatus("g4truth_v3reco", true);
            t -> SetBranchAddress("zvrtx", &zvrtx);
            t -> SetBranchAddress("b", &b);
            t -> SetBranchAddress("psi2", &psi2_truth);
            t -> SetBranchAddress("cent", &cent);
            t -> SetBranchAddress("psi_shifted_NS", &psi_shifted_NS);
            t -> SetBranchAddress("g4truth_v2reco", &g4truth_v2);
            t -> SetBranchAddress("g4truth_v3reco", &g4truth_v3);
    
            if ( t -> GetBranch("sub1_psi2") ) 
            {
                t -> SetBranchStatus("sub1_psi2", true);
                t -> SetBranchStatus("sub2_psi2", true);
                t -> SetBranchStatus("sub1_v2", true);
                t -> SetBranchAddress("sub1_psi2", &sub1_psi2);
                t -> SetBranchAddress("sub2_psi2", &sub2_psi2);
                t -> SetBranchAddress("sub1_v2", &sub1_v2);
            }
            t -> SetBranchStatus("sub2_v2", true);
            t -> SetBranchStatus("sub2_towerbkgd_cemc", true);
            t -> SetBranchStatus("sub2_towerbkgd_hcalin", true);
            t -> SetBranchStatus("sub2_towerbkgd_hcalout", true);
            t -> SetBranchAddress("sub2_v2", &sub2_v2);
            t -> SetBranchAddress("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc);
            t -> SetBranchAddress("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin);
            t -> SetBranchAddress("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout);

            t -> SetBranchStatus("sumeT_cemc", true);
            t -> SetBranchStatus("sumeT_hcalin", true);
            t -> SetBranchStatus("sumeT_hcalout", true);
            t -> SetBranchAddress("sumeT_cemc", &sum_eT_cemc);
            t -> SetBranchAddress("sumeT_hcalin", &sum_eT_hcalin);
            t -> SetBranchAddress("sumeT_hcalout", &sum_eT_hcalout);
            if ( t -> GetBranch("sumeT_cemc_sub1") ) 
            {
                t -> SetBranchStatus("sumeT_cemc_sub1", true);
                t -> SetBranchStatus("sumeT_hcalin_sub1", true);
                t -> SetBranchStatus("sumeT_hcalout_sub1", true);
                t -> SetBranchAddress("sumeT_cemc_sub1", &sum_eT_cemc_sub1);
                t -> SetBranchAddress("sumeT_hcalin_sub1", &sum_eT_hcalin_sub1);
                t -> SetBranchAddress("sumeT_hcalout_sub1", &sum_eT_hcalout_sub1);
            }

            t -> SetBranchStatus("rj_pt", true);
            t -> SetBranchStatus("rj_eta", true);
            t -> SetBranchStatus("rj_phi", true);
            t -> SetBranchStatus("rj_e", true);
            t -> SetBranchStatus("rj_unsub_pt", true);
            t -> SetBranchStatus("rj_unsub_e", true);
            t -> SetBranchStatus("tj_pt", true);
            t -> SetBranchStatus("tj_eta", true);
            t -> SetBranchStatus("tj_phi", true);
            t -> SetBranchStatus("tj_e", true);

            t -> SetBranchAddress("rj_pt", &rj_pt);
            t -> SetBranchAddress("rj_eta", &rj_eta);
            t -> SetBranchAddress("rj_phi", &rj_phi);
            t -> SetBranchAddress("rj_e", &rj_e);
            t -> SetBranchAddress("rj_unsub_pt", &rj_unsub_pt);
            t -> SetBranchAddress("rj_unsub_e", &rj_unsub_e);
            t -> SetBranchAddress("tj_pt", &tj_pt);
            t -> SetBranchAddress("tj_eta", &tj_eta);
            t -> SetBranchAddress("tj_phi", &tj_phi);
            t -> SetBranchAddress("tj_e", &tj_e);
        }
        std::cout << "Finished setting branch addresses." << std::endl;
    }

    ~InTree() {
        if ( fin ) { fin->Close(); }
    }

    void GetEntry( const int entry ) {
        t->GetEntry(entry);
        psi2_sped = psi_shifted_NS->size() > 0 ? psi_shifted_NS->at(0) : -999.0;
    }


};

const int       PTHATS[]            = { 10, 20, 30 };
const int       N_SAMPLES           = sizeof(PTHATS) / sizeof(PTHATS[0]);

const double    RECO_MIN_PT         = 5.0;
const double    TRUTH_MIN_PT        = 1.0; 
const double    RECO_MAX_PT         = 100.0;
const double    TRUTH_MAX_PT        = 100.0;
const double    DR_FRAC_MATCHING    = 0.75; // x R 

const bool      RECO_IN_ETA_RANGE   = true;
const bool      TRUTH_IN_ETA_RANGE  = true;

inline const double get_weight( const int pthat , const int nevents = 3000000 ) {
    const std::vector< double > k_weights  = { 3.997e+06, 6.2623e+04, 2.5298e+03 };
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    return ( k_weights.at(pthat_idx) / static_cast<double>(nevents) );
};

inline const std::pair<double, double> get_pt_cuts( const int jetR, const int pthat ) {

    const std::vector< std::vector< double > > k_ptbounds = {
        { 10, 20, 30, 40 },
        { 10, 20, 30, 40 },
        { 10, 20, 30, 40 }
    };

    int jetr_idx = jetR - 2;
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    return std::make_pair( k_ptbounds.at(jetr_idx).at(pthat_idx), k_ptbounds.at(jetr_idx).at(pthat_idx + 1) );
};

inline int get_newFlowIndx( const int oldFlowIdx ) {
    if ( oldFlowIdx == 0 ) return 0;
    if ( oldFlowIdx == 1 ) return 3;
    if ( oldFlowIdx == 2 ) return 4;
    std::cerr << "Warning: oldFlowIdx " << oldFlowIdx << " is out of expected range (0-3). Returning -1." << std::endl;
    return -1;
};

inline int parse_sim( 
    const std::string & infile,
    const int pthat, const int flowMode, const int jetR, 
    const std::string & outdir = "/sphenix/user/tmengel/PPG14/macros/truthjet/calov2"
) {
   
    std::cout << "Input file: " << infile << std::endl;
    std::cout << "Output dir: " << outdir << std::endl;
    std::string outfile = Form("%s/trees_pthat%d_flow%d_R%02d.root", outdir.c_str(), pthat, flowMode, jetR);
    
    gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );
    auto * intree = new InTree( infile , pthat, jetR, flowMode );

    int nevents[N_SAMPLES] = {0};
    double tpt1_mins[N_SAMPLES] = {0.0};
    double tpt1_maxs[N_SAMPLES] = {0.0};
    double pthat_weights[N_SAMPLES] = {0.0};    
    memset( nevents, 0, sizeof(nevents) );
    memset( tpt1_mins, 0, sizeof(tpt1_mins) );
    memset( tpt1_maxs, 0, sizeof(tpt1_maxs) );
    memset( pthat_weights, 0, sizeof(pthat_weights) );
    
    int pt_hat = -1;
    int flow_mode = -1;
    int jetr = -1;
    double weight = 1.0;
    
    int cent;
    float zvrtx, b;

    float psi2_truth, psi2_sped;
    
    float sum_eT_cemc, sum_eT_hcalin, sum_eT_hcalout;
    float sum_eT_cemc_sub1, sum_eT_hcalin_sub1, sum_eT_hcalout_sub1;
    
    float sub2_v2, sub1_v2;
    float sub2_psi2, sub1_psi2;
    float g4truth_v2, g4truth_v3;

    float sub2_towerbkgd_cemc[24], sub2_towerbkgd_hcalin[24], sub2_towerbkgd_hcalout[24];

    std::vector< float > rj_e {};
    std::vector< float > rj_pt {};
    std::vector< float > rj_eta {};
    std::vector< float > rj_phi {};
    std::vector< float > rj_unsub_e {};
    std::vector< float > rj_unsub_pt {};
    std::vector< float > tj_e {};
    std::vector< float > tj_pt {};
    std::vector< float > tj_eta {};
    std::vector< float > tj_phi {};
    std::vector< int >   tj_rj_match_idx {}; 
    
    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto * tout = new TTree("T", "T");
    if ( true ) {
        tout -> Branch("weight", &weight, "weight/D");
        tout -> Branch("pthat", &pt_hat, "pthat/I");
        tout -> Branch("jetR", &jetr, "jetR/I");
        tout -> Branch("flow_mode", &flow_mode, "flow_mode/I");
        
        tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
        tout -> Branch("cent", &cent, "cent/I");
        tout -> Branch("b", &b, "b/F");
        tout -> Branch("psi2_truth", &psi2_truth, "psi2_truth/F");
        tout -> Branch("psi2_sped", &psi2_sped, "psi2_sped/F");
        tout -> Branch("g4truth_v2", &g4truth_v2, "g4truth_v2/F");
        tout -> Branch("g4truth_v3", &g4truth_v3, "g4truth_v3/F");
        tout -> Branch("sub1_v2", &sub1_v2, "sub1_v2/F");
        tout -> Branch("sub2_v2", &sub2_v2, "sub2_v2/F");
        tout -> Branch("sub1_psi2", &sub1_psi2, "sub1_psi2/F");
        tout -> Branch("sub2_psi2", &sub2_psi2, "sub2_psi2/F");
        tout -> Branch("sub2_towerbkgd_cemc", sub2_towerbkgd_cemc, "sub2_towerbkgd_cemc[24]/F");
        tout -> Branch("sub2_towerbkgd_hcalin", sub2_towerbkgd_hcalin, "sub2_towerbkgd_hcalin[24]/F");
        tout -> Branch("sub2_towerbkgd_hcalout", sub2_towerbkgd_hcalout, "sub2_towerbkgd_hcalout[24]/F");
        tout -> Branch("sum_eT_cemc", &sum_eT_cemc, "sum_eT_cemc/F");
        tout -> Branch("sum_eT_hcalin", &sum_eT_hcalin, "sum_eT_hcalin/F");
        tout -> Branch("sum_eT_hcalout", &sum_eT_hcalout, "sum_eT_hcalout/F");
        tout -> Branch("sum_eT_cemc_sub1", &sum_eT_cemc_sub1, "sum_eT_cemc_sub1/F");
        tout -> Branch("sum_eT_hcalin_sub1", &sum_eT_hcalin_sub1, "sum_eT_hcalin_sub1/F");
        tout -> Branch("sum_eT_hcalout_sub1", &sum_eT_hcalout_sub1, "sum_eT_hcalout_sub1/F");

        tout -> Branch("rj_e", &rj_e);
        tout -> Branch("rj_pt", &rj_pt);
        tout -> Branch("rj_eta", &rj_eta);
        tout -> Branch("rj_phi", &rj_phi);
        tout -> Branch("rj_unsub_e", &rj_unsub_e);
        tout -> Branch("rj_unsub_pt", &rj_unsub_pt);

        tout -> Branch("tj_e", &tj_e);
        tout -> Branch("tj_pt", &tj_pt);
        tout -> Branch("tj_eta", &tj_eta);
        tout -> Branch("tj_phi", &tj_phi);
        tout -> Branch("tj_rj_match_idx", &tj_rj_match_idx);
    }     

    auto clear_vecs = [&] () {
        rj_e.clear();
        rj_pt.clear();
        rj_eta.clear();
        rj_phi.clear();
        rj_unsub_e.clear();
        rj_unsub_pt.clear();
        tj_e.clear();
        tj_pt.clear();
        tj_eta.clear();
        tj_phi.clear();
        tj_rj_match_idx.clear(); 
    };
   
    const float jet_R_float = static_cast<float>(jetR) / 10.0;
    const float dr_min = jet_R_float * DR_FRAC_MATCHING;
    for ( int i = 0; i < N_SAMPLES; i++ ) {
        pthat_weights[i] = get_weight( (i+1)*10 );
        tpt1_mins[i] = get_pt_cuts( jetR, (i+1)*10 ).first;
        tpt1_maxs[i] = get_pt_cuts( jetR, (i+1)*10 ).second;
        std::cout << "pthat: " << (i+1)*10 << ", weight: " << pthat_weights[i] << ", tpt1_min: " << tpt1_mins[i] << ", tpt1_max: " << tpt1_maxs[i] << std::endl;
    }
    std::cout << "Using jet R = " << jet_R_float << " with dr matching cut of " << dr_min << std::endl;

    std::cout << "Starting event loop over " << intree->nentries << " entries..." << std::endl;
    for ( int entry = 0; entry < intree->nentries; ++entry ) {
    
        if ( entry % ( intree->nentries / 4  ) == 0 ) {  std::cout << "\tProcessing entry " << entry << " / " << intree->nentries << std::endl; }
        
        intree -> GetEntry( entry );
        
        int pthat_idx = static_cast<int>(intree->pthat / 10) - 1;
        
        if ( pthat_idx < 0 || pthat_idx >= N_SAMPLES ) {
            std::cerr << "Warning: pthat in entry " << entry << " is " << intree->pthat << " which is out of expected range. Skipping this entry." << std::endl;
            continue; // skip if pthat is out of expected range
        }
        if ( intree->jetR != jetR ) {
            std::cerr << "Warning: jetR in entry " << entry << " is " << intree->jetR << " but expected " << jetR << ". Skipping this entry." << std::endl;
            continue; // skip if jetR doesn't match current jetR being processed
        }
        if ( intree->flow_mode != flowMode ) {
            std::cerr << "Warning: flow_mode in entry " << entry << " is " << intree->flow_mode << " but expected " << flowMode << ". Skipping this entry" << std::endl;
            continue; // skip if flow_mode doesn't match expected flowMode
        }
        if ( intree->cent <= 0 || intree->cent > 100 ) {
            std::cerr << "Warning: centrality in entry " << entry << " is " << intree->cent << " which is out of expected range (0-100). Skipping this entry." << std::endl;
            continue;
        }
        if ( std::abs(intree->zvrtx) > 60 ) continue;

        nevents[pthat_idx]++;

        // clear out vecs
        clear_vecs();

        pt_hat = intree->pthat;
        flow_mode = intree->flow_mode;
        jetr = intree->jetR;
        weight = pthat_weights[pthat_idx];
        
        cent = intree->cent;
        zvrtx = intree->zvrtx;
        b = intree->b;
        
        psi2_truth = intree->psi2_truth;
        psi2_sped = intree->psi2_sped;
        
        g4truth_v2 = intree->g4truth_v2;
        g4truth_v3 = intree->g4truth_v3;
        
        sub1_v2 = intree->sub1_v2;
        sub2_v2 = intree->sub2_v2;
        sub1_psi2 = intree->sub1_psi2;
        sub2_psi2 = intree->sub2_psi2;

        std::copy( intree->sub2_towerbkgd_cemc, intree->sub2_towerbkgd_cemc + 24, sub2_towerbkgd_cemc );
        std::copy( intree->sub2_towerbkgd_hcalin, intree->sub2_towerbkgd_hcalin + 24, sub2_towerbkgd_hcalin );
        std::copy( intree->sub2_towerbkgd_hcalout, intree->sub2_towerbkgd_hcalout + 24, sub2_towerbkgd_hcalout );

        sum_eT_cemc = intree->sum_eT_cemc;
        sum_eT_hcalin = intree->sum_eT_hcalin;
        sum_eT_hcalout = intree->sum_eT_hcalout;
        sum_eT_cemc_sub1 = intree->sum_eT_cemc_sub1;
        sum_eT_hcalin_sub1 = intree->sum_eT_hcalin_sub1;
        sum_eT_hcalout_sub1 = intree->sum_eT_hcalout_sub1;

        std::vector< std::pair< size_t, float > > acc_tjets {}; 
        std::vector< std::pair< size_t, float > > acc_rjets {}; 
        for ( size_t it = 0; it < intree->tj_pt->size(); ++it ) {
            if ( intree->tj_pt -> at(it) < TRUTH_MIN_PT || intree->tj_pt -> at(it) > TRUTH_MAX_PT ) continue;
            if ( TRUTH_IN_ETA_RANGE && !AnaUtils::accept_jet_eta( intree->tj_eta->at(it), intree->zvrtx , jet_R_float ) ) continue;
            acc_tjets.emplace_back(it, intree->tj_pt->at(it));
        }
        for ( size_t irj = 0; irj < intree->rj_pt->size(); ++irj ) {
            if ( intree->rj_pt->at(irj) < RECO_MIN_PT || intree->rj_pt->at(irj) > RECO_MAX_PT ) continue;
            if ( RECO_IN_ETA_RANGE && !AnaUtils::accept_jet_eta( intree->rj_eta->at(irj), intree->zvrtx , jet_R_float ) ) continue;
            if ( intree->rj_e->at(irj) <= 0.0f ) continue;
            acc_rjets.emplace_back(irj, intree->rj_pt->at(irj));
        }
        if ( acc_tjets.size() == 0 || acc_rjets.size() == 0 ) continue;

        std::sort( acc_tjets.begin(), acc_tjets.end(), []( const auto & a, const auto & b ) { return a.second > b.second; } );
        std::sort( acc_rjets.begin(), acc_rjets.end(), []( const auto & a, const auto & b ) { return a.second > b.second; } );

        if ( acc_tjets.at(0).second < tpt1_mins[pthat_idx] || acc_tjets.at(0).second > tpt1_maxs[pthat_idx] ) continue;
    
        // fill out the vectors for the tree
        for ( const auto & [irj, rpt] : acc_rjets ) {
            rj_e.push_back( intree->rj_e->at(irj) );
            rj_pt.push_back( intree->rj_pt->at(irj) );
            rj_eta.push_back( intree->rj_eta->at(irj) );
            rj_phi.push_back( intree->rj_phi->at(irj) );
            rj_unsub_e.push_back( intree->rj_unsub_e->at(irj) );
            rj_unsub_pt.push_back( intree->rj_unsub_pt->at(irj) );
        }

        for ( const auto & [it, tpt] : acc_tjets ) {

            tj_e.push_back( intree->tj_e->at(it) );
            tj_pt.push_back( intree->tj_pt->at(it) );
            tj_eta.push_back( intree->tj_eta->at(it) );
            tj_phi.push_back( intree->tj_phi->at(it) );
            int match_idx = -1;
            float dr_curr = dr_min;
            for ( size_t irj = 0; irj < rj_pt.size(); ++irj ) {
                float dr = AnaUtils::calc_dr( tj_eta.back(), tj_phi.back(), rj_eta.at(irj), rj_phi.at(irj) );
                if ( dr < dr_curr ) {
                    dr_curr = dr;
                    match_idx = irj;
                }
            }
            tj_rj_match_idx.push_back( match_idx );   
        }

        tout -> Fill();

    } // end loop over entries
    std::cout << "Event loop complete. Now writing output file..." << std::endl;
    for ( int i = 0; i < N_SAMPLES; ++i ) {
        std::cout << "pthat: " << (i+1)*10 << ", nevents: " << nevents[i] << std::endl;
    }
    
    std::cout << "Input file closed: " << infile << std::endl;
    std::cout << "Now performing fits to extract JES and JER..." << std::endl;

    PlotUtils::SetStyle();
    fout -> cd();
    tout -> Write();
    std::cout << "Tree written to output file." << std::endl;
    fout -> Close();

    std::cout << "Output file written successfully: " << outfile << std::endl;
    
    delete intree;
    
    return 0;
}

int merge_sim( 
    const int jetR = 3 ,
    const std::string & in_base = "/sphenix/tg/tg01/jets/tmengel/mdc2/"
) {
    
    for ( int flowIdx = 0; flowIdx <= 2; flowIdx++ ) {
        for ( int pthat = 10; pthat <= 30; pthat += 10 ) {
            std::cout << "Merging files for flowIdx = " << flowIdx << " and jetR = " << jetR << std::endl;
            const std::string infile_new = Form("%s/april30/hadded_v5/run31_jet%d_april30_flow%d_matched_v2/all.root", in_base.c_str(), pthat, flowIdx);
            const std::string infile_old = Form("%s/april24/hadded_v5/run31_jet%d_april24_flow%d_matched_v2/all.root", in_base.c_str(), pthat, get_newFlowIndx(flowIdx));
            parse_sim( infile_new, pthat, flowIdx, jetR, Form("/sphenix/user/tmengel/PPG14/macros/truthjet/calov2/rootfiles/tree_flow%d_R%02d_new", flowIdx, jetR) );
            parse_sim( infile_old, pthat, flowIdx, jetR, Form("/sphenix/user/tmengel/PPG14/macros/truthjet/calov2/rootfiles/tree_flow%d_R%02d_old", flowIdx, jetR) );
        }
    }
    return 0;
}
