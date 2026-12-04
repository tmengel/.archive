#ifndef _JESJER_C_
#define _JESJER_C_

#include <AnaUtils.h>
#include <PlotUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const int PTHATS[]     = { 10, 20, 30 };
const int N_SAMPLES    = sizeof(PTHATS) / sizeof(PTHATS[0]);

const double  RECO_MIN_PT  = 5.0;
const double  TRUTH_MIN_PT = 5.0; 
const double  RECO_MAX_PT  = 100.0;
const double  TRUTH_MAX_PT = 100.0;

const bool    RECO_IN_ETA_RANGE = true;
const bool    TRUTH_IN_ETA_RANGE = true;

const double  DR_FRAC_MATCHING = 0.75; // x R 


const double get_weight( const int pthat , const int nevents = 3000000 ) {
    const std::vector< double > k_weights  = { 3.997e+06, 6.2623e+04, 2.5298e+03 };
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    return ( k_weights.at(pthat_idx) / static_cast<double>(nevents) );
};

const std::pair<double, double> get_pt_cuts( const int jetR, const int pthat ) {

    const std::vector< std::vector< double > > k_ptbounds = {
        { 10, 20, 30, 40 },
        { 10, 20, 30, 40 },
        { 10, 20, 30, 40 }
    };

    int jetr_idx = jetR - 2;
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    return std::make_pair( k_ptbounds.at(jetr_idx).at(pthat_idx), k_ptbounds.at(jetr_idx).at(pthat_idx + 1) );
};

struct InTree {
 
 public:
    int pthat;
    int jetR;
    int flow_mode;
    float zvrtx;
    float b;
    float psi2;
    int cent;
    float sum_eT_all;
    float sum_eT_omit2;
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

    InTree( const std::string & infile, const std::string & tree_name = "T" ) {
        fin = TFile::Open( infile.c_str(), "READ" );
        if ( !fin || fin->IsZombie() ) { std::cerr << "Error opening input file: " << infile << std::endl; throw std::runtime_error("Failed to open input file"); }
        t = (TTree*)fin->Get(tree_name.c_str());
        if ( !t ) { std::cerr << "Error: TTree '" << tree_name << "' not found in file: " << infile << std::endl; throw std::runtime_error("TTree not found in input file"); }
        nentries = t->GetEntries();
        std::cout << "Number of entries in TTree: " << nentries << std::endl;
        t -> SetBranchStatus("*", false);
        if ( true ) 
        {
            t -> SetBranchStatus("pthat", true);
            t -> SetBranchStatus("jetR", true);
            t -> SetBranchStatus("flow_mode", true);
            t -> SetBranchStatus("zvrtx", true);
            t -> SetBranchStatus("b", true);
            t -> SetBranchStatus("psi2", true);
            t -> SetBranchStatus("cent", true);
            t -> SetBranchStatus("sum_eT_all", true);
            t -> SetBranchStatus("sum_eT_omit2", true);
            t -> SetBranchStatus("rjet_pt", true);
            t -> SetBranchStatus("rjet_eta", true);
            t -> SetBranchStatus("rjet_phi", true);
            t -> SetBranchStatus("rjet_e", true);
            t -> SetBranchStatus("rjet_unsub_pt", true);
            t -> SetBranchStatus("rjet_unsub_e", true);
            t -> SetBranchStatus("tjet_pt", true);
            t -> SetBranchStatus("tjet_eta", true);
            t -> SetBranchStatus("tjet_phi", true);
            t -> SetBranchStatus("tjet_e", true);

            
            t -> SetBranchAddress("pthat", &pthat);
            t -> SetBranchAddress("jetR", &jetR);
            t -> SetBranchAddress("flow_mode", &flow_mode);
            t -> SetBranchAddress("zvrtx", &zvrtx);
            t -> SetBranchAddress("b", &b);
            t -> SetBranchAddress("psi2", &psi2);
            t -> SetBranchAddress("cent", &cent);
            t -> SetBranchAddress("sum_eT_all", &sum_eT_all);
            t -> SetBranchAddress("sum_eT_omit2", &sum_eT_omit2);
            t -> SetBranchAddress("rjet_pt", &rj_pt);
            t -> SetBranchAddress("rjet_eta", &rj_eta);
            t -> SetBranchAddress("rjet_phi", &rj_phi);
            t -> SetBranchAddress("rjet_e", &rj_e);
            t -> SetBranchAddress("rjet_unsub_pt", &rj_unsub_pt);
            t -> SetBranchAddress("rjet_unsub_e", &rj_unsub_e);
            t -> SetBranchAddress("tjet_pt", &tj_pt);
            t -> SetBranchAddress("tjet_eta", &tj_eta);
            t -> SetBranchAddress("tjet_phi", &tj_phi);
            t -> SetBranchAddress("tjet_e", &tj_e);
        }
        std::cout << "Finished setting branch addresses." << std::endl;
    }
    ~InTree() {
        if ( fin ) { fin->Close(); }
    }

    void GetEntry( const int entry ) {
        t->GetEntry(entry);
    }

};

int jesjerana( const int jetR, const int flowMode, const std::string & infile, const std::string & outdir ) {
   
    std::cout << "Running JES/JER analysis for jetR = " << jetR << ", flow mode = " << flowMode << std::endl;
    std::cout << "Input file: " << infile << std::endl;
    std::cout << "Output dir: " << outdir << std::endl;
    gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );
    std::cout << "Created output directory if it did not exist." << std::endl;
    std::cout << "Truth jet pT range: " << TRUTH_MIN_PT << " - " << TRUTH_MAX_PT << " GeV" << std::endl;
    std::cout << "Reco jet pT range: " << RECO_MIN_PT << " - " << RECO_MAX_PT << " GeV" << std::endl;


    std::string outfile = Form("%s/flow%d_R%02d.root", outdir.c_str(), flowMode, jetR);

    auto * intree = new InTree( infile );

    int nevents[N_SAMPLES] = {0};
    double tpt1_mins[N_SAMPLES] = {0.0};
    double tpt1_maxs[N_SAMPLES] = {0.0};
    double pthat_weights[N_SAMPLES] = {0.0};    
    memset( nevents, 0, sizeof(nevents) );
    memset( tpt1_mins, 0, sizeof(tpt1_mins) );
    memset( tpt1_maxs, 0, sizeof(tpt1_maxs) );
    memset( pthat_weights, 0, sizeof(pthat_weights) );
    
    int pthat = -1;
    int flow_mode = -1;
    int jetr = -1;
    double weight = 1.0;

    int cent;
    float zvrtx, b, psi2;
    float sum_eT_all, sum_eT_omit2;
    std::vector< float > rj_e {};
    std::vector< float > rj_pt {};
    std::vector< float > rj_eta {};
    std::vector< float > rj_phi {};
    std::vector< float > rj_unsub_e {};
    std::vector< float > rj_unsub_pt {};
    std::vector< int >   rj_tj_match_idx {};
    std::vector< float > tj_e {};
    std::vector< float > tj_pt {};
    std::vector< float > tj_eta {};
    std::vector< float > tj_phi {};
    std::vector< int >   tj_rj_match_idx {}; 
    
    auto * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto * tout = new TTree("T", "T");
    if (true)
    {
        tout -> Branch("weight", &weight, "weight/D");
        tout -> Branch("pthat", &pthat, "pthat/I");
        tout -> Branch("jetR", &jetr, "jetR/I");
        tout -> Branch("flow_mode", &flow_mode, "flow_mode/I");
        tout -> Branch("zvrtx", &zvrtx, "zvrtx/F");
        tout -> Branch("cent", &cent, "cent/I");
        tout -> Branch("b", &b, "b/F");
        tout -> Branch("psi2", &psi2, "psi2/F");
        tout -> Branch("sum_eT_all", &sum_eT_all, "sum_eT_all/F");
        tout -> Branch("sum_eT_omit2", &sum_eT_omit2, "sum_eT_omit2/F");
        tout -> Branch("rj_e", &rj_e);
        tout -> Branch("rj_pt", &rj_pt);
        tout -> Branch("rj_eta", &rj_eta);
        tout -> Branch("rj_phi", &rj_phi);
        tout -> Branch("rj_unsub_e", &rj_unsub_e);
        tout -> Branch("rj_unsub_pt", &rj_unsub_pt);
        tout -> Branch("rj_tj_match_idx", &rj_tj_match_idx);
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
        rj_tj_match_idx.clear();
        tj_e.clear();
        tj_pt.clear();
        tj_eta.clear();
        tj_phi.clear();
        tj_rj_match_idx.clear(); 
    };

    TH3D * h3_pt_truth_res_cent[4];
    std::vector< std::string > reslabs = { "all", "ip", "mp", "op" };
    for ( int i = 0; i < 4; ++i ) {
        h3_pt_truth_res_cent[i] = new TH3D( 
            Form("h3_pt_res_cent_%s", reslabs[i].c_str()), 
            Form("h3_pt_res_cent_%s;p_{T,truth} (GeV);p_{T,reco} / p_{T,truth};Centrality (%%)", reslabs[i].c_str()),
            100, 0.0, 100.0,
            300, 0.0, 3.0,
            10, 0.0, 100.0
        );
    }
    auto * h2_pt_truth_cent = new TH2D( 
        "h2_pt_truth_cent", 
        "h2_pt_truth_cent;p_{T,truth} (GeV);Centrality (%)", 
        100, 0.0, 100.0,
        10, 0.0, 100.0
    );
    auto * h2_pt_reco_cent = new TH2D( 
        "h2_pt_reco_cent", 
        "h2_pt_reco_cent;p_{T,reco} (GeV);Centrality (%)", 
        100, 0.0, 100.0,
        10, 0.0, 100.0
    );
    auto * h3_pt_truth_pt_reco_cent = new TH3D( 
        "h3_pt_truth_pt_reco_cent", 
        "h3_pt_truth_pt_reco_cent;p_{T,truth} (GeV);p_{T,reco} (GeV);Centrality (%)",
        100, 0.0, 100.0,
        100, 0.0, 100.0,
        10, 0.0, 100.0
    );
    auto * h2_dpsi_cent = new TH2D( 
        "h2_dpsi_cent", 
        "h2_dpsi_cent;#Delta#psi_{2} (rad);Centrality (%)",
        3, 0.0, TMath::Pi()/2.0,
        10, 0.0, 100.0
    );
    auto * h3_pt_reco_matched_sub_cent = new TH3D( 
        "h3_pt_reco_matched_sub_cent", 
        "h3_pt_reco_matched_sub_cent;p_{T,truth} (GeV);E_{sub} - E_{raw} (GeV);Centrality (%)",
        100, 0.0, 100.0,
        200, -100.0, 100.0,
        10, 0.0, 100.0
    );

    std::cout << "Starting event loop over " << intree->nentries << " entries..." << std::endl;

    const float jet_R_float = static_cast<float>(jetR) / 10.0;
    const float dr_min = jet_R_float * DR_FRAC_MATCHING;
    for ( int i = 0; i < N_SAMPLES; i++ ) {
        pthat_weights[i] = get_weight( (i+1)*10 );
        tpt1_mins[i] = get_pt_cuts( jetR, (i+1)*10 ).first;
        tpt1_maxs[i] = get_pt_cuts( jetR, (i+1)*10 ).second;
        std::cout << "pthat: " << (i+1)*10 << ", weight: " << pthat_weights[i] << ", tpt1_min: " << tpt1_mins[i] << ", tpt1_max: " << tpt1_maxs[i] << std::endl;
    }
    std::cout << "Using jet R = " << jet_R_float << " with dr matching cut of " << dr_min << std::endl;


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

        cent = intree->cent;
        zvrtx = intree->zvrtx;
        b = intree->b;
        psi2 = intree->psi2;
        sum_eT_all = intree->sum_eT_all;
        sum_eT_omit2 = intree->sum_eT_omit2;
        

        weight = pthat_weights[pthat_idx];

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

        h2_pt_truth_cent->Fill( acc_tjets.at(0).second, intree->cent, weight );
        
        if ( acc_tjets.at(0).second < tpt1_mins[pthat_idx] || acc_tjets.at(0).second > tpt1_maxs[pthat_idx] ) continue;
    
        // fill out the vectors for the tree
        for ( const auto & [irj, rpt] : acc_rjets ) {
            rj_e.push_back( intree->rj_e->at(irj) );
            rj_pt.push_back( intree->rj_pt->at(irj) );
            rj_eta.push_back( intree->rj_eta->at(irj) );
            rj_phi.push_back( intree->rj_phi->at(irj) );
            rj_unsub_e.push_back( intree->rj_unsub_e->at(irj) );
            rj_unsub_pt.push_back( intree->rj_unsub_pt->at(irj) );
            rj_tj_match_idx.push_back(-1);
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
                if ( dr < dr_min ) {
                    rj_tj_match_idx.at(irj) = tj_pt.size() - 1;
                }
            }
            tj_rj_match_idx.push_back( match_idx );   
        }

        tout -> Fill();

        // loop over truth jets and fill histograms
        for ( size_t it = 0; it < tj_pt.size(); ++it ) {

            int tj_match_idx = tj_rj_match_idx.at(it);
            
            if ( tj_match_idx < 0 ) continue; // skip if no matched reco jet

            float tpt = tj_pt.at(it);
            float rpt = rj_pt.at(tj_match_idx);
            float res = rpt / tpt;

            h3_pt_truth_res_cent[0]->Fill( tpt, res, intree->cent, weight );
            
            float tphi = tj_phi.at(it);
            if ( AnaUtils::in_plane( intree->psi2, tphi ) ) {
                h3_pt_truth_res_cent[1]->Fill( tpt, res, intree->cent, weight );
            } else if ( AnaUtils::mid_plane( psi2, tphi ) ) {
                h3_pt_truth_res_cent[2]->Fill( tpt, res, intree->cent, weight );
            } else if ( AnaUtils::out_of_plane( psi2, tphi ) ) {
                h3_pt_truth_res_cent[3]->Fill( tpt, res, intree->cent, weight );
            }

            // h2_pt_truth_cent->Fill( tpt, intree->cent, weight );
            
            h2_pt_reco_cent->Fill( rpt, intree->cent, weight );
            
            h3_pt_truth_pt_reco_cent->Fill( tpt, rpt, intree->cent, weight );

            h2_dpsi_cent->Fill( AnaUtils::get_dpsi2( psi2, tphi ), intree->cent, weight );
            
            h3_pt_reco_matched_sub_cent->Fill( tpt, rj_e.at( tj_match_idx) - rj_unsub_e.at( tj_match_idx), intree->cent, weight );

        }// end loop over truth jets

    } // end loop over entries
    std::cout << "Event loop complete. Now writing output file..." << std::endl;
    for ( int i = 0; i < N_SAMPLES; ++i ) {
        std::cout << "pthat: " << (i+1)*10 << ", nevents: " << nevents[i] << std::endl;
    }
    
    std::cout << "Input file closed: " << infile << std::endl;
    std::cout << "Now performing fits to extract JES and JER..." << std::endl;

    TH2D * h2_pt_truth_cent_jes[4];
    TH2D * h2_pt_truth_cent_jer[4];
    
    TF1 * f1_gaus = nullptr;
    TCanvas * c = nullptr;
    
    PlotUtils::SetStyle();

    std::string plot_dir = Form("%s/plots", outdir.c_str());
    gSystem->Exec( Form("mkdir -p %s", plot_dir.c_str()) );

    const double min_pt_truth = 5.0;
    const double max_pt_truth = 55.0;
    const double pt_truth_bin_width = 5.0;
    double pt_truth_bins[ static_cast<int>((max_pt_truth - min_pt_truth) / pt_truth_bin_width) + 1 ];
    for ( size_t i = 0; i < sizeof(pt_truth_bins)/sizeof(pt_truth_bins[0]); ++i ) {
        pt_truth_bins[i] = min_pt_truth + i * pt_truth_bin_width;
    }
    const int n_pt_truth_bins = sizeof(pt_truth_bins) / sizeof(pt_truth_bins[0]) - 1;

    const double cent_bins[] = { 0, 10, 20, 30, 40, 50, 60 };
    const double n_cent_bins = sizeof(cent_bins) / sizeof(cent_bins[0]) - 1;

    for ( int i = 0; i < 4; ++i ) {

        h2_pt_truth_cent_jes[i] = new TH2D( 
            Form("h2_pt_truth_cent_jes_%s", reslabs[i].c_str()), 
            Form("h2_pt_truth_cent_jes_%s;p_{T,truth} (GeV);Centrality (%%)", reslabs[i].c_str()), 
            n_pt_truth_bins, pt_truth_bins,
            n_cent_bins, cent_bins
        );

        h2_pt_truth_cent_jer[i] = new TH2D(
            Form("h2_pt_truth_cent_jer_%s", reslabs[i].c_str()),
            Form("h2_pt_truth_cent_jer_%s;p_{T,truth} (GeV);Centrality (%%)", reslabs[i].c_str()),
            n_pt_truth_bins, pt_truth_bins,
            n_cent_bins, cent_bins
        );

        for ( int ibin = 1; ibin <= h3_pt_truth_res_cent[i]->GetZaxis()->GetNbins(); ++ibin ) {   
                         
            auto cent_val = h3_pt_truth_res_cent[i]->GetZaxis()->GetBinCenter( ibin );
            std::string centoutdir = Form("%s/cent_%.0f-%.0f", plot_dir.c_str(), h3_pt_truth_res_cent[i]->GetZaxis()->GetBinLowEdge(ibin), h3_pt_truth_res_cent[i]->GetZaxis()->GetBinUpEdge(ibin) );
            if ( cent_val >= 60.0 ) {
                continue;
            }

            gSystem->Exec( Form("mkdir -p %s", centoutdir.c_str()) );

            for ( int jbin = 0; jbin < n_pt_truth_bins; ++jbin ) {
                auto pt_val = pt_truth_bins[jbin] + pt_truth_bin_width / 2.0;
                h3_pt_truth_res_cent[i]->GetZaxis()->SetRange( ibin, ibin );
                int ptbin1 = h3_pt_truth_res_cent[i]->GetXaxis()->FindBin( pt_truth_bins[jbin] );
                int ptbin2 = h3_pt_truth_res_cent[i]->GetXaxis()->FindBin( pt_truth_bins[jbin] + pt_truth_bin_width );
                h3_pt_truth_res_cent[i]->GetXaxis()->SetRange( ptbin1, ptbin2 );
                auto h1_proj = (TH1D*)h3_pt_truth_res_cent[i]->Project3D("y");
                if ( h1_proj -> GetEntries() < 1 )
                {
                    std::cerr << "Warning: No entries in projection for cent " << cent_val << " and pt " << pt_val << " in " << reslabs[i] << " category. Skipping fit for this bin." << std::endl;
                    continue;
                } 

                auto min_x = h1_proj->GetXaxis()->GetBinLowEdge( 1 );
                auto max_x = h1_proj->GetXaxis()->GetBinUpEdge( h1_proj->GetXaxis()->GetNbins() );
                std::cout << "Fitting projection for cent " << cent_val << " and pt " << pt_val << " in " << reslabs[i] << " category with range [" << min_x << ", " << max_x << "]" << std::endl;
                f1_gaus = new TF1( "f1_gaus", "gaus", min_x, max_x );
                h1_proj->Fit( f1_gaus, "QR0L","", min_x, max_x );
                h1_proj->Fit( f1_gaus, "QR0L","", f1_gaus->GetParameter(1) - 1.5*f1_gaus->GetParameter(2), f1_gaus->GetParameter(1) + 1.5*f1_gaus->GetParameter(2) );
                
                f1_gaus->SetLineColor(kRed);
                f1_gaus->SetLineWidth(2);

                double jes       = f1_gaus -> GetParameter(1);
                double jes_err   = f1_gaus -> GetParError(1);
                double jer       = f1_gaus -> GetParameter(2) / jes;
                double jer_err   = f1_gaus -> GetParError(2) / jes + (f1_gaus->GetParameter(2) * jes_err) / (jes*jes);

                h2_pt_truth_cent_jes[i]->SetBinContent( jbin+1, ibin, jes );
                h2_pt_truth_cent_jes[i]->SetBinError( jbin+1, ibin, jes_err );
                if( !std::isnan(jer) && std::isfinite(jer) && jer > 0 ) {
                    h2_pt_truth_cent_jer[i]->SetBinContent( jbin+1, ibin, jer );
                    h2_pt_truth_cent_jer[i]->SetBinError( jbin+1, ibin, jer_err );
                } 

                c = new TCanvas();
                c -> cd();
                h1_proj -> SetLineColor(kBlack);
                h1_proj -> SetMarkerStyle(20);
                h1_proj -> GetXaxis()->SetTitle("p_{T,reco} / p_{T,truth}");
                h1_proj -> GetYaxis()->SetTitle("Entries");
                h1_proj -> SetLineWidth(2);
                h1_proj -> Draw("hist");
                f1_gaus -> Draw("same");
                PlotUtils::myText( 0.5, 0.9, kBlack,Form("Cent %.1f - %.1f%%, p_{T,truth} = %.1f GeV", h3_pt_truth_res_cent[i]->GetZaxis()->GetBinLowEdge(ibin), h3_pt_truth_res_cent[i]->GetZaxis()->GetBinUpEdge(ibin), pt_val ), 0.04 );
                c -> SaveAs( Form("%s/gaus_fit_%s_pt%.0f.png", centoutdir.c_str(), reslabs[i].c_str(), pt_val ) );
                delete c;
                delete h1_proj;
                delete f1_gaus;
            }
        }
        fout->cd();
        h2_pt_truth_cent_jes[i]->Write();
        h2_pt_truth_cent_jer[i]->Write();
    }
    for ( int i = 0; i < 4; ++i )
    {
        for ( int ibin = 1; ibin <= h2_pt_truth_cent_jes[i]->GetYaxis()->GetNbins(); ++ibin )
        {
            h2_pt_truth_cent_jes[i]->GetYaxis()->SetRange( ibin, ibin );
            auto h1_pt_truth_res = (TH1D*)h2_pt_truth_cent_jes[i]->ProjectionX( Form("h1_pt_truth_res_jes_%s_cent%d", reslabs[i].c_str(), (int)h2_pt_truth_cent_jes[i]->GetYaxis()->GetBinCenter(ibin)), ibin, ibin );
            h1_pt_truth_res->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
            h1_pt_truth_res->GetYaxis()->SetTitle("p_{T,reco} / p_{T,truth}");
            h1_pt_truth_res->SetTitle( Form("p_{T,reco} / p_{T,truth} vs p_{T,truth} for cent %.1f - %.1f%%", h2_pt_truth_cent_jes[i]->GetYaxis()->GetBinLowEdge(ibin), h2_pt_truth_cent_jes[i]->GetYaxis()->GetBinUpEdge(ibin) ) );
            auto h1_pt_truth_res_jer = (TH1D*)h2_pt_truth_cent_jer[i]->ProjectionX( Form("h1_pt_truth_res_jer_%s_cent%d", reslabs[i].c_str(), (int)h2_pt_truth_cent_jer[i]->GetYaxis()->GetBinCenter(ibin)), ibin, ibin );
            h1_pt_truth_res_jer->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
            h1_pt_truth_res_jer->GetYaxis()->SetTitle("p_{T,reco} / p_{T,truth}");
            h1_pt_truth_res_jer->SetTitle( Form("p_{T,reco} / p_{T,truth} vs p_{T,truth} for cent %.1f - %.1f%%", h2_pt_truth_cent_jer[i]->GetYaxis()->GetBinLowEdge(ibin), h2_pt_truth_cent_jer[i]->GetYaxis()->GetBinUpEdge(ibin) ) );
            fout->cd();
            h1_pt_truth_res->Write();
            h1_pt_truth_res_jer->Write();
        }
    }
    
    for ( int i = 0; i < 4; ++i ) { h3_pt_truth_res_cent[i]->Write(); }
    h2_pt_truth_cent->Write();
    h2_pt_reco_cent->Write();
    h3_pt_truth_pt_reco_cent->Write();
    h2_dpsi_cent->Write();
    h3_pt_reco_matched_sub_cent->Write();

    auto * h2_pt_truth_pt_reco = (TH2D*)h3_pt_truth_pt_reco_cent->Project3D("yx");
    h2_pt_truth_pt_reco->SetName("h2_pt_truth_pt_reco");
    h2_pt_truth_pt_reco->SetTitle("h2_pt_truth_pt_reco");
    h2_pt_truth_pt_reco->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h2_pt_truth_pt_reco->GetYaxis()->SetTitle("p_{T,reco} (GeV)");
    h2_pt_truth_pt_reco->Write();
    
    // tout -> Write();
    

    auto * fout_tree = TFile::Open( Form("%s/jes_jer_tree.root", outdir.c_str()), "RECREATE" );
    fout_tree -> cd();
    tout -> Write();
    fout_tree -> Close();

    fout -> Close();

    std::cout << "Output file written successfully: " << outfile << std::endl;
    
    return 0;
}

int jesjer( 
    const int jetR = 2,
    const int flowMode = 3,
    const std::string & outdir = "output" )
{
    
    return jesjerana( 
            jetR,
            flowMode,
            Form("/sphenix/tg/tg01/jets/tmengel/mdc2/calov2/run31/hadded_v4_merged/flow%d_hadded_v4_R0%d_all.root", flowMode, jetR ),
            outdir 
        );
}


#endif 