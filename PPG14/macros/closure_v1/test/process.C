#ifndef __MERGE_SIM_C__
#define __MERGE_SIM_C__

#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const std::vector< int >    t_pt_hat =  { 10, 20, 30};
const std::vector< double > t_weight =  { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
const std::vector< double > t_pt_min =  { 10, 20, 30 };
const std::vector< double > t_pt_max =  { 20, 30, 200 };
const double RECO_PT_MIN = 8.0;

const double CENT_BINS[]  = { 0, 10 , 30 , 50 , 100 };
const double PT_BINS[]    = { 8.4 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 };
const int    NCENT_BINS   = sizeof(CENT_BINS) / sizeof(double) - 1;
const int    NPT_BINS     = sizeof(PT_BINS) / sizeof(double) - 1;

const int NSUMET_BINS = 210;
double SUMET_BINS[ NSUMET_BINS + 1 ];
const double SUMET_MIN = -100;
const double SUMET_MAX = 2000;

const double PT1_START = 17.4; // GeV
const double PT2_START = 8.4; // GeV

const double DETA_CUT = 0.8;
const double DR_CUT = 0.3*1.0;

const int    NDPHI_BINS  = 16;
const int    NDPHI_BINS_DAT = 16;
const double DPHII = 0.0;
const double DPHIF = TMath::Pi();



int process_sim(
    const int runNumber = 31,
    const std::string & outdir = "rootfiles",
    const std::string & TYPE = "scaled_march24_flow0_matched",
    const std::string & indir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v3/"
)
{
    std::cout << "Starting to merge simulation files..." << std::endl;
    std::cout << "Output directory: " << outdir << std::endl;
    std::cout << "Run number: " << runNumber << std::endl;
    std::cout << "TYPE: " << TYPE << std::endl;
    std::cout << "Input directory: " << indir << std::endl;

    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );

    const std::string merged_file = Form("%s/run%d_%s_pTmin_%dGeV.root" , outdir.c_str(), runNumber, TYPE.c_str(), (int)RECO_PT_MIN );    
    std::cout << "Merged output file: " << merged_file << std::endl;

    auto fout = TFile::Open( merged_file.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");

    double weight = 1.0;
    int pt_sample = -1;

    int cent;
    float zvrtx ,psi2;
    float sumeT_all = 0, sumeT_omit2 = 0;

    std::vector< float > t_pt {};
    std::vector< float > t_eta {};
    std::vector< float > t_phi {};
    std::vector< float > t_rdr {};
    std::vector< int >   t_rid {};
    std::vector< float > r_pt {};
    std::vector< float > r_eta {};
    std::vector< float > r_phi {};
    std::vector< float > r_e {};
    std::vector< float > r_pt_un {};
    std::vector< float > r_e_un {};
    std::vector< float > r_tdr {};
    std::vector< int >   r_tid {};

    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "pt_sample", &pt_sample, "pt_sample/I" );
    tout -> Branch( "cent", &cent, "cent/I" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "psi2", &psi2, "psi2/F" );
    tout -> Branch( "sumeT_all", &sumeT_all, "sumeT_all/F" );
    tout -> Branch( "sumeT_omit2", &sumeT_omit2, "sumeT_omit2/F" );
    
    tout -> Branch( "t_pt", &t_pt );
    tout -> Branch( "t_eta", &t_eta );
    tout -> Branch( "t_phi", &t_phi );
    tout -> Branch( "t_rdr", &t_rdr );
    tout -> Branch( "t_rid", &t_rid );

    tout -> Branch( "r_pt", &r_pt );
    tout -> Branch( "r_eta", &r_eta );
    tout -> Branch( "r_phi", &r_phi );
    tout -> Branch( "r_e", &r_e );
    tout -> Branch( "r_pt_un", &r_pt_un );
    tout -> Branch( "r_e_un", &r_e_un );
    tout -> Branch( "r_tdr", &r_tdr );
    tout -> Branch( "r_tid", &r_tid );
    std::vector< int > n_truth_jets_aboveThres( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets_matched_aboveThres( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets_matched( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets_missed_aboveThres( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets_missed( t_pt_hat.size(), 0 );
    std::vector< int > n_reco_pt1( t_pt_hat.size(), 0 );
    std::vector< int > n_reco_pt2( t_pt_hat.size(), 0 );
    std::vector< int > n_reco_pt1_matched( t_pt_hat.size(), 0 );
    std::vector< int > n_reco_pt1_missed( t_pt_hat.size(), 0 );
    std::vector< int > n_reco_pt2_matched( t_pt_hat.size(), 0 );
    std::vector< int > n_reco_pt2_missed( t_pt_hat.size(), 0 );
    std::vector< int > n_accepted( t_pt_hat.size(), 0 );
    std::vector< int > n_total( t_pt_hat.size(), 0 );

    std::cout << "Initialized counters." << std::endl;
    for ( size_t i = 0; i < t_pt_hat.size(); ++i )
    {
        
        const std::string infile = Form("%s/full_run%d_jet%d_%s.root", indir.c_str(), runNumber, t_pt_hat[i], TYPE.c_str() );
        auto fin = TFile::Open( infile.c_str(), "READ" );
        auto t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree in file: " << infile << std::endl; return -1; }
        t -> SetBranchStatus("*", false); // disable all branches

        pt_sample = t_pt_hat[i];
        weight = (3.0/10.0) * t_weight[i] / static_cast<double>(nentries);

        std::cout << "Processing file: " << infile << std::endl;
        std::cout << "Entries: " << nentries << std::endl;
        std::cout << "Weight: " << weight << std::endl;
        std::cout << "Truth jet pT range: [" << t_pt_min[i] << ", " << t_pt_max[i] << "]" << std::endl;

        t -> SetBranchStatus("zvrtx", true);
        t -> SetBranchStatus("psi2", true);
        t -> SetBranchStatus("cent", true);
        t -> SetBranchAddress("zvrtx", &zvrtx);
        t -> SetBranchAddress("psi2", &psi2);
        t -> SetBranchAddress("cent", &cent);

        float sumeT_cemc, sumeT_hcalin, sumeT_hcalout;
        t -> SetBranchStatus("sumeT_cemc", true);
        t -> SetBranchStatus("sumeT_hcalin", true);
        t -> SetBranchStatus("sumeT_hcalout", true);
        t -> SetBranchAddress("sumeT_cemc", &sumeT_cemc);
        t -> SetBranchAddress("sumeT_hcalin", &sumeT_hcalin);
        t -> SetBranchAddress("sumeT_hcalout", &sumeT_hcalout);

        std::vector< float > * tj_pt = 0;
        std::vector< float > * tj_eta = 0;
        std::vector< float > * tj_phi = 0;
        t -> SetBranchStatus("tj_pt", true);
        t -> SetBranchStatus("tj_eta", true);
        t -> SetBranchStatus("tj_phi", true);
        t -> SetBranchAddress("tj_pt", &tj_pt);
        t -> SetBranchAddress("tj_eta", &tj_eta);
        t -> SetBranchAddress("tj_phi", &tj_phi);

        std::vector< float > * rj_e = 0;
        std::vector< float > * rj_pt = 0;
        std::vector< float > * rj_eta = 0;
        std::vector< float > * rj_phi = 0;
        std::vector< float > * rj_unsub_pt = 0;
        std::vector< float > * rj_unsub_e = 0;
        t -> SetBranchStatus("rj_e", true);
        t -> SetBranchStatus("rj_pt", true);
        t -> SetBranchStatus("rj_eta", true);
        t -> SetBranchStatus("rj_phi", true);
        t -> SetBranchStatus("rj_unsub_pt", true);
        t -> SetBranchStatus("rj_unsub_e", true);
        t -> SetBranchAddress("rj_e", &rj_e);
        t -> SetBranchAddress("rj_pt", &rj_pt);
        t -> SetBranchAddress("rj_eta", &rj_eta);
        t -> SetBranchAddress("rj_phi", &rj_phi);
        t -> SetBranchAddress("rj_unsub_pt", &rj_unsub_pt);
        t -> SetBranchAddress("rj_unsub_e", &rj_unsub_e);

        std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;
        // loop over entries and fill tout

        n_accepted[i] = 0;
        n_total[i] = nentries;

        n_truth_jets_aboveThres[i] = 0;
        n_truth_jets[i] = 0;
        n_truth_jets_matched_aboveThres[i] = 0;
        n_truth_jets_matched[i] = 0;
        n_truth_jets_missed_aboveThres[i] = 0;
        n_truth_jets_missed[i] = 0;
        
        n_reco_pt1[i] = 0;
        n_reco_pt2[i] = 0;
        n_reco_pt1_matched[i] = 0;
        n_reco_pt1_missed[i] = 0;
        n_reco_pt2_matched[i] = 0;
        n_reco_pt2_missed[i] = 0;

        for ( int entry = 0; entry < nentries; ++entry )
        {
            if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
            t -> GetEntry( entry );

            // clear vectors
            t_pt.clear();
            t_eta.clear();
            t_phi.clear();
            t_rdr.clear();
            t_rid.clear();
            r_pt.clear();
            r_eta.clear();
            r_phi.clear();
            r_e.clear();
            r_pt_un.clear();
            r_e_un.clear();
            r_tdr.clear();
            r_tid.clear();
            
            sumeT_all = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
        
            std::vector< std::pair< int, float > > accepted_tj {};
            for ( size_t itj = 0; itj < tj_pt->size(); ++itj ) 
            { 
                if ( tj_pt->at(itj) < RECO_PT_MIN ) { continue; }
                accepted_tj.emplace_back( itj, tj_pt->at(itj) ); 
            }
            if ( accepted_tj.size()  == 0 ) { continue; } // skip events with no truth jets

            std::sort( accepted_tj.begin(), accepted_tj.end(), 
                []( const std::pair< int, float > & a, const std::pair< int, float > & b ) { return a.second > b.second; } 
            );

            if ( accepted_tj[0].second <= t_pt_min[i] || accepted_tj[0].second > t_pt_max[i] ) { continue; } // skip events where leading truth jet is outside of pT hat range

            n_accepted[i]++;


            std::vector< std::pair< int, float > > accepted_rj {};
            for ( size_t irj = 0; irj < rj_pt->size(); ++irj ) 
            {
                if ( rj_pt->at(irj) < RECO_PT_MIN ) { continue; }
                if ( rj_e->at(irj) <= 0 ) { continue; }
                if ( !AnaUtils::accept_jet_eta( rj_eta->at(irj) , zvrtx , 0.3 ) ) { continue; }
                accepted_rj.emplace_back( irj, rj_pt->at(irj) );
            }
            if ( accepted_rj.size() == 0 ) { continue; } // skip events with no accepted reco jets

            std::sort( accepted_rj.begin(), accepted_rj.end(), 
                []( const std::pair< int, float > & a, const std::pair< int, float > & b ) { return a.second > b.second; } 
            );

            // easy peasy
            sumeT_omit2 = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
            sumeT_omit2 -= rj_e->at( accepted_rj[0].first ) / cosh( rj_eta->at( accepted_rj[0].first ) );
            if ( accepted_rj.size() > 1 ) { sumeT_omit2 -= rj_e->at( accepted_rj[1].first ) / cosh( rj_eta->at( accepted_rj[1].first ) ); }

            // do truth jets first
            for ( const auto & tj_info : accepted_tj )
            {
                size_t itj = tj_info.first;
                t_pt.push_back( tj_pt->at(itj) );
                t_eta.push_back( tj_eta->at(itj) );
                t_phi.push_back( tj_phi->at(itj) );

                if ( tj_pt->at(itj) > RECO_PT_MIN ) {  n_truth_jets_aboveThres[i]++; }
                n_truth_jets[i]++;

                float min_dr = 0.3;
                int rj_id = -1;
                for ( const auto & rj_info : accepted_rj )
                {
                    size_t irj = rj_info.first;
                    float dr = AnaUtils::calc_dr( tj_eta->at(itj), tj_phi->at(itj), rj_eta->at(irj), rj_phi->at(irj) );
                    if ( dr < min_dr )
                    {
                        min_dr = dr;
                        rj_id = irj;
                    }
                }
                t_rdr.push_back( min_dr );
                t_rid.push_back( rj_id );
                if ( rj_id >= 0 )
                {
                    if ( tj_pt->at(itj) > RECO_PT_MIN ) { n_truth_jets_matched_aboveThres[i]++; }
                    n_truth_jets_matched[i]++;
                }
                else
                {
                    if ( tj_pt->at(itj) > RECO_PT_MIN ) { n_truth_jets_missed_aboveThres[i]++; }
                    n_truth_jets_missed[i]++;
                }
            }

            // then do reco jets
            int iter_rj = 0;
            for ( const auto & rj_info : accepted_rj )
            {                
                size_t irj = rj_info.first;

                if (iter_rj == 0 ) { n_reco_pt1[i]++; }
                else if ( iter_rj == 1 ) { n_reco_pt2[i]++; } 

                r_pt.push_back( rj_pt ->at(irj) );
                r_eta.push_back( rj_eta ->at(irj) );
                r_phi.push_back( rj_phi ->at(irj) );
                r_e.push_back( rj_e ->at(irj) );
                r_pt_un.push_back( rj_unsub_pt ->at(irj) );
                r_e_un.push_back( rj_unsub_e ->at(irj) );
                float min_dr = 0.3;
                int tj_id = -1;
                for ( const auto & tj_info : accepted_tj )
                {
                    size_t itj = tj_info.first;
                    float dr = AnaUtils::calc_dr( tj_eta->at(itj), tj_phi->at(itj), rj_eta->at(irj), rj_phi->at(irj) );
                    if ( dr < min_dr )                    
                    {
                        min_dr = dr;
                        tj_id = itj;
                    }
                }
                r_tdr.push_back( min_dr );
                r_tid.push_back( tj_id );

                if ( tj_id >= 0 )
                {
                    if ( iter_rj == 0 ) { n_reco_pt1_matched[i]++; }
                    else if ( iter_rj == 1 ) { n_reco_pt2_matched[i]++; } 
                }
                else
                {
                    if ( iter_rj == 0 ) { n_reco_pt1_missed[i]++; }
                    else if ( iter_rj == 1 ) { n_reco_pt2_missed[i]++; }
                }
                iter_rj++;
            }

            tout -> Fill();

        }

        std::cout << "Finished processing file: " << infile << std::endl;
        fin -> Close();
    }

    std::cout << "Finished processing all files. Writing output..." << std::endl;
    int nn_truth_jets_aboveThres = 0, nn_truth_jets = 0;
    int nn_truth_jets_matched_aboveThres = 0, nn_truth_jets_matched = 0;
    int nn_truth_jets_missed_aboveThres = 0, nn_truth_jets_missed = 0;
    int nn_reco_pt1 = 0, nn_reco_pt2 = 0;
    int nn_reco_pt1_matched = 0, nn_reco_pt1_missed = 0;
    int nn_reco_pt2_matched = 0, nn_reco_pt2_missed = 0;
    int nn_accepted = 0, nn_total = 0;
    for ( size_t i = 0; i < t_pt_hat.size(); ++i )
    {
        std::cout << "pT hat: " << t_pt_hat[i] << " GeV" << std::endl;
        std::cout << "Events (tot, acc, frac): " << n_total[i] << ", " << n_accepted[i] << ", " << static_cast<double>(n_accepted[i]) / n_total[i] << std::endl;
        std::cout << "Truth jets (tot, matched, frac): " << n_truth_jets[i] << ", " << n_truth_jets_matched[i] << ", " << static_cast<double>(n_truth_jets_matched[i]) / n_truth_jets[i] << std::endl;
        std::cout << "Truth jets missed (tot, frac): " << n_truth_jets_missed[i] << ", " << static_cast<double>(n_truth_jets_missed[i]) / n_truth_jets[i] << std::endl;
        std::cout << "Truth jets above " << RECO_PT_MIN << " GeV (tot, matched, frac): " << n_truth_jets_aboveThres[i] << ", " << n_truth_jets_matched_aboveThres[i] << ", " << static_cast<double>(n_truth_jets_matched_aboveThres[i]) / n_truth_jets_aboveThres[i] << std::endl;
        std::cout << "Truth jets above " << RECO_PT_MIN << " GeV missed (tot, frac): " << n_truth_jets_missed_aboveThres[i] << ", " << static_cast<double>(n_truth_jets_missed_aboveThres[i]) / n_truth_jets_aboveThres[i] << std::endl;
        std::cout << "Reco jets pt1 (tot, matched, frac): " << n_reco_pt1[i] << ", " << n_reco_pt1_matched[i] << ", " << static_cast<double>(n_reco_pt1_matched[i]) / n_reco_pt1[i] << std::endl;
        std::cout << "Reco jets pt2 (tot, matched, frac): " << n_reco_pt2[i] << ", " << n_reco_pt2_matched[i] << ", " << static_cast<double>(n_reco_pt2_matched[i]) / n_reco_pt2[i] << std::endl;
        std::cout << "Reco jets pt1 missed (tot, frac): " << n_reco_pt1_missed[i] << ", " << static_cast<double>(n_reco_pt1_missed[i]) / n_reco_pt1[i] << std::endl;
        std::cout << "Reco jets pt2 missed (tot, frac): " << n_reco_pt2_missed[i] << ", " << static_cast<double>(n_reco_pt2_missed[i]) / n_reco_pt2[i] << std::endl;
        
        nn_truth_jets_aboveThres += n_truth_jets_aboveThres[i];
        nn_truth_jets += n_truth_jets[i];
        nn_truth_jets_matched_aboveThres += n_truth_jets_matched_aboveThres[i];
        nn_truth_jets_matched += n_truth_jets_matched[i];
        nn_truth_jets_missed_aboveThres += n_truth_jets_missed_aboveThres[i];
        nn_truth_jets_missed += n_truth_jets_missed[i];
        nn_reco_pt1 += n_reco_pt1[i];
        nn_reco_pt2 += n_reco_pt2[i];
        nn_reco_pt1_matched += n_reco_pt1_matched[i];
        nn_reco_pt1_missed += n_reco_pt1_missed[i];
        nn_reco_pt2_matched += n_reco_pt2_matched[i];
        nn_reco_pt2_missed += n_reco_pt2_missed[i];
        nn_accepted += n_accepted[i];
        nn_total += n_total[i];
    }

    std::cout << "Overall summary:" << std::endl;
    std::cout << "Events (tot, acc, frac): " << nn_total << ", " << nn_accepted << ", " << static_cast<double>(nn_accepted) / nn_total << std::endl;
    std::cout << "Truth jets (tot, matched, frac): " << nn_truth_jets << ", " << nn_truth_jets_matched << ", " << static_cast<double>(nn_truth_jets_matched) / nn_truth_jets << std::endl;
    std::cout << "Truth jets missed (tot, frac): " << nn_truth_jets_missed << ", " << static_cast<double>(nn_truth_jets_missed) / nn_truth_jets << std::endl;
    std::cout << "Truth jets above " << RECO_PT_MIN << " GeV (tot, matched, frac): " << nn_truth_jets_aboveThres << ", " << nn_truth_jets_matched_aboveThres << ", " << static_cast<double>(nn_truth_jets_matched_aboveThres) / nn_truth_jets_aboveThres << std::endl;
    std::cout << "Truth jets above " << RECO_PT_MIN << " GeV missed (tot, frac): " << nn_truth_jets_missed_aboveThres << ", " << static_cast<double>(nn_truth_jets_missed_aboveThres) / nn_truth_jets_aboveThres << std::endl;
    std::cout << "Reco jets pt1 (tot, matched, frac): " << nn_reco_pt1 << ", " << nn_reco_pt1_matched << ", " << static_cast<double>(nn_reco_pt1_matched) / nn_reco_pt1 << std::endl;
    std::cout << "Reco jets pt2 (tot, matched, frac): " << nn_reco_pt2 << ", " << nn_reco_pt2_matched << ", " << static_cast<double>(nn_reco_pt2_matched) / nn_reco_pt2 << std::endl;
    std::cout << "Reco jets pt1 missed (tot, frac): " << nn_reco_pt1_missed << ", " << static_cast<double>(nn_reco_pt1_missed) / nn_reco_pt1 << std::endl;
    std::cout << "Reco jets pt2 missed (tot, frac): " << nn_reco_pt2_missed << ", " << static_cast<double>(nn_reco_pt2_missed) / nn_reco_pt2 << std::endl;
    std::cout << "Writing output file: " << merged_file << std::endl;
    fout -> cd();
    tout -> Write();
    fout -> Close();
    std::cout << "Done." << std::endl;


    return 0;


}

int process_data(
    const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root",
    const std::string & outdir = "rootfiles"
)
{
    std::cout << "Starting to clean data..." << std::endl;

    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    auto basename = cppBash::basename( infile , true );
    std::cout << "Input file: " << infile << std::endl;
    std::cout << "Output directory: " << outdir << std::endl;
    std::cout << "Base name: " << basename << std::endl;
    std::string outfile = Form("%s/%s_pTmin_%dGeV.root", outdir.c_str(), basename.c_str() , (int)RECO_PT_MIN );
    std::cout << "Output file: " << outfile << std::endl;
    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");

    double weight = 1.0;
    int pt_sample = -1;
    int cent;
    float zvrtx = -999;
    float sumeT_all = 0, sumeT_omit2 = 0;

    std::vector< float > r_pt {};
    std::vector< float > r_eta {};
    std::vector< float > r_phi {};
    std::vector< float > r_e {};
    std::vector< float > r_pt_un {};
    std::vector< float > r_e_un {};
    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "pt_sample", &pt_sample, "pt_sample/I" );
    tout -> Branch( "cent", &cent, "cent/I" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "sumeT_all", &sumeT_all, "sumeT_all/F" );
    tout -> Branch( "sumeT_omit2", &sumeT_omit2, "sumeT_omit2/F" );    
    tout -> Branch( "r_pt", &r_pt );
    tout -> Branch( "r_eta", &r_eta );
    tout -> Branch( "r_phi", &r_phi );
    tout -> Branch( "r_e", &r_e );
    tout -> Branch( "r_pt_un", &r_pt_un );
    tout -> Branch( "r_e_un", &r_e_un );

    int n_accepted = 0, n_total = 0;
    
    auto fin = TFile::Open( infile.c_str(), "READ" );
    auto t = (TTree*)fin->Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree in file: " << infile << std::endl; return -1; }
    t -> SetBranchStatus("*", false); // disable all branches    
    std::cout << "Processing file: " << infile << std::endl;
    std::cout << "Entries: " << nentries << std::endl;
    std::cout << "Weight: " << weight << std::endl;


    t -> SetBranchStatus("zvrtx", true);
    t -> SetBranchStatus("cent", true);
    t -> SetBranchStatus("sum_eT_all", true);

    t -> SetBranchAddress("zvrtx", &zvrtx);
    t -> SetBranchAddress("cent", &cent);
    t -> SetBranchAddress("sum_eT_all", &sumeT_all);

    std::vector< float > * rj_e = 0;
    std::vector< float > * rj_pt = 0;
    std::vector< float > * rj_eta = 0;
    std::vector< float > * rj_phi = 0;
    std::vector< float > * rj_unsub_pt = 0;
    std::vector< float > * rj_unsub_e = 0;
    t -> SetBranchStatus("jet_pT", true);
    t -> SetBranchStatus("jet_unsub_pT", true);
    t -> SetBranchStatus("jet_unsub_E", true);
    t -> SetBranchStatus("jet_E", true);
    t -> SetBranchStatus("jet_phi", true);
    t -> SetBranchStatus("jet_eta", true);
    t -> SetBranchAddress("jet_E", &rj_e);
    t -> SetBranchAddress("jet_pT", &rj_pt);
    t -> SetBranchAddress("jet_eta", &rj_eta);
    t -> SetBranchAddress("jet_phi", &rj_phi);
    t -> SetBranchAddress("jet_unsub_pT", &rj_unsub_pt);
    t -> SetBranchAddress("jet_unsub_E", &rj_unsub_e);

    std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;
    // loop over entries and fill tout
    n_accepted = 0;
    n_total = nentries;
    int n_reco_pt1 = 0;
    int n_reco_pt2 = 0;        

    for ( int entry = 0; entry < nentries; ++entry )
    {
        if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
        t -> GetEntry( entry );

        // clear vectors
        r_pt.clear();
        r_eta.clear();
        r_phi.clear();
        r_e.clear();
        r_pt_un.clear();
        r_e_un.clear();
 
        std::vector< std::pair< int, float > > accepted_rj {};
        for ( size_t irj = 0; irj < rj_pt->size(); ++irj ) 
        {
            if ( rj_pt->at(irj) < RECO_PT_MIN ) { continue; }
            if ( rj_e->at(irj) <= 0 ) { continue; }
            if ( !AnaUtils::accept_jet_eta( rj_eta->at(irj) , zvrtx , 0.3 ) ) { continue; }
            accepted_rj.emplace_back( irj, rj_pt->at(irj) );
        }
        if ( accepted_rj.size() == 0 ) { continue; } // skip events with no accepted reco jets
        
        n_accepted++;

        std::sort( accepted_rj.begin(), accepted_rj.end(), 
            []( const std::pair< int, float > & a, const std::pair< int, float > & b ) { return a.second > b.second; } 
        );

        // easy peasy
        sumeT_omit2 = sumeT_all;
        sumeT_omit2 -= rj_e->at( accepted_rj[0].first ) / cosh( rj_eta->at( accepted_rj[0].first ) );
        if ( accepted_rj.size() > 1 ) { sumeT_omit2 -= rj_e->at( accepted_rj[1].first ) / cosh( rj_eta->at( accepted_rj[1].first ) ); }
       
        int iter_rj = 0;
        for ( const auto & rj_info : accepted_rj )
        {                
            size_t irj = rj_info.first;

            if (iter_rj == 0 ) { n_reco_pt1++; }
            else if ( iter_rj == 1 ) { n_reco_pt2++; } 

            r_pt.push_back( rj_pt ->at(irj) );
            r_eta.push_back( rj_eta ->at(irj) );
            r_phi.push_back( rj_phi ->at(irj) );
            r_e.push_back( rj_e ->at(irj) );
            r_pt_un.push_back( rj_unsub_pt ->at(irj) );
            r_e_un.push_back( rj_unsub_e ->at(irj) );
            iter_rj++;
        }

        tout -> Fill();

    }

    std::cout << "Finished processing file: " << infile << std::endl;
    fin -> Close();
    std::cout << "Number of accepted events: " << n_accepted << " / " << n_total << std::endl;
    std::cout << "Number of reco jets with pT > " << RECO_PT_MIN << " GeV: " << n_reco_pt1 << " (leading), " << n_reco_pt2 << " (subleading)" << std::endl; 

    std::cout << "Finished processing all files. Writing output..." << std::endl;

    fout -> cd();
    tout -> Write();
    fout -> Close();
    std::cout << "Done." << std::endl;

    return 0;


}

int process_weights(
    const std::string & datfile = "/sphenix/user/tmengel/PPG14/macros/closure_v1/test/rootfiles/dr_04_grl_v4_pTmin_8GeV.root",
    const std::string & simfile = "/sphenix/user/tmengel/PPG14/macros/closure_v1/test/rootfiles/run31_scaled_march24_flow0_matched_pTmin_8GeV.root",
    const std::string & output = "rootfiles/weightfile.root",
    const std::string & SUMET_BRANCH = "sumeT_all"
)
{
    std::cout << "Weighting sumeT from data file: " << datfile << " and simulation file: " << simfile << " using branch: " << SUMET_BRANCH << " and output: " << output << std::endl;
    
    double weight = 1.0;
    int cent;
    float sumeT_var = 0;
    std::vector< float > * r_pt = nullptr;
    
    auto fin = TFile::Open( simfile.c_str(), "READ" );
    if ( !fin || fin->IsZombie() ) { std::cerr << "Error opening simulation file: " << simfile << std::endl; return 1; }
    auto t = static_cast<TTree*>( fin->Get( "T" ) );
    if ( !t ) { std::cerr << "Error getting TTree from simulation file: " << simfile << std::endl; return 1; }
    auto nentries = t -> GetEntries();
    if ( nentries <= 0 ) { std::cerr << "No entries in simulation file: " << simfile << std::endl; return 1; }
    t -> SetBranchStatus( "*", false );

    // turn on needed branched
    t -> SetBranchStatus( "weight", true );
    t -> SetBranchAddress( "weight", &weight );
    t -> SetBranchStatus( "cent", true );
    t -> SetBranchAddress( "cent", &cent );
    t -> SetBranchStatus( SUMET_BRANCH.c_str(), true );
    t -> SetBranchAddress( SUMET_BRANCH.c_str(), &sumeT_var );
    t -> SetBranchStatus( "r_pt", true );
    t -> SetBranchAddress( "r_pt", &r_pt );

    auto get_centbin = [&]( double cent ) -> int {
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            if ( cent >= CENT_BINS[i] && cent < CENT_BINS[i+1] )
            {
                return i;
            }
        }
        return -1;
    };
    auto get_ptbin = [&]( double pt ) -> int {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( pt >= PT_BINS[j] && pt < PT_BINS[j+1] )
            {
                return j;
            }
        }
        return -1;
    };
   
    std::cout << "Simulation file: " << simfile << " has " << nentries << " entries." << std::endl;
    
    
    TH1D * h1_sumeT_all_sim     = new TH1D( "h1_sumeT_all_sim", "sumeT simulation", NSUMET_BINS, SUMET_MIN, SUMET_MAX );
    TH1D * h1_cent_all_sim      = new TH1D( "h1_cent_all_sim", "centrality", NCENT_BINS, CENT_BINS );
    TH1D * h1_lead_pt_all_sim   = new TH1D( "h1_lead_pt_all_sim", "leading pT", NPT_BINS, PT_BINS );
    
    TH1D * h1_sumeT_all_dat     = new TH1D( "h1_sumeT_all_dat", "sumeT data", NSUMET_BINS, SUMET_MIN, SUMET_MAX );
    TH1D * h1_cent_all_dat      = new TH1D( "h1_cent_all_dat", "centrality", NCENT_BINS, CENT_BINS );
    TH1D * h1_lead_pt_all_dat   = new TH1D( "h1_lead_pt_all_dat", "leading pT", NPT_BINS, PT_BINS );

    TH1D * h1_sumeT_sim[NCENT_BINS][NPT_BINS];
    TH1D * h1_sumeT_pt1_sim[NPT_BINS];
    TH1D * h1_lead_pt_sim[NPT_BINS];

    TH1D * h1_sumeT_dat[NCENT_BINS][NPT_BINS];
    TH1D * h1_sumeT_pt1_dat[NPT_BINS];
    TH1D * h1_lead_pt_dat[NPT_BINS];
    
    for ( int ip = 0; ip < NPT_BINS; ++ip ) {
        h1_lead_pt_sim[ip] = new TH1D( Form( "h1_lead_pt_sim_p%d", ip ), "leading pT", NPT_BINS, PT_BINS );
        h1_sumeT_pt1_sim[ip] = new TH1D( Form( "h1_sumeT_pt1_sim_p%d", ip ), "sumeT simulation", NSUMET_BINS, SUMET_MIN, SUMET_MAX );
        h1_lead_pt_dat[ip] = new TH1D( Form( "h1_lead_pt_dat_p%d", ip ), "leading pT", NPT_BINS, PT_BINS );
        h1_sumeT_pt1_dat[ip] = new TH1D( Form( "h1_sumeT_pt1_dat_p%d", ip ), "sumeT data", NSUMET_BINS, SUMET_MIN, SUMET_MAX );
        for ( int ic = 0; ic < NCENT_BINS; ++ic ) {
            h1_sumeT_sim[ic][ip] = new TH1D( Form( "h1_sumeT_sim_c%d_p%d", ic, ip ), "sumeT simulation", NSUMET_BINS, SUMET_MIN, SUMET_MAX  );
            h1_sumeT_dat[ic][ip] = new TH1D( Form( "h1_sumeT_dat_c%d_p%d", ic, ip ), "sumeT data", NSUMET_BINS, SUMET_MIN, SUMET_MAX  );
        }
    }

    for ( int ie = 0; ie < nentries; ++ie ) {
       
        t -> GetEntry( ie );
        if (ie % (nentries/10) == 0) std::cout << "Processing entry " << ie << " / " << nentries << std::endl;
       
        float lead_pt = -1;
        for ( size_t i = 0; i < r_pt->size(); ++i ){
            if ( r_pt->at(i) > lead_pt ) lead_pt = r_pt->at(i);
        }

        int cent_bin = get_centbin( cent );
        int pt_bin = get_ptbin( lead_pt );
        if ( cent_bin < 0 || cent_bin >= NCENT_BINS ) continue;
        if ( pt_bin < 0   || pt_bin >= NPT_BINS ) continue;
    
        h1_sumeT_all_sim -> Fill( sumeT_var, weight );
        h1_cent_all_sim -> Fill( cent, weight );
        h1_lead_pt_all_sim -> Fill( lead_pt, weight );
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( lead_pt >= PT_BINS[j] )
            {
                h1_sumeT_pt1_sim[j] -> Fill( sumeT_var, weight );
                h1_sumeT_sim[cent_bin][pt_bin] -> Fill( sumeT_var, weight );
                h1_lead_pt_sim[pt_bin] -> Fill( lead_pt, weight ); // cross check
            }
        }
        
    }

    std::cout << "Filled sumeT histogram for simulation file: " << simfile << std::endl;

    auto fin_dat = TFile::Open( datfile.c_str(), "READ" );
    if ( !fin_dat || fin_dat->IsZombie() ) { std::cerr << "Error opening data file: " << datfile << std::endl; return 1; }
    auto t_dat = static_cast<TTree*>( fin_dat->Get( "T" ) );
    if ( !t_dat ) { std::cerr << "Error getting TTree from data file: " << datfile << std::endl; return 1; }
    int nentries_dat = t_dat -> GetEntries();
    if ( nentries_dat <= 0 ) { std::cerr << "No entries in data file: " << datfile << std::endl; return 1; }
    t_dat -> SetBranchStatus( "*", false );
   
    t_dat -> SetBranchStatus( "weight", true );
    t_dat -> SetBranchAddress( "weight", &weight );
    t_dat -> SetBranchStatus( "cent", true );
    t_dat -> SetBranchAddress( "cent", &cent );
    t_dat -> SetBranchStatus( SUMET_BRANCH.c_str(), true );
    t_dat -> SetBranchAddress( SUMET_BRANCH.c_str(), &sumeT_var );
    t_dat -> SetBranchStatus( "r_pt", true );
    t_dat -> SetBranchAddress( "r_pt", &r_pt );

    std::cout << "Filling sumeT histogram for data file: " << datfile << std::endl;
    for ( int ie = 0; ie < nentries_dat; ++ie ) {
        t_dat -> GetEntry( ie );
        if (ie % (nentries_dat/10) == 0) std::cout << "Processing entry " << ie << " / " << nentries_dat << std::endl;

        weight = 1.0; // just make sure 
        
        float lead_pt = -1;
        for ( size_t i = 0; i < r_pt->size(); ++i ){
            if ( r_pt->at(i) > lead_pt ) lead_pt = r_pt->at(i);
        }

        int cent_bin = get_centbin( cent );
        int pt_bin = get_ptbin( lead_pt );
        if ( cent_bin < 0 || cent_bin >= NCENT_BINS ) continue;
        if ( pt_bin < 0   || pt_bin >= NPT_BINS ) continue;

        h1_sumeT_all_dat -> Fill( sumeT_var, weight );
        h1_cent_all_dat -> Fill( cent, weight );
        h1_lead_pt_all_dat -> Fill( lead_pt, weight );
        for ( int ipt1 = 0; ipt1 < NPT_BINS; ++ipt1 )
        {
            if ( lead_pt >= PT_BINS[ipt1] )
            {
                h1_sumeT_dat[cent_bin][ipt1] -> Fill( sumeT_var, weight );
                h1_lead_pt_dat[ipt1] -> Fill( lead_pt, weight );
                h1_sumeT_pt1_dat[ipt1] -> Fill( sumeT_var, weight );
            }
        }

    }

    auto fout = new TFile( output.c_str(), "RECREATE" );
    // write all the files
    fout -> cd();
    h1_sumeT_all_sim -> Write();
    h1_sumeT_all_dat -> Write();
    h1_cent_all_sim -> Write();
    h1_cent_all_dat -> Write();
    h1_lead_pt_all_sim -> Write();
    h1_lead_pt_all_dat -> Write();
    for ( int ip = 0; ip < NPT_BINS; ++ip )
    {
        h1_lead_pt_sim[ip] -> Write();
        h1_lead_pt_dat[ip] -> Write();
        h1_sumeT_pt1_sim[ip] -> Write();
        h1_sumeT_pt1_dat[ip] -> Write();
    }
    for ( int ic = 0; ic < NCENT_BINS; ++ic )
    {
        for ( int ip = 0; ip < NPT_BINS; ++ip )
        {
            h1_sumeT_sim[ic][ip] -> Write();
            h1_sumeT_dat[ic][ip] -> Write();
        }
    }
    fout -> Close();

    std::cout << "Finished processing data file: " << datfile << std::endl;
    std::cout << "Output written to file: " << output << std::endl;

    fin -> Close();
    fin_dat -> Close();

    return 0;
}

static std::string get_histname( const std::string & histbase, const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
{
    std::string centstr = Form("cent_%d-%d", (int)icent, (int)fcent);
    std::string ptstr = Form("pt_%dMeV", (int)pt_min);
    if ( pt_max > 0 )    
    {
        ptstr  = Form("pt_%d-%dMeV", (int)pt_min, (int)pt_max);
    }
    return Form("%s_%s_%s", histbase.c_str(), centstr.c_str(), ptstr.c_str() );
}
int process_dphi(
    const std::string & input = "/sphenix/user/tmengel/PPG14/macros/closure_v1/test/rootfiles/run31_scaled_march24_flow0_matched_pTmin_8GeV.root",
    const std::string & wfile = "rootfiles/weightfile.root",
    const std::string & output = "rootfiles/dphi_output.root",
    const std::string & SUMET_BRANCH = "sumeT_all")
{
    
    auto fin = TFile::Open( input.c_str(), "READ" );
    std::cout << "Opened file: " << input << std::endl;
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << input << std::endl; return -1; }
    auto t = (TTree*)fin -> Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << input << std::endl; fin -> Close(); return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; fin -> Close(); return -1; }
    t -> SetBranchStatus("*", false); // disable all branches
    for ( int i = 0; i <= NSUMET_BINS; ++i ) {
        SUMET_BINS[i] = SUMET_MIN + i * (SUMET_MAX - SUMET_MIN) / NSUMET_BINS;
    }
        
    double weight = 1.0;
    int pt_sample = -1;
    int cent = -1;
    float zvrtx = -999;
    float psi2 = -999;
    float sumeT = 0;
    std::vector< float > * t_pt = 0;
    std::vector< float > * t_eta = 0;
    std::vector< float > * t_phi = 0;
    std::vector< float > * t_rdr = 0;
    std::vector< int >   * t_rid = 0;
    std::vector< float > * r_pt = 0;
    std::vector< float > * r_eta = 0;
    std::vector< float > * r_phi = 0;
    std::vector< float > * r_e = 0;
    std::vector< float > * r_pt_un = 0;
    std::vector< float > * r_e_un = 0;
    std::vector< float > * r_tdr = 0;
    std::vector< int >   * r_tid = 0;
    {
        t -> SetBranchStatus("weight", true);
        t -> SetBranchAddress("weight", &weight);
        t -> SetBranchStatus("cent", true);
        t -> SetBranchAddress("cent", &cent);
        t -> SetBranchStatus("zvrtx", true);
        t -> SetBranchAddress("zvrtx", &zvrtx);
        t -> SetBranchStatus(SUMET_BRANCH.c_str(), true);
        t -> SetBranchAddress(SUMET_BRANCH.c_str(), &sumeT);
        t -> SetBranchStatus("pt_sample", true);
        t -> SetBranchAddress("pt_sample", &pt_sample);
        t -> SetBranchStatus("psi2", true);
        t -> SetBranchAddress("psi2", &psi2);
        t -> SetBranchStatus("t_pt", true);
        t -> SetBranchAddress("t_pt", &t_pt);
        t -> SetBranchStatus("t_eta", true);
        t -> SetBranchAddress("t_eta", &t_eta);
        t -> SetBranchStatus("t_phi", true);
        t -> SetBranchAddress("t_phi", &t_phi);
        t -> SetBranchStatus("t_rdr", true);
        t -> SetBranchAddress("t_rdr", &t_rdr);
        t -> SetBranchStatus("t_rid", true);
        t -> SetBranchAddress("t_rid", &t_rid);      
        t -> SetBranchStatus("r_tdr", true);
        t -> SetBranchAddress("r_tdr", &r_tdr);
        t -> SetBranchStatus("r_tid", true);
        t -> SetBranchAddress("r_tid", &r_tid);      
        t -> SetBranchStatus("r_pt", true);
        t -> SetBranchAddress("r_pt", &r_pt);
        t -> SetBranchStatus("r_eta", true);
        t -> SetBranchAddress("r_eta", &r_eta);
        t -> SetBranchStatus("r_phi", true);
        t -> SetBranchAddress("r_phi", &r_phi);
        t -> SetBranchStatus("r_e", true);
        t -> SetBranchAddress("r_e", &r_e);
        t -> SetBranchStatus("r_pt_un", true);
        t -> SetBranchAddress("r_pt_un", &r_pt_un);
        t -> SetBranchStatus("r_e_un", true);
        t -> SetBranchAddress("r_e_un", &r_e_un);
    }

    TH1D * h1_weights[ NCENT_BINS ][ NPT_BINS ];
    // load weight file and get weights
    {
        auto wfin = TFile::Open( wfile.c_str(), "READ" );
        if ( !wfin || wfin->IsZombie() ) { std::cerr << "Error: Could not open weight file " << wfile << std::endl; return -1; }

        auto h1_sumeT_all_sim = dynamic_cast<TH1D*>( wfin->Get("h1_sumeT_all_sim") );
        if (!h1_sumeT_all_sim) { std::cerr << "Error: Could not get histogram h1_sumeT_all_sim from file " << wfile << std::endl; return -1; }
        h1_sumeT_all_sim -> SetDirectory(0);

        // for ( int ic = 0; ic < NCENT_BINS; ++ic )
        // {

            for ( int ip = 0; ip < NPT_BINS; ++ip )
            {
               
                auto h1_w_sim = dynamic_cast<TH1D*>( wfin->Get( Form("h1_sumeT_pt1_sim_p%d", ip) ) );    
                if ( !h1_w_sim) { std::cerr << "Error: Could not get histogram h1_sumeT_sim_c" << ic << "_p" << ip << " from file " << wfile << std::endl; return -1; }
                h1_w_sim -> SetDirectory(0);
                for ( int ic = 0; ic < NCENT_BINS; ++ic )
                {
                    h1_weights[ic][ip] = dynamic_cast<TH1D*>( wfin->Get( Form("h1_sumeT_dat_c%d_p%d", ic, ip) ) );
                    if ( !h1_weights[ic][ip]) { std::cerr << "Error: Could not get histogram h1_sumeT_dat_c" << ic << "_pt" << ip << " from file " << wfile << std::endl; return -1; }
                    h1_weights[ic][ip] -> SetDirectory(0);
                    h1_weights[ic][ip] -> SetName( Form("h1_sumeT_weight_c%d_p%d", ic, ip) );
                    h1_weights[ic][ip] -> Divide( h1_w_sim );
                }
                
                
            }
            
            // }

        std::cout << "Successfully loaded weight histograms from file " << wfile << std::endl;
        wfin->Close();
    }


    TH2D * h2_cent_sumeT[ NCENT_BINS ][ NPT_BINS ];
    TH1D * h1_cent[ NCENT_BINS ][ NPT_BINS ];
    TH1D * h1_sumeT[ NCENT_BINS ][ NPT_BINS ];
    TH1D * h1_dphi[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; 
    TH1D * h1_dphi_deta[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; 
    TH1D * h1_dphi_excl[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; 
    TH1D * h1_pt1[ NCENT_BINS  ][ NPT_BINS + 1][ 3 ];
    TH1D * h1_pt2[ NCENT_BINS ][ NPT_BINS + 1][ 3 ];
    TH1D * h1_pt[ NCENT_BINS ][ NPT_BINS + 1  ][ 3 ];


    std::vector< std::string > dphi_suffixes = {"all", "matched", "unmatched"};
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            auto name = get_histname( "h2_cent_sumeT", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
            h2_cent_sumeT[i][j] = new TH2D( name.c_str(), name.c_str(), NCENT_BINS, CENT_BINS, NSUMET_BINS, SUMET_BINS );
            name = get_histname( "h1_cent", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
            h1_cent[i][j] = new TH1D( name.c_str(), name.c_str(), NCENT_BINS, CENT_BINS );
            name = get_histname( "h1_sumeT", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
            h1_sumeT[i][j] = new TH1D( name.c_str(), name.c_str(), NSUMET_BINS, SUMET_BINS );

            for ( int l = 0; l < NPT_BINS; ++l )
            {

                for ( int k = 0; k < 3; ++k )
                {
                    name = get_histname( Form("h1_dphi_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_dphi[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);   
                    name = get_histname( Form("h1_dphi_deta_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_dphi_deta[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);   
                    name = get_histname( Form("h1_dphi_excl_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_dphi_excl[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
                }
            } // end of l loop

            for ( int k = 0; k < 3; ++k )
            {
                name = get_histname( Form("h1_pt1_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                h1_pt1[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                name = get_histname( Form("h1_pt2_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                h1_pt2[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                name = get_histname( Form("h1_pt_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                h1_pt[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
            }

        } // end of pt1 bin loop
        for (int k = 0; k < 3; ++k )
        {
            h1_pt1[i][NPT_BINS][k] = new TH1D( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), 100, 0, 100 );
            h1_pt2[i][NPT_BINS][k] = new TH1D( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), 100, 0, 100 );
            h1_pt[i][NPT_BINS][k] = new TH1D( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), 100, 0, 100 );
        }
    }

    std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;
    std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;

    // loop over entries
    int n_all[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ];
    int n_matched[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ];
    int n_unmatched[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ];
    memset( n_all, 0, sizeof(n_all) );
    memset( n_matched, 0, sizeof(n_matched) );
    memset( n_unmatched, 0, sizeof(n_unmatched) );

    for ( int entry = 0; entry < nentries; ++entry )
    {
        if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
        t -> GetEntry( entry );

        int cent_bin = -1;
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            if ( cent >= CENT_BINS[i] && cent < CENT_BINS[i+1] )
            {
                cent_bin = i;
                break;
            }
        }
        if ( cent_bin < 0 || cent_bin >= NCENT_BINS ) continue;

        // for ( int icent = 0; icent < NCENT_BINS; ++icent )
        // {
            // cent_bin = icent;

            float pt1 = -1, pt2 = -1;
            int pt1_id = -1, pt2_id = -1;
            for ( size_t i = 0; i < r_pt -> size(); ++i )
            {
                if ( r_pt -> at(i) > pt1 )
                {
                    pt2 = pt1;
                    pt2_id = pt1_id;
                    pt1 = r_pt -> at(i);
                    pt1_id = i;
                }
                else if ( r_pt -> at(i) > pt2 )
                {
                    pt2 = r_pt -> at(i);
                    pt2_id = i;
                }
            }
            int pt_bin = -1;
            for ( int j = 0; j < NPT_BINS; ++j )
            {
                if ( pt1 >= PT_BINS[j] && pt1 < PT_BINS[j+1] )
                {
                    pt_bin = j;
                    break;
                }
            }
            if ( pt_bin < 0 || pt_bin >= NPT_BINS ) continue;

            double weight_val = weight;
            double weight_sumet = 1.0;
            if ( h1_weights[cent_bin][pt_bin] )
            {
                int weight_bin = h1_weights[cent_bin][pt_bin] -> FindBin( sumeT );
                weight_sumet = h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
                weight_val *= weight_sumet;
            }
            if ( weight_val <= 0 ) continue;

            h2_cent_sumeT[cent_bin][pt_bin] -> Fill( cent, sumeT, weight_val );
            h1_cent[cent_bin][pt_bin] -> Fill( cent, weight_val );
            h1_sumeT[cent_bin][pt_bin] -> Fill( sumeT, weight_val );

            std::vector< bool > is_matched_vec( r_pt -> size(), false );
            for ( size_t i = 0; i < t_pt -> size(); ++i )
            {
                if( t_pt -> at(i) < 5 ) continue; // only consider matched tracks with pt > 20 GeV to avoid spurious matches
                float teta = t_eta -> at(i);
                float tphi = t_phi -> at(i);
                int matched_rid = -1;
                float min_dr = DR_CUT;
                for ( size_t j = 0; j < r_pt -> size(); ++j )
                {
                    double dr = AnaUtils::calc_dr( r_eta -> at(j), r_phi -> at(j), teta, tphi );
                    if ( dr < min_dr )
                    {
                        min_dr = dr;
                        matched_rid = j;
                    }
                }
                if ( matched_rid >= 0 )
                {
                    is_matched_vec[matched_rid] = true;
                }
            }

           
            
            for ( size_t i = 0; i < r_pt -> size(); ++i )
            {
                bool is_matched = false; // is_matched_vec[i];
                for ( size_t j = 0; j < t_rid -> size(); ++j )
                {
                    if ( t_pt -> at(j) < 5 ) continue; // only consider matched tracks with pt > 20 GeV to avoid spurious matches
                    float teta = t_eta -> at(j);
                    float tphi = t_phi -> at(j);
                    if ( AnaUtils::calc_dr( r_eta -> at(i), r_phi -> at(i), teta, tphi ) < 0.3 ) is_matched = true;
                }

                int pt2_bin = -1;
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    if ( r_pt -> at(i) >= PT_BINS[j] && r_pt -> at(i) < PT_BINS[j+1] ) pt2_bin = j;
                }
                if ( pt2_bin < 0 || pt2_bin >= NPT_BINS ) continue;
                
                std::vector< int > indices_to_fill {0}; // all
                if ( is_matched ) indices_to_fill.push_back(1); // matched
                else indices_to_fill.push_back(2); // unmatched

                float dphi = AnaUtils::dphi_wrap( r_phi -> at(pt1_id), r_phi -> at(i) );
                float deta = AnaUtils::deta_abs( r_eta -> at(pt1_id), r_eta -> at(i) );
                
                n_all[cent_bin][pt_bin][pt2_bin]++;
                if ( is_matched ) n_matched[cent_bin][pt_bin][pt2_bin]++;
                else n_unmatched[cent_bin][pt_bin][pt2_bin]++;
                for ( auto idx : indices_to_fill )
                {      
                    h1_pt[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );

                    if ( i == (size_t)pt1_id ) h1_pt1[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );
                    if ( i == (size_t)pt1_id ) continue; // skip filling dphi for leading jet

                    if ( i == (size_t)pt2_id ) h1_pt2[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );
                    if ( i == (size_t)pt2_id ) h1_dphi_excl[cent_bin][pt_bin][pt2_bin][idx] -> Fill( dphi, weight_val );
                
                    h1_dphi[cent_bin][pt_bin][pt2_bin][idx] -> Fill( dphi, weight_val );
                    if ( deta >= DETA_CUT ) h1_dphi_deta[cent_bin][pt_bin][pt2_bin][idx] -> Fill( dphi, weight_val );
            
                } // end incides_to_fill loop
            } // end loop over jets
        // } // end of cent
    } // end loop over entries

    std::cout << "Finished processing entries." << std::endl;
    auto fout = TFile::Open( output.c_str(), "RECREATE" );
  
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            h2_cent_sumeT[i][j] -> Write();
            h1_cent[i][j] -> Write();
            h1_sumeT[i][j] -> Write();
            for ( int l = 0; l < NPT_BINS; ++l )
            {
                for ( int k = 0; k < 3; ++k )
                {
                    h1_dphi[i][j][l][k] -> Write();
                    h1_dphi_deta[i][j][l][k] -> Write();
                    h1_dphi_excl[i][j][l][k] -> Write();
                }
            }
            for ( int k = 0; k < 3; ++k )
            {
                h1_pt1[i][j][k] -> Write();
                h1_pt2[i][j][k] -> Write();
                h1_pt[i][j][k] -> Write();
            }
        }//pt1 bin
        for ( int k = 0; k < 3; ++k )
        {
            h1_pt1[i][NPT_BINS][k] -> Write();
            h1_pt2[i][NPT_BINS][k] -> Write();
            h1_pt[i][NPT_BINS][k] -> Write();
        }
    }

    // write weights too 
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( h1_weights[i][j] )
            {
                h1_weights[i][j] -> Write( Form("h_weight_cent_%d-%d_pt_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            }
        }
    }
    fout -> Close();
    std::cout << "Finished writing output file: " << output << std::endl;
    fin -> Close();
    std::cout << "Finished calculating dphi for file: " << input << std::endl;
    return 0;
}

int process(const int index = 3)
{
    if ( index == 0 ) 
    {
        process_sim();
        process_data();
    }
    if ( index == 1 ) process_data();
    if ( index == 2 ) process_weights();
    if ( index == 3 ) 
    {
        // process_sim();
        process_weights();
        process_dphi();
    }

    return 0;
}

#endif // __MAKE_WEIGHTS_C__