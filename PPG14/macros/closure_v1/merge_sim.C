#ifndef __MERGE_SIM_C__
#define __MERGE_SIM_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const std::vector< int > t_pt_hat = { 10, 20, 30};
const std::vector< double > t_weight = { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
const std::vector< double > t_pt_min =  { 10, 20, 30 };
const std::vector< double > t_pt_max =  { 20, 30, 60 };

int merge_sim(
    const double RECO_PT_MIN = 8.0, 
    const std::string OUTDIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles_test/",
    const int runNumber = 31,
    const std::string TYPE = "scaled_march24_flow0_matched",
    const std::string INDIR = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v3/"
)
{
    std::cout << "Starting to merge simulation files..." << std::endl;
    std::cout << "Reco jet pT min: " << RECO_PT_MIN << " GeV" << std::endl;
    std::cout << "Output directory: " << OUTDIR << std::endl;
    std::cout << "Run number: " << runNumber << std::endl;
    std::cout << "TYPE: " << TYPE << std::endl;
    std::cout << "Input directory: " << INDIR << std::endl;

    gSystem -> Exec( Form("mkdir -p %s", OUTDIR.c_str()) );

    const std::string merged_file = Form("%s/run%d_%s_pTmin%dGeV.root" , OUTDIR.c_str(), runNumber, TYPE.c_str(), (int)RECO_PT_MIN );    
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



    std::vector< int > n_truth_jets_above5gev( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets_matched_above5gev( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets_matched( t_pt_hat.size(), 0 );
    std::vector< int > n_truth_jets_missed_above5gev( t_pt_hat.size(), 0 );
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
        
        const std::string infile = Form("%s/full_run%d_jet%d_%s.root", INDIR.c_str(), runNumber, t_pt_hat[i], TYPE.c_str() );
        auto fin = TFile::Open( infile.c_str(), "READ" );
        auto t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree in file: " << infile << std::endl; return -1; }
        t -> SetBranchStatus("*", false); // disable all branches

        pt_sample = t_pt_hat[i];
        weight = t_weight[i] / static_cast<double>(nentries);
        // double ttweights = (3.0/7.0) * t_weight[i]/ 10000000.0 ;
        // double ww = 
        
        // 10 million in gen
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

        n_truth_jets_above5gev[i] = 0;
        n_truth_jets[i] = 0;
        n_truth_jets_matched_above5gev[i] = 0;
        n_truth_jets_matched[i] = 0;
        n_truth_jets_missed_above5gev[i] = 0;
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
            for ( size_t itj = 0; itj < tj_pt->size(); ++itj ) { accepted_tj.emplace_back( itj, tj_pt->at(itj) ); }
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

                if ( tj_pt->at(itj) > RECO_PT_MIN ) {  n_truth_jets_above5gev[i]++; }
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
                    if ( tj_pt->at(itj) > RECO_PT_MIN ) { n_truth_jets_matched_above5gev[i]++; }
                    n_truth_jets_matched[i]++;
                }
                else
                {
                    if ( tj_pt->at(itj) > RECO_PT_MIN ) { n_truth_jets_missed_above5gev[i]++; }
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
    int nn_truth_jets_above5gev = 0, nn_truth_jets = 0;
    int nn_truth_jets_matched_above5gev = 0, nn_truth_jets_matched = 0;
    int nn_truth_jets_missed_above5gev = 0, nn_truth_jets_missed = 0;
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
        std::cout << "Truth jets above " << RECO_PT_MIN << " GeV (tot, matched, frac): " << n_truth_jets_above5gev[i] << ", " << n_truth_jets_matched_above5gev[i] << ", " << static_cast<double>(n_truth_jets_matched_above5gev[i]) / n_truth_jets_above5gev[i] << std::endl;
        std::cout << "Truth jets above " << RECO_PT_MIN << " GeV missed (tot, frac): " << n_truth_jets_missed_above5gev[i] << ", " << static_cast<double>(n_truth_jets_missed_above5gev[i]) / n_truth_jets_above5gev[i] << std::endl;
        std::cout << "Reco jets pt1 (tot, matched, frac): " << n_reco_pt1[i] << ", " << n_reco_pt1_matched[i] << ", " << static_cast<double>(n_reco_pt1_matched[i]) / n_reco_pt1[i] << std::endl;
        std::cout << "Reco jets pt2 (tot, matched, frac): " << n_reco_pt2[i] << ", " << n_reco_pt2_matched[i] << ", " << static_cast<double>(n_reco_pt2_matched[i]) / n_reco_pt2[i] << std::endl;
        std::cout << "Reco jets pt1 missed (tot, frac): " << n_reco_pt1_missed[i] << ", " << static_cast<double>(n_reco_pt1_missed[i]) / n_reco_pt1[i] << std::endl;
        std::cout << "Reco jets pt2 missed (tot, frac): " << n_reco_pt2_missed[i] << ", " << static_cast<double>(n_reco_pt2_missed[i]) / n_reco_pt2[i] << std::endl;
        
        nn_truth_jets_above5gev += n_truth_jets_above5gev[i];
        nn_truth_jets += n_truth_jets[i];
        nn_truth_jets_matched_above5gev += n_truth_jets_matched_above5gev[i];
        nn_truth_jets_matched += n_truth_jets_matched[i];
        nn_truth_jets_missed_above5gev += n_truth_jets_missed_above5gev[i];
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
    std::cout << "Truth jets above " << RECO_PT_MIN << " GeV (tot, matched, frac): " << nn_truth_jets_above5gev << ", " << nn_truth_jets_matched_above5gev << ", " << static_cast<double>(nn_truth_jets_matched_above5gev) / nn_truth_jets_above5gev << std::endl;
    std::cout << "Truth jets above " << RECO_PT_MIN << " GeV missed (tot, frac): " << nn_truth_jets_missed_above5gev << ", " << static_cast<double>(nn_truth_jets_missed_above5gev) / nn_truth_jets_above5gev << std::endl;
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

#endif // __MAKE_WEIGHTS_C__