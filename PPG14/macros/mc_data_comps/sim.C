#ifndef __MAKE_WEIGHTS_C__
#define __MAKE_WEIGHTS_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 25.0;
// const double CENT_BINS[] = { 0, 10 };
const double CENT_BINS[] = { 0, 10 , 30, 50, 100 };

const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;
const bool OMIT_LEAD2_RECO = true;

int merge_sim(
    const std::string & type = "scaled_v2",
    const std::string & base =  "full_run31",
    const std::string & mc_outfile = "merged_scaled_v2.root",
    const std::string & outdir = "merged_scaled_v2_plots"
)
{

    const std::string & indir  = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles/";
    const std::vector< std::string > mc_infiles = {
        Form("%s/%s_jet10_%s.root", indir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet20_%s.root", indir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet30_%s.root", indir.c_str(), base.c_str(), type.c_str()),
    };
    // const std::vector< double > weights = { 3.997e+06 , 6.218e+04 , 2.502e+03 };
    const std::vector<double> weights { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };

    const std::vector< double > t_pt_min = { 10, 20, 30 };
    const std::vector< double > t_pt_max = { 20, 30, 200 };
    const std::vector< double > r_pt_min = { -1, -1, -1 };
    const std::vector< double > r_pt_max = { 200, 200, 200 };

    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    const std::vector< std::string > outfiles = {
        Form("%s/%s_jet10_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet20_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet30_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
    };

    std::cout << "Starting to merge simulation files..." << std::endl;
    for ( size_t i = 0; i < mc_infiles.size(); ++i )
    {
        const std::string & infile = mc_infiles[i];
        auto fin = TFile::Open( infile.c_str(), "READ" );
        auto t = (TTree*)fin->Get("T");
        if ( !t )
        {
            std::cerr << "Error: Could not find T in file: " << infile << std::endl;
            return -1;
        }

        int nentries = t -> GetEntries();
        if ( nentries < 1 )        {
            std::cerr << "Error: No entries in TTree in file: " << infile << std::endl;
            return -1;
        }
        t -> SetBranchStatus("*", false); // disable all branches
        
        
        double this_weight = weights[i] ;
        double this_t_pt_min = t_pt_min[i];
        double this_t_pt_max = t_pt_max[i];
        double this_r_pt_min = r_pt_min[i];
        double this_r_pt_max = r_pt_max[i];
        std::cout << "Processing file: " << infile << std::endl;
        std::cout << "Entries: " << nentries << std::endl;
        std::cout << "Weight: " << this_weight << std::endl;
        std::cout << "Truth jet pT range: [" << this_t_pt_min << ", " << this_t_pt_max << "]" << std::endl;
        std::cout << "Reco jet pT range: [" << this_r_pt_min << ", " << this_r_pt_max << "]" << std::endl;

        float zvrtx;
        float sumeT_cemc = 0, sumeT_hcalin, sumeT_hcalout = 0;
        int cent;
        std::vector< float > * tjet_e = 0;
        std::vector< float > * tjet_pT = 0;
        std::vector< float > * tjet_eta = 0;
        std::vector< float > * tjet_phi = 0;
        std::vector< float > * rjet_e = 0;
        std::vector< float > * rjet_pT = 0;
        std::vector< float > * rjet_eta = 0;
        std::vector< float > * rjet_phi = 0;
        std::vector< float > * rjet_unsub_pT = 0;
        std::vector< float > * rjet_unsub_E = 0;
        std::vector< float > * rjet_near_tjet_dR = 0;
        std::vector< float > * rjet_near_tjet_id = 0;
        {
            t -> SetBranchStatus("zvrtx", true);
            t -> SetBranchStatus("sumeT_cemc", true);
            t -> SetBranchStatus("sumeT_hcalin", true);
            t -> SetBranchStatus("sumeT_hcalout", true);
            t -> SetBranchStatus("cent", true);
            t -> SetBranchStatus("tj_e", true);
            t -> SetBranchStatus("tj_pt", true);
            t -> SetBranchStatus("tj_eta", true);
            t -> SetBranchStatus("tj_phi", true);
            t -> SetBranchStatus("rj_e", true);
            t -> SetBranchStatus("rj_pt", true);
            t -> SetBranchStatus("rj_eta", true);
            t -> SetBranchStatus("rj_phi", true);
            t -> SetBranchStatus("rj_unsub_pt", true);
            t -> SetBranchStatus("rj_unsub_e", true);
            t -> SetBranchStatus("rj_tj_dr", true);
            t -> SetBranchStatus("rj_tj_id", true);

            t -> SetBranchAddress("zvrtx", &zvrtx);
            t -> SetBranchAddress("sumeT_cemc", &sumeT_cemc);
            t -> SetBranchAddress("sumeT_hcalin", &sumeT_hcalin);
            t -> SetBranchAddress("sumeT_hcalout", &sumeT_hcalout);
            t -> SetBranchAddress("cent", &cent);
            t -> SetBranchAddress("tj_e", &tjet_e);
            t -> SetBranchAddress("tj_pt", &tjet_pT);
            t -> SetBranchAddress("tj_eta", &tjet_eta);
            t -> SetBranchAddress("tj_phi", &tjet_phi);
            t -> SetBranchAddress("rj_e", &rjet_e);
            t -> SetBranchAddress("rj_pt", &rjet_pT);
            t -> SetBranchAddress("rj_eta", &rjet_eta);
            t -> SetBranchAddress("rj_phi", &rjet_phi);
            t -> SetBranchAddress("rj_unsub_pt", &rjet_unsub_pT);
            t -> SetBranchAddress("rj_unsub_e", &rjet_unsub_E);
            t -> SetBranchAddress("rj_tj_dr", &rjet_near_tjet_dR);
            t -> SetBranchAddress("rj_tj_id", &rjet_near_tjet_id);

        } 
        std::cout << "Successfully set up branches for file: " << infile << " number of entries: " << nentries << std::endl;


        const std::string & outfile = outfiles[i];
        auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
        auto tout = new TTree("T","T");
        double weight = this_weight;
        int naccepted = 0;
        tout -> Branch( "weight", &weight, "weight/D" );
        tout -> Branch( "cent", &cent, "cent/I" );
        tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
        float sum_eT_all = 0;
        tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
        float sumeT = 0;
        tout -> Branch( "sumeT", &sumeT, "sumeT/F" );
        tout -> Branch( "jet_pT", &rjet_pT );
        tout -> Branch( "jet_unsub_pT", &rjet_unsub_pT );
        tout -> Branch( "jet_unsub_E", &rjet_unsub_E );
        tout -> Branch( "jet_E", &rjet_e );
        tout -> Branch( "jet_phi", &rjet_phi );
        tout -> Branch( "jet_eta", &rjet_eta );
        tout -> Branch( "jet_matched_tjet_dR", &rjet_near_tjet_dR );
        tout -> Branch( "jet_matched_tjet_id", &rjet_near_tjet_id );
        tout -> Branch( "tjet_pT", &tjet_pT );
        tout -> Branch( "tjet_eta", &tjet_eta );
        tout -> Branch( "tjet_phi", &tjet_phi );

        TH1D * h1_cent = new TH1D( "h_cent", "h_cent", NCENT_BINS, CENT_BINS );
        TH1D * h1_sumeT = new TH1D( "h_sumeT", "h_sumeT", 210, -100, 2000 );
        TH1D * h1_sumeT_mb = new TH1D( "h_sumeT_mb", "h_sumeT_mb", 210, -100, 2000 );
        std::cout << "Starting to loop over entries for file: " << infile << std::endl;
        for ( int j = 0; j < nentries; ++j )
        {
            if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
            t -> GetEntry(j);
            int cent_bin = h1_cent -> FindBin( cent ) - 1;
            if ( cent_bin < 0 || cent_bin >= NCENT_BINS )        
            {
                std::cerr << "Warning: Centrality " << cent << " out of range, skipping entry." << std::endl;
                continue;
            }

            // do truth jet stuff
            float pt_lead = -1;
            for ( size_t itjet = 0; itjet < tjet_pT->size(); ++itjet )
            {
                if ( tjet_pT->at(itjet) > pt_lead )
                {
                    pt_lead = tjet_pT->at(itjet);
                }
            }
            if ( pt_lead <= this_t_pt_min || pt_lead > this_t_pt_max )
            {
                continue;
            }

         


            float pt1 = -1, pt2 = -1;
            int pt1_idx = -1, pt2_idx = -1;
            for ( size_t ijet = 0; ijet < rjet_pT->size(); ++ijet )
            {
                if ( rjet_e ->at(ijet) <= 0 )
                {
                    continue;
                }
                if ( !AnaUtils::accept_jet_eta( rjet_eta->at(ijet) , zvrtx , 0.3 ) )
                {
                    continue;
                }
                if ( rjet_pT->at(ijet) > pt1 )
                {
                    pt2 = pt1;
                    pt2_idx = pt1_idx;
                    pt1 = rjet_pT->at(ijet);
                    pt1_idx = ijet;
                }
                else if ( rjet_pT->at(ijet) > pt2 )
                {
                    pt2 = rjet_pT->at(ijet);
                    pt2_idx = ijet;
                }
            }
           

            sum_eT_all = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
            float sumeT = sum_eT_all;
            if ( OMIT_LEAD2_RECO && pt1_idx >= 0 )
            {
                float sub_E1 = rjet_e->at(pt1_idx)/cosh( rjet_eta->at(pt1_idx) );
                float sub_E2 = 0;
                if ( pt2_idx >= 0 )
                {
                    sub_E2 = rjet_e->at(pt2_idx)/cosh( rjet_eta->at(pt2_idx) );
                }
                sumeT -= (sub_E1 + sub_E2);
            }
            
            h1_sumeT_mb -> Fill( sumeT , this_weight );


            if ( pt1 < PT1_THRES )
            {
                continue;
            }

            h1_cent -> Fill( cent , this_weight );
            h1_sumeT -> Fill( sumeT , this_weight );

            weight = this_weight;
            naccepted++;

            tout -> Fill();

        }
        std::cout << "Finished processing file: " << infile << std::endl;
        std::cout << "Total entries: " << nentries << std::endl;
        std::cout << "Accepted entries: " << naccepted << std::endl;
        fout -> cd();
        h1_cent -> Write();
        h1_sumeT -> Write();
        h1_sumeT_mb -> Write();
        tout -> Write();
        fout -> Close();
        fin -> Close();
        std::cout << "Output saved to: " << outfile << std::endl;

    } // end loop over files
    std::cout << "All done." << std::endl;

    gSystem -> Exec( Form("hadd -f -k  %s %s/%s*.root", mc_outfile.c_str(), outdir.c_str(), base.c_str() ) );

    return 0;
   
    
}

int clean_dat( 
    const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root", 
    const std::string & outfile = "dr_04_grl_v4_pt1_25gev.root" )
{
    
    std::cout << "Starting to make weights..." << std::endl;

    auto fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
    auto t = (TTree*)fin -> Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }
    t -> SetBranchStatus("*", false); // disable all branches

    int cent = -1;
    float zvrtx = -999;
    float sum_eT_all = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_unsub_pT = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_eta = 0;
    {
        t -> SetBranchStatus("cent", true);
        t -> SetBranchStatus("zvrtx", true);
        t -> SetBranchStatus("sum_eT_all", true);
        t -> SetBranchStatus("jet_pT", true);
        t -> SetBranchStatus("jet_unsub_pT", true);
        t -> SetBranchStatus("jet_unsub_E", true);
        t -> SetBranchStatus("jet_E", true);
        t -> SetBranchStatus("jet_phi", true);
        t -> SetBranchStatus("jet_eta", true);
        t -> SetBranchAddress("cent", &cent);
        t -> SetBranchAddress("zvrtx", &zvrtx);
        t -> SetBranchAddress("sum_eT_all", &sum_eT_all);
        t -> SetBranchAddress("jet_pT", &jet_pT);
        t -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);
        t -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
        t -> SetBranchAddress("jet_E", &jet_E);
        t -> SetBranchAddress("jet_phi", &jet_phi);
        t -> SetBranchAddress("jet_eta", &jet_eta);
    }
    std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;


    TH1D * h1_cent = new TH1D( "h_cent", "h_cent", NCENT_BINS, CENT_BINS );
    TH1D * h1_sumeT[ NCENT_BINS ];
    TH1D * h1_sumeT_mb[ NCENT_BINS ];
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h1_sumeT[i] = new TH1D( Form("h1_sumeT_cent%d", i), Form("h1_sumeT_cent%d", i), 210, -100, 2000 );
        h1_sumeT_mb[i] = new TH1D( Form("h1_sumeT_mb_cent%d", i), Form("h1_sumeT_mb_cent%d", i), 210, -100, 2000 );
    }

    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");
    double weight = 1.0;
    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "cent", &cent, "cent/I" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
    float sumeT = 0;
    tout -> Branch( "sumeT", &sumeT, "sumeT/F" );
    tout -> Branch( "jet_pT", &jet_pT );
    tout -> Branch( "jet_unsub_pT", &jet_unsub_pT );
    tout -> Branch( "jet_unsub_E", &jet_unsub_E );
    tout -> Branch( "jet_E", &jet_E );
    tout -> Branch( "jet_phi", &jet_phi );
    tout -> Branch( "jet_eta", &jet_eta );
    
    std::cout << "Starting to loop over entries..." << std::endl;
    for ( int j = 0; j < nentries; ++j )
    {
        if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
        t -> GetEntry(j);

        int cent_bin = h1_cent -> FindBin( cent ) - 1;
        if ( cent_bin < 0 || cent_bin >= NCENT_BINS )        
        {
            std::cerr << "Warning: Centrality " << cent << " out of range, skipping entry." << std::endl;
            continue;
        }

        float pt1 = -1, pt2 = -1;
        int pt1_idx = -1, pt2_idx = -1;
        for ( size_t ijet = 0; ijet < jet_pT->size(); ++ijet )
        {
            if ( jet_E ->at(ijet) <= 0 )
            {
                continue;
            }
            if ( !AnaUtils::accept_jet_eta( jet_eta->at(ijet) , zvrtx , 0.3 ) )
            {
                continue;
            }
            if ( jet_pT->at(ijet) > pt1 )
            {
                pt2 = pt1;
                pt2_idx = pt1_idx;
                pt1 = jet_pT->at(ijet);
                pt1_idx = ijet;
            }
            else if ( jet_pT->at(ijet) > pt2 )
            {
                pt2 = jet_pT->at(ijet);
                pt2_idx = ijet;
            }
        }
        sumeT = sum_eT_all;
        if ( OMIT_LEAD2_RECO && pt1_idx >= 0 )
        {
            float sub_E1 = jet_E->at(pt1_idx)/cosh( jet_eta->at(pt1_idx) );
            float sub_E2 = 0;
            if ( pt2_idx >= 0 )
            {
                sub_E2 = jet_E->at(pt2_idx)/cosh( jet_eta->at(pt2_idx) );
            }
            sumeT -= (sub_E1 + sub_E2);
        }

        h1_sumeT_mb[ cent_bin ] -> Fill( sumeT );
        if ( pt1 < PT1_THRES )
        {
            continue;
        }


        h1_cent -> Fill( cent );
        h1_sumeT[ cent_bin ] -> Fill( sumeT );

        weight = 1.0; // always 1 for data
        tout -> Fill();

    } // end loop over entries
    fout -> cd();
    h1_cent -> Write();
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h1_sumeT[i] -> Write();
        h1_sumeT_mb[i] -> Write();
    }
    tout -> Write();
    fout -> Close();
    fin -> Close();

    std::cout << "Finished processing entries. Now calculating weights..." << std::endl;
    return 0;

}

int clean_dat_cent( const int cent_bin, const std::string & data_file, const std::string & out_file )
{
    std::cout << "Starting to clean data for centrality bin " << cent_bin << "..." << std::endl;
    auto fin_data = TFile::Open( data_file.c_str(), "READ" );

    if ( !fin_data || !fin_data -> IsOpen() ) { std::cerr << "Error: Could not open data file: " << data_file << std::endl; return -1; }

    auto t_data = (TTree*)fin_data -> Get("T");
    if ( !t_data ) { std::cerr << "Error: Could not find T in data file: " << data_file << std::endl; return -1; }

    // initialize t_data
    int cent = -1;
    float zvrtx = -999;
    float sum_eT_all = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_unsub_pT = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_eta = 0;
    t_data -> SetBranchStatus("*", false); // disable all branches
    {
        t_data -> SetBranchStatus("cent", true);
        t_data -> SetBranchStatus("zvrtx", true);
        t_data -> SetBranchStatus("sum_eT_all", true);
        t_data -> SetBranchStatus("jet_pT", true);
        t_data -> SetBranchStatus("jet_unsub_pT", true);
        t_data -> SetBranchStatus("jet_unsub_E", true);
        t_data -> SetBranchStatus("jet_E", true);
        t_data -> SetBranchStatus("jet_phi", true);
        t_data -> SetBranchStatus("jet_eta", true);
        t_data -> SetBranchAddress("cent", &cent);
        t_data -> SetBranchAddress("zvrtx", &zvrtx);
        t_data -> SetBranchAddress("sum_eT_all", &sum_eT_all);
        t_data -> SetBranchAddress("jet_pT", &jet_pT);
        t_data -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);
        t_data -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
        t_data -> SetBranchAddress("jet_E", &jet_E);
        t_data -> SetBranchAddress("jet_phi", &jet_phi);
        t_data -> SetBranchAddress("jet_eta", &jet_eta);
    }
    std::cout << "Successfully set up branches for data file: " << data_file << " number of entries: " << t_data -> GetEntries() << std::endl;

    TH1D * h1_cent_data = new TH1D( "h1_cent_data", "h1_cent_data", NCENT_BINS, CENT_BINS );
    TH1D * h1_sumeT_data = new TH1D( "h1_sumeT_data", "h1_sumeT_data", 210, -100, 2000 );
    TH1D * h1_sumeT_mb_data = (TH1D*)fin_data -> Get(Form("h1_sumeT_mb_cent%d", cent_bin))-> Clone( Form("h1_sumeT_mb_data_cent") );    
    h1_sumeT_mb_data -> SetDirectory(0); // detach from file

    std::vector< float > jet_pT_acc {};
    std::vector< float > jet_unsub_pT_acc {};
    std::vector< float > jet_unsub_E_acc {};
    std::vector< float > jet_E_acc {};
    std::vector< float > jet_phi_acc {};
    std::vector< float > jet_eta_acc {};

    auto fout = TFile::Open( out_file.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");
    double weight = 1.0;
    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "cent", &cent, "cent/I" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
    float sumeT = 0;
    tout -> Branch( "sumeT", &sumeT, "sumeT/F" );
    tout -> Branch( "jet_pT", &jet_pT_acc );
    tout -> Branch( "jet_unsub_pT", &jet_unsub_pT_acc );
    tout -> Branch( "jet_unsub_E", &jet_unsub_E_acc );
    tout -> Branch( "jet_E", &jet_E_acc );
    tout -> Branch( "jet_phi", &jet_phi_acc );
    tout -> Branch( "jet_eta", &jet_eta_acc );
    std::cout << "Starting to loop over data entries..." << std::endl;

    int n_data_entries = t_data -> GetEntries();
    for ( int j = 0; j < n_data_entries; ++j )
    {
        if ( j % (n_data_entries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << n_data_entries << std::endl; }
        
        t_data -> GetEntry(j);
        
        // int cent_bin = h1_cent_data -> FindBin( cent ) - 1;
        if ( cent < CENT_BINS[cent_bin] || cent >= CENT_BINS[cent_bin+1] )
        {
            // std::cerr << "Warning: Centrality " << cent << " out of range, skipping entry." << std::endl;
            continue;
        }

        float pt1 = -1, pt2 = -1;
        int pt1_idx = -1, pt2_idx = -1;
        for ( size_t ijet = 0; ijet < jet_pT->size(); ++ijet )
        {
            if ( jet_E ->at(ijet) <= 0 )
            {
                continue;
            }
            if ( !AnaUtils::accept_jet_eta( jet_eta->at(ijet) , zvrtx , 0.3 ) )
            {
                continue;
            }
            if ( jet_pT->at(ijet) > pt1 )
            {
                pt2 = pt1;
                pt2_idx = pt1_idx;
                pt1 = jet_pT->at(ijet);
                pt1_idx = ijet;
            }
            else if ( jet_pT->at(ijet) > pt2 )
            {
                pt2 = jet_pT->at(ijet);
                pt2_idx = ijet;
            }
        }
        sumeT = sum_eT_all;
        if ( OMIT_LEAD2_RECO )
        {
            float sub_E1 = jet_E->at(pt1_idx)/cosh( jet_eta->at(pt1_idx) );
            float sub_E2 = 0;
            if ( pt2_idx >= 0 )
            {
                sub_E2 = jet_E->at(pt2_idx)/cosh( jet_eta->at(pt2_idx) );
            }
            sumeT -= (sub_E1 + sub_E2);
        }

        h1_cent_data -> Fill( cent );
        h1_sumeT_data -> Fill( sumeT );

        // clear accepted jet vectors
        jet_pT_acc.clear();
        jet_unsub_pT_acc.clear();
        jet_unsub_E_acc.clear();
        jet_E_acc.clear();
        jet_phi_acc.clear();
        jet_eta_acc.clear();
        // fill accepted jet vectors
        std::vector< std::pair< float, size_t > > jets_for_sorting {};
        for ( size_t ijet = 0; ijet < jet_pT->size(); ++ijet )
        {
            if ( jet_E ->at(ijet) <= 0 )
            {
                continue;
            }
            if ( !AnaUtils::accept_jet_eta( jet_eta->at(ijet) , zvrtx , 0.3 ) )
            {
                continue;
            }
            if ( jet_pT->at(ijet) < 5.0 )
            {
                continue;
            }
            jets_for_sorting.emplace_back( jet_pT->at(ijet), ijet );
        }
        std::sort( jets_for_sorting.begin(), jets_for_sorting.end(),
                     []( const std::pair< float, size_t > & a, const std::pair< float, size_t > & b ) { return a.first > b.first; } );
        for ( const auto & jet_info : jets_for_sorting )
        {
            size_t ijet = jet_info.second;
            jet_pT_acc.push_back( jet_pT->at(ijet) );
            jet_unsub_pT_acc.push_back( jet_unsub_pT->at(ijet) );
            jet_unsub_E_acc.push_back( jet_unsub_E->at(ijet) );
            jet_E_acc.push_back( jet_E->at(ijet) );
            jet_phi_acc.push_back( jet_phi->at(ijet) );
            jet_eta_acc.push_back( jet_eta->at(ijet) );
        }
        weight = 1.0; // always 1 for data
        tout -> Fill();

    }
    std::cout << "Finished processing data entries. Output saved to: " << out_file << std::endl;
    fout -> cd();
    h1_cent_data -> Write();
    h1_sumeT_data -> Write();
    h1_sumeT_mb_data -> Write();
    tout -> Write();
    fout -> Close();
    fin_data -> Close();
    std::cout << "All done." << std::endl;

    return 0;
}

int clean_mc_cent( const int cent_bin, const std::string & data_file, const std::string & sim_file , const std::string & out_file )
{
    std::cout << "Comparing sim file: " << sim_file << " with data file: " << data_file << " for centrality bin: " << cent_bin << std::endl;
    std::cout << "Output will be saved to: " << out_file << std::endl;

    auto fin_sim = TFile::Open( sim_file.c_str(), "READ" );
    if ( !fin_sim || !fin_sim -> IsOpen() ) { std::cerr << "Error: Could not open simulation file: " << sim_file << std::endl; return -1; }
    auto t_sim = (TTree*)fin_sim -> Get("T");
    if ( !t_sim ) { std::cerr << "Error: Could not find T in simulation file: " << sim_file << std::endl; return -1; }

    // load weights
    TH1D * h1_cent_dat = nullptr;
    TH1D * h1_sumeT_mb_dat = nullptr;
    TH1D * h1_sumeT_dat = nullptr;
    {
        auto fin_data = TFile::Open( data_file.c_str(), "READ" );
        if ( !fin_data || !fin_data -> IsOpen() ) { std::cerr << "Error: Could not open data file: " << data_file << std::endl; return -1; }
        h1_cent_dat = (TH1D*)fin_data -> Get( Form("h1_cent_data") );
        h1_sumeT_mb_dat = (TH1D*)fin_data -> Get( Form("h1_sumeT_mb_data_cent") );
        h1_sumeT_dat = (TH1D*)fin_data -> Get( Form("h1_sumeT_data") );
        if ( !h1_cent_dat || !h1_sumeT_dat ) { std::cerr << "Error: Could not find histograms in data file: " << data_file << std::endl; return -1; }
        if ( !h1_sumeT_mb_dat ) { std::cerr << "Error: Could not find minimum bias sumeT histogram in data file: " << data_file << std::endl; return -1; }
        h1_sumeT_mb_dat -> SetDirectory(0);
        h1_cent_dat -> SetDirectory(0);
        h1_sumeT_dat -> SetDirectory(0);
        fin_data -> Close();

    }
    if ( !h1_cent_dat || !h1_sumeT_dat ) { std::cerr << "Error: Data histograms not available." << std::endl; return -1; }
    if ( !h1_sumeT_mb_dat ) { std::cerr << "Error: Minimum bias sumeT histogram not available." << std::endl; return -1; }
    std::cout << "Successfully loaded data histograms." << std::endl;

    // normalize the histograms to get weights
    h1_sumeT_dat -> Scale( 1.0 / h1_sumeT_dat -> Integral() );
    h1_sumeT_mb_dat -> Scale( 1.0 / h1_sumeT_mb_dat -> Integral() );
    // initialize t_sim
    double w_sim = 1.0;
    float zvrtx_sim = -999;
    float sum_eT_all_sim = 0;
    int cent_sim = -1;
    float sumeT_sim = 0;
    std::vector< float > * tjet_pT_sim = 0;
    std::vector< float > * tjet_eta_sim = 0;
    std::vector< float > * tjet_phi_sim = 0;
    std::vector< float > * tjet_near_rjet_dR_sim = 0;
    std::vector< float > * tjet_near_rjet_id_sim = 0;
    std::vector< float > * rjet_pT_sim = 0;
    std::vector< float > * rjet_eta_sim = 0;
    std::vector< float > * rjet_phi_sim = 0;
    std::vector< float > * rjet_unsub_pT_sim = 0;
    std::vector< float > * rjet_unsub_E_sim = 0;
    std::vector< float > * rjet_E_sim = 0;
    std::vector< float > * rjet_near_tjet_dR_sim = 0;
    std::vector< float > * rjet_near_tjet_id_sim = 0;
    t_sim -> SetBranchStatus("*", false); // disable all branches
    {
        t_sim -> SetBranchStatus("weight", true);
        t_sim -> SetBranchStatus("zvrtx", true);
        t_sim -> SetBranchStatus("sumeT", true);
        t_sim -> SetBranchStatus("sum_eT_all", true);    
        t_sim -> SetBranchStatus("cent", true);
        t_sim -> SetBranchStatus("tjet_pT", true);
        t_sim -> SetBranchStatus("tjet_eta", true);
        t_sim -> SetBranchStatus("tjet_phi", true);
        t_sim -> SetBranchStatus("tjet_near_rjet_dR", true);
        t_sim -> SetBranchStatus("tjet_near_rjet_id", true);
        t_sim -> SetBranchStatus("jet_pT", true);
        t_sim -> SetBranchStatus("jet_eta", true);
        t_sim -> SetBranchStatus("jet_phi", true);
        t_sim -> SetBranchStatus("jet_unsub_pT", true);
        t_sim -> SetBranchStatus("jet_unsub_E", true);
        t_sim -> SetBranchStatus("jet_E", true);
        t_sim -> SetBranchStatus("jet_matched_tjet_dR", true);
        t_sim -> SetBranchStatus("jet_matched_tjet_id", true);
        t_sim -> SetBranchAddress("weight", &w_sim);
        t_sim -> SetBranchAddress("zvrtx", &zvrtx_sim);
        t_sim -> SetBranchAddress("sumeT", &sumeT_sim);
        t_sim -> SetBranchAddress("sum_eT_all", &sum_eT_all_sim);
        t_sim -> SetBranchAddress("cent", &cent_sim);
        t_sim -> SetBranchAddress("tjet_pT", &tjet_pT_sim);
        t_sim -> SetBranchAddress("tjet_eta", &tjet_eta_sim);
        t_sim -> SetBranchAddress("tjet_phi", &tjet_phi_sim);
        t_sim -> SetBranchAddress("tjet_near_rjet_dR", &tjet_near_rjet_dR_sim);
        t_sim -> SetBranchAddress("tjet_near_rjet_id", &tjet_near_rjet_id_sim);
        t_sim -> SetBranchAddress("jet_pT", &rjet_pT_sim);
        t_sim -> SetBranchAddress("jet_eta", &rjet_eta_sim);
        t_sim -> SetBranchAddress("jet_phi", &rjet_phi_sim);
        t_sim -> SetBranchAddress("jet_unsub_pT", &rjet_unsub_pT_sim);
        t_sim -> SetBranchAddress("jet_unsub_E", &rjet_unsub_E_sim);
        t_sim -> SetBranchAddress("jet_E", &rjet_E_sim);
        t_sim -> SetBranchAddress("jet_matched_tjet_dR", &rjet_near_tjet_dR_sim);
        t_sim -> SetBranchAddress("jet_matched_tjet_id", &rjet_near_tjet_id_sim);
    }
    int n_sim_entries = t_sim -> GetEntries();
    std::cout << "Successfully set up branches for simulation file: " << sim_file << " number of entries: " << t_sim -> GetEntries() << std::endl;

    TH1D * h1_cent_sim = new TH1D( "h1_cent_sim", "h1_cent_sim", NCENT_BINS, CENT_BINS );
    TH1D * h1_sumeT_sim = new TH1D( "h1_sumeT_sim", "h1_sumeT_sim", 210, -100, 2000 );
    // TH1D * h1_sumeT_mb_sim = new TH1D( "h1_sumeT_mb_sim", "h1_sumeT_mb_sim", 210, -100, 2000 );
    TH1D * h1_sumeT_mb_sim = (TH1D*)fin_sim -> Get( Form("h_sumeT_mb") )-> Clone("h1_sumeT_mb_sim");
    double weight_sim = 1.0;
    double weight_samp = 1.0;
    double weight_sim_mb = 1.0;
    std::vector< float > jet_pT_acc {};
    std::vector< float > jet_unsub_pT_acc {};
    std::vector< float > jet_unsub_E_acc {};
    std::vector< float > jet_E_acc {};
    std::vector< float > jet_phi_acc {};
    std::vector< float > jet_eta_acc {};
    std::vector< int > jet_tj_id_acc {};
    std::vector< float > tjet_pT{};
    std::vector< float > tjet_eta{};
    std::vector< float > tjet_phi{};
    std::vector< int > tjet_rj_id_acc {};
    auto fout = TFile::Open( out_file.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");
    tout -> Branch( "weight", &weight_sim, "weight/D" );
    tout -> Branch( "weight_samp", &weight_samp, "weight_samp/D" );
    tout -> Branch( "weight_sim_mb", &weight_sim_mb, "weight_sim_mb/D" );
    tout -> Branch( "cent", &cent_sim, "cent/I" );
    tout -> Branch( "zvrtx", &zvrtx_sim, "zvrtx/F" );
    tout -> Branch( "sum_eT_all", &sum_eT_all_sim, "sum_eT_all/F" );
    tout -> Branch( "sumeT", &sumeT_sim, "sumeT/F" );
    tout -> Branch( "jet_pT", &jet_pT_acc );
    tout -> Branch( "jet_unsub_pT", &jet_unsub_pT_acc );
    tout -> Branch( "jet_unsub_E", &jet_unsub_E_acc );
    tout -> Branch( "jet_E", &jet_E_acc );
    tout -> Branch( "jet_phi", &jet_phi_acc );
    tout -> Branch( "jet_eta", &jet_eta_acc );
    tout -> Branch( "jet_tj_id", &jet_tj_id_acc );
    tout -> Branch( "tjet_pt", &tjet_pT );
    tout -> Branch( "tjet_eta", &tjet_eta );
    tout -> Branch( "tjet_phi", &tjet_phi );
    tout -> Branch( "tjet_near_rjet_id", &tjet_rj_id_acc );

    std::cout << "Starting to loop over simulation entries..." << std::endl;
    for ( int j = 0; j < n_sim_entries; ++j )
    {
        if ( j % (n_sim_entries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << n_sim_entries << std::endl; }
        t_sim -> GetEntry(j);

        float pt1 = -1, pt2 = -1;
        int pt1_idx = -1, pt2_idx = -1;
        for ( size_t ijet = 0; ijet < rjet_pT_sim->size(); ++ijet )
        {
            if ( rjet_E_sim ->at(ijet) <= 0 )
            {
                continue;
            }
            if ( !AnaUtils::accept_jet_eta( rjet_eta_sim->at(ijet) , zvrtx_sim , 0.3 ) )
            {
                continue;
            }
            if ( rjet_pT_sim->at(ijet) > pt1 )
            {
                pt2 = pt1;
                pt2_idx = pt1_idx;
                pt1 = rjet_pT_sim->at(ijet);
                pt1_idx = ijet;
            }
            else if ( rjet_pT_sim->at(ijet) > pt2 )
            {
                pt2 = rjet_pT_sim->at(ijet);
                pt2_idx = ijet;
            }
        }
        sumeT_sim = sum_eT_all_sim;
        if ( OMIT_LEAD2_RECO )
        {
            float sub_E1 = rjet_E_sim->at(pt1_idx)/cosh( rjet_eta_sim->at(pt1_idx) );
            float sub_E2 = 0;
            if ( pt2_idx >= 0 )
            {
                sub_E2 = rjet_E_sim->at(pt2_idx)/cosh( rjet_eta_sim->at(pt2_idx) );
            }
            sumeT_sim -= (sub_E1 + sub_E2);
        }

        h1_sumeT_sim -> Fill( sumeT_sim, w_sim );
        h1_cent_sim -> Fill( cent_sim, w_sim );
    } // first loop over simulation entries

    // normalize the simulation sumeT histogram to get weights
    h1_sumeT_sim -> Scale( 1.0 / h1_sumeT_sim -> Integral() );
    h1_sumeT_mb_sim -> Scale( 1.0 / h1_sumeT_mb_sim -> Integral() );

    TH1D * h1_weights = (TH1D*)h1_sumeT_dat -> Clone("h1_weights");
    h1_weights -> SetDirectory(0);
    h1_weights -> Divide( h1_sumeT_sim );
    TH1D * h1_weights_mb = (TH1D*)h1_sumeT_mb_dat -> Clone("h1_weights_mb");
    h1_weights_mb -> SetDirectory(0);
    h1_weights_mb -> Divide( h1_sumeT_mb_sim );

    // now loop over simulation again to apply weights
    for ( int j = 0; j < n_sim_entries; ++j )
    {
        if ( j % (n_sim_entries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << n_sim_entries << " for weighting" << std::endl; }
        t_sim -> GetEntry(j);

        float pt1 = -1, pt2 = -1;
        int pt1_idx = -1, pt2_idx = -1;
        for ( size_t ijet = 0; ijet < rjet_pT_sim->size(); ++ijet )
        {
            if ( rjet_E_sim ->at(ijet) <= 0 )
            {
                continue;
            }
            if ( !AnaUtils::accept_jet_eta( rjet_eta_sim->at(ijet) , zvrtx_sim , 0.3 ) )
            {
                continue;
            }
            if ( rjet_pT_sim->at(ijet) > pt1 )
            {
                pt2 = pt1;
                pt2_idx = pt1_idx;
                pt1 = rjet_pT_sim->at(ijet);
                pt1_idx = ijet;
            }
            else if ( rjet_pT_sim->at(ijet) > pt2 )
            {
                pt2 = rjet_pT_sim->at(ijet);
                pt2_idx = ijet;
            }
        }
        // if 
        sumeT_sim = sum_eT_all_sim;
        if ( OMIT_LEAD2_RECO )
        {
            float sub_E1 = rjet_E_sim->at(pt1_idx)/cosh( rjet_eta_sim->at(pt1_idx) );
            float sub_E2 = 0;
            if ( pt2_idx >= 0 )
            {
                sub_E2 = rjet_E_sim->at(pt2_idx)/cosh( rjet_eta_sim->at(pt2_idx) );
            }
            sumeT_sim -= (sub_E1 + sub_E2);
        }

        int sumeT_bin = h1_sumeT_dat -> FindBin( sumeT_sim );
        weight_samp = w_sim;
        double w_sumet = h1_weights -> GetBinContent( sumeT_bin );
        if ( w_sumet <= 0 )
        {
            weight_sim = 0;
        }            
        
        weight_sim = w_sim * w_sumet;

        double w_sumet_mb = h1_weights_mb -> GetBinContent( h1_sumeT_mb_sim -> FindBin( sumeT_sim ) );
        
        if ( w_sumet_mb <= 0 )
        {
            w_sumet_mb = 0;
        }
        weight_sim_mb = w_sim * w_sumet_mb;
        // clear and fill tjet vectors for matching info
        
        // clear accepted jet vectors
        jet_pT_acc.clear();
        jet_unsub_pT_acc.clear();
        jet_unsub_E_acc.clear();
        jet_E_acc.clear();
        jet_phi_acc.clear();
        jet_eta_acc.clear();
        jet_tj_id_acc.clear();
        tjet_pT.clear();
        tjet_eta.clear();
        tjet_phi.clear();
        tjet_rj_id_acc.clear();
        // fill accepted jet vectors
        std::vector< std::pair< float, size_t > > jets_for_sorting {};
        for ( size_t ijet = 0; ijet < rjet_pT_sim->size(); ++ijet )
        {
            if ( rjet_E_sim ->at(ijet) <= 0 )
            {
                continue;
            }
            if ( !AnaUtils::accept_jet_eta( rjet_eta_sim->at(ijet) , zvrtx_sim , 0.3 ) )
            {
                continue;
            }
            if ( rjet_pT_sim->at(ijet) < 5.0 )
            {
                continue;
            }
            jets_for_sorting.emplace_back( rjet_pT_sim->at(ijet), ijet );
        }
        std::sort( jets_for_sorting.begin(), jets_for_sorting.end(),
                        []( const std::pair< float, size_t > & a, const std::pair< float, size_t > & b ) { return a.first > b.first; } );
        for ( const auto & jet_info : jets_for_sorting )
        {
            size_t ijet = jet_info.second;
            jet_pT_acc.push_back( rjet_pT_sim->at(ijet) );
            jet_unsub_pT_acc.push_back( rjet_unsub_pT_sim->at(ijet) );
            jet_unsub_E_acc.push_back( rjet_unsub_E_sim->at(ijet) );
            jet_E_acc.push_back( rjet_E_sim->at(ijet) );
            jet_phi_acc.push_back( rjet_phi_sim->at(ijet) );
            jet_eta_acc.push_back( rjet_eta_sim->at(ijet) );
            jet_tj_id_acc.push_back( rjet_near_tjet_id_sim->at(ijet) );
        }
        // fill tjet vectors
        for ( size_t itj = 0; itj < tjet_pT_sim->size(); ++itj )
        {
            tjet_pT.push_back( tjet_pT_sim->at(itj) );
            tjet_eta.push_back( tjet_eta_sim->at(itj) );
            tjet_phi.push_back( tjet_phi_sim->at(itj) );
        
            // if ( tjet_near_rjet_id_sim->at(itj) >= 0 )
            // {
            //     // see if it is in jets for sorting
            //     auto it = std::find_if( jets_for_sorting.begin(), jets_for_sorting.end(),
            //                             [&, itj]( const std::pair< float, size_t > & jet_info ) { return jet_info.second == tjet_near_rjet_id_sim->at(itj); } );
            //     if ( it != jets_for_sorting.end() )
            //     {                    
            //         tjet_rj_id_acc.push_back( std::distance( jets_for_sorting.begin(), it ) );
            //     }
            //     else
            //     {
            //         tjet_rj_id_acc.push_back( -1 );
            //     }
            // }
        }

        tout -> Fill();
    } // second loop over simulation entries
    std::cout << "Finished processing simulation entries. Now saving output..." << std::endl;

    fout -> cd();
    h1_cent_sim -> Write();
    h1_sumeT_sim -> Write();
    h1_sumeT_mb_sim -> Write();
    h1_weights -> Write();
    h1_weights_mb -> Write();
    tout -> Write();
    fout -> Close();
    fin_sim -> Close();
    std::cout << "All done." << std::endl;
    
    return 0;
}

int sim( const std::string & OUTDIR = "rootfiles_v3")
{

    std::cout << "Starting to make weights..." << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", OUTDIR.c_str()) );
    std::vector< std::string > sim_files = {};
    std::vector< std::string > data_files = {};
    // merge_sim("scaled_v2", "full_run31", Form("%s/run31_scaled_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_scaled_plots", OUTDIR.c_str()) );
    // merge_sim("matched_v2", "full_run31", Form("%s/run31_matched_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_matched_plots", OUTDIR.c_str()) );
    // clean_dat( "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root", Form("%s/dr_04_grl_v4_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ) ); 
    sim_files = { Form("%s/run31_scaled_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ), Form("%s/run31_matched_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES )};
    data_files = { Form("%s/dr_04_grl_v4_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ) };  
    
    std::cout << "Calculating weights for simulation files..." << std::endl;
    
    // loop over cents
    for ( int cent_bin = 0; cent_bin < NCENT_BINS; ++cent_bin )
    {

        std::cout << "Calculating weight for centrality bin: " << cent_bin << " (" << CENT_BINS[cent_bin] << " - " << CENT_BINS[cent_bin+1] << "%)" << std::endl;
        std::string OUTDIR_CENT = Form("%s/cent_%d_%d", OUTDIR.c_str(), (int)CENT_BINS[cent_bin], (int)CENT_BINS[cent_bin+1] );
        gSystem -> Exec( Form("mkdir -p %s", OUTDIR_CENT.c_str()) );
        for ( const auto & data_file : data_files )
        {

            std::string data_filename = data_file.substr( data_file.find_last_of("/") + 1 );
            data_filename = data_filename.substr( 0, data_filename.find_last_of(".") );
            std::string out_file = Form("%s/%s_cent%d_%d.root", OUTDIR_CENT.c_str(), data_filename.c_str(), (int)CENT_BINS[cent_bin], (int)CENT_BINS[cent_bin+1] );
            clean_dat_cent( cent_bin, data_file, out_file );
        
            for ( const auto & sim_file : sim_files )
            {
                std::string sim_filename = sim_file.substr( sim_file.find_last_of("/") + 1 );
                sim_filename = sim_filename.substr( 0, sim_filename.find_last_of(".") );
                std::string outfile_sim = Form("%s/%s_%s_cent%d_%d.root", OUTDIR_CENT.c_str(), sim_filename.c_str(), data_filename.c_str(), (int)CENT_BINS[cent_bin], (int)CENT_BINS[cent_bin+1] );
                clean_mc_cent( cent_bin, out_file, sim_file, outfile_sim );
            }
        }
    }
   

 
    return 0;
    
}


#endif // __MAKE_WEIGHTS_C__