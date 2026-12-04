#ifndef __MAKE_WEIGHTS_C__
#define __MAKE_WEIGHTS_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 8.0;
const double CENT_BINS[] = { 0, 10, 30, 50, 100 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;
const bool OMIT_LEAD2_RECO = true;

// int merge_sim(
//     const std::string & type = "scaled_v2",
//     const std::string & base =  "full_run31",
//     const std::string & mc_outfile = "merged_scaled_v2.root",
//     const std::string & outdir = "merged_scaled_v2_plots"
// )
// {

//     const std::string & indir  = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v2/";
//     const std::vector< std::string > mc_infiles = {
//         Form("%s/%s_jet10_%s.root", indir.c_str(), base.c_str(), type.c_str()),
//         Form("%s/%s_jet20_%s.root", indir.c_str(), base.c_str(), type.c_str()),
//         Form("%s/%s_jet30_%s.root", indir.c_str(), base.c_str(), type.c_str()),
//     };
//     // const std::vector< double > weights = { 3.997e+06 , 6.218e+04 , 2.502e+03 };
//     const std::vector<double> weights { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };

//     const std::vector< double > t_pt_min = { 10, 20, 30 };
//     const std::vector< double > t_pt_max = { 20, 30, 200 };
//     const std::vector< double > r_pt_min = { -1, -1, -1 };
//     const std::vector< double > r_pt_max = { 200, 200, 200 };

//     // const std::string & outdir = Form("%s_%s_%dgev", base.c_str(), type.c_str(), (int)PT1_THRES );
//     gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
//     const std::vector< std::string > outfiles = {
//         Form("%s/%s_jet10_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
//         Form("%s/%s_jet20_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
//         Form("%s/%s_jet30_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
//     };

//     std::cout << "Starting to merge simulation files..." << std::endl;
//     for ( size_t i = 0; i < mc_infiles.size(); ++i )
//     {
//         const std::string & infile = mc_infiles[i];
//         auto fin = TFile::Open( infile.c_str(), "READ" );
//         auto t = (TTree*)fin->Get("T");
//         if ( !t )
//         {
//             std::cerr << "Error: Could not find T in file: " << infile << std::endl;
//             return -1;
//         }

//         int nentries = t -> GetEntries();
//         if ( nentries < 1 )        {
//             std::cerr << "Error: No entries in TTree in file: " << infile << std::endl;
//             return -1;
//         }
//         t -> SetBranchStatus("*", false); // disable all branches
        
        
//         double this_weight = weights[i] ;
//         double this_t_pt_min = t_pt_min[i];
//         double this_t_pt_max = t_pt_max[i];
//         double this_r_pt_min = r_pt_min[i];
//         double this_r_pt_max = r_pt_max[i];
//         std::cout << "Processing file: " << infile << std::endl;
//         std::cout << "Entries: " << nentries << std::endl;
//         std::cout << "Weight: " << this_weight << std::endl;
//         std::cout << "Truth jet pT range: [" << this_t_pt_min << ", " << this_t_pt_max << "]" << std::endl;
//         std::cout << "Reco jet pT range: [" << this_r_pt_min << ", " << this_r_pt_max << "]" << std::endl;

//         float zvrtx;
//         float sumeT_cemc = 0, sumeT_hcalin, sumeT_hcalout = 0;
//         int cent;
//         std::vector< float > * tjet_e = 0;
//         std::vector< float > * tjet_pT = 0;
//         std::vector< float > * tjet_eta = 0;
//         std::vector< float > * tjet_phi = 0;
//         std::vector< float > * tjet_near_rjet_dR = 0;
//         std::vector< float > * tjet_near_rjet_id = 0;
//         std::vector< float > * rjet_e = 0;
//         std::vector< float > * rjet_pT = 0;
//         std::vector< float > * rjet_eta = 0;
//         std::vector< float > * rjet_phi = 0;
//         std::vector< float > * rjet_unsub_pT = 0;
//         std::vector< float > * rjet_unsub_E = 0;
//         std::vector< float > * rjet_near_tjet_dR = 0;
//         std::vector< float > * rjet_near_tjet_id = 0;
//         {
//             t -> SetBranchStatus("zvrtx", true);
//             t -> SetBranchStatus("sumeT_cemc", true);
//             t -> SetBranchStatus("sumeT_hcalin", true);
//             t -> SetBranchStatus("sumeT_hcalout", true);
//             t -> SetBranchStatus("cent", true);
//             t -> SetBranchStatus("tj_e", true);
//             t -> SetBranchStatus("tj_pt", true);
//             t -> SetBranchStatus("tj_eta", true);
//             t -> SetBranchStatus("tj_phi", true);
//             t -> SetBranchStatus("tj_rj_dr", true);
//             t -> SetBranchStatus("tj_rj_id", true);
//             t -> SetBranchStatus("rj_e", true);
//             t -> SetBranchStatus("rj_pt", true);
//             t -> SetBranchStatus("rj_eta", true);
//             t -> SetBranchStatus("rj_phi", true);
//             t -> SetBranchStatus("rj_unsub_pt", true);
//             t -> SetBranchStatus("rj_unsub_e", true);
//             t -> SetBranchStatus("rj_tj_dr", true);
//             t -> SetBranchStatus("rj_tj_id", true);

//             t -> SetBranchAddress("zvrtx", &zvrtx);
//             t -> SetBranchAddress("sumeT_cemc", &sumeT_cemc);
//             t -> SetBranchAddress("sumeT_hcalin", &sumeT_hcalin);
//             t -> SetBranchAddress("sumeT_hcalout", &sumeT_hcalout);
//             t -> SetBranchAddress("cent", &cent);
//             t -> SetBranchAddress("tj_e", &tjet_e);
//             t -> SetBranchAddress("tj_pt", &tjet_pT);
//             t -> SetBranchAddress("tj_eta", &tjet_eta);
//             t -> SetBranchAddress("tj_phi", &tjet_phi);
//             t -> SetBranchAddress("tj_rj_dr", &tjet_near_rjet_dR);
//             t -> SetBranchAddress("tj_rj_id", &tjet_near_rjet_id);
//             t -> SetBranchAddress("rj_e", &rjet_e);
//             t -> SetBranchAddress("rj_pt", &rjet_pT);
//             t -> SetBranchAddress("rj_eta", &rjet_eta);
//             t -> SetBranchAddress("rj_phi", &rjet_phi);
//             t -> SetBranchAddress("rj_unsub_pt", &rjet_unsub_pT);
//             t -> SetBranchAddress("rj_unsub_e", &rjet_unsub_E);
//             t -> SetBranchAddress("rj_tj_dr", &rjet_near_tjet_dR);
//             t -> SetBranchAddress("rj_tj_id", &rjet_near_tjet_id);

//         } 
//         std::cout << "Successfully set up branches for file: " << infile << " number of entries: " << nentries << std::endl;


//         const std::string & outfile = outfiles[i];
//         auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
//         auto tout = new TTree("T","T");
//         double weight = this_weight;
//         int naccepted = 0;
//         tout -> Branch( "weight", &weight, "weight/D" );
//         tout -> Branch( "cent", &cent, "cent/I" );
//         tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
//         float sum_eT_all = 0;
//         tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
//         float sumeT = 0;
//         tout -> Branch( "sumeT", &sumeT, "sumeT/F" );
//         tout -> Branch( "jet_pT", &rjet_pT );
//         tout -> Branch( "jet_unsub_pT", &rjet_unsub_pT );
//         tout -> Branch( "jet_unsub_E", &rjet_unsub_E );
//         tout -> Branch( "jet_E", &rjet_e );
//         tout -> Branch( "jet_phi", &rjet_phi );
//         tout -> Branch( "jet_eta", &rjet_eta );
//         tout -> Branch( "jet_matched_tjet_dR", &rjet_near_tjet_dR );
//         tout -> Branch( "jet_matched_tjet_id", &rjet_near_tjet_id );
//         tout -> Branch( "tjet_pT", &tjet_pT );
//         tout -> Branch( "tjet_eta", &tjet_eta );
//         tout -> Branch( "tjet_phi", &tjet_phi );
//         tout -> Branch( "tjet_near_rjet_dR", &tjet_near_rjet_dR );
//         tout -> Branch( "tjet_near_rjet_id", &tjet_near_rjet_id );

//         TH1D * h1_cent = new TH1D( "h_cent", "h_cent", NCENT_BINS, CENT_BINS );
//         TH1D * h1_sumeT = new TH1D( "h_sumeT", "h_sumeT", 210, -100, 2000 );

//         std::cout << "Starting to loop over entries for file: " << infile << std::endl;
//         for ( int j = 0; j < nentries; ++j )
//         {
//             if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
//             t -> GetEntry(j);
//             int cent_bin = h1_cent -> FindBin( cent ) - 1;
//             if ( cent_bin < 0 || cent_bin >= NCENT_BINS )        
//             {
//                 std::cerr << "Warning: Centrality " << cent << " out of range, skipping entry." << std::endl;
//                 continue;
//             }

//             // do truth jet stuff
//             float pt_lead = -1;
//             for ( size_t itjet = 0; itjet < tjet_pT->size(); ++itjet )
//             {
//                 if ( tjet_pT->at(itjet) > pt_lead )
//                 {
//                     pt_lead = tjet_pT->at(itjet);
//                 }
//             }
//             if ( pt_lead <= this_t_pt_min || pt_lead > this_t_pt_max )
//             {
//                 continue;
//             }

//             float pt1 = -1, pt2 = -1;
//             int pt1_idx = -1, pt2_idx = -1;
//             for ( size_t ijet = 0; ijet < rjet_pT->size(); ++ijet )
//             {
//                 if ( rjet_e ->at(ijet) <= 0 )
//                 {
//                     continue;
//                 }
//                 if ( !AnaUtils::accept_jet_eta( rjet_eta->at(ijet) , zvrtx , 0.3 ) )
//                 {
//                     continue;
//                 }
//                 if ( rjet_pT->at(ijet) > pt1 )
//                 {
//                     pt2 = pt1;
//                     pt2_idx = pt1_idx;
//                     pt1 = rjet_pT->at(ijet);
//                     pt1_idx = ijet;
//                 }
//                 else if ( rjet_pT->at(ijet) > pt2 )
//                 {
//                     pt2 = rjet_pT->at(ijet);
//                     pt2_idx = ijet;
//                 }
//             }
//             if ( pt1 < PT1_THRES )
//             {
//                 continue;
//             }

//             sum_eT_all = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
//             float sumeT = sum_eT_all;
//             if ( OMIT_LEAD2_RECO )
//             {
//                 float sub_E1 = rjet_e->at(pt1_idx)/cosh( rjet_eta->at(pt1_idx) );
//                 float sub_E2 = 0;
//                 if ( pt2_idx >= 0 )
//                 {
//                     sub_E2 = rjet_e->at(pt2_idx)/cosh( rjet_eta->at(pt2_idx) );
//                 }
//                 sumeT -= (sub_E1 + sub_E2);
//             }

//             h1_cent -> Fill( cent , this_weight );
//             h1_sumeT -> Fill( sumeT , this_weight );

//             weight = this_weight;
//             naccepted++;

//             tout -> Fill();

//         }
//         std::cout << "Finished processing file: " << infile << std::endl;
//         std::cout << "Total entries: " << nentries << std::endl;
//         std::cout << "Accepted entries: " << naccepted << std::endl;
//         fout -> cd();
//         h1_cent -> Write();
//         h1_sumeT -> Write();
//         tout -> Write();
//         fout -> Close();
//         fin -> Close();
//         std::cout << "Output saved to: " << outfile << std::endl;

//     } // end loop over files
//     std::cout << "All done." << std::endl;

//     gSystem -> Exec( Form("hadd -f -k  %s %s/%s*.root", mc_outfile.c_str(), outdir.c_str(), base.c_str() ) );

//     return 0;
   
    
// }
int merge_sim( const std::string & type = "scaled_v2", const std::string & base =  "full_run31", const std::string & mc_outfile = "merged_scaled_v2.root", const std::string & outdir = "merged_scaled_v2_plots" )
{

    const std::string & indir  = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v3/";
    const std::vector< std::string > mc_infiles = {
        Form("%s/%s_jet10_%s.root", indir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet20_%s.root", indir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet30_%s.root", indir.c_str(), base.c_str(), type.c_str()),
    };

    // const std::vector< double > weights = { 3.997e+06 , 6.218e+04 , 2.502e+03 };
    const std::vector<double> weights { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
    const std::vector< double > t_pt_min = { 10, 20, 30 };
    const std::vector< double > t_pt_max = { 20, 30, 200 };
    const std::vector< double > r_pt_min = { 5.0, 5.0, 5.0 };
    const std::vector< double > r_pt_max = { 200, 200, 200 };

    // const std::string & outdir = Form("%s_%s_%dgev", base.c_str(), type.c_str(), (int)PT1_THRES );
    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    const std::vector< std::string > outfiles = {
        Form("%s/%s_jet10_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet20_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet30_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
    };

    std::cout << "Starting to merge simulation files..." << std::endl;
    int _n_truth_jets_above5gev = 0, _n_truth_jets = 0;
    int _n_truth_jets_matched_above5gev = 0, _n_truth_jets_matched = 0;
    int _n_truth_jets_missed_above5gev = 0, _n_truth_jets_missed = 0;
    int _n_reco_pt1 = 0, _n_reco_pt2 = 0;
    int _n_reco_pt1_matched = 0, _n_reco_pt1_missed = 0;
    int _n_reco_pt2_matched = 0, _n_reco_pt2_missed = 0;
    int _n_accepted = 0, _n_total = 0;
    
    for ( size_t i = 0; i < mc_infiles.size(); ++i )
    {
        const std::string & infile = mc_infiles[i];
        auto fin = TFile::Open( infile.c_str(), "READ" );
        auto t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree in file: " << infile << std::endl; return -1; }
        t -> SetBranchStatus("*", false); // disable all branches
        
        _n_total += nentries;
        
        double this_weight = weights[i] / static_cast<double>(nentries);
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
        int cent;
        float psi2;
        float sumeT_cemc = 0, sumeT_hcalin, sumeT_hcalout = 0;       
        std::vector< float > * tj_e = 0;
        std::vector< float > * tj_pt = 0;
        std::vector< float > * tj_eta = 0;
        std::vector< float > * tj_phi = 0;

        std::vector< float > * rj_e = 0;
        std::vector< float > * rj_pt = 0;
        std::vector< float > * rj_eta = 0;
        std::vector< float > * rj_phi = 0;
        std::vector< float > * rj_unsub_pt = 0;
        std::vector< float > * rj_unsub_e = 0;
        {
            t -> SetBranchStatus("zvrtx", true);
            t -> SetBranchStatus("cent", true);
            
            t -> SetBranchStatus("psi2", true);
            t -> SetBranchStatus("sumeT_cemc", true);
            t -> SetBranchStatus("sumeT_hcalin", true);
            t -> SetBranchStatus("sumeT_hcalout", true);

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

            t -> SetBranchAddress("zvrtx", &zvrtx);
            t -> SetBranchAddress("psi2", &psi2);
            t -> SetBranchAddress("cent", &cent);
            t -> SetBranchAddress("sumeT_cemc", &sumeT_cemc);
            t -> SetBranchAddress("sumeT_hcalin", &sumeT_hcalin);
            t -> SetBranchAddress("sumeT_hcalout", &sumeT_hcalout);
           
            t -> SetBranchAddress("tj_e", &tj_e);
            t -> SetBranchAddress("tj_pt", &tj_pt);
            t -> SetBranchAddress("tj_eta", &tj_eta);
            t -> SetBranchAddress("tj_phi", &tj_phi);

            t -> SetBranchAddress("rj_e", &rj_e);
            t -> SetBranchAddress("rj_pt", &rj_pt);
            t -> SetBranchAddress("rj_eta", &rj_eta);
            t -> SetBranchAddress("rj_phi", &rj_phi);
            t -> SetBranchAddress("rj_unsub_pt", &rj_unsub_pt);
            t -> SetBranchAddress("rj_unsub_e", &rj_unsub_e);

        } 
        std::cout << "Successfully set up branches for file: " << infile << " number of entries: " << nentries << std::endl;


        const std::string & outfile = outfiles[i];
        auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
        auto tout = new TTree("T","T");
        
        double weight = this_weight;
        tout -> Branch( "weight", &weight, "weight/D" );
        tout -> Branch( "cent", &cent, "cent/I" );
        tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
        tout -> Branch( "psi2", &psi2, "psi2/F" );

        float sum_eT_all = 0;
        float sum_eT_omit2 = 0;

        tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
        // tout -> Branch( "sum_eT_omit2", &sum_eT_omit2, "sum_eT_omit2/F" );
        
        // tout -> Branch( "tj_pt", &tj_pt );
        // tout -> Branch( "tj_eta", &tj_eta );
        // tout -> Branch( "tj_phi", &tj_phi );
        
        std::vector< float > tj_rj_dr {};
        std::vector< int > tj_rj_id {};
        // tout -> Branch( "tj_rj_dr", &tj_rj_dr );
        // tout -> Branch( "tj_rj_id", &tj_rj_id );

        // tout -> Branch( "rj_pt", &rj_pt );
        // tout -> Branch( "rj_eta", &rj_eta );
        // tout -> Branch( "rj_phi", &rj_phi );
        // tout -> Branch( "rj_e", &rj_e );
        // tout -> Branch( "rj_unsub_pt", &rj_unsub_pt );
        // tout -> Branch( "rj_unsub_e", &rj_unsub_e );

        std::vector< float > rj_tj_dr {};
        std::vector< int > rj_tj_id {};
        // tout -> Branch( "rj_tj_dr", &rj_tj_dr );
        // tout -> Branch( "rj_tj_id", &rj_tj_id );

        tout -> Branch( "sumeT", &sum_eT_omit2, "sumeT/F" );
        tout -> Branch( "jet_pT", &rj_pt );
        tout -> Branch( "jet_unsub_pT", &rj_unsub_pt );
        tout -> Branch( "jet_unsub_E", &rj_unsub_e );
        tout -> Branch( "jet_E", &rj_e );
        tout -> Branch( "jet_phi", &rj_phi );
        tout -> Branch( "jet_eta", &rj_eta );
        tout -> Branch( "jet_matched_tjet_dR", &rj_tj_dr );
        tout -> Branch( "jet_matched_tjet_id", &rj_tj_id );
        tout -> Branch( "tjet_pT", &tj_pt );
        tout -> Branch( "tjet_eta", &tj_eta );
        tout -> Branch( "tjet_phi", &tj_phi );
        tout -> Branch( "tjet_near_rjet_dR", &tj_rj_dr );
        tout -> Branch( "tjet_near_rjet_id", &tj_rj_id );



        TH1D * h1_cent = new TH1D( "h_cent", "h_cent", 100, 0, 100 );
        TH1D * h1_sum_eT_all = new TH1D( "h1_sum_eT_all", "h1_sum_eT_all", 210, -100, 2000 );
        TH1D * h1_sum_eT_omit2 = new TH1D( "h_sumeT", "h_sumeT", 210, -100, 2000 );
        // TH3D * h3_sum_eT_all_recopT1_cent = new TH3D( "h3_sum_eT_all_recopT1_cent", "h3_sum_eT_all_recopT1_cent", 210, -100, 2000, 100, 0, 100, 
        std::cout << "Starting to loop over entries for file: " << infile << std::endl;
        int n_truth_jets_above5gev = 0, n_truth_jets = 0;
        int n_truth_jets_matched_above5gev = 0, n_truth_jets_matched = 0;
        int n_truth_jets_missed_above5gev = 0, n_truth_jets_missed = 0;
        int n_reco_pt1 = 0, n_reco_pt2 = 0;
        int n_reco_pt1_matched = 0, n_reco_pt1_missed = 0;
        int n_reco_pt2_matched = 0, n_reco_pt2_missed = 0;
        int n_accepted = 0;
        for ( int j = 0; j < nentries; ++j )
        {
            if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
            t -> GetEntry(j);
            
            int cent_bin = h1_cent -> FindBin( cent ) - 1;
           
            float tj_pt1 = -1;
            int tj_pt1_idx = -1;
            for ( size_t itjet = 0; itjet < tj_pt->size(); ++itjet )
            {
                if ( tj_pt->at(itjet) > tj_pt1 )
                {
                    tj_pt1 = tj_pt->at(itjet);
                    tj_pt1_idx = itjet;
                }
            }
            if ( tj_pt1 <= this_t_pt_min || tj_pt1 > this_t_pt_max || tj_pt1_idx < 0 )
            {
                continue;
            }

            n_accepted++;
            // find leading reco jet pT
            float rj_pt1 = -1, rj_pt2 = -1;
            int rj1_idx = -1, rj2_idx = -1;
            for ( size_t irjet = 0; irjet < rj_pt->size(); ++irjet )
            {
                if ( rj_e->at(irjet) <= 0 )
                {
                    continue;
                }
                if ( !AnaUtils::accept_jet_eta( rj_eta->at(irjet) , zvrtx , 0.3 ) )
                {
                    continue;
                }

                if ( rj_pt->at(irjet) > rj_pt1 )
                {
                    rj_pt2 = rj_pt1;
                    rj2_idx = rj1_idx;
                    rj_pt1 = rj_pt->at(irjet);
                    rj1_idx = irjet;
                }
                else if ( rj_pt->at(irjet) > rj_pt2 )
                {
                    rj_pt2 = rj_pt->at(irjet);
                    rj2_idx = irjet;
                }
            }
            if ( rj_pt1 <= this_r_pt_min || rj_pt1 > this_r_pt_max || rj1_idx < 0 )
            {
                continue;
            }


            tj_rj_dr.clear();
            tj_rj_id.clear();
            // match truth jets to reco jets
            for ( size_t itjet = 0; itjet < tj_pt->size(); ++itjet )
            {
                float min_dr = 0.3;
                float t_eta = tj_eta->at(itjet);
                float t_phi = tj_phi->at(itjet);
                float t_pt = tj_pt->at(itjet);
                int matched_rj_id = -1;
                for ( size_t irjet = 0; irjet < rj_pt->size(); ++irjet )
                {
                    float r_eta = rj_eta->at(irjet);
                    float r_phi = rj_phi->at(irjet);
                    float dR = AnaUtils::calc_dr( t_eta, t_phi, r_eta, r_phi );
                    if ( dR < min_dr )
                    {
                        min_dr = dR;
                        matched_rj_id = irjet;
                    }
                }
                tj_rj_dr.push_back( min_dr );
                tj_rj_id.push_back( static_cast<int>(matched_rj_id) );
                
                n_truth_jets++;
                if ( matched_rj_id >= 0 )
                {
                    n_truth_jets_matched++;
                }
                else
                {
                    n_truth_jets_missed++;
                }

                if ( t_pt > 5.0 )
                {
                    n_truth_jets_above5gev++;
                    if ( matched_rj_id >= 0 )
                    {
                        n_truth_jets_matched_above5gev++;
                    }
                    else
                    {
                        n_truth_jets_missed_above5gev++;
                    }
                }
            }

            rj_tj_dr.clear();
            rj_tj_id.clear();
            // match reco jets to truth jets
            for ( size_t irjet = 0; irjet < rj_pt->size(); ++irjet )
            {
                float min_dr = 0.3;
                float r_eta = rj_eta->at(irjet);
                float r_phi = rj_phi->at(irjet);
                float r_pt = rj_pt->at(irjet);
                int matched_tj_id = -1;
                for ( size_t itjet = 0; itjet < tj_pt->size(); ++itjet )
                {
                    float t_eta = tj_eta->at(itjet);
                    float t_phi = tj_phi->at(itjet);
                    float dR = AnaUtils::calc_dr( t_eta, t_phi, r_eta, r_phi );
                    if ( dR < min_dr )                    
                    {
                        min_dr = dR;
                        matched_tj_id = itjet;
                    }
                }
                rj_tj_dr.push_back( min_dr );
                rj_tj_id.push_back( static_cast<int>(matched_tj_id) );


                if ( irjet == rj1_idx )
                {
                    if ( matched_tj_id >= 0 )
                    {
                        n_reco_pt1_matched++;
                    }
                    else
                    {
                        n_reco_pt1_missed++;
                    }
                    n_reco_pt1++;
                }
                else if ( irjet == rj2_idx )
                {
                    if ( matched_tj_id >= 0 )
                    {
                        n_reco_pt2_matched++;
                    }
                    else
                    {
                        n_reco_pt2_missed++;
                    }
                    n_reco_pt2++;
                }

            }

            sum_eT_all = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
            sum_eT_omit2 = sum_eT_all;
            if ( rj1_idx >= 0 )
            {
                float sub_E1 = rj_e->at(rj1_idx)/cosh( rj_eta->at(rj1_idx) );
                sum_eT_omit2 -= sub_E1;
            }
            if ( rj2_idx >= 0 )
            {
                float sub_E2 = rj_e->at(rj2_idx)/cosh( rj_eta->at(rj2_idx) );
                sum_eT_omit2 -= sub_E2;
            }

            weight = this_weight;
            h1_cent -> Fill( cent , this_weight );
            h1_sum_eT_all -> Fill( sum_eT_all , this_weight );
            h1_sum_eT_omit2 -> Fill( sum_eT_omit2 , this_weight );
            
            
            tout -> Fill();

        }
        std::cout << "Finished processing file: " << infile << std::endl;
        std::cout << "Total entries: " << nentries << std::endl;
        std::cout << "Number of truth jets: " << n_truth_jets << " matched: " << n_truth_jets_matched << " missed: " << n_truth_jets_missed << std::endl;
        std::cout << "Number of truth jets above 5 GeV: " << n_truth_jets_above5gev << " matched: " << n_truth_jets_matched_above5gev << " missed: " << n_truth_jets_missed_above5gev << std::endl;
        std::cout << "Fraction of truth jets matched: " << n_truth_jets_matched / static_cast<double>(n_truth_jets) << std::endl;
        std::cout << "Fraction of truth jets above 5 GeV matched: " << n_truth_jets_matched_above5gev / static_cast<double>(n_truth_jets_above5gev) << std::endl;
        std::cout << "Number of reco jets with leading jet pT in range: " << n_reco_pt1 << " matched: " << n_reco_pt1_matched << " missed: " << n_reco_pt1_missed << std::endl;
        std::cout << "Number of reco jets with subleading jet pT in range: " << n_reco_pt2 << " matched: " << n_reco_pt2_matched << " missed: " << n_reco_pt2_missed << std::endl;
        std::cout << "Fraction of reco jets with leading jet pT in range matched: " << n_reco_pt1_matched / static_cast<double>(n_reco_pt1) << std::endl;
        std::cout << "Fraction of reco jets with subleading jet pT in range matched: " << n_reco_pt2_matched / static_cast<double>(n_reco_pt2) << std::endl;
        std::cout << "Accepted entries: " << n_accepted << " fraction accepted: " << n_accepted / static_cast<double>(nentries) << std::endl;
        fout -> cd();
        h1_cent -> Write();
        h1_sum_eT_all -> Write();
        h1_sum_eT_omit2 -> Write();
        tout -> Write();
        fout -> Close();
        fin -> Close();
        // update overall counters
        _n_truth_jets += n_truth_jets;
        _n_truth_jets_matched += n_truth_jets_matched;
        _n_truth_jets_missed += n_truth_jets_missed;
        _n_truth_jets_above5gev += n_truth_jets_above5gev;
        _n_truth_jets_matched_above5gev += n_truth_jets_matched_above5gev;
        _n_truth_jets_missed_above5gev += n_truth_jets_missed_above5gev;
        _n_reco_pt1 += n_reco_pt1;
        _n_reco_pt1_matched += n_reco_pt1_matched;
        _n_reco_pt1_missed += n_reco_pt1_missed;
        _n_reco_pt2 += n_reco_pt2;
        _n_reco_pt2_matched += n_reco_pt2_matched;
        _n_reco_pt2_missed += n_reco_pt2_missed;
        _n_accepted += n_accepted;
        std::cout << "Output saved to: " << outfile << std::endl;

    } // end loop over files
    std::cout << "All done." << std::endl;
    std::cout << "Overall summary:" << std::endl;
    std::cout << "Total truth jets: " << _n_truth_jets << " matched: " << _n_truth_jets_matched << " missed: " << _n_truth_jets_missed << std::endl;
    std::cout << "Total truth jets above 5 GeV: " << _n_truth_jets_above5gev << " matched: " << _n_truth_jets_matched_above5gev << " missed: " << _n_truth_jets_missed_above5gev << std::endl;
    std::cout << "Overall fraction of truth jets matched: " << _n_truth_jets_matched / static_cast<double>(_n_truth_jets) << std::endl;
    std::cout << "Overall fraction of truth jets above 5 GeV matched: " << _n_truth_jets_matched_above5gev / static_cast<double>(_n_truth_jets_above5gev) << std::endl;
    std::cout << "Total reco jets with leading jet pT in range: " << _n_reco_pt1 << " matched: " << _n_reco_pt1_matched << " missed: " << _n_reco_pt1_missed << std::endl;
    std::cout << "Total reco jets with subleading jet pT in range: " << _n_reco_pt2 << " matched: " << _n_reco_pt2_matched << " missed: " << _n_reco_pt2_missed << std::endl;
    std::cout << "Overall fraction of reco jets with leading jet pT in range matched: " << _n_reco_pt1_matched / static_cast<double>(_n_reco_pt1) << std::endl;
    std::cout << "Overall fraction of reco jets with subleading jet pT in range matched: " << _n_reco_pt2_matched / static_cast<double>(_n_reco_pt2) << std::endl;
    std::cout << "Overall fraction of entries accepted: " << _n_accepted / static_cast<double>(_n_total) << std::endl;

    gSystem -> Exec( Form("hadd -f -k  %s %s/%s*.root", mc_outfile.c_str(), outdir.c_str(), base.c_str() ) );

    return 0;
   
    
}

int runall_sim(const std::string & OUTDIR)
{
    merge_sim("scaled_v2", "full_run31", Form("%s/run31_scaled_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_scaled_plots", OUTDIR.c_str()) );
    merge_sim("matched_v2", "full_run31", Form("%s/run31_matched_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_matched_plots", OUTDIR.c_str()) );
    merge_sim("scaled", "full_run36", Form("%s/run36_scaled_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run36_scaled_plots", OUTDIR.c_str()) );
    merge_sim("matched", "full_run36", Form("%s/run36_matched_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run36_matched_plots", OUTDIR.c_str()) );

    // merge_sim("scaled", "full_run31_dr03", Form("%s/run31_dr03_scaled_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_dr03_scaled_plots", OUTDIR.c_str()) );
    // merge_sim("matched", "full_run31_dr03", Form("%s/run31_dr03_matched_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_dr03_matched_plots", OUTDIR.c_str()) );
    

    return 0;
}

int clean_dat( const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root", const std::string & outfile = "dr_04_grl_v4_pt1_25gev.root" )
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
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h1_sumeT[i] = new TH1D( Form("h1_sumeT_cent%d", i), Form("h1_sumeT_cent%d", i), 210, -100, 2000 );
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
        if ( pt1 < PT1_THRES )
        {
            continue;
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
    TH1D * h1_sumeT_dat = nullptr;
    {
        auto fin_data = TFile::Open( data_file.c_str(), "READ" );
        if ( !fin_data || !fin_data -> IsOpen() ) { std::cerr << "Error: Could not open data file: " << data_file << std::endl; return -1; }
        h1_cent_dat = (TH1D*)fin_data -> Get( Form("h1_cent_data") );
        h1_sumeT_dat = (TH1D*)fin_data -> Get( Form("h1_sumeT_data") );
        if ( !h1_cent_dat || !h1_sumeT_dat ) { std::cerr << "Error: Could not find histograms in data file: " << data_file << std::endl; return -1; }
        h1_cent_dat -> SetDirectory(0);
        h1_sumeT_dat -> SetDirectory(0);
        fin_data -> Close();

    }
    if ( !h1_cent_dat || !h1_sumeT_dat ) { std::cerr << "Error: Data histograms not available." << std::endl; return -1; }
    std::cout << "Successfully loaded data histograms." << std::endl;

    // normalize the histograms to get weights
    h1_sumeT_dat -> Scale( 1.0 / h1_sumeT_dat -> Integral() );
    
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

    double weight_sim = 1.0;
    double weight_samp = 1.0;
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

    TH1D * h1_weights = (TH1D*)h1_sumeT_dat -> Clone("h1_weights");
    h1_weights -> SetDirectory(0);
    h1_weights -> Divide( h1_sumeT_sim );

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
    h1_weights -> Write();
    tout -> Write();
    fout -> Close();
    fin_sim -> Close();
    std::cout << "All done." << std::endl;
    
    return 0;
}

int make_weights( const std::string & OUTDIR = "rootfiles_v4", const float DR = 0.4f )
{

    std::cout << "Starting to make weights..." << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", OUTDIR.c_str()) );

    
    std::vector< std::string > sim_files = {};
    std::vector< std::string > data_files = {};
    if ( DR == 0.4f )  
    {   
        if ( true )
        {
            merge_sim("scaled_march24_flow0_matched", "full_run31", Form("%s/run31_scaled_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_scaled_plots", OUTDIR.c_str()) );
            // merge_sim("march17_matched", "full_run31", Form("%s/run31_matched_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_matched_plots", OUTDIR.c_str()) );
            // merge_sim("scaled_march17_matched", "full_run36", Form("%s/run36_scaled_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run36_scaled_plots", OUTDIR.c_str()) );
            // merge_sim("march17_matched", "full_run36", Form("%s/run36_matched_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run36_matched_plots", OUTDIR.c_str()) );
        }
        if ( false ) 
        { 
            clean_dat( "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root", Form("%s/dr_04_grl_v4_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ) ); 
        }
        sim_files = {
            Form("%s/run31_scaled_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ),
            Form("%s/run31_matched_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ),
            // Form("%s/run36_scaled_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ),
            // Form("%s/run36_matched_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES )
        };
        data_files = {
            Form("%s/dr_04_grl_v4_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES )
        };  
    }
    
    if ( DR == 0.3f )
    {  
        if ( true )
        {
            merge_sim("scaled", "full_run31_dr03", Form("%s/run31_dr03_scaled_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_dr03_scaled_plots", OUTDIR.c_str()) );
            merge_sim("matched", "full_run31_dr03", Form("%s/run31_dr03_matched_pt1_%dgev.root", OUTDIR.c_str(),(int)PT1_THRES ) , Form("%s/run31_dr03_matched_plots", OUTDIR.c_str()) );
        }
        if ( true ) 
        { 
            clean_dat( "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_03_grl_v2.root", Form("%s/dr_03_grl_v2_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ) ); 
        }
        sim_files = {
            Form("%s/run31_dr03_scaled_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ),
            Form("%s/run31_dr03_matched_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES ),
        };
        data_files = {
            Form("%s/dr_03_grl_v2_pt1_%dgev.root", OUTDIR.c_str(), (int)PT1_THRES )
        };
    }
  
    
    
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