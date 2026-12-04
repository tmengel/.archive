#ifndef __MAKE_WEIGHTS_C__
#define __MAKE_WEIGHTS_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const double PT1_BINS[] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 };
const int NPT1_BINS = sizeof(PT1_BINS) / sizeof(double) - 1;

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

    const std::string & indir  = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v2/";
    const std::vector< std::string > mc_infiles = {
        Form("%s/%s_jet10_%s.root", indir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet20_%s.root", indir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet30_%s.root", indir.c_str(), base.c_str(), type.c_str()),
    };
    const std::vector< double > weights { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
    const std::vector< double > t_pt_min = { 10, 20, 30 };
    const std::vector< double > t_pt_max = { 20, 30, 200 };

    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    const std::vector< std::string > outfiles = {
        Form("%s/%s_jet10_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet20_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
        Form("%s/%s_jet30_%s.root", outdir.c_str(), base.c_str(), type.c_str()),
    };

    std::cout << "Starting to merge simulation files..." << std::endl;
    for ( size_t ifile = 0; ifile < mc_infiles.size(); ++ifile )
    {
        const std::string & infile = mc_infiles[ifile];
        auto fin = TFile::Open( infile.c_str(), "READ" );
        if ( !fin || !fin -> IsOpen() )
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
        if ( nentries < 1 )        {
            std::cerr << "Error: No entries in TTree in file: " << infile << std::endl;
            return -1;
        }
        t -> SetBranchStatus("*", false); // disable all branches

        double this_weight = weights[ifile] /static_cast<double>( nentries );
        double this_t_pt_min = t_pt_min[ifile];
        double this_t_pt_max = t_pt_max[ifile];
        std::cout << "Processing file: " << infile << std::endl;
        std::cout << "Entries: " << nentries << std::endl;
        std::cout << "Weight: " << this_weight << std::endl;
        std::cout << "Truth jet pT range: [" << this_t_pt_min << ", " << this_t_pt_max << "]" << std::endl;
        
        int cent = -1;
        float zvrtx = 0, psi2 = 0, sumeT_cemc = 0, sumeT_hcalin = 0, sumeT_hcalout = 0;
        std::vector< float > * tjet_pT = 0;
        std::vector< float > * tjet_eta = 0;
        std::vector< float > * tjet_phi = 0;
        std::vector< float > * rjet_e = 0;
        std::vector< float > * rjet_pT = 0;
        std::vector< float > * rjet_eta = 0;
        std::vector< float > * rjet_phi = 0;
        std::vector< float > * rjet_unsub_pT = 0;
        std::vector< float > * rjet_unsub_E = 0;
        std::vector< float > * rjet_tjet_id = 0;
        
        {
            t -> SetBranchStatus("zvrtx", true);
            t -> SetBranchStatus("psi2", true);
            t -> SetBranchStatus("sumeT_cemc", true);
            t -> SetBranchStatus("sumeT_hcalin", true);
            t -> SetBranchStatus("sumeT_hcalout", true);
            t -> SetBranchStatus("cent", true);
            
            t -> SetBranchStatus("tj_pt", true);
            t -> SetBranchStatus("tj_eta", true);
            t -> SetBranchStatus("tj_phi", true);
            
            t -> SetBranchStatus("rj_e", true);
            t -> SetBranchStatus("rj_pt", true);
            t -> SetBranchStatus("rj_eta", true);
            t -> SetBranchStatus("rj_phi", true);
            t -> SetBranchStatus("rj_unsub_pt", true);
            t -> SetBranchStatus("rj_unsub_e", true);
            t -> SetBranchStatus("rj_tj_id", true);

            t -> SetBranchAddress("zvrtx", &zvrtx);
            t -> SetBranchAddress("psi2", &psi2);
            t -> SetBranchAddress("sumeT_cemc", &sumeT_cemc);
            t -> SetBranchAddress("sumeT_hcalin", &sumeT_hcalin);
            t -> SetBranchAddress("sumeT_hcalout", &sumeT_hcalout);
            t -> SetBranchAddress("cent", &cent);

            t -> SetBranchAddress("tj_pt", &tjet_pT);
            t -> SetBranchAddress("tj_eta", &tjet_eta);
            t -> SetBranchAddress("tj_phi", &tjet_phi);
            
            t -> SetBranchAddress("rj_e", &rjet_e);
            t -> SetBranchAddress("rj_pt", &rjet_pT);
            t -> SetBranchAddress("rj_eta", &rjet_eta);
            t -> SetBranchAddress("rj_phi", &rjet_phi);
            t -> SetBranchAddress("rj_unsub_pt", &rjet_unsub_pT);
            t -> SetBranchAddress("rj_unsub_e", &rjet_unsub_E);
            t -> SetBranchAddress("rj_tj_id", &rjet_tjet_id);

        } 
        std::cout << "Successfully set up branches for file: " << infile << " number of entries: " << nentries << std::endl;

        
        TH1D * h1_cent[NPT1_BINS];
        TH1D * h1_sumeT[NPT1_BINS];
        TH1D * h1_sumeT_omit2[NPT1_BINS];
        for ( int j = 0; j < NPT1_BINS; ++j )
        {
            h1_cent[j] = new TH1D( Form("h1_cent_pt1%d", j), Form("h1_cent_pt1%d", j), NCENT_BINS, CENT_BINS );
            h1_sumeT[j] = new TH1D( Form("h1_sumeT_pt1%d", j), Form("h1_sumeT_pt1%d", j), 210, -100, 2000 );
            h1_sumeT_omit2[j] = new TH1D( Form("h1_sumeT_omit2_pt1%d", j), Form("h1_sumeT_omit2_pt1%d", j), 210, -100, 2000 );
        }
        auto h1_cent_sim = new TH1D( "h1_cent_sim", "h1_cent_sim", NCENT_BINS, CENT_BINS );
        auto h1_pt1_sim = new TH1D( "h1_pt1_sim", "h1_pt1_sim", NPT1_BINS, PT1_BINS );
        auto h1_sumeT_sim = new TH1D( "h1_sumeT_sim", "h1_sumeT_sim", 210, -100, 2000 );
        auto h1_sumeT_omit2_sim = new TH1D( "h1_sumeT_omit2_sim", "h1_sumeT_omit2_sim", 210, -100, 2000 );

        const std::string & outfile = outfiles[ifile];
        
        auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
        auto tout = new TTree("T","T");

        double weight = this_weight;
        float sum_eT_all = 0, sum_eT_omit2 = 0;
        int icent_bin = -1, ipt1_bin = -1, ipt2_bin = -1;
        tout -> Branch( "weight", &weight, "weight/D" );
        tout -> Branch( "cent", &cent, "cent/I" );
        tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
        tout -> Branch( "psi2", &psi2, "psi2/F" );
        tout -> Branch( "icent_bin", &icent_bin, "icent_bin/I" );
        tout -> Branch( "ipt1_bin", &ipt1_bin, "ipt1_bin/I" );
        tout -> Branch( "ipt2_bin", &ipt2_bin, "ipt2_bin/I" );
        tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
        tout -> Branch( "sum_eT_omit2", &sum_eT_omit2, "sum_eT_omit2/F" );
        tout -> Branch( "jet_pT", &rjet_pT );
        tout -> Branch( "jet_unsub_pT", &rjet_unsub_pT );
        tout -> Branch( "jet_unsub_E", &rjet_unsub_E );
        tout -> Branch( "jet_E", &rjet_e );
        tout -> Branch( "jet_phi", &rjet_phi );
        tout -> Branch( "jet_eta", &rjet_eta );
        tout -> Branch( "jet_matched_tjet_id", &rjet_tjet_id );
        tout -> Branch( "tjet_pT", &tjet_pT );
        tout -> Branch( "tjet_eta", &tjet_eta );
        tout -> Branch( "tjet_phi", &tjet_phi );

      
        std::cout << "Starting to loop over entries for file: " << infile << std::endl; 
        int naccepted = 0;
        for ( int j = 0; j < nentries; ++j )
        {
            if ( j % (nentries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << nentries << std::endl; }
           
            t -> GetEntry(j);
            icent_bin = h1_cent_sim -> FindBin( cent ) - 1;
            if ( icent_bin < 0 || icent_bin >= NCENT_BINS )        
            {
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
            
            if ( pt1_idx < 0 )
            {
                continue;
            }
            
            ipt1_bin = h1_pt1_sim -> FindBin( pt1 ) - 1;
            if ( ipt1_bin < 0 || ipt1_bin >= NPT1_BINS )
            {
                continue;
            }
            ipt2_bin = h1_pt1_sim -> FindBin( pt2 ) - 1;
            
            sum_eT_all = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
            sum_eT_omit2  = sumeT_cemc + sumeT_hcalin + sumeT_hcalout;
            if ( OMIT_LEAD2_RECO && pt1_idx >= 0 )
            {
                float sub_E1 = rjet_e->at(pt1_idx)/cosh( rjet_eta->at(pt1_idx) );
                float sub_E2 = 0;
                if ( pt2_idx >= 0 )
                {
                    sub_E2 = rjet_e->at(pt2_idx)/cosh( rjet_eta->at(pt2_idx) );
                }
                sum_eT_omit2 -= (sub_E1 + sub_E2);
            }

            h1_cent[ipt1_bin] -> Fill( cent , this_weight );
            h1_sumeT[ipt1_bin] -> Fill( sum_eT_all , this_weight );
            h1_sumeT_omit2[ipt1_bin] -> Fill( sum_eT_omit2 , this_weight );
            h1_cent_sim -> Fill( cent , this_weight );
            h1_pt1_sim -> Fill( pt1 , this_weight );
            h1_sumeT_sim -> Fill( sum_eT_all , this_weight );
            h1_sumeT_omit2_sim -> Fill( sum_eT_omit2 , this_weight );

            weight = this_weight;
            naccepted++;

            tout -> Fill();

        }
        
        std::cout << "Finished processing file: " << infile << std::endl;
        std::cout << "Total entries: " << nentries << std::endl;
        std::cout << "Accepted entries: " << naccepted << std::endl;
        
        fout -> cd();
        for ( int j = 0; j < NPT1_BINS; ++j )
        {
            h1_cent[j] -> Write();
            h1_sumeT[j] -> Write();
            h1_sumeT_omit2[j] -> Write();
        }
        h1_cent_sim -> Write();
        h1_pt1_sim -> Write();
        h1_sumeT_sim -> Write();
        h1_sumeT_omit2_sim -> Write();
        tout -> Write();
        fout -> Close();
        fin -> Close();
        std::cout << "Output saved to: " << outfile << std::endl;

    } // end loop over files
    std::cout << "All done." << std::endl;

    gSystem -> Exec( Form("hadd -f -k  %s %s/%s*.root", mc_outfile.c_str(), outdir.c_str(), base.c_str() ) );

    return 0;
   
    
}

int bin_data( const std::string & data_file, const std::string & out_file )
{
    std::cout << "Starting to clean data..." << std::endl;
    auto fin_data = TFile::Open( data_file.c_str(), "READ" );
    if ( !fin_data || !fin_data -> IsOpen() ) { std::cerr << "Error: Could not open data file: " << data_file << std::endl; return -1; }
    auto t_data = (TTree*)fin_data -> Get("T");
    if ( !t_data ) { std::cerr << "Error: Could not find T in data file: " << data_file << std::endl; return -1; }
    int cent = -1;
    float zvrtx = -999;
    float sum_eT_all = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_eta = 0;
    t_data -> SetBranchStatus("*", false); // disable all branches
    {
        t_data -> SetBranchStatus("cent", true);
        t_data -> SetBranchStatus("zvrtx", true);
        t_data -> SetBranchStatus("sum_eT_all", true);
        t_data -> SetBranchStatus("jet_pT", true);
        t_data -> SetBranchStatus("jet_E", true);
        t_data -> SetBranchStatus("jet_phi", true);
        t_data -> SetBranchStatus("jet_eta", true);

        t_data -> SetBranchAddress("cent", &cent);
        t_data -> SetBranchAddress("zvrtx", &zvrtx);
        t_data -> SetBranchAddress("sum_eT_all", &sum_eT_all);
        t_data -> SetBranchAddress("jet_pT", &jet_pT);
        t_data -> SetBranchAddress("jet_E", &jet_E);
        t_data -> SetBranchAddress("jet_phi", &jet_phi);
        t_data -> SetBranchAddress("jet_eta", &jet_eta);
    }
    std::cout << "Successfully set up branches for data file: " << data_file << " number of entries: " << t_data -> GetEntries() << std::endl;

    TH1D * h1_cent[NCENT_BINS][NPT1_BINS];
    TH1D * h1_sumeT[NCENT_BINS][NPT1_BINS];
    TH1D * h1_sumeT_omit2[NCENT_BINS][NPT1_BINS];
    for ( int i = 0; i < NCENT_BINS; ++ i )
    {
        for ( int j = 0; j < NPT1_BINS; ++j )
        {
            h1_cent[i][j] = new TH1D( Form("h_cent_c%d_pt1%d", i, j), Form("h_cent_c%d_pt1%d", i, j), 100, 0, 100 );
            h1_sumeT[i][j] = new TH1D( Form("h_sumeT_c%d_pt1%d", i, j), Form("h_sumeT_c%d_pt1%d", i, j), 210, -100, 2000 );
            h1_sumeT_omit2[i][j] = new TH1D( Form("h_sumeT_omit2_c%d_pt1%d", i, j), Form("h_sumeT_omit2_c%d_pt1%d", i, j), 210, -100, 2000 );
        }
    }
    auto h1_cent_dat = new TH1D( "h1_cent_data", "h1_cent_data", NCENT_BINS, CENT_BINS );
    auto h1_pt1_dat = new TH1D( "h1_pt1_data", "h1_pt1_data", NPT1_BINS, PT1_BINS );
   
    
    double weight = 1.0;
    float sum_eT_omit2 = 0;
    std::vector< float > jet_pT_acc {};
    std::vector< float > jet_E_acc {};
    std::vector< float > jet_phi_acc {};
    std::vector< float > jet_eta_acc {};
    int icent_bin = -1;
    int ipt1_bin = -1;
    int ipt2_bin = -1;
    auto fout = TFile::Open( out_file.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");
    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "cent", &cent, "cent/I" );
    tout -> Branch( "ipt1_bin", &ipt1_bin, "ipt1_bin/I" );
    tout -> Branch( "ipt2_bin", &ipt2_bin, "ipt2_bin/I" );
    tout -> Branch( "icent_bin", &icent_bin, "icent_bin/I" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
    tout -> Branch( "sum_eT_omit2", &sum_eT_omit2, "sum_eT_omit2/F" );
    tout -> Branch( "jet_pT", &jet_pT_acc );
    tout -> Branch( "jet_E", &jet_E_acc );
    tout -> Branch( "jet_phi", &jet_phi_acc );
    tout -> Branch( "jet_eta", &jet_eta_acc );
    std::cout << "Starting to loop over data entries..." << std::endl;

    int n_data_entries = t_data -> GetEntries();
    for ( int j = 0; j < n_data_entries; ++j )
    {
        if ( j % (n_data_entries / 10) == 0 ) { std::cout << "Processing entry " << j << " / " << n_data_entries << std::endl; }
        
        t_data -> GetEntry(j);
        if ( std::abs(zvrtx) > 100 )
        {
            continue;
        }

        icent_bin = h1_cent_dat -> FindBin( cent ) - 1;
        if ( icent_bin < 0 || icent_bin >= NCENT_BINS )
        {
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
            if ( jet_pT->at(ijet) < PT1_BINS[0] )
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

        if ( pt1_idx < 0 )
        {
            continue;
        }
        
        ipt1_bin = h1_pt1_dat -> FindBin( pt1 ) - 1;
        if ( ipt1_bin < 0 || ipt1_bin >= NPT1_BINS )
        {
            continue;
        }
        ipt2_bin = h1_pt1_dat -> FindBin( pt2 ) - 1;


        sum_eT_omit2 = sum_eT_all;
        if ( OMIT_LEAD2_RECO && pt1_idx >= 0 )
        {
            float sub_E1 = jet_E->at(pt1_idx)/cosh( jet_eta->at(pt1_idx) );
            float sub_E2 = 0;
            if ( pt2_idx >= 0 )
            {
                sub_E2 = jet_E->at(pt2_idx)/cosh( jet_eta->at(pt2_idx) );
            }
            sum_eT_omit2 -= (sub_E1 + sub_E2);
        }

        h1_cent[icent_bin][ipt1_bin] -> Fill( cent , weight );
        h1_sumeT[icent_bin][ipt1_bin] -> Fill( sum_eT_all , weight );
        h1_sumeT_omit2[icent_bin][ipt1_bin] -> Fill( sum_eT_omit2 , weight );

        // clear accepted jet vectors
        jet_pT_acc.clear();
        jet_E_acc.clear();
        jet_phi_acc.clear();
        jet_eta_acc.clear();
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
            if ( jet_pT->at(ijet) < PT1_BINS[0] )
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
            jet_E_acc.push_back( jet_E->at(ijet) );
            jet_phi_acc.push_back( jet_phi->at(ijet) );
            jet_eta_acc.push_back( jet_eta->at(ijet) );
        }

        h1_cent_dat -> Fill( cent );
        h1_pt1_dat -> Fill( pt1 );


        weight = 1.0; // always 1 for data
        tout -> Fill();

    }


    std::cout << "Finished processing data entries. Output saved to: " << out_file << std::endl;
    fout -> cd();
    for ( int i = 0; i < NCENT_BINS; ++ i )
    {
        for ( int j = 0; j < NPT1_BINS; ++j )
        {
            h1_cent[i][j] -> Write();
            h1_sumeT[i][j] -> Write();
            h1_sumeT_omit2[i][j] -> Write();
        }
    }
    h1_cent_dat -> Write();
    h1_pt1_dat -> Write();
    tout -> Write();
    fout -> Close();
    fin_data -> Close();
    std::cout << "All done." << std::endl;

    return 0;
}

int bin_mc( const std::string & sim_file , const std::string & data_file, const std::string & out_dir )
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
    TH1D * h1_sumeT_omit2_dat = nullptr;
    {
        auto fin_data = TFile::Open( data_file.c_str(), "READ" );
        if ( !fin_data || !fin_data -> IsOpen() ) { std::cerr << "Error: Could not open data file: " << data_file << std::endl; return -1; }
        h1_cent_dat = (TH1D*)fin_data -> Get( Form("h1_cent_data") );
        h1_sumeT_dat = (TH1D*)fin_data -> Get( Form("h1_sumeT_data") );
        h1_sumeT_omit2_dat = (TH1D*)fin_data -> Get( Form("h1_sumeT_omit2_data") );
        if ( !h1_cent_dat || !h1_sumeT_dat || !h1_sumeT_omit2_dat ) { std::cerr << "Error: Could not find histograms in data file: " << data_file << std::endl; return -1; }
        h1_cent_dat -> SetDirectory(0);
        h1_sumeT_dat -> SetDirectory(0);
        h1_sumeT_omit2_dat -> SetDirectory(0);
        fin_data -> Close();

    }
    if ( !h1_cent_dat || !h1_sumeT_dat || !h1_sumeT_omit2_dat  ) { std::cerr << "Error: Data histograms not available." << std::endl; return -1; }
    std::cout << "Successfully loaded data histograms." << std::endl;

    // normalize the histograms to get weights
    h1_sumeT_dat -> Scale( 1.0 / h1_sumeT_dat -> Integral() );
    h1_sumeT_omit2_dat -> Scale( 1.0 / h1_sumeT_omit2_dat -> Integral() );
    
    // initialize t_sim
    double weight_sim = 1.0;
    float zvrtx_sim = 0, psi2_sim = 0, sumeT_all_sim = 0, sumeT_omit2_sim = 0;
    int cent_sim = -1;
    std::vector< float > * tjet_pT_sim = 0;
    std::vector< float > * tjet_eta_sim = 0;
    std::vector< float > * tjet_phi_sim = 0;
    std::vector< float > * rjet_pT_sim = 0;
    std::vector< float > * rjet_eta_sim = 0;
    std::vector< float > * rjet_phi_sim = 0;
    std::vector< float > * rjet_unsub_pT_sim = 0;
    std::vector< float > * rjet_unsub_E_sim = 0;
    std::vector< float > * rjet_E_sim = 0;
    std::vector< float > * rjet_tjet_id_sim = 0;
    t_sim -> SetBranchStatus("*", false); // disable all branches
    {
        t_sim -> SetBranchStatus("weight", true);
        t_sim -> SetBranchStatus("zvrtx", true);
        t_sim -> SetBranchStatus("sum_eT_omit2", true);
        t_sim -> SetBranchStatus("sum_eT_all", true);  
        t_sim -> SetBranchStatus("psi2", true);  
        t_sim -> SetBranchStatus("cent", true);
        t_sim -> SetBranchStatus("tjet_pT", true);
        t_sim -> SetBranchStatus("tjet_eta", true);
        t_sim -> SetBranchStatus("tjet_phi", true);
        t_sim -> SetBranchStatus("jet_pT", true);
        t_sim -> SetBranchStatus("jet_eta", true);
        t_sim -> SetBranchStatus("jet_phi", true);
        t_sim -> SetBranchStatus("jet_unsub_pT", true);
        t_sim -> SetBranchStatus("jet_unsub_E", true);
        t_sim -> SetBranchStatus("jet_E", true);
        t_sim -> SetBranchStatus("jet_matched_tjet_id", true);
        t_sim -> SetBranchAddress("weight", &weight_sim);
        t_sim -> SetBranchAddress("zvrtx", &zvrtx_sim);
        t_sim -> SetBranchAddress("psi2", &psi2_sim);
        t_sim -> SetBranchAddress("sum_eT_all", &sumeT_all_sim );
        t_sim -> SetBranchAddress("sum_eT_omit2", &sumeT_omit2_sim );
        t_sim -> SetBranchAddress("cent", &cent_sim);
        t_sim -> SetBranchAddress("tjet_pT", &tjet_pT_sim);
        t_sim -> SetBranchAddress("tjet_eta", &tjet_eta_sim);
        t_sim -> SetBranchAddress("tjet_phi", &tjet_phi_sim);
        t_sim -> SetBranchAddress("jet_pT", &rjet_pT_sim);
        t_sim -> SetBranchAddress("jet_eta", &rjet_eta_sim);
        t_sim -> SetBranchAddress("jet_phi", &rjet_phi_sim);
        t_sim -> SetBranchAddress("jet_unsub_pT", &rjet_unsub_pT_sim);
        t_sim -> SetBranchAddress("jet_unsub_E", &rjet_unsub_E_sim);
        t_sim -> SetBranchAddress("jet_E", &rjet_E_sim);
        t_sim -> SetBranchAddress("jet_matched_tjet_id", &rjet_tjet_id_sim);
    }
    int n_sim_entries = t_sim -> GetEntries();
    std::cout << "Successfully set up branches for simulation file: " << sim_file << " number of entries: " << t_sim -> GetEntries() << std::endl;
    auto h1_cent_sim = (TH1D*) fin_sim -> Get( Form("h1_cent") );
    auto h1_sumeT_sim = (TH1D*) fin_sim -> Get( Form("h1_sumeT") );
    auto h1_sumeT_omit2_sim = (TH1D*) fin_sim -> Get( Form("h1_sumeT_omit2") );
    if ( !h1_cent_sim || !h1_sumeT_sim || !h1_sumeT_omit2_sim ) { std::cerr << "Error: Could not find histograms in simulation file: " << sim_file << std::endl; return -1; }
    h1_cent_sim -> SetDirectory(0);
    h1_sumeT_sim -> SetDirectory(0);
    h1_sumeT_omit2_sim -> SetDirectory(0);

    double weight_samp = 1.0;
    std::vector< float > jet_pT_acc {};
    std::vector< float > jet_unsub_pT_acc {};
    std::vector< float > jet_unsub_E_acc {};
    std::vector< float > jet_E_acc {};
    std::vector< float > jet_phi_acc {};
    std::vector< float > jet_eta_acc {};
    std::vector< int >   jet_tj_id_acc {};

    std::vector< float > tjet_pT{};
    std::vector< float > tjet_eta{};
    std::vector< float > tjet_phi{};
    auto fout = TFile::Open( out_file.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");
    tout -> Branch( "weight", &weight_sim, "weight/D" );
    tout -> Branch( "weight_samp", &weight_samp, "weight_samp/D" );
    tout -> Branch( "cent", &cent_sim, "cent/I" );
    tout -> Branch( "psi2", &psi2_sim, "psi2/F" );
    tout -> Branch( "zvrtx", &zvrtx_sim, "zvrtx/F" );
    tout -> Branch( "sum_eT_all", &sum_eT_all_sim, "sum_eT_all/F" );
    tout -> Branch( "sum_eT_omit2", &sumeT_omit2_sim, "sum_eT_omit2/F" );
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

        h1_cent_sim -> Fill( cent_sim, w_sim );
        h1_sumeT_sim -> Fill( sum_eT_all_sim, w_sim );
        h1_sumeT_omit2_sim -> Fill( sumeT_sim, w_sim );

    } 

    // normalize the simulation sumeT histogram to get weights
    h1_sumeT_sim -> Scale( 1.0 / h1_sumeT_sim -> Integral() );
    h1_sumeT_omit2_sim -> Scale( 1.0 / h1_sumeT_omit2_sim -> Integral() );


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
            jet_tj_id_acc.push_back( rjet_tjet_id_sim->at(ijet) );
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

int tjet( const std::string & OUTDIR = "rootfiles_tjet_binned" )
{

    std::cout << "Starting to make weights..." << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", OUTDIR.c_str()) );

    
    std::vector< std::string > sim_files = {};
    std::vector< std::string > data_files = {};
    if ( true )
    {
        merge_sim("scaled_march17_matched", "full_run31", Form("%s/run31_scaled_pt1.root", OUTDIR.c_str()) , Form("%s/run31_scaled_plots", OUTDIR.c_str()) );
        merge_sim("march17_matched", "full_run31", Form("%s/run31_matched_pt1.root", OUTDIR.c_str()) , Form("%s/run31_matched_plots", OUTDIR.c_str()) );
        // bin_data( "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root", Form("%s/dr_04_grl_v4_pt1.root", OUTDIR.c_str()) ); 
    }
 
    return 0;
    
}


#endif // __MAKE_WEIGHTS_C__