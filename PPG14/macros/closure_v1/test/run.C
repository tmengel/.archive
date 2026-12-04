#ifndef __RUN_C__
#define __RUN_C__
#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <algorithm>
#include <iostream>
#include <vector>

R__LOAD_LIBRARY( libmyana.so )

inline const double get_weight( const int pthat , const int nevents_gen ) {
    const std::vector< double > k_weights  =  { 3.997e+06 , 6.218e+04 , 2.502e+03 }; //{ 3.997e+06, 64964.1, 2668.8 };
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    // return ( k_weights.at(pthat_idx) / 3000000.0 );
    return ( k_weights.at(pthat_idx) / static_cast<double>(nevents_gen) );
}

inline const std::pair<double, double> get_pt_cuts( const int jetR, const int pthat ) {
    int jetr_idx = jetR - 2;
    int pthat_idx = static_cast<int>(pthat / 10) - 1;
    const std::vector< std::vector< double > > k_ptbounds =  { { 10, 20, 30, 60 }, { 10, 21, 32, 60 }, { 10, 21, 32, 60 } }; //{ { 10, 20.0136, 30.1734, 60 }, { 10, 20.95, 31.5259, 60 }, { 10, 21.0217, 32.1504, 60 } };
    return std::make_pair( k_ptbounds.at(jetr_idx).at(pthat_idx), k_ptbounds.at(jetr_idx).at(pthat_idx + 1) );
}

inline int run_dmc( const std::string & infile , const std::string & outfile ) {

    std::cout << "Starting run_dmc() with infile: " << infile << std::endl;

    auto fin = TFile::Open( infile.c_str(), "READ" );
    auto t = (TTree*)fin->Get("T");
    auto nentries = t -> GetEntries();
    t -> SetBranchStatus("*", false); 

    std::cout << "Found " << nentries << " entries." << std::endl;

    const bool has_truth_info = ( t -> GetBranch("tj_pt") != nullptr );

    int pthat = -1, jetr = -1, cent = -1;
    float zvrtx = 0, psi2 = 0, sum_eT_all = 0, sum_eT_omit2 = 0;

    std::vector< float > * rj_e = nullptr;
    std::vector< float > * rj_pt = nullptr;
    std::vector< float > * rj_eta = nullptr;
    std::vector< float > * rj_phi = nullptr;
    std::vector< float > * rj_unsub_pt = nullptr;
    std::vector< float > * rj_unsub_e = nullptr;
    std::vector< float > * tj_e = nullptr;
    std::vector< float > * tj_pt = nullptr;
    std::vector< float > * tj_eta = nullptr;
    std::vector< float > * tj_phi = nullptr;

    if ( t ) { 
        t -> SetBranchStatus("zvrtx", true);
        t -> SetBranchStatus("cent", true);
        t -> SetBranchStatus("sum_eT_all", true);
        t -> SetBranchAddress("zvrtx", &zvrtx);
        t -> SetBranchAddress("cent", &cent);
        t -> SetBranchAddress("sum_eT_all", &sum_eT_all);

        if ( has_truth_info )  {

            t -> SetBranchStatus("pthat", true);
            t -> SetBranchAddress("pthat", &pthat);
            t -> SetBranchStatus("jetR", true);
            t -> SetBranchAddress("jetR", &jetr);
            t -> SetBranchStatus("psi2", true);
            t -> SetBranchAddress("psi2", &psi2);
            
            t->SetBranchStatus("rj_e", true);
            t->SetBranchAddress("rj_e", &rj_e);
            t->SetBranchStatus("rj_pt", true);
            t->SetBranchAddress("rj_pt", &rj_pt);
            t->SetBranchStatus("rj_eta", true);
            t->SetBranchAddress("rj_eta", &rj_eta);
            t->SetBranchStatus("rj_phi", true);
            t->SetBranchAddress("rj_phi", &rj_phi);
            t->SetBranchStatus("rj_raw_e", true);
            t->SetBranchAddress("rj_raw_e", &rj_unsub_e);
            t->SetBranchStatus("rj_raw_pt", true);
            t->SetBranchAddress("rj_raw_pt", &rj_unsub_pt);
        
            t->SetBranchStatus("tj_e", true);
            t->SetBranchAddress("tj_e", &tj_e);
            t->SetBranchStatus("tj_pt", true);
            t->SetBranchAddress("tj_pt", &tj_pt);
            t->SetBranchStatus("tj_eta", true);
            t->SetBranchAddress("tj_eta", &tj_eta);
            t->SetBranchStatus("tj_phi", true);
            t->SetBranchAddress("tj_phi", &tj_phi);

        } else {
            
            pthat = 0;
            jetr = 3; 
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
        }
    }    
    std::vector< int > n_events_each_pthat = {2364462,2443883,2588555};
    // if ( has_truth_info ) {
    //     for ( int entry = 0; entry < nentries; ++entry ) {
    //         t -> GetEntry( entry );
    //         if ( pthat == 10 ) n_events_each_pthat[0]++;
    //         else if ( pthat == 20 ) n_events_each_pthat[1]++;
    //         else if ( pthat == 30 ) n_events_each_pthat[2]++;
    //     }
    //     std::cout << "Number of events in each pthat bin: " << std::endl;
    //     std::cout << "pthat 10-20: " << n_events_each_pthat[0] << std::endl;
    //     std::cout << "pthat 20-30: " << n_events_each_pthat[1] << std::endl;
    //     std::cout << "pthat 30-60: " << n_events_each_pthat[2] << std::endl;
    // }
   
    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    auto tout = new TTree("T","T");
    double weight = 1.0;
    std::vector< float > r_pt {}, r_eta {}, r_phi {}, r_e {}, r_pt_un {}, r_e_un {};
    std::vector< float > t_pt {}, t_eta {}, t_phi {};
    std::vector< int > tr_match_idx {}, rt_match_idx {};
    if ( tout ) {
        tout -> Branch( "weight", &weight, "weight/D" );
        tout -> Branch( "pt_sample", &pthat, "pt_sample/I" );
        tout -> Branch( "cent", &cent, "cent/I" );
        tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
        tout -> Branch( "sum_eT_all", &sum_eT_all, "sum_eT_all/F" );
        tout -> Branch( "sum_eT_omit2", &sum_eT_omit2, "sum_eT_omit2/F" );    
        tout -> Branch( "r_pt", &r_pt );
        tout -> Branch( "r_eta", &r_eta );
        tout -> Branch( "r_phi", &r_phi );
        tout -> Branch( "r_e", &r_e );
        tout -> Branch( "r_pt_un", &r_pt_un );
        tout -> Branch( "r_e_un", &r_e_un );
        if ( has_truth_info ) {
            tout -> Branch( "psi2", &psi2, "psi2/F" );
            tout -> Branch( "rt_match_idx", &rt_match_idx );
            tout -> Branch( "t_pt", &t_pt );
            tout -> Branch( "t_eta", &t_eta );
            tout -> Branch( "t_phi", &t_phi );
            tout -> Branch( "tr_match_idx", &tr_match_idx );
        }
    } 

    auto clear_vecs = [&]() {
        r_pt.clear();
        r_eta.clear();
        r_phi.clear();
        r_e.clear();
        r_pt_un.clear();
        r_e_un.clear();
        t_pt.clear();
        t_eta.clear();
        t_phi.clear();
        tr_match_idx.clear();
        rt_match_idx.clear();
    };

    std::cout << "Finished setting output file and tree. Starting event loop..." << std::endl;
    for ( int entry = 0; entry < nentries; ++entry ) {
        if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
        t -> GetEntry( entry );

        clear_vecs();

        if ( std::abs( zvrtx ) > 60.0 ) continue;

        weight = 1.0;
       
        std::vector< std::pair< size_t, float > > acc_rj {};
        std::vector< std::pair< size_t, float > > acc_tj {};
        for ( size_t irj = 0; irj < rj_pt->size(); ++irj ) {
            if ( rj_pt->at(irj) < 8.0 ) continue;
            if ( rj_e->at(irj) <= 0 )   continue; 
            if ( !AnaUtils::accept_jet_eta( rj_eta->at(irj) , zvrtx , 0.3) )  continue; 
            acc_rj.push_back( std::make_pair( irj, rj_pt->at(irj) ) );
        }
        
        if ( has_truth_info ) {
            for ( size_t itj = 0; itj < tj_pt->size(); ++itj ) {
                if ( tj_pt->at(itj) < 1.0 ) continue;
                if ( !AnaUtils::accept_jet_eta( tj_eta->at(itj) , zvrtx , 0.3 ) ) continue;
                acc_tj.push_back( std::make_pair( itj, tj_pt->at(itj) ) );
            }
        }
        
        if ( acc_rj.size() == 0 ) continue; 
        if ( has_truth_info && acc_tj.size() == 0 ) continue;

        std::sort( acc_rj.begin(), acc_rj.end(), 
            []( const std::pair< size_t, float > & a, const std::pair< size_t, float > & b ) { return a.second > b.second; } 
        );
        std::sort( acc_tj.begin(), acc_tj.end(), 
            []( const std::pair< size_t, float > & a, const std::pair< size_t, float > & b ) { return a.second > b.second; } 
        );

        bool accept_event = true;
        if ( has_truth_info ) {
            if ( pthat != 10 && pthat != 20 && pthat != 30 ) {
                std::cout << "Warning: pthat value " << pthat << " is not in expected set {10, 20, 30}. Skipping event." << std::endl;
            }
            weight = get_weight( pthat , n_events_each_pthat[ (pthat/10) - 1 ] );
            auto pt_cuts = get_pt_cuts( jetr, pthat );
            if ( acc_tj[0].second < pt_cuts.first || acc_tj[0].second >= pt_cuts.second ) accept_event = false; 
        }
        if ( !accept_event ) continue;

        sum_eT_omit2 = sum_eT_all - ( rj_e->at( acc_rj[0].first ) / cosh( rj_eta->at( acc_rj[0].first ) ) );
        if ( acc_rj.size() > 1 )  sum_eT_omit2 -= ( rj_e->at( acc_rj[1].first ) / cosh( rj_eta->at( acc_rj[1].first ) ) );

        // fill output vectors
        for ( const auto & rj_info : acc_rj ) {
            size_t irj = rj_info.first;
            r_pt.push_back( rj_pt->at(irj) );
            r_eta.push_back( rj_eta->at(irj) );
            r_phi.push_back( rj_phi->at(irj) );
            r_e.push_back( rj_e->at(irj) );
            r_pt_un.push_back( rj_unsub_pt->at(irj) );
            r_e_un.push_back( rj_unsub_e->at(irj) );
        }
        for ( const auto & tj_info : acc_tj ) {
            size_t itj = tj_info.first;
            t_pt.push_back( tj_pt->at(itj) );
            t_eta.push_back( tj_eta->at(itj) );
            t_phi.push_back( tj_phi->at(itj) );
        }
        if ( has_truth_info ) {
            for ( const auto & tj_info : acc_tj ) {
                size_t itj = tj_info.first;
                int best_match_irj = -1;
                float best_match_dr = jetr * 0.1 * 0.75;
                for ( const auto & rj_info : acc_rj ) {
                    size_t irj = rj_info.first;
                    float dr = AnaUtils::calc_dr( tj_eta->at(itj), tj_phi->at(itj), rj_eta->at(irj), rj_phi->at(irj) );
                    if ( dr < best_match_dr ) {
                        best_match_dr = dr;
                        best_match_irj = irj;
                    }
                }
                tr_match_idx.push_back( best_match_irj );
            }
            for ( const auto & rj_info : acc_rj ) {
                size_t irj = rj_info.first;
                int best_match_itj = -1;
                float best_match_dr = jetr * 0.1 * 0.75;
                for ( const auto & tj_info : acc_tj ) {
                    size_t itj = tj_info.first;
                    float dr = AnaUtils::calc_dr( tj_eta->at(itj), tj_phi->at(itj), rj_eta->at(irj), rj_phi->at(irj) );
                    if ( dr < best_match_dr ) {
                        best_match_dr = dr;
                        best_match_itj = itj;
                    }
                }
                rt_match_idx.push_back( best_match_itj );
            }
        }


        tout -> Fill();
    }
    
    std::cout << "Finished event loop. Writing output..." << std::endl;
    fout -> cd();
    tout -> Write();
    fout -> Close();
    std::cout << "Done." << std::endl;
    

    return 0;
}

void gen_weights(
    const std::string& infile,
    const std::string& datfile,
    const std::string& outfile,
    const std::vector<int>& cent_bins,
    const std::vector<int>& pt1_bins,
    const std::string& var = "sum_eT_omit2"
) {
    std::cout << "Generating weights for variable " << var
              << " using infile: " << infile  
              << " and datfile: " << datfile 
    << std::endl;


    const int ncent = cent_bins.size() - 1;
    const int npt1  = pt1_bins.size() - 1;

    auto bin_cent = [cent_bins](int cent) {
        for (size_t i = 0; i + 1 < cent_bins.size(); ++i) {
            if (cent >= cent_bins[i] && cent < cent_bins[i + 1])  return static_cast<int>(i);
        }
        return -1;
    };

    auto bin_pt1 = [pt1_bins](float pt1) {
        for (size_t i = 0; i + 1 < pt1_bins.size(); ++i) {
            if (pt1 >= pt1_bins[i] && pt1 < pt1_bins[i + 1]) return static_cast<int>(i);
        }
        return -1;
    };

    // bool has_sum_et_omit2 = false;
    // {
    //     auto fin = TFile::Open(infile.c_str(), "READ");
    //     auto t = (TTree*)fin->Get("T");
    //     has_sum_eT_omit2 = (t->GetBranch("sum_eT_omit2") != nullptr);
    //     fin->Close();
    // }

    auto df = ROOT::RDataFrame("T", infile)
        .Alias("sum_eT_omit2", "sumeT_omit2")
        .Alias("sum_eT_all", "sumeT_all")
        .Filter("r_pt.size() > 0")
        .Define("pt1", "r_pt.at(0)")
        .Define("var", var)
        .Define("cent_bin", bin_cent, {"cent"})
        .Define("pt1_bin", bin_pt1, {"pt1"})
        .Filter("cent_bin != -1 && pt1_bin != -1");

    auto dfdat = ROOT::RDataFrame("T", datfile)
        .Alias("sumeT_omit2", "sum_eT_omit2")
        .Alias("sumeT_all", "sum_eT_all")    
        .Filter("r_pt.size() > 0")
        .Define("pt1", "r_pt.at(0)")
        .Define("var", var)
        .Define("cent_bin", bin_cent, {"cent"})
        .Define("pt1_bin", bin_pt1, {"pt1"})
        .Filter("cent_bin != -1 && pt1_bin != -1");

    const double sim_min  = *df.Min("var");
    const double sim_max  = *df.Max("var");
    const double data_min = *dfdat.Min("var");
    const double data_max = *dfdat.Max("var");

    const double xmin = -100.0; // std::min(sim_min, data_min);
    const double xmax = 2000.0; //std::max(sim_max, data_max);

    const auto ndata = *dfdat.Count();
    const double sigma = *dfdat.StdDev("var");

    // Scott-like binning, guarded
    double bin_width = 10.0; // 2.5 * sigma / std::cbrt(static_cast<double>(ndata));
    if (bin_width <= 0 || !std::isfinite(bin_width)) bin_width = (xmax - xmin) / 100.0;
    int nbins = static_cast<int>(std::ceil((xmax - xmin) / bin_width));
    nbins = std::max(nbins, 1);

    std::cout << "Range: [" << xmin << ", " << xmax << "]\n";
    std::cout << "Bin width: " << bin_width << ", nbins: " << nbins << std::endl;

    using HPtr = ROOT::RDF::RResultPtr<TH1D>;

    std::vector<std::vector<HPtr>> hdats(ncent, std::vector<HPtr>(npt1));
    std::vector<HPtr> hsims(npt1);
    std::vector<std::vector<HPtr>> hdats_debug(ncent, std::vector<HPtr>(npt1));
    std::vector<HPtr> hsims_debug(npt1);

    for (int icent = 0; icent < ncent; ++icent) {
        for (int ipt1 = 0; ipt1 < npt1; ++ipt1) {
            hdats[icent][ipt1] =
                dfdat.Filter(
                    [icent, ipt1](int cb, int pb) {
                        return cb == icent && pb >= ipt1;
                    },
                    {"cent_bin", "pt1_bin"}
                )
                .Histo1D(
                    {
                        Form("hd_%d_%d", icent, ipt1),
                        Form("Data;%s;Entries", var.c_str()),
                        nbins, xmin, xmax
                    },
                    // "var"
                    Form("%s", var.c_str())
                );
            hdats_debug[icent][ipt1] =
                dfdat.Filter(
                    [icent, ipt1](int cb, int pb) {
                        return cb == icent && pb >= ipt1;
                    },
                    {"cent_bin", "pt1_bin"}
                )
                .Histo1D(
                    {
                        Form("hd_debug_%d_%d", icent, ipt1),
                        Form("Data debug;%s;Entries", var.c_str()),
                        // pt1_bins.size() - 1, &pt1_bins[0]
                        static_cast<int>(pt1_bins.size()), 
                        static_cast<double>(pt1_bins[0]),
                        static_cast<double>(pt1_bins.back())
                        // pt1_bins[0], pt1_bins.back()
                    },
                    "pt1"
                );

            if (icent == 0) {
                hsims[ipt1] =
                    df.Filter(
                        [ipt1](int pb) {
                            return pb >= ipt1;
                        },
                        {"pt1_bin"}
                    )
                    .Histo1D(
                        {
                            Form("hs_%d", ipt1),
                            Form("Sim;%s;Entries", var.c_str()),
                            nbins, xmin, xmax
                        },
                        Form("%s", var.c_str()), "weight"
                    );
                hsims_debug[ipt1] =
                    df.Filter(
                        [ipt1](int pb) {
                            return pb >= ipt1;
                        },
                        {"pt1_bin"}
                    )
                    .Histo1D(
                        {
                            Form("hs_debug_%d", ipt1),
                            Form("Sim debug;%s;Entries", var.c_str()),
                            // pt1_bins.size(), pt1_bins[0], pt1_bins.back()
                            static_cast<int>(pt1_bins.size()),
                            static_cast<double>(pt1_bins[0]),
                            static_cast<double>(pt1_bins.back())
                        },
                        "pt1"
                    );
            }
        }
    }

    auto fout = TFile::Open(outfile.c_str(), "RECREATE");
    if (!fout || fout->IsZombie()) {
        std::cerr << "Error: could not open output file " << outfile << std::endl;
        return;
    }

    fout->cd();

    for (int icent = 0; icent < ncent; ++icent) {
        for (int ipt1 = 0; ipt1 < npt1; ++ipt1) {
            TH1D* hdat = hdats[icent][ipt1].GetPtr();
            TH1D* hsim = hsims[ipt1].GetPtr();

            double dat_integral = hdat->Integral();
            double sim_integral = hsim->Integral();
            // hdat -> Scale( 1.0 / hdat->Integral() );
            // hsim -> Scale( 1.0 / hsim->Integral() );
            // hsim -> Scale( dat_integral / sim_integral );

            auto* hw = static_cast<TH1D*>(
                hdat->Clone(Form("hw_%d_%d", icent, ipt1))
            );

            hw->SetDirectory(nullptr);
            hw->Divide(hsim);

            hw->Write();
            hdat->Write();

            if (icent == 0) hsim->Write();

            hdats_debug[icent][ipt1].GetPtr()->Write();
            if (icent == 0) hsims_debug[ipt1].GetPtr()->Write();

            delete hw;
        }
    }

    fout->Close();

    std::cout << "Finished writing weights to " << outfile << std::endl;
}

struct EventData {

    double weight = 1.0;
    std::vector< float > * r_pt = nullptr, 
        * r_eta = nullptr,
        * r_phi = nullptr,
        * r_e = nullptr,
        * r_pt_un = nullptr,
        * r_e_un = nullptr,
        * t_pt = nullptr, 
        * t_eta = nullptr, 
        * t_phi = nullptr;
    std::vector< int > * rt_match_idx = nullptr, 
        * tr_match_idx = nullptr;
    
    int pthat = -1, cent = -1;
    float zvrtx = 0, psi2 = 0, sum_eT_all = 0, sum_eT_omit2 = 0;
    
    std::string file;
    
    TFile * fin = nullptr;
    TTree * t = nullptr;

    int nentries = 0;

    bool has_truth_info = false;


    EventData( const std::string & infile ) 
     : file(infile) {
        fin = TFile::Open( infile.c_str(), "READ" );
        t = (TTree*)fin->Get("T");
        has_truth_info = ( t -> GetBranch("t_pt") != nullptr );
        if ( t ) {
            t -> SetBranchAddress( "weight", &weight );
            t -> SetBranchAddress( "pt_sample", &pthat );
            t -> SetBranchAddress( "cent", &cent );
            t -> SetBranchAddress( "zvrtx", &zvrtx );
           
            bool has_sum_eT_omit2 = ( t -> GetBranch("sum_eT_omit2") != nullptr );
            if ( !has_sum_eT_omit2 ) {
                t -> SetBranchAddress( "sumeT_omit2", &sum_eT_omit2 );
                t -> SetBranchAddress( "sumeT_all", &sum_eT_all );
            } else {
                t -> SetBranchAddress( "sum_eT_omit2", &sum_eT_omit2 );
                t -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
            }
            t -> SetBranchAddress( "r_pt", &r_pt );
            t -> SetBranchAddress( "r_eta", &r_eta );
            t -> SetBranchAddress( "r_phi", &r_phi );
            t -> SetBranchAddress( "r_e", &r_e );
            t -> SetBranchAddress( "r_pt_un", &r_pt_un );
            t -> SetBranchAddress( "r_e_un", &r_e_un );
            if ( has_truth_info ) {
                t -> SetBranchAddress( "psi2", &psi2 );
                if ( t -> GetBranch("rt_match_idx") == nullptr ) {
                    t -> SetBranchAddress( "r_tid", &rt_match_idx );
                    t -> SetBranchAddress( "t_rid", &tr_match_idx );
                } else {
                    t -> SetBranchAddress( "rt_match_idx", &rt_match_idx );
                    t -> SetBranchAddress( "tr_match_idx", &tr_match_idx );
                }
                t -> SetBranchAddress( "t_pt", &t_pt );
                t -> SetBranchAddress( "t_eta", &t_eta );
                t -> SetBranchAddress( "t_phi", &t_phi );
            }
        }
        nentries = t -> GetEntries();
        std::cout << "Initialized EventData for file " << infile << " with " << nentries << " entries." << std::endl;
    }

    ~EventData() {
        if ( fin ) fin -> Close();
    }

    void get_entry( const int entry ) {
        if ( t && entry < nentries ) {
            t -> GetEntry( entry );
        }
    }

};

int run( const std::string outdir = "output" ) {
    SetsPhenixStyle();
    ROOT::EnableImplicitMT();

    std::string datafile = "dr_04_grl_v4.root";
    std::string mcfile = "run31_flow0_R03.root";

    if ( true ) {
        if ( !outdir.empty() ) gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
        
        std::string infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root";
        auto basename = cppBash::basename( infile , true );
        std::string outfile;
        if ( !outdir.empty() ) outfile = Form("%s.root", basename.c_str() );
        else outfile = Form("%s/%s.root", outdir.c_str(), basename.c_str() );
        datafile = outfile;
        if( false ) run_dmc( infile, outfile );

        infile = "/sphenix/user/tmengel/JetBackgroundSub/calov2/merged_samps/run31_flow0_R03.root";
        basename = cppBash::basename( infile , true );
        if ( !outdir.empty() ) outfile = Form("%s.root", basename.c_str() );
        else outfile = Form("%s/%s.root", outdir.c_str(), basename.c_str() );
        mcfile = outfile;
        if ( false ) run_dmc( infile, outfile );
        mcfile = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/run31_march24_flow0_matched_pTmin8GeV.root";

    } 

    const int       cent_bins[]   = { 0, 10, 30, 100 };
    // const double    pt1_bins[]    = { 25.0, 30.0, 36.0, 43.2, 51.8 };
    // const double    pt2_bins[]    = { 8.4 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 };
    const double    pt1_bins[]    = { 25.0, 30.0 };
    const double    pt2_bins[]    = { 8.4 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0 };
    const int       n_cent_bins   = sizeof(cent_bins) / sizeof(cent_bins[0]) - 1;
    const int       n_pt1_bins    = sizeof(pt1_bins) / sizeof(pt1_bins[0]) - 1;
    const int       n_pt2_bins    = sizeof(pt2_bins) / sizeof(pt2_bins[0]) - 1;
    
    TH1D * h1_weights[n_cent_bins][n_pt1_bins] {};
    TH1D * h_sumeT_data[n_cent_bins][n_pt1_bins] {};
    TH1D * h_sumeT_mc[n_pt1_bins] {};

    gen_weights( mcfile, 
        datafile, 
        "weights.root", 
        std::vector<int>(cent_bins, cent_bins + n_cent_bins + 1), 
        std::vector<int>(pt1_bins, pt1_bins + n_pt1_bins + 1),
        "sumeT_omit2"
    );
    if ( true ) {
        auto fw = TFile::Open( "weights.root", "READ" );
        for (int i = 0; i < n_cent_bins; ++i) {
            for (int j = 0; j < n_pt1_bins; ++j) {
                h1_weights[i][j] = (TH1D*) fw -> Get( Form("hw_%d_%d", i, j) );
                h_sumeT_data[i][j] = (TH1D*) fw -> Get( Form("hd_%d_%d", i, j) );
                h_sumeT_data[i][j] -> SetDirectory(nullptr);
                h1_weights[i][j] -> SetDirectory(nullptr);
                if ( i == 0 ) h_sumeT_mc[j] = (TH1D*) fw -> Get( Form("hs_%d", j) );
                if ( i == 0 ) h_sumeT_mc[j] -> SetDirectory(nullptr);
            }
        }
        fw -> Close();
        std::cout << "Loaded weights and histograms from weights.root" << std::endl;
    }
   
    TH1D * h_nleads[n_cent_bins] {};
    TH1D * h_dphi_excl[n_cent_bins][n_pt1_bins][n_pt2_bins] {};
    TH1D * h_dphi_excl_matched[n_cent_bins][n_pt1_bins][n_pt2_bins] {};
    TH1D * h_dphi_excl_unmatched[n_cent_bins][n_pt1_bins][n_pt2_bins] {};
    TH1D * h_dphi_incl_deta[n_cent_bins][n_pt1_bins][n_pt2_bins] {};

    for ( int i = 0; i < n_cent_bins; ++i ) {
        h_nleads[i] = new TH1D( Form("h_nleads_cent%d", i), ";p_{T,1} (GeV);Entries", n_pt1_bins, pt1_bins );
        for ( int j = 0; j < n_pt1_bins; ++j ) {
            for ( int k = 0; k < n_pt2_bins; ++k ) {
                if ( pt2_bins[k] > pt1_bins[j] ) continue;
                h_dphi_excl[i][j][k] = new TH1D( Form("h_dphi_excl_cent%d_pt1_%d_pt2_%d", i, j, k), ";#Delta#varphi;Entries", 16, 0, TMath::Pi() );
                h_dphi_excl_matched[i][j][k] = new TH1D( Form("h_dphi_excl_matched_cent%d_pt1_%d_pt2_%d", i, j, k), ";#Delta#varphi;Entries", 16, 0, TMath::Pi() );
                h_dphi_excl_unmatched[i][j][k] = new TH1D( Form("h_dphi_excl_unmatched_cent%d_pt1_%d_pt2_%d", i, j, k), ";#Delta#varphi;Entries", 16, 0, TMath::Pi() );
                h_dphi_incl_deta[i][j][k] = new TH1D( Form("h_dphi_incl_deta_cent%d_pt1_%d_pt2_%d", i, j, k), ";#Delta#varphi;Entries", 16, 0, TMath::Pi() );
            }
        }
    }

    auto simFile = EventData( mcfile );
    std::cout << "Number of entries in MC file: " << simFile.nentries << std::endl;

    int n_processed = 0;
    int n_jet10 = 0;
    for ( int entry = 0; entry < simFile.nentries/10; ++entry ) {
        
        simFile.get_entry( entry );
        if ( entry % (simFile.nentries / 10) == 0 ) { std::cout << "Processing entry " << entry << " / " << simFile.nentries << std::endl; }

        // skip jet10
        n_processed++; 
        // if ( simFile.pthat == 10 ) continue;
        n_jet10++;

        int cent = simFile.cent;
        size_t n_jets = simFile.r_pt->size();
        
        float pt1 = simFile.r_pt->at(0);
        float pt2 = ( n_jets > 1 ) ? simFile.r_pt->at(1) : -1.0;
        
        int pt1_bin = -1, pt2_bin = -1, cent_bin = -1;
        for ( int j = 0; j < n_pt1_bins; ++j ) {
            if ( pt1 >= pt1_bins[j] && pt1 < pt1_bins[j+1] ) {
                pt1_bin = j;
                break;
            }
        }
        for ( int k = 0; k < n_pt2_bins; ++k ) {
            if ( pt2 >= pt2_bins[k] && pt2 < pt2_bins[k+1] ) {
                pt2_bin = k;
                break;
            }
        }

        if ( pt1_bin == -1 ) continue;

        double pythia_weight = get_weight( simFile.pthat, 3000000 ); // hardcoded for now, should ideally be read from file or passed as argument
        double sumet = simFile.sum_eT_omit2;
        std::vector<bool> is_matched(n_jets, false);
        const float dr_min = 0.75*0.3;
        for ( size_t i = 0; i < simFile.r_pt->size(); ++i ) {
            bool is_m = false;
            for ( size_t j = 0; j < simFile.t_pt->size(); ++j ) {
                float dr = AnaUtils::calc_dr( simFile.r_eta->at(i), simFile.r_phi->at(i), simFile.t_eta->at(j), simFile.t_phi->at(j) );
                if ( dr < dr_min ) is_matched[i] = true;
            }
        }

        for ( int icent = 0; icent < n_cent_bins; ++icent ) {
            // if ( cent <= cent_bins[icent] || cent > cent_bins[icent+1] ) continue;

            double sumet_weight = h1_weights[icent][pt1_bin]->GetBinContent( h1_weights[icent][pt1_bin]->FindBin( sumet ) );
            double total_weight = sumet_weight * pythia_weight;   
            if ( total_weight <= 0 ) continue;  

            h_nleads[icent]->Fill( pt1, total_weight );
            if ( pt2_bin == -1 ) continue;
            
            float dphi = AnaUtils::dphi_wrap( simFile.r_phi->at(0), simFile.r_phi->at(1) );

            h_dphi_excl[icent][pt1_bin][pt2_bin]->Fill( dphi, total_weight );
           
            // if ( simFile.rt_match_idx->at(1) >= 0 ) {
            if ( is_matched[1] ) {
                h_dphi_excl_matched[icent][pt1_bin][pt2_bin]->Fill( dphi, total_weight );
            }
            else {
                h_dphi_excl_unmatched[icent][pt1_bin][pt2_bin]->Fill( dphi, total_weight );
            }

            for ( int ijet = 1; ijet < n_jets; ++ijet ) {
                
                dphi = AnaUtils::dphi_wrap( simFile.r_phi->at(0), simFile.r_phi->at(ijet) );
                float deta = AnaUtils::deta_abs( simFile.r_eta->at(0), simFile.r_eta->at(ijet) );

                if ( deta < 0.8 ) continue; // exclude jets within |deta| < 0.8 of leading jet
                
                int this_pt2_bin = -1;
                for ( int k = 0; k <= pt2_bin; ++k ) {
                    if ( simFile.r_pt->at(ijet) >= pt2_bins[k] && simFile.r_pt->at(ijet) < pt2_bins[k+1] ) {
                        this_pt2_bin = k;
                    }
                }
                if ( this_pt2_bin >= 0 )
                {
                    h_dphi_incl_deta[icent][pt1_bin][this_pt2_bin]->Fill( dphi, total_weight );
                }
            }
        }
    }
    std::cout << "Finished processing MC. Processed " << n_processed << " entries, of which " << n_jet10 << " were jet10 and skipped." << std::endl;

   
    // auto dataFile = EventData( datafile );
    // TH1D * h_nleads_data[n_cent_bins] {};
    // TH1D * h_dphi_excl_data[n_cent_bins][n_pt1_bins][n_pt2_bins] {};
    // TH1D * h_dphi_incl_deta_data[n_cent_bins][n_pt1_bins][n_pt2_bins] {};
    // for ( int i = 0; i < n_cent_bins; ++i ) {
    //     h_nleads_data[i] = new TH1D( Form("h_nleads_data_cent%d", i), ";p_{T,1} (GeV);Entries", n_pt1_bins, pt1_bins );
    //     for ( int j = 0; j < n_pt1_bins; ++j ) {
    //         for ( int k = 0; k < n_pt2_bins; ++k ) {
    //             if ( pt2_bins[k] > pt1_bins[j] ) continue;
    //             h_dphi_excl_data[i][j][k] = new TH1D( Form("h_dphi_excl_data_cent%d_pt1_%d_pt2_%d", i, j, k), ";#Delta#varphi;Entries", 16, 0, TMath::Pi() );
    //             h_dphi_incl_deta_data[i][j][k] = new TH1D( Form("h_dphi_incl_deta_data_cent%d_pt1_%d_pt2_%d", i, j, k), ";#Delta#varphi;Entries", 16, 0, TMath::Pi() );
    //         }
    //     }
    // }
    // std::cout << "Number of entries in data file: " << dataFile.nentries << std::endl;

    // loop over dataFile and fill histograms
    // for ( int entry = 0; entry < dataFile.nentries; ++entry ) {

    //     dataFile.get_entry( entry );
    //     if ( entry % (dataFile.nentries / 10) == 0 ) { std::cout << "Processing entry " << entry << " / " << dataFile.nentries << std::endl; }

    //     int cent = dataFile.cent;
    //     size_t n_jets = dataFile.r_pt->size();
    //     float pt1 = dataFile.r_pt->at(0);
    //     float pt2 = ( n_jets > 1 ) ? dataFile.r_pt->at(1) : -1.0;
    //     int pt1_bin = -1, pt2_bin = -1, cent_bin = -1;
    //     for ( int j = 0; j < n_pt1_bins; ++j ) {
    //         if ( pt1 >= pt1_bins[j] && pt1 < pt1_bins[j+1] ) {
    //             pt1_bin = j;
    //             break;
    //         }
    //     }
    //     for ( int k = 0; k < n_pt2_bins; ++k ) {
    //         if ( pt2 >= pt2_bins[k] && pt2 < pt2_bins[k+1] ) {
    //             pt2_bin = k;
    //             break;
    //         }
    //     }
    //     for ( int i = 0; i < n_cent_bins; ++i ) {
    //         if ( cent > cent_bins[i] && cent <= cent_bins[i+1] ) {
    //             cent_bin = i;
    //             break;
    //         }
    //     }

    //     if ( cent_bin == -1 ) continue;
    //     if ( pt1_bin == -1 ) continue;

    //     h_nleads_data[cent_bin]->Fill( pt1 );
    //     if ( pt2_bin == -1 ) continue;
    //     float dphi = AnaUtils::dphi_wrap( dataFile.r_phi->at(0), dataFile.r_phi->at(1) );
    //     float deta = AnaUtils::deta_abs( dataFile.r_eta->at(0), dataFile.r_eta->at(1) );
    //     h_dphi_excl_data[cent_bin][pt1_bin][pt2_bin]->Fill( dphi );
    //     for ( int ijet = 2; ijet < n_jets; ++ijet ) {
    //         dphi = AnaUtils::dphi_wrap( dataFile.r_phi->at(0), dataFile.r_phi->at(ijet) );
    //         float deta = AnaUtils::deta_abs( dataFile.r_eta->at(0), dataFile.r_eta->at(ijet) );
    //         if ( deta < 0.8 ) continue;
    //         int this_pt2_bin = -1;
    //         for ( int k = 0; k <= pt2_bin; ++k ) {
    //             if ( dataFile.r_pt->at(ijet) >= pt2_bins[k] && dataFile.r_pt->at(ijet) < pt2_bins[k+1] ) {
    //                 this_pt2_bin = k;
    //                 break;
    //             }
    //         }
    //         if ( this_pt2_bin >= 0 ) h_dphi_incl_deta_data[cent_bin][pt1_bin][this_pt2_bin]->Fill( dphi );
    //     }
    // }    
    

    auto fout = TFile::Open( "analysis_output.root", "RECREATE" );
    for ( int i = 0; i < n_cent_bins; ++i ) {
        for ( int j = 0; j < n_pt1_bins; ++j ) {
            for ( int k = 0; k < n_pt2_bins; ++k ) {
                if ( pt2_bins[k] > pt1_bins[j] ) continue;
                h_dphi_excl[i][j][k]->Write();
                h_dphi_excl_matched[i][j][k]->Write();
                h_dphi_excl_unmatched[i][j][k]->Write();
                h_dphi_incl_deta[i][j][k]->Write();
            }
            h_nleads[i]->Write();
        }
    }
    // for ( int i = 0; i < n_cent_bins; ++i ) {
    //     h_nleads_data[i]->Write();
    //     for ( int j = 0; j < n_pt1_bins; ++j ) {
    //         for ( int k = 0; k < n_pt2_bins; ++k ) {
    //             if ( pt2_bins[k] > pt1_bins[j] ) continue;
    //             h_dphi_excl_data[i][j][k]->Write();
    //             h_dphi_incl_deta_data[i][j][k]->Write();
    //         }
    //     }
    // }

    auto c = new TCanvas("c", "c", 800, 600);
    c -> cd();
    // draw the four versions of the dphi_excl distribution for cent_bin = 0, pt1_bin = 0, pt2_bin = 0
    for ( int i = 0; i < n_cent_bins; ++i ) {
        for ( int j = 0; j < n_pt1_bins; ++j ) {
            for ( int k = 0; k < n_pt2_bins; ++k ) {
                if ( pt2_bins[k] > pt1_bins[j] ) continue;
                h_dphi_excl[i][j][k]->SetLineColor(kBlack);
                h_dphi_excl[i][j][k]->SetStats(0);
                h_dphi_excl[i][j][k] -> GetYaxis()->SetRangeUser( 0, h_dphi_excl[i][j][k]->GetMaximum() * 1.2 );
                h_dphi_excl[i][j][k] -> Draw("HIST");
                h_dphi_excl[i][j][k] -> SetLineStyle(1);
                
                h_dphi_excl_matched[i][j][k]->Draw("HIST SAME");
                h_dphi_excl_matched[i][j][k]->SetLineStyle(1);
                h_dphi_excl_matched[i][j][k]->SetLineColor(kBlue);
                h_dphi_excl_matched[i][j][k]->SetMarkerColor(kBlue);

                h_dphi_excl_unmatched[i][j][k]->Draw("HIST SAME");
                h_dphi_excl_unmatched[i][j][k]->SetLineStyle(2);
                h_dphi_excl_unmatched[i][j][k]->SetLineColor(kRed);
                h_dphi_excl_unmatched[i][j][k]->SetMarkerColor(kRed);

                h_dphi_incl_deta[i][j][k]->Draw("PL SAME");
                h_dphi_incl_deta[i][j][k]->SetMarkerColor(kMagenta);
                h_dphi_incl_deta[i][j][k]->SetLineColor(kMagenta);

                auto legend = new TLegend(0.2, 0.7, 0.4, 0.9);
                legend->AddEntry( h_dphi_excl[i][j][k], "Exclusive", "l" );
                legend->AddEntry( h_dphi_excl_matched[i][j][k], "Matched", "l" );
                legend->AddEntry( h_dphi_excl_unmatched[i][j][k], "Unmatched", "l" );
                legend->AddEntry( h_dphi_incl_deta[i][j][k], "Incl deta", "p" );

                legend->Draw("SAME");
                c -> SaveAs( Form("plotsd/dphi_cent%d_pt1_%d_pt2_%d.pdf", i, j, k) );

            }
        }
    }


    
    std::cout << "Done." << std::endl;


    return 0;
}

#endif
