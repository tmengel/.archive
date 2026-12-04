#ifndef __WEIGHTS_C__
#define __WEIGHTS_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

namespace myWeights
{

    bool OMIT_LEAD2_RECO = true;
    std::string WEIGHT_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/weights";
    std::string SIMFILE = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/run31_scaled_march24_flow0_matched_pTmin8GeV.root";
    std::string DATAFILE = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/dr_04_grl_v4_pTmin8GeV.root";
    std::string HISTNAME = "h1_sumeT_weighted";

    struct EventSelection
    {
        int icent = -1;
        int fcent = -1;
        float pt1_min = -1;
        float pt1_max = -1;
        float pt2_min = -1;
        float pt2_max = -1;
        EventSelection() {}
        EventSelection( int i, int f, float pt1min = -1, float pt1max = -1, float pt2min = -1, float pt2max = -1 ) : icent(i), fcent(f), pt1_min(pt1min), pt1_max(pt1max), pt2_min(pt2min), pt2_max(pt2max) {}
        void set_cent( int i, int f ) { icent = i; fcent = f; }
        void set_pt1( float min, float max = -1 ) { pt1_min = min; pt1_max = max; }
        void set_pt2( float min, float max = -1 ) { pt2_min = min; pt2_max = max; }
        bool pass_cent( int cent ) const { return (icent < 0 || cent >= icent) && (fcent < 0 || cent < fcent); }
        bool pass_pt1( float pt1 ) const { return (pt1_min < 0 || pt1 >= pt1_min) && (pt1_max < 0 || pt1 < pt1_max); }
        bool pass_pt2( float pt2 ) const { return (pt2_min < 0 || pt2 >= pt2_min) && (pt2_max < 0 || pt2 < pt2_max); }
        bool pass( int cent, float pt1 = -1, float pt2 = -1 ) const { return pass_cent(cent) && (pass_pt1(pt1) || pt1 < 0); }

        std::string get_outfile( const std::string & ifile ) const
        {
            auto base_name = cppBash::basename( ifile , true ); // remove .root
            auto dir_name = cppBash::dirname( ifile );
            std::string sel_str = "";
            if ( icent >= 0 || fcent >= 0 ) 
            { 
                sel_str += "_cent"  ;
                if ( icent >= 0 ) { sel_str += Form("%d", icent); }
                if ( fcent >= 0 ) { sel_str += Form("-%d", fcent); }
            }
            if ( pt1_min >= 0 || pt1_max >= 0 ) 
            { 
                sel_str += "_pt1"; 
                if ( pt1_min >= 0 ) { sel_str += Form("_%d", (int)pt1_min); }
                if ( pt1_max >= 0 ) { sel_str += Form("-%d", (int)pt1_max); }
                sel_str += "gev";
            }
            if ( pt2_min >= 0 || pt2_max >= 0 ) 
            { 
                sel_str += "_pt2"; 
                if ( pt2_min >= 0 ) { sel_str += Form("_%d", (int)pt2_min); }
                if ( pt2_max >= 0 ) { sel_str += Form("-%d", (int)pt2_max); }
                sel_str += "gev";
            }
            return Form("%s/%s%s.root", dir_name.c_str(), base_name.c_str(), sel_str.c_str() );
        }
    };

    void get_selection_from_filename( const std::string & filename, EventSelection & sel )
    {
        auto base_name = cppBash::basename( filename , true ); // remove .root
        // cppBash::split doesn't exist, so we'll do it manually
        std::vector< std::string > parts;
        size_t start = 0;
        for ( size_t i = 0; i < base_name.size(); ++i )
        {
            if ( base_name[i] == '_' )
            {
                parts.push_back( base_name.substr(start, i - start) );
                start = i + 1;
            }
        }
        parts.push_back( base_name.substr(start) );
        for ( const auto & part : parts )
        {
            if ( part.find("cent") == 0 )
            {
                std::string cent_part = part.substr(4); // remove "cent"
                size_t dash_pos = cent_part.find("-");
                if ( dash_pos != std::string::npos )
                {
                    sel.icent = std::stoi( cent_part.substr(0, dash_pos) );
                    sel.fcent = std::stoi( cent_part.substr(dash_pos + 1) );
                }
                else
                {
                    sel.icent = std::stoi( cent_part );
                }
            }
            else if ( part.find("pt1") == 0 )
            {
                std::string pt1_part = part.substr(3); // remove "pt1"
                size_t dash_pos = pt1_part.find("-");
                if ( dash_pos != std::string::npos )
                {
                    sel.pt1_min = std::stof( pt1_part.substr(0, dash_pos) );
                    sel.pt1_max = std::stof( pt1_part.substr(dash_pos + 1) );
                }
                else
                {
                    sel.pt1_min = std::stof( pt1_part );
                }
            }
            else if ( part.find("pt2") == 0 )
            {
                std::string pt2_part = part.substr(3); // remove "pt2"
                size_t dash_pos = pt2_part.find("-");
                if ( dash_pos != std::string::npos )
                {
                    sel.pt2_min = std::stof( pt2_part.substr(0, dash_pos) );
                    sel.pt2_max = std::stof( pt2_part.substr(dash_pos + 1) );
                }
                else
                {
                    sel.pt2_min = std::stof( pt2_part );
                }
            }
        }
    }

    int init_weights( const std::string & infile, const std::string & outfile )
    {
        std::cout << "Processing file: " << infile << std::endl;
        auto fin = TFile::Open( infile.c_str(), "READ" );
        auto t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree in file: " << infile << std::endl; return -1; }
        t -> SetBranchStatus("*", false); // disable all branches   
        std::cout << "Entries: " << nentries << std::endl;
        
        double weight = 1.0;
        t -> SetBranchStatus("weight", true);
        t -> SetBranchAddress("weight", &weight);
        int cent;
        t -> SetBranchStatus("cent", true);
        t -> SetBranchAddress("cent", &cent);
        float sumeT;
        std::string sumeT_branch_name = OMIT_LEAD2_RECO ? "sumeT_omit2" : "sumeT_all";
        t -> SetBranchStatus(sumeT_branch_name.c_str(), true);
        t -> SetBranchAddress(sumeT_branch_name.c_str(), &sumeT);
        std::vector< float > * rj_pt = 0;
        t -> SetBranchStatus("r_pt", true);
        t -> SetBranchAddress("r_pt", &rj_pt);
        std::cout << "Successfully set up branches. now opening output file: " << outfile << std::endl;
        
        auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
        auto tout = new TTree("T","T");
        tout -> Branch( "cent", &cent, "cent/I" );
        tout -> Branch( "weight", &weight, "weight/D" );
        tout -> Branch( "sumeT", &sumeT, "sumeT/F" );
        double pt1 = -1, pt2 = -1;
        tout -> Branch( "pt1", &pt1, "pt1/D" );
        tout -> Branch( "pt2", &pt2, "pt2/D" );
        int n_reco_pt1 = 0;
        int n_reco_pt2 = 0;        
    
        for ( int entry = 0; entry < nentries; ++entry )
        {
            if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
            t -> GetEntry( entry );
            pt1 = -1; pt2 = -1;
            if ( rj_pt -> size() > 0 ) { pt1 = rj_pt -> at(0);  n_reco_pt1++; }
            if ( rj_pt -> size() > 1 ) { pt2 = rj_pt -> at(1);  n_reco_pt2++; }
            tout -> Fill();
        }
        
        std::cout << "Finished processing entries." << std::endl;
        std::cout << "pt1_reco (tot, fraction): " << n_reco_pt1 << " / " << nentries << " = " << static_cast<double>(n_reco_pt1)/nentries << std::endl;
        std::cout << "pt2_reco (tot, fraction): " << n_reco_pt2 << " / " << nentries << " = " << static_cast<double>(n_reco_pt2)/nentries << std::endl;
        fin -> Close();
        fout -> cd();
        tout -> Write();
        fout -> Close();
        
        std::cout << "Done." << std::endl;
        return 0;
    }

    int calc_weights( const std::string & infile, const std::string & outfile , const EventSelection & sel )
    {
        std::cout << "Processing file: " << infile << std::endl;
        auto fin = TFile::Open( infile.c_str(), "READ" );
        auto t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree in file: " << infile << std::endl; return -1; }
        t -> SetBranchStatus("*", false); // disable all branches   
        std::cout << "Entries: " << nentries << std::endl;
        
        double weight = 1.0;
        t -> SetBranchStatus("weight", true);
        t -> SetBranchAddress("weight", &weight);
        int cent = -1;
        t -> SetBranchStatus("cent", true);
        t -> SetBranchAddress("cent", &cent);
        float sumeT = 0;
        t -> SetBranchStatus("sumeT", true);
        t -> SetBranchAddress("sumeT", &sumeT);
        double pt1 = -1, pt2 = -1;
        t -> SetBranchStatus("pt1", true);
        t -> SetBranchAddress("pt1", &pt1);
        t -> SetBranchStatus("pt2", true);
        t -> SetBranchAddress("pt2", &pt2);

        auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
        auto tout = new TTree("T","T");
        tout -> Branch( "cent", &cent, "cent/I" );
        tout -> Branch( "weight", &weight, "weight/D" );
        tout -> Branch( "sumeT", &sumeT, "sumeT/F" );
        tout -> Branch( "pt1", &pt1, "pt1/D" );
        tout -> Branch( "pt2", &pt2, "pt2/D" );
        int n_accepted = 0, n_total = 0;
        TH1D * h1_sumeT = new TH1D("h1_sumeT", "h1_sumeT", 210, -100, 2000 );
        TH1D * h1_sumeT_weighted = new TH1D("h1_sumeT_weighted", "h1_sumeT_weighted", 210, -100, 2000 );
        
        TH1D * h1_pt1_acc = new TH1D("h1_pt1_acc", "h1_pt1_acc", 100, 0, 100 );
        TH1D * h1_pt2_acc = new TH1D("h1_pt2_acc", "h1_pt2_acc", 100, 0, 100 );
        TH1D * h1_pt1_rej = new TH1D("h1_pt1_rej", "h1_pt1_rej", 100, 0, 100 );
        TH1D * h1_pt2_rej = new TH1D("h1_pt2_rej", "h1_pt2_rej", 100, 0, 100 );
        TH1D * h1_cent_acc = new TH1D("h1_cent_acc", "h1_cent_acc", 100, 0, 100 );
        TH1D * h1_cent_rej = new TH1D("h1_cent_rej", "h1_cent_rej", 100, 0, 100 );

        for ( int entry = 0; entry < nentries; ++entry )
        {
            n_total++;
            if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
            t -> GetEntry( entry );
            if ( !sel.pass(cent, pt1, pt2) ) 
            { 
                h1_pt1_rej -> Fill( pt1, weight );
                h1_pt2_rej -> Fill( pt2, weight );
                h1_cent_rej -> Fill( cent, weight );
                continue; 
            }
            h1_sumeT -> Fill( sumeT );
            h1_sumeT_weighted -> Fill( sumeT, weight );
            h1_pt1_acc -> Fill( pt1, weight );
            h1_pt2_acc -> Fill( pt2, weight );
            h1_cent_acc -> Fill( cent, weight );
            tout -> Fill();
            n_accepted++;
        }

        std::cout << "Finished processing entries." << std::endl;
        std::cout << "Accepted events: " << n_accepted << " / " << n_total << " = " << static_cast<double>(n_accepted)/n_total << std::endl;

        
        std::cout << "Finished processing entries." << std::endl;
        fin -> Close();
        
        fout -> cd();
        h1_sumeT -> Write();
        h1_sumeT_weighted -> Write();
        h1_pt1_acc -> Write();
        h1_pt2_acc -> Write();
        h1_pt1_rej -> Write();
        h1_pt2_rej -> Write();
        h1_cent_acc -> Write();
        h1_cent_rej -> Write();
        tout -> Write();
        fout -> Close();    
        std::cout << "Done." << std::endl;
        return 0;
    }

    std::string get_weight_basefile( const std::string & infile )
    {
        
        gSystem -> Exec( Form("mkdir -p %s", WEIGHT_DIR.c_str()) );
        auto base_name = cppBash::basename( infile , true ); // remove .root
        auto wfile = Form("%s/%s_base_weights.root", WEIGHT_DIR.c_str(), base_name.c_str() );
        if ( gSystem -> AccessPathName( wfile ) )
        {
            std::cout << "Getting weight basefile for infile: " << base_name << std::endl;

            int ret = init_weights( infile, wfile );
            if ( ret != 0 )
            {
                std::cerr << "Error: init_weights returned non-zero: " << ret << std::endl;
                return "";
            }
        }
        return wfile;        
    }

    std::string gen_weights( const std::string & infile , const EventSelection & sel )
    {
        auto wfile = get_weight_basefile( infile );
        if ( wfile.empty() )    
        {
            std::cerr << "Error: Failed to get weight file for infile: " << infile << std::endl;
            return "";
        }
        auto outfile = sel.get_outfile( wfile );
        if ( gSystem -> AccessPathName( outfile.c_str() ) )
        {
            int ret = calc_weights( wfile, outfile, sel );
            if ( ret != 0 )
            {
                std::cerr << "Error: calc_weights returned non-zero: " << ret << std::endl;
                return "";
            }
        }
        return outfile;
    }

    TH1D * get_hist( const std::string & infile , const std::string & hist_name , const EventSelection & sel )
    {
        auto outfile = gen_weights( infile, sel );
        auto fin = TFile::Open( outfile.c_str(), "READ" );
        if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open weight file: " << outfile << std::endl; return nullptr; } 
        auto h1 = (TH1D*)fin -> Get( hist_name.c_str() );
        if ( !h1 ) { std::cerr << "Error: Could not find histogram: " << hist_name << " in file: " << outfile << std::endl; fin -> Close(); return nullptr; }
        h1 -> SetDirectory(0);
        fin -> Close();
        return h1;
    }   

    TH1D * get_weights(
        const int icent = 0, const int fcent = 10,
        const float pt1_min = 8.0, const float pt1_max = -1,
        const float pt2_min = -1, const float pt2_max = -1  )
    {
        std::cout << "Starting to calculate weights..." << std::endl;

        EventSelection sel;
        sel.set_pt1( pt1_min, pt1_max );
        sel.set_cent( icent, fcent );
        sel.set_pt2( pt2_min, pt2_max ); 
        auto h1_sumeT_weighted_sim = (TH1D*)get_hist( SIMFILE, HISTNAME, sel ) -> Clone(Form("%s_sim", HISTNAME.c_str()));
        auto h1_sumeT_weighted_data = (TH1D*)get_hist( DATAFILE, HISTNAME, sel ) -> Clone(Form("%s_data", HISTNAME.c_str()));
        if ( !h1_sumeT_weighted_sim || !h1_sumeT_weighted_data )
        {
            std::cerr << "Error: Failed to get weighted sumeT histograms." << std::endl;
            return nullptr;
        }
        h1_sumeT_weighted_sim -> SetDirectory(0);
        h1_sumeT_weighted_data -> SetDirectory(0);
        h1_sumeT_weighted_sim -> Scale( 1.0 / h1_sumeT_weighted_sim -> Integral() );
        h1_sumeT_weighted_data -> Scale( 1.0 / h1_sumeT_weighted_data -> Integral() );
        TH1D * h1_weights = (TH1D*)h1_sumeT_weighted_data -> Clone("h1_weights");
        h1_weights -> SetDirectory(0);
        h1_weights -> Divide( h1_sumeT_weighted_sim );
        std::cout << "Successfully calculated weights." << std::endl;
        
        return h1_weights;
    }
} // namespace myWeights

int weights(
    const int icent = 0, const int fcent = 10,
    const float pt1_min = 8.0, const float pt1_max = -1
)
{
    auto h1_weights = myWeights::get_weights( icent, fcent, pt1_min, pt1_max );
    if ( !h1_weights )
    {
        std::cerr << "Error: Failed to get weights." << std::endl;
        exit(1);
    }
    h1_weights -> SetDirectory(0);
    return 0;
}
#endif // __WEIGHTS_C__