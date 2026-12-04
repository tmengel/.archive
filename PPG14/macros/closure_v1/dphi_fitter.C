#ifndef __DPHI_C__
#define __DPHI_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include "merge_sim.C"
#include "clean_dat.C"

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const double CENT_BINS[] = { 0, 10 , 30 , 50 , 100 };
const double PT_BINS[] = { 8.4 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;
const int NPT_BINS = sizeof(PT_BINS) / sizeof(double) - 1;

const double PT1_START = 20.0; // GeV
const double PT2_START = 8.4; // GeV

const double DETA_CUT = 0.8;
const double DR_CUT = 0.3*1.0;

const int    NDPHI_BINS  = 32;
const double DPHII = 0.0;
const double DPHIF = TMath::Pi();


const int NSUMET_BINS = 210;
double SUMET_BINS[ NSUMET_BINS + 1 ];
const double SUMET_MIN = -100;
const double SUMET_MAX = 2000;

const std::string & sim_file = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles_test/run31_scaled_march24_flow0_matched_pTmin8GeV.root";
const std::string & data_file = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/dr_04_grl_v4_pTmin8GeV.root";

const std::string & DPHI_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/dphi_test";
const std::string & WEIGHT_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/wfiles_test";
const std::string & CLOSURE_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/fitresults_test";

std::string HISTNAME = "h1_sumeT_weighted";
std::string SUMET_BRANCH = "sumeT_all";
void myText( double x, double y, const char * text, float size = 0.04 ,int color = kBlack ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}


const double YI = 0.8;
const double YF =  2.5; 
const double FITA = 0.0;
const double FITB = 2.5;
const double SIGI = (7.0/8.0)*TMath::Pi();
const double SIGF = DPHIF;
const double MID_THRES = 3;
std::string SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}}#kern[0.1]{#it{Internal}}";
std::string DATATAG = "HIJING + PYTHIA-8";

struct eventSelector {
    
    double _icent = -1;
    double _fcent = -1;
    double _pt1_min = -1;
    double _pt1_max = -1;
    int _ntotal = 0;
    int _npassed = 0;

    eventSelector() : _icent(-1), _fcent(-1), _pt1_min(-1), _pt1_max(-1), _ntotal(0), _npassed(0) {}
    eventSelector( double i, double f, double pt1min = -1, double pt1max = -1 ) : _icent(i), _fcent(f), _pt1_min(pt1min), _pt1_max(pt1max), _ntotal(0), _npassed(0) {}
   
    void set_cent( double i, double f ) { _icent = i; _fcent = f; }
    void set_pt1( double min, double max = -1 ) { _pt1_min = min; _pt1_max = max; }
    int npassed() const { return _npassed; }
    int ntotal() const { return _ntotal; }

    bool pass_cent( double cent ) const { return (cent >= _icent) && (cent < _fcent); }
    bool pass_pt1( double pt1 ) const { return (pt1 >= _pt1_min) && ( pt1 < _pt1_max || _pt1_max < 0) ; }
    bool pass( double cent, double pt1 = -1 ) 
    { 
        ++_ntotal;
        if ( pass_cent(cent) && pass_pt1(pt1) )
        {
            ++_npassed;
            return true;
        }
        return false;
    }

};

static std::string get_simfile( bool overwrite = false )
{
    if ( gSystem -> AccessPathName( sim_file.c_str() ) || overwrite )
    {
        std::cout << "Merged simulation file not found. Merging now..." << std::endl;
        int ret = merge_sim( 
            PT_BINS[0],
            "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles_test/", 
            31,
            "scaled_march24_flow0_matched",
            "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v3/"
         );
        if ( ret != 0 )
        {
            std::cerr << "Error: merge_sim returned non-zero: " << ret << std::endl;
            exit(-1);
        }
    }
    return sim_file;
}
static std::string get_datafile( bool overwrite = false )
{
    if ( gSystem -> AccessPathName( data_file.c_str() ) || overwrite )
    {
        std::cout << "Cleaned data file not found. Cleaning now..." << std::endl;
        int ret = clean_dat( 
            PT_BINS[0],
            "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root", 
            "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/dr_04_grl_v4_pTmin8GeV.root"
        );
        if ( ret != 0 )
        {
            std::cerr << "Error: clean_dat returned non-zero: " << ret << std::endl;
            exit(-1);
        }
    }
    return data_file;
}
static std::string get_wfile( const std::string & infile )
{
    auto basename = cppBash::basename( infile , true ); // remove .root
    return Form("%s/%s_weights.root", WEIGHT_DIR.c_str(), basename.c_str() );
}
static std::string get_dphifile( const std::string & infile , const std::string & dphi_suffix = "" )
{
    auto basename = cppBash::basename( infile , true ); // remove .root
    if ( dphi_suffix.empty() )
    {
        return Form("%s/%s_dphi.root", DPHI_DIR.c_str(), basename.c_str() );
    }
    else
    {
        return Form("%s/%s_dphi_%s.root", DPHI_DIR.c_str(), basename.c_str(), dphi_suffix.c_str() );
    }
    return Form("%s/%s_dphi.root", DPHI_DIR.c_str(), basename.c_str() );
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

int calc_weights_all( const std::string & infile, const std::string & outfile )
{

    std::cout << "Processing file: " << infile << std::endl;
    auto fin = TFile::Open( infile.c_str(), "READ" );
    auto t = (TTree*) fin->Get("T");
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
    t -> SetBranchStatus(SUMET_BRANCH.c_str(), true);
    t -> SetBranchAddress(SUMET_BRANCH.c_str(), &sumeT);
    std::vector< float > * r_pt = 0;
    t -> SetBranchStatus("r_pt", true);
    t -> SetBranchAddress("r_pt", &r_pt);
    
    std::cout << "Successfully set up branches. now opening output file: " << outfile << std::endl;

    
    for ( int i = 0; i <= NSUMET_BINS; ++i )
    {
        SUMET_BINS[i] = SUMET_MIN + i * (SUMET_MAX - SUMET_MIN) / NSUMET_BINS;
    }

    TH1D * h1_sumeT [ NCENT_BINS ][ NPT_BINS ]; 
    TH1D * h1_sumeT_gr [ NCENT_BINS ][ NPT_BINS ]; // for pt1 > pt_bin, inclusive
    // eventSelector * sel [ NCENT_BINS ][ NPT_BINS ];
    // eventSelector * sel_gr [ NCENT_BINS ][ NPT_BINS ];
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            auto histname = get_histname(  HISTNAME,  CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
            h1_sumeT[i][j] = new TH1D( histname.c_str(), histname.c_str(), NSUMET_BINS, SUMET_BINS );
            histname = get_histname(HISTNAME, CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], -1 );
            h1_sumeT_gr[i][j] = new TH1D( histname.c_str(), histname.c_str(), NSUMET_BINS, SUMET_BINS );
            // sel[i][j] = new eventSelector( CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
            // sel_gr[i][j] = new eventSelector( CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], -1 );
        }
    }
    TH3D * h3_sumeT_cent_pt1 = new TH3D( "h3_sumeT_cent_pt1", "h3_sumeT_cent_pt1", NCENT_BINS, CENT_BINS, NPT_BINS, PT_BINS, NSUMET_BINS, SUMET_BINS );
    std::cout << "Finished initializing histograms and selectors." << std::endl;
    // helper lambdas to fill histograms
    auto get_centbin = []( double cent ) -> int {
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            if ( cent >= CENT_BINS[i] && cent < CENT_BINS[i+1] )
            {
                return i;
            }
        }
        return -1;
    };
    auto get_ptbin = []( double pt ) -> int {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( pt >= PT_BINS[j] && pt < PT_BINS[j+1] )
            {
                return j;
            }
        }
        return -1;
    };
    auto get_ptbin_gr = []( double pt ) -> int {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( pt >= PT_BINS[j] )
            {
                return j;
            }
        }
        return -1;
    };
    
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

        int cent_bin = get_centbin( cent );
        if ( cent_bin < 0 || cent_bin >= NCENT_BINS ) continue;

        pt1 = -1; pt2 = -1;
        for ( size_t i = 0; i < r_pt -> size(); ++i )
        {
            if ( r_pt -> at(i) > pt1 )
            {
                pt2 = pt1;
                pt1 = 1.0*r_pt -> at(i);
            }
            else if ( r_pt -> at(i) > pt2 )
            {
                pt2 =  1.0*r_pt -> at(i);
            }
        }
        int pt_bin = get_ptbin( pt1 );
        int pt_bin_gr = get_ptbin_gr( pt1 );
        if ( pt_bin >= 0 && pt_bin < NPT_BINS )
        {
            h1_sumeT[cent_bin][pt_bin] -> Fill( sumeT, weight );
        }
        // fill all the bins that pt1 is gr the low edge
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( pt1 > PT_BINS[j] )
            {
                h1_sumeT_gr[cent_bin][j] -> Fill( sumeT, weight );
            }
        }
        // if ( pt_bin_gr >= 0 && pt_bin_gr < NPT_BINS )
        // {
        //     h1_sumeT_gr[cent_bin][pt_bin_gr] -> Fill( sumeT, weight );
        // }
        h3_sumeT_cent_pt1 -> Fill( cent, pt1, sumeT, weight );
        if ( pt1 > 0 ) { n_reco_pt1++; }
        if ( pt2 > 0 ) { n_reco_pt2++; }
        tout -> Fill();
    }

    std::cout << "Finished looping over entries." << std::endl;
    int total_events = nentries;
    int N_EVENTS[ NCENT_BINS ][ NPT_BINS ] = {0};
    int N_EVENTS_GR[ NCENT_BINS ][ NPT_BINS ] = {0};
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            N_EVENTS[i][j] = h1_sumeT[i][j] -> GetEntries();
            N_EVENTS_GR[i][j] = h1_sumeT_gr[i][j] -> GetEntries();
        }
    }
    // print out event counts and fractions for each cent and pt bin
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        int entries_in_cent_bin = 0, entries_in_cent_bin_gr = 0;
        for ( int j = 0; j < NPT_BINS; ++j ) {
            entries_in_cent_bin += N_EVENTS[i][j];
            entries_in_cent_bin_gr += N_EVENTS_GR[i][j];
        }
        std::cout << "Cent bin [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "]: " 
                << entries_in_cent_bin << " / " << total_events << " = " << static_cast<double>(entries_in_cent_bin)/total_events
                << ", " << entries_in_cent_bin_gr << " / " << total_events << " = " << static_cast<double>(entries_in_cent_bin_gr)/total_events
                << std::endl;
            
        int sum_pt1_events[ NPT_BINS ] = {0};
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            std::cout << "  pt bin [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "]: " 
                    << N_EVENTS[i][j] << " / " << total_events << "(" << static_cast<double>(N_EVENTS[i][j])/total_events << "), (" << static_cast<double>(N_EVENTS[i][j])/entries_in_cent_bin << " of cent bin)"
                    << ", pt1 > " << PT_BINS[j] << ": "
                    << N_EVENTS_GR[i][j] << " / " << total_events << " = " << static_cast<double>(N_EVENTS_GR[i][j])/total_events
                    << std::endl;   
            sum_pt1_events[j] += N_EVENTS[i][j];
        }
        // print diffs for debugging
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            std::cout << "  pt bin [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "]: " 
                    << sum_pt1_events[j] - N_EVENTS_GR[i][j] << std::endl;
        }
        // for ( int j = 0; j < NPT_BINS; ++j )
        // {
        //     std::cout << "Cent bin [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt bin [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "]: " 
        //             << N_EVENTS[i][j] << " / " << total_events << " = " << static_cast<double>(N_EVENTS[i][j])/total_events
        //             << ", pt1 > " << PT_BINS[j] << ": "
        //             << N_EVENTS_GR[i][j] << " / " << total_events << " = " << static_cast<double>(N_EVENTS_GR[i][j])/total_events
        //             << std::endl;   
        // }
    }

    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            std::cout << "Cent bin [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt bin [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "]: " 
                    << h1_sumeT[i][j] -> GetEntries() << " / " << h3_sumeT_cent_pt1 -> GetEntries() << " = " << static_cast<double>(h1_sumeT[i][j] -> GetEntries())/h3_sumeT_cent_pt1 -> GetEntries()
                    << ", pt1 > " << PT_BINS[j] << ": "
                    << h1_sumeT_gr[i][j] -> GetEntries() << " / " << h3_sumeT_cent_pt1 -> GetEntries() << " = " << static_cast<double>(h1_sumeT_gr[i][j] -> GetEntries())/h3_sumeT_cent_pt1 -> GetEntries()
                    << std::endl;   
        }
    }
    std::cout << "Finished processing entries." << std::endl;
    std::cout << "pt1_reco (tot, fraction): " << n_reco_pt1 << " / " << nentries << " = " << static_cast<double>(n_reco_pt1)/nentries << std::endl;
    std::cout << "pt2_reco (tot, fraction): " << n_reco_pt2 << " / " << nentries << " = " << static_cast<double>(n_reco_pt2)/nentries << std::endl;

    fout -> cd();
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            h1_sumeT[i][j] -> Write();
            h1_sumeT_gr[i][j] -> Write();
        }
    }
    h3_sumeT_cent_pt1 -> Write();
    // tout -> Write();
    fout -> Close();
    
    fin -> Close();
    // for ( int i = 0; i < NCENT_BINS; ++i )    {
    //     for ( int j = 0; j < NPT_BINS; ++j )
    //     {
    //         delete sel[i][j];
    //         delete sel_gr[i][j];
    //     }
    // }
    std::cout << "Done." << std::endl;
    return 0;
}
TH1D * get_hist ( const std::string & wfile, const std::string & histbase, const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
{
    auto histname = get_histname(histbase, icent, fcent, pt_min, pt_max );
    auto fin = TFile::Open( wfile.c_str(), "READ" );
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open weight file: " << wfile << std::endl; return nullptr; }
    auto h = (TH1D *) fin -> Get( histname.c_str() );
    if ( !h ) { std::cerr << "Error: Could not find histogram: " << histname << " in file: " << wfile << std::endl; fin -> Close(); return nullptr; }
    h -> SetDirectory(0);
    fin -> Close();
    return h;
}
TH1D * get_weights( const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
{
    // auto wfile_sim = get_wfilename( get_simfile(), icent, fcent, pt_min, pt_max );
    // auto wfile_data = get_wfilename( get_datafile(), icent, fcent, pt_min, pt_max );
    auto wfile_sim = get_wfile( get_simfile() );
    auto wfile_data = get_wfile( get_datafile() );
    auto h_sim = (TH1D *) get_hist( wfile_sim, HISTNAME,  icent, fcent, pt_min, pt_max );
    auto h_data = (TH1D *) get_hist( wfile_data, HISTNAME, icent, fcent, pt_min, pt_max );
    if ( !h_sim || !h_data )
    {
        std::cerr << "Error: Failed to get histograms for weights." << std::endl;
        return nullptr;
    }
    h_sim -> SetDirectory(0);
    h_data -> SetDirectory(0);

    // h_sim -> Scale( 1.0 / h_sim -> GetEntries() );
    // h_data -> Scale( 1.0 / h_data -> GetEntries() );
    auto h_weight = (TH1D *) h_data -> Clone( Form("h_weight_cent_%d-%d_pt_%d-%d", (int)icent, (int)fcent, (int)pt_min, (int)pt_max) );
    h_weight -> SetDirectory(0);
    h_weight -> Divide( h_sim );
    return h_weight;
}
int init_weights_all( const bool overwrite = false )
{

    std::cout << "Initializing weights ..." << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", WEIGHT_DIR.c_str()) );
    std::string wfile_sim = get_wfile( get_simfile() );
    std::string wfile_data = get_wfile( get_datafile() );
    if ( gSystem -> AccessPathName( wfile_sim.c_str() ) || overwrite )
    {
        calc_weights_all( get_simfile(), wfile_sim );
    }
    else
    {
        std::cout << "Weight file already exists: " << wfile_sim << std::endl;
    }
    if ( gSystem -> AccessPathName( wfile_data.c_str() ) || overwrite )
    {
        calc_weights_all( get_datafile(), wfile_data );
    }
    else
    {
        std::cout << "Weight file already exists: " << wfile_data << std::endl;
    }

    return 0;
}
std::string get_dphi_sim( const std::string & infile , const bool gr = false , const bool overwrite = false )
{

    // see if it already exists
    gSystem -> Exec( Form("mkdir -p %s", DPHI_DIR.c_str()) );
    auto filename = get_dphifile( infile , gr ? "gr" : "" );
    if ( gSystem -> AccessPathName( filename.c_str() ) || overwrite )
    {
        std::cout << "dphi file does not exist. Calculating now: " << filename << std::endl;        
        
        auto fin = TFile::Open( infile.c_str(), "READ" );
        std::cout << "Opened file: " << infile << std::endl;
        if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return ""; }
        auto t = (TTree*)fin -> Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; fin -> Close(); return ""; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; fin -> Close(); return ""; }
        t -> SetBranchStatus("*", false); // disable all branches


        // load weights if needed
        TH1D * h1_weights [ NCENT_BINS ][ NPT_BINS ];
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            for ( int j = 0; j < NPT_BINS; ++j )
            {
                if ( !gr )
                {
                    h1_weights[i][j] = (TH1D *) get_weights( CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ) -> Clone( Form("h_weight_cent_%d-%d_pt_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
                }
                else
                {
                    h1_weights[i][j] = (TH1D *) get_weights( CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], -1 ) -> Clone( Form("h_weight_cent_%d-%d_pt_%d-gr", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j]) );
                }
            }
        }

        for ( int i = 0; i <= NSUMET_BINS; ++i )
        {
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

        TH2D * h2_cent_sumeT[ NCENT_BINS ][ NPT_BINS ];
        TH1D * h1_cent[ NCENT_BINS ][ NPT_BINS ];
        TH1D * h1_sumeT[ NCENT_BINS ][ NPT_BINS ];

        TH1D * h1_dphi[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched
        TH1D * h1_dphi_deta[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched  
        TH1D * h1_dphi_excl[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched

        TH1D * h1_pt1[ NCENT_BINS  ][ NPT_BINS + 1][ 3 ];
        TH1D * h1_pt2[ NCENT_BINS ][ NPT_BINS + 1][ 3 ];
        TH1D * h1_pt[ NCENT_BINS ][ NPT_BINS + 1  ][ 3 ];

        TH1D * h1_dphi_spy[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // jet10, jet20, jet30
        TH1D * h1_dphi_spy_w[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // jet10, jet20, jet30
        TH1D * h1_dphi_spy_ww[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // jet10, jet20, jet30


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

                        name = Form("h1_dphi_spy_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k );
                        h1_dphi_spy[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
                        h1_dphi_spy_w[i][j][l][k] = new TH1D( Form("h1_dphi_spy_w_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ), Form("h1_dphi_spy_w_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ), NDPHI_BINS, DPHII, DPHIF);
                        h1_dphi_spy_ww[i][j][l][k] = new TH1D( Form("h1_dphi_spy_ww_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ), Form("h1_dphi_spy_ww_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ), NDPHI_BINS, DPHII, DPHIF);
                        // name = get_histname( Form("h1_dphi_spy_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                        // h1_dphi_spy[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
                        // name = get_histname( Form("h1_dphi_spy_w_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                        // h1_dphi_spy_w[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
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

            // if ( pt_sample != 10 ) 
            // {
                // continue;    
            // }
            // ; // skip jet10 sample for now since it's mostly empty and causing issues with weight calculation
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
                // weight_val *= h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
                weight_sumet = h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
                weight_val *= weight_sumet;
                // weight_val = h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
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

            int _pt_sample = (int)pt_sample /10; 
            _pt_sample--; // convert to 0-based index
            if ( _pt_sample >= 0 && _pt_sample < 3  )
            {
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    if ( pt2 >= PT_BINS[j] && pt2 < PT_BINS[j+1] )
                    {
                        float dphi = AnaUtils::dphi_wrap( r_phi -> at(pt1_id), r_phi -> at(pt2_id) );
                        h1_dphi_spy[cent_bin][pt_bin][j][_pt_sample] -> Fill( dphi  ); // unweighted for spy plot
                        h1_dphi_spy_w[cent_bin][pt_bin][j][_pt_sample] -> Fill( dphi, weight_sumet  ); // weighted for spy plot
                        h1_dphi_spy_ww[cent_bin][pt_bin][j][_pt_sample] -> Fill( dphi, weight ); // weighted for spy plot
                    }
                }
            }
            else std::cerr << "Warning: pt_sample out of expected range (1-2): " << _pt_sample << std::endl;
            
            
            for ( size_t i = 0; i < r_pt -> size(); ++i )
            {
                bool is_matched = false; // is_matched_vec[i];
                // if ( r_tid -> at(i) >= 0 ) is_matched = true;
                for ( size_t j = 0; j < t_rid -> size(); ++j )
                {
                    if ( t_pt -> at(j) < 5 ) continue; // only consider matched tracks with pt > 20 GeV to avoid spurious matches
                    float teta = t_eta -> at(j);
                    float tphi = t_phi -> at(j);
                    if ( AnaUtils::calc_dr( r_eta -> at(i), r_phi -> at(i), teta, tphi ) < DR_CUT ) is_matched = true;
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

        } // end loop over entries

        // print matching stats
        TH2D * h2_match_frac[NCENT_BINS];
        TH2D * h2_unmatch_frac[NCENT_BINS];
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            h2_match_frac[i] = new TH2D( Form("h2_match_frac_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_match_frac_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
            h2_unmatch_frac[i] = new TH2D( Form("h2_unmatch_frac_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_unmatch_frac_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
            int _all = 0, _matched = 0, _unmatched = 0;
            for ( int j = 0; j < NPT_BINS; ++j )
            {
               for ( int l = 0; l < NPT_BINS; ++l )
               {
                    // if ( l > j ) continue; // only print for pt2 bins <= pt1 bin
                    // NCENT_BINS
                    _all += n_all[i][j][l];
                    _matched += n_matched[i][j][l];
                    _unmatched += n_unmatched[i][j][l];

                    h2_match_frac[i] -> SetBinContent( j+1, l+1, (n_all[i][j][l] > 0 ? static_cast<double>(n_matched[i][j][l])/n_all[i][j][l] : 0) );
                    h2_unmatch_frac[i] -> SetBinContent( j+1, l+1, (n_all[i][j][l] > 0 ? static_cast<double>(n_unmatched[i][j][l])/n_all[i][j][l] : 0) );
                    if (l > j ) continue; // only fill for pt2 bins <= pt1 bin
                    std::cout << "Cent bin [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt1 bin [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "], pt2 bin [" << PT_BINS[l] << ", " << PT_BINS[l+1] << "]: "
                            << n_all[i][j][l] << " total, " << n_matched[i][j][l] << " matched, " << n_unmatched[i][j][l] << " unmatched, "
                            << (n_all[i][j][l] > 0 ? static_cast<double>(n_matched[i][j][l])/n_all[i][j][l] : 0) * 100.0 << "% matched"
                            << std::endl;
               }
            }
            std::cout << "Cent bin [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "]: "
                    << _all << " total, " << _matched << " matched, " << _unmatched << " unmatched, "
                    << (_all > 0 ? static_cast<double>(_matched)/_all : 0) * 100.0 << "% matched"
                    << std::endl;
        }


        std::cout << "Finished processing entries." << std::endl;
        auto fout = TFile::Open( filename.c_str(), "RECREATE" );
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            h2_match_frac[i] -> Write();
            h2_unmatch_frac[i] -> Write();
        }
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
                        h1_dphi_spy[i][j][l][k] -> Write();
                        h1_dphi_spy_w[i][j][l][k] -> Write();
                        h1_dphi_spy_ww[i][j][l][k] -> Write();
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
        std::cout << "Finished writing output file: " << filename << std::endl;
        fin -> Close();
        std::cout << "Finished calculating dphi for file: " << infile << std::endl;

    } // end if file doesn't exist or overwrite

    else
    {
        std::cout << "dphi file already exists: " << filename << std::endl;
    }
    return filename;
    
}
std::string get_dphi_data( const std::string & infile , const bool overwrite = false )
{

    // see if it already exists
    gSystem -> Exec( Form("mkdir -p %s", DPHI_DIR.c_str()) );
    auto filename = get_dphifile( infile );
    if ( gSystem -> AccessPathName( filename.c_str() ) || overwrite )
    {
        std::cout << "dphi file does not exist. Calculating now: " << filename << std::endl;        
        
        auto fin = TFile::Open( infile.c_str(), "READ" );
        std::cout << "Opened file: " << infile << std::endl;
        if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return ""; }
        auto t = (TTree*)fin -> Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; fin -> Close(); return ""; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; fin -> Close(); return ""; }
        t -> SetBranchStatus("*", false); // disable all branches

        for ( int i = 0; i <= NSUMET_BINS; ++i )
        {
            SUMET_BINS[i] = SUMET_MIN + i * (SUMET_MAX - SUMET_MIN) / NSUMET_BINS;
        }
            
        double weight = 1.0;
        int cent = -1;
        float zvrtx = -999;
        float sumeT = 0;
        std::vector< float > * r_pt = 0;
        std::vector< float > * r_eta = 0;
        std::vector< float > * r_phi = 0;
        std::vector< float > * r_e = 0;
        std::vector< float > * r_pt_un = 0;
        std::vector< float > * r_e_un = 0;
        {
            t -> SetBranchStatus("weight", true);
            t -> SetBranchAddress("weight", &weight);
            t -> SetBranchStatus("cent", true);
            t -> SetBranchAddress("cent", &cent);
            t -> SetBranchStatus("zvrtx", true);
            t -> SetBranchAddress("zvrtx", &zvrtx);
            t -> SetBranchStatus(SUMET_BRANCH.c_str(), true);
            t -> SetBranchAddress(SUMET_BRANCH.c_str(), &sumeT);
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

        TH2D * h2_cent_sumeT[ NCENT_BINS ][ NPT_BINS ];
        TH1D * h1_cent[ NCENT_BINS ][ NPT_BINS ];
        TH1D * h1_sumeT[ NCENT_BINS ][ NPT_BINS ];

        TH1D * h1_dphi[ NCENT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched
        TH1D * h1_dphi_deta[ NCENT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched  
        TH1D * h1_dphi_excl[ NCENT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched

        TH1D * h1_pt1[ NCENT_BINS  ][ NPT_BINS + 1][ 1 ];
        TH1D * h1_pt2[ NCENT_BINS ][ NPT_BINS + 1][ 1 ];
        TH1D * h1_pt[ NCENT_BINS ][ NPT_BINS + 1  ][ 1 ];


        std::vector< std::string > dphi_suffixes = {"all" };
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

                for ( int k = 0; k < 1; ++k )
                {
                    
                    name = get_histname( Form("h1_dphi_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_dphi[i][j][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
                    name = get_histname( Form("h1_dphi_deta_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_dphi_deta[i][j][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
                    name = get_histname( Form("h1_dphi_excl_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_dphi_excl[i][j][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
             
                    name = get_histname( Form("h1_pt1_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_pt1[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                    name = get_histname( Form("h1_pt2_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_pt2[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                    name = get_histname( Form("h1_pt_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_pt[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                }

            }
            for (int k = 0; k < 1; ++k )
            {
                h1_pt1[i][NPT_BINS][k] = new TH1D( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), 100, 0, 100 );
                h1_pt2[i][NPT_BINS][k] = new TH1D( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), 100, 0, 100 );
                h1_pt[i][NPT_BINS][k] = new TH1D( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()), 100, 0, 100 );
            }
        }

        std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;
        std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;

        // loop over entries
        int n_all[ NCENT_BINS ][ NPT_BINS ] = {0};
        int n_matched[ NCENT_BINS ][ NPT_BINS ] = {0};
        int n_unmatched[ NCENT_BINS ][ NPT_BINS ] = {0};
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



            double weight_val = 1.0;
            h2_cent_sumeT[cent_bin][pt_bin] -> Fill( cent, sumeT, weight_val );
            h1_cent[cent_bin][pt_bin] -> Fill( cent, weight_val );
            h1_sumeT[cent_bin][pt_bin] -> Fill( sumeT, weight_val );

            // calculate dphi and fill histograms
            for ( size_t i = 0; i < r_pt -> size(); ++i )
            {
                bool is_matched = false;
                std::vector< int > indices_to_fill {0}; // all

                float dphi = AnaUtils::dphi_wrap( r_phi -> at(pt1_id), r_phi -> at(i) );
                float deta = AnaUtils::deta_abs( r_eta -> at(pt1_id), r_eta -> at(i) );
                n_all[cent_bin][pt_bin]++;
                if ( is_matched ) n_matched[cent_bin][pt_bin]++;
                else n_unmatched[cent_bin][pt_bin]++;

                for ( auto idx : indices_to_fill )
                {
                    
                    h1_pt[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );

                    if ( i == (size_t)pt1_id ) 
                    {
                        h1_pt1[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );
                        continue; // skip filling dphi for the leading jet
                    }

                    if ( i == (size_t)pt2_id )
                    {
                        h1_pt2[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );
                        h1_dphi_excl[cent_bin][pt_bin][idx] -> Fill( dphi, weight_val );
                    }

                    h1_dphi[cent_bin][pt_bin][idx] -> Fill( dphi, weight_val );
                    
                    if ( deta >= DETA_CUT )
                    {
                        h1_dphi_deta[cent_bin][pt_bin][idx] -> Fill( dphi, weight_val );
                    }
                } // end incides_to_fill loop
            } // end loop over jets

        } // end loop over entries

        // print matching stats
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            int _all = 0, _matched = 0, _unmatched = 0;
            for ( int j = 0; j < NPT_BINS; ++j )
            {
                int all = n_all[i][j];
                int matched = n_matched[i][j];
                int unmatched = n_unmatched[i][j];
                double matched_frac = (all > 0) ? static_cast<double>(matched)/all : 0;
                double unmatched_frac = (all > 0) ? static_cast<double>(unmatched)/all : 0;
                std::cout << "Cent bin [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt bin [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "]: "
                        << "All: " << all << ", Matched: " << matched << " (" << matched_frac*100 << "%), Unmatched: " << unmatched << " (" << unmatched_frac*100 << "%)" << std::endl;
                _all += all;
                _matched += matched;
                _unmatched += unmatched;
            }
            double matched_frac = (_all > 0) ? static_cast<double>(_matched)/_all : 0;
            double unmatched_frac = (_all > 0) ? static_cast<double>(_unmatched)/_all : 0;
            std::cout << "Cent bin [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], all pt bins combined: "
                    << "All: " << _all << ", Matched: " << _matched << " (" << matched_frac*100 << "%), Unmatched: " << _unmatched << " (" << unmatched_frac*100 << "%)" << std::endl;
        }
        


        std::cout << "Finished processing entries." << std::endl;
        auto fout = TFile::Open( filename.c_str(), "RECREATE" );
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            for ( int j = 0; j < NPT_BINS; ++j )
            {
                h2_cent_sumeT[i][j] -> Write();
                h1_cent[i][j] -> Write();
                h1_sumeT[i][j] -> Write();
                for ( int k = 0; k < 1; ++k )
                {
                    h1_dphi[i][j][k] -> Write();
                    h1_dphi_deta[i][j][k] -> Write();
                    h1_dphi_excl[i][j][k] -> Write();
                    h1_pt1[i][j][k] -> Write();
                    h1_pt2[i][j][k] -> Write();
                    h1_pt[i][j][k] -> Write();
                }
            }
            for ( int k = 0; k < 1; ++k )
            {
                h1_pt1[i][NPT_BINS][k] -> Write();
                h1_pt2[i][NPT_BINS][k] -> Write();
                h1_pt[i][NPT_BINS][k] -> Write();
            }
        }
       
        fout -> Close();
        std::cout << "Finished writing output file: " << filename << std::endl;
        fin -> Close();
        std::cout << "Finished calculating dphi for file: " << infile << std::endl;

    } // end if file doesn't exist or overwrite

    else
    {
        std::cout << "dphi file already exists: " << filename << std::endl;
    }
    return filename;
    
}

static double func( double * x, double * par )
{
    double phi = x[0];
    double N   = par[0];
    double mod = 0.0;
    for ( int i = 1; i < 6; ++i ) mod += 2.0*par[i]*cos( static_cast<double>(i+1)*phi );
    return N * (1 + mod );
}
// struct fitDets
// {
//     fitDets( int order, double minx, double maxx, const std::string & opts ) : _order(order), _minx(minx), _maxx(maxx), _opts(opts) {}
    
//     int order() const { return _order; }
//     double minx() const { return _minx; }
//     double maxx() const { return _maxx; }
//     std::string opts() const { return _opts; }
    
//     void order( int o ) { _order = o; }
//     void minx( double m ) { _minx = m; }
//     void maxx( double m ) { _maxx = m; }
//     void opts( const std::string & o ) { _opts = o; }

//     void setFitRes( TF1 * fit  )
//     {
//         if ( !fit ) return;
//         _N = fit -> GetParameter(0);
//         _v2 = fit -> GetParameter(1);
//         _v3 = fit -> GetParameter(2);
//         _v4 = fit -> GetParameter(3);
//         _v5 = fit -> GetParameter(4);

//         _N_err = fit -> GetParError(0);
//         _v2_err = fit -> GetParError(1);
//         _v3_err = fit -> GetParError(2);
//         _v4_err = fit -> GetParError(3);
//         _v5_err = fit -> GetParError(4);

  
//         _chi2 = fit -> GetChisquare();
//         _ndf = fit -> GetNDF();
//         _pval = fit -> GetProb();
//         // memset( _cov, 0, sizeof(_cov) );

        
//     }
//     std::tuple< double, double, double, double, double > getFitParams() const { return { _N, _v2, _v3, _v4, _v5 }; }
//     std::tuple< double, double, double, double, double > getFitErrors() const { return { _N_err, _v2_err, _v3_err, _v4_err, _v5_err }; }
//     std::tuple< double, double, double > getFitChi2NDFPval() const { return { _chi2, _ndf, _pval }; }
//     std::vector< double > getCovarianceMatrix() const {
//         std::vector< double > cov(15, 0.0);
//         for ( int i = 0; i < 5; ++i )
//         {
//             for ( int j = i; j < 5; ++j )
//             {
//                 int idx = (i*5 + j) - (i*(i+1))/2; // index in the 15-element array
//                 cov[idx] = _cov[idx];
//             }
//         }
//         return cov;
//     }
//     double chi2ndf() const { return _ndf > 0 ? _chi2/_ndf : 0.0; }
//     double pval() const { return _pval; }

//     TF1 * getFitFunction( const char * name = "fit_func" ) const
//     {
//         TF1 * fit = new TF1( name, "[0]*(1 + 2*[1]*cos(2*x) + 2*[2]*cos(3*x) + 2*[3]*cos(4*x) + 2*[4]*cos(5*x))", _minx, _maxx );
//         fit -> SetParameter(0, _N);
//         fit -> SetParameter(1, _v2);
//         fit -> SetParameter(2, _v3);
//         fit -> SetParameter(3, _v4);
//         fit -> SetParameter(4, _v5);
//         return fit;
//     }
//     void setStatus( int s ) { _status = s; }
//     int status() const { return _status; }
//  private:
    
//     int _order {-1};
//     double _minx = -1, _maxx = -1;
//     std::string _opts {""};

//     int _status = 0; // 0 = not fit, 1 = success, -1 = failed
//     double _N = 0.0, _v2 = 0.0, _v3 = 0.0, _v4 = 0.0, _v5 = 0.0;
//     double _N_err = 0.0, _v2_err = 0.0, _v3_err = 0.0, _v4_err = 0.0, _v5_err = 0.0;
//     double _chi2 = 0.0, _ndf = 1.0, _pval = 0.0;
//     double _cov[15] = {0.0}; // covariance matrix elements for N, v2, v3, v4, v5 (symmetric 5x5 matrix has 15 unique elements)


// };

const int HARM_ORDERS = 4;
static std::vector< std::string > gen_f_combs( const std::vector< std::string > & opts )
{
    const int n = static_cast< int >(opts.size());
    const int total = 1 << n;
    std::vector<std::string> result {};
    for (int mask = 0; mask < total; ++mask)
    {
        std::string s;
        for (int j = 0; j < n; ++j)
        {
            if ( mask & (1 << j) ) s += opts[j];
        }
        result.push_back(s);
    }
    return result;
}

static std::vector< std::string > gen_combs( 
    const std::string & k_opts = "0Q",
    const std::vector< std::string > & w_opts = { "W", "WW" , "" },
    const std::vector< std::string > & f_opts = { "M", "E", "P" },
    const std::vector< std::string > & r_opts = {"R"} )
{
    auto f_combs = gen_f_combs( f_opts );
    std::vector< std::string > all_combs {};
    for ( const auto & w : w_opts )
    {
        for ( const auto & f : f_combs )
        {
            // check that "W" ins't in both w and f
            if ( w.find("W") != std::string::npos && f.find("W") != std::string::npos ) continue; // skip invalid combinations
            for ( const auto & r : r_opts )
            {
                all_combs.push_back( Form("%s%s%s%s", k_opts.c_str(), w.c_str(), f.c_str(), r.c_str()) );
            }
        }
    }
    return all_combs;
}
const std::vector< std::string > ALL_OPTS  = gen_combs(
    "0Q", // k_opts
    { "W", "WW" , "" }, // w_opts
    { "M", "E", "P" }, // f_opts
    {"R"} // r_opts
);
const int N_OPTS = ALL_OPTS.size();
int N_DRANGE = -1;
int NUM_LOWBINS = -1;
int NUM_HIGHBINS = -1;
int IX_MIN = -1;
int IX_MAX = -1;
int FX_MIN = -1;
int FX_MAX = -1;
const std::pair< double, double > SPACE_MIN { 0.0 , 0.1 };
const std::pair< double, double > SPACE_MAX { 2.0 , TMath::Pi() - 0.6 };
void init_range( TH1D * h )
{

    std::cout << "Initializing fit range based on histogram: " << h -> GetName() << std::endl;
    IX_MIN = h -> FindBin( SPACE_MIN.first );
    IX_MAX = h -> FindBin( SPACE_MIN.second );
    FX_MIN = h -> FindBin( SPACE_MAX.first );
    FX_MAX = h -> FindBin( SPACE_MAX.second );
    // make sure they are all within the histogram range
    IX_MIN = std::max( IX_MIN, 1 );
    IX_MAX = std::min( IX_MAX, h -> GetNbinsX() );
    FX_MIN = std::max( FX_MIN, 1 );
    FX_MAX = std::min( FX_MAX, h -> GetNbinsX() );
    if ( IX_MAX < IX_MIN ) 
    {
        auto temp = IX_MIN;
        IX_MIN = IX_MAX;
        IX_MAX = temp;
    }
    if ( FX_MAX < FX_MIN )
    {
        auto temp = FX_MIN;
        FX_MIN = FX_MAX;
        FX_MAX = temp;
    }
    
    NUM_LOWBINS = IX_MAX - IX_MIN + 1;
    NUM_HIGHBINS = FX_MAX - FX_MIN + 1;
    N_DRANGE = NUM_LOWBINS * NUM_HIGHBINS;
    std::cout << "Initialized fit range: IX_MIN = " << IX_MIN << ", IX_MAX = " << IX_MAX << ", FX_MIN = " << FX_MIN << ", FX_MAX = " << FX_MAX << std::endl;
    std::cout << "Number of bins in low range: " << NUM_LOWBINS << ", Number of bins in high range: " << NUM_HIGHBINS << ", Total bins in fit range: " << N_DRANGE << std::endl;
    std::cout << "Fit range in x: [" << h -> GetBinLowEdge(IX_MIN) << ", " << h -> GetBinLowEdge(IX_MAX) + h -> GetBinWidth(IX_MAX) << "] and [" << h -> GetBinLowEdge(FX_MIN) << ", " << h -> GetBinLowEdge(FX_MAX) + h -> GetBinWidth(FX_MAX) << "]" << std::endl;

    return;
}

TF1 * init_func ( 
    const char * name,
    const double n0, 
    const int order , 
    const double minx = 0.0, const double maxx = TMath::Pi() )
{
    TF1 * f = new TF1( name, func, minx, maxx, 5 );
    f -> SetParNames( "N", "v2", "v3", "v4", "v5" );
    f -> SetParLimits( 0, 0.0, 1e9 );
    f -> SetParameter( 0, n0 );
    for ( int k = 1 ; k <= 4; ++k ) f -> SetParLimits( k, 0.0, 0.5 );
    // fix unused parameters to 0
    for ( int k = order + 1; k <= 4; ++k ) f -> FixParameter( k, 0.0 );
    // init used parameters to 0
    for ( int k = 1; k <= order; ++k ) f -> SetParameter( k, 0.0 );
    return f;
}
    
ROOT::Math::MinimizerOptions::SetDefaultMinimizer("Minuit2");
void fitDeltaPhi( TH1D * h , const std::string & outputfile, const std::pair< double, double > raw_sig , const std::pair< double, double > true_sig  )
{
    std::cout << "Fitting delta phi histogram: " << h -> GetName();
    std::cout << " with initial signal estimate: " << raw_sig.first << " +/- " << raw_sig.second;
    std::cout << " and true signal estimate: " << true_sig.first << " +/- " << true_sig.second << std::endl;
    
    if ( N_DRANGE < 0 ) 
    {

        init_range( h );
        std::cout << "Number of fit combinations: " << N_OPTS*N_DRANGE*HARM_ORDERS << std::endl;
        // exit(0);
    }
    const double bin_width = h -> GetBinWidth(1);
    std::vector< double > bin_ledge {};
    std::vector< double > bin_hedge {};
    for ( int i = 1; i <= h -> GetNbinsX(); ++i )
    {
        bin_ledge.push_back( h -> GetBinLowEdge(i) );
        bin_hedge.push_back( h -> GetBinLowEdge(i) + bin_width );
    }

    double N, v2, v3, v4, v5, 
        N_err, v2_err, v3_err, v4_err, v5_err, 
        chi2, ndf, pval;
    double chi2ndf;

    double fit_min, fit_max;
    double fit_order;
    int fit_status;
    char fit_opts[20];
    double bkgd = 0.0, bkgd_err = 0.0;
    double sig = 0.0, sig_err = 0.0;
    double ratio = 0.0, ratio_err = 0.0;

    auto fout = new TFile( outputfile.c_str(), "RECREATE" );
    auto t = new TTree( "T", "T" );
    t -> Branch( "fit_order", &fit_order, "fit_order/D" );
    t -> Branch( "fit_status", &fit_status, "fit_status/I" );
    t -> Branch( "opts", &fit_opts, "opts/C" );
    t -> Branch( "fit_min", &fit_min, "fit_min/D" );    
    t -> Branch( "fit_max", &fit_max, "fit_max/D" );

    t -> Branch( "N", &N, "N/D" );
    t -> Branch( "v2", &v2, "v2/D" );
    t -> Branch( "v3", &v3, "v3/D" );
    t -> Branch( "v4", &v4, "v4/D" );
    t -> Branch( "v5", &v5, "v5/D" );
    t -> Branch( "N_err", &N_err, "N_err/D" );
    t -> Branch( "v2_err", &v2_err, "v2_err/D" );
    t -> Branch( "v3_err", &v3_err, "v3_err/D" );
    t -> Branch( "v4_err", &v4_err, "v4_err/D" );
    t -> Branch( "v5_err", &v5_err, "v5_err/D" );
    t -> Branch( "chi2", &chi2, "chi2/D" );
    t -> Branch( "ndf", &ndf, "ndf/D" );
    t -> Branch( "pval", &pval, "pval/D" );
    t -> Branch( "chi2ndf", &chi2ndf, "chi2ndf/D" );
    t -> Branch( "bkgd", &bkgd, "bkgd/D" );
    t -> Branch( "bkgd_err", &bkgd_err, "bkgd_err/D" );
    t -> Branch( "sig", &sig, "sig/D" );
    t -> Branch( "sig_err", &sig_err, "sig_err/D" );
    t -> Branch( "ratio", &ratio, "ratio/D" );
    t -> Branch( "ratio_err", &ratio_err, "ratio_err/D" );
    const double init_N = h -> Integral( SPACE_MIN.first, SPACE_MAX.first );
    
    auto h_copy = (TH1D*) h -> Clone( Form("%s_copy", h -> GetName()) );
    const int colors[] = { kRed, kGreen };
    auto c = new TCanvas( "c", "c", 1600, 1200 );
    c->cd();
    h_copy -> SetLineColor( kBlack );
    h_copy -> Draw( "E" );

    TH1D * h_chi2ndf = new TH1D( "h_chi2ndf", "chi2/ndf distribution", 100, 0, 5 );
    TH1D * h_pval = new TH1D( "h_pval", "p-value distribution", 100, 0, 1 );
    TH2D * h_flow = new TH2D( "h_flow", "Flow parameters vs chi2/ndf", 4, 1.5, 5.5, 100, 0, 0.5 );
    TH1D * h_ratio = new TH1D( "h_ratio", "Signal ratio distribution", 100, 0, 3 );
    int n_passed = 0, n_failed = 0;
    for ( int ix = IX_MIN; ix <= IX_MAX; ++ix )
    {
        for ( int fx = FX_MIN; fx <= FX_MAX; ++fx )
        {
            if ( fx <= ix ) continue; 

            fit_min = bin_ledge[ix-1];
            fit_max = bin_hedge[fx-1];
            for ( int n = 1; n <= HARM_ORDERS; ++n )
            {
                fit_order = n;
                for ( const auto & opts : ALL_OPTS )
                {
                    auto f = (TF1*) init_func( Form("temp_fit_%d_%d_%d", ix, fx, n ), init_N, n  );
                    
                    fit_status = h -> Fit( f, opts.c_str(), "", fit_min, fit_max );
                    if ( fit_status != 0 ) fit_status = -1; // convert ROOT fit status to 1 for success, -1 for failure
                    else fit_status = 1;

                    N = f -> GetParameter(0);
                    v2 = f -> GetParameter(1);
                    v3 = f -> GetParameter(2);
                    v4 = f -> GetParameter(3);
                    v5 = f -> GetParameter(4);
                    N_err = f -> GetParError(0);
                    v2_err = f -> GetParError(1);
                    v3_err = f -> GetParError(2);
                    v4_err = f -> GetParError(3);
                    v5_err = f -> GetParError(4);
                    chi2 = f -> GetChisquare();
                    ndf = f -> GetNDF();
                    pval = f -> GetProb();
                    chi2ndf = (ndf > 0) ? chi2/ndf : 0.0;
                    strncpy( fit_opts, opts.c_str(), sizeof(fit_opts) );      

                    // t -> Fill();
                    // get the yeild of the fit function in the true signal region and raw signal region and fill histograms
                    bkgd = 0.0;
                    auto h_cpcp = (TH1D*) h -> Clone( Form("%s_cpcp", h -> GetName()) );
                    for ( int bin = 1; bin <= h_cpcp -> GetNbinsX(); ++bin )
                    {
                        double x = h_cpcp -> GetBinCenter( bin );
                        double fit_val = f -> Eval( x );
                        double bin_content = h_cpcp -> GetBinContent( bin );
                        double sub = bin_content - fit_val;
                        h_cpcp -> SetBinContent( bin, sub );
                    }
                    bkgd = h_cpcp -> Integral( SIGI, SIGF );

                    delete h_cpcp;
                    bkgd_err = 0;
                    sig = raw_sig.first - bkgd;
                    sig_err = TMath::Sqrt( raw_sig.second*raw_sig.second );
                    ratio = sig/true_sig.first;
                    ratio_err = ratio * TMath::Sqrt( TMath::Power(sig_err/sig, 2) + TMath::Power(true_sig.second/true_sig.first, 2) );
                    h_ratio -> Fill( ratio );
                    if ( fit_status == 1 )
                    {
                        c -> cd();
                        if ( chi2ndf > 0.5 && chi2ndf < 3.5 ) f -> SetLineColorAlpha( colors[1], pval );
                        else f -> SetLineColorAlpha( colors[0], pval );
                        f -> Draw( "SAME" );

                        h_chi2ndf -> Fill( chi2ndf );
                        h_pval -> Fill( pval );
                        for ( int k = 0; k < n; ++k )  h_flow -> Fill( k+2, f -> GetParameter(k+1) );
                        n_passed++;

                        // // get the yeild of the fit function in the true signal region and raw signal region and fill histograms
                        // bkgd = 0.0;
                        // auto h_cpcp = (TH1D*) h -> Clone( Form("%s_cpcp", h -> GetName()) );
                        // for ( int bin = 1; bin <= h_cpcp -> GetNbinsX(); ++bin )
                        // {
                        //     double x = h_cpcp -> GetBinCenter( bin );
                        //     double fit_val = f -> Eval( x );
                        //     double bin_content = h_cpcp -> GetBinContent( bin );
                        //     double sub = bin_content - fit_val;
                        //     h_cpcp -> SetBinContent( bin, sub );
                        // }
                        // bkgd = h_cpcp -> Integral( SIGI, SIGF );

                        // delete h_cpcp;
                        // bkgd_err = 0;
                        // sig = raw_sig.first - bkgd;
                        // sig_err = TMath::Sqrt( raw_sig.second*raw_sig.second );
                        // ratio = sig/true_sig.first;
                        // ratio_err = ratio * TMath::Sqrt( TMath::Power(sig_err/sig, 2) + TMath::Power(true_sig.second/true_sig.first, 2) );
                        // h_ratio -> Fill( ratio );
                    }
                    else
                    {
                        n_failed++;
                    }
                    t -> Fill();
                    delete f;
                    // clear fit results from histogram to avoid interference with next fit
                    N = v2 = v3 = v4 = v5 = 0.0;
                    N_err = v2_err = v3_err = v4_err = v5_err = 0.0;
                    chi2 = ndf = pval = chi2ndf = 0.0;
                    bkgd = 0.0;
                    bkgd_err =  0.0;
                    sig = 0.0;
                    sig_err = 0.0;
                    ratio = 0.0;
                    ratio_err = 0.0;
                    
                } // end loop over options
            }// end loop over options
        } // end loop over fx
    } // end loop over ix
    auto total_fits = n_passed + n_failed;

    fout -> cd();
    c -> Write();
    t -> Write();
    h_chi2ndf -> Write();
    h_ratio -> Write();
    h_pval -> Write();
    h_flow -> Write();
    fout -> Close();
    std::cout << " Total fits: " << total_fits << ", Passed: " << n_passed << ", Failed: " << n_failed << std::endl;
    return;

}

std::string closure( const std::string & infile , const bool overwrite = false )
{
    gSystem -> Exec( Form("mkdir -p %s", CLOSURE_DIR.c_str()) );
    std::string basename = cppBash::basename( infile , true );
    std::string outdir = Form("%s/%s", CLOSURE_DIR.c_str(), basename.c_str() );
    if (overwrite) gSystem -> Exec( Form("rm -rf %s", outdir.c_str()) ); // remove existing directory if it exists
    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );

    
    const std::string listfile = Form("%s/closure_list.txt", outdir.c_str() );
    bool list_exists = std::ifstream( listfile ).good();
    if ( list_exists && !overwrite ) return listfile; // if list file already exists and we're not overwriting, just return the list file path
    gSystem -> Exec( Form("rm -f %s", listfile.c_str()) ); // remove existing list file if it exists
    std::cout << "List file: " << listfile << std::endl;

    auto fin = TFile::Open( infile.c_str(), "READ" );
    std::cout << "Opened file: " << infile << std::endl;
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; exit(1); }
  
    auto sum_yield = []( TH1D * h, double y1, double y2 ) -> std::pair<double, double>
    {
        int bin1 = h -> FindBin( y1 );
        int bin2 = h -> FindBin( y2 );
        // double y = h -> Integral( bin1, bin2 );
        double y_err = 0;
        double y = h -> IntegralAndError( bin1, bin2, y_err );
        // double y_err = h -> IntegralError( bin1, bin2 );
        return std::make_pair( y, y_err );
    };

    const int k = 0; // only do all for now
    std::vector< std::string > dphi_suffixes = {"all", "matched", "unmatched"};

    std::vector< std::string > outfiles = {};
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        std::string centdir = Form("%s/cent_%d-%d", outdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        gSystem -> Exec( Form("mkdir -p %s", centdir.c_str()) );
        for ( int j = 0; j < NPT_BINS; ++j )
        {   
            
            if ( PT_BINS[j] < PT1_START ) continue; // skip pt bins that are outside the range of interest
            std::string ptdir = Form("%s/pt1_%d-%d", centdir.c_str(), (int)PT_BINS[j], (int)PT_BINS[j+1] );
            gSystem -> Exec( Form("mkdir -p %s", ptdir.c_str()) );
            for ( int l = 0; l <= j; ++l )
            {
                if ( PT_BINS[l] < PT2_START ) continue; // skip pt bins that are outside the range of interest
                std::string outfile = Form("%s/c-%d_pt1-%d_pt2-%d.root", ptdir.c_str(), i, j, l );

                std::string name = get_histname( Form("h1_dphi_deta_pt2bin%d_all", l), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                TH1D * h1_dphi_eta = (TH1D *) fin -> Get(get_histname( Form("h1_dphi_deta_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_deta_pt2bin%d_%s_sim", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                if ( !h1_dphi_eta )
                {
                    std::cerr << "Error: histogram " << name << " not found in file " << infile << std::endl;
                    continue;
                }
                auto [ yield, yield_err ] = sum_yield( h1_dphi_eta, FITA, FITB );
                if ( yield == 0 )
                {
                    std::cerr << "Warning: yield is zero for histogram " << name << " in file " << infile << std::endl;
                    continue;
                }
                TH1D * h1_dphi_excl = (TH1D *) fin -> Get(get_histname( Form("h1_dphi_excl_pt2bin%d_all", l), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_excl_pt2bin%d_all_sim", l), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                if ( !h1_dphi_excl )                {
                    std::cerr << "Error: histogram " << name << " not found in file " << infile << std::endl;
                    continue;
                }
                auto [ excl_yield, excl_yield_err ] = sum_yield( h1_dphi_excl, YI, YF );
                auto [ deta_yield, deta_yield_err ] = sum_yield( h1_dphi_eta, YI, YF );
                if ( excl_yield == 0 )
                {
                    std::cerr << "Warning: yield is zero for histogram " << name << " in file " << infile << std::endl;
                    continue;
                }
                if ( deta_yield == 0 )
                {
                    std::cerr << "Warning: yield is zero for deta " << name << " in file " << infile << std::endl;
                    continue;
                }
                TH1D * h1_dphi_exlc_matched = (TH1D *) fin -> Get(get_histname( Form("h1_dphi_excl_pt2bin%d_matched", l), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_excl_pt2bin%d_matched_sim", l), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                if ( !h1_dphi_exlc_matched )                {
                    std::cerr << "Error: histogram " << name << " not found in file " << infile << std::endl;
                    continue;
                }


                double ratio = excl_yield / deta_yield;
                h1_dphi_eta -> Scale( ratio );
                auto [ myield, myield_err ] = sum_yield( h1_dphi_excl, SIGI, SIGF );
                auto [ tyield, tyield_err ] = sum_yield( h1_dphi_exlc_matched, SIGI, SIGF );
                std::cout << "Fitting histogram: " << h1_dphi_eta -> GetName() << " with yield in signal region: " << myield << " +/- " << myield_err << " and true yield: " << tyield << " +/- " << tyield_err << std::endl;
                // exit(0);

                fitDeltaPhi( h1_dphi_eta, outfile , std::pair<double, double>( myield, myield_err ), std::pair<double, double>( tyield, tyield_err ) );
                //  exit(0);
                outfiles.push_back( outfile );
            } // pt2 bin
        } // pt1 bin
    } // cent bin
  
    std::ofstream ofs( listfile );
    for ( const auto & f : outfiles ) ofs << f << std::endl;
    ofs.close();

    std::cout << "Finished closure test for file: " << infile << std::endl;
    fin -> Close();
    
    return listfile;
}

int parse_results( const std::string & infile , const std::string & outfile = "parsed_results.root" )
{

    TH1D * h1_dphi_eta[NCENT_BINS][NPT_BINS][NPT_BINS];
    auto hfin = TFile::Open( infile.c_str(), "READ" );
    if ( !hfin || !hfin -> IsOpen() )
    {
        std::cerr << "Error: Could not open input file: " << infile << std::endl;
        return -1;
    }
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( PT_BINS[j] < PT1_START ) continue;
            for ( int l = 0; l <= j; ++l )
            {
                if ( PT_BINS[l] < PT2_START ) continue;
                // std::string name = get_histname( Form("h1_dphi_deta_pt2bin%d_all", l), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );

                std::string name = get_histname( Form("h1_dphi_deta_pt2bin%d_all", l), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                h1_dphi_eta[i][j][l] = (TH1D *) hfin -> Get( name.c_str() );
                if ( !h1_dphi_eta[i][j][l] )
                {
                    std::cerr << "Error: histogram " << name << " not found in file " << infile << std::endl;
                    continue;
                }
            }
        }
    }
    auto fout = new TFile( outfile.c_str(), "RECREATE" );
    auto tout = new TTree( "T", "T" );

    int cent_bin, pt1_bin, pt2_bin;
    double fit_order;
    int fit_status;
    double fit_min, fit_max;
    char fit_opts[20];
    double parms[5][2]; // N, v2, v3, v4, v5 and their errors
    double chi2, ndf, pval, chi2ndf;
    double bkgd, bkgd_err, sig, sig_err, ratio, ratio_err;
    tout -> Branch( "cent_bin", &cent_bin, "cent_bin/I" );
    tout -> Branch( "pt1_bin", &pt1_bin, "pt1_bin/I" );
    tout -> Branch( "pt2_bin", &pt2_bin, "pt2_bin/I" );
    tout -> Branch( "fit_order", &fit_order, "fit_order/D" );
    tout -> Branch( "fit_status", &fit_status, "fit_status/I" );
    tout -> Branch( "opts", &fit_opts, "opts/C" );  
    tout -> Branch( "fit_min", &fit_min, "fit_min/D" );
    tout -> Branch( "fit_max", &fit_max, "fit_max/D" );
    tout -> Branch( "params", &parms, "params[5][2]/D" ); // N, v2, v3, v4, v5 and their errors
    tout -> Branch( "chi2", &chi2, "chi2/D" );
    tout -> Branch( "ndf", &ndf, "ndf/D" );
    tout -> Branch( "pval", &pval, "pval/D" );
    tout -> Branch( "chi2ndf", &chi2ndf, "chi2ndf/D" );
    tout -> Branch( "bkgd", &bkgd, "bkgd/D" );
    tout -> Branch( "bkgd_err", &bkgd_err, "bkgd_err/D" );
    tout -> Branch( "sig", &sig, "sig/D" );
    tout -> Branch( "sig_err", &sig_err, "sig_err/D" );
    tout -> Branch( "ratio", &ratio, "ratio/D" );
    tout -> Branch( "ratio_err", &ratio_err, "ratio_err/D" );

    
    std::string basename = cppBash::basename( infile , true );
    std::string outdir = Form("%s/%s", CLOSURE_DIR.c_str(), basename.c_str() );
    int nfits[NCENT_BINS][NPT_BINS][NPT_BINS];
    int ngoodfits[NCENT_BINS][NPT_BINS][NPT_BINS];
    int missingfile[NCENT_BINS][NPT_BINS][NPT_BINS];
    memset( nfits, 0, sizeof(nfits) );
    memset( ngoodfits, 0, sizeof(ngoodfits) );
    memset( missingfile, 0, sizeof(missingfile) );
    std::cout << "Parsing fit results from closure test output directory: " << outdir << std::endl;
    TH2D * h_bins_with_fits[NCENT_BINS];
    TH2D * h_bins_with_goodfits[NCENT_BINS];


    int NBINS = NCENT_BINS * NPT_BINS * NPT_BINS;
    TH1D * h_best_chi2ndf = new TH1D( "h_best_chi2ndf", "Best chi2/ndf for each bin", NBINS, 0.5, NBINS+0.5 );
    TH1D * h_best_pval = new TH1D( "h_best_pval", "Best p-value for each bin", NBINS, 0.5, NBINS+0.5 );
    TProfile * p_chi2ndf = new TProfile( "p_chi2ndf", "Best chi2 for each bin", NBINS, 0.5, NBINS+0.5 );
    TH1D * h_nfits = new TH1D( "h_nfits", "Number of fits for each bin", NBINS, 0.5, NBINS+0.5 );
    TH1D * h_ngoodfits = new TH1D( "h_ngoodfits", "Number of good fits for each bin", NBINS, 0.5, NBINS+0.5 );
    TH1D * h_best_ratio = new TH1D( "h_best_ratio", "Signal ratio for best fit for each bin",  NBINS, 0.5, NBINS+0.5 );


    TH1D * h_ratio_passed = new TH1D( "h_ratio_passed", "Signal ratio for passed fits for each bin",  100, 0, 3 );
    TH2D * h_chindf_vs_pval = new TH2D( "h_chindf_vs_pval", "chi2/ndf vs p-value for all fits", 100, 0, 10, 100, 0, 1 );
    std::string plotdir= "fit_quality_plots";
    gSystem -> Exec( Form("mkdir -p %s", plotdir.c_str()) );
    TCanvas * c1 = new TCanvas( "c1", "c1", 1200, 1200 );

    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h_bins_with_fits[i] = new TH2D( Form("h_bins_with_fits_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), Form("Bins with fits for centrality %d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h_bins_with_goodfits[i] = new TH2D( Form("h_bins_with_goodfits_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), Form("Bins with good fits for centrality %d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( PT_BINS[j] < PT1_START )  continue; // skip pt bins that are outside the range of interest
            for ( int l = 0; l <= j; ++l )
            {
                if ( PT_BINS[l] < PT2_START ) continue; // skip pt bins that are outside the range of interest
                

                std::string file = Form("%s/cent_%d-%d/pt1_%d-%d/c-%d_pt1-%d_pt2-%d.root", outdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], i, j, l );
                if (gSystem -> AccessPathName( file.c_str() ) )
                {
                    continue;
                }
                h_bins_with_fits[i] -> SetBinContent( j+1, l+1, 1 );
                missingfile[i][j][l] = 1;
               
                // std::cout << "Parsing fit results from file: " << file << std::endl;
                auto fin = TFile::Open( file.c_str(), "READ" );
            
                if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << file << std::endl; continue; }
                auto t = (TTree*) fin -> Get("T");
                if ( !t ) { std::cerr << "Error: TTree 'T' not found in file: " << file << std::endl; fin -> Close(); continue; }

                
                t -> SetBranchAddress( "fit_order", &fit_order );
                t -> SetBranchAddress( "fit_status", &fit_status );
                t -> SetBranchAddress( "opts", &fit_opts );
                t -> SetBranchAddress( "fit_min", &fit_min );
                t -> SetBranchAddress( "fit_max", &fit_max );
                t -> SetBranchAddress( "N", &parms[0][0] );
                t -> SetBranchAddress( "v2", &parms[1][0] );
                t -> SetBranchAddress( "v3", &parms[2][0] );
                t -> SetBranchAddress( "v4", &parms[3][0] );
                t -> SetBranchAddress( "v5", &parms[4][0] );
                t -> SetBranchAddress( "N_err", &parms[0][1] );
                t -> SetBranchAddress( "v2_err", &parms[1][1] );
                t -> SetBranchAddress( "v3_err", &parms[2][1] );
                t -> SetBranchAddress( "v4_err", &parms[3][1] );
                t -> SetBranchAddress( "v5_err", &parms[4][1] );
                t -> SetBranchAddress( "chi2", &chi2 );
                t -> SetBranchAddress( "ndf", &ndf );
                t -> SetBranchAddress( "pval", &pval );
                t -> SetBranchAddress( "chi2ndf", &chi2ndf );
                t -> SetBranchAddress( "bkgd", &bkgd );
                t -> SetBranchAddress( "bkgd_err", &bkgd_err );
                t -> SetBranchAddress( "sig", &sig );
                t -> SetBranchAddress( "sig_err", &sig_err );
                t -> SetBranchAddress( "ratio", &ratio );
                t -> SetBranchAddress( "ratio_err", &ratio_err );

                // loop over entries in the tree and fill a new tree with the fit results with fits that pass certain criteria, e.g. chi2/ndf < 10 and p-value > 0.01, status = 1

                c1 -> Clear();
                h1_dphi_eta[i][j][l] -> Draw("E");
                
                cent_bin = i;
                pt1_bin = j;
                pt2_bin = l;
                bool has_good_fit = false;
                double best_chi2ndf = 1e6;
                double best_pval = 0.0;
                double best_ratio = 1e6;
                double dr_chi2 = 1e6;
                double dr_ratio = 1e6;
                int best_ratio_entry = -1;
                int best_chi2_entry = -1;
                int best_pval_entry = -1;
                for ( int entry = 0; entry < t -> GetEntries(); ++entry )
                {
                    t -> GetEntry( entry );
                    nfits[i][j][l]++;
                    // if ( fit_status != 1 ) continue; // only consider successful fits
                    // if ( ( chi2ndf > 3.0 || chi2ndf < 0.5 ) ) continue; // only consider fits with reasonable chi2/ndf
                    h_chindf_vs_pval -> Fill( chi2ndf, pval );
                    // if ( pval < 0.5 ) continue; // only consider fits with reasonable p-value
                    
                    double dch2 = std::abs( chi2ndf - 1.0 );
                    double dratio = std::abs( ratio - 1.0 );


                    if ( dch2 < dr_chi2 )
                    {
                        dr_chi2 = dch2;
                        best_chi2ndf = chi2ndf;
                        best_chi2_entry = entry;
                    }
                    if (pval > best_pval )
                    {
                        best_pval = pval;
                        best_pval_entry = entry;
                    }
                    if ( dratio < dr_ratio )
                    {
                        dr_ratio = dratio;
                        best_ratio = ratio;
                        best_ratio_entry = entry;
                    }
                    p_chi2ndf -> Fill( i*NPT_BINS*NPT_BINS + j*NPT_BINS + l + 1, chi2ndf );
                    

                    h_ratio_passed -> Fill( ratio );
                    has_good_fit = true;
                    ngoodfits[i][j][l]++;
                    



                    tout -> Fill();
                }             
                t -> GetEntry( best_chi2_entry );
                auto fit_func_chi2 = new TF1( "fit_func", func, fit_min, fit_max, 5 );
                fit_func_chi2 -> SetParameters( parms[0][0], parms[1][0], parms[2][0], parms[3][0], parms[4][0] );
                int color_chi2 = kBlue;
                fit_func_chi2 -> SetLineColorAlpha( color_chi2, 1.0 );
                auto fit_func_chi2_exp = new TF1( "fit_func_chi2_exp", func, 0, TMath::Pi(), 5 );
                fit_func_chi2_exp -> SetParameters( parms[0][0], parms[1][0], parms[2][0], parms[3][0], parms[4][0] );
                fit_func_chi2_exp -> SetLineColorAlpha( color_chi2, 0.5 );
                fit_func_chi2_exp -> SetLineStyle( 2 );
                double rat_bestchi2 = ratio;
                // c1 -> cd();
                // fit_func_chi2 -> Draw("same");
                // fit_func_chi2_exp -> Draw("same");
                
                t -> GetEntry( best_pval_entry );
                auto fit_func_pval = new TF1( "fit_func_pval", func, fit_min, fit_max, 5 );
                fit_func_pval -> SetParameters( parms[0][0], parms[1][0], parms[2][0], parms[3][0], parms[4][0] );
                int color_pval = kGreen;
                fit_func_pval -> SetLineColorAlpha( color_pval, 1.0 );
                auto fit_func_pval_exp = new TF1( "fit_func_pval_exp", func, 0, TMath::Pi(), 5 );
                fit_func_pval_exp -> SetParameters( parms[0][0], parms[1][0], parms[2][0], parms[3][0], parms[4][0] );
                fit_func_pval_exp -> SetLineColorAlpha( color_pval, 0.5 );
                fit_func_pval_exp -> SetLineStyle( 2 );
                // fit_func_pval_exp -> Draw("same");
                // fit_func_pval -> Draw("same");
                double rat_bestpval = ratio;
                t -> GetEntry( best_ratio_entry );
                auto fit_func_ratio = new TF1( "fit_func_ratio", func, fit_min, fit_max, 5 );
                fit_func_ratio -> SetParameters( parms[0][0], parms[1][0], parms[2][0], parms[3][0], parms[4][0] );
                int color_ratio = kRed;
                fit_func_ratio -> SetLineColorAlpha( color_ratio, 1.0 );
                auto fit_func_ratio_exp = new TF1( "fit_func_ratio_exp", func, 0, TMath::Pi(), 5 );
                fit_func_ratio_exp -> SetParameters( parms[0][0], parms[1][0], parms[2][0], parms[3][0], parms[4][0] );
                fit_func_ratio_exp -> SetLineColorAlpha( color_ratio, 0.5 );
                fit_func_ratio_exp -> SetLineStyle( 2 );
                // fit_func_ratio_exp -> Draw("same");

                c1 -> cd();
                fit_func_chi2 -> Draw("same");
                fit_func_chi2_exp -> Draw("same");
                fit_func_pval -> Draw("same");
                fit_func_pval_exp -> Draw("same");
                fit_func_ratio -> Draw("same");
                fit_func_ratio_exp -> Draw("same");
                myText ( 0.15, 0.85,  Form("cent: %d-%d%%, pt1: %d-%d GeV/c, pt2: %d-%d GeV/c", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1] ), 0.04, kBlack );
                myText ( 0.15, 0.80, Form("Best chi2/ndf: %.2f (entry %d), ratio: %.2f)", best_chi2ndf, best_chi2_entry, rat_bestchi2 ), 0.035, color_chi2 );
                myText ( 0.15, 0.75, Form("Best p-value: %.2f (entry %d), ratio: %.2f)", best_pval, best_pval_entry, rat_bestpval ), 0.035, color_pval );
                myText ( 0.15, 0.70, Form("Best ratio: %.2f (entry %d)", best_ratio, best_ratio_entry ), 0.035, color_ratio );

                // fit_func_ratio -> Draw("same");
                c1 -> SaveAs( Form("%s/fit_quality_cent_%d-%d_pt1_%d-%d_pt2_%d.png", plotdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l] ) );
                c1 -> Clear();

                if ( has_good_fit ) h_bins_with_goodfits[i] -> SetBinContent( j+1, l+1, 1 );
                if ( has_good_fit )
                {
                    if ( best_chi2ndf < 1e6 )
                    h_best_chi2ndf -> SetBinContent( i*NPT_BINS*NPT_BINS + j*NPT_BINS + l + 1, best_chi2ndf );
                    h_best_pval -> SetBinContent( i*NPT_BINS*NPT_BINS + j*NPT_BINS + l + 1, best_pval );
                    if ( best_ratio < 1e5 )
                    h_best_ratio -> SetBinContent( i*NPT_BINS*NPT_BINS + j*NPT_BINS + l + 1, best_ratio );
                
                }
                h_nfits -> SetBinContent( i*NPT_BINS*NPT_BINS + j*NPT_BINS + l + 1, nfits[i][j][l] );
                h_ngoodfits -> SetBinContent( i*NPT_BINS*NPT_BINS + j*NPT_BINS + l + 1, ngoodfits[i][j][l] );
                fin -> Close();
                // std::cout << "Finished parsing file: " << file << std::endl;
            } // pt2 bin
        } // pt1 bin
    } // cent bin

    std::cout << "Finished parsing all fit results. Writing output to file: " << outfile << std::endl;

    // fout -> cd();
    // tout -> Write();
    
    auto t_eff = new TTree( "T_eff", "T_eff" );
    t_eff -> Branch( "cent_bin", &cent_bin, "cent_bin/I" );
    t_eff -> Branch( "pt1_bin", &pt1_bin, "pt1_bin/I" );
    t_eff -> Branch( "pt2_bin", &pt2_bin, "pt2_bin/I" );
    int _nfits, _ngoodfits;
    double _efficiency;
    t_eff -> Branch( "nfits", &_nfits, "nfits" );
    t_eff -> Branch( "ngoodfits", &_ngoodfits, "ngoodfits/I" );
    t_eff -> Branch( "efficiency", &_efficiency, "efficiency/D" );
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( PT_BINS[j] < PT1_START ) continue; // skip pt bins that are outside the range of interest
            for ( int l = 0; l <= j; ++l )
            {
                if ( PT_BINS[l] < PT2_START ) continue; // skip pt bins that are outside the range of interest
                cent_bin = i;
                pt1_bin = j;
                pt2_bin = l;
                _nfits = nfits[i][j][l];
                _ngoodfits = ngoodfits[i][j][l];
                _efficiency = (nfits[i][j][l] > 0) ? (double)ngoodfits[i][j][l]/nfits[i][j][l] : 0.0;
                t_eff -> Fill();
                if ( missingfile[i][j][l] == 0 )
                {
                    continue;
                }
                std::cout << "cent_bin: " << i << ", pt1_bin: " << j << ", pt2_bin: " << l << ", nfits: " << _nfits << ", ngoodfits: " << _ngoodfits << ", efficiency: " << _efficiency << std::endl;
            }
        }
    }
    fout -> cd();
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h_bins_with_fits[i] -> Write();
        h_bins_with_goodfits[i] -> Write();
    }
    h_best_chi2ndf -> Write();
    h_best_pval -> Write();
    p_chi2ndf -> Write();
    h_nfits -> Write();
    h_ngoodfits -> Write();
    h_best_ratio -> Write();
    h_ratio_passed -> Write();
    h_chindf_vs_pval -> Write();
    t_eff -> Write();
    tout -> Write();
    fout -> Close();
    std::cout << "Finished writing parsed results to file: " << outfile << std::endl;
    return 0;



}

int dphi_fitter( const bool overwrite = false )
{

 
    SetsPhenixStyle();
    std::cout << "Starting dphi calculation..." << std::endl;
    gErrorIgnoreLevel = kWarning;
    gErrorIgnoreLevel = kError;
    init_weights_all( true );
    auto sim_dphi_gr = get_dphi_sim( get_simfile(), 1 , true );
    closure( sim_dphi_gr , true );
    parse_results( sim_dphi_gr , "parsed_results.root" );
    return 0;
}


#endif // __DPHI_C__