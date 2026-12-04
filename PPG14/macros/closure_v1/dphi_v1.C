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
// const double PT_BINS[] = { 8.4 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 100.0 };
const double PT_BINS[] = { 8.4 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;
const int NPT_BINS = sizeof(PT_BINS) / sizeof(double) - 1;


const int PTHATS[]     = { 10, 20, 30 };
const int JETRS[]      = { 2, 3, 4 };
const int N_SAMPLES    = sizeof(PTHATS) / sizeof(PTHATS[0]);
const int N_JETRS      = sizeof(JETRS) / sizeof(JETRS[0]);
const std::vector< double > k_weights  = { 3.997e+06, 64964.1, 2668.8 };
const std::vector< std::vector< double > > k_ptbounds = {
    { 10, 20.0136, 30.1734, 60 },
    { 10, 20.95, 31.5259, 60 },
    { 10, 21.0217, 32.1504, 60 }

};

inline int get_pthat_idx( const int pthat ) { return static_cast<int>(pthat / 10) - 1; }
inline int get_jetr_idx( const int jetR ) { return jetR - 2; }
inline int get_pthat_from_idx( const int idx ) { return PTHATS[idx]; }
inline int get_jetR_from_idx( const int idx ) { return JETRS[idx]; }
const double get_weight( const int pthat ) {
    int pthat_idx = get_pthat_idx(pthat);
    return ( k_weights.at(pthat_idx) / 3000000.0 );
};
const std::pair<double, double> get_pt_cuts( const int jetR, const int pthat ) {
    int jetr_idx = get_jetr_idx(jetR);
    int pthat_idx = get_pthat_idx(pthat);
    return std::make_pair( k_ptbounds.at(jetr_idx).at(pthat_idx), k_ptbounds.at(jetr_idx).at(pthat_idx + 1) );
};
const double PT1_START = 14.5; // GeV
const double PT2_START = 8.4; // GeV

const double DETA_CUT = 0.8;
const double DR_CUT = 0.3*0.75;

const int    NDPHI_BINS  = 16;
const int    NDPHI_BINS_DAT = 16;
const double DPHII = 0.0;
const double DPHIF = TMath::Pi();


const int NSUMET_BINS = 210;
double SUMET_BINS[ NSUMET_BINS + 1 ];
const double SUMET_MIN = -100;
const double SUMET_MAX = 2000;

const std::string & sim_file    = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/run31_march24_flow0_matched_pTmin8GeV.root";
const std::string & data_file   = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles_v9/dr_04_grl_v4_pTmin8GeV.root";

const std::string & DPHI_DIR    = "/sphenix/user/tmengel/PPG14/macros/closure_v1/dphi_v9";
const std::string & WEIGHT_DIR  = "/sphenix/user/tmengel/PPG14/macros/closure_v1/wfiles_v9";
const std::string & CLOSURE_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/results_v9";

std::string HISTNAME = "h1_sumeT_weighted";
std::string SUMET_BRANCH = "sumeT_omit2";

const double YI = 0.8;
const double YF =  2.5; 
const double FITA = 0.0;
const double FITB = 2.5;
const double SIGI = (7.0/8.0)*TMath::Pi();
const double SIGF = DPHIF;
const double MID_THRES = 3;

std::string SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}}#kern[0.1]{#it{Internal}}";
std::string DATATAG = "HIJING + PYTHIA-8";

struct sumetCleaner {
    
    TProfile * _p_cent_sumet = nullptr;
    double _sigma_thres = 3.5;
    sumetCleaner(
        const double * cent_bins = CENT_BINS, int ncent_bins = NCENT_BINS
    ) : _p_cent_sumet(nullptr) 
    {
        _p_cent_sumet = new TProfile( "p_cent_sumet", "p_cent_sumet", ncent_bins, cent_bins , "s" );
        _p_cent_sumet -> SetDirectory(0);
    }
    ~sumetCleaner() 
    {
        if ( _p_cent_sumet ) { delete _p_cent_sumet; _p_cent_sumet = nullptr; }
    }

    void setSigmaThres( double sigma_thres ) { _sigma_thres = sigma_thres; }

    void fill( double cent, double sumet ) {  _p_cent_sumet -> Fill( cent, sumet ); }

    bool pass( double cent, double sumet )
    {
        if ( !_p_cent_sumet )
        { 
            std::cerr << "Error: p_cent_sumet is null." << std::endl; 
            return false; 
        }
        if ( _p_cent_sumet -> FindBin(cent) < 1 || _p_cent_sumet -> FindBin(cent) > _p_cent_sumet -> GetNbinsX() )
        {
            std::cerr << "Error: cent value out of range: " << cent << std::endl;
            return false;
        }

        double mu = _p_cent_sumet -> GetBinContent( _p_cent_sumet -> FindBin(cent) );
        double sigma = _p_cent_sumet -> GetBinError( _p_cent_sumet -> FindBin(cent) );
        double low = mu - _sigma_thres * sigma;
        double high = mu + _sigma_thres * sigma;
        if ( sumet < low || sumet > high )
        {
            return false;
        }
        return true;
    }
};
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
            "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles_v9/", 
            31,
            "march24_flow0_matched",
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
            "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles_v9/dr_04_grl_v4_pTmin8GeV.root"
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
    int pt_sample = 0;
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
    t -> SetBranchStatus("pt_sample", true);
    t -> SetBranchAddress("pt_sample", &pt_sample);

    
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

        if ( pt_sample == 10 ) 
        {
            continue;    
        }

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
        
        TH1D * h1_dphi_excl_pt1_unmatched[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ];
        TH1D * h1_dphi_excl_pt1_matched[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ];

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
                        name = get_histname( Form("h1_dphi_excl_pt1_unmatched_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                        h1_dphi_excl_pt1_unmatched[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
                        name = get_histname( Form("h1_dphi_excl_pt1_matched_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                        h1_dphi_excl_pt1_matched[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS, DPHII, DPHIF);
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

        int n_pt1s[ NCENT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched
        int n_pt2s[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched
        memset( n_pt1s, 0, sizeof(n_pt1s) );
        memset( n_pt2s, 0, sizeof(n_pt2s) );

        TH1D * h1_cent_tmp = new TH1D( "h1_cent_tmp", "h1_cent_tmp", NCENT_BINS, CENT_BINS );
        TH1D * h1_pt12_tmp = new TH1D( "h1_pt12_tmp", "h1_pt12_tmp", NPT_BINS, PT_BINS );

        // for ( int entry = 0; entry < nentries; ++entry )
        // {
            
        //     if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
            
        //     t -> GetEntry( entry );

        //     if ( pt_sample == 10 )  continue;    

        //     int cent_bin = h1_cent_tmp -> FindBin( cent ) - 1;
        //     if ( cent_bin < 0 || cent_bin >= NCENT_BINS ) continue;

        //     std::vector< std::pair< int, float > > rpt_acc {};
        //     std::vector< std::pair< int, float > > tpt_acc {};
        //     for ( size_t ir = 0; ir < r_pt -> size(); ++ir ) {
        //         if ( AnaUtils::accept_jet_eta( r_eta -> at(ir) , zvrtx , 0.3 ) && r_e -> at(ir) > 0.0f ) {
        //             rpt_acc.push_back( std::make_pair( ir, r_pt -> at(ir) ) );
        //         }
        //     }
        //     for ( size_t it = 0; it < t_pt -> size(); ++it ) {
        //         if ( t_pt -> at(it) > 2.0f ) {
        //             tpt_acc.push_back( std::make_pair( it, t_pt -> at(it) ) );
        //         }
        //     }
        //     // sort by pt
        //     std::sort( rpt_acc.begin(), rpt_acc.end(), []( const std::pair<int, float> & a, const std::pair<int, float> & b ) { return a.second > b.second; } );
        //     std::sort( tpt_acc.begin(), tpt_acc.end(), []( const std::pair<int, float> & a, const std::pair<int, float> & b ) { return a.second > b.second; } );
            
        //     if ( rpt_acc.size() == 0 || tpt_acc.size() == 0 ) continue;

        //     std::vector< std::pair< int, int > > tr_pairs {};
        //     std::vector< std::pair< int, int > > rt_pairs {};
        //     std::map< int, bool > r_is_matched {};
        //     for ( const auto & r_pair : rpt_acc ) r_is_matched[r_pair.first] = false;

        //     for ( const auto & t_pair : tpt_acc ) {
                
        //         int r_match = -1;
        //         for ( const auto & r_pair : rpt_acc ) {
        //             float dr = AnaUtils::calc_dr( 
        //                 t_eta -> at(t_pair.first), t_phi -> at(t_pair.first), 
        //                 r_eta -> at(r_pair.first), r_phi -> at(r_pair.first) 
        //             );
        //             if ( dr < DR_CUT ) {
        //                 r_match = r_pair.first;
        //                 r_is_matched[r_match] = true;
        //             }
        //         }
        //         // if ( dr < DR_CUT ) {
        //             tr_pairs.push_back( std::make_pair( t_pair.first, r_match ) );
        //         // } else {
        //             // tr_pairs.push_back( std::make_pair( t_pair.first, -1 ) );
        //         // }
        //     }
        //     for ( const auto & r_pair : rpt_acc ) {
        //         int t_match = -1;
        //         for ( const auto & t_pair : tpt_acc ) {
        //             float dr = AnaUtils::calc_dr( 
        //                 t_eta -> at(t_pair.first), t_phi -> at(t_pair.first), 
        //                 r_eta -> at(r_pair.first), r_phi -> at(r_pair.first) 
        //             );
        //             if ( dr < DR_CUT ) {
        //                 t_match = t_pair.first;
        //                 r_is_matched[r_pair.first] = true;
        //             }
        //         }
        //         // if ( dr < DR_CUT ) {
        //             rt_pairs.push_back( std::make_pair( r_pair.first, t_match ) );
        //         // } else {
        //         //     rt_pairs.push_back( std::make_pair( r_pair.first, -1 ) );
        //         // }
        //     }

        //     std::map< int, int > t_matches {};
        //     std::map< int, int > r_matches {};
        //     for ( const auto & pair : tr_pairs ) t_matches[pair.first] += ( pair.second >= 0 ? 1 : 0 );
        //     for ( const auto & pair : rt_pairs ) r_matches[pair.first] += ( pair.second >= 0 ? 1 : 0 );

        //     std::map< int, bool > t_is_matched {};
            
        //     for ( const auto & pair : tr_pairs ) t_is_matched[pair.first] = ( pair.second >= 0 );
        //     // for ( const auto & pair : rt_pairs ) r_is_matched[pair.first] = ( pair.second >= 0 );
        //     // for ( const auto & pair : tr_pairs ) {
        //         // set every ridx to matched if it matches to a tidx that matches to at least one ridx, otherwise set to unmatched
        //         // if ( pair.second >= 0 ) r_is_matched[pair.second] = true;
        //     // }

        //     int pt1_bin = h1_pt12_tmp -> FindBin( rpt_acc[0].second ) - 1;
        //     if ( pt1_bin < 0 || pt1_bin >= NPT_BINS ) continue;
        //     bool j1_matched = r_is_matched[ rpt_acc[0].first ];

        //     n_pt1s[cent_bin][pt1_bin][0] += 1; // all
           
        //     if ( j1_matched ) {
        //         n_pt1s[cent_bin][pt1_bin][1] += 1; // matched
        //     } 
        //     if ( !j1_matched ) {
        //         n_pt1s[cent_bin][pt1_bin][2] += 1; // unmatched
        //     }
            
        //               double weight_val = weight;
        //     double weight_sumet = 1.0;
        //     if ( h1_weights[cent_bin][pt1_bin] )
        //     {
        //         int weight_bin = h1_weights[cent_bin][pt1_bin] -> FindBin( sumeT );
        //         // weight_val *= h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
        //         weight_sumet = h1_weights[cent_bin][pt1_bin] -> GetBinContent( weight_bin );
        //         weight_val *= weight_sumet;
        //         // weight_val = h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
        //     }
        //     if ( weight_val <= 0 ) continue;


        //     h2_cent_sumeT[cent_bin][pt1_bin] -> Fill( cent, sumeT, weight_val );
        //     h1_cent[cent_bin][pt1_bin] -> Fill( cent, weight_val );
        //     h1_sumeT[cent_bin][pt1_bin] -> Fill( sumeT, weight_val );

        //     h1_pt1[cent_bin][pt1_bin][0] -> Fill( rpt_acc[0].second, weight_val );
        //     h1_pt1[cent_bin][NPT_BINS][0] -> Fill( rpt_acc[0].second, weight_val );
        //     if ( j1_matched ){
        //         h1_pt1[cent_bin][pt1_bin][1] -> Fill( rpt_acc[0].second, weight_val );
        //         h1_pt1[cent_bin][NPT_BINS][1] -> Fill( rpt_acc[0].second, weight_val );
        //     }
        //     if ( !j1_matched ){
        //         h1_pt1[cent_bin][pt1_bin][2] -> Fill( rpt_acc[0].second, weight_val );
        //         h1_pt1[cent_bin][NPT_BINS][2] -> Fill( rpt_acc[0].second, weight_val );
        //     }

        //     if ( rpt_acc.size() < 2 ) continue; // need at least 2 reco jets to fill dphi distributions

        //     int pt2_bin = h1_pt12_tmp -> FindBin( rpt_acc[1].second ) - 1;
        //     if ( pt2_bin < 0 || pt2_bin >= NPT_BINS ) continue;
        //     bool j2_matched = r_is_matched[ rpt_acc[1].first ];

        //     n_pt2s[cent_bin][pt1_bin][pt2_bin][0] += 1; // all
        //     if ( j2_matched ) {
        //         n_pt2s[cent_bin][pt1_bin][pt2_bin][1] += 1; // matched
        //     }
        //     if ( !j2_matched ) {
        //         n_pt2s[cent_bin][pt1_bin][pt2_bin][2] += 1; // unmatched
        //     }
            
            
        //     h1_pt2[cent_bin][pt1_bin][0] -> Fill( rpt_acc[1].second, weight_val );
        //     h1_pt2[cent_bin][NPT_BINS][0] -> Fill( rpt_acc[1].second, weight_val );
        //     if ( j2_matched ) {
        //         h1_pt2[cent_bin][pt1_bin][1] -> Fill( rpt_acc[1].second, weight_val );
        //         h1_pt2[cent_bin][NPT_BINS][1] -> Fill( rpt_acc[1].second, weight_val );
        //     }
        //     if ( !j2_matched ) {
        //         h1_pt2[cent_bin][pt1_bin][2] -> Fill( rpt_acc[1].second, weight_val );
        //         h1_pt2[cent_bin][NPT_BINS][2] -> Fill( rpt_acc[1].second, weight_val );
        //     }


        //     auto dphi12 = AnaUtils::dphi_wrap( r_phi -> at(rpt_acc[0].first), r_phi -> at(rpt_acc[1].first) );
           
        //     h1_dphi_excl[cent_bin][pt1_bin][pt2_bin][0] -> Fill( dphi12, weight_val );
        //     if ( j2_matched ) h1_dphi_excl[cent_bin][pt1_bin][pt2_bin][1] -> Fill( dphi12, weight_val );
        //     if (!j2_matched ) h1_dphi_excl[cent_bin][pt1_bin][pt2_bin][2] -> Fill( dphi12, weight_val );

        //     if ( j1_matched ) {
        //         h1_dphi_excl_pt1_matched[cent_bin][pt1_bin][pt2_bin][0] -> Fill( dphi12, weight_val );
        //         if ( j2_matched ) h1_dphi_excl_pt1_matched[cent_bin][pt1_bin][pt2_bin][1] -> Fill( dphi12, weight_val );
        //         if ( !j2_matched ) h1_dphi_excl_pt1_matched[cent_bin][pt1_bin][pt2_bin][2] -> Fill( dphi12, weight_val );
        //     }
        //     if ( !j1_matched ) {
        //         h1_dphi_excl_pt1_unmatched[cent_bin][pt1_bin][pt2_bin][0] -> Fill( dphi12, weight_val );
        //         if ( j2_matched ) h1_dphi_excl_pt1_unmatched[cent_bin][pt1_bin][pt2_bin][1] -> Fill( dphi12, weight_val );
        //         if ( !j2_matched ) h1_dphi_excl_pt1_unmatched[cent_bin][pt1_bin][pt2_bin][2] -> Fill( dphi12, weight_val );
        //     }

        //     // loop over all subjets
        //     n_all[cent_bin][pt1_bin][pt2_bin]++;
        //     if ( j1_matched ) n_matched[cent_bin][pt1_bin][pt2_bin]++;
        //     else n_unmatched[cent_bin][pt1_bin][pt2_bin]++;

        //     for ( const auto & r_pair : rpt_acc )  {
        //         int ir = r_pair.first;
        //         if ( ir == rpt_acc[0].first ) continue; // skip leading jet

        //         bool is_matched = r_is_matched[ir];
                
        //         pt2_bin = h1_pt12_tmp -> FindBin( r_pair.second ) - 1;
        //         if ( pt2_bin < 0 || pt2_bin >= NPT_BINS ) continue;

        //         auto dphi = AnaUtils::dphi_wrap( r_phi -> at(rpt_acc[0].first), r_phi -> at(ir) );
        //         auto deta = AnaUtils::deta_abs( r_eta -> at(rpt_acc[0].first), r_eta -> at(ir) );

        //         n_all[cent_bin][pt1_bin][pt2_bin]++;
        //         if ( is_matched ) n_matched[cent_bin][pt1_bin][pt2_bin]++;
        //         else n_unmatched[cent_bin][pt1_bin][pt2_bin]++;

        //         h1_pt[cent_bin][pt1_bin][0] -> Fill( r_pair.second, weight_val );
        //         if ( is_matched ) h1_pt[cent_bin][pt1_bin][1] -> Fill( r_pair.second, weight_val );
        //         if ( !is_matched ) h1_pt[cent_bin][pt1_bin][2] -> Fill( r_pair.second, weight_val );

        //         h1_dphi[cent_bin][pt1_bin][pt2_bin][0] -> Fill( dphi, weight_val );
        //         if ( is_matched ) h1_dphi[cent_bin][pt1_bin][pt2_bin][1] -> Fill( dphi, weight_val );
        //         if ( !is_matched ) h1_dphi[cent_bin][pt1_bin][pt2_bin][2] -> Fill( dphi, weight_val );

        //         if ( deta >= DETA_CUT ) 
        //         {
        //             h1_dphi_deta[cent_bin][pt1_bin][pt2_bin][0] -> Fill( dphi, weight_val );
        //             if ( is_matched ) h1_dphi_deta[cent_bin][pt1_bin][pt2_bin][1] -> Fill( dphi, weight_val );
        //             if ( !is_matched ) h1_dphi_deta[cent_bin][pt1_bin][pt2_bin][2] -> Fill( dphi, weight_val );
        //         }
                
        //     }


        // } // end loop over entries

        for ( int entry = 0; entry < nentries; ++entry )
        {
            if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
            
            t -> GetEntry( entry );

            if ( pt_sample == 10 )  continue;    

            weight = get_weight( pt_sample );
            double ttpt1_min = get_pt_cuts( 3, pt_sample ).first;
            double ttpt1_max = get_pt_cuts( 3, pt_sample ).second;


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

            if ( pt1 < ttpt1_min || pt1 >= ttpt1_max ) continue; // apply pt sample cut


            if ( pt_bin < 0 || pt_bin >= NPT_BINS ) continue;

            double weight_val = get_weight( pt_sample );
            double weight_sumet = 1.0;
            if ( h1_weights[cent_bin][pt_bin] )
            {
                int weight_bin = h1_weights[cent_bin][pt_bin] -> FindBin( sumeT );
                // weight_val *= h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
                weight_sumet = h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
                weight_val *= weight_sumet;
                // weight_val = h1_weights[cent_bin][pt_bin] -> GetBinContent( weight_bin );
            }
            // weight_val = weight;
            if ( weight_val <= 0 ) continue;

            h2_cent_sumeT[cent_bin][pt_bin] -> Fill( cent, sumeT, weight_val );
            h1_cent[cent_bin][pt_bin] -> Fill( cent, weight_val );
            h1_sumeT[cent_bin][pt_bin] -> Fill( sumeT, weight_val );

            std::vector< bool > is_matched_vec( r_pt -> size(), false );
            for ( size_t i = 0; i < t_pt -> size(); ++i ) {
                // if( t_pt -> at(i) < 5.0 ) continue; 
                float teta = t_eta -> at(i);
                float tphi = t_phi -> at(i);
                for ( size_t j = 0; j < r_pt -> size(); ++j ) {
                    double dr = AnaUtils::calc_dr( teta, tphi , r_eta -> at(j), r_phi -> at(j) );
                    if ( dr <= DR_CUT ) is_matched_vec[j] = true;
                }
            }

            std::vector< float > closest_truth ( r_pt -> size(), -1.0 );
            for ( size_t i = 0; i < r_pt -> size(); ++i ) {
                if ( is_matched_vec[i] ) continue;
                float reta = r_eta -> at(i);
                float rphi = r_phi -> at(i);
                double dr = 1.0;
                for ( size_t j = 0; j < t_pt -> size(); ++j ) {
                    if( t_pt -> at(j) < 1.0 ) continue; 
                    double tmp_dr = AnaUtils::calc_dr( reta, rphi, t_eta -> at(j), t_phi -> at(j) );
                    if ( tmp_dr < dr ) dr = tmp_dr;
                }
                closest_truth[i] = dr;
            }
            for ( size_t i = 0; i < r_pt -> size(); ++i ) {
                if ( i != pt2_id ) continue;
                if ( is_matched_vec[i] ) continue;
                int pt2_bin = -1;
                for ( int j = 0; j < NPT_BINS; ++j ) {
                    if ( r_pt -> at(i) >= PT_BINS[j] && r_pt -> at(i) < PT_BINS[j+1] ) pt2_bin = j;
                }
                if ( pt2_bin < 0 || pt2_bin >= NPT_BINS ) continue;

                float dphi = AnaUtils::dphi_wrap( r_phi -> at(pt1_id), r_phi -> at(i) );
                if ( dphi < (7.0/8.0) * TMath::Pi() ) continue;
                // h1_dphi_debug[cent_bin][pt_bin][pt2_bin] -> Fill( closest_truth[i], weight_val );
            }   


            // int _pt_sample = (int)pt_sample /10; 
            // _pt_sample--; // convert to 0-based index
            // if ( _pt_sample >= 0 && _pt_sample < 3  )
            // {
            //     for ( int j = 0; j < NPT_BINS; ++j )
            //     {
            //         if ( pt2 >= PT_BINS[j] && pt2 < PT_BINS[j+1] )
            //         {
            //             float dphi = AnaUtils::dphi_wrap( r_phi -> at(pt1_id), r_phi -> at(pt2_id) );
            //             h1_dphi_spy[cent_bin][pt_bin][j][_pt_sample] -> Fill( dphi  ); // unweighted for spy plot
            //             h1_dphi_spy_w[cent_bin][pt_bin][j][_pt_sample] -> Fill( dphi, weight_sumet  ); // weighted for spy plot
            //             h1_dphi_spy_ww[cent_bin][pt_bin][j][_pt_sample] -> Fill( dphi, weight ); // weighted for spy plot
            //         }
            //     }
            // }
            
            // if ( pt2_id >= 0 )
            // {
                
            //     // is_matched_vec[pt2_id];
                
            //     int pt2_bin = -1;
            //     for ( int j = 0; j < NPT_BINS; ++j )
            //     {
            //         if ( r_pt -> at(pt2_id) >= PT_BINS[j] && r_pt -> at(pt2_id) < PT_BINS[j+1] )
            //         { 
            //             pt2_bin = j;
            //         }
            //     }
            //     if ( pt2_bin < 0 || pt2_bin >= NPT_BINS ){ continue; }
                
            //     // bool is_matched = is_matched_vec[pt2_id];
            //     bool is_matched = false;
            //     for ( size_t j = 0; j < t_rid -> size(); ++j )
            //     {
            //         if ( t_pt -> at(j) < 1.0 ) continue; // only consider matched tracks with pt > 20 GeV to avoid spurious matches
            //         float teta = t_eta -> at(j);
            //         float tphi = t_phi -> at(j);
            //         if ( AnaUtils::calc_dr( r_eta -> at(pt2_id), r_phi -> at(pt2_id), teta, tphi ) < DR_CUT ) is_matched = true;
            //     }
            //     // if ( is_matched ) tjet_indices_matched.push_back(i);
          
            //     float dphi = AnaUtils::dphi_wrap( r_phi -> at(pt1_id), r_phi -> at(pt2_id) );
            //     float deta = AnaUtils::deta_abs( r_eta -> at(pt1_id), r_eta -> at(pt2_id) );
            //     n_all[cent_bin][pt_bin][pt2_bin]++;
            //     if ( is_matched ) n_matched[cent_bin][pt_bin][pt2_bin]++;
            //     else n_unmatched[cent_bin][pt_bin][pt2_bin]++;

            //     h1_pt[cent_bin][pt_bin][0] -> Fill( r_pt -> at(pt2_id), weight_val );
            //     if ( is_matched ) h1_pt[cent_bin][pt_bin][1] -> Fill( r_pt -> at(pt2_id), weight_val );
            //     else h1_pt[cent_bin][pt_bin][2] -> Fill( r_pt -> at(pt2_id), weight_val );

            //     h1_dphi_excl[cent_bin][pt_bin][pt2_bin][0] -> Fill( dphi, weight_val );
            //     if ( is_matched ) h1_dphi_excl[cent_bin][pt_bin][pt2_bin][1] -> Fill( dphi, weight_val );
            //     else h1_dphi_excl[cent_bin][pt_bin][pt2_bin][2] -> Fill( dphi, weight_val );

            // }
            
            std::vector<int> tjet_indices_matched{};
            for ( size_t i = 0; i < r_pt -> size(); ++i )
            {
                
                // bool is_matched = is_matched_vec[i];
                bool is_matched = false;
                for ( size_t j = 0; j < t_rid -> size(); ++j )
                {
                    if ( t_pt -> at(j) < 1.0 ) continue; // only consider matched tracks with pt > 20 GeV to avoid spurious matches
                    float teta = t_eta -> at(j);
                    float tphi = t_phi -> at(j);
                    if ( AnaUtils::calc_dr( r_eta -> at(i), r_phi -> at(i), teta, tphi ) < DR_CUT ) is_matched = true;
                }
                // if ( is_matched ) tjet_indices_matched.push_back(i);
                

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
                    if ( i == (size_t)pt1_id )
                    {
                        h1_pt1[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );
                        continue;
                    }
                    if ( i == (size_t)pt2_id )
                    {
                        h1_pt2[cent_bin][pt_bin][idx] -> Fill( r_pt -> at(i), weight_val );
                        h1_dphi_excl[cent_bin][pt_bin][pt2_bin][idx] -> Fill( dphi, weight_val );
                    }
                
                    h1_dphi[cent_bin][pt_bin][pt2_bin][idx] -> Fill( dphi, weight_val );
                    if ( deta >= DETA_CUT ) h1_dphi_deta[cent_bin][pt_bin][pt2_bin][idx] -> Fill( dphi, weight_val );
            
                } // end incides_to_fill loop
            } // end loop over jets

        } // end loop over entries

        std::cout << "Finished looping over entries. Now writing output file: " << filename << std::endl;

        auto fout = TFile::Open( filename.c_str(), "RECREATE" );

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
                        h1_dphi_excl_pt1_matched[i][j][l][k] -> Write();
                        h1_dphi_excl_pt1_unmatched[i][j][l][k] -> Write();
                    }
                }
                for ( int k = 0; k < 3; ++k )
                {
                    h1_pt1[i][j][k] -> Write();
                    h1_pt2[i][j][k] -> Write();
                    h1_pt[i][j][k] -> Write();
                }
                if ( h1_weights[i][j] )
                {
                    h1_weights[i][j] -> Write( Form("h_weight_cent_%d-%d_pt_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
                }
            }//pt1 bin
            for ( int k = 0; k < 3; ++k )
            {
                h1_pt1[i][NPT_BINS][k] -> Write();
                h1_pt2[i][NPT_BINS][k] -> Write();
                h1_pt[i][NPT_BINS][k] -> Write();
            }
        }
        fout -> Close();
        
        std::cout << "Finished writing output file: " << filename << std::endl;
        // print summary of matched vs unmatched
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            for ( int j = 0; j < NPT_BINS; ++j )
            {
                for ( int k = 0; k < NPT_BINS; ++k )
                {
                    if ( PT_BINS[k] > PT_BINS[j] ) continue; // only print summary for pt2 < pt1
                    int n_all_val = n_all[i][j][k];
                    int n_matched_val = n_matched[i][j][k];
                    int n_unmatched_val = n_unmatched[i][j][k];
                    double matched_frac = n_all_val > 0 ? (double)n_matched_val / n_all_val : 0.0;
                    std::cout << Form("Cent %d-%d, Pt1 %d-%d, Pt2 %d-%d: Matched %d / %d (%.2f%%)", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[k], (int)PT_BINS[k+1], n_matched_val, n_all_val, matched_frac*100.0) << std::endl;
                }
            }
        }   
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            for ( int j = 0; j < NPT_BINS; ++j )
            {
                // if ( PT_BINS[k] > PT_BINS[j] ) continue; // only print summary for pt2 < pt1
                int n_pt1_all = n_pt1s[i][j][0];
                int n_pt1_matched = n_pt1s[i][j][1];
                int n_pt1_unmatched = n_pt1s[i][j][2];
                double pt1_matched_frac = n_pt1_all > 0 ? (double)n_pt1_matched / n_pt1_all : 0.0;
                std::cout << Form("Cent %d-%d, Pt1 %d-%d: Matched %d / %d (%.2f%%)", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], n_pt1_matched, n_pt1_all, pt1_matched_frac*100.0) << std::endl;
            }
        }
        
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

        TH1D * h1_dphi[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched
        TH1D * h1_dphi_deta[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched  
        TH1D * h1_dphi_excl[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched

        TH1D * h1_pt1[ NCENT_BINS  ][ NPT_BINS + 1][ 1 ];
        TH1D * h1_pt2[ NCENT_BINS ][ NPT_BINS + 1][ 1 ];
        TH1D * h1_pt[ NCENT_BINS ][ NPT_BINS + 1  ][ 1 ];

        std::vector< std::string > dphi_suffixes = { "all" };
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
   
                    for ( int k = 0; k < 1; ++k )
                    {
                        name = get_histname( Form("h1_dphi_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                        h1_dphi[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS_DAT, DPHII, DPHIF);   
                        name = get_histname( Form("h1_dphi_deta_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                        h1_dphi_deta[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS_DAT, DPHII, DPHIF);   
                        name = get_histname( Form("h1_dphi_excl_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                        h1_dphi_excl[i][j][l][k] = new TH1D( name.c_str(), name.c_str(), NDPHI_BINS_DAT, DPHII, DPHIF);
                    }
                } // end of l loop

                for ( int k = 0; k < 1; ++k )
                {
                    name = get_histname( Form("h1_pt1_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_pt1[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                    name = get_histname( Form("h1_pt2_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_pt2[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                    name = get_histname( Form("h1_pt_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] );
                    h1_pt[i][j][k] = new TH1D( name.c_str(), name.c_str(), 100, 0, 100 );
                }

            } // end of pt1 bin loop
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
                bool is_matched = false; // is_matched_vec[i];

                int pt2_bin = -1;
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    if ( r_pt -> at(i) >= PT_BINS[j] && r_pt -> at(i) < PT_BINS[j+1] ) pt2_bin = j;
                }
                if ( pt2_bin < 0 || pt2_bin >= NPT_BINS ) continue;
                
                std::vector< int > indices_to_fill {0}; // all

                float dphi = AnaUtils::dphi_wrap( r_phi -> at(pt1_id), r_phi -> at(i) );
                float deta = AnaUtils::deta_abs( r_eta -> at(pt1_id), r_eta -> at(i) );
                
                n_all[cent_bin][pt_bin][pt2_bin]++;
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

        std::cout << "Finished processing entries." << std::endl;
        auto fout = TFile::Open( filename.c_str(), "RECREATE" );
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            for ( int j = 0; j < NPT_BINS; ++j )
            {
                h2_cent_sumeT[i][j] -> Write();
                h1_cent[i][j] -> Write();
                h1_sumeT[i][j] -> Write();
                for ( int l = 0; l < NPT_BINS; ++l )
                {
                    for ( int k = 0; k < 1; ++k )
                    {
                        h1_dphi[i][j][l][k] -> Write();
                        h1_dphi_deta[i][j][l][k] -> Write();
                        h1_dphi_excl[i][j][l][k] -> Write();
                    }
                }
                for ( int k = 0; k < 1; ++k )
                {
                    h1_pt1[i][j][k] -> Write();
                    h1_pt2[i][j][k] -> Write();
                    h1_pt[i][j][k] -> Write();
                }
            }//pt1 bin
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
double flowFunction( double * x, double * par )
{
    double phi = x[0];
    double N   = par[0];
    double v2  = par[1];
    double v3  = par[2];
    return N * (1 + 2*v2*cos( 2*phi ) + 2*v3*cos( 3*phi )  );
}
void myText( double x, double y, int color, const char * text, float size = 0.04 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}
int closure( const std::string & infile  )
{

    gSystem -> Exec( Form("mkdir -p %s", CLOSURE_DIR.c_str()) );
    auto basename = cppBash::basename( infile , true );
    std::string outdir = Form("%s/%s", CLOSURE_DIR.c_str(), basename.c_str() );
    std::string plotdir = Form("%s/plots", outdir.c_str() );
    
    std::cout << "Output directory: " << outdir << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    gSystem -> Exec( Form("mkdir -p %s", plotdir.c_str()) );

    std::string outfile = Form("%s/plots.root", outdir.c_str());
   
    auto fin = TFile::Open( infile.c_str(), "READ" );
    std::cout << "Opened file: " << infile << std::endl;
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
    
    TH2D * h2_cent_sumeT[ NCENT_BINS ][ NPT_BINS ];
    TH1D * h1_cent[ NCENT_BINS ][ NPT_BINS ];
    TH1D * h1_sumeT[ NCENT_BINS ][ NPT_BINS ];

    TH1D * h1_dphi[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched
    TH1D * h1_dphi_deta[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched  
    TH1D * h1_dphi_excl[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched

    TH1D * h1_pt1[ NCENT_BINS  ][ NPT_BINS + 1][ 3 ];
    TH1D * h1_pt2[ NCENT_BINS ][ NPT_BINS + 1][ 3 ];
    TH1D * h1_pt[ NCENT_BINS ][ NPT_BINS + 1  ][ 3 ];

    TH1D * h1_dphi_spy[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched
    TH1D * h1_dphi_spy_w[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched
    TH1D * h1_dphi_spy_ww[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ]; // all, matched, unmatched

    TH1D * h1_weights[ NCENT_BINS ][ NPT_BINS ];

    std::vector< std::string > dphi_suffixes = {"all", "matched", "unmatched"};
 
    double NLEADS[NCENT_BINS][NPT_BINS];
    double NPAIRS[NCENT_BINS][NPT_BINS][NPT_BINS];

    double NORM_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double NORM_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V2_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V3_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V2_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V3_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double CHI2_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double NDF_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double CHI2_NDF_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    bool FIT_SUCCESS[NCENT_BINS][NPT_BINS][NPT_BINS];

    bool DID_SUB[NCENT_BINS][NPT_BINS][NPT_BINS];

    double SIG_INT_MATCHED[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_MATCHED_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_SUBBED[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_SUBBED_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RATIO[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RATIO_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RAW[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RAW_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];

    double SIG_INT_BKGD[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_BKGD_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];

    memset( NLEADS, 0, sizeof(NLEADS) );
    memset( NPAIRS, 0, sizeof(NPAIRS) );

    memset( NORM_FIT, 0, sizeof(NORM_FIT) );
    memset( NORM_FIT_ERR, 0, sizeof(NORM_FIT_ERR) );
    memset( V2_FIT, 0, sizeof(V2_FIT) );
    memset( V3_FIT, 0, sizeof(V3_FIT) );
    memset( V2_FIT_ERR, 0, sizeof(V2_FIT_ERR) );
    memset( V3_FIT_ERR, 0, sizeof(V3_FIT_ERR) );

    memset( DID_SUB, 0, sizeof(DID_SUB) );

    memset( CHI2_FIT, 0, sizeof(CHI2_FIT) );
    memset( NDF_FIT, 0, sizeof(NDF_FIT) );
    memset( CHI2_NDF_FIT, 0, sizeof(CHI2_NDF_FIT) );
    memset( FIT_SUCCESS, 0, sizeof(FIT_SUCCESS) );

    memset( SIG_INT_MATCHED, 0, sizeof(SIG_INT_MATCHED) );
    memset( SIG_INT_MATCHED_ERR, 0, sizeof(SIG_INT_MATCHED_ERR) );
    memset( SIG_INT_SUBBED, 0, sizeof(SIG_INT_SUBBED) );
    memset( SIG_INT_SUBBED_ERR, 0, sizeof(SIG_INT_SUBBED_ERR) );
    memset( SIG_INT_RATIO, 0, sizeof(SIG_INT_RATIO) );
    memset( SIG_INT_RATIO_ERR, 0, sizeof(SIG_INT_RATIO_ERR) );
    memset( SIG_INT_RAW, 0, sizeof(SIG_INT_RAW) );
    memset( SIG_INT_RAW_ERR, 0, sizeof(SIG_INT_RAW_ERR) );
    memset( SIG_INT_BKGD, 0, sizeof(SIG_INT_BKGD) );
    memset( SIG_INT_BKGD_ERR, 0, sizeof(SIG_INT_BKGD_ERR) );

    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            h2_cent_sumeT[i][j] = (TH2D *) fin -> Get( get_histname( "h2_cent_sumeT", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( "h_cent_sumeT_sim", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            h1_cent[i][j] = (TH1D *) fin -> Get( get_histname( "h1_cent", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( "h1_cent_sim", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            h1_sumeT[i][j] = (TH1D *) fin -> Get( get_histname( "h1_sumeT", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( "h1_sumeT_sim", CENT_BINS[i],   CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            
            NLEADS[i][j] = h1_sumeT[i][j] -> Integral();
            
            h1_weights[i][j] = (TH1D *) fin -> Get( Form("h_weight_cent_%d-%d_pt_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) ) -> Clone( Form("h_weight_cent_%d-%d_pt_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );    
            
            for ( int l = 0; l < NPT_BINS; ++l )
            {
                for ( int k = 0; k < 3; ++k )
                {
                    h1_dphi[i][j][l][k] = (TH1D *) fin -> Get( get_histname( Form("h1_dphi_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_pt2bin%d_%s_sim", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                    h1_dphi_deta[i][j][l][k] = (TH1D *) fin -> Get( get_histname( Form("h1_dphi_deta_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_deta_pt2bin%d_%s_sim", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                    h1_dphi_excl[i][j][l][k] = (TH1D *) fin -> Get( get_histname( Form("h1_dphi_excl_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_excl_pt2bin%d_%s_sim", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                    std::string name = Form("h1_dphi_spy_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k );
                    // h1_dphi_spy[i][j][l][k] = (TH1D *) fin -> Get( name.c_str() ) -> Clone( name.c_str() );
                    // h1_dphi_spy_w[i][j][l][k] = (TH1D *) fin -> Get( Form("h1_dphi_spy_w_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ) ) -> Clone( Form("h1_dphi_spy_w_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ) );
                    // h1_dphi_spy_ww[i][j][l][k] = (TH1D *) fin -> Get( Form("h1_dphi_spy_ww_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ) ) -> Clone( Form("h1_dphi_spy_ww_c%d_pt1%d_pt2%d_s%d", (int)CENT_BINS[i], (int)PT_BINS[j], (int)PT_BINS[l], k ) );
                }
                NPAIRS[i][j][l] = h1_dphi_excl[i][j][l][0] -> Integral();

            }

            for ( int k = 0; k < 3; ++k )
            {
                h1_pt1[i][j][k] = (TH1D *) fin -> Get( get_histname( Form("h1_pt1_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_pt1_%s_sim", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                h1_pt2[i][j][k] = (TH1D *) fin -> Get( get_histname( Form("h1_pt2_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_pt2_%s_sim", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                h1_pt[i][j][k] = (TH1D *) fin -> Get( get_histname( Form("h1_pt_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_pt_%s_sim", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            }
        } // pt1 bin
        for (int k = 0; k < 3; ++k )
        {
           h1_pt1[i][NPT_BINS][k] = (TH1D *) fin -> Get( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) ) -> Clone( Form("h1_pt1_cent_%d-%d_%s_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
           h1_pt2[i][NPT_BINS][k] = (TH1D *) fin -> Get( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) ) -> Clone( Form("h1_pt2_cent_%d-%d_%s_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
           h1_pt[i][NPT_BINS][k] = (TH1D *) fin -> Get( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) ) -> Clone( Form("h1_pt_cent_%d-%d_%s_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
        }
    }
    std::cout << "Finished loading histograms from file." << std::endl;
    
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
   
    TH2D * h2_nleads[ NCENT_BINS ];
    TH2D * h2_npairs[ NCENT_BINS ];
    
    TH2D * h2_norm_fit[ NCENT_BINS ];
    TH2D * h2_v2_fit[ NCENT_BINS ];
    TH2D * h2_v3_fit[ NCENT_BINS ];
    TH2D * h2_chi2_fit[ NCENT_BINS ];
    TH2D * h2_ndf_fit[ NCENT_BINS ];
    TH2D * h2_chi2ndf_fit[ NCENT_BINS ];

    TH2D * h2_failed_fit[ NCENT_BINS ];
    TH2D * h2_yieldtolow[ NCENT_BINS ];
    TH2D * h2_did_sub[ NCENT_BINS ];
    TH2D * h2_yield_mid[ NCENT_BINS ];
    
    TH2D * h2_sig_int_matched[ NCENT_BINS ];
    TH2D * h2_sig_int_subbed[ NCENT_BINS ];
    TH2D * h2_sig_int_raw[ NCENT_BINS ];
    TH2D * h2_sig_int_ratio[ NCENT_BINS ];
    
    SetsPhenixStyle();
    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    fout -> cd();

    TCanvas * c = new TCanvas( "c", "c", 1200, 1200 );
    gPad -> SetRightMargin( 0.05 );
    c -> cd();
    TPad * pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
    TPad * pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.3);
    const int colors[] = { kBlack, kRed+2, kAzure - 2, kMagenta, kCyan+1 , kGreen+2, kOrange+7, kViolet+2 };
    const int markers[] = { 20, 21, 22, 23, 24, 25 };
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h2_nleads[i] = new TH2D( Form("h2_nleads_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_nleads_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_npairs[i] = new TH2D( Form("h2_npairs_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_npairs_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );

        h2_norm_fit[i] = new TH2D( Form("h2_norm_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_norm_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_v2_fit[i] = new TH2D( Form("h2_v2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_v2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_v3_fit[i] = new TH2D( Form("h2_v3_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_v3_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_chi2_fit[i] = new TH2D( Form("h2_chi2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_chi2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_ndf_fit[i] = new TH2D( Form("h2_ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );       
        h2_chi2ndf_fit[i] = new TH2D( Form("h2_chi2ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_chi2ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        
        h2_failed_fit[i] = new TH2D( Form("h2_failed_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_failed_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_yieldtolow[i] = new TH2D( Form("h2_yieldtolow_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_yieldtolow_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_did_sub[i] = new TH2D( Form("h2_did_sub_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_did_sub_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_yield_mid[i] = new TH2D( Form("h2_yield_mid_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_yield_mid_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );

        h2_sig_int_matched[i] = new TH2D( Form("h2_sig_int_matched_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_matched_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_sig_int_subbed[i] = new TH2D( Form("h2_sig_int_subbed_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_subbed_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_sig_int_raw[i] = new TH2D( Form("h2_sig_int_raw_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_raw_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_sig_int_ratio[i] = new TH2D( Form("h2_sig_int_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );

        std::string centdir = Form("%s/cent_%d-%d", plotdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        gSystem -> Exec( Form("rm -rf %s", centdir.c_str()) );
        gSystem -> Exec( Form("mkdir -p %s", centdir.c_str()) );
        
        std::string CENTTAG = Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( PT_BINS[j] < PT1_START ) continue; // only do for pt1 bins >= 25 GeV to speed up closure test (can always add more later if needed)
            for (int l = 0; l <= j; ++l ) // only do for pt2 <= pt1 to speed up closure test (can always add more later if needed)
            {
                if ( PT_BINS[l] < PT2_START ) continue;
                
                bool yield_below_thres = false;
                bool fit_failed        = false;
                bool did_sub         = false;

                {
                    c -> cd();
                    gPad -> SetRightMargin( 0.0 );
                    gPad -> SetLeftMargin( 0.0 );
                    gPad -> SetBottomMargin( 0.0 );
                    gPad -> SetTopMargin( 0.0 );
                    pad1 -> Draw();
                    pad2 -> Draw();
                    pad1 -> cd();
                    gPad -> SetBottomMargin( 0.0 );
                    gPad -> SetRightMargin( 0.05 );
                    gPad -> SetLeftMargin( 0.12 );
                    gPad -> SetTopMargin( 0.05 );
                    pad2 -> cd();
                    gPad -> SetTopMargin( 0.0 );
                    gPad -> SetRightMargin( 0.05 );
                    gPad -> SetLeftMargin( 0.12 );
                    gPad -> SetBottomMargin( 0.3 );     
                    pad1 -> cd();
                }

                h2_nleads[i] -> SetBinContent( j+1, l+1, NLEADS[i][j] );
                h2_npairs[i] -> SetBinContent( j+1, l+1, NPAIRS[i][j][l] );
                if ( NLEADS[i][j] == 0 || NPAIRS[i][j][l] == 0 )  continue; // skip if no leads or no pairs (shouldn't happen since we check yield later, but just in case)

                std::string PT1TAG = Form("%.1f #leq #it{p}_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] );
                std::string PT2TAG = Form("%.1f #leq #it{p}_{T,2} < %.1f GeV", PT_BINS[l], PT_BINS[l+1] );
                std::string INCLUSIVE_LAB = "Inclusive, |#Delta#eta| > 0.8 (Scaled)";

                auto h1_dphi_deta_all = (TH1D*) h1_dphi_deta[i][j][l][0] -> Clone( Form("h1_dphi_deta_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_all_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );                
                auto deta_yield = sum_yield( h1_dphi_deta_all, YI, YF ).first;
                
                auto deta_fit_yield = sum_yield( h1_dphi_deta_all, FITA, FITB ).first;
                int n_bins_fit = h1_dphi_deta_all -> FindBin( FITB ) - h1_dphi_deta_all -> FindBin( FITA )  ; // add 1 because FindBin returns the bin number that contains the edge, so for example if FITA=0.5 and we have bins [0, 0.5), [0.5, 1.0), then FindBin(0.5) will return 2, which is correct because the second bin contains 0.5. Similarly for FITB. So to get the number of bins between FITA and FITB inclusive, we take FindBin(FITB) - FindBin(FITA) + 1.
                int n_bins_zyam = h1_dphi_deta_all -> FindBin( YF ) - h1_dphi_deta_all -> FindBin( YI ) ;

                auto h1_dphi_excl_all = (TH1D*) h1_dphi_excl[i][j][l][0] -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_all", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto excl_all_yield = sum_yield( h1_dphi_excl_all, YI, YF ).first;

                h2_yield_mid[i] -> SetBinContent( j+1, l+1, deta_fit_yield );

                if ( deta_fit_yield < n_bins_fit ) yield_below_thres = true;
                
                double ratio_deta = (yield_below_thres) ? 1.0 : excl_all_yield / deta_yield; // default to 1
                // h1_dphi_deta_all -> Scale( ratio_deta );
                if ( sum_yield( h1_dphi_deta_all, YI, YF ).first == 0 ) yield_below_thres = true;
                if ( ratio_deta == 1.0 ) INCLUSIVE_LAB = "Inclusive, |#Delta#eta| > 0.8";

                h2_yieldtolow[i] -> SetBinContent( j+1, l+1, static_cast<double>(yield_below_thres) );

                double _norm_fit = 0, _norm_fit_err = 0, _v2_fit = 0, _v2_fit_err = 0, _v3_fit = 0, _v3_fit_err = 0, _chi2_fit = 0, _ndf_fit = 0, _chi2ndf_fit = 0;
                double _norm_ideal = 0, _norm_ideal_err = 0, _v2_ideal = 0, _v2_ideal_err = 0, _v3_ideal = 0, _v3_ideal_err = 0, _chi2_ideal = 0, _ndf_ideal = 0, _chi2ndf_ideal = 0;
                std::string fit_lab = "";
                std::string ideal_fit_lab = "";

                auto f1 = new TF1( Form("f_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", 
                        (int)CENT_BINS[i], (int)CENT_BINS[i+1], 
                        (int)PT_BINS[j], (int)PT_BINS[j+1], 
                        (int)PT_BINS[l], (int)PT_BINS[l+1]), 
                flowFunction, FITA, FITB, 3 
                );
                if ( yield_below_thres )
                { 
                    did_sub = false; 
                    // f1 -> SetParLimits( 0, 0, 10000 );
                    f1 ->FixParameter( 1, 0 );
                    f1 ->FixParameter( 2, 0 );
                    f1 ->SetParameters(1, 0, 0 );
                }
                else 
                {
                    f1 ->SetParLimits( 1, 0, 0.5 );
                    f1 ->SetParLimits( 2, 0, 0.5 );
                    f1 -> SetParameters( 1.0, 0.05, 0.02 );
                }

                 double bkg_est = 0;
                // const double bkg_est_err = 0;
                bool fit_is_empty = ( h1_dphi_deta_all -> Integral( h1_dphi_deta_all -> FindBin(FITA), h1_dphi_deta_all -> FindBin(FITB) ) == 0 );
                if ( fit_is_empty )                
                {
                    fit_failed = true;
                    fit_lab = "Fit Failed (Empty)";
                }
                else 
                {
                    h1_dphi_deta_all -> Fit( f1, "RNQl", "", FITA, FITB );
                    // int nbins_
                    const double zyam = excl_all_yield / n_bins_zyam;
                    const double f1_int = f1->Integral(YI, YF) / (YF-YI);
                    const double int_diff = zyam - f1_int;

                    f1->SetParameter(0, f1->GetParameter(0) + int_diff);
                    bkg_est = ((SIGF - SIGI)/(TMath::Pi()/16.0)) * f1->Integral(SIGI, SIGF) / (SIGF - SIGI);

                    SIG_INT_BKGD[i][j][l] = bkg_est;
                    SIG_INT_BKGD_ERR[i][j][l] = 0; // Placeholder for background estimation error
                }
                _norm_fit = f1 -> GetParameter(0);
                _norm_fit_err = f1 -> GetParError(0);
                _v2_fit = f1 -> GetParameter(1);
                _v2_fit_err = f1 -> GetParError(1);
                _v3_fit = f1 -> GetParameter(2);
                _v3_fit_err = f1 -> GetParError(2);

                _chi2_fit = f1 -> GetChisquare();
                _ndf_fit = f1 -> GetNDF();
                did_sub = true;
                if ( _ndf_fit > 0 ) _chi2ndf_fit = _chi2_fit / _ndf_fit;
                else 
                {
                    _chi2ndf_fit = 0;
                    fit_failed = true;
                }
                if ( _chi2ndf_fit > 10 ) { fit_failed = true; } 

                if ( fit_failed ) 
                {
                    fit_lab = "Fit Failed";
                    _norm_fit = 0;
                    _norm_fit_err = 0;
                    _v2_fit = 0;
                    _v2_fit_err = 0;
                    _v3_fit = 0;
                    _v3_fit_err = 0;
                    did_sub = false;
                }

                {
                    h2_norm_fit[i] -> SetBinContent( j+1, l+1, _norm_fit );
                    h2_v2_fit[i] -> SetBinContent( j+1, l+1, _v2_fit );
                    h2_v3_fit[i] -> SetBinContent( j+1, l+1, _v3_fit );
                    h2_norm_fit[i] -> SetBinError( j+1, l+1, _norm_fit_err );
                    h2_v2_fit[i] -> SetBinError( j+1, l+1, _v2_fit_err );
                    h2_v3_fit[i] -> SetBinError( j+1, l+1, _v3_fit_err );
                    h2_chi2_fit[i] -> SetBinContent( j+1, l+1, _chi2_fit );
                    h2_ndf_fit[i] -> SetBinContent( j+1, l+1, _ndf_fit );
                    h2_chi2ndf_fit[i] -> SetBinContent( j+1, l+1, _chi2ndf_fit );

                    h2_failed_fit[i] -> SetBinContent( j+1, l+1, static_cast<double>(fit_failed) );
                    h2_did_sub[i]    -> SetBinContent( j+1, l+1, static_cast<double>(did_sub) );
                    h2_yieldtolow[i] -> SetBinContent( j+1, l+1, static_cast<double>(yield_below_thres) );

                    
                    NORM_FIT[i][j][l] = _norm_fit;
                    NORM_FIT_ERR[i][j][l] = _norm_fit_err;
                    V2_FIT[i][j][l] = _v2_fit;
                    V2_FIT_ERR[i][j][l] = _v2_fit_err;
                    V3_FIT[i][j][l] = _v3_fit;
                    V3_FIT_ERR[i][j][l] = _v3_fit_err;
                    CHI2_FIT[i][j][l] = _chi2_fit;
                    NDF_FIT[i][j][l] = _ndf_fit;
                    CHI2_NDF_FIT[i][j][l] = _chi2ndf_fit;
                    FIT_SUCCESS[i][j][l] = !fit_failed;
                }


                auto h1_dphi_excl_subbed_all = (TH1D*) h1_dphi_excl_all -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_all_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto h1_dphi_excl_subbed_ideal = (TH1D*) h1_dphi_excl_all -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_all_subbed_ideal", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto h1_dphi_excl_matched = (TH1D*) h1_dphi_excl[i][j][l][1] -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_matched_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto h1_dphi_excl_unmatched = (TH1D*) h1_dphi_excl[i][j][l][2] -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_unmatched_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                if ( did_sub )
                {
                    {
                        
                        auto f_bg = new TF1( Form("f_bg_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f1 -> SetRange( 0, TMath::Pi() );
                        h1_dphi_excl_subbed_all -> Add( f1, -1 );
                        // for ( int b = 1; b <= h1_dphi_excl_subbed_all -> GetNbinsX(); ++b )
                        // {
                        //     double x = h1_dphi_excl_subbed_all -> GetBinContent( b );
                        //     double phi = h1_dphi_excl_subbed_all -> GetXaxis() -> GetBinCenter( b );
                        //     double bg = f_bg -> Eval( phi );
                        //     double sub = x - bg;
                        //     h1_dphi_excl_subbed_all -> SetBinContent( b, sub );
                        // }
                        fit_lab = Form("v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f, #chi^{2}/NDF = %.2f", _v2_fit, _v2_fit_err, _v3_fit, _v3_fit_err, _chi2_fit/_ndf_fit );
                    }
                    {
                        auto f_bg_ideal = new TF1( Form("f_bg_ideal_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg_ideal -> SetParameters( 1.0, 0.05, 0.02 );
                        h1_dphi_excl_unmatched -> Fit( f_bg_ideal, "RNQM", "", FITA, FITB );
                        _norm_ideal = f_bg_ideal -> GetParameter(0);
                        _norm_ideal_err = f_bg_ideal -> GetParError(0);
                        _v2_ideal = f_bg_ideal -> GetParameter(1);
                        _v2_ideal_err = f_bg_ideal -> GetParError(1);
                        _v3_ideal = f_bg_ideal -> GetParameter(2);
                        _v3_ideal_err = f_bg_ideal -> GetParError(2);
                        _chi2_ideal = f_bg_ideal -> GetChisquare();
                        _ndf_ideal = f_bg_ideal -> GetNDF();
                        if ( _ndf_ideal > 0 ) _chi2ndf_ideal = _chi2_ideal / _ndf_ideal;
                        for ( int b = 1; b <= h1_dphi_excl_subbed_ideal -> GetNbinsX(); ++b )
                        {
                            double x = h1_dphi_excl_subbed_ideal -> GetBinContent( b );
                            double phi = h1_dphi_excl_subbed_ideal -> GetXaxis() -> GetBinCenter( b );
                            double bg = f_bg_ideal -> Eval( phi );
                            double sub = x - bg;
                            h1_dphi_excl_subbed_ideal -> SetBinContent( b, sub );
                        }
                        ideal_fit_lab = Form("v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f", _v2_ideal, _v2_ideal_err, _v3_ideal, _v3_ideal_err );
                    }
                }
                else
                {
                    fit_lab = "Subtraction Not Performed";
                    ideal_fit_lab = "";
                }

                {
                    h1_dphi_excl_subbed_all -> SetName( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    h1_dphi_excl_subbed_ideal -> SetName( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_subbed_ideal", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    fout -> cd();
                    h1_dphi_excl_subbed_ideal -> Write();
                    h1_dphi_excl_subbed_all -> Write();
                }

                std::string ratio_lab = "";
                {
                    auto [subbed_yield, subbed_yield_err] = sum_yield( h1_dphi_excl_subbed_all, SIGI, SIGF );
                    auto [matched_yield, matched_yield_err] = sum_yield( h1_dphi_excl_matched, SIGI, SIGF );
                    auto [excl_all_yield, excl_all_yield_err] = sum_yield( h1_dphi_excl_all, SIGI, SIGF );
                    SIG_INT_SUBBED[i][j][l] = subbed_yield;
                    SIG_INT_SUBBED_ERR[i][j][l] = subbed_yield_err;
                    SIG_INT_MATCHED[i][j][l] = matched_yield;
                    SIG_INT_MATCHED_ERR[i][j][l] = matched_yield_err;
                    SIG_INT_RAW[i][j][l] = excl_all_yield;
                    SIG_INT_RAW_ERR[i][j][l] = excl_all_yield_err;
                    
                    double ratio_subbed = (matched_yield > 0) ? subbed_yield / matched_yield : 0;
                    double ratio_subbed_err = 0;
                    if ( matched_yield > 0 && subbed_yield > 0 )
                    {
                        ratio_subbed_err = ratio_subbed * std::sqrt( std::pow(subbed_yield_err / subbed_yield, 2) + std::pow(matched_yield_err / matched_yield, 2) );
                    }
                    SIG_INT_RATIO[i][j][l] = ratio_subbed;
                    SIG_INT_RATIO_ERR[i][j][l] = ratio_subbed_err;
                    if ( ratio_subbed > 1.1 || ratio_subbed < 0.9 )
                    {
                        std::cout << "Warning: Ratio of subtracted yield to matched yield is " << ratio_subbed << " +/- " << ratio_subbed_err << " for cent [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt1 [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "], pt2 [" << PT_BINS[l] << ", " << PT_BINS[l+1] << "]" << std::endl;
                    }
                    ratio_lab = Form("Y_{sig} / Y_{matched} = %.2f #pm %.2f", ratio_subbed, ratio_subbed_err );
                    h2_sig_int_subbed[i] -> SetBinContent( j+1, l+1, subbed_yield );
                    h2_sig_int_subbed[i] -> SetBinError( j+1, l+1, subbed_yield_err );
                    h2_sig_int_matched[i] -> SetBinContent( j+1, l+1, matched_yield );
                    h2_sig_int_matched[i] -> SetBinError( j+1, l+1, matched_yield_err );
                    h2_sig_int_raw[i] -> SetBinContent( j+1, l+1, excl_all_yield );
                    h2_sig_int_raw[i] -> SetBinError( j+1, l+1, excl_all_yield_err );
                    h2_sig_int_ratio[i] -> SetBinContent( j+1, l+1, ratio_subbed ); 
                    h2_sig_int_ratio[i] -> SetBinError( j+1, l+1, ratio_subbed_err );
                }

                
                DID_SUB[i][j][l] = did_sub;

                // make first plot
                {

                    std::vector< TH1D * > hists = { 
                        h1_dphi_excl_all, 
                        h1_dphi_excl_subbed_all,
                        h1_dphi_excl_matched,
                        h1_dphi_deta_all
                    };
                    std::vector<std::string> hist_labs = {
                        "Unsubtracted", 
                        "Subtracted",
                        "Truth-Matched",
                        INCLUSIVE_LAB.c_str()
                    };
                    std::vector<int> hist_colors = {
                        kBlack,
                        kAzure-2,
                        kMagenta,
                        kRed +1
                    };
                    std::vector<int> hist_markers = {
                        20,
                        21,
                        22,
                        23
                    };
                    std::vector<std::string> draw_opts = {
                        "",
                        "SAME",
                        "SAME HIST",
                        "SAME"
                    };
                
                    pad1 -> cd();
                    double max_y = 0;
                    for ( auto h : hists )
                    {
                        double local_max = h -> GetMaximum();
                        if ( local_max > max_y ) max_y = local_max;
                    }
                    max_y *= 1.5;
                    for ( size_t idx = 0; idx < hists.size(); ++idx )
                    {
                        auto h = hists[idx];
                        h -> SetLineColor( hist_colors[idx] );
                        h -> SetMarkerColor( hist_colors[idx] );
                        h -> SetMarkerStyle( hist_markers[idx] );
                        h -> SetMarkerSize( 1.0 );
                        h -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h -> GetYaxis() -> SetTitle( "Counts" );
                        h -> GetYaxis() -> SetRangeUser( 0, max_y );
                        h -> Draw( draw_opts[idx].c_str() );
                    }

                    std::vector<std::string > tags = { SPHENIXTAG, 
                        "Exclusive #Delta#phi",
                        DATATAG, CENTTAG, 
                        PT1TAG, PT2TAG };
                    double xx = 0.15, yy = 0.88, text_size = 0.03;
                    for ( size_t i = 0; i < tags.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
                    }
                    
                    xx = 0.4;
                    text_size = 0.03;
                    for ( size_t i = 0; i < hist_labs.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), hist_colors[i], hist_labs[i].c_str() , text_size );
                    }
                    if (!did_sub)
                    {
                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, "Subtraction Not Performed", text_size );
                        myText( xx, yy - (hist_labs.size()+1) * (text_size*1.5), kBlack, ratio_lab.c_str() , text_size );
                    }
                    else
                    {
                        auto f_bg = new TF1( Form("f_bg_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f_bg -> SetLineColor( kRed );
                        f_bg -> SetLineStyle( 1 );
                        f_bg -> Draw("SAME");
                        auto f_bg_extrap = new TF1( Form("f_bg_extrap_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITB, TMath::Pi(), 3 );
                        f_bg_extrap -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f_bg_extrap -> SetLineColor( kRed );
                        f_bg_extrap -> SetLineStyle( 2 );
                        f_bg_extrap -> Draw("SAME");

                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, fit_lab.c_str() , text_size );
                        myText( xx, yy - (hist_labs.size()+1) * (text_size*1.5), kBlack, ratio_lab.c_str() , text_size );
                    }
                
                    auto h1_rat = (TH1D*) h1_dphi_excl_subbed_all -> Clone( Form("h1_ratio_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    h1_rat -> Divide( h1_dphi_excl_matched );
                    pad2 -> cd();
                    h1_rat -> GetYaxis() -> SetTitle( "Sub. / Matched" );
                    h1_rat -> GetYaxis() -> SetRangeUser( 0, 2 );
                    h1_rat -> GetYaxis() -> SetTitleOffset( 0.5 );
                    h1_rat -> GetYaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetYaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                    h1_rat -> GetXaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetXaxis() -> SetTitleOffset( 1.0 );
                    h1_rat -> GetXaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> SetMarkerStyle( 21 );
                    h1_rat -> SetMarkerSize( 1.0 );
                    h1_rat -> Draw();
                    auto line = new TLine( 0, 1, TMath::Pi(), 1 );
                    line -> SetLineColor( kBlack );
                    line -> SetLineStyle( 2 );
                    line -> Draw("SAME");

                    c -> Print( Form("%s/closure_cent_%d-%d_pt1_%d-%d_pt2_%d-%d.png", centdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                }
                {

                    std::vector< TH1D * > hists = { 
                        h1_dphi_excl_unmatched,
                        h1_dphi_excl_matched,
                        h1_dphi_deta_all,
                    };
                    std::vector<std::string> hist_labs = {
                        "Truth-Unmatched",
                        "Truth-Matched",
                        INCLUSIVE_LAB.c_str(),
                    };
                    std::vector<int> hist_colors = {
                        kMagenta,
                        kAzure-2,
                        kRed +1 ,
                    };
                    std::vector<int> hist_markers = {
                        20,
                        21,
                        22
                    };
                    std::vector<std::string> draw_opts = {
                        "HIST",
                        "SAME HIST",
                        "SAME"
                    };
                
                    pad1 -> cd();
                    double max_y = 0;
                    for ( auto h : hists )
                    {
                        double local_max = h -> GetMaximum();
                        if ( local_max > max_y ) max_y = local_max;
                    }
                    max_y *= 1.5;
                    for ( size_t idx = 0; idx < hists.size(); ++idx )
                    {
                        auto h = hists[idx];
                        h -> SetLineColor( hist_colors[idx] );
                        h -> SetMarkerColor( hist_colors[idx] );
                        h -> SetMarkerStyle( hist_markers[idx] );
                        h -> SetMarkerSize( 1.0 );
                        h -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h -> GetYaxis() -> SetTitle( "Counts" );
                        h -> GetYaxis() -> SetRangeUser( 0, max_y );
                        h -> Draw( draw_opts[idx].c_str() );
                    }

                    std::vector<std::string > tags = { SPHENIXTAG, 
                        DATATAG, CENTTAG, 
                        PT1TAG, PT2TAG };
                    double xx = 0.15, yy = 0.88, text_size = 0.03;
                    for ( size_t i = 0; i < tags.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
                    }
                    
                    xx = 0.4;
                    text_size = 0.03;
                    for ( size_t i = 0; i < hist_labs.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), hist_colors[i], hist_labs[i].c_str() , text_size );
                    }
                    if (!did_sub)
                    {
                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, "Subtraction Not Performed", text_size );
                    }
                    else
                    {
                        auto f_bg = new TF1( Form("f_bg_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f_bg -> SetLineColor( kRed  );
                        f_bg -> SetLineStyle( 1 );
                        f_bg -> SetLineWidth( 1 );
                        f_bg -> Draw("SAME");
                        auto f_bg_extrap = new TF1( Form("f_bg_extrap_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITB, TMath::Pi(), 3 );
                        f_bg_extrap -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f_bg_extrap -> SetLineColor( kRed  );
                        f_bg_extrap -> SetLineStyle( 4 );
                        f_bg_extrap -> SetLineWidth( 1 );
                        f_bg_extrap -> Draw("SAME");
                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, fit_lab.c_str(), text_size );
                    }
                    // myText( xx, yy - (hist_labs.size()+1) * (text_size*1.5), kBlack, ratio_lab.c_str() , text_size );
                
                    auto h1_rat = (TH1D*) h1_dphi_deta_all -> Clone( Form("h1_ratio_inclusive_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    h1_rat -> Divide( h1_dphi_excl_unmatched );
                    pad2 -> cd();
                    h1_rat -> GetYaxis() -> SetTitle( "Inclusive / Unmatched" );
                    h1_rat -> GetYaxis() -> SetRangeUser( 0, 2 );
                    h1_rat -> GetYaxis() -> SetTitleOffset( 0.5 );
                    h1_rat -> GetYaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetYaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                    h1_rat -> GetXaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetXaxis() -> SetTitleOffset( 1.0 );
                    h1_rat -> GetXaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> SetMarkerStyle( 21 );
                    h1_rat -> SetMarkerSize( 1.0 );
                    h1_rat -> Draw();
                    auto line = new TLine( 0, 1, TMath::Pi(), 1 );
                    line -> SetLineColor( kBlack );
                    line -> SetLineStyle( 2 );
                    line -> Draw("SAME");
                    c -> Print( Form("%s/fakes_cent_%d-%d_pt1_%d-%d_pt2_%d-%d.png", centdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                }

     
                if ( false )
                {
                    TH1D * h1spy[3];
                    TH1D * h1spy_w[3];
                    TH1D * h1spy_ww[3];
                    for ( int s = 0; s < 3; ++s )
                    {
                        h1spy[s] = (TH1D*) h1_dphi_spy[i][j][l][s] -> Clone( Form("h1%d%d%d%d", i, j, l, s) );
                        h1spy_w[s] = (TH1D*) h1_dphi_spy_w[i][j][l][s] -> Clone( Form("h1w%d%d%d%d", i, j, l, s) );
                        h1spy_ww[s] = (TH1D*) h1_dphi_spy_ww[i][j][l][s] -> Clone( Form("h1ww%d%d%d%d", i, j, l, s) );
                    }
                    std::vector<int> bins_with_too_low_errs{};
                    double avg_err = 0;
                    for ( int b = 1; b <= h1_dphi_deta_all -> GetNbinsX(); ++b )
                    {
                        double err = h1_dphi_deta_all -> GetBinError( b );
                        avg_err += err;
                        // if ( err < 1e-5 ) bins_with_too_low_errs.push_back( b );
                    }
                    avg_err /= h1_dphi_deta_all -> GetNbinsX();
                    for ( int b = 1; b <= h1_dphi_deta_all -> GetNbinsX(); ++b )
                    {
                        if ( h1_dphi_deta_all -> GetBinError( b ) < 0.25*avg_err ) 
                        {
                            bins_with_too_low_errs.push_back( b );
                        }
                    }
                    std::vector<int> njet10(bins_with_too_low_errs.size(), 0);
                    std::vector<int> njet20(bins_with_too_low_errs.size(), 0);
                    std::vector<int> njet30(bins_with_too_low_errs.size(), 0);
                    for ( size_t idx = 0; idx < bins_with_too_low_errs.size(); ++idx )
                    {
                        int b = bins_with_too_low_errs[idx];
                        njet10[idx] = h1spy[0] -> GetBinContent( b );
                        njet20[idx] = h1spy[1] -> GetBinContent( b );
                        njet30[idx] = h1spy[2] -> GetBinContent( b );
                    }
                    // std::cout << "For cent [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt1 [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "], pt2 [" << PT_BINS[l] << ", " << PT_BINS[l+1] << "], there are " << bins_with_too_low_errs.size() << " bins with low errors in h1_dphi_deta_all." << std::endl;
                    // std::cout << "Average error in h1_dphi_deta_all is " << avg_err << std::endl;
                    
                    for ( size_t idx = 0; idx < bins_with_too_low_errs.size(); ++idx )
                    {
                       double err = h1_dphi_deta_all -> GetBinError( bins_with_too_low_errs[idx] );
                    //    std::cout << "Bin " << bins_with_too_low_errs[idx] << " has low error " << err << " with njet10 = " << njet10[idx] << ", njet20 = " << njet20[idx] << ", njet30 = " << njet30[idx] << std::endl;
                    }


                    TH1D * h1_all = (TH1D*) h1spy[0] -> Clone( Form("h1all%d%d%d", i, j, l) );
                    TH1D * h1_all_w = (TH1D*) h1spy_w[0] -> Clone( Form("h1allw%d%d%d", i, j, l) );
                    TH1D * h1_all_ww = (TH1D*) h1spy_ww[0] -> Clone( Form("h1allww%d%d%d", i, j, l) );
                    for ( int s = 1; s < 3; ++s )   
                    {
                        h1_all -> Add( h1spy[s] );
                        h1_all_w -> Add( h1spy_w[s] );
                        h1_all_ww -> Add( h1spy_ww[s] );
                    }
                    
                    TH1D * h1spy_r[3];
                    TH1D * h1spy_w_r[3];
                    TH1D * h1spy_ww_r[3];
                    TH1D * h1spy_r_le[3];
                    TH1D * h1spy_w_r_le[3];
                    TH1D * h1spy_ww_r_le[3];
                    float max_y_w = 0;
                    float max_y_ww = 0;
                    float max_y = 0;
                    for ( int s = 0; s < 3; ++s )
                    {
                        h1spy_r[s] = (TH1D*) h1spy[s] -> Clone( Form("h1r%d%d%d%d", i, j, l, s) );
                        h1spy_w_r[s] = (TH1D*) h1spy_w[s] -> Clone( Form("h1wr%d%d%d%d", i, j, l, s) );
                        h1spy_ww_r[s] = (TH1D*) h1spy_ww[s] -> Clone( Form("h1wwr%d%d%d%d", i, j, l, s) );
                        h1spy_r_le[s] = (TH1D*) h1spy[s] -> Clone( Form("h1rle%d%d%d%d", i, j, l, s) );
                        h1spy_w_r_le[s] = (TH1D*) h1spy_w[s] -> Clone( Form("h1wrle%d%d%d%d", i, j, l, s) );
                        h1spy_ww_r_le[s] = (TH1D*) h1spy_ww[s] -> Clone( Form("h1wwrle%d%d%d%d", i, j, l, s) );
                        
                        if ( h1spy_w[s] -> GetMaximum() > max_y_w ) max_y_w = h1spy_w[s] -> GetMaximum();
                        if ( h1spy_ww[s] -> GetMaximum() > max_y_ww ) max_y_ww = h1spy_ww[s] -> GetMaximum();
                        if ( h1spy[s] -> GetMaximum() > max_y ) max_y = h1spy[s] -> GetMaximum();
                        // h1spy_r[s] -> Divide( h1_all );
                        // h1spy_w_r[s] -> Divide( h1_all_w );
                        // h1spy_ww_r[s] -> Divide( h1_all_ww );
                    }

                    std::vector<int> hist_colors = {
                        kBlack,
                        kAzure-2,
                        kMagenta,
                    };
                    std::vector<int> hist_markers = {
                        kFullCircle, kFullCircle, kFullCircle
                    };

                    for ( int s = 0; s < 3; ++s )
                    {
                        h1spy_r[s] -> SetLineColor( hist_colors[s] );
                        h1spy_w_r[s] -> SetLineColor( hist_colors[s] );
                        h1spy_ww_r[s] -> SetLineColor( hist_colors[s] );
                        h1spy_r[s] -> SetMarkerColor( hist_colors[s] );
                        h1spy_w_r[s] -> SetMarkerColor( hist_colors[s] );
                        h1spy_ww_r[s] -> SetMarkerColor( hist_colors[s] );
                        h1spy_r[s] -> SetMarkerStyle( hist_markers[0] );
                        h1spy_w_r[s] -> SetMarkerStyle( hist_markers[1] );
                        h1spy_ww_r[s] -> SetMarkerStyle( hist_markers[2] );
                        h1spy_r[s] -> SetMarkerSize( 1.0 );
                        h1spy_w_r[s] -> SetMarkerSize( 1.0 );
                        h1spy_ww_r[s] -> SetMarkerSize( 1.0 );
                        h1spy_r[s] -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h1spy_w_r[s] -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h1spy_ww_r[s] -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h1spy_r[s] -> GetYaxis() -> SetTitle( "Counts" );
                        h1spy_w_r[s] -> GetYaxis() -> SetTitle( "Counts" );
                        h1spy_ww_r[s] -> GetYaxis() -> SetTitle( "Counts" );
                        h1spy_r[s] -> GetYaxis() -> SetRangeUser( 0, 1.5*max_y );
                        h1spy_w_r[s] -> GetYaxis() -> SetRangeUser( 0, 1.5*max_y_w );
                        h1spy_ww_r[s] -> GetYaxis() -> SetRangeUser( 0, 1.5*max_y_ww );

                        h1spy_r_le[s] -> SetLineColor( hist_colors[s] );
                        h1spy_w_r_le[s] -> SetLineColor( hist_colors[s] );
                        h1spy_ww_r_le[s] -> SetLineColor( hist_colors[s] );
                        h1spy_r_le[s] -> SetMarkerColor( hist_colors[s] );
                        h1spy_w_r_le[s] -> SetMarkerColor( hist_colors[s] );
                        h1spy_ww_r_le[s] -> SetMarkerColor( hist_colors[s] );
                        h1spy_r_le[s] -> SetMarkerStyle( kOpenCircle );
                        h1spy_w_r_le[s] -> SetMarkerStyle( kOpenCircle );
                        h1spy_ww_r_le[s] -> SetMarkerStyle( kOpenCircle );
                        h1spy_r_le[s] -> SetMarkerSize( 1.0 );
                        h1spy_w_r_le[s] -> SetMarkerSize( 1.0 );
                        h1spy_ww_r_le[s] -> SetMarkerSize( 1.0 );
                        h1spy_r_le[s] -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h1spy_w_r_le[s] -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h1spy_ww_r_le[s] -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h1spy_r_le[s] -> GetYaxis() -> SetTitle( "Counts" );
                        h1spy_w_r_le[s] -> GetYaxis() -> SetTitle( "Counts" );
                        h1spy_ww_r_le[s] -> GetYaxis() -> SetTitle( "Counts" );
                        h1spy_r_le[s] -> GetYaxis() -> SetRangeUser( 0, 1.5*max_y );
                        h1spy_w_r_le[s] -> GetYaxis() -> SetRangeUser( 0, 1.5*max_y_w );
                        h1spy_ww_r_le[s] -> GetYaxis() -> SetRangeUser( 0, 1.5*max_y_ww );

                        // zero our all bins expect errors for bins with low stats
                        for ( int b = 1; b <= h1spy_r[s] -> GetNbinsX(); ++b )
                        {
                            if ( std::find( bins_with_too_low_errs.begin(), bins_with_too_low_errs.end(), b ) != bins_with_too_low_errs.end() )
                            {
                                h1spy_r[s] -> SetBinContent( b, 0 );
                                h1spy_w_r[s] -> SetBinContent( b, 0 );
                                h1spy_ww_r[s] -> SetBinContent( b, 0 );
                                h1spy_r[s] -> SetBinError( b, 0 );
                                h1spy_w_r[s] -> SetBinError( b, 0 );
                                h1spy_ww_r[s] -> SetBinError( b, 0 );
                            }
                            else 
                            {
                                h1spy_r_le[s] -> SetBinContent( b, h1spy_r[s] -> GetBinContent( b ) );
                                h1spy_w_r_le[s] -> SetBinContent( b, h1spy_w_r[s] -> GetBinContent( b ) );
                                h1spy_ww_r_le[s] -> SetBinContent( b, h1spy_ww_r[s] -> GetBinContent( b ) );
                                h1spy_r_le[s] -> SetBinError( b, h1spy_r[s] -> GetBinError( b ) );
                                h1spy_w_r_le[s] -> SetBinError( b, h1spy_w_r[s] -> GetBinError( b ) );
                                h1spy_ww_r_le[s] -> SetBinError( b, h1spy_ww_r[s] -> GetBinError( b ) );

                            }
                        }
                    }


                    auto cc = new TCanvas( Form("cc%d%d%d", i, j, l), Form("cc%d%d%d", i, j, l), 1200*3, 1200 );
                    cc -> Divide( 3, 1 );
                    cc -> cd(1);
                    gPad -> SetRightMargin( 0.05 );
                    for ( int s = 0; s < 3; ++s )
                    {
                        h1spy_r[s] -> Draw( s == 0 ? "" : "SAME" );
                        h1spy_r_le[s] -> Draw( "SAME" );
                    }
                    std::vector<std::string > tags = { 
                        "No Weights",
                        CENTTAG, PT1TAG, PT2TAG 
                    };
                    
                    double xx = 0.25, yy = 0.88, text_size = 0.03;
                    for ( size_t i = 0; i < tags.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
                    }                  
                    xx = 0.65;
                    text_size = 0.03;
                    std::vector<std::string> hist_labs = {
                        "Jet10","Jet20","Jet30"
                    };
                    for ( size_t i = 0; i < hist_labs.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), hist_colors[i], hist_labs[i].c_str() , text_size );
                    }
                    cc -> cd(2);
                    gPad -> SetRightMargin( 0.05 );
                    for ( int s = 0; s < 3; ++s )
                    {
                        h1spy_w_r[s] -> Draw( s == 0 ? "" : "SAME" );
                        h1spy_w_r_le[s] -> Draw( "SAME" );
                    }
                    tags = { 
                        "#Sigma E_T Weights",
                    };
                    xx = 0.25;
                    text_size = 0.03;
                    for ( size_t i = 0; i < tags.size(); i++ ) myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
                    xx = 0.65;
                    text_size = 0.03;
                    for ( size_t i = 0; i < hist_labs.size(); i++ )  myText( xx, yy - i * (text_size*1.5), hist_colors[i], hist_labs[i].c_str() , text_size );
                    cc -> cd(3);
                    gPad -> SetRightMargin( 0.05 );
                    for ( int s = 0; s < 3; ++s )                    
                    {
                        h1spy_ww_r[s] -> Draw( s == 0 ? "" : "SAME" );
                        h1spy_ww_r_le[s] -> Draw( "SAME" );
                    }
                    tags = { "Full Weights" };
                    xx = 025;
                    text_size = 0.03;
                    for ( size_t i = 0; i < tags.size(); i++ ) myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
                    xx = 0.65;
                    text_size = 0.035;
                    for ( size_t i = 0; i < hist_labs.size(); i++ )  myText( xx, yy - i * (text_size*1.5), hist_colors[i], hist_labs[i].c_str() , text_size );  

                    cc -> Print( Form("%s/spy_cent_%d-%d_pt1_%d-%d_pt2_%d-%d.png", centdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    delete cc;
                }
      
            }
        } // pt1 bin

        // SIG_INT_RATIO

    }
    // make summary plots of fit parameters and yields, and ratios
    // TH1D * g_signal_yield_ratio[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_signal_yield_ratio[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_v2_fit[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_v3_fit[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_chi2ndf_fit[NCENT_BINS][NPT_BINS];
    TH1D * h1_did_sub[NCENT_BINS][NPT_BINS];

    TH1D * h1_ratio[NCENT_BINS];
    auto fout_ratio = new TFile( "quality_check_signal_yield_ratios.root", "RECREATE" );
    fout_ratio -> cd();
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h1_ratio[i] = new TH1D( Form("h1_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), "Signal Yield Ratio;pt1 bin;Y_{sub} / Y_{matched}", 100,0, 2);
        TH1D * h1_ratios_q[NPT_BINS];
        TH1D * h1_sig_q[NPT_BINS];
        TH1D * h1_raw_q[NPT_BINS];
        TH1D * h1_bkg_q[NPT_BINS];
        TH1D * h1_chi2_q[NPT_BINS];
        TH1D * h1_sub_q[NPT_BINS];

        for ( int j = 0; j < NPT_BINS; ++j )
        {
            h1_ratios_q[j] = new TH1D( Form("h1_rat_%d_%d", i, j), "Signal Yield Ratio;pt2 bin;Y_{sub} / Y_{matched}", NPT_BINS, PT_BINS );
            h1_sig_q[j] = new TH1D( Form("h1_sig_%d_%d", i, j), "Matched Yield;pt2 bin;Y_{true}", NPT_BINS, PT_BINS );
            h1_raw_q[j] = new TH1D( Form("h1_raw_%d_%d", i, j), "Raw Yield;pt2 bin;Y_{raw}", NPT_BINS, PT_BINS );
            h1_chi2_q[j] = new TH1D( Form("h1_chi2_%d_%d", i, j), "Chi2/NDF;pt2 bin;Chi2/NDF", NPT_BINS, PT_BINS );
            h1_bkg_q[j] = new TH1D( Form("h1_bkg_%d_%d", i, j), "Background Yield;pt2 bin;Y_{bkg}", NPT_BINS, PT_BINS );
            h1_sub_q[j] = new TH1D( Form("h1_sub_%d_%d", i, j), "Subbed Yield;pt2 bin;Y_{sub}", NPT_BINS, PT_BINS );

            
            // if ( PT_BINS[j] < PT1_START ) continue; // only make summary plots for pt1 bins we performed the closure test on
            int n_pt2_bins = j + 1; // only have pt2 bins up to pt1 bin
            g_signal_yield_ratio[i][j] = new TGraphErrors( n_pt2_bins );
            // g_signal_yield_ratio[i][j] = new TH1D( Form("h1_signal_yield_ratio_cent_%d-%d_pt1_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]), "Signal Yield Ratio;pt2 bin;Y_{sub} / Y_{matched}", NPT_BINS, PT_BINS );
            g_v2_fit[i][j] = new TGraphErrors( n_pt2_bins );
            g_v3_fit[i][j] = new TGraphErrors( n_pt2_bins );
            g_chi2ndf_fit[i][j] = new TGraphErrors( n_pt2_bins );
            h1_did_sub[i][j] = new TH1D( Form("h1_did_sub_cent_%d-%d_pt1_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]), "Did Subtraction Occur?", NPT_BINS, PT_BINS );
            for ( int l = 0; l < n_pt2_bins; ++l )
            {
                if (l<=j)
                {
                    h1_ratios_q[j] -> SetBinContent( l+1, SIG_INT_RATIO[i][j][l] );
                    h1_ratios_q[j] -> SetBinError( l+1, SIG_INT_RATIO_ERR[i][j][l] );
                    h1_sig_q[j] -> SetBinContent( l+1, SIG_INT_MATCHED[i][j][l] );
                    h1_sig_q[j] -> SetBinError( l+1, SIG_INT_MATCHED_ERR[i][j][l] );
                    h1_raw_q[j] -> SetBinContent( l+1, SIG_INT_RAW[i][j][l] );
                    h1_raw_q[j] -> SetBinError( l+1, SIG_INT_RAW_ERR[i][j][l] );
                    // h1_bkg_q[j] -> SetBinContent( l+1, SIG_INT_SUBBED[i][j][l] );
                    // h1_bkg_q[j] -> SetBinError( l+1, SIG_INT_SUBBED_ERR[i][j][l] );
                    h1_sub_q[j] -> SetBinContent( l+1, SIG_INT_SUBBED[i][j][l] );
                    h1_sub_q[j] -> SetBinError( l+1, SIG_INT_SUBBED_ERR[i][j][l] );
                    h1_bkg_q[j] -> SetBinContent( l+1, SIG_INT_BKGD[i][j][l] );
                    h1_bkg_q[j] -> SetBinError( l+1, SIG_INT_BKGD_ERR[i][j][l] );
                    h1_chi2_q[j] -> SetBinContent( l+1, CHI2_NDF_FIT[i][j][l] );
                    h1_chi2_q[j] -> SetBinError( l+1, 0 ); // not sure how to assign an error on
                }
                    // if (l > j) continue; // only have pt2 bins up to pt1 bin
                // if ( PT_BINS[l] < PT2_START ) continue; // only make summary plots for pt2 bins we performed the closure test on
                double pt2_center = (PT_BINS[l] + PT_BINS[l+1]) / 2.0;
                double pt2_err = (PT_BINS[l+1] - PT_BINS[l]) / 2.0;
                double ratio = SIG_INT_RATIO[i][j][l];
                double ratio_err = SIG_INT_RATIO_ERR[i][j][l];
                g_signal_yield_ratio[i][j] -> SetPoint( l, pt2_center, ratio );
                g_signal_yield_ratio[i][j] -> SetPointError( l, pt2_err, ratio_err );
                // g_signal_yield_ratio[i][j] -> SetBinContent( l+1, ratio );
                // g_signal_yield_ratio[i][j] -> SetBinError( l+1, ratio_err );
                double v2 = V2_FIT[i][j][l];
                double v2_err = V2_FIT_ERR[i][j][l];
                g_v2_fit[i][j] -> SetPoint( l, pt2_center, v2 );
                g_v2_fit[i][j] -> SetPointError( l, pt2_err, v2_err );
                double v3 = V3_FIT[i][j][l];
                double v3_err = V3_FIT_ERR[i][j][l];
                g_v3_fit[i][j] -> SetPoint( l, pt2_center, v3 );
                g_v3_fit[i][j] -> SetPointError( l, pt2_err, v3_err );
                double chi2ndf = CHI2_NDF_FIT[i][j][l];
                std::cout << "Cent [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt1 [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "], pt2 [" << PT_BINS[l] << ", " << PT_BINS[l+1] << "]: v2 = " << v2 << " +/- " << v2_err << ", v3 = " << v3 << " +/- " << v3_err << ", chi2/ndf = " << chi2ndf << std::endl;
                double chi2ndf_err = 0; // not sure how to assign an error on this
                g_chi2ndf_fit[i][j] -> SetPoint( l, pt2_center, chi2ndf );
                g_chi2ndf_fit[i][j] -> SetPointError( l, pt2_err, chi2ndf_err );
                double did_sub =  DID_SUB[i][j][l];
                h1_did_sub[i][j] -> SetBinContent( l+1, did_sub );

                h1_ratio[i] -> Fill( ratio );
            }
            // h1_ratio 

            fout_ratio -> cd();
            h1_ratios_q[j] -> Write();
            h1_sig_q[j] -> Write();
            h1_raw_q[j] -> Write();
            h1_bkg_q[j] -> Write();
            h1_chi2_q[j] -> Write();
            h1_sub_q[j] -> Write();


        }
    }
    // fout_ratio -> Close();
    fout -> cd();
    {
        std::string summarydir = Form("%s/summary", outdir.c_str() );
        gSystem -> Exec( Form("rm -rf %s", summarydir.c_str() ) );
        gSystem -> mkdir( summarydir.c_str() );
        // const int my_colors[] = { kBlack, kRed, kBlue, kMagenta+2, kCyan+2 };
        std::vector<int> my_colors = { kBlack, kRed, kBlue, kMagenta+2, kCyan+2, kGreen+2, kOrange+7 , kViolet+2, kPink+2, kAzure+2 };
        // auto fout_ratio = new TFile( "quality_check_signal_yield_ratios.root", "RECREATE" );
        // fout_ratio -> cd();

        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            auto c1 = new TCanvas("c1", "c1", 1200, 800 );
            gPad -> SetRightMargin( 0.05 );
            c1 -> cd();
            bool first = true;
            int index = 0;
            auto multigraph_v2 = new TMultiGraph();
            auto multigraph_v3 = new TMultiGraph();
            auto multigraph_chi2ndf = new TMultiGraph();
            auto multgraph_ratio = new TMultiGraph();
           
            for ( int j = 0; j < NPT_BINS; ++j )
            {
            
                if ( PT_BINS[j] < PT1_START ) continue; // only plot for pt1 bins that we performed fits on
                g_v2_fit[i][j] -> SetMarkerStyle( kFullCircle );
                g_v2_fit[i][j] -> SetMarkerColor( my_colors[index] );
                g_v2_fit[i][j] -> SetLineColor( my_colors[index] );
                g_v2_fit[i][j] -> SetLineWidth( 1 );
                g_v3_fit[i][j] -> SetMarkerStyle( kFullCircle );
                g_v3_fit[i][j] -> SetMarkerColor( my_colors[index] );
                g_v3_fit[i][j] -> SetLineColor( my_colors[index] );
                g_v3_fit[i][j] -> SetLineWidth( 1 );
                g_chi2ndf_fit[i][j] -> SetMarkerStyle( kFullCircle );
                g_chi2ndf_fit[i][j] -> SetMarkerColor( my_colors[index] );
                g_chi2ndf_fit[i][j] -> SetLineColor( my_colors[index] );
                g_chi2ndf_fit[i][j] -> SetLineWidth( 1 );
                // g_signal_yield_ratio[i][j] -> GetXaxis() -> SetLimits( PT2_START, PT1_START );
                g_signal_yield_ratio[i][j] -> GetYaxis() -> SetRangeUser( 0, 2 );
                g_signal_yield_ratio[i][j] -> SetMarkerStyle( kFullCircle );
                g_signal_yield_ratio[i][j] -> SetMarkerColor( my_colors[index] );
                g_signal_yield_ratio[i][j] -> SetLineColor( my_colors[index] );
                g_signal_yield_ratio[i][j] -> SetLineWidth( 1 );

                index++;
                g_v2_fit[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_v2_fit[i][j] -> GetYaxis() -> SetTitle( "v_{2} from Fit" );
                g_v3_fit[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_v3_fit[i][j] -> GetYaxis() -> SetTitle( "v_{3} from Fit" );
                g_chi2ndf_fit[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_chi2ndf_fit[i][j] -> GetYaxis() -> SetTitle( "#chi^{2}/ndf" );
                g_signal_yield_ratio[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_signal_yield_ratio[i][j] -> GetYaxis() -> SetTitle( "Y_{sub} / Y_{truth}" );
                

                multigraph_v2 -> Add( g_v2_fit[i][j], "PL" );
                multigraph_v3 -> Add( g_v3_fit[i][j], "PL" );
                multigraph_chi2ndf -> Add( g_chi2ndf_fit[i][j], "PL" );
                multgraph_ratio -> Add( g_signal_yield_ratio[i][j], "PL" );
                // fout_ratio -> cd();
                // g_signal_yield_ratio[i][j] -> Write( Form("g_rat_%d_%d", i, j) );
            }


            multgraph_ratio -> GetYaxis() -> SetRangeUser( 0, 2 );
            multgraph_ratio -> GetXaxis() -> SetRangeUser( PT2_START, PT1_START );
            std::vector< TMultiGraph* > multigraphs = { multigraph_v2, multigraph_v3, multigraph_chi2ndf, multgraph_ratio };
            std::vector<std::string> ytitles = { "v_{2,2}", "v_{3,3}", "#chi^{2}/ndf", "Signal Yield Ratio" };
            std::vector<std::string> xtitles = { "p_{T,2} (GeV)", "p_{T,2} (GeV)", "p_{T,2} (GeV)", "p_{T,2} (GeV)" };
            std::vector<std::string> file_names = {
                Form("%s/v2_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ),
                Form("%s/v3_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ),
                Form("%s/chi2ndf_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ),
                Form("%s/signal_yield_ratio_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) 
            };
            std::vector<std::string> tags = { SPHENIXTAG, DATATAG, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) };
            for ( size_t idx = 0; idx < multigraphs.size(); ++idx )
            {
                c1 -> cd();
                multigraphs[idx] -> SetTitle( Form("; %s; %s", xtitles[idx].c_str(), ytitles[idx].c_str() ) );
                multigraphs[idx] -> Draw("A");
                multigraphs[idx] -> GetXaxis() -> SetRangeUser( PT_BINS[0], PT_BINS[NPT_BINS] );
               
                double xx = 0.65, yy = 0.88, text_size = 0.04;
                for ( size_t i = 0; i < tags.size(); i++ )
                {
                    myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str(), text_size );
                }
                auto line = new TLine( PT_BINS[0], 1, PT_BINS[NPT_BINS], 1 );
                line -> SetLineColor( kBlack );
                line -> SetLineStyle( 2 );
                if ( idx == 3 ) line -> Draw("SAME");
                // build legend
                double leg_x1 = 0.6, leg_y1 = 0.15 , leg_x2 = 0.88, leg_y2 = 0.55;
                text_size = 0.035;
                auto legend = new TLegend( leg_x1, leg_y1, leg_x2, leg_y2 );
                legend -> SetBorderSize( 0 );
                legend -> SetFillStyle( 0 );
                legend -> SetTextSize( text_size );
                legend -> SetTextFont( 42 );
                legend -> SetNColumns(1);
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    if (PT_BINS[j] < PT1_START ) continue; // only plot for pt1 bins that we performed fits on
                    legend -> AddEntry( g_v2_fit[i][j], Form("%.1f < p_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] ), "PL" );   
                }
                legend -> Draw("SAME");
                c1 -> Print( file_names[idx].c_str() );
            }
            // do did sub his
            {
                bool first = true;
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    // if (PT_BINS[j] < 10 ) continue; // only plot for pt1 20
                    if (PT_BINS[j] < PT1_START ) continue; // only plot for pt1 bins that we performed fits on
                    c1 -> cd();
                    h1_did_sub[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                    h1_did_sub[i][j] -> GetYaxis() -> SetTitle( "Did Subtraction Occur?" );
                    h1_did_sub[i][j] -> GetYaxis() -> SetRangeUser( -0.1, 1.1 );
                    h1_did_sub[i][j] -> SetMarkerStyle( kFullCircle );
                    h1_did_sub[i][j] -> SetMarkerColor( my_colors[j] );
                    h1_did_sub[i][j] -> SetLineColor( my_colors[j] );
                    h1_did_sub[i][j] -> SetLineWidth( 1 );
                    // h1_did_sub[i][j] -> Draw("P");
                    if ( first )
                    {
                        h1_did_sub[i][j] -> Draw("P");
                        first = false;
                    }
                    else
                    {
                        h1_did_sub[i][j] -> Draw("P SAME");
                    }
                
                }
                double xx = 0.65, yy = 0.88, text_size = 0.04;
                std::vector<std::string> tags = { SPHENIXTAG, DATATAG, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) };
                for ( size_t idx = 0; idx < tags.size(); idx++ )
                {
                    myText( xx, yy - idx * (text_size*1.5), kBlack, tags[idx].c_str(), text_size );
                }
                xx = 0.45;
                text_size = 0.035;
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    if (PT_BINS[j] < PT1_START ) continue;
                    // if (PT_BINS[j] < 10 ) continue; // only plot for pt1 20
                    myText( xx, yy - j * (text_size*1.5), my_colors[j], Form("%.1f < p_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] ), text_size );
                }
                //  myText( xx, yy - NPT_BINS * (text_size*1.5), kBlack, "Did Subtraction Occur?", text_size );
                // c1 -> Print( Form("%s/didsub_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
            }


    
            // // two d 
            {
                gStyle -> SetPalette( 1 );
                c1 -> cd();
                gPad -> SetLogz(0);
                gPad -> SetRightMargin( 0.15 );

                h2_nleads[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_nleads[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_nleads[i] -> GetZaxis() -> SetTitle( "N_{leads}" );
                myText( 0.15, 0.88, kBlack, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), 0.04 );
                h2_nleads[i] -> Draw("COLZ");
                // c1 -> Print( Form("%s/nleads_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                h2_npairs[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );  
                h2_npairs[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_npairs[i] -> GetZaxis() -> SetTitle( "N_{pairs}" );
                myText( 0.15, 0.88, kBlack, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), 0.04 );
                h2_npairs[i] -> Draw("COLZ");
                // diagonalize( h2_chi2_fit[i] );
                // c1 -> Print( Form("%s/npairs_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                
                h2_v2_fit[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_v2_fit[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_v2_fit[i] -> GetZaxis() -> SetTitle( "v_{2,2}" ) ;
                myText( 0.15, 0.88, kBlack, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), 0.04 );
                h2_v2_fit[i] -> Draw("COLZ");
                // diagonalize( h2_chi2_fit[i] );

                c1 -> Print( Form("%s/v2_fit_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                h2_v3_fit[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_v3_fit[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_v3_fit[i] -> GetZaxis() -> SetTitle( "v_{3,3}" ) ;
                myText( 0.15, 0.88, kBlack, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), 0.04 );
                h2_v3_fit[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/v3_fit_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                gPad -> SetLogz(0);
                h2_chi2ndf_fit[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_chi2ndf_fit[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_chi2ndf_fit[i] -> GetZaxis() -> SetTitle( "#chi^{2}/ndf" ) ;
                myText( 0.15, 0.88, kBlack, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), 0.04 );
                h2_chi2ndf_fit[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/chi2ndf_fit_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );  

             
                c1 -> cd();
                gPad -> SetLogz(0);
                h2_sig_int_subbed[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_sig_int_subbed[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_sig_int_subbed[i] -> GetZaxis() -> SetTitle( "Signal" ) ;
                h2_sig_int_subbed[i] -> Draw("COLZ");
                // c1 -> Print( Form("%s/signal_subbed_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                c1 -> cd();
                gPad -> SetLogz(0);
                h2_did_sub[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_did_sub[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_did_sub[i] -> GetZaxis() -> SetTitle( "Did Subtraction Occur?" ) ;
                h2_did_sub[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/did_sub_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );

                c1 -> cd();
                // set color palette to jet
           
                // subtract 1 from each bin to get ratio of subbed to matched
                for ( int x = 1; x <= h2_sig_int_ratio[i] -> GetNbinsX(); ++x )
                {                    
                    for ( int y = 1; y <= h2_sig_int_ratio[i] -> GetNbinsY(); ++y )
                    {                        
                        double content = h2_sig_int_ratio[i] -> GetBinContent(x,y);
                        // h2_sig_int_ratio[i] -> SetBinContent( x, y, content - 1 ); // ratio of subbed to matched, so subtract 1 to get deviation from matched
                    }
                }
                h2_sig_int_ratio[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_sig_int_ratio[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_sig_int_ratio[i] -> GetZaxis() -> SetTitle( "Signal Ratio (Subbed / Matched)" ) ;
                myText( 0.15, 0.88, kBlack, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), 0.04 );
                h2_sig_int_ratio[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/signal_ratio_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );

                
            }

             // draw ration
            {
                    auto c3 = new TCanvas("c3", "c3", 1200, 800 );
                    gPad -> SetRightMargin( 0.15 );
                    h1_ratio[i] -> GetXaxis() -> SetTitle( "Y_{sub} / Y_{matched}" );
                    h1_ratio[i] -> GetYaxis() -> SetTitle( "Counts" );
                    h1_ratio[i] -> GetYaxis() -> SetRangeUser( 0, h1_ratio[i] -> GetMaximum() * 1.2 );
                    h1_ratio[i] -> Draw();
                    double xx = 0.65, yy = 0.88, text_size = 0.04;
                    std::vector<std::string> tags = { SPHENIXTAG, DATATAG, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) };
                    for ( size_t idx = 0; idx < tags.size(); idx++ )
                    {
                        myText( xx, yy - idx * (text_size*1.5), kBlack, tags[idx].c_str(), text_size );
                    }
                    // c3 -> Print( Form("%s/signal_yield_ratio_distribution_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                    delete c3;
            }

        }

        // fout_ratio -> Close();
        

    }

    std::cout << "Finished fits. Now writing output file: " << outfile << std::endl;
    
    fout -> cd();
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h2_nleads[i] -> Write();
        h2_npairs[i] -> Write();
        h2_norm_fit[i] -> Write();
        h2_v2_fit[i] -> Write();
        h2_v3_fit[i] -> Write();
        h2_chi2_fit[i] -> Write();
        h2_ndf_fit[i] -> Write();
        h2_chi2ndf_fit[i] -> Write();
        h2_failed_fit[i] -> Write();
        h2_yieldtolow[i] -> Write();
        h2_did_sub[i] -> Write();
        h2_yield_mid[i] -> Write();
        h2_sig_int_matched[i] -> Write();
        h2_sig_int_subbed[i] -> Write();
        h2_sig_int_raw[i] -> Write();
        h2_sig_int_ratio[i] -> Write();
    }


    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            h1_cent[i][j] -> Write( Form("h1_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            h1_sumeT[i][j] -> Write( Form("h1_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            h2_cent_sumeT[i][j] -> Write( Form("h2_cent_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            h1_weights[i][j] -> Write( Form("h1_weights_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            for (int l = 0; l < NPT_BINS; ++l )
            {
                if ( l > j ) continue; // only do for pt2 bins <= pt1 bin
                for (int k = 0; k < 3; ++k )
                {
                    h1_dphi[i][j][l][k] -> Write( Form("h1_dphi_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                    h1_dphi_deta[i][j][l][k] -> Write( Form("h1_dphi_deta_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                    h1_dphi_excl[i][j][l][k] -> Write( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                }
            }
            for (int k = 0; k < 3; ++k )
            {
                h1_pt1[i][j][k] -> Write( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                h1_pt2[i][j][k] -> Write( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                h1_pt[i][j][k] -> Write( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
            }
        }
    }
    std::cout << "Finished writing histograms to file." << std::endl;
    fout -> Close();
    fout_ratio -> Close();
    std::cout << "Successfully loaded histograms from file: " << infile << std::endl;
    fin -> Close();
    return 0;
}
int closure_dat( const std::string & infile  )
{

    gSystem -> Exec( Form("mkdir -p %s", CLOSURE_DIR.c_str()) );
    auto basename = cppBash::basename( infile , true );
    std::string outdir = Form("%s/%s", CLOSURE_DIR.c_str(), basename.c_str() );
    std::string plotdir = Form("%s/plots", outdir.c_str() );
    
    std::cout << "Output directory: " << outdir << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    gSystem -> Exec( Form("mkdir -p %s", plotdir.c_str()) );

    std::string outfile = Form("%s/plots.root", outdir.c_str());
   
    auto fin = TFile::Open( infile.c_str(), "READ" );
    std::cout << "Opened file: " << infile << std::endl;
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
    
    TH2D * h2_cent_sumeT[ NCENT_BINS ][ NPT_BINS ];
    TH1D * h1_cent[ NCENT_BINS ][ NPT_BINS ];
    TH1D * h1_sumeT[ NCENT_BINS ][ NPT_BINS ];

    TH1D * h1_dphi[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched
    TH1D * h1_dphi_deta[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched  
    TH1D * h1_dphi_excl[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 1 ]; // all, matched, unmatched

    TH1D * h1_pt1[ NCENT_BINS  ][ NPT_BINS + 1][ 1 ];
    TH1D * h1_pt2[ NCENT_BINS ][ NPT_BINS + 1][ 1 ];
    TH1D * h1_pt[ NCENT_BINS ][ NPT_BINS + 1  ][ 1 ];


    std::vector< std::string > dphi_suffixes = {"all"};
 
    double NLEADS[NCENT_BINS][NPT_BINS];
    double NPAIRS[NCENT_BINS][NPT_BINS][NPT_BINS];

    double NORM_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double NORM_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V2_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V3_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V2_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double V3_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double CHI2_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double NDF_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    double CHI2_NDF_FIT[NCENT_BINS][NPT_BINS][NPT_BINS];
    bool FIT_SUCCESS[NCENT_BINS][NPT_BINS][NPT_BINS];

    bool DID_SUB[NCENT_BINS][NPT_BINS][NPT_BINS];

    double SIG_INT_MATCHED[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_MATCHED_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_SUBBED[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_SUBBED_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RATIO[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RATIO_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RAW[NCENT_BINS][NPT_BINS][NPT_BINS];
    double SIG_INT_RAW_ERR[NCENT_BINS][NPT_BINS][NPT_BINS];

    memset( NLEADS, 0, sizeof(NLEADS) );
    memset( NPAIRS, 0, sizeof(NPAIRS) );

    memset( NORM_FIT, 0, sizeof(NORM_FIT) );
    memset( NORM_FIT_ERR, 0, sizeof(NORM_FIT_ERR) );
    memset( V2_FIT, 0, sizeof(V2_FIT) );
    memset( V3_FIT, 0, sizeof(V3_FIT) );
    memset( V2_FIT_ERR, 0, sizeof(V2_FIT_ERR) );
    memset( V3_FIT_ERR, 0, sizeof(V3_FIT_ERR) );

    memset( DID_SUB, 0, sizeof(DID_SUB) );

    memset( CHI2_FIT, 0, sizeof(CHI2_FIT) );
    memset( NDF_FIT, 0, sizeof(NDF_FIT) );
    memset( CHI2_NDF_FIT, 0, sizeof(CHI2_NDF_FIT) );
    memset( FIT_SUCCESS, 0, sizeof(FIT_SUCCESS) );

    memset( SIG_INT_MATCHED, 0, sizeof(SIG_INT_MATCHED) );
    memset( SIG_INT_MATCHED_ERR, 0, sizeof(SIG_INT_MATCHED_ERR) );
    memset( SIG_INT_SUBBED, 0, sizeof(SIG_INT_SUBBED) );
    memset( SIG_INT_SUBBED_ERR, 0, sizeof(SIG_INT_SUBBED_ERR) );
    memset( SIG_INT_RATIO, 0, sizeof(SIG_INT_RATIO) );
    memset( SIG_INT_RATIO_ERR, 0, sizeof(SIG_INT_RATIO_ERR) );
    memset( SIG_INT_RAW, 0, sizeof(SIG_INT_RAW) );
    memset( SIG_INT_RAW_ERR, 0, sizeof(SIG_INT_RAW_ERR) );

    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            h2_cent_sumeT[i][j] = (TH2D *) fin -> Get( get_histname( "h2_cent_sumeT", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( "h_cent_sumeT_sim", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            h1_cent[i][j] = (TH1D *) fin -> Get( get_histname( "h1_cent", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( "h1_cent_sim", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            h1_sumeT[i][j] = (TH1D *) fin -> Get( get_histname( "h1_sumeT", CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( "h1_sumeT_sim", CENT_BINS[i],   CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            
            NLEADS[i][j] = h1_sumeT[i][j] -> Integral();
            
            
            for ( int l = 0; l < NPT_BINS; ++l )
            {
                for ( int k = 0; k < 1; ++k )
                {
                    h1_dphi[i][j][l][k] = (TH1D *) fin -> Get( get_histname( Form("h1_dphi_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_pt2bin%d_%s_sim", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                    h1_dphi_deta[i][j][l][k] = (TH1D *) fin -> Get( get_histname( Form("h1_dphi_deta_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_deta_pt2bin%d_%s_sim", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                    h1_dphi_excl[i][j][l][k] = (TH1D *) fin -> Get( get_histname( Form("h1_dphi_excl_pt2bin%d_%s", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_dphi_excl_pt2bin%d_%s_sim", l, dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                }
                NPAIRS[i][j][l] = h1_dphi_excl[i][j][l][0] -> Integral();

            }

            for ( int k = 0; k < 1; ++k )
            {
                h1_pt1[i][j][k] = (TH1D *) fin -> Get( get_histname( Form("h1_pt1_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_pt1_%s_sim", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                h1_pt2[i][j][k] = (TH1D *) fin -> Get( get_histname( Form("h1_pt2_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_pt2_%s_sim", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
                h1_pt[i][j][k] = (TH1D *) fin -> Get( get_histname( Form("h1_pt_%s", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() ) -> Clone( get_histname( Form("h1_pt_%s_sim", dphi_suffixes[k].c_str()), CENT_BINS[i], CENT_BINS[i+1], PT_BINS[j], PT_BINS[j+1] ).c_str() );
            }
        } // pt1 bin
        for (int k = 0; k < 1; ++k )
        {
           h1_pt1[i][NPT_BINS][k] = (TH1D *) fin -> Get( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) ) -> Clone( Form("h1_pt1_cent_%d-%d_%s_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
           h1_pt2[i][NPT_BINS][k] = (TH1D *) fin -> Get( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) ) -> Clone( Form("h1_pt2_cent_%d-%d_%s_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
           h1_pt[i][NPT_BINS][k] = (TH1D *) fin -> Get( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) ) -> Clone( Form("h1_pt_cent_%d-%d_%s_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
        }
    }
    std::cout << "Finished loading histograms from file." << std::endl;
    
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

   
    TH2D * h2_nleads[ NCENT_BINS ];
    TH2D * h2_npairs[ NCENT_BINS ];
    
    TH2D * h2_norm_fit[ NCENT_BINS ];
    TH2D * h2_v2_fit[ NCENT_BINS ];
    TH2D * h2_v3_fit[ NCENT_BINS ];
    TH2D * h2_chi2_fit[ NCENT_BINS ];
    TH2D * h2_ndf_fit[ NCENT_BINS ];
    TH2D * h2_chi2ndf_fit[ NCENT_BINS ];

    TH2D * h2_failed_fit[ NCENT_BINS ];
    TH2D * h2_yieldtolow[ NCENT_BINS ];
    TH2D * h2_did_sub[ NCENT_BINS ];
    TH2D * h2_yield_mid[ NCENT_BINS ];
    
    TH2D * h2_sig_int_matched[ NCENT_BINS ];
    TH2D * h2_sig_int_subbed[ NCENT_BINS ];
    TH2D * h2_sig_int_raw[ NCENT_BINS ];
    TH2D * h2_sig_int_ratio[ NCENT_BINS ];
    
    SetsPhenixStyle();
    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    fout -> cd();

    TCanvas * c = new TCanvas( "c", "c", 1200, 1200 );
    gPad -> SetRightMargin( 0.05 );
    c -> cd();
    TPad * pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
    TPad * pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.3);

    const int colors[] = { kBlack, kRed+2, kAzure - 2, kMagenta, kCyan+1 , kGreen+2, kOrange+7, kViolet+2 };
    const int markers[] = { 20, 21, 22, 23, 24, 25 };
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h2_nleads[i] = new TH2D( Form("h2_nleads_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_nleads_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_npairs[i] = new TH2D( Form("h2_npairs_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_npairs_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );

        h2_norm_fit[i] = new TH2D( Form("h2_norm_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_norm_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_v2_fit[i] = new TH2D( Form("h2_v2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_v2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_v3_fit[i] = new TH2D( Form("h2_v3_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_v3_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_chi2_fit[i] = new TH2D( Form("h2_chi2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_chi2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_ndf_fit[i] = new TH2D( Form("h2_ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );       
        h2_chi2ndf_fit[i] = new TH2D( Form("h2_chi2ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_chi2ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        
        h2_failed_fit[i] = new TH2D( Form("h2_failed_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_failed_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_yieldtolow[i] = new TH2D( Form("h2_yieldtolow_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_yieldtolow_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_did_sub[i] = new TH2D( Form("h2_did_sub_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_did_sub_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_yield_mid[i] = new TH2D( Form("h2_yield_mid_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_yield_mid_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );

        h2_sig_int_matched[i] = new TH2D( Form("h2_sig_int_matched_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_matched_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_sig_int_subbed[i] = new TH2D( Form("h2_sig_int_subbed_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_subbed_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_sig_int_raw[i] = new TH2D( Form("h2_sig_int_raw_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_raw_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );
        h2_sig_int_ratio[i] = new TH2D( Form("h2_sig_int_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), Form("h2_sig_int_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), NPT_BINS, PT_BINS, NPT_BINS, PT_BINS );

        std::string centdir = Form("%s/cent_%d-%d", plotdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        gSystem -> Exec( Form("rm -rf %s", centdir.c_str()) );
        gSystem -> Exec( Form("mkdir -p %s", centdir.c_str()) );
        
        std::string CENTTAG = Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            if ( PT_BINS[j] < PT1_START ) continue; // only do for pt1 bins >= 25 GeV to speed up closure test (can always add more later if needed)
            for (int l = 0; l <= j; ++l ) // only do for pt2 <= pt1 to speed up closure test (can always add more later if needed)
            {
                if ( PT_BINS[l] < PT2_START ) continue;
                
                bool yield_below_thres = false;
                bool fit_failed        = false;
                bool did_sub         = false;

                {
                    c -> cd();
                    gPad -> SetRightMargin( 0.0 );
                    gPad -> SetLeftMargin( 0.0 );
                    gPad -> SetBottomMargin( 0.0 );
                    gPad -> SetTopMargin( 0.0 );
                    pad1 -> Draw();
                    pad2 -> Draw();
                    pad1 -> cd();
                    gPad -> SetBottomMargin( 0.0 );
                    gPad -> SetRightMargin( 0.05 );
                    gPad -> SetLeftMargin( 0.12 );
                    gPad -> SetTopMargin( 0.05 );
                    pad2 -> cd();
                    gPad -> SetTopMargin( 0.0 );
                    gPad -> SetRightMargin( 0.05 );
                    gPad -> SetLeftMargin( 0.12 );
                    gPad -> SetBottomMargin( 0.3 );     
                    pad1 -> cd();
                }

                h2_nleads[i] -> SetBinContent( j+1, l+1, NLEADS[i][j] );
                h2_npairs[i] -> SetBinContent( j+1, l+1, NPAIRS[i][j][l] );
                if ( NLEADS[i][j] == 0 || NPAIRS[i][j][l] == 0 )  yield_below_thres = true;

                std::string PT1TAG = Form("%.1f #leq #it{p}_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] );
                std::string PT2TAG = Form("%.1f #leq #it{p}_{T,2} < %.1f GeV", PT_BINS[l], PT_BINS[l+1] );
                std::string INCLUSIVE_LAB = "Inclusive, |#Delta#eta| > 0.8 (Scaled)";

                auto h1_dphi_deta_all = (TH1D*) h1_dphi_deta[i][j][l][0] -> Clone( Form("h1_dphi_deta_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_all_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );                
                auto deta_yield = sum_yield( h1_dphi_deta_all, YI, YF ).first;
                auto h1_dphi_excl_all = (TH1D*) h1_dphi_excl[i][j][l][0] -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_all", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto excl_all_yield = sum_yield( h1_dphi_excl_all, YI, YF ).first;
                int n_bins_fit = h1_dphi_deta_all -> FindBin( FITB ) - h1_dphi_deta_all -> FindBin( FITA )  ;

                h2_yield_mid[i] -> SetBinContent( j+1, l+1, deta_yield );

                if ( deta_yield < n_bins_fit ) yield_below_thres = true;
                
                double ratio_deta = (yield_below_thres) ? 1.0 : excl_all_yield / deta_yield; // default to 1
                h1_dphi_deta_all -> Scale( ratio_deta );
                if ( sum_yield( h1_dphi_deta_all, YI, YF ).first == 0 ) yield_below_thres = true;
                if ( ratio_deta == 1.0 ) INCLUSIVE_LAB = "Inclusive, |#Delta#eta| > 0.8";

                h2_yieldtolow[i] -> SetBinContent( j+1, l+1, static_cast<double>(yield_below_thres) );

                double _norm_fit = 0, _norm_fit_err = 0, _v2_fit = 0, _v2_fit_err = 0, _v3_fit = 0, _v3_fit_err = 0, _chi2_fit = 0, _ndf_fit = 0, _chi2ndf_fit = 0;
                double _norm_ideal = 0, _norm_ideal_err = 0, _v2_ideal = 0, _v2_ideal_err = 0, _v3_ideal = 0, _v3_ideal_err = 0, _chi2_ideal = 0, _ndf_ideal = 0, _chi2ndf_ideal = 0;
                std::string fit_lab = "";
                std::string ideal_fit_lab = "";


                auto f1 = new TF1( Form("f_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", 
                        (int)CENT_BINS[i], (int)CENT_BINS[i+1], 
                        (int)PT_BINS[j], (int)PT_BINS[j+1], 
                        (int)PT_BINS[l], (int)PT_BINS[l+1]), 
                flowFunction, FITA, FITB, 3 
                );
                if ( yield_below_thres )
                { 
                    did_sub = false; 
                    // f1 -> SetParLimits( 0, 0, 10000 );
                    f1 ->FixParameter( 1, 0 );
                    f1 ->FixParameter( 2, 0 );
                    f1 ->SetParameters(1, 0, 0 );
                }
                else 
                {
                    f1 ->SetParLimits( 1, 0, 0.5 );
                    f1 ->SetParLimits( 2, 0, 0.5 );
                    f1 -> SetParameters( 1.0, 0.05, 0.02 );
                }
                bool fit_is_empty = ( h1_dphi_deta_all -> Integral( h1_dphi_deta_all -> FindBin(FITA), h1_dphi_deta_all -> FindBin(FITB) ) == 0 );
                if ( fit_is_empty )                
                {
                    fit_failed = true;
                    fit_lab = "Fit Failed (Empty)";
                }
                else 
                {
                    h1_dphi_deta_all -> Fit( f1, "RNMEQ", "", FITA, FITB );
                }
                _norm_fit = f1 -> GetParameter(0);
                _norm_fit_err = f1 -> GetParError(0);
                _v2_fit = f1 -> GetParameter(1);
                _v2_fit_err = f1 -> GetParError(1);
                _v3_fit = f1 -> GetParameter(2);
                _v3_fit_err = f1 -> GetParError(2);

                _chi2_fit = f1 -> GetChisquare();
                _ndf_fit = f1 -> GetNDF();
                did_sub = true;
                if ( _ndf_fit > 0 ) _chi2ndf_fit = _chi2_fit / _ndf_fit;
                else 
                {
                    _chi2ndf_fit = 0;
                    fit_failed = true;
                }
                if ( _chi2ndf_fit > 10 ) { fit_failed = true; } 

                if ( fit_failed ) 
                {
                    fit_lab = "Fit Failed";
                    _norm_fit = 0;
                    _norm_fit_err = 0;
                    _v2_fit = 0;
                    _v2_fit_err = 0;
                    _v3_fit = 0;
                    _v3_fit_err = 0;
                    did_sub = false;
                }

                {
                    h2_norm_fit[i] -> SetBinContent( j+1, l+1, _norm_fit );
                    h2_v2_fit[i] -> SetBinContent( j+1, l+1, _v2_fit );
                    h2_v3_fit[i] -> SetBinContent( j+1, l+1, _v3_fit );
                    h2_norm_fit[i] -> SetBinError( j+1, l+1, _norm_fit_err );
                    h2_v2_fit[i] -> SetBinError( j+1, l+1, _v2_fit_err );
                    h2_v3_fit[i] -> SetBinError( j+1, l+1, _v3_fit_err );
                    h2_chi2_fit[i] -> SetBinContent( j+1, l+1, _chi2_fit );
                    h2_ndf_fit[i] -> SetBinContent( j+1, l+1, _ndf_fit );
                    h2_chi2ndf_fit[i] -> SetBinContent( j+1, l+1, _chi2ndf_fit );

                    h2_failed_fit[i] -> SetBinContent( j+1, l+1, static_cast<double>(fit_failed) );
                    h2_did_sub[i]    -> SetBinContent( j+1, l+1, static_cast<double>(did_sub) );
                    h2_yieldtolow[i] -> SetBinContent( j+1, l+1, static_cast<double>(yield_below_thres) );

                    
                    NORM_FIT[i][j][l] = _norm_fit;
                    NORM_FIT_ERR[i][j][l] = _norm_fit_err;
                    V2_FIT[i][j][l] = _v2_fit;
                    V2_FIT_ERR[i][j][l] = _v2_fit_err;
                    V3_FIT[i][j][l] = _v3_fit;
                    V3_FIT_ERR[i][j][l] = _v3_fit_err;
                    CHI2_FIT[i][j][l] = _chi2_fit;
                    NDF_FIT[i][j][l] = _ndf_fit;
                    CHI2_NDF_FIT[i][j][l] = _chi2ndf_fit;
                    FIT_SUCCESS[i][j][l] = !fit_failed;
                }

                auto h1_dphi_excl_subbed_all = (TH1D*) h1_dphi_excl_all -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_all_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                if ( did_sub )
                {
                    {
                        auto f_bg = new TF1( Form("f_bg_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f1 -> SetRange( 0, TMath::Pi() );
                        // h1_dphi_excl_subbed_all -> Add( f1, -1 );
                        for ( int b = 1; b <= h1_dphi_excl_subbed_all -> GetNbinsX(); ++b )
                        {
                            double x = h1_dphi_excl_subbed_all -> GetBinContent( b );
                            double phi = h1_dphi_excl_subbed_all -> GetXaxis() -> GetBinCenter( b );
                            double bg = f_bg -> Eval( phi );
                            double sub = x - bg;
                            h1_dphi_excl_subbed_all -> SetBinContent( b, sub );
                        }
                        fit_lab = Form("v_{2,2} = %.3f #pm %.3f, v_{3,3} = %.3f #pm %.3f, #chi^{2}/NDF = %.2f", _v2_fit, _v2_fit_err, _v3_fit, _v3_fit_err, _chi2_fit/_ndf_fit );
                    }
               
                }
                else
                {
                    fit_lab = "Subtraction Not Performed";
                    ideal_fit_lab = "";
                }

                {
                    h1_dphi_excl_subbed_all -> SetName( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    fout -> cd();
                    h1_dphi_excl_subbed_all -> Write();
                }

                std::string ratio_lab = "";
                {
                    auto [subbed_yield, subbed_yield_err] = sum_yield( h1_dphi_excl_subbed_all, SIGI, SIGF );
                    auto [excl_all_yield, excl_all_yield_err] = sum_yield( h1_dphi_excl_all, SIGI, SIGF );
                    SIG_INT_SUBBED[i][j][l] = subbed_yield;
                    SIG_INT_SUBBED_ERR[i][j][l] = subbed_yield_err;
                    SIG_INT_RAW[i][j][l] = excl_all_yield;
                    SIG_INT_RAW_ERR[i][j][l] = excl_all_yield_err;
                    
                    double ratio_subbed = (excl_all_yield > 0) ? subbed_yield / excl_all_yield : 0;
                    double ratio_subbed_err = 0;
                    SIG_INT_RATIO[i][j][l] = ratio_subbed;
                    SIG_INT_RATIO_ERR[i][j][l] = ratio_subbed_err;
                    if ( ratio_subbed > 1.1 || ratio_subbed < 0.9 )
                    {
                        std::cout << "Warning: Ratio of subtracted yield to matched yield is " << ratio_subbed << " +/- " << ratio_subbed_err << " for cent [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt1 [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "], pt2 [" << PT_BINS[l] << ", " << PT_BINS[l+1] << "]" << std::endl;
                    }
                    ratio_lab = Form("Y_{sig} / Y_{raw} = %.2f #pm %.2f", ratio_subbed, ratio_subbed_err );
                    h2_sig_int_subbed[i] -> SetBinContent( j+1, l+1, subbed_yield );
                    h2_sig_int_subbed[i] -> SetBinError( j+1, l+1, subbed_yield_err );
                    h2_sig_int_raw[i] -> SetBinContent( j+1, l+1, excl_all_yield );
                    h2_sig_int_raw[i] -> SetBinError( j+1, l+1, excl_all_yield_err );
                }

                
                DID_SUB[i][j][l] = did_sub;

                // make first plot
                {

                    std::vector< TH1D * > hists = { 
                        h1_dphi_excl_all, 
                        h1_dphi_excl_subbed_all,
                        h1_dphi_deta_all
                    };
                    std::vector<std::string> hist_labs = {
                        "Unsubtracted", 
                        "Subtracted",
                        INCLUSIVE_LAB.c_str()
                    };
                    std::vector<int> hist_colors = {
                        kBlack,
                        kAzure-2,
                        kRed +1
                    };
                    std::vector<int> hist_markers = {
                        20,
                        21,
                        23
                    };
                    std::vector<std::string> draw_opts = {
                        "E1",
                        "SAME E1",
                        "SAME"
                    };
                
                    pad1 -> cd();
                    double max_y = 0;
                    for ( auto h : hists )
                    {
                        double local_max = h -> GetMaximum();
                        if ( local_max > max_y ) max_y = local_max;
                    }
                    max_y *= 1.5;
                    for ( size_t idx = 0; idx < hists.size(); ++idx )
                    {
                        auto h = hists[idx];
                        h -> SetLineColor( hist_colors[idx] );
                        h -> SetMarkerColor( hist_colors[idx] );
                        h -> SetMarkerStyle( hist_markers[idx] );
                        h -> SetMarkerSize( 1.0 );
                        h -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h -> GetYaxis() -> SetTitle( "Counts" );
                        h -> GetYaxis() -> SetRangeUser( 0, max_y );
                        h -> Draw( draw_opts[idx].c_str() );
                    }

                    std::vector<std::string > tags = { 
                        SPHENIXTAG,
                        "Au+Au#kern[0.1]{#sqrt{#it{s}_{_{NN}}}} = 200 GeV",
                        "Exclusive #Delta#phi",
                        CENTTAG, 
                        PT1TAG, PT2TAG };
                    double xx = 0.15, yy = 0.88, text_size = 0.03;
                    for ( size_t i = 0; i < tags.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
                    }
                    
                    xx = 0.4;
                    text_size = 0.03;
                    for ( size_t i = 0; i < hist_labs.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), hist_colors[i], hist_labs[i].c_str() , text_size );
                    }
                    if (!did_sub)
                    {
                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, "Subtraction Not Performed", text_size );
                        myText( xx, yy - (hist_labs.size()+1) * (text_size*1.5), kBlack, ratio_lab.c_str() , text_size );
                    }
                    else
                    {
                        auto f_bg = new TF1( Form("f_bg_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f_bg -> SetLineColor( kRed );
                        f_bg -> SetLineStyle( 1 );
                        f_bg -> Draw("SAME");
                        auto f_bg_extrap = new TF1( Form("f_bg_extrap_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITB, TMath::Pi(), 3 );
                        f_bg_extrap -> SetParameters( _norm_fit, _v2_fit, _v3_fit );
                        f_bg_extrap -> SetLineColor( kRed );
                        f_bg_extrap -> SetLineStyle( 2 );
                        f_bg_extrap -> Draw("SAME");

                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, fit_lab.c_str() , text_size );
                        myText( xx, yy - (hist_labs.size()+1) * (text_size*1.5), kBlack, ratio_lab.c_str() , text_size );
                    }
                
                    auto h1_rat = (TH1D*) h1_dphi_excl_subbed_all -> Clone( Form("h1_ratio_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    h1_rat -> Divide( h1_dphi_excl_all );
                    pad2 -> cd();
                    h1_rat -> GetYaxis() -> SetTitle( "Sub. / Raw" );
                    h1_rat -> GetYaxis() -> SetRangeUser( 0, 2 );
                    h1_rat -> GetYaxis() -> SetTitleOffset( 0.5 );
                    h1_rat -> GetYaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetYaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                    h1_rat -> GetXaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetXaxis() -> SetTitleOffset( 1.0 );
                    h1_rat -> GetXaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> SetMarkerStyle( 21 );
                    h1_rat -> SetMarkerSize( 1.0 );
                    h1_rat -> Draw();
                    auto line = new TLine( 0, 1, TMath::Pi(), 1 );
                    line -> SetLineColor( kBlack );
                    line -> SetLineStyle( 2 );
                    line -> Draw("SAME");

                    c -> Print( Form("%s/closure_cent_%d-%d_pt1_%d-%d_pt2_%d-%d.png", centdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                }
      
            }
        } // pt1 bin

        // SIG_INT_RATIO

    }


    // make summary plots of fit parameters and yields, and ratios
    // TH1D * g_signal_yield_ratio[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_signal_yield_ratio[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_v2_fit[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_v3_fit[NCENT_BINS][NPT_BINS];
    TGraphErrors * g_chi2ndf_fit[NCENT_BINS][NPT_BINS];
    TH1D * h1_did_sub[NCENT_BINS][NPT_BINS];

    TH1D * h1_ratio[NCENT_BINS];
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h1_ratio[i] = new TH1D( Form("h1_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]), "Signal Yield Ratio;pt1 bin;Y_{sub} / Y_{matched}", 100,0, 2);
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            // if ( PT_BINS[j] < PT1_START ) continue; // only make summary plots for pt1 bins we performed the closure test on
            int n_pt2_bins = j + 1; // only have pt2 bins up to pt1 bin
            g_signal_yield_ratio[i][j] = new TGraphErrors( n_pt2_bins );
            // g_signal_yield_ratio[i][j] = new TH1D( Form("h1_signal_yield_ratio_cent_%d-%d_pt1_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]), "Signal Yield Ratio;pt2 bin;Y_{sub} / Y_{matched}", NPT_BINS, PT_BINS );
            g_v2_fit[i][j] = new TGraphErrors( n_pt2_bins );
            g_v3_fit[i][j] = new TGraphErrors( n_pt2_bins );
            g_chi2ndf_fit[i][j] = new TGraphErrors( n_pt2_bins );
            h1_did_sub[i][j] = new TH1D( Form("h1_did_sub_cent_%d-%d_pt1_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]), "Did Subtraction Occur?", NPT_BINS, PT_BINS );
            for ( int l = 0; l < n_pt2_bins; ++l )
            {
                // if (l > j) continue; // only have pt2 bins up to pt1 bin
                // if ( PT_BINS[l] < PT2_START ) continue; // only make summary plots for pt2 bins we performed the closure test on
                double pt2_center = (PT_BINS[l] + PT_BINS[l+1]) / 2.0;
                double pt2_err = (PT_BINS[l+1] - PT_BINS[l]) / 2.0;
                double ratio = SIG_INT_RATIO[i][j][l];
                double ratio_err = SIG_INT_RATIO_ERR[i][j][l];
                g_signal_yield_ratio[i][j] -> SetPoint( l, pt2_center, ratio );
                g_signal_yield_ratio[i][j] -> SetPointError( l, pt2_err, ratio_err );
                // g_signal_yield_ratio[i][j] -> SetBinContent( l+1, ratio );
                // g_signal_yield_ratio[i][j] -> SetBinError( l+1, ratio_err );
                double v2 = V2_FIT[i][j][l];
                double v2_err = V2_FIT_ERR[i][j][l];
                g_v2_fit[i][j] -> SetPoint( l, pt2_center, v2 );
                g_v2_fit[i][j] -> SetPointError( l, pt2_err, v2_err );
                double v3 = V3_FIT[i][j][l];
                double v3_err = V3_FIT_ERR[i][j][l];
                g_v3_fit[i][j] -> SetPoint( l, pt2_center, v3 );
                g_v3_fit[i][j] -> SetPointError( l, pt2_err, v3_err );
                double chi2ndf = CHI2_NDF_FIT[i][j][l];
                std::cout << "Cent [" << CENT_BINS[i] << ", " << CENT_BINS[i+1] << "], pt1 [" << PT_BINS[j] << ", " << PT_BINS[j+1] << "], pt2 [" << PT_BINS[l] << ", " << PT_BINS[l+1] << "]: v2 = " << v2 << " +/- " << v2_err << ", v3 = " << v3 << " +/- " << v3_err << ", chi2/ndf = " << chi2ndf << std::endl;
                double chi2ndf_err = 0; // not sure how to assign an error on this
                g_chi2ndf_fit[i][j] -> SetPoint( l, pt2_center, chi2ndf );
                g_chi2ndf_fit[i][j] -> SetPointError( l, pt2_err, chi2ndf_err );
                double did_sub =  DID_SUB[i][j][l];
                h1_did_sub[i][j] -> SetBinContent( l+1, did_sub );

                h1_ratio[i] -> Fill( ratio );
            }
            // h1_ratio 
        }
    }
    {
        std::string summarydir = Form("%s/summary", outdir.c_str() );
        gSystem -> Exec( Form("rm -rf %s", summarydir.c_str() ) );
        gSystem -> mkdir( summarydir.c_str() );
        // const int my_colors[] = { kBlack, kRed, kBlue, kMagenta+2, kCyan+2 };
        std::vector<int> my_colors = { kBlack, kRed, kBlue, kMagenta+2, kCyan+2, kGreen+2, kOrange+7 , kViolet+2, kPink+2, kAzure+2 };
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            auto c1 = new TCanvas("c1", "c1", 1200, 800 );
            gPad -> SetRightMargin( 0.05 );
            c1 -> cd();
            bool first = true;
            int index = 0;
            auto multigraph_v2 = new TMultiGraph();
            auto multigraph_v3 = new TMultiGraph();
            auto multigraph_chi2ndf = new TMultiGraph();
            auto multgraph_ratio = new TMultiGraph();
            for ( int j = 0; j < NPT_BINS; ++j )
            {
            
                if ( PT_BINS[j] < PT1_START ) continue; // only plot for pt1 bins that we performed fits on
                g_v2_fit[i][j] -> SetMarkerStyle( kFullCircle );
                g_v2_fit[i][j] -> SetMarkerColor( my_colors[index] );
                g_v2_fit[i][j] -> SetLineColor( my_colors[index] );
                g_v2_fit[i][j] -> SetLineWidth( 1 );
                g_v3_fit[i][j] -> SetMarkerStyle( kFullCircle );
                g_v3_fit[i][j] -> SetMarkerColor( my_colors[index] );
                g_v3_fit[i][j] -> SetLineColor( my_colors[index] );
                g_v3_fit[i][j] -> SetLineWidth( 1 );
                g_chi2ndf_fit[i][j] -> SetMarkerStyle( kFullCircle );
                g_chi2ndf_fit[i][j] -> SetMarkerColor( my_colors[index] );
                g_chi2ndf_fit[i][j] -> SetLineColor( my_colors[index] );
                g_chi2ndf_fit[i][j] -> SetLineWidth( 1 );
                g_signal_yield_ratio[i][j] -> SetMarkerStyle( kFullCircle );
                g_signal_yield_ratio[i][j] -> SetMarkerColor( my_colors[index] );
                g_signal_yield_ratio[i][j] -> SetLineColor( my_colors[index] );
                g_signal_yield_ratio[i][j] -> SetLineWidth( 1 );

                index++;
                g_v2_fit[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_v2_fit[i][j] -> GetYaxis() -> SetTitle( "v_{2} from Fit" );
                g_v3_fit[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_v3_fit[i][j] -> GetYaxis() -> SetTitle( "v_{3} from Fit" );
                g_chi2ndf_fit[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_chi2ndf_fit[i][j] -> GetYaxis() -> SetTitle( "#chi^{2}/ndf" );
                g_signal_yield_ratio[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                g_signal_yield_ratio[i][j] -> GetYaxis() -> SetTitle( "Y_{sub} / Y_{truth}" );
                

                multigraph_v2 -> Add( g_v2_fit[i][j], "PL" );
                multigraph_v3 -> Add( g_v3_fit[i][j], "PL" );
                multigraph_chi2ndf -> Add( g_chi2ndf_fit[i][j], "PL" );
                multgraph_ratio -> Add( g_signal_yield_ratio[i][j], "PL" );
            }


            std::vector< TMultiGraph* > multigraphs = { multigraph_v2, multigraph_v3, multigraph_chi2ndf, multgraph_ratio };
            std::vector<std::string> ytitles = { "v_{2,2}", "v_{3,3}", "#chi^{2}/ndf", "Signal Yield Ratio" };
            std::vector<std::string> xtitles = { "p_{T,2} (GeV)", "p_{T,2} (GeV)", "p_{T,2} (GeV)", "p_{T,2} (GeV)" };
            std::vector<std::string> file_names = {
                Form("%s/v2_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ),
                Form("%s/v3_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ),
                Form("%s/chi2ndf_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ),
                Form("%s/signal_yield_ratio_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) 
            };
            std::vector<std::string> tags = { SPHENIXTAG, DATATAG, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) };
            for ( size_t idx = 0; idx < multigraphs.size(); ++idx )
            {
                c1 -> cd();
                multigraphs[idx] -> SetTitle( Form("; %s; %s", xtitles[idx].c_str(), ytitles[idx].c_str() ) );
                multigraphs[idx] -> Draw("A");
                multigraphs[idx] -> GetXaxis() -> SetRangeUser( PT_BINS[0], PT_BINS[NPT_BINS] );
               
                double xx = 0.65, yy = 0.88, text_size = 0.04;
                for ( size_t i = 0; i < tags.size(); i++ )
                {
                    myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str(), text_size );
                }
                auto line = new TLine( PT_BINS[0], 1, PT_BINS[NPT_BINS], 1 );
                line -> SetLineColor( kBlack );
                line -> SetLineStyle( 2 );
                if ( idx == 3 ) line -> Draw("SAME");
                // build legend
                double leg_x1 = 0.6, leg_y1 = 0.35 , leg_x2 = 0.88, leg_y2 = 0.65;
                text_size = 0.035;
                auto legend = new TLegend( leg_x1, leg_y1, leg_x2, leg_y2 );
                legend -> SetBorderSize( 0 );
                legend -> SetFillStyle( 0 );
                legend -> SetTextSize( text_size );
                legend -> SetTextFont( 42 );
                legend -> SetNColumns(1);
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    if (PT_BINS[j] < PT1_START ) continue; // only plot for pt1 bins that we performed fits on
                    legend -> AddEntry( g_v2_fit[i][j], Form("%.1f < p_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] ), "PL" );   
                }
                legend -> Draw("SAME");
                c1 -> Print( file_names[idx].c_str() );
            }
            // do did sub his
            {
                bool first = true;
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    // if (PT_BINS[j] < 10 ) continue; // only plot for pt1 20
                    if (PT_BINS[j] < PT1_START ) continue; // only plot for pt1 bins that we performed fits on
                    c1 -> cd();
                    h1_did_sub[i][j] -> GetXaxis() -> SetTitle( "p_{T,2} (GeV)" );
                    h1_did_sub[i][j] -> GetYaxis() -> SetTitle( "Did Subtraction Occur?" );
                    h1_did_sub[i][j] -> GetYaxis() -> SetRangeUser( -0.1, 1.1 );
                    h1_did_sub[i][j] -> SetMarkerStyle( kFullCircle );
                    h1_did_sub[i][j] -> SetMarkerColor( my_colors[j] );
                    h1_did_sub[i][j] -> SetLineColor( my_colors[j] );
                    h1_did_sub[i][j] -> SetLineWidth( 1 );
                    // h1_did_sub[i][j] -> Draw("P");
                    if ( first )
                    {
                        h1_did_sub[i][j] -> Draw("P");
                        first = false;
                    }
                    else
                    {
                        h1_did_sub[i][j] -> Draw("P SAME");
                    }
                
                }
                double xx = 0.65, yy = 0.88, text_size = 0.04;
                std::vector<std::string> tags = { SPHENIXTAG, DATATAG, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) };
                for ( size_t idx = 0; idx < tags.size(); idx++ )
                {
                    myText( xx, yy - idx * (text_size*1.5), kBlack, tags[idx].c_str(), text_size );
                }
                xx = 0.45;
                text_size = 0.035;
                for ( int j = 0; j < NPT_BINS; ++j )
                {
                    if (PT_BINS[j] < PT1_START ) continue;
                    // if (PT_BINS[j] < 10 ) continue; // only plot for pt1 20
                    myText( xx, yy - j * (text_size*1.5), my_colors[j], Form("%.1f < p_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] ), text_size );
                }
                //  myText( xx, yy - NPT_BINS * (text_size*1.5), kBlack, "Did Subtraction Occur?", text_size );
                c1 -> Print( Form("%s/didsub_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
            }


    
            // // two d 
            {
                gStyle -> SetPalette( 1 );
                c1 -> cd();
                gPad -> SetLogz(0);
                gPad -> SetRightMargin( 0.15 );
                h2_nleads[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_nleads[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_nleads[i] -> GetZaxis() -> SetTitle( "N_{leads}" );
                h2_nleads[i] -> Draw("COLZ");
                // c1 -> Print( Form("%s/nleads_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                h2_npairs[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );  
                h2_npairs[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_npairs[i] -> GetZaxis() -> SetTitle( "N_{pairs}" );
                h2_npairs[i] -> Draw("COLZ");
                // diagonalize( h2_chi2_fit[i] );
                // c1 -> Print( Form("%s/npairs_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                
                h2_v2_fit[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_v2_fit[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_v2_fit[i] -> GetZaxis() -> SetTitle( "v_{2,2}" ) ;
                h2_v2_fit[i] -> Draw("COLZ");
                // diagonalize( h2_chi2_fit[i] );

                c1 -> Print( Form("%s/v2_fit_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                h2_v3_fit[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_v3_fit[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_v3_fit[i] -> GetZaxis() -> SetTitle( "v_{3,2}" ) ;
                h2_v3_fit[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/v3_fit_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                gPad -> SetLogz(0);
                h2_chi2ndf_fit[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_chi2ndf_fit[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_chi2ndf_fit[i] -> GetZaxis() -> SetTitle( "#chi^{2}/ndf" ) ;
                h2_chi2ndf_fit[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/chi2ndf_fit_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );  

             
                c1 -> cd();
                gPad -> SetRightMargin( 0.15 );
                gPad -> SetLogz(0);
                h2_sig_int_subbed[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_sig_int_subbed[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_sig_int_subbed[i] -> GetZaxis() -> SetTitle( "Signal" ) ;
                h2_sig_int_subbed[i] -> Draw("COLZ");
                myText( 0.15, 0.88, kBlack, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ), 0.04 );

                c1 -> Print( Form("%s/signal_subbed_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                c1 -> cd();
                
                gPad -> SetLogz(0);
                h2_did_sub[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_did_sub[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_did_sub[i] -> GetZaxis() -> SetTitle( "Did Subtraction Occur?" ) ;
                h2_did_sub[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/did_sub_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );

                c1 -> cd();
                // set color palette to jet
           
                // subtract 1 from each bin to get ratio of subbed to matched
                for ( int x = 1; x <= h2_sig_int_ratio[i] -> GetNbinsX(); ++x )
                {                    
                    for ( int y = 1; y <= h2_sig_int_ratio[i] -> GetNbinsY(); ++y )
                    {                        
                        double content = h2_sig_int_ratio[i] -> GetBinContent(x,y);
                        // h2_sig_int_ratio[i] -> SetBinContent( x, y, content - 1 ); // ratio of subbed to matched, so subtract 1 to get deviation from matched
                    }
                }
                h2_sig_int_ratio[i] -> GetXaxis() -> SetTitle( "p_{T,1} (GeV)" );
                h2_sig_int_ratio[i] -> GetYaxis() -> SetTitle( "p_{T,2} (GeV)" );
                h2_sig_int_ratio[i] -> GetZaxis() -> SetTitle( "Signal Ratio (Subbed / Matched)" ) ;
                h2_sig_int_ratio[i] -> Draw("COLZ");
                c1 -> Print( Form("%s/signal_ratio_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );

                
            }

             // draw ration
            {
                    auto c3 = new TCanvas("c3", "c3", 1200, 800 );
                    gPad -> SetRightMargin( 0.15 );
                    h1_ratio[i] -> GetXaxis() -> SetTitle( "Y_{sub} / Y_{matched}" );
                    h1_ratio[i] -> GetYaxis() -> SetTitle( "Counts" );
                    h1_ratio[i] -> GetYaxis() -> SetRangeUser( 0, h1_ratio[i] -> GetMaximum() * 1.2 );
                    h1_ratio[i] -> Draw();
                    double xx = 0.65, yy = 0.88, text_size = 0.04;
                    std::vector<std::string> tags = { SPHENIXTAG, DATATAG, Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) };
                    for ( size_t idx = 0; idx < tags.size(); idx++ )
                    {
                        myText( xx, yy - idx * (text_size*1.5), kBlack, tags[idx].c_str(), text_size );
                    }
                    c3 -> Print( Form("%s/signal_yield_ratio_distribution_cent_%d-%d.png", summarydir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
                    delete c3;
            }

        }
        

    }

    
    std::cout << "Finished fits. Now writing output file: " << outfile << std::endl;
    
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        h2_nleads[i] -> Write();
        h2_npairs[i] -> Write();
        h2_norm_fit[i] -> Write();
        h2_v2_fit[i] -> Write();
        h2_v3_fit[i] -> Write();
        h2_chi2_fit[i] -> Write();
        h2_ndf_fit[i] -> Write();
        h2_chi2ndf_fit[i] -> Write();
        h2_failed_fit[i] -> Write();
        h2_yieldtolow[i] -> Write();
        h2_did_sub[i] -> Write();
        h2_yield_mid[i] -> Write();
        h2_sig_int_matched[i] -> Write();
        h2_sig_int_subbed[i] -> Write();
        h2_sig_int_raw[i] -> Write();
        h2_sig_int_ratio[i] -> Write();
    }


    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        for ( int j = 0; j < NPT_BINS; ++j )
        {
            h1_cent[i][j] -> Write( Form("h1_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            h1_sumeT[i][j] -> Write( Form("h1_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            h2_cent_sumeT[i][j] -> Write( Form("h2_cent_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
            for (int l = 0; l < NPT_BINS; ++l )
            {
                if ( l > j ) continue; // only do for pt2 bins <= pt1 bin
                for (int k = 0; k < 1; ++k )
                {
                    h1_dphi[i][j][l][k] -> Write( Form("h1_dphi_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                    h1_dphi_deta[i][j][l][k] -> Write( Form("h1_dphi_deta_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                    h1_dphi_excl[i][j][l][k] -> Write( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                }
            }
            for (int k = 0; k < 1; ++k )
            {
                h1_pt1[i][j][k] -> Write( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                h1_pt2[i][j][k] -> Write( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                h1_pt[i][j][k] -> Write( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
            }
        }
    }
    std::cout << "Finished writing histograms to file." << std::endl;
    fout -> Close();
    
    
    std::cout << "Successfully loaded histograms from file: " << infile << std::endl;
    fin -> Close();
    return 0;
}
int comp( const std::string & _simfile, const std::string & _datfile )
{
    std::cout << "Comparing sim file: " << _simfile << " to dat file: " << _datfile << std::endl;
    auto basename = cppBash::basename( _datfile , true );
    std::string datfile = Form("%s/%s/plots.root", CLOSURE_DIR.c_str(), basename.c_str() );
    basename = cppBash::basename( _simfile , true );
    std::string simfile = Form("%s/%s/plots.root", CLOSURE_DIR.c_str(), basename.c_str() );
    std::cout << "Loading dat histograms from file: " << datfile << std::endl;
    
    
    double NLEADS[NCENT_BINS][NPT_BINS][2]; // dat, sim
    double NPAIRS[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double NORM_FIT[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double NORM_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double V2_FIT[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double V3_FIT[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double V2_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double V3_FIT_ERR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double CHI2_FIT[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double NDF_FIT[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double CHI2_NDF_FIT[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    bool DID_SUB[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_MATCHED[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_MATCHED_ERR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_SUBBED[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_SUBBED_ERR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_RATIO[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_RATIO_ERR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_RAW[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    double SIG_INT_RAW_ERR[NCENT_BINS][NPT_BINS][NPT_BINS][2]; // dat, sim
    {
        memset( NLEADS, 0, sizeof(NLEADS) );
        memset( NPAIRS, 0, sizeof(NPAIRS) );
        memset( NORM_FIT, 0, sizeof(NORM_FIT) );
        memset( NORM_FIT_ERR, 0, sizeof(NORM_FIT_ERR) );
        memset( V2_FIT, 0, sizeof(V2_FIT) );
        memset( V3_FIT, 0, sizeof(V3_FIT) );
        memset( V2_FIT_ERR, 0, sizeof(V2_FIT_ERR) );
        memset( V3_FIT_ERR, 0, sizeof(V3_FIT_ERR) );
        memset( DID_SUB, 0, sizeof(DID_SUB) );
        memset( CHI2_FIT, 0, sizeof(CHI2_FIT) );
        memset( NDF_FIT, 0, sizeof(NDF_FIT) );
        memset( CHI2_NDF_FIT, 0, sizeof(CHI2_NDF_FIT) );
        memset( SIG_INT_MATCHED, 0, sizeof(SIG_INT_MATCHED) );
        memset( SIG_INT_MATCHED_ERR, 0, sizeof(SIG_INT_MATCHED_ERR) );
        memset( SIG_INT_SUBBED, 0, sizeof(SIG_INT_SUBBED) );
        memset( SIG_INT_SUBBED_ERR, 0, sizeof(SIG_INT_SUBBED_ERR) );
        memset( SIG_INT_RATIO, 0, sizeof(SIG_INT_RATIO) );
        memset( SIG_INT_RATIO_ERR, 0, sizeof(SIG_INT_RATIO_ERR) );
        memset( SIG_INT_RAW, 0, sizeof(SIG_INT_RAW) );
        memset( SIG_INT_RAW_ERR, 0, sizeof(SIG_INT_RAW_ERR) );
    }
    const int SIM_IDX = 1;
    const int DAT_IDX = 0;

    std::vector< std::string > dphi_suffixes = {"all", "matched", "unmatched"};
 
    TH2D * h2_cent_sumeT[ NCENT_BINS ][ NPT_BINS ][ 2 ]; // dat, sim
    TH1D * h1_cent[ NCENT_BINS ][ NPT_BINS ][2]; // dat, sim
    TH1D * h1_sumeT[ NCENT_BINS ][ NPT_BINS ][2]; // dat, sim
    TH1D * h1_dphi[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ][ 2 ]; 
    TH1D * h1_dphi_deta[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ][ 2 ];  
    TH1D * h1_dphi_excl[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ][ 2 ]; ; 
    TH1D * h1_dphi_subbed[ NCENT_BINS ][ NPT_BINS ][ NPT_BINS ][ 3 ][ 2 ]; ;
    TH1D * h1_pt1[ NCENT_BINS  ][ NPT_BINS + 1][ 3 ][ 2 ]; 
    TH1D * h1_pt2[ NCENT_BINS ][ NPT_BINS + 1][ 3 ][ 2 ]; 
    TH1D * h1_pt[ NCENT_BINS ][ NPT_BINS + 1  ][ 3 ][ 2 ]; 
    std::cout << "Loading histograms for inputfiles (data and sim)..." << std::endl;
    {
        std::cout << "Loading histograms for data from file: " << datfile << std::endl;
        auto fin = TFile::Open( datfile.c_str(), "READ" );
        if ( !fin || fin -> IsZombie() ) {
            std::cerr << "Error: could not open data file " << datfile << std::endl;
            return 1;    
        }
        int m = DAT_IDX; // dat
        int k = 0; // only have "all" dphi histograms for data, so only loop over that index
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            auto h2_nleads = (TH2D*) fin -> Get( Form("h2_nleads_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_nleads_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_npairs = (TH2D*) fin -> Get( Form("h2_npairs_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) )  -> Clone( Form("h2_npairs_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_norm_fit = (TH2D*) fin -> Get( Form("h2_norm_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_norm_fit_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_v2_fit = (TH2D*) fin -> Get( Form("h2_v2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_v2_fit_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_v3_fit = (TH2D*) fin -> Get( Form("h2_v3_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_v3_fit_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_chi2_fit = (TH2D*) fin -> Get( Form("h2_chi2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_chi2_fit_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_ndf_fit = (TH2D*) fin -> Get( Form("h2_ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_ndf_fit_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_chi2ndf_fit = (TH2D*) fin -> Get( Form("h2_chi2ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_chi2ndf_fit_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_did_sub = (TH2D*) fin -> Get( Form("h2_did_sub_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_did_sub_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_matched = (TH2D*) fin -> Get( Form("h2_sig_int_matched_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_sig_int_matched_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_subbed = (TH2D*) fin -> Get( Form("h2_sig_int_subbed_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_sig_int_subbed_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_raw = (TH2D*) fin -> Get( Form("h2_sig_int_raw_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_sig_int_raw_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_ratio = (TH2D*) fin -> Get( Form("h2_sig_int_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) -> Clone( Form("h2_sig_int_ratio_cent_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            
            if ( !h2_nleads || !h2_npairs 
                || !h2_norm_fit || !h2_v2_fit || !h2_v3_fit 
                || !h2_chi2_fit || !h2_ndf_fit || !h2_chi2ndf_fit 
                || !h2_did_sub 
                || !h2_sig_int_matched || !h2_sig_int_subbed
                || !h2_sig_int_raw || !h2_sig_int_ratio 
            )
            {
                std::cerr << "Error: missing histograms for centrality bin " << i << " in data file." << std::endl;
                return 1;
            }
            for ( int j = 0; j < NPT_BINS; ++j ) {
                if ( PT_BINS[j] < PT1_START ) continue; 
                h1_cent[i][j][m] = ( TH1D* ) fin -> Get( Form("h1_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
                h1_sumeT[i][j][m] = ( TH1D* ) fin -> Get( Form("h1_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
                h2_cent_sumeT[i][j][m] = ( TH2D* ) fin -> Get( Form("h2_cent_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );            
                h1_cent[i][j][m] -> SetName(Form("h1_cent_c%d-pt%d-data", i, j) );
                h1_sumeT[i][j][m] -> SetName(Form("h1_sumeT_c%d-pt%d-data", i, j) );
                h2_cent_sumeT[i][j][m]-> SetName( Form("h2_cent_sumeT_c%d-pt%d-data", i, j) );
                h1_cent[i][j][m] -> SetDirectory(0);
                h1_sumeT[i][j][m] -> SetDirectory(0);
                h2_cent_sumeT[i][j][m] -> SetDirectory(0);
                h1_pt1[i][j][k][m] = ( TH1D* ) fin -> Get( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                h1_pt2[i][j][k][m] = ( TH1D* ) fin -> Get( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                h1_pt[i][j][k][m] = ( TH1D* ) fin -> Get( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                h1_pt1[i][j][k][m] -> SetName(Form("h1_pt1_c%d-pt%d-data", i, j) );
                h1_pt2[i][j][k][m] -> SetName(Form("h1_pt2_c%d-pt%d-data", i, j) );
                h1_pt[i][j][k][m] -> SetName(Form("h1_pt_c%d-pt%d-data", i, j) );
                h1_pt1[i][j][k][m] -> SetDirectory(0);
                h1_pt2[i][j][k][m] -> SetDirectory(0);
                h1_pt[i][j][k][m] -> SetDirectory(0);
                for ( int l = 0; l <= j; ++l ) {
                    if ( PT_BINS[l] < PT2_START ) continue; 

                    NLEADS[i][j][m] = h2_nleads -> GetBinContent( j+1, 1 );
                    NPAIRS[i][j][l][m] = h2_npairs -> GetBinContent( j+1, l+1 );

                    NORM_FIT[i][j][l][m] = h2_norm_fit -> GetBinContent( j+1, l+1 );
                    NORM_FIT_ERR[i][j][l][m] = h2_norm_fit -> GetBinError( j+1, l+1 );

                    V2_FIT[i][j][l][m] = h2_v2_fit -> GetBinContent( j+1, l+1 );
                    V2_FIT_ERR[i][j][l][m] = h2_v2_fit -> GetBinError( j+1, l+1 );

                    V3_FIT[i][j][l][m] = h2_v3_fit -> GetBinContent( j+1, l+1 );
                    V3_FIT_ERR[i][j][l][m] = h2_v3_fit -> GetBinError( j+1, l+1 );

                    CHI2_FIT[i][j][l][m] = h2_chi2_fit -> GetBinContent( j+1, l+1 );
                    NDF_FIT[i][j][l][m] = h2_ndf_fit -> GetBinContent( j+1, l+1 );
                    CHI2_NDF_FIT[i][j][l][m] = h2_chi2ndf_fit -> GetBinContent( j+1, l+1 );
                    
                    DID_SUB[i][j][l][m] = h2_did_sub -> GetBinContent( j+1, l+1 );

                    SIG_INT_MATCHED[i][j][l][m] = h2_sig_int_matched -> GetBinContent( j+1, l+1 );
                    SIG_INT_MATCHED_ERR[i][j][l][m] = h2_sig_int_matched -> GetBinError( j+1, l+1 );
                    SIG_INT_RATIO[i][j][l][m] = h2_sig_int_ratio -> GetBinContent( j+1, l+1 );
                    SIG_INT_RATIO_ERR[i][j][l][m] = h2_sig_int_ratio -> GetBinError( j+1, l+1 );
                
                    SIG_INT_SUBBED[i][j][l][m] = h2_sig_int_subbed -> GetBinContent( j+1, l+1 );
                    SIG_INT_SUBBED_ERR[i][j][l][m] = h2_sig_int_subbed -> GetBinError( j+1, l+1 );
                    SIG_INT_RAW[i][j][l][m] = h2_sig_int_raw -> GetBinContent( j+1, l+1 );
                    SIG_INT_RAW_ERR[i][j][l][m] = h2_sig_int_raw -> GetBinError( j+1, l+1 );

                    h1_dphi[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                    h1_dphi_deta[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_deta_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                    h1_dphi_excl[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                    h1_dphi_subbed[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    h1_dphi[i][j][l][k][m] -> SetName(Form("h1_dphi_c%d-pt%d-pt%d-data", i, j, l) );
                    h1_dphi_deta[i][j][l][k][m] -> SetName(Form("h1_dphi_deta_c%d-pt%d-pt%d-data", i, j, l) );
                    h1_dphi_excl[i][j][l][k][m] -> SetName(Form("h1_dphi_excl_c%d-pt%d-pt%d-data", i, j, l) );
                    h1_dphi_subbed[i][j][l][k][m] -> SetName(Form("h1_dphi_subbed_c%d-pt%d-pt%d-data", i, j, l) );
                    h1_dphi[i][j][l][k][m] -> SetDirectory(0);
                    h1_dphi_deta[i][j][l][k][m] -> SetDirectory(0);
                    h1_dphi_excl[i][j][l][k][m] -> SetDirectory(0);
                    h1_dphi_subbed[i][j][l][k][m] -> SetDirectory(0);
                }
            }
        }
        std::cout << "Finished loading histograms for data." << std::endl;
        fin -> Close();        
    }
    {
        std::cout << "Loading histograms for simulation from file: " << simfile << std::endl;
        auto fin = TFile::Open( simfile.c_str(), "READ" );
        if ( !fin || fin -> IsZombie() ) {
            std::cerr << "Error: could not open simulation file " << simfile << std::endl;
            return 1;    
        }
        int m = SIM_IDX; // dat
        // int k = 0; // only have "all" dphi histograms for data, so only loop over that index
        for ( int i = 0; i < NCENT_BINS; ++i )
        {
            auto h2_nleads = (TH2D*) fin -> Get( Form("h2_nleads_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) );
            auto h2_npairs = (TH2D*) fin -> Get( Form("h2_npairs_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_norm_fit = (TH2D*) fin -> Get( Form("h2_norm_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_v2_fit = (TH2D*) fin -> Get( Form("h2_v2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_v3_fit = (TH2D*) fin -> Get( Form("h2_v3_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_chi2_fit = (TH2D*) fin -> Get( Form("h2_chi2_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_ndf_fit = (TH2D*) fin -> Get( Form("h2_ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_chi2ndf_fit = (TH2D*) fin -> Get( Form("h2_chi2ndf_fit_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_did_sub = (TH2D*) fin -> Get( Form("h2_did_sub_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_matched = (TH2D*) fin -> Get( Form("h2_sig_int_matched_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_subbed = (TH2D*) fin -> Get( Form("h2_sig_int_subbed_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_raw = (TH2D*) fin -> Get( Form("h2_sig_int_raw_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            auto h2_sig_int_ratio = (TH2D*) fin -> Get( Form("h2_sig_int_ratio_cent_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1]) ) ;
            if ( !h2_nleads || !h2_npairs 
                || !h2_norm_fit || !h2_v2_fit || !h2_v3_fit 
                || !h2_chi2_fit || !h2_ndf_fit || !h2_chi2ndf_fit 
                || !h2_did_sub 
                || !h2_sig_int_matched || !h2_sig_int_subbed || !h2_sig_int_raw || !h2_sig_int_ratio )
            {
                std::cerr << "Error: missing histograms for centrality bin " << i << " in data file." << std::endl;
                return 1;
            }
            for ( int j = 0; j < NPT_BINS; ++j ) {
                if ( PT_BINS[j] < PT1_START ) continue; 
                h1_cent[i][j][m] = ( TH1D* ) fin -> Get( Form("h1_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
                h1_sumeT[i][j][m] = ( TH1D* ) fin -> Get( Form("h1_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );
                h2_cent_sumeT[i][j][m] = ( TH2D* ) fin -> Get( Form("h2_cent_sumeT_cent_%d-%d_pt%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1]) );            
                h1_cent[i][j][m] -> SetName(Form("h1_cent_c%d-pt%d-sim", i, j) );
                // h1_sumeT[i][j][m] -> SetName(Form("h1_sumeT_c%d-pt%d-sim", i, j) );
                // h2_cent_sumeT[i][j] ->  SetName( Form("h2_cent_sumeT_c%d-pt%d-sim", i, j) );
                h1_cent[i][j][m] -> SetDirectory(0);
                h1_sumeT[i][j][m] -> SetDirectory(0);
                h2_cent_sumeT[i][j][m] -> SetDirectory(0);
                for ( int k = 0; k < 3; ++k ) {
                    h1_pt1[i][j][k][m] = ( TH1D* ) fin -> Get( Form("h1_pt1_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                    h1_pt2[i][j][k][m] = ( TH1D* ) fin -> Get( Form("h1_pt2_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                    h1_pt[i][j][k][m] = ( TH1D* ) fin -> Get( Form("h1_pt_cent_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], dphi_suffixes[k].c_str()) );
                    h1_pt1[i][j][k][m] -> SetName(Form("h1_pt1_c%d-pt%d-sim", i, j) );
                    h1_pt2[i][j][k][m] -> SetName(Form("h1_pt2_c%d-pt%d-sim", i, j) );
                    h1_pt[i][j][k][m] -> SetName(Form("h1_pt_c%d-pt%d-sim", i, j) );
                    h1_pt1[i][j][k][m] -> SetDirectory(0);
                    h1_pt2[i][j][k][m] -> SetDirectory(0);
                    h1_pt[i][j][k][m] -> SetDirectory(0);
                }
                for ( int l = 0; l <= j; ++l ) {
                    if ( PT_BINS[l] < PT2_START ) continue; 

                    NLEADS[i][j][m] = h2_nleads -> GetBinContent( j+1, 1 );
                    NPAIRS[i][j][l][m] = h2_npairs -> GetBinContent( j+1, l+1 );

                    NORM_FIT[i][j][l][m] = h2_norm_fit -> GetBinContent( j+1, l+1 );
                    NORM_FIT_ERR[i][j][l][m] = h2_norm_fit -> GetBinError( j+1, l+1 );

                    V2_FIT[i][j][l][m] = h2_v2_fit -> GetBinContent( j+1, l+1 );
                    V2_FIT_ERR[i][j][l][m] = h2_v2_fit -> GetBinError( j+1, l+1 );

                    V3_FIT[i][j][l][m] = h2_v3_fit -> GetBinContent( j+1, l+1 );
                    V3_FIT_ERR[i][j][l][m] = h2_v3_fit -> GetBinError( j+1, l+1 );

                    CHI2_FIT[i][j][l][m] = h2_chi2_fit -> GetBinContent( j+1, l+1 );
                    NDF_FIT[i][j][l][m] = h2_ndf_fit -> GetBinContent( j+1, l+1 );
                    CHI2_NDF_FIT[i][j][l][m] = h2_chi2ndf_fit -> GetBinContent( j+1, l+1 );
                    
                    DID_SUB[i][j][l][m] = h2_did_sub -> GetBinContent( j+1, l+1 );

                    SIG_INT_MATCHED[i][j][l][m] = h2_sig_int_matched -> GetBinContent( j+1, l+1 );
                    SIG_INT_MATCHED_ERR[i][j][l][m] = h2_sig_int_matched -> GetBinError( j+1, l+1 );
                    SIG_INT_RATIO[i][j][l][m] = h2_sig_int_ratio -> GetBinContent( j+1, l+1 );
                    SIG_INT_RATIO_ERR[i][j][l][m] = h2_sig_int_ratio -> GetBinError( j+1, l+1 );
                
                    SIG_INT_SUBBED[i][j][l][m] = h2_sig_int_subbed -> GetBinContent( j+1, l+1 );
                    SIG_INT_SUBBED_ERR[i][j][l][m] = h2_sig_int_subbed -> GetBinError( j+1, l+1 );
                    SIG_INT_RAW[i][j][l][m] = h2_sig_int_raw -> GetBinContent( j+1, l+1 );
                    SIG_INT_RAW_ERR[i][j][l][m] = h2_sig_int_raw -> GetBinError( j+1, l+1 );

                    for ( int k = 0; k < 3; ++k ) {
                        h1_dphi[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                        h1_dphi_deta[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_deta_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                        h1_dphi_excl[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_%s", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1], dphi_suffixes[k].c_str()) );
                        h1_dphi_subbed[i][j][l][k][m] = ( TH1D* ) fin -> Get( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_subbed", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                        h1_dphi[i][j][l][k][m] -> SetName(Form("h1_dphi_c%d-pt%d-pt%d-sim", i, j, l) );
                        h1_dphi_deta[i][j][l][k][m] -> SetName(Form("h1_dphi_deta_c%d-pt%d-pt%d-sim", i, j, l) );
                        h1_dphi_excl[i][j][l][k][m] -> SetName(Form("h1_dphi_excl_c%d-pt%d-pt%d-sim", i, j, l) );
                        h1_dphi_subbed[i][j][l][k][m] -> SetName(Form("h1_dphi_subbed_c%d-pt%d-pt%d-sim", i, j, l) );
                        h1_dphi[i][j][l][k][m] -> SetDirectory(0);
                        h1_dphi_deta[i][j][l][k][m] -> SetDirectory(0);
                        h1_dphi_excl[i][j][l][k][m] -> SetDirectory(0);
                        h1_dphi_subbed[i][j][l][k][m] -> SetDirectory(0);
                    }
                }
            }
        }
        std::cout << "Finished loading histograms for data." << std::endl;
        fin -> Close();        
    }
    std::cout << "Finished loading histograms for input files." << std::endl;


    std::string compdir = Form("%s/comparison", CLOSURE_DIR.c_str() );
    gSystem -> Exec( Form("mkdir -p %s", compdir.c_str()) );
    std::cout << "Performing comparisons tests..." << std::endl;
    
    SetsPhenixStyle();
    TCanvas * c = new TCanvas( "c", "c", 1200, 1200 );
    gPad -> SetRightMargin( 0.05 );
    gPad -> SetLeftMargin( 0.12 );
    c -> cd();
    TPad * pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
    TPad * pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.3);
    {
                c -> cd();
                gPad -> SetRightMargin( 0.0 );
                gPad -> SetLeftMargin( 0.0 );
                gPad -> SetBottomMargin( 0.0 );
                gPad -> SetTopMargin( 0.0 );
                pad1 -> Draw();
                pad2 -> Draw();
                pad1 -> cd();
                gPad -> SetBottomMargin( 0.0 );
                gPad -> SetRightMargin( 0.05 );
                gPad -> SetLeftMargin( 0.12 );
                gPad -> SetTopMargin( 0.05 );
                pad2 -> cd();
                gPad -> SetTopMargin( 0.0 );
                gPad -> SetRightMargin( 0.05 );
                gPad -> SetLeftMargin( 0.12 );
                gPad -> SetBottomMargin( 0.3 );     
                pad1 -> cd();
    }

    const int colors[] = { kBlack, kRed+2, kAzure - 2, kMagenta, kCyan+1 , kGreen+2, kOrange+7, kViolet+2 };
    const int markers[] = { 20, 21, 22, 23, 24, 25 };
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        std::string centdir = Form("%s/cent_%d-%d", compdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        std::string CENTTAG = Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        gSystem -> Exec( Form("rm -rf %s", centdir.c_str()) );
        gSystem -> Exec( Form("mkdir -p %s", centdir.c_str()) );
        for ( int j = 0; j < NPT_BINS; ++j ) {
            if ( PT_BINS[j] < PT1_START ) continue;
            for (int l = 0; l <= j; ++l ) {
                if ( PT_BINS[l] < PT2_START ) continue;

                std::string PT1TAG = Form("%.1f #leq #it{p}_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] );
                std::string PT2TAG = Form("%.1f #leq #it{p}_{T,2} < %.1f GeV", PT_BINS[l], PT_BINS[l+1] );
                std::string INCLUSIVE_LAB = "Inclusive, |#Delta#eta| > 0.8 (Scaled)";

                auto h1_dphi_deta_data = (TH1D*) h1_dphi_deta[i][j][l][DAT_IDX][0] -> Clone( Form("h1_dphi_deta_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto h1_dphi_excl_data = (TH1D*) h1_dphi_excl[i][j][l][DAT_IDX][0] -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto h1_dphi_subbed_data = (TH1D*) h1_dphi_subbed[i][j][l][DAT_IDX][0] -> Clone( Form("h1_dphi_subbed_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_data", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto h1_dphi_excl_sim = (TH1D*) h1_dphi_excl[i][j][l][0][SIM_IDX] -> Clone( Form("h1_dphi_excl_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                auto h1_dphi_subbed_sim = (TH1D*) h1_dphi_subbed[i][j][l][0][SIM_IDX] -> Clone( Form("h1_dphi_subbed_cent_%d-%d_pt1_%d-%d_pt2_%d-%d_sim", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                
                // make first plot
                {

                    std::vector< TH1D * > hists = { 
                        h1_dphi_excl_data, 
                        h1_dphi_subbed_data,
                        h1_dphi_excl_sim,
                        h1_dphi_subbed_sim
                    };
                    std::vector<std::string> hist_labs = {
                        "Au+Au Data",
                        "(Open) Subtracted #Delta#varphi",
                        "Simulation",
                        "(Open) Subtracted #Delta#varphi"
                    };
                    std::vector<int> hist_colors = {
                        kBlack,
                        kBlack,
                        kAzure-2,
                        kAzure-2
                    };
                    std::vector<int> hist_markers = {
                        kFullCircle,
                        kOpenCircle,
                        kFullSquare,
                        kOpenSquare
                    };
                    std::vector<std::string> draw_opts = {
                        "HIST",
                        "SAME E1",
                        "HIST SAME",
                        "SAME"
                    };
                
                    pad1 -> cd();
                    double max_y = 0;
                    for ( auto h : hists )
                    {
                        double local_max = h -> GetMaximum();
                        if ( local_max > max_y ) max_y = local_max;
                    }
                    max_y *= 1.5;
                    for ( size_t idx = 0; idx < hists.size(); ++idx )
                    {
                        auto h = hists[idx];
                        h -> SetLineColor( hist_colors[idx] );
                        h -> SetMarkerColor( hist_colors[idx] );
                        h -> SetMarkerStyle( hist_markers[idx] );
                        h -> SetMarkerSize( 1.0 );
                        h -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                        h -> GetYaxis() -> SetTitle( "Counts" );
                        h -> GetYaxis() -> SetRangeUser( 0, max_y );
                        h -> Draw( draw_opts[idx].c_str() );
                    }

                    std::vector<std::string > tags = { 
                        SPHENIXTAG,
                        "Au+Au#kern[0.1]{#sqrt{#it{s}_{_{NN}}}} = 200 GeV",
                        CENTTAG, 
                        PT1TAG, PT2TAG };
                    double xx = 0.15, yy = 0.88, text_size = 0.03;
                    for ( size_t i = 0; i < tags.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
                    }
                    
                    xx = 0.4;
                    text_size = 0.03;
                    for ( size_t i = 0; i < hist_labs.size(); i++ ) 
                    {
                        myText( xx, yy - i * (text_size*1.5), hist_colors[i], hist_labs[i].c_str() , text_size );
                    }

                    if (  DID_SUB[i][j][l][DAT_IDX] == 0 )
                    {
                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, "No Data Sub", text_size );
                    }
                    else
                    {
                        auto f_bg = new TF1( Form("f_bg_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg -> SetParameters( NORM_FIT[i][j][l][DAT_IDX], V2_FIT[i][j][l][DAT_IDX], V3_FIT[i][j][l][DAT_IDX] );
                        f_bg -> SetLineColor( kRed );
                        f_bg -> SetLineStyle( 1 );
                        f_bg -> Draw("SAME");
                        auto f_bg_extrap = new TF1( Form("f_bg_extrap_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITB, TMath::Pi(), 3 );
                        f_bg_extrap -> SetParameters( NORM_FIT[i][j][l][DAT_IDX], V2_FIT[i][j][l][DAT_IDX], V3_FIT[i][j][l][DAT_IDX] );
                        f_bg_extrap -> SetLineColor( kRed );
                        f_bg_extrap -> SetLineStyle( 2 );
                        f_bg_extrap -> Draw("SAME");
                        myText( xx, yy - hist_labs.size() * (text_size*1.5), kRed, Form("v_{2,2} = %.3f, v_{2,3} = %.3f, #chi^{2}/NDF = %.2f", V2_FIT[i][j][l][DAT_IDX], V3_FIT[i][j][l][DAT_IDX], CHI2_FIT[i][j][l][DAT_IDX]/NDF_FIT[i][j][l][DAT_IDX] ), text_size );
                    }
                    if ( DID_SUB[i][j][l][SIM_IDX] == 0 )
                    {
                        myText( xx, yy - (hist_labs.size()+1) * (text_size*1.5), kBlue, "No Sim Sub", text_size );
                    }
                    else                    
                    {
                        auto f_bg_sim = new TF1( Form("f_bg_sim_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITA, FITB, 3 );
                        f_bg_sim -> SetParameters( NORM_FIT[i][j][l][SIM_IDX], V2_FIT[i][j][l][SIM_IDX], V3_FIT[i][j][l][SIM_IDX] );
                        f_bg_sim -> SetLineColor( kBlue );
                        f_bg_sim -> SetLineStyle( 1 );
                        f_bg_sim -> Draw("SAME");
                        auto f_bg_sim_extrap = new TF1( Form("f_bg_sim_extrap_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]), flowFunction, FITB, TMath::Pi(), 3 );
                        f_bg_sim_extrap -> SetParameters( NORM_FIT[i][j][l][SIM_IDX], V2_FIT[i][j][l][SIM_IDX], V3_FIT[i][j][l][SIM_IDX] );
                        f_bg_sim_extrap -> SetLineColor( kBlue );
                        f_bg_sim_extrap -> SetLineStyle( 2 );
                        f_bg_sim_extrap -> Draw("SAME");
                        myText( xx, yy - (hist_labs.size()+1) * (text_size*1.5), kRed, Form("v_{2,2} = %.3f, Sim v_{2,3} = %.3f, Sim #chi^{2}/NDF = %.2f", V2_FIT[i][j][l][SIM_IDX], V3_FIT[i][j][l][SIM_IDX], CHI2_FIT[i][j][l][SIM_IDX]/NDF_FIT[i][j][l][SIM_IDX] ), text_size );
                    }
                    auto h1_rat = (TH1D*) h1_dphi_subbed_data -> Clone( Form("h1_ratio_cent_%d-%d_pt1_%d-%d_pt2_%d-%d", (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                    h1_rat -> Divide( h1_dphi_subbed_sim );
                    pad2 -> cd();
                    h1_rat -> GetYaxis() -> SetTitle( "Data / Sim" );
                    h1_rat -> GetYaxis() -> SetRangeUser( 0, 2 );
                    h1_rat -> GetYaxis() -> SetTitleOffset( 0.5 );
                    h1_rat -> GetYaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetYaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> GetXaxis() -> SetTitle( "#Delta#varphi" );
                    h1_rat -> GetXaxis() -> SetTitleSize( 0.1 );
                    h1_rat -> GetXaxis() -> SetTitleOffset( 1.0 );
                    h1_rat -> GetXaxis() -> SetLabelSize( 0.08 );
                    h1_rat -> SetMarkerStyle( 21 );
                    h1_rat -> SetMarkerSize( 1.0 );
                    h1_rat -> Draw();
                    auto line = new TLine( 0, 1, TMath::Pi(), 1 );
                    line -> SetLineColor( kBlack );
                    line -> SetLineStyle( 2 );
                    line -> Draw("SAME");

                    c -> Print( Form("%s/closure_cent_%d-%d_pt1_%d-%d_pt2_%d-%d.png", centdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1], (int)PT_BINS[j], (int)PT_BINS[j+1], (int)PT_BINS[l], (int)PT_BINS[l+1]) );
                }
      
            } // pt2 bin
        } // pt1 bin
    } // cent bin
 
    for ( int i = 0; i < NCENT_BINS; ++i )
    {
        std::string centdir = Form("%s/cent_%d-%d", compdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        std::string CENTTAG = Form("%d-%d%%", (int)CENT_BINS[i], (int)CENT_BINS[i+1] );
        // compare v22 and v23 values across all pt1, pt2 bins for data vs sim
        TGraphErrors * g_v22[NPT_BINS][2];
        TGraphErrors * g_v33[NPT_BINS][2];

        auto c1 = new TCanvas( "c1", "c1", 1200, 800 );
        gPad -> SetRightMargin( 0.05 );
        auto leg = new TLegend( 0.35, 0.65, 0.85, 0.95 );
        leg -> SetBorderSize( 0 );
        leg -> SetFillStyle( 0 );
        leg -> SetTextSize( 0.03 );
        leg -> SetNColumns( 1 );
        // leg -> AddEntry( (TObject*)0, CENTTAG.c_str(), "" );
        c1 -> cd();
        int idx = 0;
        bool first = true;
        for ( int j = 0; j < NPT_BINS-2; ++j ) {
            if ( PT_BINS[j] < PT1_START ) continue;
            g_v22[j][DAT_IDX] = new TGraphErrors();
            g_v22[j][SIM_IDX] = new TGraphErrors();
            g_v33[j][DAT_IDX] = new TGraphErrors();
            g_v33[j][SIM_IDX] = new TGraphErrors();
            bool has_dat = false, has_sim = false;
            for (int l = 0; l <= j; ++l ) {
                if ( PT_BINS[l] < PT2_START ) continue;
                double v22_dat = V2_FIT[i][j][l][DAT_IDX];
                double v22_sim = V2_FIT[i][j][l][SIM_IDX];
                double v22_dat_err = V2_FIT_ERR[i][j][l][DAT_IDX];
                double v22_sim_err = V2_FIT_ERR[i][j][l][SIM_IDX];
                double v33_dat = V3_FIT[i][j][l][DAT_IDX];
                double v33_sim = V3_FIT[i][j][l][SIM_IDX];
                double v33_dat_err = V3_FIT_ERR[i][j][l][DAT_IDX];
                double v33_sim_err = V3_FIT_ERR[i][j][l][SIM_IDX];
                
                int idx = g_v22[j][DAT_IDX] -> GetN();

                // if ( DID_SUB[i][j][l][DAT_IDX] != 0 )
                // {
                //     // has_dat = true;
                //     // g_v22[j][DAT_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v22_dat );
                //     // g_v22[j][DAT_IDX] -> SetPointError( idx, 0, v22_dat_err );
                //     g_v33[j][DAT_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v33_dat );
                //     g_v33[j][DAT_IDX] -> SetPointError( idx, 0, v33_dat_err );
                // }
                // if ( DID_SUB[i][j][l][SIM_IDX] != 0 )
                // {
                //     // has_sim = true;
                //     g_v22[j][SIM_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v22_sim );
                //     g_v22[j][SIM_IDX] -> SetPointError( idx, 0, v22_sim_err );
                //     g_v33[j][SIM_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v33_sim );
                //     g_v33[j][SIM_IDX] -> SetPointError( idx, 0, v33_sim_err );
                // }
                if ( DID_SUB[i][j][l][DAT_IDX] != 0 && DID_SUB[i][j][l][SIM_IDX] != 0 )
                {
                    has_dat = true;
                    has_sim = true;
                    double rat = 0 , rat_err = 0;
                    if ( v22_sim != 0 ) rat = v22_dat / v22_sim;
                    if ( rat > 0 )
                    {
                        rat_err = rat * sqrt( pow(v22_dat_err/v22_dat, 2) + pow(v22_sim_err/v22_sim, 2) );
                    }
                    g_v22[j][DAT_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, rat );
                    g_v22[j][DAT_IDX] -> SetPointError( idx, 0, rat_err );
                    // g_v22[j][SIM_IDX] -> SetPoint( idx,
                    // g_v22[j][DAT_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v22_dat );
                    // g_v22[j][DAT_IDX] -> SetPointError( idx, 0, v22_dat_err );
                    // g_v33[j][DAT_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v33_dat );
                    // g_v33[j][DAT_IDX] -> SetPointError( idx, 0, v33_dat_err );
                }
                // if ( DID_SUB[i][j][l][SIM_IDX] != 0 )
                // {
                //     // has_sim = true;
                //     g_v22[j][SIM_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v22_sim );
                //     g_v22[j][SIM_IDX] -> SetPointError( idx, 0, v22_sim_err );
                //     g_v33[j][SIM_IDX] -> SetPoint( idx, PT_BINS[l]+(PT_BINS[l+1]-PT_BINS[l])/2.0, v33_sim );
                //     g_v33[j][SIM_IDX] -> SetPointError( idx, 0, v33_sim_err );
                // }
            }
            g_v22[j][DAT_IDX] -> SetMarkerStyle( kFullCircle );
            g_v22[j][DAT_IDX] -> SetMarkerColor( colors[idx] );
            g_v22[j][DAT_IDX] -> SetLineColor( colors[idx] );
            g_v22[j][SIM_IDX] -> SetMarkerStyle( kFullCircle );
            g_v22[j][SIM_IDX] -> SetMarkerColor( colors[idx] );
            g_v22[j][SIM_IDX] -> SetLineColor( colors[idx] );
            g_v22[j][DAT_IDX] -> GetXaxis() -> SetTitle( "#it{p}_{T,2} (GeV)" );
            g_v22[j][DAT_IDX] -> GetYaxis() -> SetTitle( "v_{2,2} Data / Sim" );
            g_v22[j][DAT_IDX] -> GetYaxis() -> SetRangeUser( 0, 3 );
            g_v22[j][DAT_IDX] -> GetXaxis() -> SetLimits( PT2_START, PT1_START );
            g_v22[j][SIM_IDX] -> GetXaxis() -> SetLimits( PT2_START, PT1_START );
            c1 -> cd();
            if ( has_dat ) 
            {
                if (first )
                {
                    g_v22[j][DAT_IDX] -> Draw("AP E1");
                    first = false;

                }
                else
                {
                    g_v22[j][DAT_IDX] -> Draw("P E1 SAME");
                }
                leg -> AddEntry( g_v22[j][DAT_IDX], Form("%.1f #leq #it{p}_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] ), "P" );
            }
            // if ( has_sim )
            // {
            //     if (first )
            //     {
            //         g_v22[j][SIM_IDX] -> Draw("AP");
            //         first = false;
            //     }
            //     else
            //     {
            //         g_v22[j][SIM_IDX] -> Draw("P SAME");
            //     }
            //     leg -> AddEntry( g_v22[j][SIM_IDX], Form("Sim, %.1f #leq #it{p}_{T,1} < %.1f GeV", PT_BINS[j], PT_BINS[j+1] ), "P" );
            // }
            idx++;

            
        }

        leg -> Draw("SAME");
        myText( 0.25, 0.9, kBlack, CENTTAG.c_str(), 0.04 );
        c1 -> Print( Form("%s/v22_comparison_cent_%d-%d.png", centdir.c_str(), (int)CENT_BINS[i], (int)CENT_BINS[i+1] ) );
        delete c1;
    }

    return 0;
}
int dphi_v1( const bool overwrite = false )
{
    std::cout << "Starting dphi calculation..." << std::endl;
    gErrorIgnoreLevel = kWarning;
    init_weights_all( true );
    auto sim_dphi_gr = get_dphi_sim( get_simfile(), 1, true );
    // auto data_dphi = get_dphi_data( get_datafile(), overwrite );
    // closure( sim_dphi_gr );
    // closure_dat( data_dphi );
    // comp( sim_dphi_gr, data_dphi );
    return 0;
}


#endif // __DPHI_C__