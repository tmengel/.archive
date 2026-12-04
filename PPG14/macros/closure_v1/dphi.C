#ifndef __DPHI_C__
#define __DPHI_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include "merge_sim.C"
#include "clean_dat.C"

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const double CENT_BINS[] = { 0, 10, 30 , 50 , 100 };
const double PT_BINS[] = { 8.0 , 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8, 100.0 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;
const int NPT_BINS = sizeof(PT_BINS) / sizeof(double) - 1;
const double DETA_CUT = 0.8;
const double DPHI_NEAR = 0.8;

const std::string & sim_file = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/run31_scaled_march24_flow0_matched_pTmin8GeV.root";
const std::string & data_file = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/dr_04_grl_v4_pTmin8GeV.root";

const std::string & DPHI_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/dphi";
const std::string & WEIGHT_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/weightfiles";

std::string HISTNAME = "h1_sumeT_weighted";
std::string SUMET_BRANCH = "sumeT_all";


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

std::string get_simfile( bool overwrite = false )
{
    if ( gSystem -> AccessPathName( sim_file.c_str() ) || overwrite )
    {
        std::cout << "Merged simulation file not found. Merging now..." << std::endl;
        int ret = merge_sim( 
            PT_BINS[0],
            "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles/", 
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
std::string get_datafile( bool overwrite = false )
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

static std::string get_wfilename( 
    const std::string & infile, 
    const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
{
    auto basename = cppBash::basename( infile , true ); // remove .root
    std::string centstr = Form("cent_%d-%d", (int)icent, (int)fcent);
    std::string ptstr = Form("pt_%dMeV", (int)pt_min);
    if ( pt_max > 0 )    
    {
        ptstr  = Form("pt_%d-%dMeV", (int)pt_min, (int)pt_max);
    }
    std::string dir = Form("%s/%s/%s", WEIGHT_DIR.c_str(), basename.c_str(), centstr.c_str() );
    gSystem -> Exec( Form("mkdir -p %s", dir.c_str()) );
    return Form("%s/%s/%s/%s.root", WEIGHT_DIR.c_str(), basename.c_str(), centstr.c_str(), ptstr.c_str() );
}

int calc_weights( 
    const std::string & infile, const std::string & outfile , 
    const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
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
    std::vector< float > * rj_pt = 0;
    t -> SetBranchStatus("r_pt", true);
    t -> SetBranchAddress("r_pt", &rj_pt);
    std::cout << "Successfully set up branches. now opening output file: " << outfile << std::endl;

    auto sel = new eventSelector();
    sel -> set_cent( icent, fcent );
    sel -> set_pt1( pt_min, pt_max );
    std::cout << "Event selection: cent in [" << icent << ", " << fcent << "], pt1 in [" << pt_min << ", " << pt_max << "]" << std::endl;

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
    
    // TH1D * h1_sumeT[ NCENT_BINS +1 ][ NPT_BINS +  1 ]; // last one is for the inclusive case 
    const int NSUMET_BINS = 210;
    double SUMET_BINS[ NSUMET_BINS + 1 ];
    const double SUMET_MIN = -100;
    const double SUMET_MAX = 2000;
    for ( int i = 0; i <= NSUMET_BINS; ++i )
    {
        SUMET_BINS[i] = SUMET_MIN + i * (SUMET_MAX - SUMET_MIN) / NSUMET_BINS;
    }
    TH3D * h3_sumeT_cent_pt1 = new TH3D( "h3_sumeT_cent_pt1", "h3_sumeT_cent_pt1", NCENT_BINS, CENT_BINS, NPT_BINS, PT_BINS, NSUMET_BINS, SUMET_BINS );
    TH1D * h1_sumeT = new TH1D( HISTNAME.c_str(), HISTNAME.c_str(), NSUMET_BINS, SUMET_BINS );

    for ( int entry = 0; entry < nentries; ++entry )
    {
        if ( entry % (nentries/10) == 0 ) { std::cout << "Processing entry " << entry << " / " << nentries << std::endl; }
        
        t -> GetEntry( entry );
        pt1 = -1; pt2 = -1;
        for ( size_t i = 0; i < rj_pt -> size(); ++i )
        {
            if ( rj_pt -> at(i) > pt1 )
            {
                pt2 = pt1;
                pt1 = rj_pt -> at(i);
            }
            else if ( rj_pt -> at(i) > pt2 )
            {
                pt2 = rj_pt -> at(i);
            }
        }
        if ( !sel->pass(cent, pt1) ) { continue; }

        h1_sumeT -> Fill( sumeT, weight );
        h3_sumeT_cent_pt1 -> Fill( cent, pt1, sumeT, weight );
        if ( pt1 > 0 ) { n_reco_pt1++; }
        if ( pt2 > 0 ) { n_reco_pt2++; }
       
        tout -> Fill();
    }
    std::cout << "Finished looping over entries." << std::endl;
    std::cout << "Total events: " << nentries << std::endl;
    std::cout << "Selected events: " << sel -> npassed() << " / " << sel -> ntotal() << " = " << static_cast<double>(sel -> npassed())/sel -> ntotal() << std::endl;
    std::cout << "Finished processing entries." << std::endl;
    std::cout << "pt1_reco (tot, fraction): " << n_reco_pt1 << " / " << nentries << " = " << static_cast<double>(n_reco_pt1)/nentries << std::endl;
    std::cout << "pt2_reco (tot, fraction): " << n_reco_pt2 << " / " << nentries << " = " << static_cast<double>(n_reco_pt2)/nentries << std::endl;
    fin -> Close();
    fout -> cd();
    h1_sumeT -> Write();
    h3_sumeT_cent_pt1 -> Write();
    tout -> Write();
    fout -> Close();
    delete sel;
    std::cout << "Done." << std::endl;
    return 0;
}

static std::string get_histname( const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
{
    std::string centstr = Form("cent_%d-%d", (int)icent, (int)fcent);
    std::string ptstr = Form("pt_%dMeV", (int)pt_min);
    if ( pt_max > 0 )    
    {
        ptstr  = Form("pt_%d-%dMeV", (int)pt_min, (int)pt_max);
    }
    return Form("%s_cent_%d-%d_pt_%s", HISTNAME.c_str(), (int)icent, (int)fcent, ptstr.c_str() );
}


TH1D * get_hist ( const std::string & wfile, const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
{
    // auto histname = get_histname( icent, fcent, pt_min, pt_max );
    auto fin = TFile::Open( wfile.c_str(), "READ" );
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open weight file: " << wfile << std::endl; return nullptr; }
    auto h = (TH1D *) fin -> Get( HISTNAME.c_str() );
    if ( !h ) { std::cerr << "Error: Could not find histogram: " << HISTNAME << " in file: " << wfile << std::endl; fin -> Close(); return nullptr; }
    h -> SetDirectory(0);
    fin -> Close();
    return h;
}

TH1D * get_weights( const double icent, const double fcent, const double pt_min, const double pt_max = -1 )
{
    auto wfile_sim = get_wfilename( get_simfile(), icent, fcent, pt_min, pt_max );
     auto wfile_data = get_wfilename( get_datafile(), icent, fcent, pt_min, pt_max );
    // auto wfile_sim = get_wfile( get_simfile() );
    // auto wfile_data = get_wfile( get_datafile() );
    auto h_sim = (TH1D *) get_hist( wfile_sim, icent, fcent, pt_min, pt_max );
    auto h_data = (TH1D *) get_hist( wfile_data, icent, fcent, pt_min, pt_max );
    if ( !h_sim || !h_data )
    {
        std::cerr << "Error: Failed to get histograms for weights." << std::endl;
        return nullptr;
    }
    h_sim -> SetDirectory(0);
    h_data -> SetDirectory(0);

    auto h_weight = (TH1D *) h_data -> Clone( Form("h_weight_cent_%d-%d_pt_%d-%d", (int)icent, (int)fcent, (int)pt_min, (int)pt_max) );
    h_weight -> SetDirectory(0);
    h_weight -> Divide( h_sim );
    return h_weight;
}

int init_weights( const std::string & infile , const bool overwrite = false )
{

    std::cout << "Initializing weights ..." << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", WEIGHT_DIR.c_str()) );
    for ( int cent_bin = 0; cent_bin < NCENT_BINS; ++cent_bin )
    {
        for ( int pt_bin = 0; pt_bin < NPT_BINS; ++pt_bin )
        {
            std::string wfile = get_wfilename( infile, CENT_BINS[cent_bin], CENT_BINS[cent_bin+1], PT_BINS[pt_bin], PT_BINS[pt_bin+1] );
            if ( gSystem -> AccessPathName( wfile.c_str() ) || overwrite )
            {
                calc_weights( infile, wfile, CENT_BINS[cent_bin], CENT_BINS[cent_bin+1], PT_BINS[pt_bin], PT_BINS[pt_bin+1] );
            }
            else
            {
                std::cout << "Weight file already exists: " << wfile << std::endl;
            }
           
            wfile = get_wfilename( infile, CENT_BINS[cent_bin], CENT_BINS[cent_bin+1] , PT_BINS[pt_bin] , -1 );
            // pt1 > pt_bin, inclusive 
            if ( gSystem -> AccessPathName( wfile.c_str() ) || overwrite )
            {
                calc_weights( infile, wfile, CENT_BINS[cent_bin], CENT_BINS[cent_bin+1], PT_BINS[pt_bin], -1 );
            }
            else
            {
                std::cout << "Weight file already exists: " << wfile << std::endl;
            }
        }
        // do pt1 gr than c
    }
    std::cout << "All done." << std::endl;
    return 0;
}

// std::string get_dphi_file( 
//     const std::string & infile,
//     myWeights::EventSelection sel,
//     const std::string & wfile = "" 
// )
// {
//     auto base_name = cppBash::basename( sel.get_outfile( infile ) , true ); // remove .root
//     std::string filename = "";
//     if ( wfile.empty() )
//     {
//         filename = Form("%s/%s_dphi.root", DPHI_DIR.c_str(), base_name.c_str() );
//     }
//     else
//     {
//         auto wbase_name = cppBash::basename( wfile, true );
//         filename = Form("%s/%s_%s_dphi.root", DPHI_DIR.c_str(), base_name.c_str(), wbase_name.c_str() );
//     }

//     // see if it already exists
//     if ( gSystem -> AccessPathName( filename.c_str() ) )
//     {
//         std::cout << "dphi file not found. Calculating now..." << std::endl;

//         // open the infile 
//         auto fin = TFile::Open( infile.c_str(), "READ" );
//         if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return ""; }
//         auto t = (TTree*)fin -> Get("T");
//         if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; fin -> Close(); return ""; }
//         int nentries = t -> GetEntries();
//         if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; fin -> Close(); return ""; }
    
//         // load weights if needed
//         TH1D * h1_weights = nullptr;
//         if ( !wfile.empty() )
//         {
//             h1_weights = (TH1D *)myWeights::get_weights( sel.icent, sel.fcent, sel.pt1_min, sel.pt1_max, sel.pt2_min, sel.pt2_max );
//             if ( !h1_weights )
//             {
//                 std::cerr << "Error: Failed to get weights." << std::endl;
//                 fin -> Close();
//                 return "";
//             }        
//             h1_weights -> SetDirectory(0);
//         }

//         double weight = 1.0;
//         int pt_sample = -1;
//         int cent = -1;
//         float zvrtx = -999;
//         float psi2 = -999;
//         float sumeT = 0;
//         std::string sumeT_branch_name = myWeights::OMIT_LEAD2_RECO ? "sumeT_omit2" : "sumeT_all";
//         bool has_truth_jets = ( t -> GetBranchStatus("tj_pt") == 1 );
//         std::vector< float > * t_pt = 0;
//         std::vector< float > * t_eta = 0;
//         std::vector< float > * t_phi = 0;
//         std::vector< float > * t_rdr = 0;
//         std::vector< int >   * t_rid = 0;
//         std::vector< float > * r_pt = 0;
//         std::vector< float > * r_eta = 0;
//         std::vector< float > * r_phi = 0;
//         std::vector< float > * r_e = 0;
//         std::vector< float > * r_pt_un = 0;
//         std::vector< float > * r_e_un = 0;
//         std::vector< float > * r_tdr = 0;
//         std::vector< int >   * r_tid = 0;
//         t -> SetBranchStatus("*", false); // disable all branches
//         {
//             t -> SetBranchStatus("weight", true);
//             t -> SetBranchAddress("weight", &weight);
//             t -> SetBranchStatus("cent", true);
//             t -> SetBranchAddress("cent", &cent);
//             t -> SetBranchStatus("zvrtx", true);
//             t -> SetBranchAddress("zvrtx", &zvrtx);
//             t -> SetBranchStatus(sumeT_branch_name.c_str(), true);
//             t -> SetBranchAddress(sumeT_branch_name.c_str(), &sumeT);
//             if ( has_truth_jets ) // is sim
//             {
//                 t -> SetBranchStatus("pt_sample", true);
//                 t -> SetBranchAddress("pt_sample", &pt_sample);
//                 t -> SetBranchStatus("psi2", true);
//                 t -> SetBranchAddress("psi2", &psi2);
//                 t -> SetBranchStatus("tj_pt", true);
//                 t -> SetBranchAddress("tj_pt", &t_pt);
//                 t -> SetBranchStatus("tj_eta", true);
//                 t -> SetBranchAddress("tj_eta", &t_eta);
//                 t -> SetBranchStatus("tj_phi", true);
//                 t -> SetBranchAddress("tj_phi", &t_phi);
//                 t -> SetBranchStatus("tj_rdr", true);
//                 t -> SetBranchAddress("tj_rdr", &t_rdr);
//                 t -> SetBranchStatus("tj_rid", true);
//                 t -> SetBranchAddress("tj_rid", &t_rid);      
//                 t -> SetBranchStatus("r_tdr", true);
//                 t -> SetBranchAddress("r_tdr", &r_tdr);
//                 t -> SetBranchStatus("r_tid", true);
//                 t -> SetBranchAddress("r_tid", &r_tid);      
//             }
//             t -> SetBranchStatus("rj_pt", true);
//             t -> SetBranchAddress("rj_pt", &r_pt);
//             t -> SetBranchStatus("rj_eta", true);
//             t -> SetBranchAddress("rj_eta", &r_eta);
//             t -> SetBranchStatus("rj_phi", true);
//             t -> SetBranchAddress("rj_phi", &r_phi);
//             t -> SetBranchStatus("rj_e", true);
//             t -> SetBranchAddress("rj_e", &r_e);
//             t -> SetBranchStatus("rj_pt_un", true);
//             t -> SetBranchAddress("rj_pt_un", &r_pt_un);
//             t -> SetBranchStatus("rj_e_un", true);
//             t -> SetBranchAddress("rj_e_un", &r_e_un);
//         }


//         // set up histograms
//         auto h2_cent_sumet = new TH2D("h2_cent_sumet", "h2_cent_sumet", 100, 0, 100, 210, -100, 2000 );
//         auto h1_cent = new TH1D("h1_cent", "h1_cent", 100, 0, 100 );
//         auto h1_sumeT = new TH1D("h1_sumeT", "h1_sumeT", 210, -100, 2000 );
      
//         // reco jets 
//         auto h1_dphi = new TH1D("h1_dphi", "h1_dphi", 32, 0 , TMath::Pi() );
//         auto h1_dphi_deta = new TH1D("h1_dphi_delta", "h1_dphi_delta", 32, 0 , TMath::Pi() );
//         auto h1_dphi_excl = new TH1D("h1_dphi_excl", "h1_dphi_excl", 32, 0 , TMath::Pi() );
//         auto h1_dphi_nassoc1 = new TH1D("h1_dphi_nassoc1", "h1_dphi_nassoc1", 32, 0 , TMath::Pi() );
//         auto h1_dphi_nassoc2 = new TH1D("h1_dphi_nassoc2", "h1_dphi_nassoc2", 32, 0 , TMath::Pi() );
//         auto h1_dphi_nassoc2_near = new TH1D("h1_dphi_nassoc2_near", "h1_dphi_nassoc2_near", 32, 0 , TMath::Pi() );
//         // truth mathched 
//         auto h1_dphi_real = new TH1D("h1_dphi_real", "h1_dphi_real", 32, 0 , TMath::Pi() );
//         auto h1_dphi_real_excl = new TH1D("h1_dphi_real_excl", "h1_dphi_real_excl", 32, 0 , TMath::Pi() );
//         auto h1_dphi_real_nassoc1 = new TH1D("h1_dphi_real_nassoc1", "h1_dphi_real_nassoc1", 32, 0 , TMath::Pi() );
//         auto h1_dphi_real_nassoc2 = new TH1D("h1_dphi_real_nassoc2", "h1_dphi_real_nassoc2", 32, 0 , TMath::Pi() );
//         auto h1_dphi_real_nassoc2_near = new TH1D("h1_dphi_real_nassoc2_near", "h1_dphi_real_nassoc2_near", 32, 0 , TMath::Pi() );
//         auto h1_dphi_real_deta = new TH1D("h1_dphi_real_deta", "h1_dphi_real_deta", 32, 0 , TMath::Pi() );
//         // fake mathched
//         auto h1_dphi_fake = new TH1D("h1_dphi_fake", "h1_dphi_fake", 32, 0 , TMath::Pi() );
//         auto h1_dphi_fake_excl = new TH1D("h1_dphi_fake_excl", "h1_dphi_fake_excl", 32, 0 , TMath::Pi() );
//         auto h1_dphi_fake_nassoc1 = new TH1D("h1_dphi_fake_nassoc1", "h1_dphi_fake_nassoc1", 32, 0 , TMath::Pi() );
//         auto h1_dphi_fake_nassoc2 = new TH1D("h1_dphi_fake_nassoc2", "h1_dphi_fake_nassoc2", 32, 0 , TMath::Pi() ); 
//         auto h1_dphi_fake_nassoc2_near = new TH1D("h1_dphi_fake_nassoc2_near", "h1_dphi_fake_nassoc2_near", 32, 0 , TMath::Pi() );
//         auto h1_dphi_fake_deta = new TH1D("h1_dphi_fake_deta", "h1_dphi_fake_deta", 32, 0 , TMath::Pi() );



//         std::cout << "Successfully set up branches. Number of entries: " << nentries << std::endl;

//         // loop over entries
//         for ( int i = 0; i < nentries; ++i )
//         {
//             t -> GetEntry(i);
//             if ( i % (nentries/10) == 0 ) { std::cout << "Processing entry " << i << " / " << nentries << std::endl; }

//             float pt1 = r_pt -> at(0);
//             float pt2 = r_pt -> size() > 1 ? r_pt -> at(1) : -1;
//             if ( !sel.pass(cent, pt1 , pt2) )
//             {
//                 continue;
//             }

//             double w = weight;
//             if ( h1_weights )
//             {
//                 int wbin = h1_weights -> FindBin( sumeT );
//                 w = h1_weights -> GetBinContent( wbin ) * weight;
//             }
//             if ( w <= 0 )
//             {
//                 continue;
//             }

//             h2_cent_sumet -> Fill( cent, sumeT, w );
//             h1_cent -> Fill( cent, w );
//             h1_sumeT -> Fill( sumeT, w );

//         }

//             // fill histograms
//     }

//     return "";
// }

// void dphi_sim( 
//     const int icent = 0, const int fcent = 100, const double pt1_min = 8.0, 
//     const double pt1_max = -1 , const double pt2_min = -1, const double pt2_max = -1 
// )
// {
//     std::cout << "Starting dphi calculation for simulation..." << std::endl;
//     auto dphi_sim = get_dphi_file( get_simfile(), myWeights::EventSelection(icent, fcent, pt1_min, pt1_max , -1, -1 ) , get_datafile() );
//     // see if it already exists
//     if ( gSystem -> AccessPathName( dphi_sim.c_str() ) )
//     {
//         std::cout << "dphi file for simulation not found. Calculating now..." << std::endl;
//         // calculate dphi for simulation
    
//     }

//     return ;
// }

int dphi()
{

    std::cout << "Starting dphi calculation..." << std::endl;
    gSystem -> Exec( Form("mkdir -p %s", DPHI_DIR.c_str()) );
    std::string sim_file = get_simfile();
    init_weights( sim_file, true );
    std::string data_file = get_datafile();
    init_weights( data_file, false );

    // myWeights::SIMFILE = sim_file;
    // myWeights::DATAFILE = data_file;
    // myWeights::HISTNAME = "h1_sumeT_weighted";
    // myWeights::WEIGHT_DIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/weights";
    // auto h1_weights =  myWeights::get_weights( icent, fcent, pt1_min, pt1_max , pt2_min, pt2_max );
    // if ( !h1_weights )
    // {
    //     std::cerr << "Error: Failed to get weights." << std::endl;
    //     exit(1);
    // }
    // h1_weights -> SetDirectory(0);

    // dphi_sim( icent, fcent, pt1_min, pt1_max );




    return 0;
}


#endif // __DPHI_C__