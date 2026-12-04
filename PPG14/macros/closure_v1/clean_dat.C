#ifndef __CLEAN_DAT_C__
#define __CLEAN_DAT_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

int clean_dat(
    const double RECO_PT_MIN = 8.0, 
    const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr_04_grl_v4.root",
    const std::string OUTDIR = "/sphenix/user/tmengel/PPG14/macros/closure_v1/rootfiles"
)
{
    std::cout << "Starting to clean data..." << std::endl;

    gSystem -> Exec( Form("mkdir -p %s", OUTDIR.c_str()) );
    auto basename = cppBash::basename( infile , true );
    std::cout << "Input file: " << infile << std::endl;
    std::cout << "Output directory: " << OUTDIR << std::endl;
    std::cout << "Base name: " << basename << std::endl;
    std::string outfile = Form("%s/%s_pTmin%dGeV.root", OUTDIR.c_str(), basename.c_str() , (int)RECO_PT_MIN );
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


#endif // __CLEAN_DAT_C__