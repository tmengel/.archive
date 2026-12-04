#include <AnaUtils.h>
#include <cppBash.h>
#include <sPhenixStyle.C>

R__LOAD_LIBRARY( libmyana.so )

void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

int count(const std::string & file)
{
    auto f = TFile::Open( file.c_str() , "READ");
    if ( !f || f->IsZombie() ) {
        // std::cerr << "Error opening file: " << file << std::endl;
        return -1;
    }
    auto t = (TTree*) f->Get("T");
    if ( !t ) {
        // std::cerr << "Error: TTree 'T' not found in file: " << file << std::endl;
        return -1;
    }
    auto count = t->GetEntries();
    // std::cout << "File: " << file << " has " << count << " entries." << std::endl;
    f -> Close();
    return count;
}

// int counter()


int counter()
{
    std::cout << "Running counter..." << std::endl;
    // v1
    const std::vector< std::string > versions = {
        // "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/comp_list/grl_v1.list",
        "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/comp_list/grl_fin.list",
        "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/comp_list/common_runs.list",
        "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/comp_list/common_runs.list"
    };
    // /sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/comp_list/grl_v3.list
    auto s_runsv1 = AnaUtils::getFilelist( versions[0] , "" );
    auto s_runsv2 = AnaUtils::getFilelist( versions[1] , "" );
    auto s_runsv3 = AnaUtils::getFilelist( versions[2] , "" );
    std::cout << "Version 1 has " << s_runsv1.size() << " runs." << std::endl;
    std::cout << "Version 2 has " << s_runsv2.size() << " runs." << std::endl;
    std::cout << "Version 3 has " << s_runsv3.size() << " runs." << std::endl;
    
    std::vector< int > runs_v1{};
    std::vector< int > runs_v2{};
    std::vector< int > runs_v3{};
    for ( const auto & run : s_runsv1 ) runs_v1.push_back( std::stoi( run ) );
    for ( const auto & run : s_runsv2 ) runs_v2.push_back( std::stoi( run ) );
    for ( const auto & run : s_runsv3 ) runs_v3.push_back( std::stoi( run ) );
    std::sort( runs_v1.begin(), runs_v1.end() );
    std::sort( runs_v2.begin(), runs_v2.end() );
    std::sort( runs_v3.begin(), runs_v3.end() );

    std::set< int > all_runs {};
    std::map< int, bool > run_in_v1 {};
    std::map< int, bool > run_in_v2 {};
    std::map< int, bool > run_in_v3 {};
    for ( const auto & run : runs_v1 ) {
        all_runs.insert( run );
    }
    for ( const auto & run : runs_v2 ) {
        all_runs.insert( run );
    }
    for ( const auto & run : runs_v3 ) {
        all_runs.insert( run );
    }
    for ( const auto & run : all_runs ) {
        run_in_v1[ run ] = std::binary_search( runs_v1.begin(), runs_v1.end(), run );
        run_in_v2[ run ] = std::binary_search( runs_v2.begin(), runs_v2.end(), run );
        run_in_v3[ run ] = std::binary_search( runs_v3.begin(), runs_v3.end(), run );
    }

    std::cout << "Run\tIn v1\tIn v2\tIn v3" << std::endl;
    for ( const auto & run : all_runs ) {
        std::cout << run << "\t" << ( run_in_v1[ run ] ? "Yes" : "No" ) << "\t" << ( run_in_v2[ run ] ? "Yes" : "No" ) << "\t" << ( run_in_v3[ run ] ? "Yes" : "No" ) << std::endl;
    }   

    const std::vector< std::string > paths = {
        // "/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/preisgrl/mbjets",
        // "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles/dr03_grl_v1",
        "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles_v2",
        "/sphenix/user/tmengel/PPG14/macros/jetUEmods/dr03/rootfiles_v2",
        "/sphenix/tg/tg01/jets/tmengel/run2auau/ana509_2024p022_v001/preisgrl/mbjets"
    };
    auto getfile = []( const std::string & path , const int run ) {
        return Form("%s/%d.root", path.c_str(), run );
    };

    struct eventCounts
    {
        int runnumber = 0;
        int count_v1  = 0 ;
        int count_v2  = 0 ;
        int count_v3  = 0 ;
    };
    std::vector< eventCounts > counts {};

    int n_unique_tot = all_runs.size();
    std::cout << "Total unique runs across all versions: " << n_unique_tot << std::endl;

    TGraph *g_counts_v1 = new TGraph( n_unique_tot );
    TGraph *g_counts_v2 = new TGraph( n_unique_tot );
    TGraph *g_counts_v3 = new TGraph( n_unique_tot );
    TGraph *g_diff_v1_v2 = new TGraph( n_unique_tot );
    TGraph *g_diff_v1_v3 = new TGraph( n_unique_tot );
    TGraph *g_diff_v2_v3 = new TGraph( n_unique_tot );

    int idx = 0;
    // count events for common runs
    int N_EVT_V1 = 0;
    int N_EVT_V3 = 0;
    int N_EVT_V2 = 0;
    int N_EVT_TOTV1 = 0;
    int N_EVT_TOTV2 = 0;
    int N_EVT_TOTV3 = 0;
    for ( const auto & run : all_runs ) {
        eventCounts c;
        c.runnumber = run;


        if ( run_in_v1[ run ] ) {
            c.count_v1 = count( getfile( paths[0], run ) );
        }
        if ( c.count_v1 <= 0 && run_in_v1[ run ] ) {
            std::cerr << "Error counting events for run " << run << " in version 1." << std::endl;
        }
        if ( run_in_v2[ run ] ) {
            c.count_v2 = count( getfile( paths[1], run ) );
        }
        if ( c.count_v2 <= 0 && run_in_v2[ run ] ) {
            std::cerr << "Error counting events for run " << run << " in version 2." << std::endl;
        }
        if ( run_in_v3[ run ] ) {
            c.count_v3 = count( getfile( paths[2], run ) );
        }
        if ( c.count_v3 <= 0 && run_in_v3[ run ] ) {
            std::cerr << "Is in v3: " << ( run_in_v3[ run ] ? "Yes" : "No" ) << std::endl;
        }

        // check values > 0
        std::vector< int> valid_counts {};
        if ( c.count_v1 > 0 ) valid_counts.push_back( c.count_v1 );
        if ( c.count_v2 > 0 ) valid_counts.push_back( c.count_v2 );
        if ( c.count_v3 > 0 ) valid_counts.push_back( c.count_v3 );

        g_counts_v1->SetPoint( idx, run, c.count_v1 );
        g_counts_v2->SetPoint( idx, run, c.count_v2 );
        g_counts_v3->SetPoint( idx, run, c.count_v3 );
        g_diff_v1_v2->SetPoint( idx, run, c.count_v1 - c.count_v2 );
        g_diff_v1_v3->SetPoint( idx, run, c.count_v1 - c.count_v3 );
        g_diff_v2_v3->SetPoint( idx, run, c.count_v2 - c.count_v3 );
        idx++;

        if ( c.count_v1 > 0 ) N_EVT_TOTV1 += c.count_v1;
        if ( c.count_v2 > 0 ) N_EVT_TOTV2 += c.count_v2;
        if ( c.count_v3 > 0 ) N_EVT_TOTV3 += c.count_v3;
        

        if ( c.count_v3 > 0 && c.count_v2 > 0 ) 
        {
            N_EVT_V1 += c.count_v1;
            N_EVT_V3 += c.count_v3;
            N_EVT_V2 += c.count_v2;
            std::cout << "Run diff: " << run << " v2-v3: " << ( c.count_v2 - c.count_v3 )/double(c.count_v2) * 100. << " % (v2: " << c.count_v2 << ", v3: " << c.count_v3 << ")" << std::endl;

        }

        counts.push_back( c );
    }

    std::cout << "Total unique runs: " << all_runs.size() << std::endl;
    std::cout << "Total events in version 1 (for runs with valid counts in v2 and v3): " << N_EVT_V1 << std::endl;
    std::cout << "Total events in version 2 (for runs with valid counts in v2 and v3): " << N_EVT_V2 << std::endl;
    std::cout << "Total events in version 3 (for runs with valid counts in v2 and v3): " << N_EVT_V3 << std::endl;
    std::cout << "Difference in total events between version 2 and version 3 (for runs with valid counts in both): " << ( N_EVT_V2 - N_EVT_V3 ) << std::endl;
    std::cout << " Tot v1: " << N_EVT_TOTV1 << std::endl;
    std::cout << " Tot v2: " << N_EVT_TOTV2 << std::endl;
    std::cout << " Tot v3: " << N_EVT_TOTV3 << std::endl;

    auto fout = new TFile( "event_counts.root", "RECREATE" );
    auto tout = new TTree("T","T");
    int runnumber = 0;
    int count_v1 = 0;
    int count_v2 = 0;
    int count_v3 = 0;
    tout->Branch( "runnumber", &runnumber, "runnumber/I" );
    tout->Branch( "count_v1", &count_v1, "count_v1/I" );
    tout->Branch( "count_v2", &count_v2, "count_v2/I" );
    tout->Branch( "count_v3", &count_v3, "count_v3/I" );
    for ( const auto & c : counts ) {
        runnumber = c.runnumber;
        count_v1 = c.count_v1;
        count_v2 = c.count_v2;
        count_v3 = c.count_v3;
        tout->Fill();
    }
    fout->cd();
    tout->Write();
    
    g_counts_v1->Write("g_counts_v1");
    g_counts_v2->Write("g_counts_v2");
    g_counts_v3->Write("g_counts_v3");
    g_diff_v1_v2->Write("g_diff_v1_v2");
    g_diff_v1_v3->Write("g_diff_v1_v3");
    g_diff_v2_v3->Write("g_diff_v2_v3");

    // fout->Close();

    SetsPhenixStyle();
    auto c = new TCanvas();
    gPad  -> SetLogy();

    g_counts_v1->SetMarkerStyle(20);
    g_counts_v1->SetMarkerColor(kRed);
    g_counts_v1->SetLineColor(kRed);
    g_counts_v1->GetYaxis() -> SetRangeUser( 1e3, 1e8 );
    g_counts_v1 -> GetXaxis() -> SetTitle("Run Number");
    g_counts_v1 -> GetYaxis() -> SetTitle("Event Counts");
    // mkae 45% rotation for x-axis labels
    g_counts_v1 -> GetXaxis() -> SetNdivisions( 505 );
    g_counts_v1->Draw("AP");
    g_counts_v2->SetMarkerStyle(21);
    g_counts_v2->SetMarkerColor(kBlue);
    g_counts_v2->SetLineColor(kBlue);
    g_counts_v2->Draw("P SAME");
    g_counts_v3->SetMarkerStyle(22);
    g_counts_v3->SetMarkerColor(kGreen+2);
    g_counts_v3->SetLineColor(kGreen+2);
    g_counts_v3->Draw("P SAME");
    myText( 0.2, 0.25, kBlack, "Event Counts per Run" );
    myText( 0.2, 0.2, kRed, "Version 1" );
    myText( 0.2, 0.15, kBlue, "Version 2" );
    c -> SaveAs("event_counts.png");
    delete c;
    std::cout << "Event counts have been saved to event_counts.root" << std::endl;

    return 0;
}
