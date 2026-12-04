#ifndef __MERGE_C__
#define __MERGE_C__

#include <sPhenixStyle.C>
#include <AnaUtils.h>

#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )
void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

// const std::vector< double > weights = { 
//     3.997e+06 , 
//     6.218e+04 , 
//     2.502e+03 };
// // const std::vector< double > t_pt_min = { 13, 21, 31 };
// // const std::vector< double > t_pt_max = { 21, 31, 41 };
// const std::vector< double > t_pt_min = { -1, -1, -1 };
// const std::vector< double > t_pt_max = { 200, 200, 200 };
// const std::vector< std::string > sample_names = { "jet10", "jet20", "jet30" };

// int merge(
//     const std::string & outfile         = "hadded_jet20_all.root",
// )
// {

//     double this_weight = 1.0;
//     double this_t_pt_min = -1.0;
//     double this_t_pt_max = 200.0;

//     if ( sample_name.empty() )
//     {
//         // mb 
//     }
//     else
//     {
//         int sample_index = -1;
//         for ( size_t i = 0; i < sample_names.size(); ++i )
//         {
//             if ( sample_name == sample_names[i] )
//             {
//                 sample_index = i;
//                 break;
//             }
//         }
//         if ( sample_index == -1 )
//         {
//             std::cerr << "Error: Sample name not found in list: " << sample_name << std::endl;
//             return -1;
//         }
//         this_weight = weights[sample_index];
        
//         this_t_pt_min = t_pt_min[sample_index];
//         this_t_pt_max = t_pt_max[sample_index];
//     }

//     std::cout << "Processing file: " << infile << std::endl;
//     std::cout << "Weight: " << this_weight << std::endl;
//     std::cout << "Truth jet pT range: [" << this_t_pt_min << ", " << this_t_pt_max << "]" << std::endl;


//     auto fin = TFile::Open( infile.c_str(), "READ" );
//     if ( !fin || !fin->IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
//     auto t = (TTree*)fin->Get("T");
//     if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
//     int nentries = t -> GetEntries();
//     if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }

//     auto fout = new TFile( outfile.c_str(), "RECREATE" );
//     auto tout = new TTree( "T", "T" );
    
//     float zvrtx = 0.0;
//     int cent = 0;
//     float psi2 = 0.0;
//     float b = 0.0;
//     float ep_angle = 0.0;
//     {
//         t -> SetBranchStatus( "zvrtx", true );
//         t -> SetBranchAddress( "zvrtx", &zvrtx );
//         t -> SetBranchStatus( "cent", true );
//         t -> SetBranchAddress( "cent", &cent );
//         t -> SetBranchStatus( "psi2", true );
//         t -> SetBranchAddress( "psi2", &psi2 );
//         t -> SetBranchStatus( "b", true );
//         t -> SetBranchAddress( "b", &b );
//         t -> SetBranchStatus( "ep_angle", true );
//         t -> SetBranchAddress( "ep_angle", &ep_angle );
//         tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
//         tout -> Branch( "cent", &cent, "cent/I" );
//         tout -> Branch( "psi2", &psi2, "psi2/F" );
//         tout -> Branch( "b", &b, "b/F" );
//         tout -> Branch( "ep_angle", &ep_angle, "ep_angle/F" );
//     }

//     float sumeT_cemc = 0.0;
//     float sumeT_hcalin = 0.0;
//     float sumeT_hcalout = 0.0;
//     t -> SetBranchStatus( "sumeT_cemc", true );
//     t -> SetBranchAddress( "sumeT_cemc", &sumeT_cemc );
//     t -> SetBranchStatus( "sumeT_hcalin", true );
//     t -> SetBranchAddress( "sumeT_hcalin", &sumeT_hcalin );
//     t -> SetBranchStatus( "sumeT_hcalout", true );
//     t -> SetBranchAddress( "sumeT_hcalout", &sumeT_hcalout );
    
//     float sumeT_all = 0.0, sumeT_omit = 0.0;
//     tout -> Branch( "sumeT_cemc", &sumeT_cemc, "sumeT_cemc/F" );
//     tout -> Branch( "sumeT_hcalin", &sumeT_hcalin, "sumeT_hcalin/F" );
//     tout -> Branch( "sumeT_hcalout", &sumeT_hcalout, "sumeT_hcalout/F" );
//     tout -> Branch( "sumeT_all", &sumeT_all, "sumeT_all/F" );
//     tout -> Branch( "sumeT_omit", &sumeT_omit, "sumeT_omit/F" );

//     std::vector< float > * tj_e = 0;
//     std::vector< float > * tj_pt = 0;
//     std::vector< float > * tj_eta = 0;
//     std::vector< float > * tj_phi = 0;
//     t -> SetBranchStatus( "tj_e", true );
//     t -> SetBranchAddress( "tj_e", &tj_e );
//     t -> SetBranchStatus( "tj_pt", true );
//     t -> SetBranchAddress( "tj_pt", &tj_pt );
//     t -> SetBranchStatus( "tj_eta", true );
//     t -> SetBranchAddress( "tj_eta", &tj_eta );
//     t -> SetBranchStatus( "tj_phi", true );
//     t -> SetBranchAddress( "tj_phi", &tj_phi );

//     std::vector< float > tj_e_acc {}, tj_pt_acc {}, tj_eta_acc {}, tj_phi_acc {};
//     tout -> Branch( "tj_e", &tj_e_acc );
//     tout -> Branch( "tj_pt", &tj_pt_acc );
//     tout -> Branch( "tj_eta", &tj_eta_acc );
//     tout -> Branch( "tj_phi", &tj_phi_acc );

//     std::vector< float > * rj_e = 0;
//     std::vector< float > * rj_pt = 0;
//     std::vector< float > * rj_eta = 0;
//     std::vector< float > * rj_phi = 0;
//     std::vector< float > * rj_unsub_pt = 0;
//     std::vector< float > * rj_unsub_e = 0;
//     std::vector< float > * rj_tj_dr = 0;
//     std::vector< int > * rj_tj_id = 0;
//     t -> SetBranchStatus( "rj_e", true );
//     t -> SetBranchAddress( "rj_e", &rj_e );
//     t -> SetBranchStatus( "rj_pt", true );
//     t -> SetBranchAddress( "rj_pt", &rj_pt );
//     t -> SetBranchStatus( "rj_eta", true );
//     t -> SetBranchAddress( "rj_eta", &rj_eta );
//     t -> SetBranchStatus( "rj_phi", true );
//     t -> SetBranchAddress( "rj_phi", &rj_phi );
//     t -> SetBranchStatus( "rj_unsub_e", true );
//     t -> SetBranchAddress( "rj_unsub_e", &rj_unsub_e );
//     t -> SetBranchStatus( "rj_unsub_pt", true );
//     t -> SetBranchAddress( "rj_unsub_pt", &rj_unsub_pt );
//     t -> SetBranchStatus( "rj_tj_dr", true );
//     t -> SetBranchAddress( "rj_tj_dr", &rj_tj_dr );
//     t -> SetBranchStatus( "rj_tj_id", true );
//     t -> SetBranchAddress( "rj_tj_id", &rj_tj_id );
    
//     std::vector< float > rj_e_acc {} , rj_pt_acc {}, rj_eta_acc {}, rj_phi_acc {}, rj_unsub_pt_acc {}, rj_unsub_e_acc {}, rj_tj_dr_acc {}, rj_tj_id_acc {};
//     tout -> Branch( "rj_e", &rj_e_acc );
//     tout -> Branch( "rj_pt", &rj_pt_acc );
//     tout -> Branch( "rj_eta", &rj_eta_acc );
//     tout -> Branch( "rj_phi", &rj_phi_acc );
//     tout -> Branch( "rj_unsub_pt", &rj_unsub_pt_acc );
//     tout -> Branch( "rj_unsub_e", &rj_unsub_e_acc );
//     tout -> Branch( "rj_tj_dr", &rj_tj_dr_acc );
//     tout -> Branch( "rj_tj_id", &rj_tj_id_acc );
    
//     std::vector< float > * mj_e = 0;
//     std::vector< float > * mj_pt = 0;
//     std::vector< float > * mj_eta = 0;
//     std::vector< float > * mj_phi = 0;
//     std::vector< float > * mj_tj_dr = 0;
//     std::vector< int > * mj_tj_id = 0;
//     t -> SetBranchStatus( "mj_e", true );
//     t -> SetBranchAddress( "mj_e", &mj_e );
//     t -> SetBranchStatus( "mj_pt", true );
//     t -> SetBranchAddress( "mj_pt", &mj_pt );
//     t -> SetBranchStatus( "mj_eta", true );
//     t -> SetBranchAddress( "mj_eta", &mj_eta );
//     t -> SetBranchStatus( "mj_phi", true );
//     t -> SetBranchAddress( "mj_phi", &mj_phi );
//     t -> SetBranchStatus( "mj_tj_dr", true );
//     t -> SetBranchAddress( "mj_tj_dr", &mj_tj_dr );
//     t -> SetBranchStatus( "mj_tj_id", true );
//     t -> SetBranchAddress( "mj_tj_id", &mj_tj_id );
    
//     std::vector< float > mj_e_acc {} , mj_pt_acc {}, mj_eta_acc {}, mj_phi_acc {},  mj_tj_dr_acc {}, mj_tj_id_acc {};
//     tout -> Branch( "mj_e", &mj_e_acc );
//     tout -> Branch( "mj_pt", &mj_pt_acc );
//     tout -> Branch( "mj_eta", &mj_eta_acc );
//     tout -> Branch( "mj_phi", &mj_phi_acc );
//     tout -> Branch( "mj_tj_dr", &mj_tj_dr_acc );
//     tout -> Branch( "mj_tj_id", &mj_tj_id_acc );


//     std::vector< float > * uj_e = 0;
//     std::vector< float > * uj_pt = 0;
//     std::vector< float > * uj_eta = 0;
//     std::vector< float > * uj_phi = 0;
//     std::vector< float > * uj_tj_dr = 0;
//     std::vector< int > * uj_tj_id = 0;
//     t -> SetBranchStatus( "uj_e", true );
//     t -> SetBranchAddress( "uj_e", &uj_e );
//     t -> SetBranchStatus( "uj_pt", true );
//     t -> SetBranchAddress( "uj_pt", &uj_pt );
//     t -> SetBranchStatus( "uj_eta", true );
//     t -> SetBranchAddress( "uj_eta", &uj_eta );
//     t -> SetBranchStatus( "uj_phi", true );
//     t -> SetBranchAddress( "uj_phi", &uj_phi );
//     t -> SetBranchStatus( "uj_tj_dr", true );
//     t -> SetBranchAddress( "uj_tj_dr", &uj_tj_dr );
//     t -> SetBranchStatus( "uj_tj_id", true );
//     t -> SetBranchAddress( "uj_tj_id", &uj_tj_id );
    
//     std::vector< float > uj_e_acc {} , uj_pt_acc {}, uj_eta_acc {}, uj_phi_acc {}, uj_tj_dr_acc {}, uj_tj_id_acc {};
//     tout -> Branch( "uj_e", &uj_e_acc );
//     tout -> Branch( "uj_pt", &uj_pt_acc );
//     tout -> Branch( "uj_eta", &uj_eta_acc );
//     tout -> Branch( "uj_phi", &uj_phi_acc );
//     tout -> Branch( "uj_tj_dr", &uj_tj_dr_acc );
//     tout -> Branch( "uj_tj_id", &uj_tj_id_acc );

//     auto h1_tjet_pt = new TH1F( "h1_tjet_pt", "h1_tjet_pt", 100, 0, 100 );
//     auto h1_tjet_pt_w = new TH1F( "h1_tjet_pt_w", "h1_tjet_pt_w", 100, 0, 100 );

//     auto accept_event = [&]() -> bool
//     {
//         if ( cent < 0 || cent >= 100 ) return false;
//         if ( std::abs(zvrtx) > 100.0 ) return false;
//         return true;
//     };

    

//     return 0;
// }

int mergeA( const std::string & outfile         = "merged_march17_run31.root")
{
    const std::string indir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v2";
    const std::vector<std::string> infiles {
        "full_run31_mb_march17_matched.root",
        "full_run31_jet10_march17_matched.root",
        "full_run31_jet20_march17_matched.root",
        "full_run31_jet30_march17_matched.root"
    };
    const std::vector<double> weights {
        4.1970e+10 ,
        3.997e+06 , 
        6.218e+04 , 
        2.502e+03 
    };

    auto fout = new TFile( outfile.c_str(), "RECREATE" );
    auto tout = new TTree( "T", "T" );
    double weight = 1.0;
    float pt1 = 0.0;
    int sample_id = -1;
    std::vector< float > t_pt {};
    std::vector< float > t_eta {};
    std::vector< float > t_phi {};
    tout -> Branch( "w", &weight, "w/D" );
    tout -> Branch( "pt1", &pt1, "pt1/F" );
    tout -> Branch( "idx", &sample_id, "idx/I" );
    tout -> Branch( "tj_pt", &t_pt );
    tout -> Branch( "tj_eta", &t_eta );
    tout -> Branch( "tj_phi", &t_phi );

    
    for ( size_t i = 0; i < infiles.size(); ++i )
    {
        std::string infile = Form("%s/%s", indir.c_str(), infiles[i].c_str() );
        std::cout << "Processing file: " << infile << std::endl;
        sample_id = static_cast<int>(i);
        weight = 1.0;   

        int naccepted = 0;
        auto fin = TFile::Open( infile.c_str(), "READ" );
        if ( !fin || !fin->IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
        auto t = (TTree*)fin->Get("T");
        if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }

        float zvrtx = 0.0;
        int cent = 0;
        t -> SetBranchStatus( "zvrtx", true );
        t -> SetBranchAddress( "zvrtx", &zvrtx );
        t -> SetBranchStatus( "cent", true );
        t -> SetBranchAddress( "cent", &cent );

        std::vector< float > * tj_pt = 0;
        std::vector< float > * tj_eta = 0;
        std::vector< float > * tj_phi = 0;
        t -> SetBranchStatus( "tj_pt", true );
        t -> SetBranchAddress( "tj_pt", &tj_pt );
        t -> SetBranchStatus( "tj_eta", true );
        t -> SetBranchAddress( "tj_eta", &tj_eta );
        t -> SetBranchStatus( "tj_phi", true );
        t -> SetBranchAddress( "tj_phi", &tj_phi );


   
        for ( int i = 0; i < nentries; ++i )
        {
            t -> GetEntry(i);
        
            if ( std::abs(zvrtx) > 60.0 ) continue;

            // clear output vectors
            t_pt.clear();
            t_eta.clear();
            t_phi.clear();
            pt1 = -1.0;
            for ( size_t j = 0; j < tj_pt->size(); ++j )
            {
                if ( !AnaUtils::accept_jet_eta( tj_eta->at(j) , zvrtx , 0.3 ) ) continue;
                if ( tj_pt->at(j) > pt1 ) pt1 = tj_pt->at(j);
                t_pt.push_back( tj_pt->at(j) );
                t_eta.push_back( tj_eta->at(j) );
                t_phi.push_back( tj_phi->at(j) );
            }
            if ( t_pt.size() < 1 ) continue;
            naccepted++;
            tout -> Fill();
        }
        fin -> Close();
        std::cout << "Accepted " << naccepted << " events out of " << nentries << " total." << std::endl;
        std::cout << "Finished processing file: " << infile << std::endl;
    }

    std::cout << "Writing output file: " << outfile << std::endl;
    fout -> cd();
    tout -> Write();
    fout -> Close();
    std::cout << "Finished writing output file: " << outfile << std::endl;

    return 0;
}

int merge()
{
    mergeA( "merged_march17_run31.root" );
    auto fin = TFile::Open( "merged_march17_run31.root", "READ" );
    // const std::vector<double> weights {
    //     4.1970e+10 ,
    //     3.997e+06 * (2894431.0/3000000.0) ,
    //     6.218e+04 * (2873789.0/3000000.0) ,
    //     2.502e+03 * (2857143.0/3000000.0)
    // };
    const std::vector< double > t_pt_min = { -1 , 10, 20, 30, 40 };

    const std::vector< double > t_pt_max = { t_pt_min[1], t_pt_min[2] , t_pt_min[3], t_pt_min[4], 200 };
    // const std::vector< double > t_pt_max = { 200, }
    const std::vector< std::string > sample_names = { "mb", "jet10", "jet20", "jet30" };
    if ( !fin || !fin->IsOpen() ) { std::cerr << "Error: Could not open input file: " << "merged_march17_run31.root" << std::endl; return -1; }
    auto t = (TTree*)fin->Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << "merged_march17_run31.root" << std::endl; return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }
    t->SetBranchStatus( "*", false );

    auto h1_pt1 = new TH1D( "h1_pt1", "h1_pt1", 100,0,100 );
    auto h1_pt1_w = new TH1D( "h1_pt1_w", "h1_pt1_w", 100,0,100 );
    auto h1_tpt = new TH1D( "h1_tpt", "h1_tpt", 100,0,100 );
    auto h1_tpt_w = new TH1D( "h1_tpt_w", "h1_tpt_w", 100,0,100 );
    TH1D * h1_pt1s[4] {};
    TH1D * h1_tpts[4] {};
    TH1D * h1_pt1s_w[4] {};
    TH1D * h1_tpts_w[4] {};
    for ( size_t i = 0; i < sample_names.size(); ++i )
    {
        h1_pt1s[i] = new TH1D( Form("h1_pt1_%s", sample_names[i].c_str()), Form("h1_pt1_%s", sample_names[i].c_str()), 100,0,100 );
        h1_tpts[i] = new TH1D( Form("h1_tpt_%s", sample_names[i].c_str()), Form("h1_tpt_%s", sample_names[i].c_str()), 100,0,100 );
        h1_pt1s_w[i] = new TH1D( Form("h1_pt1_%s_w", sample_names[i].c_str()), Form("h1_pt1_%s_w", sample_names[i].c_str()), 100,0,100 );
        h1_tpts_w[i] = new TH1D( Form("h1_tpt_%s_w", sample_names[i].c_str()), Form("h1_tpt_%s_w", sample_names[i].c_str()), 100,0,100 );
    }
    float pt1 = 0.0;
    int sample_id = -1;
    std::vector< float > * t_pt  = 0;
    t -> SetBranchStatus( "pt1", true );
    t -> SetBranchAddress( "pt1", &pt1 );
    t -> SetBranchStatus( "idx", true );
    t -> SetBranchAddress( "idx", &sample_id );
    t -> SetBranchStatus( "tj_pt", true );
    t -> SetBranchAddress( "tj_pt", &t_pt );
    std::vector< float > naccepted( sample_names.size(), 0 );
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( sample_id < 0 || sample_id >= static_cast<int>(sample_names.size()) )
        {
            std::cerr << "Error: Sample ID out of range: " << sample_id << std::endl;
            continue;
        }
        if ( pt1 <= t_pt_min[sample_id] || pt1 > t_pt_max[sample_id] )
        {
            continue;
        }
        naccepted[sample_id]++;
    }
    std::cout << "Accepted events per sample:" << std::endl;
    for ( size_t i = 0; i < sample_names.size(); ++i )    {
        std::cout << "  " << sample_names[i] << ": " << naccepted[i] << std::endl;
    }
    // const std::vector<double> weights {
    //     4.1970e+10 * (naccepted[0]/10e6) ,
    //     3.997e+06 * (naccepted[1]/2894431.0) ,
    //     6.218e+04 * (naccepted[2]/2873789.0) ,
    //     2.502e+03 * (naccepted[3]/2857143.0)
    // };
    // const std::vector<double> weights { 4.1970e+10 , 3.997e+06 , 6.218e+04 , 2.502e+03 };
    const std::vector<double> weights { 4.1970e+10 , 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
    for ( int i = 0; i < nentries; ++i )
    {
        t -> GetEntry(i);
        if ( sample_id < 0 || sample_id >= static_cast<int>(weights.size()) )
        {
            std::cerr << "Error: Sample ID out of range: " << sample_id << std::endl;
            continue;
        }

        double w = weights[sample_id];
       
        h1_pt1s[sample_id] -> Fill( pt1 );
        h1_pt1s_w[sample_id] -> Fill( pt1, w );
        for ( size_t j = 0; j < t_pt->size(); ++j )
        {
            h1_tpts[sample_id] -> Fill( t_pt->at(j) );
            h1_tpts_w[sample_id] -> Fill( t_pt->at(j), w );
        }
        
        if ( pt1 <= t_pt_min[sample_id] || pt1 > t_pt_max[sample_id] )
        {
            continue;
        }
        
        h1_pt1 -> Fill( pt1 );
        h1_pt1_w -> Fill( pt1, w );
       

        for ( size_t j = 0; j < t_pt->size(); ++j )
        {
            h1_tpt -> Fill( t_pt->at(j) );
            h1_tpt_w -> Fill( t_pt->at(j), w );
        }
    }

    {
        // // calculate the slope after each peak until the t_pt_max value and print it to the console
        // TH1D * h1_tpt_slope[4] {};
        // TH1D * h1_tpt_slope_of_slope[4] {};

        // for ( size_t i = 0; i < sample_names.size(); ++i )
        // {
        //     h1_tpt_slope[i] = new TH1D( Form("h1_tpt_slope_%s", sample_names[i].c_str()), Form("h1_tpt_slope_%s", sample_names[i].c_str()), 100, 0, 100 );
        //     for ( int bin = 1; bin <= h1_tpts[i]->GetNbinsX() -1; ++bin )
        //     {
        //         int starting_bin = h1_tpts[i]->FindBin( t_pt_min[i] );
        
        //         // if ( h1_tpts[i]->GetBinCenter( bin ) < t_pt_min[i] )
        //         // {
        //         //     continue;
        //         // }
        //         double x1 = h1_tpts[i]->GetXaxis()->GetBinCenter( bin );
        //         double x2 = h1_tpts[i]->GetXaxis()->GetBinCenter( bin+1 );
        //         double y1 = h1_tpts[i]->GetBinContent( bin );
        //         double y2 = h1_tpts[i]->GetBinContent( bin+1 );
        //         if ( y1 > 0 && y2 > 0 )
        //         {
        //             double slope = -1.0*(y2 - y1) / (x2 - x1);
        //             h1_tpt_slope[i] -> SetBinContent( bin , slope );
        //             std::cout << "Sample: " << sample_names[i] << ", Bin: " << bin << ", x1: " << x1 << ", y1: " << y1 << ", x2: " << x2 << ", y2: " << y2 << ", Slope: " << slope << std::endl;
        //         }

        //     }
        //     h1_tpt_slope_of_slope[i] = new TH1D( Form("h1_tpt_slope_of_slope_%s", sample_names[i].c_str()), Form("h1_tpt_slope_of_slope_%s", sample_names[i].c_str()), 100, 0, 100 );
        //     for ( int bin = 1; bin <= h1_tpt_slope[i]->GetNbinsX() -1; ++bin )
        //     {
        //         int starting_bin = h1_tpt_slope[i]->FindBin( t_pt_min[i] );

        //         // if ( h1_tpt_slope[i]->GetBinCenter( bin + starting_bin - 10 ) < t_pt_min[i] )
        //         // {
        //             // continue;
        //         // }
        //         double x1 = h1_tpt_slope[i]->GetXaxis()->GetBinCenter( bin );
        //         double x2 = h1_tpt_slope[i]->GetXaxis()->GetBinCenter( bin+1 );
        //         double y1 = h1_tpt_slope[i]->GetBinContent( bin );
        //         double y2 = h1_tpt_slope[i]->GetBinContent( bin+1 );
        //         if ( y1 > 0 && y2 > 0 )
        //         {
        //             double slope_of_slope = -1.0*(y2 - y1) / (x2 - x1);
        //             h1_tpt_slope_of_slope[i] -> SetBinContent( bin, slope_of_slope );
        //             std::cout << "Sample: " << sample_names[i] << ", Bin: " << bin << ", x1: " << x1 << ", y1: " << y1 << ", x2: " << x2 << ", y2: " << y2 << ", Slope of Slope: " << slope_of_slope << std::endl;
        //         }   
        //     }
        // }
        // auto c_slope = new TCanvas( "c_slope", "c_slope", 1200, 1200 );
        // // c_slope -> SetLogy();
        // int colors[] = { kAzure-2, kRed, kBlue, kGreen+2 };
        // SetsPhenixStyle();
        // for ( size_t i = 1; i < sample_names.size(); ++i )
        // {      
        //     h1_tpt_slope[i] -> SetLineColor( colors[i] );
        //     h1_tpt_slope[i] -> SetMarkerColor( colors[i] );
        //     h1_tpt_slope[i] -> SetMarkerStyle( kFullCircle );
        //     h1_tpt_slope[i] -> SetMarkerSize( 1.5 );
        //     h1_tpt_slope[i] -> GetXaxis() -> SetTitle( "Truth jet pT" );
        //     h1_tpt_slope[i] -> GetYaxis() -> SetTitle( "Slope (weighted entries / pT)" );
        //     // h1_tpt_slope[i] -> GetYaxis() -> SetRangeUser( 1e-3, 1e3 );
        //     if ( i == 1 )
        //     {
        //         h1_tpt_slope[i] -> Draw();
        //     }
        //     else h1_tpt_slope[i] -> Draw("same");
        //     myText( 0.6, 0.85 - 0.05*i, colors[i], sample_names[i].c_str() );
        // }
        // c_slope -> SaveAs( "h1_tpt_slope_comparison.png" );
        // c_slope -> Clear();
        // for ( size_t i = 1; i < sample_names.size(); ++i )
        // {      
        //     h1_tpt_slope_of_slope[i] -> SetLineColor( colors[i] );
        //     h1_tpt_slope_of_slope[i] -> SetMarkerColor( colors[i] );
        //     h1_tpt_slope_of_slope[i] -> SetMarkerStyle( kFullCircle );
        //     h1_tpt_slope_of_slope[i] -> SetMarkerSize( 1.5 );
        //     h1_tpt_slope_of_slope[i] -> GetXaxis() -> SetTitle( "Truth jet pT" );
        //     h1_tpt_slope_of_slope[i] -> GetYaxis() -> SetTitle( "Slope of Slope (weighted entries / pT^2)" );
        //     // h1_tpt_slope_of_slope[i] -> GetYaxis() -> SetRangeUser( 1e-3, 1e3 );
        //     if ( i == 1 )
        //     {
        //         h1_tpt_slope_of_slope[i] -> Draw();
        //     }
        //     else h1_tpt_slope_of_slope[i] -> Draw("same");
        //     myText( 0.6, 0.85 - 0.05*i, colors[i], sample_names[i].c_str() );
        // }
        // c_slope -> SaveAs( "h1_tpt_slope_of_slope_comparison.png" );
        // c_slope -> Clear();
    }


    SetsPhenixStyle();
    int colors[] = { kAzure-2, kRed, kBlue, kGreen+2 };

    auto c = new TCanvas("c", "c", 1200, 1200);
    c -> SetLogy();
    h1_tpt_w -> SetLineColor( kBlack );
    h1_pt1_w -> SetLineColor( kBlack );
    h1_tpt_w -> SetMarkerColor( kBlack );
    h1_pt1_w -> SetMarkerColor( kBlack );
    h1_tpt_w -> SetMarkerStyle( kFullCircle );
    h1_tpt_w -> SetMarkerSize( 1.5 );
    h1_pt1_w -> SetMarkerStyle( kOpenSquare );
    h1_pt1_w -> SetMarkerSize( 1.5 );

    h1_tpt_w -> GetXaxis() -> SetTitle( "Truth jet pT" );
    h1_tpt_w -> GetYaxis() -> SetTitle( "Entries" );
    h1_tpt_w -> GetXaxis() -> SetRangeUser( 0, 75 );
    h1_tpt_w -> GetYaxis() -> SetRangeUser( 1e2, 1e15 );
    h1_tpt_w -> Draw();
    // h1_pt1_w -> Draw("same");
    // int colors[] = { kAzure-2, kRed, kBlue, kGreen+2 };
    myText( 0.6, 0.85, kBlack, "All samples" );
    for ( size_t i = 0; i < sample_names.size(); ++i )
    {   
        h1_tpts_w[i] -> SetLineColor( colors[i] );
        h1_pt1s_w[i] -> SetLineColor( colors[i] );
        h1_tpts_w[i] -> SetMarkerColor( colors[i] );
        h1_pt1s_w[i] -> SetMarkerColor( colors[i] );
        h1_tpts_w[i] -> SetMarkerStyle( kOpenSquare );
        h1_tpts_w[i] -> SetMarkerSize( 1.5 );
        h1_pt1s_w[i] -> SetMarkerStyle( kOpenSquare );
        h1_pt1s_w[i] -> SetMarkerSize( 1.5 );

        h1_tpts_w[i] -> Draw("same");
        myText( 0.6, 0.80 - 0.05*i, colors[i], sample_names[i].c_str() );
        // h1_pt1s_w[i] -> Draw("same");
    }
    // draw lines at the t_pt_min and t_pt_max values for each sample
    for ( size_t i = 0; i < sample_names.size(); ++i )
    {       
        TLine * l_min = new TLine( t_pt_min[i], 1e2, t_pt_min[i], 1e15 );
        l_min -> SetLineColor( colors[i] );
        l_min -> SetLineStyle( kDashed );
        l_min -> Draw("same");
        TLine * l_max = new TLine( t_pt_max[i], 1e2, t_pt_max[i], 1e15 );
        l_max -> SetLineColor( colors[i] );
        l_max -> SetLineStyle( kDashed );
        l_max -> Draw("same");
    }
    // find the peak of each distribution and draw a line there
    for ( size_t i = 0; i < sample_names.size(); ++i )
    {        
        int bin_max = h1_tpts_w[i]->GetMaximumBin();
        double t_pt_peak = h1_tpts_w[i]->GetXaxis()->GetBinCenter( bin_max );   
        TLine * l_peak = new TLine( t_pt_peak, 1e2, t_pt_peak, 1e15 );
        l_peak -> SetLineColor( colors[i] );
        l_peak -> SetLineStyle( kDotted );
        l_peak -> Draw("same");
        myText( 0.6, 0.80 - 0.05*i - 0.025, colors[i], Form("peak: %.1f - %.1f", h1_tpts_w[i]->GetXaxis()->GetBinLowEdge(bin_max), h1_tpts_w[i]->GetXaxis()->GetBinUpEdge(bin_max) ) );
    }
    c -> SaveAs( "h1_tpt_w_comparison.png" );
    c ->Clear();



    h1_pt1 -> GetXaxis() -> SetTitle( "h1_pt1" );
    c -> SaveAs( "h1_pt1.png" );
    h1_pt1_w -> GetXaxis() -> SetTitle( "h1_pt1_w" );
    h1_pt1_w -> Draw();
    c -> SaveAs( "h1_pt1_w.png" );
    h1_tpt -> GetXaxis() -> SetTitle( "h1_tpt" );
    h1_tpt -> Draw();
    c -> SaveAs( "h1_tpt.png" );
    h1_tpt_w -> GetXaxis() -> SetTitle( "h1_tpt_w" );
    h1_tpt_w -> Draw();
    c -> SaveAs( "h1_tpt_w.png" );

    auto fout = new TFile( "merged_march17_run31_merged.root", "RECREATE" );
    fout -> cd();
    h1_pt1 -> Write();
    h1_pt1_w -> Write();
    h1_tpt -> Write();
    h1_tpt_w -> Write();
    for ( size_t i = 0; i < sample_names.size(); ++i )
    {
        h1_pt1s[i] -> Write();
        h1_tpts[i] -> Write();
    }
    fout -> Close();
    return 0;


}


// int merge(
//     const std::string & indir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/rootfiles_v2",
//     const std::string & outdir = "/sphenix/user/tmengel/PPG14/macros/truthjet/fun4all_sim/merged_v2",
//     const int run_number = 31,
//     const std::string & sample = "march17"
// )
// {
//     std::cout << "Merging files for run " << run_number << ", sample " << sample << std::endl;
//     gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
//     std::string outdir_samp = Form("%s/run%d_%s", outdir.c_str(), run_number, sample.c_str());
//     gSystem -> Exec( Form("mkdir -p %s", outdir_samp.c_str()) );

//     std::vector< std::string > jetfiles {};
//     for ( const auto & jetsample : { "jet10", "jet20", "jet30" } )
//     {
//         std::string infile = Form("%s/full_run%d_%s_%s.root", indir.c_str(), run_number, jetsample, sample.c_str());
//         std::string outfile = Form("%s/run%d_%s_%s.root", outdir_samp.c_str(), run_number, jetsample, sample.c_str());
//         int ret = proc_file( infile, outfile, jetsample );
//         if ( ret != 0 )
//         {
//             std::cerr << "Error processing file: " << infile << std::endl;
//             return ret;
//         }
//         jetfiles.push_back( outfile );
//     }
//     // mb 
//     std::string infile = Form("%s/full_run%d_mb_%s.root", indir.c_str(), run_number, sample.c_str());
//     std::string outfile = Form("%s/run%d_mb_%s.root", outdir.c_str(), run_number, sample.c_str());
//     int ret = proc_file( infile, outfile, "" );
//     if ( ret != 0 )
//     {
//         std::cerr << "Error processing file: " << infile << std::endl;
//         return ret;
//     }


//     // hadd the jet files together
//     std::string hadd_cmd = Form("hadd -k -f %s/run%d_%s_jets.root %s/run%d_jet*%s.root", outdir.c_str(), run_number, sample.c_str(), outdir_samp.c_str(), run_number, sample.c_str());
//     std::cout << "Running hadd command: " << hadd_cmd << std::endl;
//     gSystem -> Exec( hadd_cmd.c_str() );
//     return 0;
    
// }


#endif // __MERGE_C__