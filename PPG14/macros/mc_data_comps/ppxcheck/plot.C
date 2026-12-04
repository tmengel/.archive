#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 25.0;
const float PT2_THRES = 8.0;
const std::string & SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}}#kern[0.1]{#it{Internal}}";
const std::string & DATATAG = "p+p#kern[0.1]{#sqrt{#it{s}}} = 200 GeV";
const std::string & PT1TAG = Form("#it{p}_{T,1} #geq %.1f GeV", PT1_THRES);
const std::string & PT2TAG = Form("#it{p}_{T,assoc.} #geq%.1f GeV", PT2_THRES);


const int colors[] = { kBlack, kRed+2, kAzure - 2, kMagenta, kCyan+1 };
const int markers[] = { 20, 21, 22, 23, 24, 25 };
void myText( double x, double y, int color, const char * text, float size = 0.04 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

int sim()
{

    std::string indir ="/sphenix/user/dlis/Projects/jet/skimmer/";
    std::vector< std::string > infiles = {
        Form("%s/TREE_JET_SKIM_r04_v11_12_ana509_MDC2-00000028.root", indir.c_str() ),
        Form("%s/TREE_JET_SKIM_r04_v11_20_ana509_MDC2-00000028.root", indir.c_str() ),
        Form("%s/TREE_JET_SKIM_r04_v11_30_ana509_MDC2-00000028.root", indir.c_str() ),
    };
    const std::vector<double> weights { 3.218e+06 , 6.2623e+04 , 2.5298e+03 };
    const std::vector< double > t_pt_min = { 10, 20, 30 };
    const std::vector< double > t_pt_max = { 20, 30, 200 };
    const std::vector< double > r_pt_min = { -1, -1, -1 };
    const std::vector< double > r_pt_max = { 200, 200, 200 };
    
    float zvrtx = 0;
    double weight = 1.0;
    auto fout = new TFile( "sim.root", "RECREATE" );
    auto tout = new TTree("T","T");
    std::vector< float > jet_pt_acc {};
    std::vector< float > jet_pt_calib_acc {};
    std::vector< float > jet_eta_acc {};
    std::vector< float > jet_phi_acc {};
    std::vector< float > tjet_pt_acc{};
    std::vector< float > tjet_eta_acc{};
    std::vector< float > tjet_phi_acc{};
    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "jet_pt", &jet_pt_acc );
    tout -> Branch( "jet_pt_calib", &jet_pt_calib_acc );
    tout -> Branch( "jet_eta", &jet_eta_acc );
    tout -> Branch( "jet_phi", &jet_phi_acc );
    tout -> Branch( "tjet_pt", &tjet_pt_acc );
    tout -> Branch( "tjet_eta", &tjet_eta_acc );
    tout -> Branch( "tjet_phi", &tjet_phi_acc );

    TH1D * h1_pt = new TH1D( "h1_pt", "h1_pt", 100, 0, 100 );
    for ( size_t i = 0; i < infiles.size(); ++i )
    {
        const std::string & infile = infiles[i];
        auto fin = TFile::Open( infile.c_str(), "READ" );
        if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open file: " << infile << std::endl; continue; }
        auto t = (TTree*)fin -> Get("ttree");
        if ( !t ) { std::cerr << "Error: Could not find TTree in file: " << infile << std::endl; continue; }
        int nentries = t -> GetEntries();
        if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree in file: " << infile << std::endl; continue; }
        t -> SetBranchStatus("*", false); // disable all branches

        double this_weight = weights[i];
        double this_t_pt_min = t_pt_min[i];
        double this_t_pt_max = t_pt_max[i];

        std::vector<float> * tjet_pt = nullptr;
        std::vector<float> * tjet_eta = nullptr;
        std::vector<float> * tjet_phi = nullptr;
        std::vector<float> * rjet_pt = nullptr;
        std::vector<float> * rjet_pt_calib = nullptr;
        std::vector<float> * rjet_e = nullptr;
        std::vector<float> * rjet_eta = nullptr;
        std::vector<float> * rjet_phi = nullptr;
        std::vector<float> * rjet_eta_det = nullptr;

        t -> SetBranchStatus("mbd_vertex_z", true);
        t -> SetBranchStatus("truth_jet_pt_4", true);
        t -> SetBranchStatus("truth_jet_eta_4", true);
        t -> SetBranchStatus("truth_jet_phi_4", true);
        t -> SetBranchStatus("jet_pt_4", true);
        t -> SetBranchStatus("jet_pt_calib_4", true);
        t -> SetBranchStatus("jet_eta_4", true);
        t -> SetBranchStatus("jet_phi_4", true);
        t -> SetBranchStatus("jet_eta_det_4", true);
        t -> SetBranchStatus("jet_e_4", true);
        t -> SetBranchAddress("mbd_vertex_z", &zvrtx);
        t -> SetBranchAddress("truth_jet_pt_4", &tjet_pt);
        t -> SetBranchAddress("truth_jet_eta_4", &tjet_eta);
        t -> SetBranchAddress("truth_jet_phi_4", &tjet_phi);
        t -> SetBranchAddress("jet_pt_4", &rjet_pt);
        t -> SetBranchAddress("jet_pt_calib_4", &rjet_pt_calib);
        t -> SetBranchAddress("jet_eta_4", &rjet_eta); 
        t -> SetBranchAddress("jet_phi_4", &rjet_phi);
        t -> SetBranchAddress("jet_eta_det_4", &rjet_eta_det);
        t -> SetBranchAddress("jet_e_4", &rjet_e);

    
        // loop over entries
        for ( int ientry = 0; ientry < nentries; ++ientry )
        {
            t -> GetEntry(ientry);
            if ( ientry % (nentries / 10) == 0 || ientry == 0 || ientry == nentries - 1 ) std::cout << "Processing entry " << ientry << "/" << nentries << " in file number " << i << std::endl;

            if (std::abs(zvrtx) > 60) continue; // apply zvrtx cut
            // clear
            jet_pt_acc.clear();
            jet_pt_calib_acc.clear();
            jet_eta_acc.clear();
            jet_phi_acc.clear();
            tjet_pt_acc.clear();
            tjet_eta_acc.clear();
            tjet_phi_acc.clear();   
            
            float tpt1 = -1;
            for ( size_t itj = 0; itj < tjet_pt -> size(); ++itj )
            {
                float this_t_pt = tjet_pt -> at(itj);
                if ( this_t_pt > tpt1 ) tpt1 = this_t_pt;
            }
            if ( tpt1 < this_t_pt_min|| tpt1 >= this_t_pt_max ) continue; // apply leading truth jet pt cut

            int n_acc_tjets = 0;
            for ( size_t itj = 0; itj < tjet_pt -> size(); ++itj )
            {
                float this_t_pt = tjet_pt -> at(itj);
                float this_t_eta = tjet_eta -> at(itj);
                float this_t_phi = tjet_phi -> at(itj);
                int ijet_matched = -1;
                float dr_min = 0.3;
                for ( size_t irj = 0; irj < rjet_pt -> size(); ++irj )
                {
                    if ( rjet_pt -> at(irj) < 5.0 ) continue; // apply reco jet pt cut
                    if ( std::abs(rjet_eta_det -> at(irj)) > 1.1 - 0.4 ) continue; // apply reco jet eta cut (accounting for jet radius)
                    if ( rjet_e -> at(irj) <= 0 ) continue; // apply reco jet energy cut

                    float dr = AnaUtils::calc_dr( this_t_eta, this_t_phi, rjet_eta -> at(irj), rjet_phi -> at(irj) );
                    if ( dr < dr_min )
                    {
                        dr_min = dr;
                        ijet_matched = irj;
                    }
                }
                if ( ijet_matched >= 0 )
                {
                    n_acc_tjets++;
                    jet_pt_acc.push_back( rjet_pt -> at(ijet_matched) );
                    jet_pt_calib_acc.push_back( rjet_pt_calib -> at(ijet_matched) );
                    jet_eta_acc.push_back( rjet_eta -> at(ijet_matched) );
                    jet_phi_acc.push_back( rjet_phi -> at(ijet_matched) );
                    tjet_pt_acc.push_back( this_t_pt );
                    tjet_eta_acc.push_back( this_t_eta );
                    tjet_phi_acc.push_back( this_t_phi );
                    h1_pt -> Fill( rjet_pt_calib -> at(ijet_matched), this_weight );
                }
            }

            if ( n_acc_tjets < 1 ) continue; // require at least one matched tjet
            weight = this_weight;
            tout -> Fill();
        } // end loop over entries
        std::cout << "Finished processing file: " << infile << std::endl;
        fin -> Close();
        std::cout << "Saved output for file: " << infile << std::endl;
    }
    
    std::cout << "Finished processing all files. Now saving output..." << std::endl;
    fout -> cd();
    tout -> Write();
    h1_pt -> Write();
    fout -> Close();
    std::cout << "All done. Output saved to sim.root" << std::endl;

        
    return 0;

}

int dat()
{

    float zvrtx = 0;
    double weight = 1.0;
    auto fout = new TFile( "data.root", "RECREATE" );
    auto tout = new TTree("T","T");
    std::vector< float > jet_pt_acc {};
    std::vector< float > jet_pt_calib_acc {};
    std::vector< float > jet_eta_acc {};
    std::vector< float > jet_phi_acc {};
    tout -> Branch( "weight", &weight, "weight/D" );
    tout -> Branch( "zvrtx", &zvrtx, "zvrtx/F" );
    tout -> Branch( "jet_pt", &jet_pt_acc );
    tout -> Branch( "jet_pt_calib", &jet_pt_calib_acc );
    tout -> Branch( "jet_eta", &jet_eta_acc );
    tout -> Branch( "jet_phi", &jet_phi_acc );

    auto fin = new TFile( "/sphenix/user/dlis/Projects/jet/skimmer/TREE_DIJET_SKIM_r04_v8_7_ana533_2025p007_v001_gl10-alltime.root", "READ" );
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open file." << std::endl; return -1; }
    auto t = (TTree*)fin -> Get("ttree");
    if ( !t ) { std::cerr << "Error: Could not find TTree." << std::endl; return -1; }

    t -> SetBranchStatus("*", false); // disable all branches
    std::vector<float> * jet_pt = nullptr;
    std::vector<float> * jet_pt_calib = nullptr;
    std::vector<float> * jet_eta = nullptr;
    std::vector<float> * jet_phi = nullptr;
    std::vector<float> * jet_eta_det = nullptr;
    std::vector<float> * jet_e = nullptr;
    std::vector<float> * jet_time = nullptr;
    double calib_lead_time = 0;
    double calib_delta_time = 0;
    double calib_mbd_time = 0;
    t -> SetBranchStatus("mbd_vertex_z", true);
    t -> SetBranchStatus("calib_lead_time", true);
    t -> SetBranchStatus("calib_delta_time", true);
    t -> SetBranchStatus("calib_mbd_time", true);
    t -> SetBranchStatus("jet_pt_4", true);
    t -> SetBranchStatus("jet_pt_calib_4", true);
    t -> SetBranchStatus("jet_eta_4", true);
    t -> SetBranchStatus("jet_phi_4", true);
    t -> SetBranchStatus("jet_eta_det_4", true);
    t -> SetBranchStatus("jet_e_4", true);
    t -> SetBranchAddress("mbd_vertex_z", &zvrtx);
    t -> SetBranchAddress("calib_lead_time", &calib_lead_time);
    t -> SetBranchAddress("calib_delta_time", &calib_delta_time);
    t -> SetBranchAddress("calib_mbd_time", &calib_mbd_time);
    t -> SetBranchAddress("jet_pt_4", &jet_pt);
    t -> SetBranchAddress("jet_pt_calib_4", &jet_pt_calib);
    t -> SetBranchAddress("jet_eta_4", &jet_eta);
    t -> SetBranchAddress("jet_phi_4", &jet_phi);
    t -> SetBranchAddress("jet_eta_det_4", &jet_eta_det);
    t -> SetBranchAddress("jet_e_4", &jet_e);

    TH1D * h1_pt = new TH1D( "h1_pt", "h1_pt", 100, 0, 100 );
    for ( int ientry = 0; ientry < t -> GetEntries(); ++ientry )
    {
        t -> GetEntry(ientry);
        if ( ientry % (t -> GetEntries() / 10) == 0 || ientry == 0 || ientry == t -> GetEntries() - 1 ) std::cout << "Processing entry " << ientry << "/" << t -> GetEntries() << std::endl;

        if (std::abs(zvrtx) > 60) continue; // apply zvrtx cut
        if ( fabs(calib_lead_time) >= 6 || fabs(calib_lead_time - calib_delta_time) >= 3 ) continue; // apply timing cuts
        // clear
        jet_pt_acc.clear();
        jet_pt_calib_acc.clear();
        jet_eta_acc.clear();
        jet_phi_acc.clear();
        for ( size_t ijet = 0; ijet < jet_pt -> size(); ++ijet )
        {
            if ( jet_pt -> at(ijet) < 5.0 ) continue; // apply reco jet pt cut
            if ( std::abs(jet_eta_det -> at(ijet)) > 1.1 - 0.4 ) continue; // apply reco jet eta cut (accounting for jet radius)
            if ( jet_e -> at(ijet) <= 0 ) continue; // apply reco jet energy cut

            jet_pt_acc.push_back( jet_pt -> at(ijet) );
            jet_pt_calib_acc.push_back( jet_pt_calib -> at(ijet) );
            jet_eta_acc.push_back( jet_eta -> at(ijet) );
            jet_phi_acc.push_back( jet_phi -> at(ijet) );
            h1_pt -> Fill( jet_pt_calib -> at(ijet) );

        }
        if ( jet_pt_acc.size() < 1 ) continue; // require at least one
        weight = 1.0;
        tout -> Fill();
    }
    std::cout << "Finished processing data file." << std::endl;
    fout -> cd();
    tout -> Write();
    h1_pt -> Write();
    fout -> Close();
    fin -> Close();
    std::cout << "All done. Output saved to data.root" << std::endl;
    return 0;
}

int plot()
{
    if ( false ) sim();
    if ( false ) dat();

    auto fin_sim = TFile::Open( "sim.root", "READ" );
    if ( !fin_sim || !fin_sim -> IsOpen() ) { std::cerr << "Error: Could not open sim file." << std::endl; return -1; }
    auto t_sim = (TTree*)fin_sim -> Get("T");
    if ( !t_sim ) { std::cerr << "Error: Could not find TTree in sim file." << std::endl; return -1; }
    auto fin_dat = TFile::Open( "data.root", "READ" );
    if ( !fin_dat || !fin_dat -> IsOpen() ) { std::cerr << "Error: Could not open data file." << std::endl; return -1; }
    auto t_dat = (TTree*)fin_dat -> Get("T");
    if ( !t_dat ) { std::cerr << "Error: Could not find TTree in data file." << std::endl; return -1; }

    float zvrtx_sim = 0;
    double weight_sim = 1.0;
    std::vector<float> * jet_pt_sim = nullptr;
    std::vector<float> * jet_pt_calib_sim = nullptr;
    std::vector<float> * jet_eta_sim = nullptr;
    std::vector<float> * jet_phi_sim = nullptr;
    std::vector<float> * tjet_pt_sim = nullptr;
    std::vector<float> * tjet_eta_sim = nullptr;
    std::vector<float> * tjet_phi_sim = nullptr;
    t_sim -> SetBranchAddress("zvrtx", &zvrtx_sim);
    t_sim -> SetBranchAddress("weight", &weight_sim);
    t_sim -> SetBranchAddress("jet_pt_calib", &jet_pt_sim);
    // t_sim -> SetBranchAddress("jet_pt_calib", &jet_pt_calib/_sim);
    t_sim -> SetBranchAddress("jet_eta", &jet_eta_sim);
    t_sim -> SetBranchAddress("jet_phi", &jet_phi_sim);
    t_sim -> SetBranchAddress("tjet_pt", &tjet_pt_sim);
    t_sim -> SetBranchAddress("tjet_eta", &tjet_eta_sim);
    t_sim -> SetBranchAddress("tjet_phi", &tjet_phi_sim);

    TH1D * h1_dphi_sim = new TH1D( "h1_dphi_sim", "h1_dphi_sim", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_tjet_sim = new TH1D( "h1_dphi_tjet_sim", "h1_dphi_tjet_sim", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_sim_deta = new TH1D( "h1_dphi_sim_deta", "h1_dphi_sim_deta", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_tjet_sim_deta = new TH1D( "h1_dphi_tjet_sim_deta", "h1_dphi_tjet_sim_deta", 32, 0, TMath::Pi() );
    TH1D * h1_pt1 = new TH1D( "h1_pt1", "h1_pt1", 100, 0, 100 );
    for ( int ientry = 0; ientry < t_sim -> GetEntries(); ++ientry )
    {
        t_sim -> GetEntry(ientry);
        if ( ientry % (t_sim -> GetEntries() / 10) == 0 || ientry == 0 || ientry == t_sim -> GetEntries() - 1 ) std::cout << "Processing sim entry " << ientry << "/" << t_sim -> GetEntries() << std::endl;
        int pt1_idx = -1;
        float pt1 = -1;
        // loop reco 
        for ( size_t ijet = 0; ijet < jet_pt_sim -> size(); ++ijet )
        {
            if ( jet_pt_sim -> at(ijet) > pt1 )
            {
                pt1 = jet_pt_sim -> at(ijet);
                pt1_idx = ijet;
            }
        }
        if ( pt1 < PT1_THRES ) continue; // apply leading jet pt cut

        h1_pt1 -> Fill( pt1, weight_sim );
        //reloop to find associated jet
        for ( size_t ijet = 0; ijet < jet_pt_sim -> size(); ++ijet )
        {
            if ( ijet == (size_t)pt1_idx ) continue;
            if ( jet_pt_sim -> at(ijet) < PT2_THRES ) continue;

            float dphi = AnaUtils::dphi_wrap( jet_phi_sim -> at(ijet), jet_phi_sim -> at(pt1_idx) );
            float deta =  AnaUtils::deta_abs( jet_eta_sim -> at(ijet), jet_eta_sim -> at(pt1_idx) );
            float dphi_truth = AnaUtils::dphi_wrap( tjet_phi_sim -> at(ijet), tjet_phi_sim -> at(pt1_idx) );

            if (dphi == 0 && deta == 0)
            {
                std::cout << "Two jets with same phi found in sim entry " << ientry << "pt lead: " << pt1 << " pt assoc: " << jet_pt_sim -> at(ijet) << std::endl;
                continue; // skip self-correlations (can happen if only one jet above pt cut)
            }
            h1_dphi_sim -> Fill( dphi, weight_sim );
            h1_dphi_tjet_sim -> Fill( dphi_truth, weight_sim );
            if ( deta > 0.8 ) 
            {
                h1_dphi_sim_deta -> Fill( dphi, weight_sim );
                h1_dphi_tjet_sim_deta -> Fill( dphi_truth, weight_sim );
            }
            
        }

    }
    

    float zvrtx_dat = 0;
    std::vector<float> * jet_pt_dat = nullptr;
    std::vector<float> * jet_pt_calib_dat = nullptr;
    std::vector<float> * jet_eta_dat = nullptr;
    std::vector<float> * jet_phi_dat = nullptr;
    t_dat -> SetBranchAddress("zvrtx", &zvrtx_dat);
    t_dat -> SetBranchAddress("jet_pt_calib", &jet_pt_dat);
    // t_dat -> SetBranchAddress("jet_pt_calib", &jet_pt_calib_dat);
    t_dat -> SetBranchAddress("jet_eta", &jet_eta_dat);
    t_dat -> SetBranchAddress("jet_phi", &jet_phi_dat);
    TH1D * h1_dphi_reco_dat = new TH1D( "h1_dphi_reco_dat", "h1_dphi_reco_dat", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_reco_dat_deta = new TH1D( "h1_dphi_reco_dat_deta", "h1_dphi_reco_dat_deta", 32, 0, TMath::Pi() );
    TH1D * h1_pt1_dat = new TH1D( "h1_pt1_dat", "h1_pt1_dat", 100, 0, 100 );
    for ( int ientry = 0; ientry < t_dat -> GetEntries(); ++ientry )
    {
        t_dat -> GetEntry(ientry);
        if ( ientry % (t_dat -> GetEntries() / 10) == 0 || ientry == 0 || ientry == t_dat -> GetEntries() - 1 ) std::cout << "Processing data entry " << ientry << "/" << t_dat -> GetEntries() << std::endl;
        int pt1_idx = -1;
        float pt1 = -1;
        // loop reco
        for ( size_t ijet = 0; ijet < jet_pt_dat -> size(); ++ijet )
        {
            if ( jet_pt_dat -> at(ijet) > pt1 )
            {
                pt1 = jet_pt_dat -> at(ijet);
                pt1_idx = ijet;
            }
        }
        if ( pt1 < PT1_THRES ) continue; // apply leading jet pt cut
        h1_pt1_dat -> Fill( pt1 );
        //reloop to find associated jet
        for ( size_t ijet = 0; ijet < jet_pt_dat -> size(); ++ijet )
        {
            if ( ijet == (size_t)pt1_idx ) continue;
            if ( jet_pt_dat -> at(ijet) < PT2_THRES ) continue;
            
            float dphi = AnaUtils::dphi_wrap( jet_phi_dat -> at(ijet), jet_phi_dat -> at(pt1_idx) );
            float deta =  AnaUtils::deta_abs( jet_eta_dat -> at(ijet), jet_eta_dat -> at(pt1_idx) );
            // if (dphi == 0) continue; // skip self-correlations (can happen if only one jet above pt cut)
            h1_dphi_reco_dat -> Fill( dphi );
            if ( deta > 0.8 )            {
                h1_dphi_reco_dat_deta -> Fill( dphi );
            }
        }
    }




    SetsPhenixStyle();

    bool do_ratio = true;
    TCanvas * c  = new TCanvas( "c", "c", 1200,800 );
    gPad -> SetRightMargin( 0.05 );
    c -> cd();
    // gPad -> SetLogy();

    gPad -> SetRightMargin( 0.05 );
    gPad -> SetLeftMargin( 0.15 );
    gPad -> SetBottomMargin( 0.15 );
    gPad -> SetTopMargin( 0.05 );
    h1_dphi_sim -> SetLineColor( colors[0] );
    h1_dphi_sim -> SetMarkerColor( colors[0] );
    h1_dphi_sim -> SetMarkerStyle( markers[0] );
    h1_dphi_sim -> Scale( 1.0 / h1_pt1 -> Integral() , "width" );
    h1_dphi_tjet_sim -> SetLineColor( colors[1] );
    h1_dphi_tjet_sim -> SetMarkerColor( colors[1] );
    h1_dphi_tjet_sim -> SetMarkerStyle( markers[1] );
    h1_dphi_tjet_sim -> Scale( 1.0 / h1_pt1 -> Integral() , "width" );
    h1_dphi_reco_dat -> SetLineColor( colors[2] );
    h1_dphi_reco_dat -> SetMarkerColor( colors[2] );
    h1_dphi_reco_dat -> SetMarkerStyle( markers[2] );
    h1_dphi_reco_dat -> Scale( 1.0 / h1_pt1_dat -> Integral() , "width" );
    h1_dphi_sim -> GetXaxis() -> SetTitle( "#Delta#varphi" );
    h1_dphi_sim -> GetYaxis() -> SetTitle( "1/N_{trig} dN/d#Delta#varphi" );
    h1_dphi_sim -> GetYaxis() -> SetTitleOffset( 1.1 );
    h1_dphi_sim -> GetXaxis() -> SetTitleOffset( 0.9 );
    h1_dphi_sim -> GetYaxis() -> SetRangeUser( 0, h1_dphi_sim -> GetMaximum()*1.2 );
    h1_dphi_sim -> Draw("hist");
    h1_dphi_sim -> GetYaxis() -> SetRangeUser( 0.0001, 0.05 );
    h1_dphi_tjet_sim -> Draw("hist same");
    h1_dphi_reco_dat -> Draw("same");
    myText( 0.25, 0.85, colors[0], SPHENIXTAG.c_str() );
    myText( 0.25, 0.80, colors[0], DATATAG.c_str() );
    myText( 0.25, 0.75, colors[0], PT1TAG.c_str() );
    myText( 0.25, 0.70, colors[0], PT2TAG.c_str() );
    myText( 0.6, 0.85, colors[0], "Reco Truth-matched jets" );
    myText( 0.6, 0.80, colors[1], "Sim Truth-matched jets" );
    myText( 0.6, 0.75, colors[2], "Data" );
    c->Print( "dphi_comparison.pdf" );

    // same thing for deta
    {
        TCanvas * c2  = new TCanvas( "c2", "c2", 1200,800 );
        gPad -> SetRightMargin( 0.05 );
        c2 -> cd();
        // gPad -> SetLogy();

        gPad -> SetRightMargin( 0.05 );
        gPad -> SetLeftMargin( 0.15 );
        gPad -> SetBottomMargin( 0.15 );
        gPad -> SetTopMargin( 0.05 );
        h1_dphi_sim_deta -> SetLineColor( colors[0] );
        h1_dphi_sim_deta -> SetMarkerColor( colors[0] );
        h1_dphi_sim_deta -> SetMarkerStyle( markers[0] );
        h1_dphi_sim_deta -> Scale( 1.0 / h1_pt1 -> Integral() , "width" );
        h1_dphi_tjet_sim_deta -> SetLineColor( colors[1] );
        h1_dphi_tjet_sim_deta -> SetMarkerColor( colors[1] );
        h1_dphi_tjet_sim_deta -> SetMarkerStyle( markers[1] );
        h1_dphi_tjet_sim_deta -> Scale( 1.0 / h1_pt1 -> Integral() , "width" );
        h1_dphi_reco_dat_deta -> SetLineColor( colors[2] );
        h1_dphi_reco_dat_deta -> SetMarkerColor( colors[2] );
        h1_dphi_reco_dat_deta -> SetMarkerStyle( markers[2] );
        h1_dphi_reco_dat_deta -> Scale( 1.0 / h1_pt1_dat -> Integral() , "width" );
        h1_dphi_sim_deta -> GetXaxis() -> SetTitle( "#Delta#varphi" );
        h1_dphi_sim_deta -> GetYaxis() -> SetTitle( "1/N_{trig} dN/d#Delta#varphi" );
        h1_dphi_sim_deta -> GetYaxis() -> SetTitleOffset( 1.1 );
        h1_dphi_sim_deta -> GetXaxis() -> SetTitleOffset( 0.9 );
        h1_dphi_sim_deta -> GetYaxis() -> SetRangeUser( 0, h1_dphi_sim_deta -> GetMaximum()*1.2 );
        h1_dphi_sim_deta -> Draw("hist");
        h1_dphi_sim_deta -> GetYaxis() -> SetRangeUser( 0.0001, 0.005 );
        h1_dphi_tjet_sim_deta -> Draw("hist same");
        h1_dphi_reco_dat_deta -> Draw("same");
        myText( 0.25, 0.85, colors[0], SPHENIXTAG.c_str() );
        myText( 0.25, 0.80, colors[0], DATATAG.c_str() );
        myText( 0.25, 0.75, colors[0], PT1TAG.c_str() );
        myText( 0.25, 0.70, colors[0], PT2TAG.c_str() );
        myText( 0.65, 0.85, colors[0], "Reco jets" );
        myText( 0.65, 0.80, colors[1], "Truth jets" );
        myText( 0.65, 0.75, colors[2], "Data" );
        c2->Print( "dphi_comparison_deta.pdf" );
    }


    std::cout << "Finished processing all entries. Now saving output..." << std::endl;
    auto fout = new TFile( "results.root", "RECREATE" );
    fout -> cd();
    h1_dphi_sim -> Write();
    h1_dphi_tjet_sim -> Write();
    h1_dphi_sim_deta -> Write();
    h1_dphi_tjet_sim_deta -> Write();
    h1_dphi_reco_dat -> Write();
    h1_dphi_reco_dat_deta -> Write();
    h1_pt1 -> Write();
    h1_pt1_dat -> Write();
    fout -> Close();
    std::cout << "All done. Output saved to results.root" << std::endl;
    fin_sim -> Close();
    fin_dat -> Close();








    return 0;

}