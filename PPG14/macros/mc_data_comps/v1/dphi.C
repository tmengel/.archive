#ifndef __DPHI_C__
#define __DPHI_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 25.0;
const float PT2_THRES = 8.0;

const double CENT_BINS[] = { 0, 10, 30, 50, 100 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;

void myText( double x, double y, int color, const char * text, float size = 0.04 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}


int proc_file_dphi(
    const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/rootfiles/cent_0_10/dr_04_grl_v4_pt1_25gev_cent0_10.root",
    const std::string & outfile = "dphi_test.root"
)
{
    std::cout << "Processing file: " << infile << std::endl;
    auto fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }
    auto t = (TTree*)fin -> Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }

    TH1D * h1_cent = nullptr;
    TH1D * h1_sumeT = nullptr;
    TH1D * h1_weights_org = nullptr;

    double weight = 1.0;
    int cent = -1;
    float zvrtx = -999;
    float sum_eT_all = 0;
    float sumeT = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_unsub_pT = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_eta = 0;

    // sim only branches
    double weight_samp = 1.0;
    std::vector< int >   * jet_tj_id_acc = 0;
    std::vector< float > * tjet_pT = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;
    std::vector< int > * tjet_near_rjet_id = 0;
    bool is_sim = false;

    t -> SetBranchAddress("weight", &weight);
    t -> SetBranchAddress("cent", &cent);
    t -> SetBranchAddress("zvrtx", &zvrtx);
    t -> SetBranchAddress("sum_eT_all", &sum_eT_all);
    t -> SetBranchAddress("sumeT", &sumeT);
    t -> SetBranchAddress("jet_pT", &jet_pT);
    t -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);
    t -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
    t -> SetBranchAddress("jet_E", &jet_E);
    t -> SetBranchAddress("jet_phi", &jet_phi);
    t -> SetBranchAddress("jet_eta", &jet_eta);
    {
        std::string cent_hist = "h1_cent_data";
        std::string sumeT_hist = "h1_sumeT_data";
        
        if ( t -> GetBranchStatus("tjet_pt") ) // check if sim branches exist
        {
            is_sim = true;
            t -> SetBranchAddress("weight_samp", &weight_samp);
            // t -> SetBranchAddress("jet_tj_id_acc", &jet_tj_id_acc);
            t -> SetBranchAddress("tjet_pt", &tjet_pT);
            t -> SetBranchAddress("tjet_eta", &tjet_eta);
            t -> SetBranchAddress("tjet_phi", &tjet_phi);
            t -> SetBranchAddress("tjet_near_rjet_id", &tjet_near_rjet_id);
            cent_hist = "h1_cent_sim";
            sumeT_hist = "h1_sumeT_sim";
            h1_cent = (TH1D*)fin -> Get( cent_hist.c_str() );
            h1_sumeT = (TH1D*)fin -> Get( sumeT_hist.c_str() );
            h1_weights_org = (TH1D*)fin -> Get( "h1_weights" );
            if ( !h1_cent || !h1_sumeT || !h1_weights_org ) { std::cerr << "Error: Could not find histograms in sim file: " << infile << std::endl; return -1; }
            h1_cent -> SetDirectory(0);
            h1_sumeT -> SetDirectory(0);
            h1_weights_org -> SetDirectory(0);
            std::cout << "Sim file detected. Loaded sim histograms." << std::endl;
        }
        else // data file, only load data histograms
        {
            h1_cent = (TH1D*)fin -> Get( cent_hist.c_str() );
            h1_sumeT = (TH1D*)fin -> Get( sumeT_hist.c_str() );
            h1_weights_org = (TH1D*)h1_sumeT -> Clone( "h1_weights_org" );
            for ( int i = 1; i <= h1_weights_org -> GetNbinsX(); ++i ) { h1_weights_org -> SetBinContent( i, 1.0 ); }
            if ( !h1_cent || !h1_sumeT ) { std::cerr << "Error: Could not find histograms in data file: " << infile << std::endl; return -1; }
            h1_cent -> SetDirectory(0);
            h1_sumeT -> SetDirectory(0);
            h1_weights_org -> SetDirectory(0);
        }
    }

    if ( !h1_cent || !h1_sumeT || !h1_weights_org ) { std::cerr << "Error: Histograms not available." << std::endl; return -1; }
    std::cout << "Successfully set up branches and histograms. Number of entries: " << nentries << std::endl;


    TH2D * h2_cent_sumet = new TH2D("h2_cent_sumet",";Au+Au Centrality [%];Calo #Sigma #it{E}_{T} [GeV]",  101,-0.5,100.5, 210,-100,2000 );
    TH1D * h1_cent_reweighted = new TH1D("h1_cent_reweighted",";Au+Au Centrality [%];Counts", NCENT_BINS, CENT_BINS );
    TH1D * h1_sumeT_reweighted = new TH1D("h1_sumeT_reweighted",";#Sigma #it{E}_{T} [GeV];Counts", 210, -100, 2000 );
    TH1D * h1_weights = new TH1D("h1_weights",";Event weight;Counts", 100, 0, 2 );

    TH1D * h1_dphi = new TH1D("h1_dphi",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_nassoc1 = new TH1D("h1_dphi_nassoc1",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_nassoc2 = new TH1D("h1_dphi_nassoc2",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_nassoc2_near = new TH1D("h1_dphi_nassoc2_near",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_deta = new TH1D("h1_dphi_deta",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_excl = new TH1D("h1_dphi_excl",";#Delta#phi;Counts", 32, 0, TMath::Pi() );

    TH1D * h1_dR = new TH1D("h1_dR",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc1 = new TH1D("h1_dR_nassoc1",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc2 = new TH1D("h1_dR_nassoc2",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc2_near = new TH1D("h1_dR_nassoc2_near",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_deta = new TH1D("h1_dR_deta",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_excl = new TH1D("h1_dR_excl",";#Delta#it{R};Counts", 64, 0, 3.2 );

    TH2D * h2_dphi_deta_near = new TH2D("h2_dphi_deta_near",";(signed) #Delta#phi;(signed) #Delta#eta", 64, -TMath::Pi(), TMath::Pi(), 40, -2, 2 );
    TH2D * h2_eta_phi = new TH2D("h2_eta_phi",";#eta^{lead};#phi^{lead}", 24, -1.2, +1.2, 32, -TMath::Pi(), TMath::Pi() );
    TH2D * h2_dphi_sub = new TH2D("h2_dphi_sub",";#Delta#phi;Subleading jet (#it{p}_{T}^{reco,unsub} - #it{p}_{T}^{reco,sub})", 32, 0, TMath::Pi(), 100, -50, 50 );

    std::cout << "Initialized histograms." << std::endl;
    for ( int e = 0; e < nentries; e++ )
    {
        if ( ( e % ( nentries / 10 ) ) == 0 ){ std::cout << "Processing entry " << e << " / " << nentries << std::endl; }

        t -> GetEntry(e);
        
      
        if (!is_sim) weight = 1.0;

        float lead_pt = -1;
        int lead_index = -1;
        for (unsigned int j = 0 ; j < jet_pT->size(); j++) 
        {

            if ( jet_E->at( j ) < 0 ) 
            {
                continue;
            }

            if ( jet_pT->at( j ) > lead_pt )
            {
                lead_pt = jet_pT->at( j );
                lead_index = j;
            }

        }

        if ( lead_pt < PT1_THRES )
        {
            std::cout << "Skipping event " << e << " due to leading jet pT = " << lead_pt << " < " << PT1_THRES << std::endl;
            continue;
        }

        h2_cent_sumet -> Fill( cent, sumeT , weight );
        h1_cent_reweighted -> Fill( cent, weight );
        h1_sumeT_reweighted -> Fill( sumeT, weight );
        h1_weights -> Fill( weight );

        float sublead_pt = -1;
        int sublead_index = -1;
        for (unsigned int j = 0 ; j < jet_pT->size(); j++) 
        {
            if ( j == lead_index ) continue;
            if ( jet_E->at( j ) < 0 ) continue;
            if ( jet_pT->at( j ) < PT2_THRES ) continue;

            if ( jet_pT->at( j ) > sublead_pt )
            {
                sublead_pt = jet_pT->at( j );
                sublead_index = j;
            }
        }

        if ( sublead_index >= 0 ) 
        {
            float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( sublead_index ) );
            float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( sublead_index ), jet_phi->at( sublead_index ) );
            h1_dphi_excl -> Fill( dphi , weight );
            h1_dR_excl -> Fill( dr , weight );
        }

        int nassoc = 0;
        int nassoc_near = 0;
        h2_eta_phi -> Fill( jet_eta->at( lead_index ), jet_phi->at( lead_index ), weight );
        for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) 
        {
            if ( j2 == lead_index ) continue;
            if ( jet_E->at( j2 ) < 0 ) continue;
            if ( jet_pT->at( j2 ) < PT2_THRES ) continue;

            nassoc++;
            float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( j2 ) );
            float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( j2 ), jet_phi->at( j2 ) );
            float deta = AnaUtils::deta_abs( jet_eta->at( lead_index ), jet_eta->at( j2 ) );
           
            h1_dphi -> Fill( dphi , weight );
            h1_dR -> Fill( dr , weight );
            
            

            if ( dphi < 0.8 )
            {
                nassoc_near++;
            }
            if ( deta > 0.8 )
            {
                h1_dphi_deta -> Fill( dphi, weight );
                h1_dR_deta -> Fill( dr, weight );
            }
        }

        for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) 
        {
            if ( j2 == lead_index ) continue;
            if ( jet_E->at( j2 ) < 0 ) continue;
            if ( jet_pT->at( j2 ) < PT2_THRES ) continue;

            float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( j2 ) );
            float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( j2 ), jet_phi->at( j2 ) );
            float deta = jet_eta->at( lead_index ) - jet_eta->at( j2 ); // signed quantity

            if (nassoc == 1) {
                h1_dphi_nassoc1 -> Fill( dphi, weight );
                h1_dR_nassoc1 -> Fill( dr, weight );
            }
            if (nassoc >= 2) {
                h1_dphi_nassoc2 -> Fill( dphi, weight );
                h1_dR_nassoc2 -> Fill( dr, weight );
            }
            if (nassoc_near >= 2) {
                h1_dphi_nassoc2_near -> Fill( dphi, weight );
                h1_dR_nassoc2_near -> Fill( dr, weight );
            }
            if (dphi < 0.8 ) {
                h2_dphi_deta_near -> Fill( dphi , deta , weight );
            }
            // if ( is_sim && jet_tj_id_acc -> at( j2 ) >= 0 )
            // {
            //     h2_dphi_sub -> Fill( dphi , tjet_pT->at( jet_tj_id_acc->at( j2 ) ) - jet_pT->at( j2 ) , weight );
            // }
        } // second nassoc loop

    } // event loop
    std::cout << "Finished processing events. Now writing output file: " << outfile << std::endl;
    TFile * fout = TFile::Open( outfile.c_str(), "RECREATE" );
    if ( !fout || !fout -> IsOpen() ) { std::cerr << "Error: Could not open output file: " << outfile << std::endl; return -1; }
    fout -> cd();
    h1_cent -> SetName( "h1_cent" );
    h1_sumeT -> SetName( "h1_sumeT" );
    h1_weights_org -> SetName( "h1_weights_org" );
    h1_cent -> Write();
    h1_sumeT -> Write();
    h1_weights_org -> Write();

    h2_cent_sumet -> Write();
    h1_cent_reweighted -> Write();
    h1_sumeT_reweighted -> Write();
    h1_weights -> Write();
    h1_dphi -> Write();
    h1_dphi_nassoc1 -> Write();
    h1_dphi_nassoc2 -> Write();
    h1_dphi_nassoc2_near -> Write();
    h1_dphi_deta -> Write();
    h1_dphi_excl -> Write();
    h1_dR -> Write();
    h1_dR_nassoc1 -> Write();
    h1_dR_nassoc2 -> Write();
    h1_dR_nassoc2_near -> Write();
    h1_dR_deta -> Write();
    h1_dR_excl -> Write();
    h2_dphi_deta_near -> Write();
    h2_eta_phi -> Write();
    h2_dphi_sub -> Write();
    fout -> Close();
    std::cout << "Output file written and closed successfully." << std::endl;

    fin -> Close();
    return 0;
}

int dphi()
{
    std::string dat = "dr_04_grl_v4_pt1_25gev";

    std::string sim = "run31_scaled_pt1_25gev";
    std::string simB = "run36_scaled_pt1_25gev";
    
    std::string DRTAG = "Exclusion #DeltaR < 0.4";
    std::string RUNTAG = "Run 31 HIJING + PYTHIA";
    std::string RUNTAG_B = "Run 36 HIJING + PYTHIA";

    std::string SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}} #it{Internal}";
    std::string DATATAG = "2024 Au+Au #sqrt{#it{s}_{_{NN}}} = 200 GeV";
    std::string PT1TAG = Form("#it{p}_{T,1} #geq %.1f GeV", PT1_THRES);
    std::string PT2TAG = Form("#it{p}_{T}^{assoc.} #geq %.1f GeV", PT2_THRES);
       
    SetsPhenixStyle();

    std::string dphidir = "dphi_files_run36_matched";
    gSystem->Exec( Form("mkdir -p %s", dphidir.c_str()) );

    for ( int CENTID = 0; CENTID < NCENT_BINS; ++CENTID )
    {
        std::string rootdir = Form("/sphenix/user/tmengel/PPG14/macros/mc_data_comps/rootfiles/cent_%d_%d/", (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
        proc_file_dphi(
            Form("%s/%s_cent%d_%d.root", rootdir.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ),
            Form("%s/%s_dphi_cent%d_%d_data.root", dphidir.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] )
        );
        proc_file_dphi(
            Form("%s/%s_%s_cent%d_%d.root", rootdir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ),
            Form("%s/%s_dphi_cent%d_%d_sim.root", dphidir.c_str(), sim.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] )
        );
        proc_file_dphi(
            Form("%s/%s_%s_cent%d_%d.root", rootdir.c_str(), simB.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ),
            Form("%s/%s_dphi_cent%d_%d_simB.root", dphidir.c_str(), simB.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] )
        );
        
        // std::string outdir = Form("plots_cent_%d_%d", (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
        std::string outdir = Form("%s_plots_cent_%d_%d", simB.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
        gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );

        auto f_dat = TFile::Open( Form("%s/%s_dphi_cent%d_%d_data.root", dphidir.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ), "READ" );
        auto f_sim = TFile::Open( Form("%s/%s_dphi_cent%d_%d_sim.root", dphidir.c_str(), sim.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ), "READ" );
        auto f_simB = TFile::Open( Form("%s/%s_dphi_cent%d_%d_simB.root", dphidir.c_str(), simB.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ), "READ" );
       
        if ( !f_dat || !f_dat -> IsOpen() ) { std::cerr << "Error: Could not open data file." << std::endl; return -1; }
        if ( !f_sim || !f_sim -> IsOpen() ) { std::cerr << "Error: Could not open sim file." << std::endl; return -1; }
        if ( !f_simB || !f_simB -> IsOpen() ) { std::cerr << "Error: Could not open simB file." << std::endl; return -1; }

        auto h1_dphi_data = (TH1D*)f_dat -> Get("h1_dphi") -> Clone("h1_dphi_data");
        auto h1_dphi_sim = (TH1D*)f_sim -> Get("h1_dphi") -> Clone("h1_dphi_sim");
        auto h1_dphi_simB = (TH1D*)f_simB -> Get("h1_dphi") -> Clone("h1_dphi_simB");

        auto h1_dphi_deta_data = (TH1D*)f_dat -> Get("h1_dphi_deta") -> Clone("h1_dphi_deta_data");
        auto h1_dphi_deta_sim = (TH1D*)f_sim -> Get("h1_dphi_deta") -> Clone("h1_dphi_deta_sim");
        auto h1_dphi_deta_simB = (TH1D*)f_simB -> Get("h1_dphi_deta") -> Clone("h1_dphi_deta_simB");

        auto h1_dphi_excl_data = (TH1D*)f_dat -> Get("h1_dphi_excl") -> Clone("h1_dphi_excl_data");
        auto h1_dphi_excl_sim = (TH1D*)f_sim -> Get("h1_dphi_excl") -> Clone("h1_dphi_excl_sim");
        auto h1_dphi_excl_simB = (TH1D*)f_simB -> Get("h1_dphi_excl") -> Clone("h1_dphi_excl_simB");

        auto h1_sumeT_data = (TH1D*)f_dat -> Get("h1_sumeT_reweighted") -> Clone("h1_sumeT_data");
        auto h1_sumeT_sim = (TH1D*)f_sim -> Get("h1_sumeT_reweighted") -> Clone("h1_sumeT_sim");
        auto h1_sumeT_simB = (TH1D*)f_simB -> Get("h1_sumeT_reweighted") -> Clone("h1_sumeT_simB");
        if ( !h1_dphi_data || !h1_dphi_sim || !h1_dphi_deta_data || !h1_dphi_deta_sim || !h1_dphi_excl_data || !h1_dphi_excl_sim || !h1_sumeT_data || !h1_sumeT_sim ) 
        { 
            std::cerr << "Error: Could not retrieve histograms from files." << std::endl; 
            return -1; 
        }
        

        float nlead_dat = h1_sumeT_data -> Integral();
        float nlead_sim = h1_sumeT_sim -> Integral();
        float nlead_simB = h1_sumeT_simB -> Integral();
        std::cout << "Integral of sumeT for data: " << nlead_dat << std::endl;
        std::cout << "Integral of sumeT for sim: " << nlead_sim << std::endl;
        std::cout << "Integral of sumeT for simB: " << nlead_simB << std::endl;

        // set directory to output folder and save plots
        h1_dphi_data -> SetDirectory(0);
        h1_dphi_sim -> SetDirectory(0);
        h1_dphi_deta_data -> SetDirectory(0);
        h1_dphi_deta_sim -> SetDirectory(0);
        h1_dphi_excl_data -> SetDirectory(0);
        h1_dphi_excl_sim -> SetDirectory(0);
        h1_sumeT_data -> SetDirectory(0);
        h1_sumeT_sim -> SetDirectory(0);
        h1_dphi_simB -> SetDirectory(0);
        h1_dphi_deta_simB -> SetDirectory(0);
        h1_dphi_excl_simB -> SetDirectory(0);
        h1_sumeT_simB -> SetDirectory(0);

        f_dat -> Close();
        f_sim -> Close();
        f_simB -> Close();
        std::cout << "Saving plots to output directory: " << outdir << std::endl;
       
        std::string CENTTAG = Form("%d-%d%%", int(CENT_BINS[CENTID]), int(CENT_BINS[CENTID+1]) );

        auto c = new TCanvas();
        gPad -> SetRightMargin( 0.05 );
        // plot dphi
        {
            h1_dphi_data -> SetLineColor( kBlack );
            h1_dphi_sim -> SetLineColor( kRed );
            h1_dphi_data -> SetMarkerColor( kBlack );
            h1_dphi_sim -> SetMarkerColor( kRed );
            h1_dphi_data -> SetMarkerStyle( 20 );
            h1_dphi_sim -> SetMarkerStyle( 21 );
            h1_dphi_simB -> SetLineColor( kBlue );
            h1_dphi_simB -> SetMarkerColor( kBlue );
            h1_dphi_simB -> SetMarkerStyle( 22 );
        
            h1_dphi_data -> Scale( 1.0 / nlead_dat , "width" );
            h1_dphi_sim -> Scale( 1.0 / nlead_sim , "width" );
            h1_dphi_simB -> Scale( 1.0 / nlead_simB , "width" );
            for ( int i = 1; i <= h1_dphi_sim -> GetNbinsX(); i++ )
            {
                h1_dphi_simB -> SetBinError( i, h1_dphi_sim -> GetBinError(i) );
            }
            h1_dphi_data -> GetYaxis() -> SetRangeUser( 0, 2.0* h1_dphi_data -> GetMaximum() );
            h1_dphi_data -> GetYaxis() -> SetTitle( "1/N_{trig} dN_{assoc}/d#Delta#phi" );
            h1_dphi_data -> Draw();
            h1_dphi_sim -> Draw("same");
            h1_dphi_simB -> Draw("same");
            std::vector<std::string> tags = { 
                SPHENIXTAG, DATATAG, CENTTAG, DRTAG,
                "Inclusive #Delta#phi",
                Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
            };
            double x = 0.2, y = 0.88, dy = 0.06;
            for ( size_t i = 0; i < tags.size(); i++ ) {
                myText( x, y - i * dy, kBlack, tags[i].c_str() );
            }
            x = 0.55;
            y = 0.88;
            myText( x, y, kBlack, "2024 Au+Au Data" );
            myText( x, y - dy, kRed, RUNTAG.c_str() );
            myText( x, y - 2*dy, kBlue, RUNTAG_B.c_str() );
            c -> Print( Form("%s/dphi_comparison_cent%d_%d.png", outdir.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        }
        // h1_sumeT_data
        { 
            h1_sumeT_data -> SetLineColor( kBlack );
            h1_sumeT_sim -> SetLineColor( kRed );
            h1_sumeT_data -> SetMarkerColor( kBlack );
            h1_sumeT_sim -> SetMarkerColor( kRed );
            h1_sumeT_data -> SetMarkerStyle( 20 );
            h1_sumeT_sim -> SetMarkerStyle( 21 );
            h1_sumeT_simB -> SetLineColor( kBlue );
            h1_sumeT_simB -> SetMarkerColor( kBlue );
            h1_sumeT_simB -> SetMarkerStyle( 22 );

            h1_sumeT_data -> Scale( 1.0 / nlead_dat , "width" );
            h1_sumeT_sim -> Scale( 1.0 / nlead_sim , "width" );
            h1_sumeT_simB -> Scale( 1.0 / nlead_simB , "width" );
            for ( int i = 1; i <= h1_sumeT_sim -> GetNbinsX(); i++ )
            {
                h1_sumeT_simB -> SetBinError( i, h1_sumeT_sim -> GetBinError(i) );
            }
            h1_sumeT_data -> GetYaxis() -> SetRangeUser( 0, 2.0* h1_sumeT_data -> GetMaximum() );
            h1_sumeT_data -> GetYaxis() -> SetTitle( "Counts (normalized)" );
            h1_sumeT_data -> Draw();
            h1_sumeT_sim -> Draw("same");
            h1_sumeT_simB -> Draw("same");

            std::vector<std::string> tags = { 
                SPHENIXTAG, DATATAG, CENTTAG, DRTAG,
                Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
            };
            double x = 0.2, y = 0.88, dy = 0.06;
            for ( size_t i = 0; i < tags.size(); i++ ) {
                myText( x, y - i * dy, kBlack, tags[i].c_str() );
            }
            x = 0.55;
            y = 0.88;
            myText( x, y, kBlack, "2024 Au+Au Data" );
            myText( x, y - dy, kRed, RUNTAG.c_str() );
            myText( x, y - 2*dy, kBlue, RUNTAG_B.c_str() );

            
            c -> Print( Form("%s/sumet_comparison_cent%d_%d.png", outdir.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );

        }

        delete c;
        std::cout << "Finished saving plots for centrality bin %d-%d%%." << std::endl;



    }

    // std::string outdir = Form("plots_cent_%d_%d", (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
    // gSystem->Exec( Form("mkdir -p %s", outdir.c_str()) );

    // auto f_dat = TFile::Open( "dphi_test_data.root", "READ" );
    // auto f_sim = TFile::Open( "dphi_test_sim.root", "READ" );
    // if ( !f_dat || !f_dat -> IsOpen() ) { std::cerr << "Error: Could not open data file." << std::endl; return -1; }
    // if ( !f_sim || !f_sim -> IsOpen() ) { std::cerr << "Error: Could not open sim file." << std::endl; return -1; }

    // auto h1_dphi_data = (TH1D*)f_dat -> Get("h1_dphi") -> Clone("h1_dphi_data");
    // auto h1_dphi_sim = (TH1D*)f_sim -> Get("h1_dphi") -> Clone("h1_dphi_sim");
    
    // auto h1_dphi_deta_data = (TH1D*)f_dat -> Get("h1_dphi_deta") -> Clone("h1_dphi_deta_data");
    // auto h1_dphi_deta_sim = (TH1D*)f_sim -> Get("h1_dphi_deta") -> Clone("h1_dphi_deta_sim");

    // auto h1_dphi_excl_data = (TH1D*)f_dat -> Get("h1_dphi_excl") -> Clone("h1_dphi_excl_data");
    // auto h1_dphi_excl_sim = (TH1D*)f_sim -> Get("h1_dphi_excl") -> Clone("h1_dphi_excl_sim");

    // auto h1_sumeT_data = (TH1D*)f_dat -> Get("h1_sumeT_reweighted") -> Clone("h1_sumeT_data");
    // auto h1_sumeT_sim = (TH1D*)f_sim -> Get("h1_sumeT_reweighted") -> Clone("h1_sumeT_sim");
    // if ( !h1_dphi_data || !h1_dphi_sim || !h1_dphi_deta_data || !h1_dphi_deta_sim || !h1_dphi_excl_data || !h1_dphi_excl_sim || !h1_sumeT_data || !h1_sumeT_sim ) 
    // { 
    //     std::cerr << "Error: Could not retrieve histograms from files." << std::endl; 
    //     return -1; 
    // }
    
    // float nlead_dat = h1_sumeT_data -> Integral();
    // float nlead_sim = h1_sumeT_sim -> Integral();
    // std::cout << "Integral of sumeT for data: " << nlead_dat << std::endl;
    // std::cout << "Integral of sumeT for sim: " << nlead_sim << std::endl;

    // // set directory to output folder and save plots
    // h1_dphi_data -> SetDirectory(0);
    // h1_dphi_sim -> SetDirectory(0);
    // h1_dphi_deta_data -> SetDirectory(0);
    // h1_dphi_deta_sim -> SetDirectory(0);
    // h1_dphi_excl_data -> SetDirectory(0);
    // h1_dphi_excl_sim -> SetDirectory(0);
    // h1_sumeT_data -> SetDirectory(0);
    // h1_sumeT_sim -> SetDirectory(0);
    
    // f_dat -> Close();
    // f_sim -> Close();

    // std::cout << "Saving plots to output directory: " << outdir << std::endl;
    // std::string SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}} #it{Internal}";
    // std::string DATATAG = "2024 Au+Au #sqrt{#it{s}_{_{NN}}} = 200 GeV";
    // std::string CENTTAG = Form("%d-%d%%", int(CENT_BINS[CENTID]), int(CENT_BINS[CENTID+1]) );
    // std::string PT1TAG = Form("#it{p}_{T,1} #geq %.1f GeV", PT1_THRES);
    // std::string PT2TAG = Form("#it{p}_{T}^{assoc.} #geq %.1f GeV", PT2_THRES);
    // std::string DRTAG = "Exclusion #DeltaR < 0.4";

    // auto c = new TCanvas();
    // gPad -> SetRightMargin( 0.05 );
    // // plot dphi
    // {
    //     h1_dphi_data -> SetLineColor( kBlack );
    //     h1_dphi_sim -> SetLineColor( kRed );
    //     h1_dphi_data -> SetMarkerColor( kBlack );
    //     h1_dphi_sim -> SetMarkerColor( kRed );

    //     h1_dphi_data -> SetMarkerStyle( 20 );
    //     h1_dphi_sim -> SetMarkerStyle( 21 );

    //     h1_dphi_data -> Scale( 1.0 / nlead_dat , "width" );
    //     h1_dphi_sim -> Scale( 1.0 / nlead_sim , "width" );
    //     h1_dphi_data -> GetYaxis() -> SetRangeUser( 0, 1.7* h1_dphi_data -> GetMaximum() );
    //     h1_dphi_data -> GetYaxis() -> SetTitle( "1/N_{trig} dN_{assoc}/d#Delta#phi" );
    //     h1_dphi_data -> Draw();
    //     h1_dphi_sim -> Draw("same");
    //     std::vector<std::string> tags = { 
    //         SPHENIXTAG, DATATAG, CENTTAG, DRTAG,
    //         Form("%s,%s", PT1TAG.c_str(), PT2TAG.c_str())
    //     };
    //     double x = 0.2, y = 0.88, dy = 0.06;
    //     for ( size_t i = 0; i < tags.size(); i++ ) {
    //         myText( x, y - i * dy, kBlack, tags[i].c_str() );
    //     }
    //     x = 0.65;
    //     y = 0.88;
    //     myText( x, y, kBlack, "2024 Au+Au Data" );
    //     myText( x, y - dy, kRed, "Run 31 HIJING" );
    //     c -> Print( Form("%s/dphi_comparison.png", outdir.c_str() ) );
    // }




    return 0;
}
#endif // __DPHI_C__