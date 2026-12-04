#ifndef __DPHI_C__
#define __DPHI_C__

#include <AnaUtils.h>
#include <cppBash.h>

#include <sPhenixStyle.C>

#include <vector>
#include <iostream>

R__LOAD_LIBRARY( libmyana.so )

const float PT1_THRES = 8.0;
const float PT2_THRES = 8.0;
int VERB = 0;
const double CENT_BINS[] = { 0, 10 , 30, 50, 100 };
const int NCENT_BINS = sizeof(CENT_BINS) / sizeof(double) - 1;
const std::string & root_dir = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/rootfiles_v4/";
const float _PT1_THRES = 8.0;
const std::vector< std::string > sim_samps = {
    Form("run31_scaled_pt1_%dgev", (int)_PT1_THRES ),
    Form("run31_matched_pt1_%dgev", (int)_PT1_THRES ),
};
const std::vector< std::string > data_samps = {
    Form("dr_04_grl_v4_pt1_%dgev", (int)PT1_THRES )
};
const std::string & dphi_dir = Form("%s/dphi_files_v2/", root_dir.c_str() );
std::string png_dir = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/pngs_v4/";
std::string pdf_dir = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/pdfs_v4/";
const std::string & SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}}#kern[0.1]{#it{Internal}}";
const std::string & DATATAG = "Au+Au#kern[0.1]{#sqrt{#it{s}_{_{NN}}}} = 200 GeV";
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

int proc_file_dphi(
    const std::string & infile = "/sphenix/user/tmengel/PPG14/macros/mc_data_comps/rootfiles/cent_0_10/dr_04_grl_v4_pt1_25gev_cent0_10.root",
    const std::string & outfile = "dphi_test.root",
    const std::string & weightname = "weight"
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
    TH1D * h1_sumeT_mb = nullptr;
    TH1D * h1_weights_org = nullptr;

    double weight = 1.0;
    double weight_sim_mb = 1.0;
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
    bool is_sim = false;

    if ( weightname != "none" ) t -> SetBranchAddress(weightname.c_str(), &weight);
    else t -> SetBranchAddress("weight", &weight); // set weight branch address to default "weight" if "none" is specified, but do not apply any weight (i.e. keep weight = 1)
    std::cout << "Set branch address for weight: " << weightname << std::endl;
    
    float psi2 = 0;
    if ( t -> GetBranchStatus("psi2") )
    {
        t -> SetBranchAddress("psi2", &psi2);
    }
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
        std::string sumET_mb_hist = "h1_sumeT_mb_data_cent";
        
        if ( t -> GetBranchStatus("tjet_pt") ) // check if sim branches exist
        {
            is_sim = true;
            t -> SetBranchAddress("weight_samp", &weight_samp);
            t -> SetBranchAddress("jet_tj_id", &jet_tj_id_acc);
            t -> SetBranchAddress("tjet_pt", &tjet_pT);
            t -> SetBranchAddress("tjet_eta", &tjet_eta);
            t -> SetBranchAddress("tjet_phi", &tjet_phi);
            cent_hist = "h1_cent_sim";
            sumeT_hist = "h1_sumeT_sim";
            sumET_mb_hist = "h1_sumeT_mb_sim";
            h1_cent = (TH1D*)fin -> Get( cent_hist.c_str() );
            h1_sumeT = (TH1D*)fin -> Get( sumeT_hist.c_str() );
            h1_sumeT_mb = (TH1D*)fin -> Get( sumET_mb_hist.c_str() );
            h1_weights_org = (TH1D*)fin -> Get( "h1_weights" );
            if ( !h1_cent || !h1_sumeT || !h1_weights_org ) { std::cerr << "Error: Could not find histograms in sim file: " << infile << std::endl; return -1; }
            h1_sumeT_mb -> SetDirectory(0);
            h1_cent -> SetDirectory(0);
            h1_sumeT -> SetDirectory(0);
            h1_weights_org -> SetDirectory(0);
            std::cout << "Sim file detected. Loaded sim histograms." << std::endl;
        }
        else // data file, only load data histograms
        {
            h1_cent = (TH1D*)fin -> Get( cent_hist.c_str() );
            h1_sumeT = (TH1D*)fin -> Get( sumeT_hist.c_str() );
            h1_sumeT_mb = (TH1D*)fin -> Get( sumeT_hist.c_str() );
            h1_weights_org = (TH1D*)h1_sumeT -> Clone( "h1_weights_org" );
            for ( int i = 1; i <= h1_weights_org -> GetNbinsX(); ++i ) { h1_weights_org -> SetBinContent( i, 1.0 ); }
            if ( !h1_cent || !h1_sumeT ) { std::cerr << "Error: Could not find histograms in data file: " << infile << std::endl; return -1; }
            if ( !h1_sumeT_mb ) { std::cerr << "Error: Could not find minimum bias sumeT histogram in data file: " << infile << std::endl; return -1; }
            h1_sumeT_mb -> SetDirectory(0);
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

    TH1D * h1_pT1 = new TH1D("h1_pT1",";#it{p}_{T,1} [GeV];Counts", 50, 0, 100 );
    TH1D * h1_pT = new TH1D("h1_pT",";#it{p}_{T} [GeV];Counts", 50, 0, 100 );

    TH1D * h1_dR = new TH1D("h1_dR",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc1 = new TH1D("h1_dR_nassoc1",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc2 = new TH1D("h1_dR_nassoc2",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc2_near = new TH1D("h1_dR_nassoc2_near",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_deta = new TH1D("h1_dR_deta",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_excl = new TH1D("h1_dR_excl",";#Delta#it{R};Counts", 64, 0, 3.2 );

    TH2D * h2_dphi_deta_near = new TH2D("h2_dphi_deta_near",";(signed) #Delta#phi;(signed) #Delta#eta", 64, -TMath::Pi(), TMath::Pi(), 40, -2, 2 );
    TH2D * h2_eta_phi = new TH2D("h2_eta_phi",";#eta^{lead};#phi^{lead}", 24, -1.2, +1.2, 32, -TMath::Pi(), TMath::Pi() );
    TH2D * h2_dphi_sub = new TH2D("h2_dphi_sub",";#Delta#phi;Subleading jet (#it{p}_{T}^{reco,unsub} - #it{p}_{T}^{reco,sub})", 32, 0, TMath::Pi(), 100, -50, 50 );

    TH2D * h2_cent_sumet_truth = new TH2D("h2_cent_sumet_truth",";Au+Au Centrality [%];Calo #Sigma #it{E}_{T} [GeV]",  101,-0.5,100.5, 210,-100,2000 );
    TH1D * h1_cent_reweighted_truth = new TH1D("h1_cent_reweighted_truth",";Au+Au Centrality [%];Counts", NCENT_BINS, CENT_BINS );
    TH1D * h1_sumeT_reweighted_truth = new TH1D("h1_sumeT_reweighted_truth",";#Sigma #it{E}_{T} [GeV];Counts", 210, -100, 2000 );
    TH1D * h1_weights_truth = new TH1D("h1_weights_truth",";Event weight;Counts", 100, 0, 2 );

    TH1D * h1_dphi_truth =new TH1D("h1_dphi_truth",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_nassoc1_truth =new TH1D("h1_dphi_nassoc1_truth",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_nassoc2_truth =new TH1D("h1_dphi_nassoc2_truth",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_nassoc2_near_truth =new TH1D("h1_dphi_nassoc2_near_truth",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_deta_truth =new TH1D("h1_dphi_deta_truth",";#Delta#phi;Counts", 32, 0, TMath::Pi() );
    TH1D * h1_dphi_excl_truth =new TH1D("h1_dphi_excl_truth",";#Delta#phi;Counts", 32, 0, TMath::Pi() );

    TH1D * h1_pT1_truth = new TH1D("h1_pT1_truth",";#it{p}_{T,1} [GeV];Counts", 50, 0, 100 );
    TH1D * h1_pT_truth = new TH1D("h1_pT_truth",";#it{p}_{T} [GeV];Counts", 50, 0, 100 );
    TH1D * h1_pT1_reco_truth = new TH1D("h1_pT1_reco_truth",";#it{p}_{T,1} [GeV];Counts", 50, 0, 100 );
    TH1D * h1_pT_reco_truth = new TH1D("h1_pT_reco_truth",";#it{p}_{T} [GeV];Counts", 50, 0, 100 );


    TH1D * h1_dR_truth =new TH1D("h1_dR_truth",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc1_truth =new TH1D("h1_dR_nassoc1_truth",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc2_truth =new TH1D("h1_dR_nassoc2_truth",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_nassoc2_near_truth =new TH1D("h1_dR_nassoc2_near_truth",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_deta_truth =new TH1D("h1_dR_deta_truth",";#Delta#it{R};Counts", 64, 0, 3.2 );
    TH1D * h1_dR_excl_truth =new TH1D("h1_dR_excl_truth",";#Delta#it{R};Counts", 64, 0, 3.2 );

    TH2D * h2_dphi_deta_near_truth =new TH2D("h2_dphi_deta_near_truth",";(signed) #Delta#phi;(signed) #Delta#eta", 64, -TMath::Pi(), TMath::Pi(), 40, -2, 2 );
    TH2D * h2_eta_phi_truth =new TH2D("h2_eta_phi_truth",";#eta^{lead};#phi^{lead}", 24, -1.2, +1.2, 32, -TMath::Pi(), TMath::Pi() );
    TH2D * h2_dphi_sub_truth =new TH2D("h2_dphi_sub_truth",";#Delta#phi;Subleading jet (#it{p}_{T}^{reco,unsub} - #it{p}_{T}^{reco,sub})", 32, 0, TMath::Pi(), 100, -50, 50 );

    std::cout << "Initialized histograms." << std::endl;
    for ( int e = 0; e < nentries; e++ )
    {
        if ( ( e % ( nentries / 10 ) ) == 0 ){ std::cout << "Processing entry " << e << " / " << nentries << std::endl; }

        t -> GetEntry(e);
        
      
        if (!is_sim) weight = 1.0;
        if ( weightname == "none" ) weight = 1.0;
       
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

        if ( lead_pt < PT1_THRES  )
        {
            continue;
        }

        h2_cent_sumet -> Fill( cent, sumeT , weight );
        h1_cent_reweighted -> Fill( cent, weight );
        h1_sumeT_reweighted -> Fill( sumeT, weight );
        h1_weights -> Fill( weight );
        h1_pT1 -> Fill( lead_pt, weight );
        h1_pT -> Fill( lead_pt, weight );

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
            if ( jet_pT->at( j ) > PT1_THRES )
            {
                h1_pT -> Fill( jet_pT->at( j ), weight );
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
           
        } // second nassoc loop

    } // event loop

    if ( is_sim )
    {
        for ( int e = 0; e < nentries; e++ )
        {
            if ( ( e % ( nentries / 10 ) ) == 0 ){ std::cout << "Processing entry " << e << " / " << nentries << std::endl; }

            t -> GetEntry(e);
            
        
            if ( !is_sim ) weight = 1.0;
            if ( weightname == "none" ) weight = 1.0;
        
            float lead_pt = -1;
            int lead_index = -1;
            for (unsigned int j = 0 ; j < jet_pT->size(); j++) 
            {

                if ( jet_tj_id_acc -> at( j ) < 0 ) 
                {
                    continue;
                }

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

            // if ( lead_pt < PT1_THRES )
            if ( lead_pt < PT1_THRES  )
            {
            //  /   std::cout << "Skipping event " << e << " due to leading jet pT = " << lead_pt << " < " << PT1_THRES << std::endl;
                continue;
            }

            // h2_cent_sumet -> Fill( cent, sumeT , weight );
            // h1_cent_reweighted -> Fill( cent, weight );
            // h1_sumeT_reweighted -> Fill( sumeT, weight );
            // h1_weights -> Fill( weight );
            h2_cent_sumet_truth -> Fill( cent, sumeT , weight );
            h1_cent_reweighted_truth -> Fill( cent, weight );
            h1_sumeT_reweighted_truth -> Fill( sumeT, weight );
            h1_weights_truth -> Fill( weight );
            h1_pT1_reco_truth -> Fill( lead_pt, weight );

            float sublead_pt = -1;
            int sublead_index = -1;
            for (unsigned int j = 0 ; j < jet_pT->size(); j++) 
            {
                if ( jet_tj_id_acc -> at( j ) < 0 ) 
                {
                    continue;
                }
                if ( j == lead_index ) continue;
                if ( jet_E->at( j ) < 0 ) continue;
                if ( jet_pT->at( j ) < PT2_THRES ) continue;
                if ( jet_pT->at( j ) > sublead_pt )
                {
                    sublead_pt = jet_pT->at( j );
                    sublead_index = j;
                
                }
                if ( jet_pT->at( j ) > PT1_THRES )
                {
                    h1_pT_reco_truth -> Fill( jet_pT->at( j ), weight );
                }
            }
            // loop truth jets to find leading and subleading truth jets and fill their pT
            float lead_tjet_pt = -1;
            int lead_tjet_index = -1;
            for (unsigned int j = 0 ; j < tjet_pT->size(); j++) 
            {
                if ( jet_tj_id_acc -> at( j ) < 0 ) 
                {
                    continue;
                }
                if ( tjet_pT->at( j ) > lead_tjet_pt )
                {
                    lead_tjet_pt = tjet_pT->at( j );
                    lead_tjet_index = j;
                }
            }
            h1_pT1_truth -> Fill( lead_tjet_pt, weight );
            for (unsigned int j = 0 ; j < tjet_pT->size(); j++) 
            {
                if ( jet_tj_id_acc -> at( j ) < 0 ) 
                {
                    continue;
                }
                h1_pT_truth -> Fill( tjet_pT->at( j ), weight );
            }

            if ( sublead_index >= 0 ) 
            {
                float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( sublead_index ) );
                float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( sublead_index ), jet_phi->at( sublead_index ) );
                // h1_dphi_excl -> Fill( dphi , weight );
                // h1_dR_excl -> Fill( dr , weight );
                h1_dphi_excl_truth -> Fill( dphi , weight );
                h1_dR_excl_truth -> Fill( dr , weight );
            }

            int nassoc = 0;
            int nassoc_near = 0;
            // h2_eta_phi -> Fill( jet_eta->at( lead_index ), jet_phi->at( lead_index ), weight );
            h2_eta_phi_truth -> Fill( jet_eta->at( lead_index ), jet_phi->at( lead_index ), weight );
            for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) 
            {
                if ( jet_tj_id_acc -> at( j2 ) < 0 ) 
                {
                    continue;
                }
                if ( j2 == lead_index ) continue;
                if ( jet_E->at( j2 ) < 0 ) continue;
                if ( jet_pT->at( j2 ) < PT2_THRES ) continue;

                nassoc++;
                float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( j2 ) );
                float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( j2 ), jet_phi->at( j2 ) );
                float deta = AnaUtils::deta_abs( jet_eta->at( lead_index ), jet_eta->at( j2 ) );
            
                // h1_dphi -> Fill( dphi , weight );
                // h1_dR -> Fill( dr , weight );
                h1_dphi_truth -> Fill( dphi , weight );
                h1_dR_truth -> Fill( dr , weight );
                

                if ( dphi < 0.8 )
                {
                    nassoc_near++;
                }
                if ( deta > 0.8 )
                {
                    // h1_dphi_deta -> Fill( dphi, weight );
                    // h1_dR_deta -> Fill( dr, weight );
                    h1_dphi_deta_truth -> Fill( dphi, weight );
                    h1_dR_deta_truth -> Fill( dr, weight );
                    
                }
            }

            for (unsigned int j2 = 0 ; j2 < jet_pT->size(); j2++) 
            {
                 if ( jet_tj_id_acc -> at( j2 ) < 0 ) 
                {
                    continue;
                }
                if ( j2 == lead_index ) continue;
                if ( jet_E->at( j2 ) < 0 ) continue;
                if ( jet_pT->at( j2 ) < PT2_THRES ) continue;

                float dphi = AnaUtils::dphi_wrap( jet_phi->at( lead_index ), jet_phi->at( j2 ) );
                float dr = AnaUtils::calc_dr( jet_eta->at( lead_index ), jet_phi->at( lead_index ), jet_eta->at( j2 ), jet_phi->at( j2 ) );
                float deta = jet_eta->at( lead_index ) - jet_eta->at( j2 ); // signed quantity

                if (nassoc == 1) {
                    // h1_dphi_nassoc1 -> Fill( dphi, weight );
                    // h1_dR_nassoc1 -> Fill( dr, weight );
                    h1_dphi_nassoc1_truth -> Fill( dphi, weight );
                    h1_dR_nassoc1_truth -> Fill( dr, weight );
                }
                if (nassoc >= 2) {
                    // h1_dphi_nassoc2 -> Fill( dphi, weight );
                    // h1_dR_nassoc2 -> Fill( dr, weight );
                    h1_dphi_nassoc2_truth -> Fill( dphi, weight );
                    h1_dR_nassoc2_truth -> Fill( dr, weight );
                }
                if (nassoc_near >= 2) {
                    // h1_dphi_nassoc2_near -> Fill( dphi, weight );
                    // h1_dR_nassoc2_near -> Fill( dr, weight );
                    h1_dphi_nassoc2_near_truth -> Fill( dphi, weight );
                    h1_dR_nassoc2_near_truth -> Fill( dr, weight );
                }
                if (dphi < 0.8 ) {
                    // h2_dphi_deta_near -> Fill( dphi , deta , weight );
                    h2_dphi_deta_near_truth -> Fill( dphi , deta , weight );
                }
            
            } // second nassoc loop

        } // event loop

    }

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
    if ( is_sim )
    {
        h2_cent_sumet_truth -> Write();
        h1_cent_reweighted_truth -> Write();
        h1_sumeT_reweighted_truth -> Write();
        h1_weights_truth -> Write();
        h1_dphi_truth -> Write();
        h1_dphi_nassoc1_truth -> Write();
        h1_dphi_nassoc2_truth -> Write();
        h1_dphi_nassoc2_near_truth -> Write();
        h1_dphi_deta_truth -> Write();
        h1_dphi_excl_truth -> Write();
        h1_dR_truth -> Write();
        h1_dR_nassoc1_truth -> Write();
        h1_dR_nassoc2_truth -> Write();
        h1_dR_nassoc2_near_truth -> Write();
        h1_dR_deta_truth -> Write();
        h1_dR_excl_truth -> Write();
        h2_dphi_deta_near_truth -> Write();
        h2_eta_phi_truth -> Write();
        h2_dphi_sub_truth -> Write();
    }

    fout -> Close();
    std::cout << "Output file written and closed successfully." << std::endl;

    fin -> Close();
    return 0;
}


int dphi_init()
{
 
    gSystem -> Exec( Form("mkdir -p %s", dphi_dir.c_str()) );
    gSystem -> Exec( Form("mkdir -p %s", png_dir.c_str()) );
    gSystem -> Exec( Form("mkdir -p %s", pdf_dir.c_str()) );
    for ( int CENTID = 0; CENTID < NCENT_BINS; ++CENTID )
    {
        std::string cent_dir = Form("%s/cent_%d_%d/", root_dir.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
        gSystem -> Exec( Form("mkdir -p %s", cent_dir.c_str()) );
        
        std::string dphi_cent_dir = Form("%s/cent_%d_%d/", dphi_dir.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
        gSystem -> Exec( Form("mkdir -p %s", dphi_cent_dir.c_str()) );
        
        for ( const auto & dat : data_samps )
        {
            std::string infile = Form("%s/%s_cent%d_%d.root", cent_dir.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
            std::string outfile = Form("%s/%s_dphi_cent%d_%d_data.root", dphi_cent_dir.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
            proc_file_dphi( infile, outfile );
        
            for ( const auto & sim : sim_samps )
            {
                infile = Form("%s/%s_%s_cent%d_%d.root", cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
                outfile = Form("%s/%s_%s_dphi_cent%d_%d_sim.root", dphi_cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
                proc_file_dphi( infile, outfile );
                // outfile = Form("%s/%s_%s_dphi_cent%d_%d_sim_weights_mb.root", dphi_cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
                // proc_file_dphi( infile, outfile, "weight_sim_mb" );
                // outfile = Form("%s/%s_%s_dphi_cent%d_%d_sim_weights_samp.root", dphi_cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
                // proc_file_dphi( infile, outfile, "weight_samp" );
                // outfile = Form("%s/%s_%s_dphi_cent%d_%d_none.root", dphi_cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] );
                // proc_file_dphi( infile, outfile, "none" );
            }
        }
    } // end centrality loop
    return 0;
}

std::string get_dphi_file(const std::string & sim, const int centid, const std::string & weightname = "weight" , const std::string & dat = "", const bool truth = false )
{
    std::string filename = "";
    std::string cent_dir = Form("%s/cent_%d_%d/", root_dir.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1] );
    std::string dphi_cent_dir = Form("%s/cent_%d_%d/", dphi_dir.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1] );
    // std::cout << "Looking for dphi file for sim: " << sim << ", centrality: " << CENT_BINS[centid] << " - " << CENT_BINS[centid+1] << "%, data: " << dat << std::endl;
    // std::cout << "Cent dir: " << cent_dir << std::endl;
    // std::cout << "dphi cent dir: " << dphi_cent_dir << std::endl;
    if ( !dat.empty() )
    {
        std::string infile = Form("%s/%s_%s_cent%d_%d.root", cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1] );
        std::string outfile = Form("%s/%s_%s_dphi_cent%d_%d_sim.root", dphi_cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1] );
        // std::string outfile = Form("%s/%s_%s_dphi_cent%d_%d_sim_%s.root", dphi_cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1], weightname.c_str() );
        // if (truth)
        // {
            // outfile = Form("%s/%s_%s_dphi_cent%d_%d_sim_%s_truth.root", dphi_cent_dir.c_str(), sim.c_str(), dat.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1], weightname.c_str() );
            // std::cout << "Looking for truth dphi file: " << outfile << std::endl;
            // proc_file_dphi_truthmatched( infile, outfile, weightname );
            // filename = outfile;
            // return filename;
        // }
        if ( gSystem -> AccessPathName( outfile.c_str() ) )
        {
            std::cerr << "Error: Sim dphi file does not exist: " << outfile << std::endl;
            proc_file_dphi( infile, outfile , weightname );
        }
        filename = outfile;
    }
    else 
    {
        // data 
        std::string infile = Form("%s/%s_cent%d_%d.root", cent_dir.c_str(), sim.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1] );
        std::string outfile = Form("%s/%s_dphi_cent%d_%d_data.root", dphi_cent_dir.c_str(), sim.c_str(), (int)CENT_BINS[centid], (int)CENT_BINS[centid+1] );
        if ( gSystem -> AccessPathName( outfile.c_str() ) )
        {
            std::cerr << "Error: Data dphi file does not exist: " << outfile << std::endl;
            proc_file_dphi( infile, outfile );
        }
        filename = outfile;
    }

    return filename; 
}
std::string get_sim_name(const int run, const std::string & type = "scaled", const float pt1_thres = _PT1_THRES )
{
    return Form("run%d_%s_pt1_%dgev", run, type.c_str(), (int)pt1_thres );
}
std::string get_sim_tag(const int run, const std::string & type = "scaled" )
{
    if ( type == "scaled" )
    {
        return Form("Run %d HIJING + PYTHIA8 (x1.11)", run );
    }
    return Form("Run %d HIJING + PYTHIA8", run );
}
std::string get_dat_name(const float exclusion, const int version , const float pt1_thres = _PT1_THRES )
{
    return Form("dr_0%d_grl_v%d_pt1_%dgev", (int)(exclusion*10), version, (int)pt1_thres );
}

std::string get_label(const std::string & sample , const std::string & w = "" )
{
    if ( sample.find("dr_04_grl_v4") != std::string::npos )
    {
        return "2024 Au+Au";
    }
    else if ( sample.find("run31_scaled") != std::string::npos )
    {
        return "HIJING + PYTHIA8 (x1.11)";
    }
    else if ( sample.find("run31_matched") != std::string::npos )
    {
        return "HIJING Run 31 + PYTHIA8";
    }
    else if ( sample.find("run36_scaled") != std::string::npos )
    {
        return "Run 36 HIJING + PYTHIA8 (x1.11)";
    }
    else if ( sample.find("run36_matched") != std::string::npos )
    {
        return "Run 36 HIJING + PYTHIA8";
    }
    else if ( sample.find("dr_03_grl_v2") != std::string::npos )
    {
        return "2024 Au+Au (#DeltaR < 0.3)";
    }
    else if ( sample.find("run31_dr03_scaled") != std::string::npos )
    {
        return "Run 31 Sim (x1.11, #DeltaR < 0.3)";
    }
    else if ( sample.find("run31_dr03_matched") != std::string::npos )
    {
        return "Run 31 Sim (#DeltaR < 0.3)";
    }
     else if ( sample.find("run36_dr03_scaled") != std::string::npos )
    {
        return "Run 36 HIJING + PYTHIA8 (x1.11, #DeltaR < 0.3)";
    }
    else if ( sample.find("run36_dr03_matched") != std::string::npos )
    {
        return "Run 36 HIJING + PYTHIA8 (#DeltaR < 0.3)";
    }
    return sample;
}

TH1D * load_1d( const std::string & filename, const std::string & histname , const std::string & histtitle = "" )
{
    auto fin = TFile::Open( filename.c_str(), "READ" );
    if ( !fin || !fin -> IsOpen() ) { std::cerr << "Error: Could not open file: " << filename << std::endl; return nullptr; }
    auto h = (TH1D*)fin -> Get( histname.c_str() );

    if ( !h ) { std::cerr << "Error: Could not find histogram: " << histname << " in file: " << filename << std::endl; fin -> Close(); return nullptr; }
    h -> SetName( histname.c_str() );
    h -> SetDirectory(0);
    fin -> Close();
    return h;
}

std::string get_weight_label( const std::string & weight_name )
{
    if ( weight_name == "weight" ) return "Jet Events";
    else if ( weight_name == "weight_samp" ) return "Sample Weights";
    else if ( weight_name == "weight_sim_mb" ) return "MB Events";
    else if ( weight_name == "none" ) return "No Weights";
    else return weight_name;
}
float DR = 0.3;
int DATVERSION = 3;

int th1d_comps(
    const std::string & h1_name = "h1_dphi", const std::string & norm = "h1_sumeT_reweighted",
    const std::string & x_title = "#Delta#phi", const std::string & y_title = "Counts",
    const std::string & plotbase = "dphi_comparison", 
    const bool do_ratio = true, 
    const bool logy = false, 
    const bool do_width_norm = true,
    const double xx1 = 0.2, const double yy1 = 0.85, const double text_size = 0.04,
    const double xx2 = 0.5, const double yy2 = 0.85, const double text_size2 = 0.03,
    const std::vector< std::string > & tags = { SPHENIXTAG, DATATAG, "Inclusive #Delta#phi", PT1TAG, PT2TAG },
    int runnumA = 31, const std::string & typeA = "scaled", const std::string & wA = "weight", const bool truthA = false,
    int runnumB = -1, const std::string  & typeB = "" , const std::string & wB = "weight", const bool truthB = false,
    const std::vector< float > & ymins = {}, const std::vector< float > & ymaxs = {}, 
    const std::vector< float > & ymins_ratio = {}, const std::vector< float > & ymaxs_ratio = {},
    const std::vector< float > & xmins = {}, const std::vector< float > & xmaxs = {}
)
{
    if ( VERB > 0 ) std::cout << "Starting dphi_comps with h1_name: " << h1_name << ", norm: " << norm << std::endl;

    std::vector< std::pair<std::string, std::string> > samples {
        // { get_dat_name( 0.4, 4 , PT1_THRES ), "" },
        { get_dat_name( DR, DATVERSION , _PT1_THRES ), "" },
        { get_sim_name( runnumA, typeA.c_str(), _PT1_THRES ), get_dat_name( DR, DATVERSION , _PT1_THRES )},
    };

    if ( !typeB.empty() && runnumB > 0 )
    {
        samples.push_back( { get_sim_name( runnumB, typeB.c_str(), _PT1_THRES ), get_dat_name( DR, DATVERSION , _PT1_THRES ) } );
    }
    std::vector< std::string > weight_names { "weight", wA, wB };

    for ( int CENTID = 0; CENTID < NCENT_BINS; ++CENTID )
    {
        std::vector< TH1D * > h1s {};
        std::vector< std::string > labels {};
        std::vector< float > norms {};

        int iii = 0;
        for ( const auto & sample : samples )
        {
            std::string filename = get_dphi_file( sample.first, CENTID, weight_names[iii] , sample.second);
            std::string h1_full = h1_name;
            if ( truthA && iii == 1 ) h1_full += "_truth";
            if ( truthB && iii == 2 ) h1_full += "_truth";
            std::cout << "Loading histogram: " << h1_full << " from file: " << filename << std::endl;
            // if ( iii == 1 && truthA ) filename = get_dphi_file( sample.first, CENTID, weight_names[iii] , sample.second , true );
            // if ( iii == 2 && truthB ) filename = get_dphi_file( sample.first, CENTID, weight_names[iii] , sample.second , true );
            std::string label = get_label( sample.first );
            // if ( iii > 0 ) label += Form(" (%s)", get_weight_label( weight_names[iii] ).c_str() );
            if ( truthA && iii == 1 ) label += " (truth-matched)";
            if ( truthB && iii == 2 ) label += " (truth-matched)";
            iii++;
            auto h1 = (TH1D*)load_1d( 
                filename, 
                h1_full , 
                Form("%s_%s_cent%d_%d", h1_full.c_str(), sample.first.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) 
            );
            if ( !h1 ) { std::cerr << "Error: Could not load histogram for sample: " << sample.first << std::endl; continue; }
            
            h1s.push_back( h1 );
            labels.push_back( label );

            if ( norm == "none" || norm == "" )
            {
                norms.push_back( 1.0 );
                continue;
            }
            else if ( norm == "integral" )
            {
                float integral = h1 -> Integral();
                norms.push_back( integral > 0 ? integral : 1.0 );
                if ( VERB > 0 )  std::cout << "\tSample: " << sample.first << ", integral = " << integral << std::endl;
                continue;
            }
            else if ( norm == "entries" )
            {
                float entries = h1 -> GetEntries();
                norms.push_back( entries > 0 ? entries : 1.0 );
                if ( VERB > 0 )   std::cout << "\tSample: " << sample.first << ", entries = " << entries << std::endl;
                continue;
            }
            else if ( norm.find("h1") != std::string::npos )
            {
                std::string norm_histname = norm;
                if ( iii == 1 && truthA ) norm_histname += "_truth";
                if ( iii == 2 && truthB ) norm_histname += "_truth";
                auto h1_norm = (TH1D*)load_1d( filename, norm_histname , Form("%s_%s_cent%d_%d", norm_histname.c_str(), sample.first.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
                // auto h1_norm = (TH1D*)load_1d( filename, norm , Form("%s_%s_cent%d_%d", norm.c_str(), sample.first.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
                if ( !h1_norm ) { std::cerr << "Error: Could not load normalization histogram for sample: " << sample.first << std::endl; norms.push_back( 1.0 ); continue; }
                float norm_val = h1_norm -> Integral();
                norms.push_back( norm_val > 0 ? norm_val : 1.0 );
                if ( VERB > 0 )  std::cout << "\tSample: " << sample.first << ", norm integral = " << norm_val << std::endl;
            }
            else 
            {
                std::cerr << "Error: Unrecognized normalization method: " << norm << ". Defaulting to no normalization." << std::endl;
                norms.push_back( 1.0 );
            }
        }
        if ( h1s.size() < 1 ) 
        { 
            std::cerr << "Error: No histograms loaded for centrality bin: " << CENT_BINS[CENTID] << " - " << CENT_BINS[CENTID+1] << std::endl; 
            continue; 
        }

        std::string CENTTAG = Form("%d-%d%%", int(CENT_BINS[CENTID]), int(CENT_BINS[CENTID+1]) );

        // auto c = new TCanvas();
        TCanvas * c = nullptr;
        if ( do_ratio ) c = new TCanvas( "c", "c", 1200, 1200 );
        else c = new TCanvas( "c", "c", 1200,800 );
        gPad -> SetRightMargin( 0.05 );
        c -> cd();
        TPad * pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
        TPad * pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.3);
        std::vector< TH1D * > h1_ratios {};
        if ( do_ratio )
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
        else
        {
            c->cd();
            gPad -> SetRightMargin( 0.05 );
            gPad -> SetLeftMargin( 0.15 );
            gPad -> SetBottomMargin( 0.15 );
            gPad -> SetTopMargin( 0.05 );
            c -> cd();
        }
        if ( logy )
        {
            // pad1 -> SetLogy();
            if ( do_ratio ) pad1 -> SetLogy();
            else c -> SetLogy();
        }

        std::vector< std::pair < float, float > > yranges {};
        bool do_yrange = true;
        // if only 1 value use for all , else make sure the size matches the number of histograms
        if ( ymins.size() == 1  && ymaxs.size() == 1 )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                yranges.push_back( { ymins[0], ymaxs[0] } );
            }
        }
        else if ( ymins.size() == 1 && ymaxs.size() == NCENT_BINS )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                yranges.push_back( { ymins[0], ymaxs[i] } );
            }
        }
        else if ( ymins.size() == NCENT_BINS && ymaxs.size() == 1 )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                yranges.push_back( { ymins[i], ymaxs[0] } );
            }
        }
        else if ( ymins.size() == NCENT_BINS && ymaxs.size() == NCENT_BINS )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                yranges.push_back( { ymins[i], ymaxs[i] } );
            }
        }
        else if ( ymins.empty() && ymaxs.empty() )
        {
            do_yrange = false;
        }
        else 
        {
            do_yrange = false;
            std::cerr << "Error: y-axis range vectors have incompatible sizes. Expected either 1 or " << NCENT_BINS << " values, but got " << ymins.size() << " and " << ymaxs.size() << ". Defaulting to automatic ranges." << std::endl;
        }

        std::vector< std::pair < float, float > > yranges_ratio {};
        bool do_yrange_ratio = true;
        if ( do_ratio )        
        {
            if ( ymins_ratio.size() == 1  && ymaxs_ratio.size() == 1 )
            {
                for ( size_t i = 0; i < NCENT_BINS - 1; i++ )
                {
                    yranges_ratio.push_back( { ymins_ratio[0], ymaxs_ratio[0] } );
                }
            }   
            else if ( ymins_ratio.size() == 1 && ymaxs_ratio.size() == NCENT_BINS - 1 )
            {
                for ( size_t i = 0; i < NCENT_BINS - 1; i++ )
                {
                    yranges_ratio.push_back( { ymins_ratio[0], ymaxs_ratio[i] } );
                }
            }
            else if ( ymins_ratio.size() == NCENT_BINS - 1 && ymaxs_ratio.size() == 1 )
            {
                for ( size_t i = 0; i < NCENT_BINS - 1; i++ )
                {
                    yranges_ratio.push_back( { ymins_ratio[i], ymaxs_ratio[0] } );
                }
            }
            else if ( ymins_ratio.size() == NCENT_BINS - 1 && ymaxs_ratio.size() == NCENT_BINS - 1 )
            {
                for ( size_t i = 0; i < NCENT_BINS - 1; i++ )
                {
                    yranges_ratio.push_back( { ymins_ratio[i], ymaxs_ratio[i] } );
                }
            }
            else if ( ymins_ratio.empty() && ymaxs_ratio.empty() )
            {
                do_yrange_ratio = false;
            }
            else 
            {
                do_yrange_ratio = false;
                std::cerr << "Error: Ratio y-axis range vectors have incompatible sizes. Expected either 1 or " << NCENT_BINS - 1 << " values, but got " << ymins_ratio.size() << " and " << ymaxs_ratio.size() << ". Defaulting to automatic ranges." << std::endl;
            }
        }

        std::vector< std::pair < float, float > > xranges {};
        bool do_xrange = true;
        if ( xmins.size() == 1  && xmaxs.size() == 1 )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                xranges.push_back( { xmins[0], xmaxs[0] } );
            }
        }
        else if ( xmins.size() == 1 && xmaxs.size() == NCENT_BINS )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                xranges.push_back( { xmins[0], xmaxs[i] } );
            }
        }
        else if ( xmins.size() == NCENT_BINS && xmaxs.size() == 1 )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                xranges.push_back( { xmins[i], xmaxs[0] } );
            }
        }
        else if ( xmins.size() == NCENT_BINS && xmaxs.size() == NCENT_BINS )
        {
            for ( size_t i = 0; i < NCENT_BINS; i++ )
            {
                xranges.push_back( { xmins[i], xmaxs[i] } );
            }
        }
        else if ( xmins.empty() && xmaxs.empty() )
        {
            do_xrange = false;
        }
        else 
        {
            do_xrange = false;
            std::cerr << "Error: x-axis range vectors have incompatible sizes. Expected either 1 or " << NCENT_BINS << " values, but got " << xmins.size() << " and " << xmaxs.size() << ". Defaulting to automatic ranges." << std::endl;
        }

        // match the sim error bars to the min 
       
        for ( size_t i = 0; i < h1s.size(); i++ )
        {
            if ( do_width_norm )
            {
                h1s[i] -> Scale( 1.0 / norms[i], "width" );
            }
            else 
            {
                h1s[i] -> Scale( 1.0 / norms[i] );
            }
            
            if ( do_yrange )
            {
                h1s[i] -> GetYaxis() -> SetRangeUser( yranges[CENTID].first, yranges[CENTID].second );
            }
            if ( do_xrange )           
            {
                h1s[i] -> GetXaxis() -> SetRangeUser( xranges[CENTID].first, xranges[CENTID].second );
            }
            for ( int b = 1; b <= h1s[0] -> GetNbinsX(); b++ )
            {
                double simerr = h1s[1] -> GetBinError( b );
                double simerr2 = h1s[2] -> GetBinError( b );
                double daterr = h1s[0] -> GetBinError( b );
                // std::cout << "Bin " << b << ": simerr = " << simerr << ", simerr2 = " << simerr2 << ", daterr = " << daterr << std::endl;
                double err = std::min( simerr, simerr2 );
                // double dataerr = 0.0;
                // double min_err = std::min( simerr, std::min( simerr2, dataerr ) );
                // double max_err = std::max( simerr, std::max( simerr2, dataerr ) );
                // double middle_err = 0;
                // for ( double err : { simerr, simerr2, dataerr } )
                // {
                //     if ( err != min_err && err != max_err )
                //     {
                //         middle_err = err;
                //         break;
                //     }
                // }
                // double err = middle_err > 0 ? middle_err : min_err > 0 ? min_err : max_err;
                h1s[1] -> SetBinError( b, simerr2 );
                h1s[2] -> SetBinError( b, simerr2 );
                
            }


            h1s[i] -> GetXaxis() -> SetTitle( x_title.c_str() );
            h1s[i] -> GetYaxis() -> SetTitle( y_title.c_str() );

            if ( do_ratio )
            {
                h1s[i] -> GetYaxis() -> SetTitleOffset( 1.1 );
            }

            h1s[i] -> SetLineColor( colors[i] );
            h1s[i] -> SetMarkerColor( colors[i] );
            h1s[i] -> SetMarkerStyle( markers[i] );

            if ( i == 0 )
            {
                h1s[i] -> Draw();
            }
            else
            {
                h1s[i] -> Draw("hist same");
            }

            if ( do_ratio && i > 0 )
            {
                auto h1_ratio = (TH1D*)h1s[i] -> Clone( Form("%s_ratio", h1s[i] -> GetName() ) );
                h1_ratio -> Divide( h1s[0] );
                h1_ratios.push_back( h1_ratio );
                
            }
        }

        // double x = 0.2, y = 0.88, dy = 0.06;
        for ( size_t i = 0; i < tags.size(); i++ ) {
            myText( xx1, yy1 - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
        }
        // cent tag
        myText( xx1, yy1 - tags.size() * (text_size*1.5), kBlack, CENTTAG.c_str() , text_size );
        for ( size_t i = 0; i < h1s.size(); i++ ) {
            myText( xx2, yy2 - i * (text_size2*1.5), colors[i], labels[i].c_str() , text_size2 );
        }

        // c -> Update();
        if ( do_ratio )
        {
            pad2 -> cd();
            for ( size_t i = 0; i < h1_ratios.size(); i++ )
            {
                h1_ratios[i] -> GetXaxis() -> SetTitle( x_title.c_str() );
                h1_ratios[i] -> GetYaxis() -> SetTitle( "Ratio" );
                h1_ratios[i] -> GetYaxis() -> SetRangeUser( 0, 2 );
                h1_ratios[i] -> GetXaxis() -> SetTitleSize( 0.1 );
                h1_ratios[i] -> GetYaxis() -> SetTitleSize( 0.1 );
                h1_ratios[i] -> GetXaxis() -> SetLabelSize( 0.1 );
                h1_ratios[i] -> GetYaxis() -> SetLabelSize( 0.1 );
                h1_ratios[i] -> GetYaxis() -> SetTitleOffset( 0.5 );
                h1_ratios[i] -> GetXaxis() -> SetTitleOffset( 0.9 );
                if ( do_yrange_ratio )
                {
                    h1_ratios[i] -> GetYaxis() -> SetRangeUser( yranges_ratio[i].first, yranges_ratio[i].second );
                }
                if ( do_xrange )
                {
                    h1_ratios[i] -> GetXaxis() -> SetRangeUser( xranges[CENTID].first, xranges[CENTID].second );
                }
                // do errors
                for ( int b = 1; b <= h1_ratios[i] -> GetNbinsX(); b++ )
                {
                    double simerr1 = h1_ratios[0] -> GetBinError( b );
                    double simerr2 = h1_ratios[1] -> GetBinError( b );
                    double daterr = h1_ratios[i] -> GetBinError( b );
                    double err = std::min( simerr1, simerr2 );
                    h1_ratios[i] -> SetBinError( b, err );
                    // double dataerr = 0.0;
                    
                    // double min_err = std::min( simerr1, std::min( simerr2, dataerr ) );
                    // double max_err = std::max( simerr1, std::max( simerr2, dataerr ) );
                    // double middle_err = 0;
                    // for ( double err : { simerr1, simerr2, data  

                }
                if ( i == 0 )
                {
                    h1_ratios[i] -> Draw("hist");
                }
                else
                {
                    h1_ratios[i] -> Draw("hist same");
                }
            }
            auto line = new TLine( h1_ratios[0] -> GetXaxis() -> GetXmin(), 1, h1_ratios[0] -> GetXaxis() -> GetXmax(), 1 );
            line -> SetLineStyle( 2 );
            line -> Draw("same");
            c -> Update();
        }

        c -> Print( Form("%s/%s_cent%d_%d.png", png_dir.c_str(), plotbase.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        c -> Print( Form("%s/%s_cent%d_%d.pdf", pdf_dir.c_str(), plotbase.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        
        delete c;
        if ( VERB > 0 ) std::cout << "\tFinished plotting for centrality bin: " << CENT_BINS[CENTID] << " - " << CENT_BINS[CENTID+1] << std::endl;
    }


    return 0;

}


int dphi_2sim( int runA , const std::string & typeA, int runB, const std::string & typeB , float dr = 0.4 , int datversion = 4 )
{
    std::cout << "Starting dphi_basic with Run " << runA << " (" << typeA << ") vs Run " << runB << " (" << typeB << ")" << std::endl;
    std::string simA = get_sim_name( runA, typeA );
    std::string simB = get_sim_name( runB, typeB );
    std::string datA = get_dat_name( dr, datversion );
    std::cout << "Sim A: " << simA << ", Sim B: " << simB << ", Data: " << datA << std::endl;
    DR = dr;
    DATVERSION = datversion;

    png_dir = Form("/sphenix/user/tmengel/PPG14/macros/mc_data_comps/pngs_v2/run%d_%s_vs_run%d_%s_auau_dr%d_v%d", runA, typeA.c_str(), runB, typeB.c_str() , (int)(dr*10), datversion );
    pdf_dir = Form("/sphenix/user/tmengel/PPG14/macros/mc_data_comps/pdfs_v2/run%d_%s_vs_run%d_%s_auau_dr%d_v%d", runA, typeA.c_str(), runB, typeB.c_str() , (int)(dr*10), datversion );
    // pnq_dir = Form("%s/run%d_%s_vs_run%d_%s_auau_dr%d_v%d", _png_dir.c_str(), runA, typeA.c_str(), runB, typeB.c_str() , (int)(dr*10), datversion );
    // pdf_dir = Form("%s/run%d_%s_vs_run%d_%s_auau_dr%d_v%d", _pdf_dir.c_str(), runA, typeA.c_str(), runB, typeB.c_str() , (int)(dr*10), datversion );
    gSystem -> Exec( Form("mkdir -p %s", png_dir.c_str()) );
    gSystem -> Exec( Form("mkdir -p %s", pdf_dir.c_str()) );    
   
    gSystem -> Exec( Form("rm -f %s/*.png", png_dir.c_str() ) );
    gSystem -> Exec( Form("rm -f %s/*.pdf", pdf_dir.c_str() ) );
   

    std::cout << "Starting dphi comparisons for Run " << runA << " (" << typeA << ") vs Run " << runB << " (" << typeB << ")" << std::endl;
    th1d_comps(
        "h1_dphi", "h1_sumeT_reweighted",  // norm
        "#Delta#phi", // x_title
        "1/N_{trig} dN_{assoc.}/d#Delta#phi", // y_title
        Form("dphi_incl_comp_run%d_%s_vs_run%d_%s", runA, typeA.c_str(), runB, typeB.c_str() ), // plotbase
        true, // do_ratio
        false, // logy
        true, // do_width_norm
        0.18, 0.88, 0.04, // xx1
        0.45, 0.88, 0.04, // xx2
        { SPHENIXTAG, DATATAG, "Inclusive #Delta#phi", PT1TAG, PT2TAG }, // tags
        runA, typeA, "weight", false, // runnumA, typeA, weightA, truthA
        runB, typeB, "weight", true, // runnumB, typeB, weightB, truthB
        { -0.02 }, { 1.7, 1.5, 0.8, 0.5 }, // ymins, ymaxs
        { -0.01  }, { 1.99 } 
    );

    std::cout << "Starting dphi_deta comparisons for Run " << runA << " (" << typeA << ") vs Run " << runB << " (" << typeB << ")" << std::endl;
    th1d_comps(
        "h1_dphi_deta", "h1_sumeT_reweighted",  // norm
        "#Delta#phi", // x_title
        "1/N_{trig} dN_{assoc.}/d#Delta#phi", // y_title
        Form("dphi_deta_comp_run%d_%s_vs_run%d_%s", runA, typeA.c_str(), runB, typeB.c_str() ), // plotbase
        true, // do_ratio
        false, // logy
        true, // do_width_norm
        0.18, 0.88, 0.04, // xx1
        0.45, 0.88, 0.04, // xx2
        { SPHENIXTAG, DATATAG, "Inclusive #Delta#phi, |#Delta#eta| < 0.8", PT1TAG, PT2TAG }, // tags
        runA, typeA, "weight", false, // runnumA, typeA, weightA, truthA
        runB, typeB, "weight", true, // runnumB, typeB, weightB, truthB
        { -0.02 }, { 0.5, 0.5, 0.5, 0.5 }, // ymins, ymaxs
        { -0.01  }, { 1.99 } 
    );

    std::cout << "Starting dphi_deta comparisons for Run " << runA << " (" << typeA << ") vs Run " << runB << " (" << typeB << ")" << std::endl;
    th1d_comps(
        "h1_dphi_excl", "h1_sumeT_reweighted",  // norm
        "#Delta#phi", // x_title
        "1/N_{trig} dN_{assoc.}/d#Delta#phi", // y_title
        Form("dphi_excl_comp_run%d_%s_vs_run%d_%s", runA, typeA.c_str(), runB, typeB.c_str() ), // plotbase
        true, // do_ratio
        false, // logy
        true, // do_width_norm
        0.18, 0.88, 0.04, // xx1
        0.45, 0.88, 0.04, // xx2
        { SPHENIXTAG, DATATAG, "Exclusive #Delta#phi", PT1TAG, PT2TAG }, // tags
        runA, typeA, "weight", false, // runnumA, typeA, weightA, truthA
        runB, typeB, "weight", true,
        { -0.02 }, { 1.0, 1.0, 0.5, 0.5 }, // ymins, ymaxs
        { -0.01  }, { 1.99 } 
    );

    std::cout << "Starting sumET comparisons for Run " << runA << " (" << typeA << ") vs Run " << runB << " (" << typeB << ")" << std::endl;
    th1d_comps(
        "h1_sumeT_reweighted", "integral",  // norm
        "#Sigma E_{T} (GeV)", // x_title
        "Probability", // y_title
        Form("sumet_comp_run%d_%s_vs_run%d_%s", runA, typeA.c_str(), runB, typeB.c_str() ), // plotbase
        false, // do_ratio
        true, // logy
        false, // do_width_norm
        0.18, 0.88, 0.04, // xx1
        0.5, 0.88, 0.04, // xx2
        { SPHENIXTAG, DATATAG }, // tags
         runA, typeA, "weight", false, // runnumA, typeA, weightA, truthA
        runB, typeB, "weight", true, // runnumB, typeB, weightB, truthB
        { 1e-3 }, { 1e0 }, // ymins, ymaxs
        { 0.89  }, { 1.11 } 
    );

    return 0;
} 

double flowFunction( double * x, double * par )
{
    double phi = x[0];
    double N = par[0];
    double v2 = par[1];
    double v3 = par[2];
    double v4 = par[3];
    return N*(1 + 2*v2*cos( 2*phi ) + 2*v3*cos( 3*phi ) + 2*v4*cos( 4*phi ) );
}

int dphi_sub(
    const std::string & h1_name = "h1_dphi", const std::string & norm = "h1_sumeT_reweighted",
    const std::string & x_title = "#Delta#phi", const std::string & y_title = "Counts",
    const std::string & plotbase = "dphi_comparison", 
    const bool do_ratio = true, 
    const bool logy = false, 
    const bool do_width_norm = true,
    const double xx1 = 0.2, const double yy1 = 0.85, const double text_size = 0.04,
    const double xx2 = 0.5, const double yy2 = 0.85, const double text_size2 = 0.03,
    const std::vector< std::string > & tags = { SPHENIXTAG, DATATAG, "Inclusive #Delta#phi", PT1TAG, PT2TAG },
    int runnumA = 31, const std::string & typeA = "scaled", const std::string & wA = "weight", const bool truthA = false,
    int runnumB = -1, const std::string  & typeB = "" , const std::string & wB = "weight", const bool truthB = false,
    const std::vector< float > & ymins = {}, const std::vector< float > & ymaxs = {}, 
    const std::vector< float > & ymins_ratio = {}, const std::vector< float > & ymaxs_ratio = {},
    const std::vector< float > & xmins = {}, const std::vector< float > & xmaxs = {}
)
{
 
    const double YI = 1.0;
    const double YF = 1.5;
    const double FITA = 0.0;
    const double FITB = TMath::Pi() - 0.6;

    std::vector<std::string> histnames = { "h1_dphi_excl", "h1_dphi_deta" };
    std::vector<std::string> histnames_truth {};
    
    for ( const auto & hname : histnames )
    {
        histnames_truth.push_back( hname + "_truth" );
    }

    for ( int CENTID = 0; CENTID < NCENT_BINS; ++CENTID )
    {
        auto datfile = get_dphi_file( get_dat_name( DR, DATVERSION , _PT1_THRES ), CENTID, "weight", "" );
        auto simfile = get_dphi_file( get_sim_name( runnumA, typeA.c_str(), _PT1_THRES ), 
                                        CENTID, "weight" , get_dat_name( DR, DATVERSION , _PT1_THRES ) );
        
        // load histos 
        std::vector< TH1D * > h1s_data {};
        std::vector< TH1D * > h1s_sim {};
        std::vector< TH1D * > h1s_sim_truth {};
        
        for ( size_t i = 0; i < histnames.size(); i++ )
        {
            auto h1_data = (TH1D*)load_1d( datfile, histnames[i] , Form("%s_data_cent%d_%d", histnames[i].c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
            auto h1_sim = (TH1D*)load_1d( simfile, histnames[i] , Form("%s_sim_cent%d_%d", histnames[i].c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
            auto h1_sim_truth = (TH1D*)load_1d( simfile, histnames_truth[i] , Form("%s_sim_truth_cent%d_%d", histnames_truth[i].c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
            if ( !h1_data || !h1_sim || !h1_sim_truth ) 
            { 
                std::cerr << "Error: Could not load all histograms for " << histnames[i] << " in centrality bin: " << CENT_BINS[CENTID] << " - " << CENT_BINS[CENTID+1] << std::endl; 
                continue; 
            }
            h1s_data.push_back( h1_data );
            h1s_sim.push_back( h1_sim );
            h1s_sim_truth.push_back( h1_sim_truth );
        }

        std::vector< std::string > labels {};
        for ( const auto & hname : histnames )
        {
            labels.push_back( get_label( hname ) );
        }

        auto h1_sumeT_reweighted_data = (TH1D*)load_1d( 
            datfile, "h1_sumeT_reweighted" , 
            Form("h1_sumeT_reweighted_data_cent%d_%d", (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        auto h1_sumeT_reweighted_sim = (TH1D*)load_1d( 
            simfile, "h1_sumeT_reweighted" , 
            Form("h1_sumeT_reweighted_sim_cent%d_%d", (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        auto h1_sumeT_reweighted_sim_truth = (TH1D*)load_1d( 
            simfile, "h1_sumeT_reweighted_truth" , 
            Form("h1_sumeT_reweighted_sim_truth_cent%d_%d", (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        if ( !h1_sumeT_reweighted_data || !h1_sumeT_reweighted_sim || !h1_sumeT_reweighted_sim_truth ) 
        { 
            std::cerr << "Error: Could not load normalization histograms for centrality bin: " << CENT_BINS[CENTID] << " - " << CENT_BINS[CENTID+1] << std::endl; 
            continue; 
        }
        std::vector< double > norms = {
            h1_sumeT_reweighted_data -> Integral(),
            h1_sumeT_reweighted_sim -> Integral(),
            h1_sumeT_reweighted_sim_truth -> Integral()
        };

        h1s_sim[0] -> Scale( 1.0/3e6 );
        h1s_sim[1] -> Scale( 1.0/3e6 );
        h1s_sim_truth[0] -> Scale( 1.0/3e6 );
        // h1_sub -> Scale( 1.0/3e6 );
        // get the yeild from YI to YF of deta 
        double sim_yield = h1s_sim[1] -> Integral( h1s_sim[1] -> FindBin( YI ), h1s_sim[1] -> FindBin( YF ) );
        double sim_yield_excl = h1s_sim[0] -> Integral( h1s_sim[0] -> FindBin( YI ), h1s_sim[0] -> FindBin( YF ) );
        // scale up deta to match exclu
        double scale = sim_yield_excl / sim_yield;
        h1s_sim[1] -> Scale( scale );

        // fit the sim deta with the flow function and get the fit parameters
        TF1 * fit_func = new TF1( "fit_func", flowFunction, 0.0, TMath::Pi(), 4 );
        fit_func -> SetParameters( 1.0, 0.1, 0.05 , 0.02 );
        h1s_sim[1] -> Fit( fit_func, "RNIL", "", FITA, FITB );

        auto h1_sub = (TH1D*)h1s_sim[0] -> Clone( Form("%s_sub", h1s_sim[0] -> GetName() ) );
        for ( int b = 1; b <= h1_sub -> GetNbinsX(); b++ )
        {
            double n = h1_sub -> GetBinContent( b );
            double phi = h1_sub -> GetXaxis() -> GetBinCenter( b );
            double bg = fit_func -> Eval( phi );
            double sub = n - bg;
            h1_sub -> SetBinContent( b, sub );
            h1_sub -> SetBinError( b, h1s_sim[0] -> GetBinError( b ) );
        }


        std::cout << "Centrality: " << CENT_BINS[CENTID] << " - " << CENT_BINS[CENTID+1] << std::endl;

        
        // h1s_sim[0] -> Scale( 1.0 / h1_sumeT_reweighted_sim_truth -> Integral() , "width" );
        // h1s_sim[1] -> Scale( 1.0 / h1_sumeT_reweighted_sim_truth -> Integral() , "width" );
        // h1s_sim_truth[0] -> Scale( 1.0 / h1_sumeT_reweighted_sim_truth -> Integral() , "width" );
        // h1_sub -> Scale( 1.0 / h1_sumeT_reweighted_sim_truth -> Integral() , "width" );
        
        std::vector< TH1D * > h1s { h1s_sim[0], h1s_sim[1], h1s_sim_truth[0] , h1_sub };

        std::string CENTTAG = Form("%d-%d%%", int(CENT_BINS[CENTID]), int(CENT_BINS[CENTID+1]) );

        TCanvas * c = nullptr;
        if ( do_ratio ) c = new TCanvas( "c", "c", 1200, 1200 );
        else c = new TCanvas( "c", "c", 1200,800 );
        gPad -> SetRightMargin( 0.05 );
        c -> cd();
        TPad * pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
        TPad * pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.3);
        std::vector< TH1D * > h1_ratios {};
        if ( do_ratio )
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
        else
        {
            c->cd();
            gPad -> SetRightMargin( 0.05 );
            gPad -> SetLeftMargin( 0.15 );
            gPad -> SetBottomMargin( 0.15 );
            gPad -> SetTopMargin( 0.05 );
            c -> cd();
        }
        if ( logy )
        {
            // pad1 -> SetLogy();
            if ( do_ratio ) pad1 -> SetLogy();
            else c -> SetLogy();
        }

        h1s[0] -> GetXaxis() -> SetTitle( x_title.c_str() );
        h1s[0] -> GetYaxis() -> SetTitle( y_title.c_str() );
        h1s[0] -> GetYaxis() -> SetTitleOffset( 1.1 );
        h1s[0] -> GetXaxis() -> SetTitleOffset( 0.9 );
        h1s[0] -> GetYaxis() -> SetRangeUser( -h1s[0] -> GetMaximum()*0.1, h1s[0] -> GetMaximum()*1.2 );
        for ( size_t i = 0; i < h1s.size(); i++ )
        {
            
            h1s[i] -> SetLineColor( colors[i] );
            h1s[i] -> SetMarkerColor( colors[i] );
            h1s[i] -> SetMarkerStyle( markers[i] );
            
            if ( do_ratio )
            {
                // divide by truth 
                auto h1_ratio = (TH1D*)h1s[i] -> Clone( Form("%s_ratio", h1s[i] -> GetName() ) );
                h1_ratio -> Divide( h1s[2] );
                if ( i != 2 )h1_ratios.push_back( h1_ratio );
            }
            // h1s[i] -> Scale( 1.0 / norms[i] , "width" );
            if ( i == 0 )
            {
                h1s[i] -> Draw();
            }
            else if ( i == 3 )
            {
                h1s[i] -> Draw("same");
            }
            else
            {
                h1s[i] -> Draw("hist same");
            }
        }
        // h1s_data[0] -> Draw("same");
        // fit_func -> FixParameter( 1, fit_func -> GetParameter( 1 ) );
        // fit_func -> FixParameter( 2, fit_func -> GetParameter( 2 ) );
        // fit_func -> FixParameter( 3, fit_func -> GetParameter( 3 ) );
        // h1s_sim[1] -> Fit( fit_func, "RNIL", "", FITA, FITB );
        // fit_func -> SetParameter( 0, fit_func -> GetParameter( 0 )/( h1_sumeT_reweighted_sim -> Integral() * h1s_sim[1] -> GetBinWidth(1) ) );
        // fit_func -> SetParameter( 
        auto fitdraw = new TF1( "fitdraw", flowFunction, FITA, FITB, 4 );
        fitdraw -> SetParameters( fit_func -> GetParameter( 0 ), fit_func -> GetParameter( 1 ), fit_func -> GetParameter( 2 ), fit_func -> GetParameter( 3 ) );
        fitdraw -> SetLineStyle( 1 );
        fitdraw -> SetLineColor( kRed );
        fitdraw -> Draw("same");
        auto fitdraw2 = new TF1( "fitdraw2", flowFunction, FITB, TMath::Pi(), 4 );
        fitdraw2 -> SetParameters( fit_func -> GetParameter( 0 ), fit_func -> GetParameter( 1 ), fit_func -> GetParameter( 2 ), fit_func -> GetParameter( 3 ) );
        fitdraw2 -> SetLineStyle( 3 );
        fitdraw2 -> SetLineColor( kRed );
        fitdraw2 -> Draw("same");   

        // fit_func -> SetLineStyle( 2 );
        // fit_func -> SetLineColor( kRed );
        // fit_func -> Draw("same");

        double x = 0.2, y = 0.88, dy = 0.06;
        for ( size_t i = 0; i < tags.size(); i++ ) {
            myText( xx1, yy1 - i * (text_size*1.5), kBlack, tags[i].c_str() , text_size );
        }
        
        myText( xx1, yy1 - tags.size() * (text_size*1.5), kBlack, CENTTAG.c_str() , text_size );
        // for ( size_t i = 0; i < h1s.size(); i++ ) {
        //     myText( xx2, yy2 - i * (text_size2*1.5), colors[i], labels[i].c_str() , text_size2 );
        // }
        labels = { "Exclusive #Delta#phi", "Inclusive #Delta#phi, |#Delta#eta| < 0.8 (Scaled)", "Truth-Matched Exclusive #Delta#phi", "Subtracted #Delta#phi" };
        for ( size_t i = 0; i < h1s.size(); i++ ) {
            myText( xx2, yy2 - i * (text_size2*1.5), colors[i], labels[i].c_str() , text_size2 );
        }   
        // myText( xx2, yy2 - (h1s.size()-1) * (text_size2*1.5), kMagenta, labels.back().c_str() , text_size2 );

        c -> Update();
        // std::vector<TH1D*> h1_ratios {};
        // for ( size_t i = 0; i < h1s.size(); i++ )
        // {
        //     if ( i == 0 ) continue;
        //     auto h1_ratio = (TH1D*)h1s[i] -> Clone( Form("%s_ratio", h1s[i] -> GetName() ) );
        //     h1_ratio -> Divide( h1s[0] );
        //     h1_ratios.push_back( h1_ratio );
        // }

        if ( do_ratio )
        {
            pad2 -> cd();
            for ( size_t i = 0; i < h1_ratios.size(); i++ )
            {
                h1_ratios[i] -> GetXaxis() -> SetTitle( x_title.c_str() );
                h1_ratios[i] -> GetYaxis() -> SetTitle( "Ratio" );
                h1_ratios[i] -> GetYaxis() -> SetRangeUser( 0.69, 1.31 );
                h1_ratios[i] -> GetXaxis() -> SetTitleSize( 0.1 );
                h1_ratios[i] -> GetYaxis() -> SetTitleSize( 0.1 );
                h1_ratios[i] -> GetXaxis() -> SetLabelSize( 0.1 );
                h1_ratios[i] -> GetYaxis() -> SetLabelSize( 0.1 );
                h1_ratios[i] -> GetYaxis() -> SetTitleOffset( 0.5 );
                h1_ratios[i] -> GetXaxis() -> SetTitleOffset( 0.9 );
               
                //zero out bins where the error is larger than the content or where x < 7/8 * pi
                // for ( int b = 1; b <= h1_ratios[i] -> GetNbinsX(); b++ )
                // {
                //     double x = h1_ratios[i] -> GetXaxis() -> GetBinCenter( b );
                //     double content = h1_ratios[i] -> GetBinContent( b );
                //     double error = h1_ratios[i] -> GetBinError( b );
                //     if (x < 7.0/8.0 * TMath::Pi() || error > content )
                //     {
                //         h1_ratios[i] -> SetBinContent( b, 0 );
                //         h1_ratios[i] -> SetBinError( b, 0 );
                //     }
                // }
                    
                if ( i == 0 )
                {
                    h1_ratios[i] -> Draw();
                }
                else if ( i == 2 )
                {
                    h1_ratios[i] -> Draw("same");
                }
                else
                {
                    h1_ratios[i] -> Draw("hist same");
                }
            }
            auto line = new TLine( h1_ratios[0] -> GetXaxis() -> GetXmin(), 1, h1_ratios[0] -> GetXaxis() -> GetXmax(), 1 );
            line -> SetLineStyle( 2 );
            line -> Draw("same");
            c -> Update();
        }
        c -> Print( Form("%s/sub_%s_cent%d_%d.png", png_dir.c_str(), plotbase.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        c -> Print( Form("%s/sub_%s_cent%d_%d.pdf", pdf_dir.c_str(), plotbase.c_str(), (int)CENT_BINS[CENTID], (int)CENT_BINS[CENTID+1] ) );
        
        delete c;
        if ( VERB > 0 ) std::cout << "\tFinished plotting for centrality bin: " << CENT_BINS[CENTID] << " - " << CENT_BINS[CENTID+1] << std::endl;
    }


    return 0;

}


int dphi_2sub( int runA , const std::string & typeA, int runB, const std::string & typeB , float dr = 0.4 , int datversion = 4 )
{
    std::cout << "Starting dphi_basic with Run " << runA << " (" << typeA << ") vs Run " << runB << " (" << typeB << ")" << std::endl;
    std::string simA = get_sim_name( runA, typeA );
    std::string simB = get_sim_name( runB, typeB );
    std::string datA = get_dat_name( dr, datversion );
    std::cout << "Sim A: " << simA << ", Sim B: " << simB << ", Data: " << datA << std::endl;
    DR = dr;
    DATVERSION = datversion;

    png_dir = Form("/sphenix/user/tmengel/PPG14/macros/mc_data_comps/pngs_v2/run%d_%s_vs_run%d_%s_auau_dr%d_v%d", runA, typeA.c_str(), runB, typeB.c_str() , (int)(dr*10), datversion );
    pdf_dir = Form("/sphenix/user/tmengel/PPG14/macros/mc_data_comps/pdfs_v2/run%d_%s_vs_run%d_%s_auau_dr%d_v%d", runA, typeA.c_str(), runB, typeB.c_str() , (int)(dr*10), datversion );
  

    std::cout << "Starting dphi_deta comparisons for Run " << runA << " (" << typeA << ") vs Run " << runB << " (" << typeB << ")" << std::endl;
    dphi_sub(
        "h1_dphi_excl", "h1_sumeT_reweighted",  // norm
        "#Delta#phi", // x_title
        "Counts", // y_title
        Form("dphi_excl_comp_run%d_%s_vs_run%d_%s", runA, typeA.c_str(), runB, typeB.c_str() ), // plotbase
        true, // do_ratio
        false, // logy
        true, // do_width_norm
        0.18, 0.88, 0.04, // xx1
        0.45, 0.88, 0.04, // xx2
        { SPHENIXTAG, DATATAG, "Exclusive #Delta#phi", PT1TAG, PT2TAG }, // tags
        runA, typeA, "weight", false, // runnumA, typeA, weightA, truthA
        runB, typeB, "weight", true, // runnumB, typeB, weightB, truthB
        { -0.02 }, { 1.0, 1.0, 0.5, 0.5 }, // ymins, ymaxs
        { -0.01  }, { 1.99 } 
    );

   
    return 0;
} 

int dphi_wcomp()
{
   

    gErrorIgnoreLevel = kWarning;
    if ( gSystem -> AccessPathName( dphi_dir.c_str() )  || false )
    {
        std::cout << "dphi directory does not exist. Running dphi_init to create dphi files..." << std::endl;
        dphi_init();
    }
    // dphi_init();

    SetsPhenixStyle();

    int runA = 31;
    int runB = 36;
    std::string typeA = "scaled";
    std::string typeB = "scaled";
    // dphi_2sim( runA, typeA, runB, typeB , 0.4, 4 );
    // dphi_2sub( runB, typeB, runA, typeA , 0.4, 4 );

    runA = 31;
    runB = 31;
    typeA = "scaled";
    typeB = "scaled";
    dphi_2sim( runA, typeA, runB, typeB , 0.4, 4 );
    dphi_2sub( runA, typeA, runB, typeB , 0.4, 4 );
    
    
    // runA = 31;
    // runB = 31;
    // typeA = "dr03_matched";
    // typeB = "dr03_scaled";
    // dphi_2sim( runA, typeA, runB, typeB , 0.3, 2 );



    return 0;
}


#endif // __DPHI_C__