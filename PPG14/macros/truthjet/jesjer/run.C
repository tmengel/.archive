#ifndef _SKIM_JET_C_
#define _SKIM_JET_C_

#include <AnaUtils.h>

#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

const double dpsi_bins[] = { 0.0, TMath::Pi()/6.0, TMath::Pi()/3.0, TMath::Pi()/2.0 };
const int n_dpsi_bins = sizeof(dpsi_bins)/sizeof(double);


inline int jesjer( const std::string & infile, const std::string & outfile ) {

    auto fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || !fin->IsOpen() ) { std::cerr << "Error: Could not open input file: " << infile << std::endl; return -1; }   
    auto t = (TTree*)fin->Get("T");
    if ( !t ) { std::cerr << "Error: Could not find T in file: " << infile << std::endl; return -1; }    
    int nentries = t -> GetEntries();
    if ( nentries < 1 ) { std::cerr << "Error: No entries in TTree." << std::endl; return -1; }

    double weight       = 0.0;
    int cent            = -1;
    float zvrtx         = 0.0;
    float psi2_truth    = 0.0;
    float psi2_sepd     = 0.0;
    float sumeT         = 0.0;
    
    std::vector< float > * tj_e                 = nullptr;
    std::vector< float > * tj_pt                = nullptr;
    std::vector< float > * tj_eta               = nullptr;
    std::vector< float > * tj_phi               = nullptr;
    std::vector< float > * tj_dpsi2_truth       = nullptr;
    std::vector< float > * tj_dpsi2_sepd        = nullptr;

    std::vector< float > * rj_e                 = nullptr;
    std::vector< float > * rj_pt                = nullptr;
    std::vector< float > * rj_eta               = nullptr;
    std::vector< float > * rj_phi               = nullptr;
    std::vector< float > * rj_un_pt             = nullptr;
    std::vector< float > * rj_un_e              = nullptr;
    std::vector< float > * rj_dpsi2_truth       = nullptr;
    std::vector< float > * rj_dpsi2_sepd        = nullptr;

    t -> SetBranchAddress( "weight", &weight );
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchAddress( "cent", &cent );
    t -> SetBranchAddress( "psi2_truth", &psi2_truth );
    t -> SetBranchAddress( "psi2_sepd", &psi2_sepd );
    t -> SetBranchAddress( "sumeT", &sumeT );
    t -> SetBranchAddress( "rj_e", &rj_e );
    t -> SetBranchAddress( "rj_pt", &rj_pt );
    t -> SetBranchAddress( "rj_eta", &rj_eta );
    t -> SetBranchAddress( "rj_phi", &rj_phi );
    t -> SetBranchAddress( "rj_un_pt", &rj_un_pt );
    t -> SetBranchAddress( "rj_un_e", &rj_un_e );
    t -> SetBranchAddress( "rj_dpsi2_truth", &rj_dpsi2_truth );
    t -> SetBranchAddress( "rj_dpsi2_sepd", &rj_dpsi2_sepd );
    t -> SetBranchAddress( "tj_e", &tj_e );
    t -> SetBranchAddress( "tj_pt", &tj_pt );
    t -> SetBranchAddress( "tj_eta", &tj_eta );
    t -> SetBranchAddress( "tj_phi", &tj_phi );
    t -> SetBranchAddress( "tj_dpsi2_truth", &tj_dpsi2_truth );
    t -> SetBranchAddress( "tj_dpsi2_sepd", &tj_dpsi2_sepd );
      
    const double CENT_MIN = 0.0;
    const double CENT_MAX = 100.0;
    const double CENT_BINW = 10.0;
    const int N_CENT_BINS = (CENT_MAX - CENT_MIN) / CENT_BINW;
    double CENT_BINS[N_CENT_BINS+1];
    for ( int i = 0; i <= N_CENT_BINS; ++i ) { CENT_BINS[i] = CENT_MIN + i * CENT_BINW; }

    const double PT_TRUTH_MIN = 0.0;
    const double PT_TRUTH_MAX = 100.0;
    const double PT_TRUTH_BINW = 2.0;
    const int N_PT_TRUTH_BINS = (PT_TRUTH_MAX - PT_TRUTH_MIN) / PT_TRUTH_BINW;
    double PT_TRUTH_BINS[N_PT_TRUTH_BINS+1];
    for ( int i = 0; i <= N_PT_TRUTH_BINS; ++i ) { PT_TRUTH_BINS[i] = PT_TRUTH_MIN + i * PT_TRUTH_BINW; }

    const double RES_MIN = 0.0;
    const double RES_MAX = 3.0;
    const double RES_BINW = 0.01;
    const int N_RES_BINS = (RES_MAX - RES_MIN) / RES_BINW;
    double RES_BINS[N_RES_BINS+1];
    for ( int i = 0; i <= N_RES_BINS; ++i ) { RES_BINS[i] = RES_MIN + i * RES_BINW; }
   
    const double DPSI_BINS[] = { -TMath::Pi(), 0.0, TMath::Pi()/6.0, TMath::Pi()/3.0, TMath::Pi()/2.0 , TMath::Pi() };
    const int N_DPSI_BINS = sizeof(DPSI_BINS)/sizeof(double) - 1;

    const double SUB_MIN = -100.0;
    const double SUB_MAX = 100.0;
    const double SUB_BINW = 1.0;
    const int N_SUB_BINS = (SUB_MAX - SUB_MIN) / SUB_BINW;
    double SUB_BINS[N_SUB_BINS+1];
    for ( int i = 0; i <= N_SUB_BINS; ++i ) { SUB_BINS[i] = SUB_MIN + i * SUB_BINW; }
    
    TH3D * h3_pt_truth_res_cent[4];
    TH3D * h3_pt_truth_res_cent_recodspi2[4];
    std::vector< std::string > reslabs = { "all", "ip", "mp", "op" };
    for ( int i = 0; i < 4; ++i )
    {
        h3_pt_truth_res_cent[i] = new TH3D( Form("h3_pt_res_cent_%s", reslabs[i].c_str()), 
        Form("h3_pt_res_cent_%s", reslabs[i].c_str()), 
            N_PT_TRUTH_BINS, PT_TRUTH_BINS,
            N_RES_BINS, RES_BINS,
            N_CENT_BINS, CENT_BINS
        );
        h3_pt_truth_res_cent[i]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
        h3_pt_truth_res_cent[i]->GetYaxis()->SetTitle("p_{T,reco} / p_{T,truth}");
        h3_pt_truth_res_cent[i]->GetZaxis()->SetTitle("Centrality (%)");
        h3_pt_truth_res_cent_recodspi2[i] = new TH3D( Form("h3_pt_res_cent_recodpsi2_%s", reslabs[i].c_str()), 
        Form("h3_pt_res_cent_recodpsi2_%s", reslabs[i].c_str()), 
            N_PT_TRUTH_BINS, PT_TRUTH_BINS,
            N_RES_BINS, RES_BINS,
            N_CENT_BINS, CENT_BINS
        );
        h3_pt_truth_res_cent_recodspi2[i]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
        h3_pt_truth_res_cent_recodspi2[i]->GetYaxis()->SetTitle("p_{T,reco} / p_{T,truth}");
        h3_pt_truth_res_cent_recodspi2[i]->GetZaxis()->SetTitle("Centrality (%)");

    }

    // lopp
    for ( int ientry = 0; ientry < nentries; ++ientry )
    {
        
        if ( ientry % (nentries/10) == 0 ) { std::cout << "Processing entry " << ientry << " / " << nentries << " (" << (ientry*100.0/nentries) << "%)" << std::endl; }
        t ->GetEntry(ientry);

        for ( size_t itjet = 0; itjet < tj_pt->size(); ++itjet )
        {
            float tpt = tj_pt->at(itjet);
            float rpt = rj_pt->at(itjet);
            float res = rpt / tpt;
            
            h3_pt_truth_res_cent[0]->Fill( tpt, res, cent, weight );
            h3_pt_truth_res_cent_recodspi2[0]->Fill( tpt, res, cent, weight );

            auto dpsi2 = tj_dpsi2_truth->at(itjet);
            if ( dpsi2 < TMath::Pi()/6.0 ) {
                h3_pt_truth_res_cent[1]->Fill( tpt, res, cent, weight );
            } else if ( dpsi2 < TMath::Pi()/3.0 ) {
                h3_pt_truth_res_cent[2]->Fill( tpt, res, cent, weight );
            } else if ( dpsi2 < TMath::Pi()/2.0 ) {
                h3_pt_truth_res_cent[3]->Fill( tpt, res, cent, weight );
            }

            auto dpsi2_reco = rj_dpsi2_truth->at(itjet);
            if ( dpsi2_reco < TMath::Pi()/6.0 ) {
                h3_pt_truth_res_cent_recodspi2[1]->Fill( tpt, res, cent, weight );
            } else if ( dpsi2_reco < TMath::Pi()/3.0 ) {
                h3_pt_truth_res_cent_recodspi2[2]->Fill( tpt, res, cent, weight );
            } else if ( dpsi2_reco < TMath::Pi()/2.0 ) {
                h3_pt_truth_res_cent_recodspi2[3]->Fill( tpt, res, cent, weight );
            }

        }
    }
    // end event loop
    std::cout << "Event loop complete. Starting output file writing..." << std::endl;
    TH1D * h1_jes_cent[N_CENT_BINS][4];
    TH1D * h1_jer_cent[N_CENT_BINS][4];
    TH1D * h1_jes_cent_recodpsi2[N_CENT_BINS][4];
    TH1D * h1_jer_cent_recodpsi2[N_CENT_BINS][4];
    for ( int i = 0; i < 4; ++i )
    {
               
        for ( int ibin = 1; ibin <= h3_pt_truth_res_cent[i]->GetZaxis()->GetNbins(); ++ibin )
        {       
           

            h1_jes_cent[ibin-1][i] = new TH1D( Form("h1_jes_cent%d_%d", i,ibin), Form("h1_jes_cent%d_%d", i,ibin), N_PT_TRUTH_BINS, PT_TRUTH_BINS );
            h1_jer_cent[ibin-1][i] = new TH1D( Form("h1_jer_cent%d_%d", i,ibin), Form("h1_jer_cent%d_%d", i,ibin), N_PT_TRUTH_BINS, PT_TRUTH_BINS );
            h1_jes_cent_recodpsi2[ibin-1][i] = new TH1D( Form("h1_jes_cent%d_recodpsi2_%d", i,ibin), Form("h1_jes_cent%d_recodpsi2_%d", i,ibin), N_PT_TRUTH_BINS, PT_TRUTH_BINS );
            h1_jer_cent_recodpsi2[ibin-1][i] = new TH1D( Form("h1_jer_cent%d_recodpsi2_%d", i,ibin), Form("h1_jer_cent%d_recodpsi2_%d", i,ibin), N_PT_TRUTH_BINS, PT_TRUTH_BINS );
    

            for ( int jbin = 1; jbin <= h3_pt_truth_res_cent[i]->GetXaxis()->GetNbins(); ++jbin )
            {
                h3_pt_truth_res_cent[i]->GetZaxis()->SetRange( ibin, ibin );
                h3_pt_truth_res_cent_recodspi2[i]->GetZaxis()->SetRange( ibin, ibin );
                h3_pt_truth_res_cent[i]->GetXaxis()->SetRange( jbin, jbin );
                h3_pt_truth_res_cent_recodspi2[i]->GetXaxis()->SetRange( jbin, jbin );

                auto h1_proj_jes = (TH1D*)h3_pt_truth_res_cent[i]->Project3D("y");
                auto h1_proj_jes_recodpsi2 = (TH1D*)h3_pt_truth_res_cent_recodspi2[i]->Project3D("y");
                
                auto f1_gaus = new TF1( Form("f1_gaus_cent%d_%d", i,ibin), "gaus", RES_MIN, RES_MAX );
                h1_proj_jes->Fit( f1_gaus, "Q0R","", RES_MIN, RES_MAX );
                h1_proj_jes->Fit( f1_gaus, "Q0R","", f1_gaus->GetParameter(1) - 1.5*f1_gaus->GetParameter(2), f1_gaus->GetParameter(1) + 1.5*f1_gaus->GetParameter(2) );
                h1_jes_cent[ibin-1][i]->SetBinContent( jbin, f1_gaus->GetParameter(1) );
                h1_jes_cent[ibin-1][i]->SetBinError( jbin, f1_gaus->GetParError(1) );
                h1_jer_cent[ibin-1][i]->SetBinContent( jbin, f1_gaus->GetParameter(2) / f1_gaus->GetParameter(1) );
                h1_jer_cent[ibin-1][i]->SetBinError( jbin, sqrt( pow(f1_gaus->GetParError(2) / f1_gaus->GetParameter(1), 2) + pow(f1_gaus->GetParameter(2) * f1_gaus->GetParError(1) / (f1_gaus->GetParameter(1)*f1_gaus->GetParameter(1)), 2)) );
                h1_proj_jes_recodpsi2->Fit( f1_gaus, "Q0R","", RES_MIN, RES_MAX );
                h1_proj_jes_recodpsi2->Fit( f1_gaus, "Q0R","", f1_gaus->GetParameter(1) - 1.5*f1_gaus->GetParameter(2), f1_gaus->GetParameter(1) + 1.5*f1_gaus->GetParameter(2) );
                h1_jes_cent_recodpsi2[ibin-1][i]->SetBinContent( jbin, f1_gaus->GetParameter(1) );
                h1_jes_cent_recodpsi2[ibin-1][i]->SetBinError( jbin, f1_gaus->GetParError(1) );
                h1_jer_cent_recodpsi2[ibin-1][i]->SetBinContent( jbin, f1_gaus->GetParameter(2) / f1_gaus->GetParameter(1) );
                h1_jer_cent_recodpsi2[ibin-1][i]->SetBinError( jbin, sqrt( pow(f1_gaus->GetParError(2) / f1_gaus->GetParameter(1), 2) + pow(f1_gaus->GetParameter(2) * f1_gaus->GetParError(1) / (f1_gaus->GetParameter(1)*f1_gaus->GetParameter(1)), 2)) );
            }
        }
    }

    TH1D * h1_jes_ipop_ratio[N_CENT_BINS];
    TH1D * h1_jes_ipop_ratio_recodpsi2[N_CENT_BINS];
    for( int ibin = 1; ibin <= h3_pt_truth_res_cent[0]->GetZaxis()->GetNbins(); ++ibin )
    {
        h1_jes_ipop_ratio[ibin-1] = (TH1D*)h1_jes_cent[ibin-1][1]->Clone( Form("h1_jes_ipop_ratio_cent%d", ibin) );
        h1_jes_ipop_ratio[ibin-1]->SetName( Form("h1_jes_ipop_ratio_cent%d", ibin) );
        h1_jes_ipop_ratio[ibin-1]->SetTitle( Form("h1_jes_ipop_ratio_cent%d", ibin) );
        h1_jes_ipop_ratio[ibin-1]->Divide( h1_jes_cent[ibin-1][3] );
        h1_jes_ipop_ratio_recodpsi2[ibin-1] = (TH1D*)h1_jes_cent_recodpsi2[ibin-1][1]->Clone( Form("h1_jes_ipop_ratio_recodpsi2_cent%d", ibin) );
        h1_jes_ipop_ratio_recodpsi2[ibin-1]->SetName( Form("h1_jes_ipop_ratio_recodpsi2_cent%d", ibin) );
        h1_jes_ipop_ratio_recodpsi2[ibin-1]->SetTitle( Form("h1_jes_ipop_ratio_recodpsi2_cent%d", ibin) );
        h1_jes_ipop_ratio_recodpsi2[ibin-1]->Divide( h1_jes_cent_recodpsi2[ibin-1][3] );
    }

    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    fout->cd();
    for( int ibin = 1; ibin <= h3_pt_truth_res_cent[0]->GetZaxis()->GetNbins(); ++ibin )
    {
        h1_jes_ipop_ratio[ibin-1]->Write();
        h1_jes_ipop_ratio_recodpsi2[ibin-1]->Write();
        for ( int i = 0; i < 4; ++i )
        {
            h1_jes_cent[ibin-1][i]->Write();
            h1_jer_cent[ibin-1][i]->Write();
            h1_jes_cent_recodpsi2[ibin-1][i]->Write();
            h1_jer_cent_recodpsi2[ibin-1][i]->Write();
        }
    }
    for ( int i = 0; i < 4; ++i )
    {
        h3_pt_truth_res_cent[i]->Write();
        h3_pt_truth_res_cent_recodspi2[i]->Write();
    }
    fout->Close();
    fin->Close();
    std::cout << "Output file written: " << outfile << std::endl;
    return 0;
}

int run(){
    return jesjer( "/sphenix/user/tmengel/PPG14/macros/truthjet/rootfiles_v2/run31_april24_flow0_matched_v2_truth2reco.root", "flow0_ruth2reco_jesjer.root" );
}

#endif // _SKIM_JET_C_