#include <sPhenixStyle.C>

void myText( double x, double y, int color, const char * text, const float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

inline float deta_abs(const float eta1, const float eta2)
{
    return fabs(eta2 - eta1);
}
inline float dphi_wrap(const float phi1, const float phi2)
{
    float dphi = phi2-phi1;
    if (dphi > TMath::Pi())
    {
        dphi -= 2 * TMath::Pi();
    }
    if (dphi < -TMath::Pi())
    {
        dphi += 2 * TMath::Pi();
    }
    return fabs(dphi);
}
inline float calc_dr( const float eta1, const float phi1, const float eta2, const float phi2 )
{
    float dphi = dphi_wrap(phi1, phi2);
    float deta = deta_abs(eta1, eta2);
    return TMath::Sqrt(dphi*dphi + deta*deta);
}
inline float get_dpsi2( const float psi2, const float phi_jet )
{
    float psi2_mod = psi2 - TMath::Pi();
    if ( psi2 < 0 )
    {
        psi2_mod = psi2 + TMath::Pi();
    }
    float dA = dphi_wrap( phi_jet, psi2 );
    float dB = dphi_wrap( phi_jet, psi2_mod );
    float dmin = std::min( dA, dB );
    return fabs(dmin);
}
inline bool in_plane( const float psi2, const float phi_jet ) 
{
    float dpsi2 = get_dpsi2( psi2, phi_jet );
    return ( dpsi2 < TMath::Pi()/6.0f ); // in-plane if within 30 degrees of event plane
}

inline bool mid_plane( const float psi2, const float phi_jet ) 
{
    float dpsi2 = get_dpsi2( psi2, phi_jet );
    return ( dpsi2 >= TMath::Pi()/6.0f && dpsi2 < TMath::Pi()/3.0f ); // mid-plane if between 30 and 60 degrees from event plane
}
inline bool out_of_plane( const float psi2, const float phi_jet ) 
{
    float dpsi2 = get_dpsi2( psi2, phi_jet );
    return ( dpsi2 >= TMath::Pi()/3.0f ); // out-of-plane if greater than 60 degrees from event plane
}  

int JesJerAnaA( 
    const std::string & infile = "/sphenix/tg/tg01/jets/tmengel/mdc2/calov2/run31/hadded_v3_merged/flow0_hadded_v3_R02_all.root", 
    const std::string & outfile = "JesJerAnaOut/test.root"  
)
{
    std::cout << "Processing file: " << infile << std::endl;
    std::cout << "Output file: " << outfile << std::endl;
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

    std::cout << "Finished setting branch addresses." << std::endl;
    
    const double CENT_MIN = 0.0;
    const double CENT_MAX = 100.0;
    const double CENT_BINW = 10.0;
    const int N_CENT_BINS = (CENT_MAX - CENT_MIN) / CENT_BINW;
    double CENT_BINS[N_CENT_BINS+1];
    for ( int i = 0; i <= N_CENT_BINS; ++i ) { CENT_BINS[i] = CENT_MIN + i * CENT_BINW; }

    const double PT_TRUTH_MIN = 11.0;
    const double PT_TRUTH_MAX = 50.0;
    const double PT_TRUTH_BINW = 1.0;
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
    }
    TH2D * h2_pt_truth_cent = new TH2D( "h2_pt_truth_cent", "h2_pt_truth_cent", 
        N_PT_TRUTH_BINS, PT_TRUTH_BINS,
        N_CENT_BINS, CENT_BINS
    );
    h2_pt_truth_cent->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h2_pt_truth_cent->GetYaxis()->SetTitle("Centrality (%)");

    TH2D * h2_pt_reco_cent = new TH2D( "h2_pt_reco_cent", "h2_pt_reco_cent", 
        N_PT_TRUTH_BINS, PT_TRUTH_BINS,
        N_CENT_BINS, CENT_BINS
    );
    h2_pt_reco_cent->GetXaxis()->SetTitle("p_{T,reco} (GeV)");
    h2_pt_reco_cent->GetYaxis()->SetTitle("Centrality (%)");

    TH3D * h3_pt_truth_pt_reco_cent = new TH3D( "h3_pt_truth_pt_reco_cent", "h3_pt_truth_pt_reco_cent",
        N_PT_TRUTH_BINS, PT_TRUTH_BINS,
        N_PT_TRUTH_BINS, PT_TRUTH_BINS,
        N_CENT_BINS, CENT_BINS
    );
    h3_pt_truth_pt_reco_cent->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h3_pt_truth_pt_reco_cent->GetYaxis()->SetTitle("p_{T,reco} (GeV)");
    h3_pt_truth_pt_reco_cent->GetZaxis()->SetTitle("Centrality (%)");

    TH2D * h2_dpsi_cent = new TH2D( "h2_dpsi_cent", "h2_dpsi_cent",
        N_DPSI_BINS, DPSI_BINS,
        N_CENT_BINS, CENT_BINS
    );
    h2_dpsi_cent->GetXaxis()->SetTitle("#Delta#psi_{2} (rad)");
    h2_dpsi_cent->GetYaxis()->SetTitle("Centrality (%)");
    
    TH3D * h3_pt_reco_matched_sub_cent = new TH3D( "h3_pt_reco_matched_sub_cent", "h3_pt_reco_matched_sub_cent",
        N_PT_TRUTH_BINS, PT_TRUTH_BINS,
        N_SUB_BINS, SUB_BINS,
        N_CENT_BINS, CENT_BINS
    );
    h3_pt_reco_matched_sub_cent->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h3_pt_reco_matched_sub_cent->GetYaxis()->SetTitle("E_{sub} - E_{raw} (GeV)");
    h3_pt_reco_matched_sub_cent->GetZaxis()->SetTitle("Centrality (%)");

    TH3D * h3_pt_truth_dR_cent = new TH3D( "h3_pt_truth_dR_cent", "h3_pt_truth_dR_cent",
        N_PT_TRUTH_BINS, PT_TRUTH_BINS,
        N_RES_BINS, RES_BINS,
        N_CENT_BINS, CENT_BINS
    );
    h3_pt_truth_dR_cent->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h3_pt_truth_dR_cent->GetYaxis()->SetTitle("#DeltaR (reco, truth)");
    h3_pt_truth_dR_cent->GetZaxis()->SetTitle("Centrality (%)");

    std::cout << "Finished initializing histograms. Starting event loop..." << std::endl;
    t->GetEntry(0);
    for ( int ientry = 0; ientry < nentries; ++ientry )
    {
        
        if ( ientry % (nentries/10) == 0 ) { std::cout << "Processing entry " << ientry << " / " << nentries << " (" << (ientry*100.0/nentries) << "%)" << std::endl; }
        t ->GetEntry(ientry);

        // loop over truth jets
        for ( size_t itjet = 0; itjet < tj_pt->size(); ++itjet )
        {
            float tpt = tj_pt->at( itjet );
            float rpt = rj_pt->at( itjet);
            float res = rpt / tpt;
            h3_pt_truth_res_cent[0]->Fill( tpt, res, cent, weight );
            
            float reco_phi = rj_phi->at( itjet );
            if ( in_plane( psi2_sepd, reco_phi ) ) {
                h3_pt_truth_res_cent[1]->Fill( tpt, res, cent, weight );
            } else if ( mid_plane( psi2_sepd, reco_phi ) ) {
                h3_pt_truth_res_cent[2]->Fill( tpt, res, cent, weight );
            } else if ( out_of_plane( psi2_sepd, reco_phi ) ) {
                h3_pt_truth_res_cent[3]->Fill( tpt, res, cent, weight );
            }

            h2_pt_truth_cent->Fill( tpt, cent, weight );
            h2_pt_reco_cent->Fill( rpt, cent, weight );
        }
    } // end event loop
    std::cout << "Event loop complete." << std::endl;
    std::cout << "Event loop complete. Writing output file..." << std::endl;

    TH2D * h2_pt_truth_cent_jes[4];
    TH2D * h2_pt_truth_cent_jer[4];
    TF1 * f1_gaus = nullptr;
    TCanvas * c = nullptr;
    SetsPhenixStyle();

    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    for ( int i = 0; i < 4; ++i )
    {
        h2_pt_truth_cent_jes[i] = new TH2D( Form("h2_pt_truth_cent_jes_%s", reslabs[i].c_str()), 
        Form("h2_pt_truth_cent_jes_%s", reslabs[i].c_str()), 
            N_PT_TRUTH_BINS, PT_TRUTH_BINS,
            N_CENT_BINS, CENT_BINS
        );
        h2_pt_truth_cent_jes[i]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
        h2_pt_truth_cent_jes[i]->GetYaxis()->SetTitle("Centrality (%)");

        h2_pt_truth_cent_jer[i] = new TH2D( Form("h2_pt_truth_cent_jer_%s", reslabs[i].c_str()),
        Form("h2_pt_truth_cent_jer_%s", reslabs[i].c_str()), 
            N_PT_TRUTH_BINS, PT_TRUTH_BINS,
            N_CENT_BINS, CENT_BINS
        );
        h2_pt_truth_cent_jer[i]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
        h2_pt_truth_cent_jer[i]->GetYaxis()->SetTitle("Centrality (%)");

        // loop over cent bins (z)
        for ( int ibin = 1; ibin <= h3_pt_truth_res_cent[i]->GetZaxis()->GetNbins(); ++ibin )
        {                
            for ( int jbin = 1; jbin <= h3_pt_truth_res_cent[i]->GetXaxis()->GetNbins(); ++jbin )
            {
                auto pt_val = h3_pt_truth_res_cent[i]->GetXaxis()->GetBinCenter( jbin );
                auto cent_val = h3_pt_truth_res_cent[i]->GetZaxis()->GetBinCenter(ibin);
            
                h3_pt_truth_res_cent[i]->GetZaxis()->SetRange( ibin, ibin );
                h3_pt_truth_res_cent[i]->GetXaxis()->SetRange( jbin, jbin );

                auto h1_proj = (TH1D*)h3_pt_truth_res_cent[i]->Project3D("y");
                
                f1_gaus = new TF1( Form("f1_gaus_%s_cent%d_pt%d", reslabs[i].c_str(), (int)cent_val, (int)pt_val), "gaus", RES_MIN, RES_MAX );
    
                h1_proj->Fit( f1_gaus, "QR0L","", RES_MIN, RES_MAX );
                h1_proj->Fit( f1_gaus, "QR0L","", f1_gaus->GetParameter(1) - 1.5*f1_gaus->GetParameter(2), f1_gaus->GetParameter(1) + 1.5*f1_gaus->GetParameter(2) );
                f1_gaus->SetLineColor(kRed);
                f1_gaus->SetLineWidth(2);

                double mu_err = f1_gaus -> GetParError(1);
                double sigma_err = f1_gaus -> GetParError(2);
                double sigma = f1_gaus -> GetParameter(2);
                double mu = f1_gaus -> GetParameter(1);
                double jer = sigma / mu;
                double jes = mu;
                double djes = mu_err;
                double djer =( sigma_err / mu) + (sigma * mu_err)/ (mu*mu);
                
                h2_pt_truth_cent_jes[i]->SetBinContent( jbin, ibin, jes );
                h2_pt_truth_cent_jes[i]->SetBinError( jbin, ibin, djes );
                if( mu !=0 ) {
                    h2_pt_truth_cent_jer[i]->SetBinContent( jbin, ibin, jer );
                    h2_pt_truth_cent_jer[i]->SetBinError( jbin, ibin, djer );
                } else {
                    h2_pt_truth_cent_jer[i]->SetBinContent( jbin, ibin, 0 );
                    h2_pt_truth_cent_jer[i]->SetBinError( jbin, ibin, 0 );
                }
            }
        }

        fout->cd();
        h2_pt_truth_cent_jes[i]->Write();
        h2_pt_truth_cent_jer[i]->Write();
    }
    for ( int i = 0; i < 4; ++i )
    {
        for ( int ibin = 1; ibin <= h2_pt_truth_cent_jes[i]->GetYaxis()->GetNbins(); ++ibin )
        {
            h2_pt_truth_cent_jes[i]->GetYaxis()->SetRange( ibin, ibin );
            auto h1_pt_truth_res = (TH1D*)h2_pt_truth_cent_jes[i]->ProjectionX( Form("h1_pt_truth_res_jes_%s_cent%d", reslabs[i].c_str(), (int)h2_pt_truth_cent_jes[i]->GetYaxis()->GetBinCenter(ibin)), ibin, ibin );
            h1_pt_truth_res->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
            h1_pt_truth_res->GetYaxis()->SetTitle("p_{T,reco} / p_{T,truth}");
            h1_pt_truth_res->SetTitle( Form("p_{T,reco} / p_{T,truth} vs p_{T,truth} for cent %.1f - %.1f%%", h2_pt_truth_cent_jes[i]->GetYaxis()->GetBinLowEdge(ibin), h2_pt_truth_cent_jes[i]->GetYaxis()->GetBinUpEdge(ibin) ) );
            auto h1_pt_truth_res_jer = (TH1D*)h2_pt_truth_cent_jer[i]->ProjectionX( Form("h1_pt_truth_res_jer_%s_cent%d", reslabs[i].c_str(), (int)h2_pt_truth_cent_jer[i]->GetYaxis()->GetBinCenter(ibin)), ibin, ibin );
            h1_pt_truth_res_jer->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
            h1_pt_truth_res_jer->GetYaxis()->SetTitle("p_{T,reco} / p_{T,truth}");
            h1_pt_truth_res_jer->SetTitle( Form("p_{T,reco} / p_{T,truth} vs p_{T,truth} for cent %.1f - %.1f%%", h2_pt_truth_cent_jer[i]->GetYaxis()->GetBinLowEdge(ibin), h2_pt_truth_cent_jer[i]->GetYaxis()->GetBinUpEdge(ibin) ) );
            fout->cd();
            h1_pt_truth_res->Write();
            h1_pt_truth_res_jer->Write();
        }
    }
    
    
    for ( int i = 0; i < 4; ++i ) { h3_pt_truth_res_cent[i]->Write(); }
    h2_pt_truth_cent->Write();
    h2_pt_reco_cent->Write();
    h3_pt_truth_pt_reco_cent->Write();
    h2_dpsi_cent->Write();
    h3_pt_reco_matched_sub_cent->Write();
    h3_pt_truth_dR_cent->Write();

    TH2D * h2_pt_truth_pt_reco = (TH2D*)h3_pt_truth_pt_reco_cent->Project3D("yx");
    h2_pt_truth_pt_reco->SetName("h2_pt_truth_pt_reco");
    h2_pt_truth_pt_reco->SetTitle("h2_pt_truth_pt_reco");
    h2_pt_truth_pt_reco->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h2_pt_truth_pt_reco->GetYaxis()->SetTitle("p_{T,reco} (GeV)");
    h2_pt_truth_pt_reco->Write();
    fout->Close();
    std::cout << "Output file written: " << outfile << std::endl;
    fin->Close();
    std::cout << "Output file written and input file closed: " << outfile << std::endl;
    return 0;

}
int JesJerAna()
{
    JesJerAnaA("/sphenix/user/tmengel/PPG14/macros/truthjet/rootfiles_v2/run31_april24_flow0_matched_v2_truth2reco.root", "sepd_flow0_truth2reco_jesjer.root" );
    JesJerAnaA("/sphenix/user/tmengel/PPG14/macros/truthjet/rootfiles_v2/run31_april24_flow3_matched_v2_truth2reco.root", "sepd_flow3_truth2reco_jesjer.root" );
    JesJerAnaA("/sphenix/user/tmengel/PPG14/macros/truthjet/rootfiles_v2/run31_april24_flow4_matched_v2_truth2reco.root", "sepd_flow4_truth2reco_jesjer.root" );
    return 0;

}

