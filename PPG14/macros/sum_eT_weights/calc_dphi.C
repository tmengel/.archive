#ifndef _CALC_DPHI_C_
#define _CALC_DPHI_C_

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

int calc_dphi(
    const std::string & infile          = "pt1_25GeV_run31_hijing_jet20_towerE_111_w_pt1_25GeV_run2auau_ana509_2024p022_v001_grl_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root",
    const std::string & outfile        = "dphi_pt1_25GeV_run31_hijing_jet20_towerE_111_w_pt1_25GeV_run2auau_ana509_2024p022_v001_grl_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root"
)
{
    SetsPhenixStyle();


    const float cent_bins[] = { 0 , 10 , 30, 50, 100  };
    const int n_cent_bins = sizeof(cent_bins) / sizeof(float) - 1;

    TH1F * h1_cent = new TH1F( "h1_cent", "h1_cent", n_cent_bins, cent_bins ); // helper

    const int n_dphi_bins = 32;
    const float dphi_min = 0;
    const float dphi_max = TMath::Pi();
    float dphi_bins[ n_dphi_bins + 1 ];
    for ( int i = 0; i <= n_dphi_bins; ++i )
    {
        dphi_bins[i] = dphi_min + i * (dphi_max - dphi_min) / n_dphi_bins;
    }
    const int n_sumeT_bins = 210;
    const float sumeT_min = -100;
    const float sumeT_max = 2000;
    float sumeT_bins[ n_sumeT_bins + 1 ];
    for ( int i = 0; i <= n_sumeT_bins; ++i )
    {
        sumeT_bins[i] = sumeT_min + i * (sumeT_max - sumeT_min) / n_sumeT_bins;
    }

    TH1F * h1_nleads_dat[ n_cent_bins ];
    TH1F * h1_dphi_dat[ n_cent_bins ];
    TH1F * h1_sumeT_dat[ n_cent_bins ];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h1_nleads_dat[i] = new TH1F( Form("h1_nleads_dat_cent_%d", i), Form("h1_nleads_dat_cent_%d", i), n_cent_bins, cent_bins );
        h1_dphi_dat[i] = new TH1F( Form("h1_dphi_dat_cent_%d", i), Form("h1_dphi_dat_cent_%d", i), n_dphi_bins, dphi_bins );
        h1_sumeT_dat[i] = new TH1F( Form("h1_sumeT_dat_cent_%d", i), Form("h1_sumeT_dat_cent_%d", i), n_sumeT_bins, sumeT_bins );
    }
    {
        auto findata = TFile::Open( "/sphenix/user/tmengel/PPG14/macros/rootfiles/pt1_selected/pt1_25GeV_run2auau_ana509_2024p022_v001_grl_r03_skimmed_pTmin_8GeV_eMin_0GeV_zMin_100cm_jetR03_outliersumeT_3p5sigma_omit2.root", "READ" );
        auto tdata = (TTree*)findata->Get("T");
        float cent;
        tdata -> SetBranchAddress( "cent", &cent );
        float sum_eT_all;
        tdata -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
        std::vector< float > * jet_phi = 0;
        std::vector< float > * jet_pT = 0;
        tdata -> SetBranchAddress("jet_phi", &jet_phi);
        tdata -> SetBranchAddress("jet_pT", &jet_pT);
        int nentries = tdata->GetEntries();
        for ( int ientry = 0; ientry < nentries; ++ientry )
        {
            tdata -> GetEntry(ientry);
            int cent_bin = h1_cent -> FindBin(cent) - 1;
            if ( cent_bin < 0 || cent_bin >= n_cent_bins ) { continue; }
            h1_nleads_dat[cent_bin] -> Fill( cent );
            h1_sumeT_dat[cent_bin] -> Fill( sum_eT_all );
            float pt1 = jet_pT->at(0);
            float phi1 = jet_phi->at(0);

            for ( size_t ijet = 1; ijet < jet_pT->size(); ++ijet )
            {
                float pt2 = jet_pT->at(ijet);
                float phi2 = jet_phi->at(ijet);
                // float eta2 = jet_eta->at(ijet);

                float dphi = AnaUtils::dphi_wrap( phi1, phi2 );
                // float deta = AnaUtils::deta_abs( eta1, eta2 );
                h1_dphi_dat[cent_bin] -> Fill( dphi );
            }
        }
        // normalize dphi distribution by number of leads in each cent bin
        for ( int i = 0; i < n_cent_bins; ++i )
        {
            h1_dphi_dat[i] -> Scale( 1.0 / h1_nleads_dat[i]-> Integral() ," width" );
        }
        std::cout << "Data: Number of entries: " << nentries << std::endl;
        std::cout << "Data: Number of leads in each cent bin: " << std::endl;
        findata -> Close();

    }
    std::cout << "Data histograms filled." << std::endl;

    TH1F * h1_nleads_1d[ n_cent_bins ];
    TH1F * h1_nleads_2d[ n_cent_bins ];
    TH1F * h1_nleads_cent[ n_cent_bins ];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h1_nleads_1d[i] = new TH1F( Form("h1_nleads_1d_cent_%d", i), Form("h1_nleads_1d_cent_%d", i), n_cent_bins, cent_bins );
        h1_nleads_2d[i] = new TH1F( Form("h1_nleads_2d_cent_%d", i), Form("h1_nleads_2d_cent_%d", i), n_cent_bins, cent_bins );
        h1_nleads_cent[i] = new TH1F( Form("h1_nleads_cent_%d", i), Form("h1_nleads_cent_%d", i), n_cent_bins, cent_bins );
    }

    TH1F * h1_dphi_1d[ n_cent_bins ];
    TH1F * h1_dphi_2d[ n_cent_bins ];
    TH1F * h1_dphi_cent[ n_cent_bins ];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h1_dphi_1d[i] = new TH1F( Form("h1_dphi_1d_cent_%d", i), Form("h1_dphi_1d_cent_%d", i), n_dphi_bins, dphi_bins );
        h1_dphi_2d[i] = new TH1F( Form("h1_dphi_2d_cent_%d", i), Form("h1_dphi_2d_cent_%d", i), n_dphi_bins, dphi_bins );
        h1_dphi_cent[i] = new TH1F( Form("h1_dphi_cent_%d", i), Form("h1_dphi_cent_%d", i), n_dphi_bins, dphi_bins );
    }

    TH1F * h2_sumeT_1d[ n_cent_bins ];
    TH1F * h2_sumeT_2d[ n_cent_bins ];
    TH1F * h2_sumeT_cent[ n_cent_bins ];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        h2_sumeT_1d[i] = new TH1F( Form("h2_sumeT_1d_cent_%d", i), Form("h2_sumeT_1d_cent_%d", i), n_sumeT_bins, sumeT_bins );
        h2_sumeT_2d[i] = new TH1F( Form("h2_sumeT_2d_cent_%d", i), Form("h2_sumeT_2d_cent_%d", i), n_sumeT_bins, sumeT_bins );
        h2_sumeT_cent[i] = new TH1F( Form("h2_sumeT_cent_%d", i), Form("h2_sumeT_cent_%d", i), n_sumeT_bins, sumeT_bins );
    }


    auto fin = TFile::Open( infile.c_str(), "READ" );
    if ( !fin || !fin->IsOpen() )
    {
        std::cerr << "Error: Could not open input file: " << infile << std::endl;
        return -1;
    }
    auto t = (TTree*)fin->Get("T");
    // event info
    float zvrtx;
    int cent;
    t -> SetBranchAddress( "zvrtx", &zvrtx );
    t -> SetBranchAddress( "cent", &cent );
    float sum_eT_all = 0;
    t -> SetBranchAddress( "sum_eT_all", &sum_eT_all );
    
    // jets
    std::vector< float > * jet_E = 0;
    std::vector< float > * jet_pT = 0;
    std::vector< float > * jet_eta = 0;
    std::vector< float > * jet_phi = 0;
    std::vector< float > * jet_unsub_E = 0;
    std::vector< float > * jet_unsub_pT = 0;
    t -> SetBranchAddress("jet_E", &jet_E);
    t -> SetBranchAddress("jet_pT", &jet_pT);
    t -> SetBranchAddress("jet_eta", &jet_eta);
    t -> SetBranchAddress("jet_phi", &jet_phi);
    t -> SetBranchAddress("jet_unsub_E", &jet_unsub_E);
    t -> SetBranchAddress("jet_unsub_pT", &jet_unsub_pT);

    float weight_1D = 1.0, weight_2D = 1.0;
    float weight_cent_1D[n_cent_bins];
    bool has_weights = false;
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        weight_cent_1D[i] = 1.0;
    } 
    if ( t -> GetBranch("weight_1D") != nullptr )
    {
        has_weights = true;
        t -> SetBranchAddress("weight_1D", &weight_1D);
    }
    if ( t -> GetBranch("weight_2D") != nullptr )
    {
        has_weights = true;
        t -> SetBranchAddress("weight_2D", &weight_2D);
    }
    if ( t -> GetBranch("weight_cent_1D") != nullptr )
    {
        has_weights = true;
        t -> SetBranchAddress("weight_cent_1D", weight_cent_1D);
    }

    std::cout << "Beginning event loop over " << t->GetEntries() << " entries..." << std::endl;
    int nentries = t -> GetEntries();
    for ( int ientry = 0; ientry < nentries; ++ientry )
    {
        if ( ientry % ( nentries / 10 ) == 0 )
        {
            std::cout << "Preliminary loop: Processing entry " << ientry  << " / " << nentries << std::endl;
        }
        t -> GetEntry(ientry);

        int centbin = h1_cent -> FindBin( cent ) - 1;
        if ( centbin < 0 || centbin >= n_cent_bins )
        {
            std::cerr << "Warning: Event with cent = " << cent << " falls outside of defined centrality bins. Skipping." << std::endl;
            continue;
        }
        
        int n_jets_reco = static_cast<int>( jet_pT->size() );

        h1_nleads_1d[centbin] -> Fill( cent, weight_1D );
        h1_nleads_2d[centbin] -> Fill( cent, weight_2D );
        h1_nleads_cent[centbin] -> Fill( cent, weight_cent_1D[centbin] );

        h2_sumeT_1d[centbin] -> Fill( sum_eT_all, weight_1D );
        h2_sumeT_2d[centbin] -> Fill( sum_eT_all, weight_2D );
        h2_sumeT_cent[centbin] -> Fill( sum_eT_all, weight_cent_1D[centbin] );


        float pt1 = jet_pT->at(0);
        float phi1 = jet_phi->at(0);
        float eta1 = jet_eta->at(0);
        
        for ( int ijet = 1; ijet < n_jets_reco; ++ijet )
        {
            float pt2 = jet_pT->at(ijet);
            float phi2 = jet_phi->at(ijet);
            float eta2 = jet_eta->at(ijet);

            float dphi = AnaUtils::dphi_wrap( phi1, phi2 );
            float deta = AnaUtils::deta_abs( eta1, eta2 );

            h1_dphi_1d[centbin] -> Fill( dphi, weight_1D );
            h1_dphi_2d[centbin] -> Fill( dphi, weight_2D );
            h1_dphi_cent[centbin] -> Fill( dphi, weight_cent_1D[centbin] );
        }
    } // end event loop
    std::cout << "Event loop complete." << std::endl;

    auto fout = TFile::Open( outfile.c_str(), "RECREATE" );
    fout -> cd();
    {
            auto c = new TCanvas("c", "c", 1800*n_cent_bins, 1800); 
            c -> cd();
            c -> SetLeftMargin(0.0);
            c -> SetRightMargin(0.0);
            c -> SetBottomMargin(0.0);
            c -> SetTopMargin(0.0);
            TPad * pads[ n_cent_bins ];
            for ( int i = 0; i < n_cent_bins; ++i )
            {
                pads[i] = new TPad( Form( "pad%d", i ), Form( "pad%d", i ), float(i)/n_cent_bins, 0, float(i+1)/n_cent_bins, 1 );
                pads[i] -> SetLeftMargin(0.14);
                pads[i] -> SetRightMargin(0.05);
                pads[i] -> SetBottomMargin(0.14);
                pads[i] -> SetTopMargin(0.08);
                pads[i] -> Draw();
            }
            for ( int i = 0; i < n_cent_bins; ++i )
            {
                float cent_min = cent_bins[i];
                float cent_max = cent_bins[i+1];
                pads[i] -> cd();

                h1_dphi_1d[i] -> Scale( 1.0 / h1_nleads_1d[i]-> Integral() ," width" );
                h1_dphi_2d[i] -> Scale( 1.0 / h1_nleads_2d[i]-> Integral() ," width" );
                h1_dphi_cent[i] -> Scale( 1.0 / h1_nleads_cent[i]-> Integral() ," width" );

                h1_dphi_cent[i] -> GetXaxis()->SetTitle("#Delta#phi");
                h1_dphi_cent[i] -> GetYaxis()->SetTitle("1/N_{leads} dN/d#Delta#phi");
                
                float max = std::max( h1_dphi_1d[i]->GetMaximum(), std::max( h1_dphi_2d[i]->GetMaximum(), h1_dphi_cent[i]->GetMaximum() ) );
                h1_dphi_cent[i] -> SetMaximum( 0.5 * max );

                h1_dphi_1d[i] -> SetLineColor( kRed );
                h1_dphi_2d[i] -> SetLineColor( kBlue );
                h1_dphi_cent[i] -> SetLineColor( kGreen+2 );
                h1_dphi_1d[i] -> SetMarkerColor( kRed );
                h1_dphi_2d[i] -> SetMarkerColor( kBlue );
                h1_dphi_cent[i] -> SetMarkerColor( kGreen+2 );
                h1_dphi_dat[i] -> SetLineColor( kBlack );
                h1_dphi_dat[i] -> SetMarkerColor( kBlack );

                h1_dphi_cent[i] -> Draw("E1");
                // h1_dphi_1d[i] -> Draw("E1 SAME");
                // h1_dphi_2d[i] -> Draw("E1 SAME");
                h1_dphi_dat[i] -> Draw("E1 SAME");
                // h1_dphi_1d[i] -> Draw("E1 SAME");
                myText( 0.25, 0.85, kBlack, Form("%d-%d%%", int(cent_min), int(cent_max)) );
                if ( i == 0 )
                {
                    // myText( 0.25, 0.75, kRed, "1D weight" );
                    myText( 0.25, 0.65, kGreen+2, "cent-bin weight" );
                    myText( 0.15, 0.60, kBlack, "data" );
                }
                pads[i] -> Update();
                // write histograms to file
                h1_dphi_1d[i] -> Write();
                h1_dphi_2d[i] -> Write();
                h1_dphi_cent[i] -> Write();
            }
            c -> Update();
            c -> SaveAs( Form("dphi_v2comparison_cent_bins.png") );
            delete c;
    }
    {
           auto c = new TCanvas("c", "c", 1800*n_cent_bins, 1800); 
            c -> cd();
            c -> SetLeftMargin(0.0);
            c -> SetRightMargin(0.0);
            c -> SetBottomMargin(0.0);
            c -> SetTopMargin(0.0);
            TPad * pads[ n_cent_bins ];
            for ( int i = 0; i < n_cent_bins; ++i )
            {
                pads[i] = new TPad( Form( "pad%d", i ), Form( "pad%d", i ), float(i)/n_cent_bins, 0, float(i+1)/n_cent_bins, 1 );
                pads[i] -> SetLeftMargin(0.14);
                pads[i] -> SetRightMargin(0.05);
                pads[i] -> SetBottomMargin(0.14);
                pads[i] -> SetTopMargin(0.08);
                pads[i] -> Draw();
            }
            for ( int i = 0; i < n_cent_bins; ++i )
            {
                float cent_min = cent_bins[i];
                float cent_max = cent_bins[i+1];
                pads[i] -> cd();
                pads[i] -> SetLogy();
                h2_sumeT_1d[i] -> Scale( 1.0 / h2_sumeT_1d[i]-> Integral() );
                h2_sumeT_2d[i] -> Scale( 1.0 / h2_sumeT_2d[i]-> Integral() );
                h2_sumeT_cent[i] -> Scale( 1.0 / h2_sumeT_cent[i]-> Integral() );
                h2_sumeT_1d[i] -> GetXaxis()->SetTitle("sum E_{T}");
                h2_sumeT_1d[i] -> GetYaxis()->SetTitle("Probability");
                float max = std::max( h2_sumeT_1d[i]->GetMaximum(), std::max( h2_sumeT_2d[i]->GetMaximum(), h2_sumeT_cent[i]->GetMaximum() ) );
                h2_sumeT_1d[i] -> SetMaximum( 1.2 * max );
                h2_sumeT_1d[i] -> SetLineColor( kRed );
                h2_sumeT_2d[i] -> SetLineColor( kBlue );
                h2_sumeT_cent[i] -> SetLineColor( kGreen+2 );
                h2_sumeT_1d[i] -> SetMarkerColor( kRed );
                h2_sumeT_2d[i] -> SetMarkerColor( kBlue );
                h2_sumeT_cent[i] -> SetMarkerColor( kGreen+2 );
                h2_sumeT_1d[i] -> Draw("E1");
                h2_sumeT_2d[i] -> Draw("E1 SAME");
                h2_sumeT_cent[i] -> Draw("E1 SAME");
                myText( 0.15, 0.85, kBlack, Form("%d-%d%%", int(cent_min), int(cent_max)) );
                if ( i == 0 )
                {
                    myText( 0.15, 0.75, kRed, "1D weight" );
                    myText( 0.15, 0.70, kBlue, "2D weight" );
                    myText( 0.15, 0.65, kGreen+2, "cent-bin weight" );
                }
                pads[i] -> Update();
                // write histograms to file
                h2_sumeT_1d[i] -> Write();
                h2_sumeT_2d[i] -> Write();
                h2_sumeT_cent[i] -> Write();

            }
            c -> Update();
            c -> SaveAs( Form("sumeT_comparison_cent_bins.png") );
            delete c;
    }
    fout -> Close();

    std::cout << "Finished writing output file: " << outfile << std::endl;

    return 0;


}


# endif // _CALC_DPHI_C_