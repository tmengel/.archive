#include <sPhenixStyle.C>

void myText( double x, double y, int color, const char * text, const float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

TH1D * draw_jetR( 
    double & cent_min, double & cent_max,
    const int cent_bin = 1,
    const int jetR = 4 , const int flow_idx = 0,
    const int type = 0, // 0 for jes, 1 for jer
    const std::string & res_dir = "/sphenix/user/tmengel/PPG14/macros/truthjet/jesjer" 
)
{

    auto fin = TFile::Open( Form("%s/sepd_flow%d_truth2reco_jesjer.root", res_dir.c_str(), flow_idx), "READ" );
    if ( !fin || !fin->IsOpen() )  {
        std::cerr << "Error: Could not open input file: " << Form("%s/flow%d_R%02d.root", res_dir.c_str(), flow_idx, jetR) << std::endl;
        return nullptr;
    }

    TH2D * h2_pt_truth_cent_jes[2];
    TH2D * h2_pt_truth_cent_jer[2];
    std::vector< std::string > reslabs = { "ip", "op" };
    for ( int i = 0; i < 2; ++i )
    {
        h2_pt_truth_cent_jes[i] = (TH2D*)fin->Get( Form("h2_pt_truth_cent_jes_%s", reslabs[i].c_str()) );
        h2_pt_truth_cent_jer[i] = (TH2D*)fin->Get( Form("h2_pt_truth_cent_jer_%s", reslabs[i].c_str()) );
    }
    
    const int N_CENT_BINS = h2_pt_truth_cent_jes[0]->GetYaxis()->GetNbins();

    TH1D * h1_jes_ip_op_ratio[N_CENT_BINS];
    TH1D * h1_jer_ip_op_ratio[N_CENT_BINS];
    for ( int ibin = 1; ibin <= N_CENT_BINS; ++ibin )
    {
        h2_pt_truth_cent_jes[0]->GetYaxis()->SetRange( ibin, ibin );
        auto h1_jes_ip = (TH1D*)h2_pt_truth_cent_jes[0]->ProjectionX( Form("h1_jes_ip_cent%d", ibin), ibin, ibin );
        auto h1_jes_op = (TH1D*)h2_pt_truth_cent_jes[1]->ProjectionX( Form("h1_jes_op_cent%d", ibin), ibin, ibin );
        h1_jes_ip_op_ratio[ibin-1] = (TH1D*)h1_jes_ip->Clone( Form("h1_jes_ip_op_ratio_cent%d", ibin) );
        h1_jes_ip_op_ratio[ibin-1]->Divide( h1_jes_op );
        h1_jes_ip_op_ratio[ibin-1]->SetTitle( Form("In-plane / Out-of-plane JES ratio for cent %.1f - %.1f%%", h2_pt_truth_cent_jes[0]->GetYaxis()->GetBinLowEdge(ibin), h2_pt_truth_cent_jes[0]->GetYaxis()->GetBinUpEdge(ibin) ) );
        h1_jes_ip_op_ratio[ibin-1]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
        h1_jes_ip_op_ratio[ibin-1]->GetYaxis()->SetTitle("In-plane / Out-of-plane JES ratio");
        // correlated errros
        double e_ip, e_op;
        for ( int jbin = 1; jbin <= h1_jes_ip->GetXaxis()->GetNbins(); ++jbin )
        {
            e_ip = h1_jes_ip->GetBinError(jbin);
            e_op = h1_jes_op->GetBinError(jbin);
            h1_jes_ip_op_ratio[ibin-1]->SetBinError( jbin, h1_jes_ip_op_ratio[ibin-1]->GetBinContent(jbin) * sqrt( pow(e_ip / h1_jes_ip->GetBinContent(jbin), 2) + pow(e_op / h1_jes_op->GetBinContent(jbin), 2) - 2 * (e_ip * e_op) / (h1_jes_ip->GetBinContent(jbin) * h1_jes_op->GetBinContent(jbin)) ) );
        }

        h2_pt_truth_cent_jer[0]->GetYaxis()->SetRange( ibin, ibin );
        auto h1_jer_ip = (TH1D*)h2_pt_truth_cent_jer[0]->ProjectionX( Form("h1_jer_ip_cent%d", ibin), ibin, ibin );
        auto h1_jer_op = (TH1D*)h2_pt_truth_cent_jer[1]->ProjectionX( Form("h1_jer_op_cent%d", ibin), ibin, ibin );
        h1_jer_ip_op_ratio[ibin-1] = (TH1D*)h1_jer_ip->Clone( Form("h1_jer_ip_op_ratio_cent%d", ibin) );
        h1_jer_ip_op_ratio[ibin-1]->Divide( h1_jer_op );
        h1_jer_ip_op_ratio[ibin-1]->SetTitle( Form("In-plane / Out-of-plane JER ratio for cent %.1f - %.1f%%", h2_pt_truth_cent_jer[0]->GetYaxis()->GetBinLowEdge(ibin), h2_pt_truth_cent_jer[0]->GetYaxis()->GetBinUpEdge(ibin) ) );
        h1_jer_ip_op_ratio[ibin-1]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
        h1_jer_ip_op_ratio[ibin-1]->GetYaxis()->SetTitle("In-plane / Out-of-plane JER ratio");
        for ( int jbin = 1; jbin <= h1_jer_ip->GetXaxis()->GetNbins(); ++jbin )
        {
            e_ip = h1_jer_ip->GetBinError(jbin);
            e_op = h1_jer_op->GetBinError(jbin);
            h1_jer_ip_op_ratio[ibin-1]->SetBinError( jbin, h1_jer_ip_op_ratio[ibin-1]->GetBinContent(jbin) * sqrt( pow(e_ip / h1_jer_ip->GetBinContent(jbin), 2) + pow(e_op / h1_jer_op->GetBinContent(jbin), 2) - 2 * (e_ip * e_op) / (h1_jer_ip->GetBinContent(jbin) * h1_jer_op->GetBinContent(jbin)) ) );
        }

        // shift each ratio by 0.05 * flow_idx to make the lines easier to see when we plot them together
        // h1_jes_ip_op_ratio
    }

    h1_jes_ip_op_ratio[cent_bin-1]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h1_jes_ip_op_ratio[cent_bin-1]->GetYaxis()->SetTitle("In-plane / Out-of-plane JES ratio");
    h1_jer_ip_op_ratio[cent_bin-1]->GetXaxis()->SetTitle("p_{T,truth} (GeV)");
    h1_jer_ip_op_ratio[cent_bin-1]->GetYaxis()->SetTitle("In-plane / Out-of-plane JER ratio");
    cent_min = h2_pt_truth_cent_jes[0]->GetYaxis()->GetBinLowEdge(cent_bin);
    cent_max = h2_pt_truth_cent_jes[0]->GetYaxis()->GetBinUpEdge(cent_bin);
    // remove from gDirectory so they don't get written out if we write the file later
    for ( int ibin = 1; ibin <= N_CENT_BINS; ++ibin )
    {
        h1_jes_ip_op_ratio[ibin-1]->SetDirectory(0);
        h1_jer_ip_op_ratio[ibin-1]->SetDirectory(0);
    }
    std::cout << "Returning histogram for cent_bin: " << cent_bin << " with cent range: " << cent_min << " - " << cent_max << "%" << std::endl;
    fin->Close();
    if ( type == 0 ) { return h1_jes_ip_op_ratio[cent_bin-1]; }
    else { return h1_jer_ip_op_ratio[cent_bin-1]; }

    // if ( type == 0 ) { return h1_jes_ip_op_ratio[cent_bin-1] 
    // else { return h1_jer_ip_op_ratio[cent_bin-1]; }
    
}
inline std::string cent_tag( const double cent_min, const double cent_max )
{
    return Form("%.0f-%.0f%%", cent_min, cent_max);
}
inline std::string dat_tag( bool isMC = true )
{
    return isMC ? "HIJING + PYTHIA-8" : "Au+Au #sqrt{#it{s_{_{NN}}}} = 200 GeV";
}
inline std::string sphenix_tag( )
{
    return "#it{#bf{#color[1]{sPHENIX}}}#kern[0.1]{#it{Internal}}";
}
int draw_par()
{
    double cent_min, cent_max;
    int n_cents = 5;
    std::vector< int > flow_idxs = { 0 ,3, 4 };
    std::vector< int > jetRs = { 3 };

    TH1D* h1_jes_ip_op_ratios[n_cents][flow_idxs.size()][jetRs.size()];
    TH1D* h1_jer_ip_op_ratios[n_cents][flow_idxs.size()][jetRs.size()];
    std::vector< std::string > cent_labels = {};
    for ( int i=0; i<n_cents; i++ )
    {
        double cent_min, cent_max;
        for ( size_t j=0; j<flow_idxs.size(); j++ )
        {
            for ( size_t k=0; k<jetRs.size(); k++ )
            {
                h1_jes_ip_op_ratios[i][j][k] = draw_jetR( cent_min, cent_max, i+1, jetRs.at(k), flow_idxs.at(j), 0 );
                h1_jer_ip_op_ratios[i][j][k] = draw_jetR( cent_min, cent_max, i+1, jetRs.at(k), flow_idxs.at(j), 1 );
                if ( j == 0 && k == 0 ) { cent_labels.push_back( cent_tag(cent_min, cent_max) ); }
            }
        }
    }

    std::cout << "Finished drawing histograms for all centrality bins, flow types, and jetRs." << std::endl;

    SetsPhenixStyle();
    TCanvas * c = new TCanvas( "c", "c", 1200, 1200 );
    int colors[] = { 
        kBlack, kRed + 2, kAzure -2, 
        kGreen + 2, kMagenta + 2, kOrange + 2, 
        kViolet + 2, kCyan + 2 , kRed - 7, 
        kBlue -7, kGreen -7, kMagenta -7,
        kOrange -7, kViolet -7, kCyan -7,
    };
    int markers[] = { 
        kFullCircle, kFullSquare, kFullTriangleUp, 
        kOpenCircle, kOpenSquare, kOpenTriangleUp
    };
    const std::string xtitle = "p_{T,truth} (GeV)";
    const std::string ytitle_jes = "In-plane / Out-of-plane JES ratio";
    const std::string ytitle_jer = "In-plane / Out-of-plane JER ratio";
    for ( int i=0; i<n_cents; i++ )
    {
        
        
        c->cd();

        gPad -> SetRightMargin(0.05);
        gPad -> SetLeftMargin(0.12);
        for ( int r = 0; r < (int)jetRs.size(); r++ )
        {
            std::vector< std::string > tags = { 
                sphenix_tag(), dat_tag(), cent_labels.at(i) , 
                Form("R = 0.%d anti-k_{t}", jetRs.at(r)) 
            };
            for ( size_t j=0; j<flow_idxs.size(); j++ ) {
                h1_jes_ip_op_ratios[i][j][r]->SetLineColor(colors[j]);
                h1_jes_ip_op_ratios[i][j][r]->SetMarkerColor(colors[j]);
                h1_jes_ip_op_ratios[i][j][r]->SetMarkerStyle(markers[j]);
                h1_jes_ip_op_ratios[i][j][r]->SetMarkerSize(1.2);
                h1_jes_ip_op_ratios[i][j][r]->GetXaxis()->SetRange( h1_jes_ip_op_ratios[i][j][r]->FindBin(10), h1_jes_ip_op_ratios[i][j][r]->FindBin(50) );
                h1_jes_ip_op_ratios[i][j][r]->GetYaxis()->SetRangeUser( 0.9, 1.5 );
                h1_jes_ip_op_ratios[i][j][r]->GetXaxis()->SetTitle(xtitle.c_str());
                h1_jes_ip_op_ratios[i][j][r]->GetYaxis()->SetTitle(ytitle_jes.c_str());
                if ( j == 0 ) { h1_jes_ip_op_ratios[i][j][r]->Draw("P"); }
                else { h1_jes_ip_op_ratios[i][j][r]->Draw("P same"); }
            }
            double xx = 0.15, yy = 0.88, text_size = 0.035;
            for ( const auto & tag : tags ) {
                myText( xx, yy, kBlack, tag.c_str(), text_size );
                yy -= text_size*1.2;
            }
            xx = 0.65;
            yy = 0.88;
            for ( size_t j=0; j<flow_idxs.size(); j++ ) {
                myText( xx, yy, colors[j], Form("Flow %d", flow_idxs.at(j)), text_size );
                yy -= text_size*1.2;
            }
            // c->SaveAs( Form("jes_ip_op_ratio_cent%d_R%d.png", i+1, jetRs.at(r)) );
            c->SaveAs( Form("jes_ip_op_ratio_cent%d_R%d.pdf", i+1, jetRs.at(r)) );
        }
    }


    return 0;
}