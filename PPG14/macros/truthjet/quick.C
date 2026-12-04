#include <sPhenixStyle.C>
const int CENT_I = 0;
const int CENT_F = 10;
const float RECO_PT_THRES = 25.0;

void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

void quick()
{
    SetsPhenixStyle();

    auto fina = new TFile("/sphenix/user/tmengel/PPG14/macros/truthjet/plots/jet_pt_comparison.root", "READ");
    auto finb = new TFile("/sphenix/user/tmengel/PPG14/macros/truthjet/plots_v0/jet_pt_comparison.root", "READ");

    auto ha = (TH1F*)fina->Get("h_tpT1") -> Clone("ha");
    auto hb = (TH1F*)finb->Get("h_tpT1") -> Clone("hb");
    auto ha2 = (TH1F*)fina->Get("h_tpT1_matched_rpT_above_thres") -> Clone("ha2");
    auto hb2 = (TH1F*)finb->Get("h_tpT1_matched_rpT_above_thres") -> Clone("hb2");
    ha -> Add( hb );
    ha2 -> Add( hb2 );

    auto h1_tpT1 = (TH1F*)ha -> Clone("h1_tpT1");
    auto h1_tpT = (TH1F*)ha -> Clone("h1_tpT");
    auto h1_tpT1_matched_rpT_above_thres = (TH1F*)ha2 -> Clone("h1_tpT1_matched_rpT_above_thres");
    auto h1_tpT_matched_rpT_above_thres = (TH1F*)ha2 -> Clone("h1_tpT_matched_rpT_above_thres");

    auto c = new TCanvas( );
    c -> cd();
    gPad -> SetLogy();


    h1_tpT1 -> SetLineColor(kBlack);
    h1_tpT  -> SetLineColor(kBlack); 
    h1_tpT1 -> SetLineWidth(2);
    h1_tpT  -> SetLineWidth(2);
    h1_tpT1 -> GetXaxis() -> SetTitle("p_{T,1}^{Truth} (GeV)");
    h1_tpT  -> GetXaxis() -> SetTitle("p_{T}^{Truth} (GeV)");
    h1_tpT1 -> GetYaxis() -> SetTitle("Normalized Entries");
    h1_tpT  -> GetYaxis() -> SetTitle("Normalized Entries");
    h1_tpT1 -> Scale( 1.0 / h1_tpT1 -> Integral() );
    h1_tpT  -> Scale( 1.0 / h1_tpT -> Integral() );
    h1_tpT_matched_rpT_above_thres -> SetLineColor(kRed);
    h1_tpT1_matched_rpT_above_thres -> SetLineColor(kRed);
    h1_tpT_matched_rpT_above_thres -> SetLineWidth(2);
    h1_tpT1_matched_rpT_above_thres -> SetLineWidth(2);
    h1_tpT_matched_rpT_above_thres -> SetLineStyle(kDashed);
    h1_tpT1_matched_rpT_above_thres -> SetLineStyle(kDashed);
    h1_tpT_matched_rpT_above_thres -> Scale( 1.0 / h1_tpT_matched_rpT_above_thres -> Integral() );
    h1_tpT1_matched_rpT_above_thres -> Scale( 1.0 / h1_tpT1_matched_rpT_above_thres -> Integral() );

    c -> cd();
    h1_tpT1 -> Draw("HIST");
    h1_tpT1_matched_rpT_above_thres -> Draw("HIST SAME");
    myText( 0.65, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
    myText( 0.65, 0.80, kBlack, "HIJING + Jet20", 0.04 );
    myText( 0.65, 0.75, kBlack, Form("%d-%d%%", CENT_I, CENT_F), 0.04 );
    myText( 0.65, 0.70, kBlack, Form("All truth jets"), 0.04 );
    myText( 0.65, 0.65, kRed, Form("Matched p_{T}^{Reco} > %.1f GeV", RECO_PT_THRES), 0.04 );
    c -> Update();
    c -> SaveAs( "quick.png" );
    delete c; 
}

