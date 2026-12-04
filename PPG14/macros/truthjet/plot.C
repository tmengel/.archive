#ifndef _PLOT_C_
#define _PLOT_C_

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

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

int plot(
    const std::string & infile  = "/sphenix/user/tmengel/PPG14/macros/truthjet/jet20_matched.root",
    const std::string & outdir  = "plots_v1/"
)
{

    gSystem -> Exec( Form("mkdir -p %s", outdir.c_str()) );
    SetsPhenixStyle();

    auto fin = TFile::Open( infile.c_str(), "READ" );
    auto t = (TTree*)fin->Get("T");
    if ( !t )
    {
        std::cerr << "Error: Could not find T in file: " << infile << std::endl;
        return -1;
    }
    int nentries = t -> GetEntries();

    float zvrtx;
    int cent;
    std::vector< float > * tjet_e = 0;
    std::vector< float > * tjet_pT = 0;
    std::vector< float > * tjet_eta = 0;
    std::vector< float > * tjet_phi = 0;
    std::vector< float > * tjet_near_rjet_dR = 0;
    std::vector< float > * tjet_near_rjet_id = 0;
    std::vector< float > * rjet_e = 0;
    std::vector< float > * rjet_pT = 0;
    std::vector< float > * rjet_eta = 0;
    std::vector< float > * rjet_phi = 0;
    std::vector< float > * rjet_unsub_pT = 0;
    std::vector< float > * rjet_unsub_E = 0;
    std::vector< float > * rjet_near_tjet_dR = 0;
    std::vector< float > * rjet_near_tjet_id = 0;

    t -> SetBranchAddress("zvrtx", &zvrtx);
    t -> SetBranchAddress("cent", &cent);
    t -> SetBranchAddress("tj_e", &tjet_e);
    t -> SetBranchAddress("tj_pt", &tjet_pT);
    t -> SetBranchAddress("tj_eta", &tjet_eta);
    t -> SetBranchAddress("tj_phi", &tjet_phi);
    t -> SetBranchAddress("tj_rj_dr", &tjet_near_rjet_dR);
    t -> SetBranchAddress("tj_rj_id", &tjet_near_rjet_id);
    t -> SetBranchAddress("rj_e", &rjet_e);
    t -> SetBranchAddress("rj_pt", &rjet_pT);
    t -> SetBranchAddress("rj_eta", &rjet_eta);
    t -> SetBranchAddress("rj_phi", &rjet_phi);
    t -> SetBranchAddress("rj_unsub_pt", &rjet_unsub_pT);
    t -> SetBranchAddress("rj_unsub_e", &rjet_unsub_E);
    t -> SetBranchAddress("rj_tj_dr", &rjet_near_tjet_dR);
    t -> SetBranchAddress("rj_tj_id", &rjet_near_tjet_id);

    auto h1_cent = new TH1F( "h_cent", "h_cent", 100, 0, 100 );
    auto h1_zvrtx = new TH1F( "h_zvrtx", "h_zvrtx", 100, -100, 100 );
    
    auto h1_tpT = new TH1F( "h_tpT", "h_tpT", 200, 0, 100 );
    auto h1_tpT_matched = new TH1F( "h_tpT_matched", "h_tpT_matched", 200, 0, 100 );
    auto h1_tpT_unmatched = new TH1F( "h_tpT_unmatched", "h_tpT_unmatched", 200, 0, 100 );
    auto h1_tpT_matched_rpT_above_thres = new TH1F( "h_tpT_matched_rpT_above_thres", "h_tpT_matched_rpT_above_thres", 200, 0, 100 );
    
    auto h1_tpT1 = new TH1F( "h_tpT1", "h_tpT1", 200, 0, 100 );
    auto h1_tpT1_matched = new TH1F( "h_tpT1_matched", "h_tpT1_matched", 200, 0, 100 );
    auto h1_tpT1_unmatched = new TH1F( "h_tpT1_unmatched", "h_tpT1_unmatched", 200, 0, 100 );
    auto h1_tpT1_matched_rpT_above_thres = new TH1F( "h_tpT1_matched_rpT_above_thres", "h_tpT1_matched_rpT_above_thres", 200, 0, 100 );
   
    auto h1_rpT = new TH1F( "h_rpT", "h_rpT", 200, 0, 100 );
    auto h1_rpT_matched = new TH1F( "h_rpT_matched", "h_rpT_matched", 200, 0, 100 );
    auto h1_rpT_unmatched = new TH1F( "h_rpT_unmatched", "h_rpT_unmatched", 200, 0, 100 );

    int nacc = 0;
    for ( int i = 0; i < nentries; ++i )
    {
        if ( i % (nentries / 10) == 0 ) { std::cout << "Processing entry " << i << " / " << nentries << std::endl; }
        t -> GetEntry(i);
        
        //  h1_cent -> Fill( cent );
        if ( cent <= CENT_I || cent > CENT_F )
        {
            continue;
        }
        nacc++;
        h1_cent -> Fill( cent );
        h1_zvrtx -> Fill( zvrtx );

        for ( size_t itjet = 0; itjet < tjet_pT->size(); ++itjet )
        {

            h1_tpT -> Fill( tjet_pT->at(itjet) );
            if ( itjet == 0 )
            {
                h1_tpT1 -> Fill( tjet_pT->at(itjet) );
            }
            if ( tjet_near_rjet_id->at(itjet) >= 0 )
            {
                int matched_ijet = tjet_near_rjet_id->at(itjet);

                h1_tpT_matched -> Fill( tjet_pT->at(itjet) );
                h1_rpT_matched -> Fill( rjet_pT->at(matched_ijet) );
                if ( itjet == 0 )
                {
                    h1_tpT1_matched -> Fill( tjet_pT->at(itjet) );
                }
                if ( rjet_pT->at(matched_ijet) >= RECO_PT_THRES )
                {
                    h1_tpT_matched_rpT_above_thres -> Fill( tjet_pT->at(itjet) );
                    if ( itjet == 0 )
                    {
                        h1_tpT1_matched_rpT_above_thres -> Fill( tjet_pT->at(itjet) );
                    }
                }
            }
            else
            {
                h1_tpT_unmatched -> Fill( tjet_pT->at(itjet) );
                if ( itjet == 0 )
                {
                    h1_tpT1_unmatched -> Fill( tjet_pT->at(itjet) );
                }
            }
        }
        for ( size_t ijet = 0; ijet < rjet_pT->size(); ++ijet )
        {
            h1_rpT -> Fill( rjet_pT->at(ijet) );
            if ( rjet_near_tjet_id->at(ijet) >= 0 )
            {
                h1_rpT_matched -> Fill( rjet_pT->at(ijet) );
            }
            else
            {
                h1_rpT_unmatched -> Fill( rjet_pT->at(ijet) );
            }
        }
    }
    std::cout << "Total entries processed: " << nentries << std::endl;
    std::cout << "Entries passing centrality cut: " << nacc << std::endl;

    auto c = new TCanvas( );
    c -> cd();
    // gPad -> SetLogy();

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
    h1_tpT1-> GetXaxis() -> SetRangeUser(16, 33);
    h1_tpT1_matched_rpT_above_thres -> Draw("HIST SAME");
    // h1_tpT1-> GetYaxis() -> SetRangeUser(1e-3, 1e0);
    myText( 0.6, 0.85, kBlack, "#it{#bf{sPHENIX} Internal}", 0.04 );
    myText( 0.6, 0.80, kBlack, "HIJING + Jet20", 0.04 );
    myText( 0.6, 0.75, kBlack, Form("%d-%d%%", CENT_I, CENT_F), 0.04 );
    myText( 0.6, 0.70, kBlack, Form("All truth jets"), 0.04 );
    myText( 0.6, 0.65, kRed, Form("Matched p_{T}^{Reco} > %.1f GeV", RECO_PT_THRES), 0.04 );

    c -> Update();
    c -> SaveAs( Form("%s/tjet_pt_comparison_cent_%d-%d.png", outdir.c_str(), CENT_I, CENT_F) );
    delete c;










    auto fout = TFile::Open( Form("%s/jet_pt_comparison.root", outdir.c_str()), "RECREATE" );
    fout -> cd();
    // write histograms to file
    h1_cent -> Write();
    h1_zvrtx -> Write();
    h1_tpT -> Write();
    h1_tpT_matched -> Write();
    h1_tpT_unmatched -> Write();
    h1_tpT_matched_rpT_above_thres -> Write();
    h1_rpT -> Write();
    h1_rpT_matched -> Write();
    h1_rpT_unmatched -> Write();
    h1_tpT1 -> Write();
    h1_tpT1_matched -> Write();
    h1_tpT1_unmatched -> Write();
    h1_tpT1_matched_rpT_above_thres -> Write();

    std::cout << "Histograms saved to: " << fout -> GetName() << std::endl;
    fout -> Close();
    fin -> Close();

    return 0;
}


# endif // _PLOT_C_