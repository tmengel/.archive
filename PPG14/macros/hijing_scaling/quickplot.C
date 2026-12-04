#include <sPhenixStyle.C>

void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

int quickplot()
{
    // auto * f1 = new TFile( "test_wnoise_run31_jet10-00000031-00000.root" ,"READ" );
    // auto * f2 = new TFile( "test_run31_jet10-00000031-00000.root", "READ" );
    // auto * f3 = new TFile( "test_calocluster_run31_jet10-00000031-00000.root", "READ" );
    
    // std::vector<std::string> files;
    // const std::vector<std::string> _opts = {"calocluster", "gaus", "none", "pedestal"};
    // for ( const auto & opt : _opts )
    // {
    //     files.push_back( Form("test_mb_%s-00000031-00000.root", opt.c_str() ) );
    // }
    // std::vector<TH1D*> histos;

    auto * f1 = new TFile( "test_mb_calocluster-00000031-00000.root" ,"READ" );
    auto * f2 = new TFile( "test_mb_gaus-00000031-00000.root", "READ" );
    auto * f3 = new TFile( "test_mb_none-00000031-00000.root", "READ" );
    auto * f4 = new TFile( "test_mb_pedestal-00000031-00000.root", "READ" );
    auto * t1 = (TTree*) f1 -> Get( "T" );
    auto * t2 = (TTree*) f2 -> Get( "T" );
    auto * t3 = (TTree*) f3 -> Get( "T" );
    auto * t4 = (TTree*) f4 -> Get( "T" );
    auto * h1 = new TH1D( "h_calocluster", "h_calocluster", 150, 0, 1.5 );
    auto * h2 = new TH1D( "h_gaus", "h_gaus", 150, 0, 1.5 );
    auto * h3 = new TH1D( "h_none", "h_none", 150, 0, 1.5 );
    auto * h4 = new TH1D( "h_pedestal", "h_pedestal", 150, 0, 1.5 );
    t1 -> Draw( "cemc_E>>h_calocluster" );
    t2 -> Draw( "cemc_E>>h_gaus" );
    t3 -> Draw( "cemc_E>>h_none" );
    t4 -> Draw( "cemc_E>>h_pedestal" );
    h1 -> SetDirectory(0);
    h2 -> SetDirectory(0);
    h3 -> SetDirectory(0);
    h4 -> SetDirectory(0);
    h1 -> Scale( 1.0 / t1 -> GetEntries() );
    h2 -> Scale( 1.0 / t2 -> GetEntries() );
    h3 -> Scale( 1.0 / t3 -> GetEntries() );
    h4 -> Scale( 1.0 / t4 -> GetEntries() );
    std::vector<TH1D*> histos = { h1, h2, h3, h4 };
    const std::vector<std::string> _opts = {"calocluster", "gaus", "none", "pedestal"};
    const int colors[] = { kRed, kBlue, kBlack, kGreen+2 };
    for ( size_t i = 0; i < histos.size(); ++i )
    {
        histos[i] -> SetLineColor( colors[i] );
        histos[i] -> SetLineWidth( 2 );
        histos[i] -> GetXaxis() -> SetTitle( "CEMC Energy [GeV]" );
        histos[i] -> GetYaxis() -> SetTitle( "Normalized Counts" );
    }

    SetsPhenixStyle();

    auto * c = new TCanvas( );
    c -> cd();
    gPad -> SetLogy();
    for ( size_t i = 0; i < histos.size(); ++i )
    {
        if ( i == 0 ) histos[i] -> Draw("HIST");
        else histos[i] -> Draw("HIST SAME");
    }
    for ( size_t i = 0; i < _opts.size(); ++i )
    {
        myText( 0.6, 0.8 - i * 0.05, colors[i], _opts[i].c_str() );
    }
    myText( 0.6, 0.6, kBlack, "sPHENIX Simulation", 0.04 );
    c -> SaveAs( "cemc_E_comparison.png" );



    std::cout << "Done quickplot" << std::endl;

    return 0;
}