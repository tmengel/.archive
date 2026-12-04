#ifndef __PLOT_C__
#define __PLOT_C__

#include <sPhenixStyle.C>
#include <AnaUtils.h>
#include <cppBash.h>

R__LOAD_LIBRARY( libmyana.so )

void myText( double x, double y, int color, const char * text, float size = 0.04 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}


int plot()
{
    SetsPhenixStyle();
    std::vector < std::string > infiles = {
        "rootfiles/dphi_data_cent0-10.root",
        "rootfiles/dphi_scaled_run31_cent0-10.root",
        "rootfiles/dphi_scaled_run31_cent0-10_MB.root",
        "rootfiles/dphi_run31_cent0-10.root",
        "rootfiles/dphi_run31_cent0-10_MB.root",
    };
    const int colors[] = { kBlack, kRed, kBlue, kGreen+2, kMagenta };

    auto c = new TCanvas("c", "c", 1200, 800);
    c -> cd();
    gPad -> SetRightMargin(0.05);
    gPad -> SetLeftMargin(0.15);
    gPad -> SetBottomMargin(0.15);
    gPad -> SetTopMargin(0.05);

        
    const float PT1_THRES = 25.0;
    const float PT2_THRES = 8.0;
    const std::string & SPHENIXTAG ="#it{#bf{#color[1]{sPHENIX}}}#kern[0.1]{#it{Internal}}";
    const std::string & DATATAG = "Au+Au#kern[0.1]{#sqrt{#it{s}_{_{NN}}}} = 200 GeV";
    const std::string & PT1TAG = Form("#it{p}_{T,1} #geq %.1f GeV", PT1_THRES);
    const std::string & PT2TAG = Form("#it{p}_{T,assoc.} #geq%.1f GeV", PT2_THRES);
    std::vector< std::string > tags = {
        SPHENIXTAG, 
        DATATAG, 
        Form("Centrality: %d-%d%%", 0, 10), 
        "Inclusive #Delta#phi",
        PT1TAG, 
        PT2TAG
    };
    std::vector< std::string > legend_labels = {
        "Data",
        "Sim (Scaled)",
        "Sim (Scaled, MB Weights)",
        "Sim (Unscaled)",
        "Sim (Unscaled, MB Weights)"
    };

    
    for ( size_t i = 0; i < infiles.size(); ++i )
    {
        auto f = TFile::Open( infiles[i].c_str() );
        if ( !f || f -> IsZombie() )
        {
            std::cerr << "Error opening file: " << infiles[i] << std::endl;
            continue;
        }
        auto h1_dphi = (TH1D*)f -> Get("h1_dphi") -> Clone( Form("h1_dphi_%zu", i) );
        auto h1_nleads = (TH1D*)f -> Get("h1_nleads") -> Clone( Form("h1_nleads_%zu", i) );

        if ( !h1_dphi || !h1_nleads )
        {
            std::cerr << "Error: h1_dphi not found in file: " << infiles[i] << std::endl;
            f -> Close();
            continue;
        }
        c -> cd();
        double nleads = h1_nleads -> Integral();
        std::cout << "Number of leading jets (from h1_nleads integral) in file " << infiles[i] << ": " << nleads << std::endl;
        h1_dphi -> SetLineColor( colors[i % (sizeof(colors)/sizeof(int))] );
        h1_dphi -> SetLineWidth(2);
        h1_dphi -> SetMarkerStyle(20);
        h1_dphi -> SetMarkerColor( colors[i % (sizeof(colors)/sizeof(int))] );
        h1_dphi -> SetMarkerSize(1.0);
        h1_dphi -> Scale( 1.0 / nleads , "width" );
        // h1_dphi -> Scale( 1.0 / h1_dphi -> Integral() , "width" );
        h1_dphi -> GetXaxis() -> SetTitle("#Delta#phi");
        h1_dphi -> GetYaxis() -> SetTitle("1/N_{trig} dN/d#Delta#phi");
        h1_dphi -> GetYaxis() -> SetRange(0, h1_dphi -> GetMaximum() * 2.0);
        if ( i == 0 ) h1_dphi -> Draw();
        else h1_dphi -> Draw("same");

        std::cout << "Plotted histogram from file: " << infiles[i] << std::endl;
    }
    c -> Update();
    for ( size_t i = 0; i < infiles.size(); ++i )
    {
        myText( 0.5, 0.85 - i*0.05, colors[i % (sizeof(colors)/sizeof(int))], legend_labels[i].c_str() );
    }
    for ( size_t i = 0; i < tags.size(); i++ ) {
        myText( 0.15, 0.85 - (infiles.size() + i)*0.05, kBlack, tags[i].c_str() , 0.04 );
    }
    c -> Update();
    c -> SaveAs("dphi_comparison.png");

    std::cout << "Finished plotting." << std::endl;
    return 0;
}

#endif