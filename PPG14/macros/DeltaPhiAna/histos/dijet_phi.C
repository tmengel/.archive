#include <sPhenixStyle.C>


void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}


int draw_dijet(
    const std::string & infileA , 
    const float pt1_min = 25.0,
    const float pt1_max = 1e6,
    const float pt2_min = 8.0
)
{

    auto f = TFile::Open(infileA.c_str());
    if (!f || f->IsZombie()) {
        std::cerr << "Error opening file: " << infileA << std::endl;
        return 1;
    }
    
    auto h1_nlead_cent = (TH1F*) f->Get("h1_nlead_sumeT") -> Clone("h1_nlead_cent");
    auto h1_nevents_cent = (TH1F*) f->Get("h1_nevents_sumeT") -> Clone("h1_nevents_cent");
    auto h2_phi_dijet_sumeT = (TH2F*) f->Get("h2_phi_dijet_sumeT") -> Clone("h2_phi_dijet_sumeT");

    if ( !h1_nlead_cent || !h2_phi_dijet_sumeT )
    {
        std::cerr << "Error: Could not find all required histograms in file: " << infileA << std::endl;
        return 1;
    }

    SetsPhenixStyle();

    const double cent_bins[] = {
        0, 200, 300, 
        400, 500, 600, 
        700, 800, 900, 
        1000, 1100, 1200, 
        1300, 1400, 1500, 
        1600, 1700 
    };
    const int n_cent_bins = sizeof(cent_bins) / sizeof(double) - 1;

    const double xx1 = 0.19;
    const double xx2 = 0.6;
    const double yy1 = 0.85;
    const double yy2 = 0.85;
    const double text_size = 0.04;
    const double dy = text_size + 0.01;

    std::vector< std::string > tags = {
        "#it{#bf{sPHENIX} Internal}",
        "Au + Au #sqrt{s_{_{NN}}} = 200 GeV",
        // Form( "%0.1f #geq p_{T,1} > %0.1f GeV", 
    };
    if (pt1_max < 1e6) 
    {
        tags.push_back( Form( "%0.1f #geq p_{T,1} > %0.1f GeV", pt1_max, pt1_min ) );
    }
    else 
    {
        tags.push_back( Form( "p_{T,1} > %0.1f GeV", pt1_min ) );
    }
    if (pt2_min >= 0) 
    {
       
        tags.push_back( Form( "p_{T,2} > %0.1f GeV", pt2_min ) );
    }

   
    
    TGraphErrors * g_ratio = new TGraphErrors(n_cent_bins);
    
    for ( int icent = 0 ; icent < n_cent_bins; ++icent )
    {

        auto c = new TCanvas("c", "c", 1200, 1000);
        c -> cd();
        gPad -> SetLeftMargin(0.14);
        gPad -> SetRightMargin(0.05);
        gPad -> SetBottomMargin(0.14);
        gPad -> SetTopMargin(0.08);
        float cent_min = cent_bins[icent];
        float cent_max = cent_bins[icent+1];

        h2_phi_dijet_sumeT -> GetYaxis() -> SetRange( h2_phi_dijet_sumeT -> GetYaxis() -> FindBin( cent_min ), h2_phi_dijet_sumeT -> GetYaxis() -> FindBin( cent_max ) );
        
        float nlead = h1_nevents_cent -> Integral( h1_nevents_cent -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent -> GetXaxis() -> FindBin( cent_max ) );


        auto h1 = (TH1F*) h2_phi_dijet_sumeT -> ProjectionX( Form( "h_incl_cent_%d", icent ) );

        h1 -> Scale(1.0/nlead, "width");
        h1 -> GetYaxis() -> SetRangeUser( 0, 1.5 * h1 -> GetMaximum() );
        h1 -> GetXaxis() -> SetTitle( "|#phi_{dijet}|" );
        h1 -> GetYaxis() -> SetTitle( "Normalized Counts" );

        h1 -> SetLineColor( kBlack );
        h1 -> SetMarkerColor( kBlack );
        h1 -> SetMarkerStyle( kFullCircle );

        h1 -> Draw("E1");
        h1 -> GetXaxis() -> SetTitleSize(0.05);
        h1 -> GetXaxis() -> SetLabelSize(0.05);
        for ( size_t i = 0; i < tags.size(); ++i ) 
        {
            myText( xx1, yy1 - i*dy, kBlack, tags[i].c_str(), text_size );
        }
        // myText( xx1, yy1 - tags.size()*dy, kBlack, Form( "%d - %d%%", (int)cent_min, (int)cent_max ), text_size );
        myText( xx1, yy1 - tags.size()*dy, kBlack, Form( "%0.f < #SigmaE_{T} < %0.f GeV", cent_min, cent_max ), text_size );

        // draw a line from at pi/4, 3pi/4
        TLine * line = new TLine( TMath::Pi()/4, 0, TMath::Pi()/4, h1 -> GetMaximum() );
        line -> SetLineColor( kRed + 2 );
        line -> SetLineStyle( kDashed );
        line -> Draw("SAME");
        line = new TLine( 3*TMath::Pi()/4, 0, 3*TMath::Pi()/4, h1 -> GetMaximum() );
        line -> SetLineColor( kRed + 2 );
        line -> SetLineStyle( kDashed );
        line -> Draw("SAME");

        // get the integral in the range [0, pi/4] and [3pi/4, pi]
        float integral_in = h1 -> Integral( h1 -> GetXaxis() -> FindBin( 0.0 ), h1 -> GetXaxis() -> FindBin( 0.25*TMath::Pi() ) ) + h1 -> Integral( h1 -> GetXaxis() -> FindBin( 0.75*TMath::Pi() ), h1 -> GetXaxis() -> FindBin( 1.0*TMath::Pi() ) );
        float integral_out = h1 -> Integral( h1 -> GetXaxis() -> FindBin( 0.25*TMath::Pi() ), h1 -> GetXaxis() -> FindBin( 0.75*TMath::Pi() ) );
        float ratio = integral_out / integral_in;
        std::cout << Form( "Centrality: %0.f - %0.f%%, Integral In: %f, Integral Out: %f, Ratio: %f", cent_min, cent_max, integral_in, integral_out, ratio ) << std::endl;
        g_ratio -> SetPoint( icent, (cent_min + cent_max)/2, ratio );
        g_ratio -> SetPointError( icent, (cent_max - cent_min)/2, 0.0);

        c -> Update();
        c -> SaveAs( Form( "dijet_cent_%d-%d.png", (int)cent_min, (int)cent_max ) );
        delete c;
    }

    auto c = new TCanvas("c_ratio", "c_ratio", 800, 600);
    gPad -> SetLeftMargin(0.14);
    gPad -> SetRightMargin(0.05);
    gPad -> SetBottomMargin(0.14);
    gPad -> SetTopMargin(0.08);
    g_ratio -> SetMarkerStyle( kFullCircle );
    g_ratio -> SetMarkerColor( kBlack );
    g_ratio -> SetLineColor( kBlack );
    g_ratio -> GetXaxis() -> SetTitle( "#SigmaE_{T} (GeV)" );
    g_ratio -> GetYaxis() -> SetTitle( "Out/In Ratio" );
    g_ratio -> GetXaxis() -> SetTitleSize(0.05);
    g_ratio -> GetXaxis() -> SetLabelSize(0.05);
    g_ratio -> GetYaxis() -> SetTitleSize(0.05);
    g_ratio -> GetYaxis() -> SetLabelSize(0.05);
       g_ratio -> GetYaxis() -> SetRangeUser( 0, 1.5 );
    g_ratio -> Draw("AP");
    myText( xx1, yy1, kBlack, "Vertical/Horizontal Ratio", text_size );
    c -> Update();
    c -> SaveAs( "dijet_ratio.png" );
  
    f -> Close();
    return 0;

}

std::string getfile(
    const std::string & sampleA, 
    const std::string & sampleB, 
    float pt1_min, 
    float pt1_max, 
    float pt2_min
)
{
    // constants
    // /sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_1d
    const std::string outdir = "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d";
    const float energy_min      = 0.0;
    const float deta_min        = 0.8;
    const float max_abs_zvrtx   = 100.0;
    const float jet_abs_eta_max = 1.1 - 0.3;
    const float pt2_max = 1e6;
    std::string outfile = Form( "%s/dphi_%s_w_%s_pt1_%.0f-%.0f_pt2_%.0f-%.0f_z%d_deta%.0f_minJetE%d_absEta%.0f.root", 
        outdir.c_str(), 
        sampleA.c_str(), 
        sampleB.empty() ? "none" : sampleB.c_str(),
        10*pt1_min, 10*pt1_max, 
        10*pt2_min, 10*pt2_max, 
        static_cast<int>(max_abs_zvrtx), 10*deta_min, static_cast<int>(energy_min), 10*jet_abs_eta_max );
    
    return outfile;
}

int dijet_phi()
{
    
    const std::vector< std::string > mc_samples = {
        "run31_MB_scaled111_jets",
        "run31_MB_unscaled_jets",
        "overlay_scaled111",
        "Jet30_scaled_clean_hadded_v2",
    };
    const std::vector< std::string > data_samples = {
        "run2auau_ana509_2024p022_v001_grl",
        "run2auau_preIS_2025_grl"
    };
    
    auto fileA = getfile( data_samples[1], "", 8.0, 1e6, 8.0 );

    return draw_dijet( fileA, 8.0, 1e6, 8.0 );
    
    
 
}