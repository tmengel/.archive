#include <sPhenixStyle.C>


void myText( double x, double y, int color, const char * text, float size = 0.03 ) 
{
  TLatex l;
  l.SetNDC();
  l.SetTextColor(color);
  l.SetTextSize(size);
  l.DrawLatex(x, y, text);
}

std::string LABELA = "MB Scaled";
std::string LABELB = "MB Unscaled";
std::string LABELC = "Overlay";
std::string prefixDir ="plots/";

int draw_dphi_file(
    const std::string & infileA , 
    const std::string & infileB , 
    const std::string & infileC ,
    const float pt1_min = 25.0,
    const float pt1_max = 1e6,
    const float pt2_min = 8.0
)
{

    std::cout << "Input file A: " << infileA << std::endl;
    std::cout << "Input file B: " << infileB << std::endl;
    std::cout << "Input file C: " << infileC << std::endl;
    auto f = TFile::Open(infileA.c_str());
    if (!f || f->IsZombie()) {
        std::cerr << "Error opening file: " << infileA << std::endl;
        return 1;
    }
    auto h2_dphi_cent_incl = (TH2F*) f->Get("h2_dphi_cent_incl");
    auto h2_dphi_cent_incl_deta = (TH2F*) f->Get("h2_dphi_cent_incl_deta");
    auto h2_dphi_cent_excl = (TH2F*) f->Get("h2_dphi_cent_excl");
    auto h1_nlead_cent = (TH1F*) f->Get("h1_nlead_cent");
    auto h1_nevents_cent = (TH1F*) f->Get("h1_nevents_cent");
    auto h2_sumeT_cent = (TH2F*) f->Get("h_sumeT_cent");
    if ( !h2_dphi_cent_incl || !h2_dphi_cent_incl_deta || !h2_dphi_cent_excl || !h1_nlead_cent || !h1_nevents_cent )
    {
        std::cerr << "Error: Could not find all required histograms in file: " << infileA << std::endl;
        return 1;
    }
    auto h2_phi_dijet_sumeT = (TH2F*) f->Get("h2_phi_dijet_sumeT");

    auto fB = TFile::Open(infileB.c_str());
    if (!fB || fB->IsZombie()) {
        std::cerr << "Error opening file: " << infileB << std::endl;
        return 1;
    }
    auto h2_dphi_cent_incl_B = (TH2F*) fB->Get("h2_dphi_cent_incl") -> Clone("h2_dphi_cent_incl_B");
    auto h2_dphi_cent_incl_deta_B = (TH2F*) fB->Get("h2_dphi_cent_incl_deta") -> Clone("h2_dphi_cent_incl_deta_B");
    auto h2_dphi_cent_excl_B = (TH2F*) fB->Get("h2_dphi_cent_excl") -> Clone("h2_dphi_cent_excl_B");
    auto h1_nlead_cent_B = (TH1F*) fB->Get("h1_nlead_cent") -> Clone("h1_nlead_cent_B");
    auto h1_nevents_cent_B = (TH1F*) fB->Get("h1_nevents_cent") -> Clone("h1_nevents_cent_B");
    auto h2_sumeT_cent_B = (TH2F*) fB->Get("h_sumeT_cent") -> Clone("h2_sumeT_cent_B");
    auto h2_phi_dijet_sumeT_B = (TH2F*) fB->Get("h2_phi_dijet_sumeT") -> Clone("h2_phi_dijet_sumeT_B");

    auto fC = TFile::Open(infileC.c_str());
    if (!fC || fC->IsZombie()) {
        std::cerr << "Error opening file: " << infileC << std::endl;
        return 1;
    }
    auto h2_dphi_cent_incl_C = (TH2F*) fC->Get("h2_dphi_cent_incl") -> Clone("h2_dphi_cent_incl_C");
    auto h2_dphi_cent_incl_deta_C = (TH2F*) fC->Get("h2_dphi_cent_incl_deta") -> Clone("h2_dphi_cent_incl_deta_C");
    auto h2_dphi_cent_excl_C = (TH2F*) fC->Get("h2_dphi_cent_excl") -> Clone("h2_dphi_cent_excl_C");
    auto h1_nlead_cent_C = (TH1F*) fC->Get("h1_nlead_cent") -> Clone("h1_nlead_cent_C");
    auto h1_nevents_cent_C = (TH1F*) fC->Get("h1_nevents_cent") -> Clone("h1_nevents_cent_C");
    auto h2_sumeT_cent_C = (TH2F*) fC->Get("h_sumeT_cent") -> Clone("h2_sumeT_cent_C");
    auto h2_phi_dijet_sumeT_C = (TH2F*) fC->Get("h2_phi_dijet_sumeT") -> Clone("h2_phi_dijet_sumeT_C");


    SetsPhenixStyle();

    const double sumeT_bins[] = {
        0, 200, 300, 
        400, 500, 600, 
        700, 800, 900, 
        1000, 1100, 1200, 
        1300, 1400, 1500, 
        1600, 1700 
    };
    const int n_sumeT_bins = sizeof(sumeT_bins) / sizeof(double) - 1;
    const float cent_bins[] = { 0 , 10 , 30, 50, 100  };
    const int n_cent_bins = sizeof(cent_bins) / sizeof(float) - 1;


    const double xx1 = 0.19;
    const double xx2 = 0.65;
    const double yy1 = 0.85;
    const double yy2 = 0.85;
    const double text_size = 0.04;
    const double dy = text_size + 0.01;

    std::vector< std::string > tags = {
        "#it{#bf{sPHENIX} Internal}",
        "Au + Au #sqrt{s_{_{NN}}} = 200 GeV",
        "Inclusive #Delta#phi, |#Delta#eta| > 0.8",
        // Form( "%0.1f #geq p_{T,1} > %0.1f GeV", 
        // Form( "p_{T,2} > %0.1f GeV", 10.1 )
    };
    if (pt1_max < 1e6) 
    {
        tags.push_back( Form( "%0.1f #leq p_{T,1} < %0.1f GeV", pt1_min, pt1_max ) );
    }
    else 
    {
        tags.push_back( Form( "p_{T,1} > %0.1f GeV", pt1_min ) );
    }
    if (pt2_min >= 0) 
    {
       
        tags.push_back( Form( "p_{T,2} > %0.1f GeV", pt2_min ) );
    }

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
    
    for ( int icent = 0 ; icent < n_cent_bins; ++icent )
    {
        float cent_min = cent_bins[icent];
        float cent_max = cent_bins[icent+1];

        std::cout << "Centrality bin: " << cent_min << " - " << cent_max << "%" << std::endl;

        h2_dphi_cent_incl -> GetYaxis() -> SetRange( h2_dphi_cent_incl -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_incl -> GetYaxis() -> FindBin( cent_max ) );
        h2_dphi_cent_incl_deta -> GetYaxis() -> SetRange( h2_dphi_cent_incl_deta -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_incl_deta -> GetYaxis() -> FindBin( cent_max ) );
        h2_dphi_cent_excl -> GetYaxis() -> SetRange( h2_dphi_cent_excl -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_excl -> GetYaxis() -> FindBin( cent_max ) );
        
        h2_dphi_cent_incl_B -> GetYaxis() -> SetRange( h2_dphi_cent_incl_B -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_incl_B -> GetYaxis() -> FindBin( cent_max ) );
        h2_dphi_cent_incl_deta_B -> GetYaxis() -> SetRange( h2_dphi_cent_incl_deta_B -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_incl_deta_B -> GetYaxis() -> FindBin( cent_max ) );
        h2_dphi_cent_excl_B -> GetYaxis() -> SetRange( h2_dphi_cent_excl_B -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_excl_B -> GetYaxis() -> FindBin( cent_max ) );
        
        h2_dphi_cent_incl_C -> GetYaxis() -> SetRange( h2_dphi_cent_incl_C -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_incl_C -> GetYaxis() -> FindBin( cent_max ) );
        h2_dphi_cent_incl_deta_C -> GetYaxis() -> SetRange( h2_dphi_cent_incl_deta_C -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_incl_deta_C -> GetYaxis() -> FindBin( cent_max ) );
        h2_dphi_cent_excl_C -> GetYaxis() -> SetRange( h2_dphi_cent_excl_C -> GetYaxis() -> FindBin( cent_min ), h2_dphi_cent_excl_C -> GetYaxis() -> FindBin( cent_max ) );

        float nlead = h1_nlead_cent -> Integral( h1_nlead_cent -> GetXaxis() -> FindBin( cent_min ), h1_nlead_cent -> GetXaxis() -> FindBin( cent_max ) );
        float nevents = h1_nevents_cent -> Integral( h1_nevents_cent -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent -> GetXaxis() -> FindBin( cent_max ) );
        std::cout << "\tNumber of leading jets: " << nlead << std::endl;
        std::cout << "\tNumber of events: " << nevents << std::endl;
        float nlead_B = h1_nlead_cent_B -> Integral( h1_nlead_cent_B -> GetXaxis() -> FindBin( cent_min ), h1_nlead_cent_B -> GetXaxis() -> FindBin( cent_max ) );
        float nevents_B = h1_nevents_cent_B -> Integral( h1_nevents_cent_B -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent_B -> GetXaxis() -> FindBin( cent_max ) );
        std::cout << "\tNumber of leading jets (file B): " << nlead_B << std::endl;
        std::cout << "\tNumber of events (file B): " << nevents_B << std::endl;
        float nlead_C = h1_nlead_cent_C -> Integral( h1_nlead_cent_C -> GetXaxis() -> FindBin( cent_min ), h1_nlead_cent_C -> GetXaxis() -> FindBin( cent_max ) );
        float nevents_C = h1_nevents_cent_C -> Integral( h1_nevents_cent_C -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent_C -> GetXaxis() -> FindBin( cent_max ) );
        std::cout << "\tNumber of leading jets (file C): " << nlead_C << std::endl;
        std::cout << "\tNumber of events (file C): " << nevents_C << std::endl;


        auto h_incl = (TH1F*) h2_dphi_cent_incl -> ProjectionX( Form( "h_incl_cent_%d", icent ) );
        // auto h_incl = (TH1F*) h2_dphi_cent_incl_deta -> ProjectionX( Form( "h_incl_deta_cent_%d", icent ) );
        auto h_excl = (TH1F*) h2_dphi_cent_excl -> ProjectionX( Form( "h_excl_cent_%d", icent ) );

        auto h_incl_B = (TH1F*) h2_dphi_cent_incl_B -> ProjectionX( Form( "h_incl_cent_B_%d", icent ) );
        // auto h_incl_B = (TH1F*) h2_dphi_cent_incl_deta_B -> ProjectionX( Form( "h_incl_deta_cent_B_%d", icent ) );
        auto h_excl_B = (TH1F*) h2_dphi_cent_excl_B -> ProjectionX( Form( "h_excl_cent_B_%d", icent ) );

        auto h_incl_C = (TH1F*) h2_dphi_cent_incl_C -> ProjectionX( Form( "h_incl_cent_C_%d", icent ) );
        // auto h_incl_C = (TH1F*) h2_dphi_cent_incl_deta_C -> ProjectionX( Form( "h_incl_deta_cent_C_%d", icent ) );
        auto h_excl_C = (TH1F*) h2_dphi_cent_excl_C -> ProjectionX( Form( "h_excl_cent_C_%d", icent ) );

        h_incl -> Scale( 1.0 / nlead , "width" );
        // h_incl_deta -> Scale( 1.0 / nlead , "width" );
        // h_excl -> Scale( 1.0 / nlead , "width" );

        h_incl_B -> Scale( 1.0 / nlead_B , "width" );
        // h_incl_deta_B -> Scale( 1.0 / nlead_B , "width" );
        // h_excl_B -> Scale( 1.0 / nlead_B , "width" );
        
        h_incl_C -> Scale( 1.0 / nlead_C , "width" );
        // h_incl_deta_C -> Scale( 1.0 / nlead_C , "width" );
        // h_excl_C -> Scale( 1.0 / nlead_C , "width" );

        // float maxy = std::max( h_incl -> GetMaximum(), std::max( h_incl_deta -> GetMaximum(), h_excl -> GetMaximum() ) );
        float maxy_B = h_incl_B -> GetMaximum();
        // float maxy_C = std::max( h_incl_C -> GetMaximum(), std::max( h_incl_deta_C -> GetMaximum(), h_excl_C -> GetMaximum() ) );

        float global_maxy = maxy_B;

        h_incl -> SetMaximum( 1.3*global_maxy );
        h_incl -> GetXaxis() -> SetTitle( "|#Delta#phi|" );
        h_incl -> GetYaxis() -> SetTitle( "1/N_{lead} dN/d|#Delta#phi|" );
        
        h_incl -> SetLineColor( kRed + 2 );
        h_incl -> SetMarkerColor( kRed + 2 );
        h_incl -> SetMarkerStyle( kFullCircle );

        h_incl_B -> SetLineColor( kBlack );
        h_incl_B -> SetMarkerColor( kBlack );
        h_incl_B -> SetMarkerStyle( kFullCircle );

        h_incl_C -> SetLineColor( kAzure - 2 );
        h_incl_C -> SetMarkerColor( kAzure - 2 );
        h_incl_C -> SetMarkerStyle( kFullCircle );
        
        pads[icent] -> cd();
        // give h_incl the error bars from h_incl_C 
        for ( int ibin = 1; ibin <= h_incl -> GetNbinsX(); ++ibin )
        {
            h_incl -> SetBinError( ibin, h_incl_C -> GetBinError(ibin) );
        }
        h_incl -> Draw("E1");
        h_incl_B -> Draw("E1 SAME");
        // h_incl_C -> Draw("E1 SAME");

        if ( icent == n_cent_bins - 1 )
        {
            for ( size_t i = 0; i < tags.size(); ++i ) 
            {
                myText( xx1, yy1 - i*dy, kBlack, tags[i].c_str(), text_size );
            }
            myText( xx1, yy1 - tags.size()*dy, kBlack, Form( "%d - %d%%", (int)cent_min, (int)cent_max ), text_size );

            myText( xx1, yy1 - (1+tags.size())*dy, kBlack, LABELB.c_str(), text_size );
            myText( xx1, yy1 - (2+tags.size())*dy, kRed + 2, LABELA.c_str(), text_size );
            // myText( xx1, yy1 - (3+tags.size())*dy, kAzure - 2, LABELC.c_str(), text_size );
            // myText( xx2, yy2 - dy, kRed + 2, LABELA.c_str(), text_size );
            // myText( xx2, yy2 - 2*dy, kAzure - 2, LABELC.c_str(), text_size );
        }
        else
        {
            myText( xx1, yy1, kBlack, Form( "%d - %d%%", (int)cent_min, (int)cent_max ), text_size );
        }
        pads[icent] -> Update();

        c -> Update();

        // delete c ;
        std::cout << "\tCanvas saved as: " << Form( "dphi_cent_%d-%d.png", (int)cent_min, (int)cent_max ) << std::endl;
    }
    c -> SaveAs( Form( "%sdphi_cent_comparison.png", prefixDir.c_str() ) );

    delete c;
    // draw cent sumeT plots
    c = new TCanvas("c", "c", 1800*n_cent_bins, 1800); 
    c -> cd();
    c -> SetLeftMargin(0.0);
    c -> SetRightMargin(0.0);
    c -> SetBottomMargin(0.0);
    c -> SetTopMargin(0.0);
    // pads[ n_cent_bins ];
    for ( int i = 0; i < n_cent_bins; ++i )
    {
        pads[i] = new TPad( Form( "pad%d", i ), Form( "pad%d", i ), float(i)/n_cent_bins, 0, float(i+1)/n_cent_bins, 1 );
        pads[i] -> SetLeftMargin(0.14);
        pads[i] -> SetRightMargin(0.05);
        pads[i] -> SetBottomMargin(0.14);
        pads[i] -> SetTopMargin(0.08);
        pads[i] -> Draw();
    }
    auto h2_sumeT_cent_org = (TH2F*) h2_sumeT_cent -> Clone("h2_sumeT_cent_org");
    auto h2_sumeT_cent_B_org = (TH2F*) h2_sumeT_cent_B -> Clone("h2_sumeT_cent_B_org");
    if ( !h2_sumeT_cent_org || !h2_sumeT_cent_B_org )
    {
        std::cerr << "Error: Could not clone sumeT vs cent histograms" << std::endl;
        return 1;
    }
    for ( int icent = 0 ; icent < n_cent_bins; ++icent )
    {
        float cent_min = cent_bins[icent];
        float cent_max = cent_bins[icent+1];

        std::cout << "Centrality bin: " << cent_min << " - " << cent_max << "%" << std::endl;

        h2_sumeT_cent -> GetYaxis() -> SetRange( h2_sumeT_cent -> GetYaxis() -> FindBin( cent_min ), h2_sumeT_cent -> GetYaxis() -> FindBin( cent_max ) );
        h2_sumeT_cent_B -> GetYaxis() -> SetRange( h2_sumeT_cent_B -> GetYaxis() -> FindBin( cent_min ), h2_sumeT_cent_B -> GetYaxis() -> FindBin( cent_max ) );
        h2_sumeT_cent_org -> GetYaxis() -> SetRange( h2_sumeT_cent_org -> GetYaxis() -> FindBin( cent_min ), h2_sumeT_cent_org -> GetYaxis() -> FindBin( cent_max ) );
        h2_sumeT_cent_B_org -> GetYaxis() -> SetRange( h2_sumeT_cent_B_org -> GetYaxis() -> FindBin( cent_min ), h2_sumeT_cent_B_org -> GetYaxis() -> FindBin( cent_max ) );
        auto h_sumeT = (TH1F*) h2_sumeT_cent -> ProjectionX( Form( "h_sumeT_cent_%d", icent ) );
        auto h_sumeT_B = (TH1F*) h2_sumeT_cent_B -> ProjectionX( Form( "h_sumeT_cent_B_%d", icent ) );
        auto h_sumeT_org = (TH1F*) h2_sumeT_cent_org -> ProjectionX( Form( "h_sumeT_cent_org_%d", icent ) );
        auto h_sumeT_B_org = (TH1F*) h2_sumeT_cent_B_org -> ProjectionX( Form( "h_sumeT_cent_B_org_%d", icent ) );

        // h_sumeT -> Scale( 1.0 / h1_nevents_cent -> Integral( h1_nevents_cent -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent -> GetXaxis() -> FindBin( cent_max ) ), "width" );
        // h_sumeT_B -> Scale( 1.0 / h1_nevents_cent_B -> Integral( h1_nevents_cent_B -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent_B -> GetXaxis() -> FindBin( cent_max ) ), "width" );

        float nevents = h1_nevents_cent -> Integral( h1_nevents_cent -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent -> GetXaxis() -> FindBin( cent_max ) );
        float nevents_B = h1_nevents_cent_B -> Integral( h1_nevents_cent_B -> GetXaxis() -> FindBin( cent_min ), h1_nevents_cent_B -> GetXaxis() -> FindBin( cent_max ) );
        std::cout << "\tNumber of events: " << nevents << std::endl;
        std::cout << "\tNumber of events (file B): " << nevents_B << std::endl;
        float nlead = h1_nlead_cent -> Integral( h1_nlead_cent -> GetXaxis() -> FindBin( cent_min ), h1_nlead_cent -> GetXaxis() -> FindBin( cent_max ) );
        float nlead_B = h1_nlead_cent_B -> Integral( h1_nlead_cent_B -> GetXaxis() -> FindBin( cent_min ), h1_nlead_cent_B -> GetXaxis() -> FindBin( cent_max ) );
        std::cout << "\tNumber of leading jets: " << nlead << std::endl;
        std::cout << "\tNumber of leading jets (file B): " << nlead_B << std::endl;

        h_sumeT -> Scale( 1.0 / h_sumeT -> Integral() );
        h_sumeT_B -> Scale( 1.0 / h_sumeT_B -> Integral() );
        h_sumeT_org -> Scale( 1.0 / h_sumeT_org -> Integral() );
        h_sumeT_B_org -> Scale( 1.0 / h_sumeT_B_org -> Integral() );
        float maxy = std::max( h_sumeT -> GetMaximum(), h_sumeT_B -> GetMaximum() );

        h_sumeT -> SetMaximum( 1.5*maxy );
        h_sumeT -> GetXaxis() -> SetTitle( "#SigmaE_{T} (GeV)" );
        h_sumeT -> GetYaxis() -> SetTitle( "Counts" );
        h_sumeT -> SetLineColor( kBlack );
        h_sumeT -> SetMarkerColor( kBlack );
        h_sumeT -> SetMarkerStyle( kOpenCircle );

        h_sumeT_B -> SetLineColor( kRed + 2 );
        h_sumeT_B -> SetMarkerColor( kRed + 2 );
        h_sumeT_B -> SetMarkerStyle( kFullCircle );
        h_sumeT_B -> SetMaximum( 1.5*maxy );
        h_sumeT_B -> GetYaxis() -> SetTitle( "Prob" );
        h_sumeT_B -> GetXaxis() -> SetTitle( "#SigmaE_{T} (GeV)" );
        pads[icent] -> cd();
        h_sumeT -> Draw("E1");
        h_sumeT_B -> Draw("E1 SAME");
        h_sumeT_org -> SetLineColor( kBlue + 2 );
        h_sumeT_org -> Draw("E1 SAME");
        h_sumeT_B_org -> SetLineColor( kMagenta + 2 );
        h_sumeT_B_org -> Draw("E1 SAME");
        if ( icent == n_cent_bins - 1 )
        {
            for ( size_t i = 0; i < tags.size(); ++i ) 
            {
                myText( xx1, yy1 - i*dy, kBlack, tags[i].c_str(), text_size );
            }
            myText( xx1, yy1 - tags.size()*dy, kBlack, Form( "%d - %d%%", (int)cent_min, (int)cent_max ), text_size );
            // myText( xx2, yy2, kBlack, "File A", text_size );
            // myText( xx2, yy2 - dy, kRed + 2, "File B", text_size );
            myText( xx2, yy2, kBlack, LABELA.c_str(), text_size );
            myText( xx2, yy2 - dy, kRed + 2, LABELB.c_str(), text_size );
        }
        else
        {
            myText( xx1, yy1, kBlack, Form( "%d - %d%%", (int)cent_min, (int)cent_max ), text_size );
        }
        pads[icent] -> Update();
        c -> Update();
    }
    // c -> SaveAs( "sumeT_cent_comparison.png" );
    c -> SaveAs( Form( "%ssumeT_cent_comparison.png", prefixDir.c_str() ) );
    delete c;


    auto h1_sumeT = (TH1F*)f->Get("h1_nevents_sumeT") -> Clone("h1_sumeT_A");
    auto h1_sumeT_B = (TH1F*)fB->Get("h1_nevents_sumeT") -> Clone("h1_sumeT_B");
    h1_sumeT -> SetDirectory(0);
    h1_sumeT_B -> SetDirectory(0);
    h1_sumeT -> Scale( 1.0 / h1_sumeT -> Integral() );
    h1_sumeT_B -> Scale( 1.0 / h1_sumeT_B -> Integral() );
    auto c_sumeT = new TCanvas("c", "c", 800, 600);
    gPad -> SetLogy();
    h1_sumeT -> SetLineColor( kBlack );
    h1_sumeT -> SetMarkerColor( kBlack );
    h1_sumeT -> SetMarkerStyle( kOpenCircle );
    h1_sumeT -> SetMaximum( 10.5 * std::max( h1_sumeT -> GetMaximum(), h1_sumeT_B -> GetMaximum() ) );
    h1_sumeT -> GetXaxis() -> SetTitle( "#SigmaE_{T} (GeV)" );
    h1_sumeT -> GetYaxis() -> SetTitle( "Counts" );
    h1_sumeT -> Draw("E1");
    h1_sumeT_B -> SetLineColor( kRed + 2 );
    h1_sumeT_B -> SetMarkerColor( kRed + 2 );
    h1_sumeT_B -> SetMarkerStyle( kFullCircle );
    h1_sumeT_B -> SetMaximum( 1.5 * std::max( h1_sumeT -> GetMaximum(), h1_sumeT_B -> GetMaximum() ) );
    h1_sumeT_B -> GetXaxis() -> SetTitle( "#SigmaE_{T} (GeV)" );
    h1_sumeT_B -> GetYaxis() -> SetTitle( "Counts" );
    h1_sumeT_B -> Draw("E1 SAME");
    // myText( xx1, yy1, kBlack, "0-50% Centrality", text_size );
    myText( xx1, yy1 - dy, kBlack, Form( "p_{T,1} > %0.1f GeV, p_{T,2} > %0.1f GeV", pt1_min, pt2_min ), text_size );
    myText( xx2, yy2, kBlack, LABELA.c_str(), text_size );
    myText( xx2, yy2 - dy, kRed + 2, LABELB.c_str(), text_size );
    c_sumeT -> Update();
    // c_sumeT -> SaveAs( "sumeT_comparison.png" );
    c_sumeT -> SaveAs( Form( "%ssumeT_comparison.png", prefixDir.c_str() ) );
    delete c_sumeT;

    // close file
    f -> Close();
    fB -> Close();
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
    const std::string outdir = "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d_v5";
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

int draw_dphi()
{
    
    const std::vector< std::string > mc_samples = {
        // "run31_MB_scaled111_jets",
        // "run31_MB_unscaled_jets",
        // "overlay_scaled111",
        // "Jet30_scaled_clean_hadded_v2",
        // "run31_skimmed_jet20_v2",
        // "jet20_all_v1",
        // "run31_skimmed_jet20",
        "jet20_all"
    };
    const std::vector< std::string > data_samples = {
        // "run2auau_ana509_2024p022_v001_grl",
        // "run2auau_preIS_2025_grl",
        "pre_is_grl_run2auau"
    };
    
   
    // /sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d/dphi_jet20_all_v1_w_run2auau_preIS_2025_grl_pt1_250-10000000_pt2_80-10000000_z100_deta8_minJetE0_absEta8.root
    // /sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d/dphi_run2auau_preIS_2025_grl_w_none_pt1_250-10000000_pt2_80-10000000_z100_deta8_minJetE0_absEta8.root

    std::string fileA_new = getfile( mc_samples[0], data_samples[0], 25.0, 1e6, 8.0 );
    // "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d/dphi_run2auau_preIS_2025_grl_w_none_pt1_250-350_pt2_101-10000000_z100_deta8_minJetE0_absEta8.root";
    // "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d/dphi_overlay_scaled111_w_run2auau_preIS_2025_grl_pt1_250-10000000_pt2_80-10000000_z100_deta8_minJetE0_absEta8.root";
    // getfile( mc_samples[0], data_samples[0], 25.0, 1e6, 8.0 );
    auto fileB_new = getfile( data_samples[0], "" ,  25.0, 1e6, 8.0 );
    std::cout << "Generated file name for sample A: " << fileA_new << std::endl;
    std::cout << "Generated file name for sample B: " << fileB_new << std::endl;

    std::string fileA = "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d/dphi_jet20_all_v1_w_run2auau_preIS_2025_grl_pt1_250-10000000_pt2_80-10000000_z100_deta8_minJetE0_absEta8.root";
    std::string fileB = "/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d/dphi_run2auau_preIS_2025_grl_w_none_pt1_250-10000000_pt2_80-10000000_z100_deta8_minJetE0_absEta8.root";
    std::cout << "File A: " << fileA << std::endl;
    std::cout << "File B: " << fileB << std::endl;

    LABELA = "MC Reweighted";
    LABELB = "2024 Au+Au Jet Events";
    LABELC = "MC MB Event Reweight";
    prefixDir = "new_1D_";
    // gSystem -> Exec( Form( "mkdir -p %s", prefixDir.c_str() ) );
    return draw_dphi_file( fileA_new, fileB_new , fileA, 25.0, 1e6, 8.0 );
    
}