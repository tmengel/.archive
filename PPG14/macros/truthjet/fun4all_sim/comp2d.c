
#include <sPhenixStyle.C>
#include <PlotUtils.h>
// int comp2d()
// {
//     auto * fin = TFile::Open( "calospy_jetflag0_scale0.root", "READ" );
//     auto * h2d_hijing_only = (TH2D*) fin -> Get( "h2d_TOWERINFO_CALIB_HCALOUT" ) -> Clone( "h2d_hijing_only" );
//     auto * h2d_hijing_only_dead = (TH2D*) fin -> Get( "h2d_TOWERINFO_CALIB_HCALOUT_DEAD" ) -> Clone( "h2d_hijing_only_dead" );
//     // zero out all dead towers 
//     // for ( int i = 1; i <= h2d_hijing_only -> GetNbinsX(); ++i )
//     // {
//     //     for ( int j = 1; j <= h2d_hijing_only -> GetNbinsY(); ++j )
//     //     {
//     //         if ( h2d_hijing_only_dead -> GetBinContent( i, j ) > 0.5 ) { h2d_hijing_only -> SetBinContent( i, j, 0.0 ); h2d_hijing_only -> SetBinError( i, j, 0.0 ); }
//     //     }
//     // }
    
//     auto * finemb = TFile::Open( "calospy_jetflag20_scale1.root", "READ" );
//     auto * h2d_embed_scal = (TH2D*) finemb -> Get( "h2d_TOWERINFO_CALIB_HCALOUT" ) -> Clone( "h2d_embed" );
//     auto * h2d_embed_orig = (TH2D*) finemb -> Get( "h2d_TOWERINFO_CALIB_ORIGINAL_HCALOUT" ) -> Clone( "h2d_embed_orig" );
//     auto * h2d_embed_dead = (TH2D*) finemb -> Get( "h2d_TOWERINFO_CALIB_ORIGINAL_HCALOUT_DEAD" ) -> Clone( "h2d_embed_dead" );
//     auto * h2d_embed_scal_dead = (TH2D*) finemb -> Get( "h2d_TOWERINFO_CALIB_ORIGINAL_HCALOUT_DEAD" ) -> Clone( "h2d_embed_scal_dead" );
//     // zero out all dead towers
//     // for ( int i = 1; i <= h2d_embed_orig -> GetNbinsX(); ++i )
//     // {
//     //     for ( int j = 1; j <= h2d_embed_orig -> GetNbinsY(); ++j )
//     //     {
//     //         if ( h2d_embed_dead -> GetBinContent( i, j ) > 0.5 ) { h2d_embed_orig -> SetBinContent( i, j, 0.0 ); h2d_embed_orig -> SetBinError( i, j, 0.0 ); }
//     //         if ( h2d_embed_scal_dead -> GetBinContent( i, j ) > 0.5 ) { h2d_embed_scal -> SetBinContent( i, j, 0.0 ); h2d_embed_scal -> SetBinError( i, j, 0.0 ); }
//     //     }
//     // }

//     auto * finembunscal = TFile::Open( "calospy_jetflag20_scale0.root", "READ" );
//     auto * h2d_embed_unscal = (TH2D*) finembunscal -> Get( "h2d_TOWERINFO_CALIB_HCALOUT" ) -> Clone( "h2d_embed_unscal" );
//     auto * h2d_embed_unscal_dead = (TH2D*) finembunscal -> Get( "h2d_TOWERINFO_CALIB_HCALOUT_DEAD" ) -> Clone( "h2d_embed_unscal_dead" );
//     // for ( int i = 1; i <= h2d_embed_unscal -> GetNbinsX(); ++i )
//     // {
//     //     for ( int j = 1; j <= h2d_embed_unscal -> GetNbinsY(); ++j )
//     //     {
//     //         if ( h2d_embed_unscal_dead -> GetBinContent( i, j ) > 0.5 ) { h2d_embed_unscal -> SetBinContent( i, j, 0.0 ); h2d_embed_unscal -> SetBinError( i, j, 0.0 ); }
//     //     }
//     // }

//     std::cout << "h2d_hijing_only entries: " << h2d_hijing_only -> GetEntries() << std::endl;

//     auto * h2d_embed_minus_ho = (TH2D*) h2d_embed_orig -> Clone( "h2d_embed_minus_ho" );
//     h2d_embed_minus_ho -> Add( h2d_hijing_only, 0.11 );
//     h2d_embed_minus_ho -> Divide( h2d_embed_scal);
//     // h2d_embed_minus_ho -> Divide( h2d_hijing_only );
//     for ( int i = 1; i <= h2d_embed_minus_ho -> GetNbinsX(); ++i )
//     {
//         for ( int j = 1; j <= h2d_embed_minus_ho -> GetNbinsY(); ++j )
//         {
//             double val = h2d_embed_minus_ho -> GetBinContent( i, j );
//             if ( std::abs( val ) > 10.0 ) { h2d_embed_minus_ho -> SetBinContent( i, j, 0.0 ); h2d_embed_minus_ho -> SetBinError( i, j, 0.0 ); }
//         }
//     }
   
//     SetsPhenixStyle();
//     auto * c = new TCanvas();
//     gPad -> SetRightMargin( 0.15 );
//     c -> cd();
//     h2d_embed_minus_ho -> Draw( "colz" );
//     h2d_embed_minus_ho -> GetXaxis() -> SetTitle( "#eta" );
//     h2d_embed_minus_ho -> GetYaxis() -> SetTitle( "#phi" );
//     h2d_embed_minus_ho -> GetZaxis() -> SetTitle( "(E_{emb}^{scaled} - E_{hijing})/E_{emb}^{unscaled}" );
//     c -> SaveAs( "comp2d.png" );
//     h2d_embed_scal -> Draw( "colz" );
//     h2d_embed_scal -> GetXaxis() -> SetTitle( "#eta" );
//     h2d_embed_scal -> GetYaxis() -> SetTitle( "#phi" );
//     h2d_embed_scal -> GetZaxis() -> SetTitle( "E_{hcalout}^{scaled}" );
//     c -> SaveAs( "comp2d_scaled.png" );
//     h2d_embed_orig -> Draw( "colz" );
//     h2d_embed_orig -> GetXaxis() -> SetTitle( "#eta" );
//     h2d_embed_orig -> GetYaxis() -> SetTitle( "#phi" );
//     h2d_embed_orig -> GetZaxis() -> SetTitle( "E_{hcalout}^{original}" );
//     c -> SaveAs( "comp2d_original.png" );   
//     h2d_hijing_only -> Draw( "colz" );
//     h2d_hijing_only -> GetXaxis() -> SetTitle( "#eta" );
//     h2d_hijing_only -> GetYaxis() -> SetTitle( "#phi" );
//     h2d_hijing_only -> GetZaxis() -> SetTitle( "E_{hcalout}^{hijing}" );
//     c -> SaveAs( "comp2d_hijing.png" );
//     // make 1d ofall tower
//     TH1D * h1d_ho = h2d_embed_scal -> ProjectionX( "h1d_ho" );
//     h1d_ho -> Draw( "hist" );
//     h1d_ho -> GetXaxis() -> SetTitle( "E_{hcalout}^{scaled}" );
//     h1d_ho -> GetYaxis() -> SetTitle( "N_{towers}" );

//     c -> SaveAs( "comp1d.png" );

//     return 0;
// }   

int comp2d()
{
    SetsPhenixStyle();
    auto * finv1 = TFile::Open( "/sphenix/user/tmengel/Dijets-AuAu-PPG14/working/ue_scaling_comp/results/jesjer_v4/no_scaled_v2.root", "READ" );
    auto * h1_sumet_v1 = (TH1D*) finv1 -> Get( "histograms/h1_sumeT_all" ) -> Clone( "h1_sumeT_v1" );
    
    auto * finunscaled_v1 = TFile::Open( "/sphenix/user/tmengel/Dijets-AuAu-PPG14/working/ue_scaling_comp/results/jesjer_v4/scaled_v2.root", "READ" );
    auto * h1_sumet_unscaled_v1 = (TH1D*) finunscaled_v1 -> Get( "histograms/h1_sumeT_all" ) -> Clone( "h1_sumeT_unscaled_v1" );

    auto * fin = TFile::Open( "comp_sumet.root", "READ" );
    auto * h1_sumeT_dat = (TH1D*) fin -> Get( "h1_sumeT_dat" ) -> Clone( "h1_sumeT_dat" );

    std::cout << "Data sumet entries: " << h1_sumeT_dat -> GetEntries() << std::endl;
    h1_sumeT_dat -> SetLineColor( kBlack );
    h1_sumeT_dat -> SetLineWidth( 2 );
    h1_sumeT_dat -> SetLineStyle( 1 );
    h1_sumet_unscaled_v1 -> SetLineColor( kBlue );
    h1_sumet_unscaled_v1 -> SetLineWidth( 2 );
    h1_sumet_unscaled_v1 -> SetLineStyle( 2 );
    h1_sumet_v1 -> SetLineColor( kRed );
    h1_sumet_v1 -> SetLineWidth( 2 );
    h1_sumet_v1 -> SetLineStyle( 1 );


    SetsPhenixStyle();

    auto * c = new TCanvas();
    gPad -> SetLogy( 1 );
    gPad -> SetRightMargin( 0.15 );

    h1_sumeT_dat -> Scale( 1.0 / h1_sumeT_dat -> Integral() );
    h1_sumeT_dat -> GetXaxis() -> SetTitle( "#SigmaE_{T} [GeV]" );
    h1_sumeT_dat -> GetYaxis() -> SetTitle( "Prob." );
    h1_sumeT_dat -> GetXaxis() -> SetRangeUser( 0.0, 1800.0 );
    h1_sumeT_dat -> GetYaxis() -> SetRangeUser( 1e-4, 1e-1 );
    h1_sumeT_dat -> Draw( "hist" );

    h1_sumet_unscaled_v1 -> Scale( 1.0 / h1_sumet_unscaled_v1 -> Integral() );
    h1_sumet_unscaled_v1 -> Draw( "hist same" );
    
    h1_sumet_v1 -> Scale( 1.0 / h1_sumet_v1 -> Integral() );
    h1_sumet_v1 -> Draw( "hist same" );
    h1_sumeT_dat -> GetXaxis() -> SetNdivisions( 505 );

    PlotUtils::myText( 0.5, 0.85, kBlack, "#it{#bf{sPHENIX}} Internal" );
    PlotUtils::myText( 0.5, 0.8, kBlack, "Au+Au Data" );
    PlotUtils::myText( 0.5, 0.75, kBlue, "Scaled HIJING + PYTHIA8" );
    PlotUtils::myText( 0.5, 0.7, kRed, "HIJING + PYTHIA8" );
    c -> SaveAs( "comp_sumet.png" );
    c -> SaveAs( "comp_sumet.pdf" );

    
    gPad -> SetLogy( 0 );
    h1_sumet_unscaled_v1 -> Divide( h1_sumeT_dat );
    h1_sumet_v1 -> Divide( h1_sumeT_dat );
    h1_sumet_unscaled_v1 -> Draw( "hist" );
    h1_sumet_unscaled_v1 -> GetXaxis() -> SetTitle( "#SigmaE_{T} [GeV]" );
    h1_sumet_unscaled_v1 -> GetYaxis() -> SetTitle( "Scaled / Unscaled" );
    h1_sumet_unscaled_v1 -> GetXaxis() -> SetRangeUser( 0.0, 2000.0 );
    h1_sumet_unscaled_v1 -> GetYaxis() -> SetRangeUser( 0.0, 2.0 );
    h1_sumet_unscaled_v1 -> GetXaxis() -> SetNdivisions( 505 );
    h1_sumet_v1 -> Draw( "hist same" );

    auto * line = new TLine( 0.0, 1.0, 2000.0, 1.0 );
    line -> SetLineColor( kGray + 2 );
    line -> SetLineStyle( 2 );
    line -> SetLineWidth( 2 );
    line -> Draw( "same" );
    PlotUtils::myText( 0.5, 0.85, kBlack, "#it{sPHENIX} Internal" );
    PlotUtils::myText( 0.5, 0.8, kBlack, "Scaled v1 / Scaled v2" );
    c -> SaveAs( "comp_sumet_scaled_unscaled.png" );
    c -> SaveAs( "comp_sumet_scaled_unscaled.pdf" );


    fin -> Close();
    // static_cast<void>(h1_sumeT_dat);

    std::cout << "Finished comp2d" << std::endl;
    return 0;
    // h1_sumet -> Scale( h1_sumeT_dat -> Integral() / h1_sumet -> Integral() );






}