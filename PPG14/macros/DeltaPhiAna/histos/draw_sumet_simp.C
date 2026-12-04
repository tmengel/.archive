void draw_sumet_simp()
{
    std::string file ="/sphenix/user/tmengel/DeltaPhiAna/histos/rootfiles_2d_v5/dphi_jet20_all_w_pre_is_grl_run2auau_pt1_250-10000000_pt2_80-10000000_z100_deta8_minJetE0_absEta8.root";
    auto f = TFile::Open( file.c_str() );

    auto h1_sumeT_org = (TH2F*) f->Get("h1_sumeT_org");
    auto h1_sumeT = (TH2F*) f->Get("h1_sumeT");
    auto c = new TCanvas( "c_sumeT", "c_sumeT", 800, 600 );
    gPad -> SetLogy();
    h1_sumeT_org -> SetLineColor( kBlue + 2 );
    h1_sumeT_org -> Draw("E1");
    h1_sumeT -> SetLineColor( kRed + 2 );
    h1_sumeT -> Draw("E1 SAME");
    c -> SaveAs( "sumeT_all.png" );

    auto c1 = new TCanvas( "c_sumeT_cent", "c_sumeT_cent", 800, 600 );
    c1 -> cd();
    const float cent_min = 0.0;
    const float cent_max = 10.0;
    auto h2_sumeT_cent_org = (TH2F*) f->Get("h2_sumeT_cent_org");
    auto h2_sumeT_cent = (TH2F*) f->Get("h_sumeT_cent");
    if ( !h2_sumeT_cent_org || !h2_sumeT_cent )
    {
        std::cerr << "Error: Could not retrieve sumeT vs cent histograms" << std::endl;
        return;
    }
    h2_sumeT_cent_org -> GetYaxis() -> SetRange( h2_sumeT_cent_org -> GetYaxis() -> FindBin( cent_min ), h2_sumeT_cent_org -> GetYaxis() -> FindBin( cent_max ) );
    h2_sumeT_cent -> GetYaxis() -> SetRange( h2_sumeT_cent -> GetYaxis() -> FindBin( cent_min ), h2_sumeT_cent -> GetYaxis() -> FindBin( cent_max ) );
    auto h1_sumeT_cent_org = (TH1F*) h2_sumeT_cent_org -> ProjectionX("h1_sumeT_cent_org");
    h1_sumeT_cent_org -> Scale( 1.0 / h1_sumeT_cent_org -> Integral() );
    auto h1_sumeT_cent = (TH1F*) h2_sumeT_cent -> ProjectionX("h1_sumeT_cent");
    h1_sumeT_cent -> Scale( 1.0 / h1_sumeT_cent -> Integral() );
    h1_sumeT_cent_org -> SetLineColor( kBlue + 2 );
    h1_sumeT_cent_org -> Draw("E1");
    h1_sumeT_cent -> SetLineColor( kRed + 2 );
    h1_sumeT_cent -> Draw("E1 SAME");
    c1 -> SaveAs( "sumeT_cent.png" );
}