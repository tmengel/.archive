#include <PlotUtils.h>

R__LOAD_LIBRARY( libmyana.so )

int simple_plot_1d()
{
    const std::string inputdir = "/sphenix/user/tmengel/PPG14/macros/jesjer/output";
    
    const int flows[] = { 0, 3 };
    const int nflows = sizeof(flows) / sizeof(flows[0]);
    const int r = 3;

    const std::string inhist = "h3_pt_res_cent_all";

    const double centbins[] = { 0.0, 10.0 };
    const int ncentbins = sizeof(centbins) / sizeof(centbins[0]) - 1;
    const double ptbins[] = { 20.0, 25.0 };
    const int nptbins = sizeof(ptbins) / sizeof(ptbins[0]) - 1;
    const std::string outdir = "output/simple_plot_1d/";
    gSystem->Exec(Form("mkdir -p %s", outdir.c_str()));

    PlotUtils::SetStyle();
    TCanvas * c = new TCanvas();
    gPad -> SetRightMargin(0.15);
    // gPad -> SetLogy();
    TH3D * h3s[nflows];
    for (int i = 0; i < nflows; ++i) {
        int flow = flows[i];
       
        std::string file = Form("%s/R0%d_flow%d/flow%d_R0%d.root", inputdir.c_str(), r, flow, flow, r);
        auto infile = TFile::Open(file.c_str(), "READ");
        if (!infile || infile->IsZombie()) {
            std::cerr << "Error opening file: " << file << std::endl;
            continue;
        }

        h3s[i] = (TH3D*)(infile->Get(inhist.c_str())) ->Clone(Form("h3_R0%d_flow%d", r, flow));
        if ( !h3s[i] ) {
            std::cerr << "Error retrieving histogram: " << inhist << " from file: " << file << std::endl;
            infile->Close();
            continue;
        }
        h3s[i] -> SetDirectory(0); // Detach histogram from file
        infile -> Close();    
    }
    const int colors[] = { kBlack,kRed, kBlue, kGreen+2, kMagenta, kCyan+1 };
    for (int icent = 0; icent < ncentbins; ++icent) {
        std::vector<std::string> _labs {};
        for (int i = 0; i < nflows; ++i) {

            auto h3 = (TH3D*)h3s[i] ->Clone(Form("h3_R0%d_flow%d_cent%d-%d", r, flows[i], (int)centbins[icent], (int)centbins[icent+1]));
            h3 -> GetZaxis() -> SetRange( h3 -> GetZaxis() -> FindBin(centbins[icent]), h3 -> GetZaxis() -> FindBin(centbins[icent+1]) - 1);
            h3 -> GetXaxis() -> SetRange( h3 -> GetXaxis() -> FindBin(ptbins[0]), h3 -> GetXaxis() -> FindBin(ptbins[ nptbins ]) - 1);
            auto h1 = (TH1D*)h3 -> Project3D("y");

            // rebin 
            h1 -> Rebin(2);
            h1 -> GetXaxis() -> SetTitle("p_{T}^{reco}/p_{T}^{truth}");
            h1 -> GetYaxis() -> SetTitle("Entries");
            h1 -> SetLineColor(colors[i]);
            h1 -> SetMarkerColor(colors[i]);
            h1 -> SetMarkerStyle(kOpenCircle);

            auto f1 = new TF1(Form("f1_R0%d_flow%d_cent%d-%d", r, flows[i], (int)centbins[icent], (int)centbins[icent+1]), "gaus");
            f1 -> SetLineColor(colors[i]);
            h1 -> Fit(f1, "RQLN","", 0.0, 3.0);
            h1 -> Fit(f1, "RQLN","", f1->GetParameter(1) - 1.5*f1->GetParameter(2), f1->GetParameter(1) + 1.5*f1->GetParameter(2) );
            double jes = f1 -> GetParameter(1);
            double jer = f1 -> GetParameter(2) / jes;
            double jes_err = f1 -> GetParError(1);
            double jer_err = f1 -> GetParError(2) / jes + (f1->GetParameter(2) * jes_err) / (jes*jes);

            if ( i == 0 ) {
                h1 -> Draw("hist");
            } else {
                h1 -> Draw("hist same");
            }
            f1 -> SetLineWidth(1);
            f1 ->SetLineStyle(2);
            f1 -> Draw("same");
            _labs.push_back( Form("flow=%d: #mu=%.3f #pm %.3f,#sigma/#mu=%.3f #pm %.3f", flows[i], jes, jes_err, jer, jer_err) );
        }
        // draw labs 
        for ( size_t i = 0; i < _labs.size(); ++i ) {
            PlotUtils::myText(0.45, 0.85 - 0.05*i, colors[i], _labs[i].c_str(), 0.03);
        }
        PlotUtils::myText(0.45, 0.9, kBlack, Form("R=0.%d, cent=%.0f-%.0f%%", r, centbins[icent], centbins[icent+1]), 0.03);
        c -> SaveAs(Form("%s/simple_plot_R0%d_cent%d-%d.png", outdir.c_str(), r, (int)centbins[icent], (int)centbins[icent+1]));
    }   // end loop over cent bins

    std::cout << "Plots saved to directory: " << outdir << std::endl;

     // Clean up
    return 0;

}