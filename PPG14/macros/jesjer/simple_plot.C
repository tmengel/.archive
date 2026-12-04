#include <PlotUtils.h>

R__LOAD_LIBRARY( libmyana.so )

int simple_plot()
{
    const std::string inputdir = "/sphenix/user/tmengel/PPG14/macros/jesjer/output";
    
    const int flows[] = { 0, 3, 4 };
    const int nflows = sizeof(flows) / sizeof(flows[0]);
    const int rs[] = {2, 3, 4};
    const int nrs = sizeof(rs) / sizeof(rs[0]);

    const std::vector<std::string> planes = {"all", "ip", "op"};
    const std::string inhist_base = "h3_pt_res_cent";

    const double ptbins[] = { 10.0, 20.0, 30.0, 40.0 };
    const double centbins[] = { 0.0, 10.0, 20.0, 30.0, 40.0, 50.0, 60.0 , 70.0, 80.0, 90.0, 100.0 };
    const int nptbins = sizeof(ptbins) / sizeof(ptbins[0]) - 1;
    const int ncentbins = sizeof(centbins) / sizeof(centbins[0]) - 1;

    const std::string outdir = "output/simple_plot/";
    gSystem->Exec(Form("mkdir -p %s", outdir.c_str()));

    PlotUtils::SetStyle();
    TCanvas * c = new TCanvas();
    gPad -> SetRightMargin(0.15);

    for (int i = 0; i < nflows; ++i) {
        int flow = flows[i];
        for (int j = 0; j < nrs; ++j) {
            int r = rs[j];
            std::string file = Form("%s/R0%d_flow%d/flow%d_R0%d.root", inputdir.c_str(), r, flow, flow, r);
            auto infile = TFile::Open(file.c_str(), "READ");
            if (!infile || infile->IsZombie()) {
                std::cerr << "Error opening file: " << file << std::endl;
                continue;
            }
            std::string outdir_for_file = Form("%s/flow%d_R0%d/", outdir.c_str(), flow, r);
            gSystem->Exec(Form("mkdir -p %s", outdir_for_file.c_str()));

            for (const auto& plane : planes) {
                std::string hist = Form("%s_%s", inhist_base.c_str(), plane.c_str());
                auto h3 = (TH3D*)(infile->Get(hist.c_str())) ->Clone(Form("h3_%s_R0%d_flow%d", plane.c_str(), r, flow));

                // for (int ipt = 0; ipt < nptbins; ++ipt) {
                    for (int icent = 0; icent < ncentbins; ++icent) {
                        h3 -> GetZaxis() -> SetRange(h3 -> GetZaxis() -> FindBin(centbins[icent]), h3 -> GetZaxis() -> FindBin(centbins[icent+1]) - 1);
                        h3 -> GetXaxis() -> SetRange( h3 -> GetXaxis() -> FindBin(ptbins[0]), h3 -> GetXaxis() -> FindBin(ptbins[ nptbins ]) - 1);
                        c -> cd();
                        // gPad -> SetLogz();
                        auto h2 = (TH2D*)h3 -> Project3D("yx");
                        h2 -> GetXaxis() -> SetTitle("p_{T}^{truth} (GeV)");
                        h2 -> GetYaxis() -> SetTitle("p_{T}^{reco}/p_{T}^{truth}");
                        h2 -> Draw("colz");
                        auto prof = (TProfile*)h2 -> ProfileX(Form("prof_%s_R0%d_flow%d_cent%d-%d", plane.c_str(), r, flow, (int)centbins[icent], (int)centbins[icent+1]), 1, -1, "s");
                        prof -> SetLineColor(kRed);
                        prof -> SetMarkerColor(kRed);
                        prof -> SetMarkerStyle(kFullCircle);
                        prof -> SetMarkerSize(1.2);
                        prof -> Draw("same");
                        PlotUtils::myText(0.45, 0.85, kBlack, Form("R=0.%d, flow=%d, plane=%s, cent=%.0f-%.0f%%", r, flow, plane.c_str(), centbins[icent], centbins[icent+1]));
                        // c -> SaveAs(Form("%s/flow%d_R0%d_%s_pt%d-%d_cent%d-%d.png", outdir_for_file.c_str(), flow, r, plane.c_str(), (int)ptbins[ipt], (int)ptbins[ipt+1], (int)centbins[icent], (int)centbins[icent+1]));
                        c -> SaveAs(Form("%s/flow%d_R0%d_%s_cent%d-%d.pdf", outdir_for_file.c_str(), flow, r, plane.c_str(), (int)centbins[icent], (int)centbins[icent+1]));
                    }   // end loop over cent bins
                // } // end loop over pt bins
            } // end loop over planes

            infile -> Close();
        } // end loop over rs
    } // end loop over flows

    std::cout << "Finished drawing histograms for all flows, jetRs, planes, pt bins, and cent bins." << std::endl;
    return 0;

}