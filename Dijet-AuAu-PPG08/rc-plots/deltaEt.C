#include <sPhenixStyle.C>



const int COLORS[] = {kBlack, kRed , kAzure-2, kCyan, kViolet, kCyan, kOrange+2, kMagenta+2, kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.2;
const float LINE_WIDTH = 2.0;

void deltaEt(const std::string &output_file = "deltaEt.png")
{

    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();

    const std::string input_file = "/sphenix/user/tmengel/AuAu-Dijets/condor_skim/simv5-rc/2024_MB.root";
    auto f = TFile::Open(input_file.c_str(), "READ");
    // auto rc_cent = (TGraphErrors*)f->Get("rc_sigma");
    auto rc_sub1_cent_2d = (TH2F*)f->Get("h2_dpT_cent");

    TGraphErrors * rc_sub1_cent = new TGraphErrors(rc_sub1_cent_2d->GetNbinsY());
    TGraphErrors * rc_sub1_mean_cent = new TGraphErrors(rc_sub1_cent_2d->GetNbinsY());
    TH1D * rc_sub1_cent_1d[rc_sub1_cent_2d->GetNbinsY()];
    for (int i = 1; i <= rc_sub1_cent_2d->GetNbinsY(); ++i) {
        double x = rc_sub1_cent_2d->GetYaxis()->GetBinCenter(i);
        rc_sub1_cent_2d->GetYaxis()->SetRange(i, i);
        TH1D * h1_proj = (TH1D*)rc_sub1_cent_2d->ProjectionX("h1_proj", i, i);
        float std = h1_proj->GetRMS();
        float std_error = h1_proj->GetRMSError();
        rc_sub1_cent->SetPoint(i-1, x, std);
        double xerr = rc_sub1_cent_2d->GetYaxis()->GetBinWidth(i) / 2.0;
        rc_sub1_cent->SetPointError(i-1, xerr, std_error);
        rc_sub1_mean_cent->SetPoint(i-1, x, h1_proj->GetMean());
        rc_sub1_mean_cent->SetPointError(i-1, xerr, h1_proj->GetMeanError());
        rc_sub1_cent_1d[i-1] = new TH1D(Form("rc_sub1_cent_1d_cent%d", i), Form("rc_sub1_cent_1d_cent%d", i), h1_proj->GetNbinsX(), h1_proj->GetXaxis()->GetXmin(), h1_proj->GetXaxis()->GetXmax());
        double x0 = rc_sub1_cent_2d->GetYaxis()->GetBinLowEdge(i);
        double xf = rc_sub1_cent_2d->GetYaxis()->GetBinUpEdge(i);
        // double xf = h1_proj->GetXaxis()->GetBinCenter(i) + h1_proj->GetXaxis()->GetBinWidth(i) / 2.0;
        rc_sub1_cent_1d[i-1] = (TH1D*)h1_proj->Clone(Form("rc_sub1_cent_1d_cent%d_%d", int(x0), int(xf)));
        delete h1_proj;
        std::cout << "Centrality: " << x << ", Std Dev: " << std << ", Error: " << std_error << std::endl;
    }
    rc_sub1_cent->SetName("rc_sub1_sigma_cent");
    rc_sub1_mean_cent->SetName("rc_sub1_mean_cent");
    rc_sub1_cent->GetXaxis()->SetRangeUser(0, 100);
    auto fout_rc = TFile::Open("rc_sub1_r03_MB.root", "RECREATE");
    fout_rc->cd();
    rc_sub1_cent->Write();
    rc_sub1_mean_cent->Write();
    for (int i = 0; i < rc_sub1_cent_2d->GetNbinsY(); ++i) {
        rc_sub1_cent_1d[i]->Write();
    }
    fout_rc->Close();



    auto fpois = TFile::Open("/sphenix/user/tmengel/UE-AuAu-PPG04/offline/plots/RandomCones/poisson.root", "READ");
    TGraphErrors * g_poission_basic = (TGraphErrors*)fpois->Get("g_poission_total");
    TGraphErrors * g_poission_v2_basic = (TGraphErrors*)fpois->Get("g_poission_v2_star");
    TGraphErrors * g_poission_v3_basic = (TGraphErrors*)fpois->Get("g_poission_v3_star");
    std::vector<TGraphErrors*> graphs_pois = {g_poission_basic, g_poission_v2_basic, g_poission_v3_basic};
    int ig =0;
    for ( auto g : graphs_pois ) {
        if ( !g ) { std::cout << "Error: Graph not found in poission histogram file." << std::endl; return; }
        g->SetLineColor(COLORS[ig]);
        g->SetLineStyle(ig);
        ig++;
    }
    
    auto frand = TFile::Open("/sphenix/user/tmengel/UE-AuAu-PPG04/offline/preliminary/RandomCones/random/cones.root", "READ");
    TGraphErrors * g_sub1_rand = (TGraphErrors*)frand->Get("Iterative");
    
    auto fbasic = TFile::Open("/sphenix/user/tmengel/UE-AuAu-PPG04/offline/preliminary/RandomCones/basic/cones.root", "READ");
    TGraphErrors * g_sub1_basic = (TGraphErrors*)fbasic->Get("Iterative");
    g_sub1_basic->SetName("g_sub1_basic");
  

    std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
    std::string DataType_Tag = "Au+Au#kern[0.05]{#sqrt{s_{NN}} = 200 GeV}";
    std::vector<std::string> tags = {sPHENIX_Tag, DataType_Tag};  

    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);

    TLegend * leg;
    TLegend * leg2;

    int colors[] = {kGreen+2, kAzure-2};
    int markers[] = {kFullTriangleUp, kFullSquare};
    float markersize = 1.7;
    int markers_rand[] = {kFullCircle, kOpenSquare};
    std::vector<std::string> labs = {"Iterative Method (PPG04)", "Iterative Method"};
    std::vector<std::string> labs_file = {"Iterative PPG04", "Iterative"};

    int linestyles_poission[] = {1, 2, 10};
    int linewidth_poission = 3;
    int colors_poission[] = {kBlack, kBlack, kBlack};

    double tx = 0.18;
    double ty = 0.25;

    std::vector<TGraphErrors*> graphs_basic = { g_sub1_basic, rc_sub1_cent};
    std::vector<TGraphErrors*> graphs_rand = { g_sub1_rand };

    std::vector<TGraphErrors*> graphs_poission = {g_poission_basic, g_poission_v2_basic, g_poission_v3_basic};
    float xmin = -1, xmax = 80;
    float ymin = 0, ymax = 7;
    std::string xlabel = "Centrality [%]";
    std::string ylabel = "#sigma(#delta E_{T}^{Raw}) [GeV]";
    for ( int i = 0; i < graphs_basic.size(); ++i ) {
        graphs_basic[i]->SetLineColor(colors[i]);
        graphs_basic[i]->SetMarkerColor(colors[i]);
        graphs_basic[i]->SetLineWidth(2);
        graphs_basic[i]->SetMarkerStyle(markers[i]);
        graphs_basic[i]->SetMarkerSize(markersize);
        for (int j = 0; j < graphs_basic[i]->GetN(); ++j) {
            if ( graphs_basic[i]->GetY()[j] > ymax ) { ymax = graphs_basic[i]->GetY()[j]; }
            graphs_basic[i]->SetPointError(j, 0, 0);
        }
        graphs_basic[i]->GetXaxis()->SetTitle(xlabel.c_str());
        graphs_basic[i]->GetYaxis()->SetTitle(ylabel.c_str());
       if(i==0){
            graphs_rand[i]->SetLineColor(colors[i]);
            graphs_rand[i]->SetMarkerColor(colors[i]);
            graphs_rand[i]->SetMarkerStyle(markers_rand[i]);
            graphs_rand[i]->SetMarkerSize(markersize);
            for (int j = 0; j < graphs_rand[i]->GetN(); ++j) {

                if ( graphs_rand[i]->GetY()[j] > ymax ) { ymax = graphs_rand[i]->GetY()[j]; }

                graphs_rand[i]->SetPointError(j, 0, 0);
            }
            graphs_rand[i]->GetXaxis()->SetTitle(xlabel.c_str());
            graphs_rand[i]->GetYaxis()->SetTitle(ylabel.c_str());     
        }
    }

    for ( int i = 0; i < graphs_poission.size(); ++i ) {
        graphs_poission[i]->SetLineColor(colors_poission[i]);
        graphs_poission[i]->SetLineStyle(linestyles_poission[i]);
        graphs_poission[i]->SetLineWidth(linewidth_poission);
        graphs_poission[i]->GetXaxis()->SetTitle(xlabel.c_str());
        graphs_poission[i]->GetYaxis()->SetTitle(ylabel.c_str());
    }
    

    tx = 0.55;
    ty = 0.88;
    c = new TCanvas("c", "c", 800, 800);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    leg = new TLegend(0.38,0.74,0.7,0.9);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(1);
    leg->SetColumnSeparation(0.0001);
    leg->SetTextSize(0.035);
    
    
    leg2 = new TLegend(0.58,0.64,0.7,0.8);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->SetNColumns(1);
    std::vector<std::string> labs_poission = {"#sigma_{P}", "#sigma_{P}+#sigma_{NS}(v_{2})", "#sigma_{P}+#sigma_{NS}(v_{2})+#sigma_{NS}(v_{3})"};
    
    g_sub1_basic->GetYaxis()->SetRangeUser(0.9, 6.1);
    g_sub1_basic->GetXaxis()->SetRangeUser(0,80);
    g_sub1_basic->GetYaxis()->SetTitle("#sigma(#delta E_{T}^{Raw}) [GeV]");
    g_sub1_basic->Draw("AP");
    rc_sub1_cent->Draw("Psame");
    g_sub1_rand->Draw("Psame");
    leg->AddEntry(g_sub1_basic, "Iterative Method (PPG04)", "P");
    g_sub1_rand->SetLineColor(kRed);
    g_sub1_rand->SetMarkerColor(kRed);
    leg->AddEntry(g_sub1_rand, "Randomized Tower#kern[0.05]{#eta}#kern[0.05]{#phi} (PPG04)", "P");
  
    leg->AddEntry(rc_sub1_cent, Form("Proposed Changes"), "P");
    g_poission_basic->Draw("Lsame");
    g_poission_v2_basic->Draw("Lsame");
    // g_poission_v3_basic->Draw("Lsame");
    leg->AddEntry(g_poission_basic, "#sigma_{P}", "l");
    leg->AddEntry(g_poission_v2_basic, "#sigma_{P}#oplus#sigma_{NS}(v_{2})", "l");
    // leg2->AddEntry(g_poission_v3_basic, "#sigma_{P}#oplus#sigma_{NS}(v_{2}+v_{3})", "l");
    leg->Draw("same");
    leg2->Draw("same");

    tx = 0.28;
    ty = 0.28;
    tex->SetTextSize(0.035);
    tex->DrawLatex(tx-0.1, ty, sPHENIX_Tag.c_str());
    tex->DrawLatex(tx-0.1, ty-0.06, DataType_Tag.c_str());
    tex->SetTextSize(0.035);
    // tex->DrawLatex(tx-0.1, ty-0.16, "#it{Open Points: Randomized#kern[0.05]{#eta#phi}}");
    // tex->DrawLatex(tx-0.1, ty-0.12, "#it{Closed Points: Basic Cones}");
    // c->SaveAs((outdir+"/sigma_et_vs_centrality.pdf").c_str());
    c->SaveAs("sigma_et_vs_centrality_all.png");
    delete c;
    delete leg2;
    delete leg;
    delete tex;




    
    fbasic->Close();
    frand->Close();
    fpois->Close();
    f->Close();

    return ;
}