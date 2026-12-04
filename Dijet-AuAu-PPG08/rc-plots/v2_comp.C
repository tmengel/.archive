#include <sPhenixStyle.C>



const int COLORS[] = {kBlack, kRed , kAzure-2, kCyan, kViolet, kCyan, kOrange+2, kMagenta+2, kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.2;
const float LINE_WIDTH = 2.0;


int v2_comp(const std::string &input_file = "/sphenix/user/tmengel/AuAu-Dijets/offline/output_PlotTrees_v2.root",
          const std::string &output_file = "v2_comp.png",
          const std::string &epfile_name = "/sphenix/user/tmengel/AuAu-Dijets/ep_res.root")
{
    auto f = TFile::Open(input_file.c_str(), "READ");
    if (!f || !f->IsOpen()) {
        std::cerr << "Error: Could not open input file: " << input_file << std::endl;
        return -1;
    }

      
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();



    auto v2_sub1_cent = (TH2F*)f->Get("v2_sub1_cent_p");
    auto v2_sub2_cent = (TH2F*)f->Get("v2_sub2_cent_p");
    for (int i = 1; i <= v2_sub1_cent->GetNbinsX(); ++i) {
        float v2_sub1 = v2_sub1_cent->GetBinContent(i);
        float v2_sub2 = v2_sub2_cent->GetBinContent(i);
        std::cout << "v2_sub1_cent bin " << i << ": " << v2_sub1 << std::endl;
        std::cout << "v2_sub2_cent bin " << i << ": " << v2_sub2 << std::endl;
    }

    auto epfile = TFile::Open(epfile_name.c_str(), "READ");
    auto gr_emcal_v2_final = (TGraphErrors*)epfile->Get("gr_emcal_v2_final");
    auto gr_hcalin_v2_final = (TGraphErrors*)epfile->Get("gr_ohcal_v2_final");
    TProfile * profile = (TProfile*)epfile->Get("h_ep_res");
    auto hres = (TH1F*)profile->ProjectionX("h_ep_res_proj");
    hres->RebinX(2);

    
    // auto fpois = TFile::Open("/sphenix/user/tmengel/UE-AuAu-PPG04/offline/plots/RandomCones/poisson.root", "READ");
    // auto star_v2 = (TGraphErrors*)fpois->Get("g_v2_star");
    
    gr_emcal_v2_final->SetLineColor(kBlue);
    gr_hcalin_v2_final->SetLineColor(kBlack);
    gr_emcal_v2_final->SetMarkerStyle(kOpenCircle);
    gr_hcalin_v2_final->SetMarkerStyle(kOpenSquare);
    gr_emcal_v2_final->SetMarkerColor(kBlue);
    gr_hcalin_v2_final->SetMarkerColor(kBlack);    

    std::vector<float> v2_sub1_corr = {};
    std::vector<float> v2_sub2_corr = {};

    for (int i = 1 ; i <= v2_sub1_cent->GetNbinsX(); ++i) {
        float x = v2_sub1_cent->GetXaxis()->GetBinCenter(i);
        float v2_sub1_val = v2_sub1_cent->GetBinContent(i);
        float v2_sub2_val = v2_sub2_cent->GetBinContent(i);
        float v2_sub1_err = v2_sub1_cent->GetBinError(i);
        float v2_sub2_err = v2_sub2_cent->GetBinError(i);   
        int this_bin = hres->GetXaxis()->FindBin(x);
        float res = hres->GetBinContent(this_bin);
        float ep_res = TMath::Sqrt( res );
        std::cout << "v2_sub1_val: " << v2_sub1_val << ", v2_sub2_val: " << v2_sub2_val << ", res: " << res << ", ep_res: " << ep_res << std::endl;
        if (std::isnan(v2_sub1_val) || std::isinf(v2_sub1_val)) {
            std::cout << "Warning: v2_sub1_val is NaN or Inf, skipping bin " << i << std::endl;
            ep_res = 1.0; // set a default value to avoid division by zero
        }
        v2_sub1_corr.push_back(v2_sub1_val / ep_res);
        v2_sub2_corr.push_back(v2_sub2_val / ep_res);
        std::cout << "v2_sub1_corr[" << i << "] = " << v2_sub1_corr.back() << ", v2_sub2_corr[" << i << "] = " << v2_sub2_corr.back() << std::endl;
        
    }

    TGraphErrors * v2_sub1_corr_graph = new TGraphErrors(v2_sub1_corr.size());
    TGraphErrors * v2_sub2_corr_graph = new TGraphErrors(v2_sub2_corr.size());
    for (size_t i = 0; i < v2_sub1_corr.size(); ++i) {
        float x = v2_sub1_cent->GetXaxis()->GetBinCenter(i + 1);
        v2_sub1_corr_graph->SetPoint(i, x, v2_sub1_corr[i]);
        v2_sub1_corr_graph->SetPointError(i, v2_sub1_cent->GetBinWidth(i + 1) / 2.0, 
                                          v2_sub1_cent->GetBinError(i + 1));
        v2_sub2_corr_graph->SetPoint(i, x, v2_sub2_corr[i]);
        v2_sub2_corr_graph->SetPointError(i, v2_sub2_cent->GetBinWidth(i + 1) / 2.0, 
                                          v2_sub2_cent->GetBinError(i + 1));
        if (std::isnan(v2_sub1_corr[i]) || std::isinf(v2_sub1_corr[i])) {
            std::cout << "Warning: v2_sub1_corr[" << i << "] is NaN or Inf, skipping point" << std::endl;
            v2_sub1_corr_graph->SetPoint(i, x, 0);
            v2_sub1_corr_graph->SetPointError(i, 0, 0);
        }
    }


    std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
    std::string DataType_Tag = "2024 Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";
    std::vector<std::string> tags = {sPHENIX_Tag,DataType_Tag, "Run 54945"};


    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);
    tex->SetTextSize(0.035);

    TLegend * leg;
    TLegend * leg2;

    int colors[] = {kGreen+2, kAzure-2};
    int markers[] = {kFullTriangleUp, kFullSquare};
    float markersize = 1.7;
    int markers_rand[] = {kOpenTriangleUp, kOpenSquare};

    double tx = 0.18;
    double ty = 0.25;

    std::vector<TGraphErrors*> graphs_basic = { gr_emcal_v2_final, gr_hcalin_v2_final };
    std::vector<TGraphErrors*> graphs_rand = { v2_sub1_corr_graph, v2_sub2_corr_graph };

    float xmin = -1, xmax = 60;
    float ymin = -0.1, ymax = 0.1;
    std::string xlabel = "Centrality [%]";
    std::string ylabel = "v_{2}";
    for ( int i = 0; i < graphs_basic.size(); ++i ) {
        graphs_basic[i]->SetLineColor(colors[i]);
        graphs_basic[i]->SetMarkerColor(colors[i]);
        graphs_basic[i]->SetLineWidth(2);
        graphs_basic[i]->SetMarkerStyle(markers[i]);
        graphs_basic[i]->SetMarkerSize(markersize);
        graphs_basic[i]->GetXaxis()->SetTitle(xlabel.c_str());
        graphs_basic[i]->GetYaxis()->SetTitle(ylabel.c_str());
       if(i==0){
            graphs_rand[i]->SetLineColor(colors[i]);
            graphs_rand[i]->SetMarkerColor(colors[i]);
            graphs_rand[i]->SetMarkerStyle(markers_rand[i]);
            graphs_rand[i]->SetMarkerSize(markersize);
            graphs_rand[i]->GetXaxis()->SetTitle(xlabel.c_str());
            graphs_rand[i]->GetYaxis()->SetTitle(ylabel.c_str());     
        }
    }

    tx = 0.3;
    ty = 0.88;
    c = new TCanvas("c", "c", 800, 800);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    leg = new TLegend(0.45,0.2,0.8,0.5);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(1);
    leg->SetColumnSeparation(0.001);
    leg->SetTextSize(0.03);
    
    
    leg2 = new TLegend(0.18,0.34,0.4,0.5);
    leg2->SetBorderSize(0);
    leg2->SetFillStyle(0);
    leg2->SetNColumns(1);
    
    gr_emcal_v2_final->SetLineColor(kAzure-2);
    gr_hcalin_v2_final->SetLineColor(kBlack);
    gr_emcal_v2_final->SetMarkerStyle(kOpenCircle);
    gr_hcalin_v2_final->SetMarkerStyle(kOpenSquare);
    gr_emcal_v2_final->SetMarkerColor(kAzure-2);
    gr_hcalin_v2_final->SetMarkerColor(kBlack);
    gr_hcalin_v2_final->SetLineWidth(2);
    gr_emcal_v2_final->SetLineWidth(2);
    gr_emcal_v2_final->SetMarkerSize(1.5);
    gr_hcalin_v2_final->SetMarkerSize(1.5);

    v2_sub1_corr_graph->SetLineColor(kRed);
    v2_sub1_corr_graph->SetMarkerStyle(20);
    v2_sub1_corr_graph->SetMarkerColor(kRed);
    v2_sub1_corr_graph->SetMarkerSize(1.5);
    v2_sub2_corr_graph->SetLineColor(kBlue);
    v2_sub2_corr_graph->SetMarkerStyle(21);
    v2_sub2_corr_graph->SetMarkerColor(kBlue);
    v2_sub2_corr_graph->SetMarkerSize(1.5);

    auto starfile = TFile::Open("/sphenix/user/tmengel/AuAu-Dijets/vnstar.root");
    TDirectory * dir = starfile->GetDirectory("Figure 5a (Event Plane)");
    auto star_v2 = (TGraphErrors*)dir->Get("Graph1D_y1");
    TGraphErrors * star_v2_final = new TGraphErrors(star_v2->GetN());
    auto star_ey1 = (TH2D*)dir->Get("Hist1D_y1_e1");
    // divid by 100 
    for (int i = 0; i < star_v2->GetN(); ++i) {
        double x, y, ex, ey;
        star_v2->GetPoint(i, x, y);
        ex = star_v2->GetErrorX(i);
        // ey = star_v2->GetErrorY(i);
        star_v2->SetPoint(i, x, y / 100.0);
        ey = star_ey1->GetBinContent(star_ey1->GetXaxis()->FindBin(x));
        std::cout << "STAR v2 point " << i << ": x = " << x << ", y = " << y / 100.0 << ", ex = " << ex << ", ey = " << ey/100 << std::endl;
        star_v2_final->SetPoint(i, x, y / 100.0);
        star_v2_final->SetPointError(i, ex, ey / 100.0);
        // set xerr and yer to 0
        star_v2->SetPointError(i, ex, ey/100);
        std::cout << "STAR v2 point " << i << ": x = " << x << ", y = " << star_v2->GetY()[i] << ", ex = " << star_v2->GetErrorX(i) << ", ey = " << star_v2->GetErrorY(i) << std::endl;
    }

    star_v2_final->SetLineColor(kBlack);
    star_v2_final->SetMarkerStyle(20);
    star_v2_final->SetMarkerColor(kBlack);
    star_v2_final->SetMarkerSize(1.5);
    star_v2_final->SetLineWidth(2);
    gr_emcal_v2_final->GetXaxis()->SetLimits(0,80);
    gr_emcal_v2_final->GetYaxis()->SetRangeUser(-0.01, 0.1);
    gr_emcal_v2_final->Draw("APE");
    gr_hcalin_v2_final->Draw("PE SAME");
    leg->AddEntry(gr_emcal_v2_final, "EMCal v_{2}", "p");
    leg->AddEntry(gr_hcalin_v2_final, "IHCal v_{2}", "p");
    v2_sub1_corr_graph->Draw("PE SAME");
    v2_sub2_corr_graph->Draw("PE SAME");
    star_v2_final->Draw("lpe SAME");
    leg->AddEntry(v2_sub1_corr_graph, "v_{2}^{sub1} / Res{EP}", "p");
    leg->AddEntry(v2_sub2_corr_graph, "v_{2}^{sub2} / Res{EP}", "p");
    leg->AddEntry(star_v2_final, "STAR v_{2} PRC 77:054901 2008. ", "lpe");
    leg->Draw("same");
    leg2->Draw("same");

    tex->DrawLatex(tx-0.1, ty, sPHENIX_Tag.c_str());
    tex->DrawLatex(tx-0.1, ty-0.06, DataType_Tag.c_str());
    tex->SetTextSize(0.03);
    // tex->DrawLatex(tx-0.1, ty-0.16, "#it{Open Points: Jet Background Calculation}");
    // tex->DrawLatex(tx-0.1, ty-0.12, "#it{Closed Points: Calorimeter Calculation}");
  

    c->SaveAs(output_file.c_str());
    auto fout = TFile::Open("v2_comp.root", "RECREATE");
    v2_sub1_cent->Write();
    v2_sub2_cent->Write();
    gr_emcal_v2_final->Write();
    gr_hcalin_v2_final->Write();
    hres->Write();
    fout->Close();





    // Further processing and analysis code goes here...

    f->Close();
    delete f;

    return 0;
}