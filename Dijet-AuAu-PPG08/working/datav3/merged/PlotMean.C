#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

const int COLORS[] = {kBlack, kRed , kAzure-2, kCyan, kViolet, kOrange+2, kMagenta+2, kAzure+2, kGreen+2, kBlue+2, kPink+2, kYellow+2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.5;
const float LINE_WIDTH = 2.0;

std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
std::string DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";

void PlotMean( 
    const std::string &input_file = "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav3/merged/2024_dpT_dphi_centralityraw.root"
) 
{
    int runnumber = 2024;
    auto fin = TFile::Open(input_file.c_str(), "READ");
        float BINS[] = {0, 5, 10, 20, 30, 40, 60, 80, 100};

    const int N_BINS = sizeof(BINS) / sizeof(float) - 1;
    TGraphErrors * g_dpT_dphi[N_BINS];
    TGraphErrors * g_dpT_dphi_mean[N_BINS];
    for (int i = 0; i < N_BINS; ++i) {
        g_dpT_dphi[i] = (TGraphErrors*)fin->Get(Form("g_dpT_dphi_cent_%d", i));
        g_dpT_dphi_mean[i] = (TGraphErrors*)fin->Get(Form("g_dpT_dphi_mean_cent_%d", i));
        if (!g_dpT_dphi[i] || !g_dpT_dphi_mean[i]) {
            std::cerr << "Error: Could not find graph for centrality bin " << i << std::endl;
            exit(-1);   
        }
    }

    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();

    // n events in scientific notation
    std::string events_tag = "288 Million MB events";
    std::vector<std::string> tags = {sPHENIX_Tag,DataType_Tag, Form("Run %d", runnumber), events_tag};

 

    
    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);
    tex->SetTextSize(0.035);

    // TLegend * leg;
    c = new TCanvas("c","c", 1200, 800);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    TLegend * leg = new TLegend(0.55,0.75,0.8,0.93);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(3);
    leg->SetTextSize(0.03);
    for (int i = 0; i < N_BINS; ++i) {
        g_dpT_dphi[i]->SetLineColor(COLORS[i % 9]);
        g_dpT_dphi[i]->SetMarkerStyle(MARKERS[i % 9]);
        g_dpT_dphi[i]->SetMarkerColor(COLORS[i % 9]);

        g_dpT_dphi[i]->SetMarkerSize(MARKER_SIZE);
        g_dpT_dphi[i]->SetLineWidth(LINE_WIDTH);
        g_dpT_dphi[i]->GetXaxis()->SetTitle("#phi - #Psi_{2}");
        g_dpT_dphi[i]->GetYaxis()->SetTitle("#sigma(#delta E_{T}) [GeV]");
        g_dpT_dphi[i]->GetXaxis()->SetRangeUser(0, TMath::Pi()/2);
        g_dpT_dphi_mean[i]->SetLineColor(COLORS[i]);
        g_dpT_dphi_mean[i]->SetMarkerStyle(MARKERS[i]);
        g_dpT_dphi_mean[i]->SetMarkerColor(COLORS[i]);
        g_dpT_dphi_mean[i]->SetMarkerSize(MARKER_SIZE);
        g_dpT_dphi_mean[i]->SetLineWidth(LINE_WIDTH);
        g_dpT_dphi_mean[i]->GetXaxis()->SetTitle("#phi - #Psi_{2}");
        g_dpT_dphi_mean[i]->GetYaxis()->SetTitle("#mu(#delta E_{T}) [GeV]");
        g_dpT_dphi_mean[i]->GetXaxis()->SetRangeUser(0, TMath::Pi()/2);
        g_dpT_dphi[i]->GetYaxis()->SetRangeUser(0, 5.0);
        g_dpT_dphi_mean[i]->GetYaxis()->SetRangeUser(0, 1.5);
        if (i == 0) {
            g_dpT_dphi[i]->Draw("AP");
        } else {
            g_dpT_dphi[i]->Draw("P SAME");
        }
        leg->AddEntry(g_dpT_dphi[i], Form("%d-%d%%", int(BINS[i]), int(BINS[i + 1])), "pe");
    }
    leg->Draw("SAME");
    float tx = 0.18;
    float ty = 0.88;
    for (const auto &tag : tags) {
        tex->DrawLatex(tx, ty, tag.c_str());
        ty -= 0.06;
    }
    c->SaveAs(Form("%d_dpT_dphi_centrality.png", runnumber));
    delete c;

    c = new TCanvas("c_mean","c_mean", 1200, 800);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05); 
    // gPad->SetLogy();
    double area = TMath::Pi()* 0.3 * 0.3; // area of a circle with radius 0.3  
    for (int i = 0; i < N_BINS; ++i) {
        for (int j = 0; j < g_dpT_dphi_mean[i]->GetN(); ++j) {
            double x, y, ex, ey;
            g_dpT_dphi_mean[i]->GetPoint(j, x, y);
            ex = g_dpT_dphi_mean[i]->GetErrorX(j);
            ey = g_dpT_dphi_mean[i]->GetErrorY(j);
            g_dpT_dphi_mean[i]->SetPoint(j, x, y / area);
            g_dpT_dphi_mean[i]->SetPointError(j, ex, ey / area);
        }
        g_dpT_dphi_mean[i]->GetYaxis()->SetTitle("#bar{#delta E_{T}}/A [GeV]");
        g_dpT_dphi_mean[i]->SetLineColor(COLORS[i % 9]);
        g_dpT_dphi_mean[i]->SetMarkerStyle(MARKERS[i % 9]);
        g_dpT_dphi_mean[i]->SetMarkerColor(COLORS[i % 9]);
        g_dpT_dphi_mean[i]->SetMarkerSize(MARKER_SIZE);
        g_dpT_dphi_mean[i]->SetLineWidth(LINE_WIDTH);
        g_dpT_dphi_mean[i]->GetXaxis()->SetTitle("#phi - #Psi_{2}");
        g_dpT_dphi_mean[i]->GetYaxis()->SetRangeUser(-0.5, 2.0);
        if (i == 0) {
            g_dpT_dphi_mean[i]->Draw("AP");
        } else {
            g_dpT_dphi_mean[i]->Draw("P SAME");
        }
    }
    leg->Draw("SAME");
    tx = 0.18;
    ty = 0.88;
    for (const auto &tag : tags) {
        tex->DrawLatex(tx, ty, tag.c_str());
        ty -= 0.06;
    }

    tx = 0.18;
    ty = 0.2;
    tex->SetTextSize(0.04);
    tex->DrawLatex(tx, ty, "Previous Flow Modulated UE subtraction");
    tex->SetTextSize(0.035);
    // tex->DrawLatex(tx, ty - 0.06, "With Flow Modulated UE subtraction");
    c->SaveAs(Form("%d_dpT_dphi_mean_centrality.png", runnumber));

    // tex-
    delete c;

    
    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------
}
