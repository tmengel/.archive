#include <sPhenixStyle.C>
#include <flowAfterburner/flowAfterburner.h>
#include <iostream>
#include <string>
#include <cstdio>


// float v1, v2, v3, v4, v5, v6;

float calc_v2(double b, double eta, double pt)
{
    float a1;
    float a2;
    float a3;
    float a4;
    a1 = 0.4397 * exp(-(b - 4.526) * (b - 4.526) / 72.0) + 0.636;
    a2 = 1.916 / (b + 2) + 0.1;
    a3 = 4.79 * 0.0001 * (b - 0.621) * (b - 10.172) * (b - 23) + 1.2;  // this is >0 for b>0
    a4 = 0.135 * exp(-0.5 * (b - 10.855) * (b - 10.855) / 4.607 / 4.607) + 0.0120;

    float temp1 = pow(pt, a1) / (1 + exp((pt - 3.0) / a3));
    float temp2 = pow(pt + 0.1, -a2) / (1 + exp(-(pt - 4.5) / a3));
    float temp3 = 0.01 / (1 + exp(-(pt - 4.5) / a3));

    float v2t = (a4 * (temp1 + temp2) + temp3) * exp(-0.5 * eta * eta / 3.43 / 3.43);

    return v2t;
}

  // New parameterization for vn
void jjia_minbias_new(double b,  double pt , float & v2, float & v3)
{
    double eta_min = -1.1;
    double eta_max = 1.1;
    double deta = 0.1;
    float v3_avg = 0.0;
    float v2_avg = 0.0;

    for (double eta = eta_min; eta <= eta_max; eta += deta)
    {
        float v2_tmp = calc_v2(b, eta, pt);
        float fb = 0.97 + (1.06 * exp(-0.5 * b * b / 3.2 / 3.2));
        float v3_tmp = pow(fb * sqrt(v2_tmp), 3);

        v2_avg += v2_tmp;
        v3_avg += v3_tmp;
    }
    v2_avg /= (eta_max - eta_min) / deta + 1;
    v3_avg /= (eta_max - eta_min) / deta + 1;
    
    v2 = v2_avg;
    v3 = v3_avg;
    return;
}

const int COLORS[] = { kRed , kBlue,kBlack, kCyan, kViolet, kCyan, kOrange+2, kMagenta+2, kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.5;
const float LINE_WIDTH = 2.0;

std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
std::string DataType_Tag = "HIJING+Pythia Jet20";


R__LOAD_LIBRARY( libflowafterburner.so )

void FlowPlot()
{

    auto fin = TFile::Open("/sphenix/user/tmengel/AuAu-Dijets/condor/flow_valid/res/jet20_flow_flow.root", "READ");
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();

    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);
    tex->SetTextSize(0.035);

    TLegend * leg;

    auto prof_v2pt_imp0 = (TProfile *)fin->Get("prof_v3pt_imp0");
    auto prof_v2pt_imp1 = (TProfile *)fin->Get("prof_v3pt_imp2");
    auto prof_v2pt_imp2 = (TProfile *)fin->Get("prof_v3pt_imp4");

    TProfile * prof_v2truth_imp0 = new TProfile("prof_v2truth_imp0", "v2 vs pT; pT [GeV]; v2", 100, 0.0, 10.0);
    TProfile * prof_v2truth_imp1 = new TProfile("prof_v2truth_imp1", "v2 vs pT; pT [GeV]; v2", 100, 0.0, 10.0);
    TProfile * prof_v2truth_imp2 = new TProfile("prof_v2truth_imp2", "v2 vs pT; pT [GeV]; v2", 100, 0.0, 10.0);
    std::vector<float> bs = {1.0, 6.0, 10.0};
    for (int i = 0; i < prof_v2truth_imp0->GetNbinsX(); ++i)
    {
        float pt = prof_v2truth_imp0->GetBinCenter(i + 1);
        float v2a,v3a;
        jjia_minbias_new(bs[0], pt, v2a, v3a);
        prof_v2truth_imp0->Fill(pt, v3a);
        jjia_minbias_new(bs[1], pt, v2a, v3a);
        prof_v2truth_imp1->Fill(pt, v3a);
        jjia_minbias_new(bs[2], pt, v2a, v3a);
        prof_v2truth_imp2->Fill(pt, v3a);
    }

    prof_v2truth_imp0->SetLineWidth(LINE_WIDTH);
    prof_v2truth_imp1->SetLineWidth(LINE_WIDTH);
    prof_v2truth_imp2->SetLineWidth(LINE_WIDTH);
    
    prof_v2truth_imp0->SetLineStyle(2);
    prof_v2truth_imp1->SetLineStyle(2);
    prof_v2truth_imp2->SetLineStyle(2);

    prof_v2truth_imp0->SetLineColor(COLORS[0]);
    prof_v2truth_imp1->SetLineColor(COLORS[1]);
    prof_v2truth_imp2->SetLineColor(COLORS[2]);

    double tx = 0.18;
    double ty = 0.88;


    
    c = new TCanvas("c", "c", 1200, 800);
    c->Divide(2, 1);
    c->cd(1);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    leg = new TLegend(0.37,0.75,0.93,0.9);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.035);
    leg->SetNColumns(2);
    prof_v2pt_imp0->SetLineColor(COLORS[0]);
    prof_v2pt_imp0->SetMarkerColor(COLORS[0]);
    prof_v2pt_imp0->SetMarkerStyle(kFullCircle);
    prof_v2pt_imp0->SetMarkerSize(MARKER_SIZE);
    prof_v2pt_imp1->SetLineColor(COLORS[1]);
    prof_v2pt_imp1->SetMarkerColor(COLORS[1]);
    prof_v2pt_imp1->SetMarkerStyle(kFullCircle);
    prof_v2pt_imp1->SetMarkerSize(MARKER_SIZE);
    prof_v2pt_imp2->SetLineColor(COLORS[2]);
    prof_v2pt_imp2->SetMarkerColor(COLORS[2]);
    prof_v2pt_imp2->SetMarkerStyle(kFullCircle);
    prof_v2pt_imp2->SetMarkerSize(MARKER_SIZE);

    prof_v2pt_imp0->GetXaxis()->SetTitle("p_{T} [GeV]");
    prof_v2pt_imp0->GetYaxis()->SetTitle("v_{3,2}");

    c->cd();
    prof_v2pt_imp0->Draw("PL");
    prof_v2pt_imp0->GetYaxis()->SetRangeUser(-0.01, 0.45);
    prof_v2pt_imp0->GetXaxis()->SetRangeUser(0.0, 10.0);
    prof_v2pt_imp0->GetYaxis()->SetTitleOffset(1.5);
    prof_v2pt_imp1->Draw("PL SAME");
    prof_v2pt_imp2->Draw("PL SAME");
    prof_v2truth_imp0->Draw("L SAME");  
    prof_v2truth_imp1->Draw("L SAME");
    prof_v2truth_imp2->Draw("L SAME");
    leg->AddEntry(prof_v2pt_imp0, "HIJING b = [0.5, 1.5]", "ple");
    leg->AddEntry(prof_v2truth_imp0, "Afterburner b = 1.0", "l");
    leg->AddEntry(prof_v2pt_imp1, "HIJING b = [5.5, 6.5]", "ple");
    leg->AddEntry(prof_v2truth_imp1, "Afterburner b = 6.0", "l");
    leg->AddEntry(prof_v2pt_imp2, "HIJING b = [9.5, 10.5]", "ple");
    leg->AddEntry(prof_v2truth_imp2, "Afterburner b = 10.0", "l");
    tex->DrawLatex(tx, ty, sPHENIX_Tag.c_str());
    tex->DrawLatex(tx, ty - 0.05, DataType_Tag.c_str());

    leg->Draw("same");

    c->SaveAs("v3.png");


    return;







}
