#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

const int COLORS[] = {kBlack, kRed , kAzure-2, kCyan, kViolet, kCyan, kOrange+2, kMagenta+2, kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.2;
const float LINE_WIDTH = 2.0;

std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
std::string DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";

void psicomp(){

    std::vector<int> test_runs = {54849, 54867, 54899};
    std::vector<int> gold_runs = {54806, 54866, 54897};
    unsigned int n_runs = test_runs.size();

    TCanvas * c;
    TLegend * leg;
    TLegend * leg2;
    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);
    tex->SetTextSize(0.035);
    for (unsigned int i = 0; i < n_runs; ++i) {
        auto fin_test_baseline = TFile::Open(Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/%d_w_%d.root", test_runs[i], test_runs[i]), "READ");
        auto fin_gold_calib = TFile::Open(Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/%d_w_%d.root", test_runs[i], gold_runs[i]), "READ");
        if (!fin_test_baseline || !fin_gold_calib) {
            std::cerr << "Error opening files for run " << test_runs[i] << std::endl;
            continue;
        }

        auto h1_psi2_baseline = (TH1F*)fin_test_baseline->Get("h1_psi2");
        auto r2_baseline = (TProfile*)fin_test_baseline->Get("p_psi2_cent");
        auto h1_psi2_gold = (TH1F*)fin_gold_calib->Get("h1_psi2");
        auto r2_gold = (TProfile*)fin_gold_calib->Get("p_psi2_cent");
        
       if (!h1_psi2_baseline || !f1_baseline || !r2_baseline || !h1_psi2_gold ) {
            std::cerr << "Error retrieving histograms or functions for run " << test_runs[i] << std::endl;
            continue;
        }
        
        TCanvas *c = new TCanvas(Form("c_%d", test_runs[i]), Form("Psi2 Comparison for Run %d", test_runs[i]), 1200, 800);
        gStyle->SetOptStat(0);
        gStyle->SetOptFit(0);
        gStyle->SetOptTitle(0);
        c->Divide(2, 1);
        std::vector<std::string> tags = {sPHENIX_Tag,DataType_Tag};

        leg = new TLegend(0.55,0.48,0.8,0.28);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetNColumns(1);
        leg->SetTextSize(0.035);

        c->cd(1);
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.05);
        gPad->SetBottomMargin(0.15);
        gPad->SetTopMargin(0.05);

        h1_psi2_baseline->SetLineColor(COLORS[0]);
        h1_psi2_baseline->SetLineWidth(LINE_WIDTH);
        h1_psi2_baseline->SetMarkerStyle(MARKERS[0]);
        h1_psi2_baseline->SetMarkerSize(MARKER_SIZE);
        h1_psi2_baseline->SetMarkerColor(COLORS[0]);
        h1_psi2_baseline->GetXaxis()->SetTitle("#Psi_{2}");
        h1_psi2_baseline->GetYaxis()->SetTitle("Probability");
        h1_psi2_baseline->Draw("E");
        
        auto f1_baseline = new TF1("f1_baseline", "pol0", -TMath::Pi()/2, TMath::Pi()/2);
        f1_baseline->SetLineColor(COLORS[0]);
        f1_baseline->SetLineWidth(LINE_WIDTH);
        f1_baseline->SetLineStyle(2);
        h1_psi2_baseline->Fit(f1_baseline, "NR", "", -TMath::Pi()/2, TMath::Pi()/2);
        f1_baseline->Draw("SAME");
        float chisqoverNDF_baseline = f1_baseline->GetChisquare() / f1_baseline->GetNDF();

        h1_psi2_gold->SetLineColor(COLORS[1]);
        h1_psi2_gold->SetLineWidth(LINE_WIDTH);
        h1_psi2_gold->SetMarkerStyle(MARKERS[1]);
        h1_psi2_gold->SetMarkerSize(MARKER_SIZE);
        h1_psi2_gold->SetMarkerColor(COLORS[1]);
        h1_psi2_gold->Draw("E same");

        auto f1_gold = new TF1("f1_gold", "pol0", -TMath::Pi()/2, TMath::Pi()/2);
        f1_gold->SetLineColor(COLORS[1]);
        f1_gold->SetLineWidth(LINE_WIDTH);
        f1_gold->SetLineStyle(2);
        h1_psi2_gold->Fit(f1_gold, "NR", "", -TMath::Pi()/2, TMath::Pi()/2);
        f1_gold->Draw("SAME");
        float chisqoverNDF_gold = f1_gold->GetChisquare() / f1_gold->GetNDF();

        leg->AddEntry(h1_psi2_baseline, Form("Run %d calib w/ %d", test_runs[i], test_runs[i]), "PLE");
        leg->AddEntry(f1_baseline, Form("#chi^{2}/NDF = %.2e", chisqoverNDF_baseline), "L");
        leg->AddEntry(h1_psi2_gold, Form("Run %d calib w/ %d", gold_runs[i], gold_runs[i]), "PLE");
        leg->AddEntry(f1_gold, Form("#chi^{2}/NDF = %.2e", chisqoverNDF_gold), "L");
        leg->Draw("SAME");
        
        float tx = 0.18;
        float ty = 0.48;    
        for (const auto &tag : tags) {
            tex->DrawLatex(tx, ty, tag.c_str());
            ty -= 0.06;
        }

        c->cd(2);
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.05);
        gPad->SetBottomMargin(0.15);
        gPad->SetTopMargin(0.05);
        
        r2_baseline->SetLineColor(COLORS[0]);
        r2_baseline->SetMarkerStyle(MARKERS[0]);
        r2_baseline->SetMarkerSize(MARKER_SIZE);
        r2_baseline->SetMarkerColor(COLORS[0]);
        r2_baseline->GetYaxis()->SetRangeUser(0, 1.0);
        r2_baseline->GetYaxis()->SetTitle("R_{2}");
        r2_baseline->GetXaxis()->SetTitle("Centrality [%]");
        r2_baseline->Draw("AP");
        
        r2_gold->SetLineColor(COLORS[1]);
        r2_gold->SetMarkerStyle(MARKERS[1]);
        r2_gold->SetMarkerSize(MARKER_SIZE);
        r2_gold->SetMarkerColor(COLORS[1]);
        r2_gold->Draw("SAME");

        
        leg2 = new TLegend(0.55,0.48,0.8,0.28);
        leg2->SetBorderSize(0);
        leg2->SetFillStyle(0);
        leg2->SetNColumns(1);
        leg2->SetTextSize(0.035);
        leg2->AddEntry(r2_baseline, Form("Run %d calib w/ %d", test_runs[i], test_runs[i]), "PLE");
        leg2->AddEntry(r2_gold, Form("Run %d calib w/ %d", gold_runs[i], gold_runs[i]), "PLE");
        leg2->Draw("SAME");
        
        c->Update();
        c->SaveAs(Form("Psi2_Comparison_Run_%d.png", test_runs[i]));
        delete c;
        delete leg;
        delete leg2;

        fin_test_baseline->Close();
        fin_gold_calib->Close();
    }

    delete tex;
    std::cout << "Psi2 comparison completed for all runs." << std::endl;

    return;


}