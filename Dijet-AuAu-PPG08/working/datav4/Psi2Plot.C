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

void Psi2Plot( 
    int runnumber = 54495
) 
{
    std::string input_file = Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/merged/%d.root", runnumber);
    auto fin = TFile::Open(input_file.c_str(), "READ");
    auto t = (TTree*)fin->Get("T");
    float psi2_sub1, psi2_sub2;
    int centrality, global_event_id;
    float zvrtx;
    float v2_sub1, v2_sub2;
    bool flowfail_sub1, flowfail_sub2;
    t->SetBranchAddress("event_id", &global_event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("v2_sub1", &v2_sub1);
    t->SetBranchAddress("psi2_sub1", &psi2_sub1);
    t->SetBranchAddress("v2_sub2", &v2_sub2);
    t->SetBranchAddress("psi2_sub2", &psi2_sub2);
    t->SetBranchAddress("flowfail_sub1", &flowfail_sub1);
    t->SetBranchAddress("flowfail_sub2", &flowfail_sub2);
    int nentries = t->GetEntries();

    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();

    // n events in scientific notation
    std::string events_tag = Form("%0.2e MB events", 1.0 * nentries);
    std::vector<std::string> tags = {sPHENIX_Tag,DataType_Tag, Form("Run %d", runnumber), events_tag};

    auto h1_psi2 = new TH1F("h1_psi2", "Psi2 Distribution", 100, -TMath::Pi()/2, TMath::Pi()/2);
    h1_psi2->GetXaxis()->SetTitle("#Psi_{2}");
    h1_psi2->GetYaxis()->SetTitle("Probability");


    for (int i = 0; i < nentries; ++i) {
        t->GetEntry(i);
        if (flowfail_sub1 || flowfail_sub2) continue; // Skip events with flow fail
        h1_psi2->Fill(psi2_sub2);
    } // End of event loop

    h1_psi2->Scale(1.0 / h1_psi2->GetEntries(), "width");

    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);
    tex->SetTextSize(0.035);

    c = new TCanvas("c","c", 1200, 800);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    h1_psi2->SetLineColor(kBlack);
    h1_psi2->SetLineWidth(LINE_WIDTH);
    h1_psi2->SetMarkerStyle(MARKERS[0]);
    h1_psi2->SetMarkerSize(MARKER_SIZE);
    h1_psi2->SetMarkerColor(COLORS[0]);
    h1_psi2->GetYaxis()->SetRangeUser(0, 0.5);
    h1_psi2->Draw("E");
    c->Update();
    float tx = 0.18;
    float ty = 0.48;
    for (const auto &tag : tags) {
        tex->DrawLatex(tx, ty, tag.c_str());
        ty -= 0.06;
    }
    c->SaveAs(Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/psi2/%d.png", runnumber));
    delete c;
    auto fout = TFile::Open(Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/psi2/%d.root", runnumber), "RECREATE");
    h1_psi2->Write();

    
    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------
}
