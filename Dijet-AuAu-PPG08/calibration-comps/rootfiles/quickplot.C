#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>


const int COLORS[] = {kBlack, kMagenta+2 , kAzure-2, kRed,  kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.5;
const float LINE_WIDTH = 3.5;

std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
std::string DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";

const float CENTBINS[] = {0, 10, 30, 50, 90};
const int N_CENTBINS = sizeof(CENTBINS) / sizeof(CENTBINS[0]) - 1;

int quickplot2d()
{

        SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);
    auto fin_new_new = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/data_newcdbtag_newcalib/dPhiOutput.root", "READ");
    auto fin_new_old = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/data_new_new_pt1pt1/dPhiOutput.root", "READ");
    auto fin_old_old = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/data_old_old_pt1pt1/dPhiOutput.root", "READ");


    if (!fin_new_new || !fin_new_new->IsOpen() ||
        !fin_new_old || !fin_new_old->IsOpen() ||
        !fin_old_old || !fin_old_old->IsOpen()) 
    {
        std::cerr << "Error: Could not open one or more input files." << std::endl;
        return -1;
    }


    auto h2_pt1pt2_cent0_new_new = (TH2F*)fin_new_new->Get("h2_pt1pt2_cent_0");
    h2_pt1pt2_cent0_new_new->SetName("h2_pt1pt2_cent0_new_new");
    // auto h2_pt1pt2_cent0_new_old = (TH2F*)fin_new_old->Get("h2_pt1pt2_cent_0");
    // h2_pt1pt2_cent0_new_old->SetName("h2_pt1pt2_cent0_new_old");
    auto h2_pt1pt2_cent0_old_old = (TH2F*)fin_old_old->Get("h2_pt1pt2_cent_0");
    h2_pt1pt2_cent0_old_old->SetName("h2_pt1pt2_cent0_old_old");
    if (!h2_pt1pt2_cent0_new_new || !h2_pt1pt2_cent0_old_old)
    {
        std::cerr << "Error: Could not find one or more histograms in the input files." << std::endl;
        return -1;
    }

    auto h2_pt1pt2_cent0_new_old = (TH2F*)h2_pt1pt2_cent0_new_new->Clone("h2_pt1pt2_cent0_new_old");
    //subtract off new
    h2_pt1pt2_cent0_new_old->Add(h2_pt1pt2_cent0_old_old, -1.0);

    TCanvas * c = new TCanvas("c_pt1pt2_cent0", "c_pt1pt2_cent0", 800*3, 800);
    TLatex * tex = new TLatex();
    tex->SetTextSize(0.027);
    tex->SetNDC();
    gPad->SetLeftMargin(0.1);
    gPad->SetBottomMargin(0.1);
    gPad->SetRightMargin(0.1);
    gPad->SetTopMargin(0.1);
    gPad->SetTicks(1);
    gPad->SetLogz();
    c->Divide(3,1);

    const UInt_t Number = 5;
    // Double_t Red[Number]    = { 1.00, 0.00, 1.00, 1.00, 0.00};
    // Double_t Green[Number]  = { 0.00, 1.00, 1.00, 0.00, 0.00};
    // Double_t Blue[Number]   = { 0.00, 0.00, 1.00, 1.00, 1.00};
    // Double_t Length[Number] = { 0.00, 0.25, 0.50, 0.75, 1.00 };
    // Int_t nb=50;
    Double_t Red[Number]    = { 0.00, 0.00, 1.00, 1.00, 0.50};
    Double_t Green[Number]  = { 0.00, 1.00, 1.00, 0.00, 0.00};
    Double_t Blue[Number]   = { 0.50, 1.00, 1.00, 0.00, 0.00};
    Double_t Length[Number] = { 0.00, 0.25, 0.50, 0.75, 1.00 };
    Int_t nb=400;

   TColor::CreateGradientColorTable(Number,Length,Red,Green,Blue,nb);

    std::vector<std::string> titles = {"Old calib", "New calib", "Number difference"};
    std::vector<TH2F*> hists = {h2_pt1pt2_cent0_old_old, h2_pt1pt2_cent0_new_new, h2_pt1pt2_cent0_new_old};
    for (size_t i = 0; i < hists.size(); ++i)
    {
        c->cd(i+1);
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.2);
        gPad->SetRightMargin(0.2);
        gPad->SetTopMargin(0.15);
        gPad->SetTicks(1);
        // gPad->SetPalette(kBird);
        // gPad->SetLogz();
        // if (i == 1) gPad->SetLogz();
        // if (i == 2) gPad->SetLogz(2);


 
//    hcol2->SetContour(nb);
//    hcol2->SetMaximum(6000);
//    hcol2->SetMinimum(-6000);
//    hcol2->Draw("colz");


        auto h2 = hists[i];
        h2->SetContour(nb);
        h2->SetMaximum(200);
        h2->SetMinimum(-200);
        if (!h2) continue;
        h2->GetXaxis()->SetTitle("p_{T1} [GeV]");
        h2->GetYaxis()->SetTitle("p_{T2}^{lead} [GeV]");
        h2->GetXaxis()->SetTitleSize(0.04);
        h2->GetYaxis()->SetTitleSize(0.04);
        h2->GetXaxis()->SetLabelSize(0.04);
        h2->GetYaxis()->SetLabelSize(0.04);
        h2->GetZaxis()->SetTitle("Counts");
        h2->GetZaxis()->SetTitleSize(0.04);
        h2->GetZaxis()->SetLabelSize(0.04);
        h2->GetZaxis()->SetTitleOffset(1.5);
        h2->SetTitle(titles[i].c_str());
        // h2->SetColorPalette(kBird);
        h2->Draw("COLZ TEXT45");
        tex->DrawLatex(0.2, 0.8, sPHENIX_Tag.c_str());
        tex->DrawLatex(0.5, 0.8, DataType_Tag.c_str());
        tex->DrawLatex(0.2, 0.76, titles[i].c_str());
        tex->DrawLatex(0.5, 0.76, "0-10%");
    }
    c->cd(1);
    c->SaveAs("pt1pt2_cent0_compare.png");
    c->SaveAs("pt1pt2_cent0_compare.pdf");
    delete c;
    fin_new_new->Close();
    fin_new_old->Close();
    fin_old_old->Close();
    return 0;


}


int quitplotpt()
{


    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);
    auto fin_new_new = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/data_new_new/dPhiOutput.root", "READ");
    auto fin_new_old = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/data_old_new/dPhiOutput.root", "READ");
    auto fin_old_old = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/data_old_old/dPhiOutput.root", "READ");

    if (!fin_new_new || !fin_new_new->IsOpen() ||
        !fin_new_old || !fin_new_old->IsOpen() ||
        !fin_old_old || !fin_old_old->IsOpen()) 
    {
        std::cerr << "Error: Could not open one or more input files." << std::endl;
        return -1;
    }

    auto h2_pt1_cent_new_new = (TH2F*)fin_new_new->Get("h2_pt1_cent");
    h2_pt1_cent_new_new->SetName("h2_pt1_cent_new_new");
    auto h2_pt2_cent_new_new = (TH2F*)fin_new_new->Get("h2_pt2_cent");
    h2_pt2_cent_new_new->SetName("h2_pt2_cent_new_new");

    auto h2_pt1_cent_new_old = (TH2F*)fin_new_old->Get("h2_pt1_cent");
    h2_pt1_cent_new_old->SetName("h2_pt1_cent_new_old");
    auto h2_pt2_cent_new_old = (TH2F*)fin_new_old->Get("h2_pt2_cent");
    h2_pt2_cent_new_old->SetName("h2_pt2_cent_new_old");

    auto h2_pt1_cent_old_old = (TH2F*)fin_old_old->Get("h2_pt1_cent");
    h2_pt1_cent_old_old->SetName("h2_pt1_cent_old_old");
    auto h2_pt2_cent_old_old = (TH2F*)fin_old_old->Get("h2_pt2_cent");
    h2_pt2_cent_old_old->SetName("h2_pt2_cent_old_old"); 
    
    if (!h2_pt1_cent_new_new || !h2_pt1_cent_new_old || !h2_pt1_cent_old_old)
    {
        std::cerr << "Error: Could not find one or more histograms in the input files." << std::endl;
        return -1;
    }
    if (!h2_pt2_cent_new_new || !h2_pt2_cent_new_old || !h2_pt2_cent_old_old)
    {
        std::cerr << "Error: Could not find one or more histograms in the input files." << std::endl;
        return -1;
    }



 

    const double nom_textsize = 0.04;
       TCanvas * c;
    TLegend * leg;
    TLatex * tex = new TLatex();
    tex->SetTextSize(nom_textsize);
    tex->SetNDC();
    for (int icent = 0; icent < N_CENTBINS; ++icent)
    {
     
        c = new TCanvas(Form("c_pt1_cent_%d", icent), Form("c_pt1_cent_%d", icent), 1400, 1400);
        gPad->SetLeftMargin(0.15);
        // gPad->SetBottomMargin(0.2);
        // gPad->SetRightMargin(0.05);
        // gPad->SetTopMargin(0.05);

        TPad * pad1 = new TPad("pad1", "pad1", 0.0, 0.4, 1.0, 1.0);
        pad1->SetBottomMargin(0.0);
        pad1->SetLeftMargin(0.15);
        pad1->SetRightMargin(0.05);
        pad1->SetTopMargin(0.05);
        pad1->Draw();

        TPad * pad2 = new TPad("pad2", "pad2", 0.0, 0.0, 1.0, 0.4);
        pad2->SetTopMargin(0.0);
        pad2->SetLeftMargin(0.15);
        pad2->SetRightMargin(0.05);
        pad2->SetBottomMargin(0.2);
        pad2->Draw();

        double scale = 1.0;
       
        leg = new TLegend(0.55, 0.7, 0.85, 0.93);
        leg->SetFillStyle(0);
        leg->SetFillColor(0);
        leg->SetBorderSize(0);
        leg->SetTextSize(nom_textsize*scale);


        h2_pt1_cent_new_new->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        h2_pt1_cent_new_old->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        h2_pt1_cent_old_old->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        h2_pt2_cent_new_new->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        h2_pt2_cent_new_old->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        h2_pt2_cent_old_old->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);

        auto h_pt1_new_new = (TH1F*)h2_pt1_cent_new_new->ProjectionX(Form("h_pt1_cent%d_new_new", icent), icent+1, icent+1);
        auto h_pt1_new_old = (TH1F*)h2_pt1_cent_new_old->ProjectionX(Form("h_pt1_cent%d_new_old", icent), icent+1, icent+1);
        auto h_pt1_old_old = (TH1F*)h2_pt1_cent_old_old->ProjectionX(Form("h_pt1_cent%d_old_old", icent), icent+1, icent+1);
        auto h_pt2_new_new = (TH1F*)h2_pt2_cent_new_new->ProjectionX(Form("h_pt2_cent%d_new_new", icent), icent+1, icent+1);
        auto h_pt2_new_old = (TH1F*)h2_pt2_cent_new_old->ProjectionX(Form("h_pt2_cent%d_new_old", icent), icent+1, icent+1);
        auto h_pt2_old_old = (TH1F*)h2_pt2_cent_old_old->ProjectionX(Form("h_pt2_cent%d_old_old", icent), icent+1, icent+1);
        if (!h_pt1_new_new || !h_pt1_new_old || !h_pt1_old_old ||
            !h_pt2_new_new || !h_pt2_new_old || !h_pt2_old_old)
        {
            std::cerr << "Error: Could not project one or more histograms for centrality bin " << icent << "." << std::endl;
            continue;
        }

        std::vector<std::pair<TH1F*, std::string>> hists = {
            {h_pt1_old_old, "old calib, p_{T1}"},
            {h_pt1_new_new, "new calib p_{T1}"},
            {h_pt1_new_old, "old calib x(0.9 ES), p_{T1}"},
            {h_pt2_old_old, "old calib, p_{T2}"},
            {h_pt2_new_new, "new calib, p_{T2}"},
            {h_pt2_new_old, "old calib x(0.9 ES), p_{T2}"},
            
        };
        int colors[] = {kRed+1, kAzure-2, kBlack , kRed+1, kAzure-2, kBlack};
        int markers[] = { kFullCircle, kFullCircle, kFullCircle, kOpenCircle, kOpenCircle, kOpenCircle};
        float markersize = 2.5;
        float linewidth = 2.0;
        float ymax = 0;

        
        for (size_t i = 0; i < hists.size(); ++i)
        {
            auto h = hists[i].first;
            h->SetLineColor(colors[i]);
            h->SetLineWidth(linewidth*scale);
            h->SetMarkerStyle(markers[i]);
            h->SetMarkerSize(markersize*scale);
            h->SetMarkerColor(colors[i]);
            h->GetXaxis()->SetRangeUser(5, 55);
            h->GetXaxis()->SetNdivisions(505);
            h->GetYaxis()->SetTitle("Counts");
            h->GetYaxis()->SetTitleSize(nom_textsize*scale);
            h->GetYaxis()->SetLabelSize(nom_textsize*scale);
            h->GetYaxis()->SetTitleOffset(1.2*scale);
            h->GetYaxis()->SetTitleSize(nom_textsize*scale);
            if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
        }

        pad1->cd();
        pad1->SetLogy();
        for (size_t i = 0; i < hists.size(); ++i) {
            auto h = hists[i].first;
            h->GetYaxis()->SetRangeUser(7e-1, ymax * 45.0);
            if (i == 0) {
                h->Draw("PE");
            } else {
                h->Draw("PE same");
            }
            leg->AddEntry(h, Form("%s, N = %d", hists[i].second.c_str(), (int)hists[i].first->GetEntries()), "lep");
        }

        float tx = 0.20;
        float ty = 0.9;
        tex->DrawLatex(tx, ty, sPHENIX_Tag.c_str());
        ty -= 0.05*scale;
        tex->DrawLatex(tx, ty, DataType_Tag.c_str());
        ty -= 0.05*scale;
        tex->DrawLatex(tx, ty, Form("%d-%d%%", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        leg->Draw("same");

        pad2->cd();
        scale = 1/0.6;

        std::vector<TH1F*> ratio_hists;
        auto h_pt1_ratio_newnew_oldold = (TH1F*)h_pt1_new_new->Clone(Form("h_pt1_ratio_cent%d_newnew_oldold", icent));
        h_pt1_ratio_newnew_oldold->Divide(h_pt1_old_old);
        ratio_hists.push_back(h_pt1_ratio_newnew_oldold);
        auto h_pt1_ratio_newold_oldold = (TH1F*)h_pt1_new_old->Clone(Form("h_pt1_ratio_cent%d_newold_oldold", icent));
        h_pt1_ratio_newold_oldold->Divide(h_pt1_old_old);
        ratio_hists.push_back(h_pt1_ratio_newold_oldold);
        auto h_pt2_ratio_newnew_oldold = (TH1F*)h_pt2_new_new->Clone(Form("h_pt2_ratio_cent%d_newnew_oldold", icent));
        h_pt2_ratio_newnew_oldold->Divide(h_pt2_old_old);
        ratio_hists.push_back(h_pt2_ratio_newnew_oldold);
        auto h_pt2_ratio_newold_oldold = (TH1F*)h_pt2_new_old->Clone(Form("h_pt2_ratio_cent%d_newold_oldold", icent));
        h_pt2_ratio_newold_oldold->Divide(h_pt2_old_old);
        ratio_hists.push_back(h_pt2_ratio_newold_oldold);
        int ratio_colors[] = {kAzure-2, kBlack, kAzure-2, kBlack};
        int ratio_markers[] = { kFullCircle, kFullCircle, kOpenCircle, kOpenCircle};
        std::vector<std::string> hist_labs = {
            "p_{T,1}, new calib / old calib",
            "p_{T,1}, new calib v007 / old calib",
            "p_{T,2}, new calib / old calib",
            "p_{T,2}, new calib v007 / old calib",
        };

        for (size_t i = 0; i < ratio_hists.size(); ++i)
        {
            auto h = ratio_hists[i];
            h->SetLineColor(ratio_colors[i]);
            h->SetLineWidth(linewidth);
            h->SetMarkerStyle(ratio_markers[i]);
            h->SetMarkerSize(markersize);
            h->SetMarkerColor(ratio_colors[i]);
            h->GetXaxis()->SetRangeUser(5, 55);
            h->GetXaxis()->SetNdivisions(505);
            h->GetXaxis()->SetTitle("p_{T} [GeV/c]");
            h->GetXaxis()->SetTitleSize(nom_textsize*scale);
            h->GetXaxis()->SetLabelSize(nom_textsize*scale);
            h->GetXaxis()->SetTitleOffset(1.1);
            h->GetYaxis()->SetTitle("Ratio");
            h->GetYaxis()->SetTitleSize(nom_textsize*scale);
            h->GetYaxis()->SetLabelSize(nom_textsize*scale);
            h->GetYaxis()->SetTitleOffset(1.0/scale);
            h->GetYaxis()->SetNdivisions(505);
        }

        for (size_t i = 0; i < ratio_hists.size(); ++i)
        {
            auto h = ratio_hists[i];
            h->GetYaxis()->SetRangeUser(-0.05, 1.05);
            if (i == 0) {
                h->Draw("PE");
            } else {
                h->Draw("PE same");
            }
        }
        c->Update();
        c->SaveAs(Form("quickplot_pt1_cent%d.png", icent));
    }

    fin_new_new->Close();
    fin_new_old->Close();
    fin_old_old->Close();
    return quickplot2d();
    





}

double Yeildv3(double *x, double *par)
{
    double y0 = par[0];
    double v2 = par[1];
    double v3 = par[2];
    return y0 * (1.0 + 2.0 * v2 * TMath::Cos(2.0 * x[0]) + 2.0 * v3 * TMath::Cos(3.0 * x[0]));

}



int quickplot()
{


    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);
    auto fin_new_new = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/INC_data_newcdbtag_newcalib/dPhiOutput.root", "READ");
    auto fin_new_old = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/INC_data_old_upscale/dPhiOutput.root", "READ");
    auto fin_old_old = new TFile("/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi/INC_data_old_noscale/dPhiOutput.root", "READ");

    if (!fin_new_new || !fin_new_new->IsOpen() ||
        !fin_new_old || !fin_new_old->IsOpen() ||
        !fin_old_old || !fin_old_old->IsOpen()) 
    {
        std::cerr << "Error: Could not open one or more input files." << std::endl;
        return -1;
    }

    float nom_textsize = 0.03;
    TCanvas * c;
    TLegend * leg;
    TLatex * tex = new TLatex();
    tex->SetTextSize(nom_textsize);
    tex->SetNDC();
    for (int icent = 0; icent < N_CENTBINS; ++icent)
    {
     
        c = new TCanvas(Form("c_pt1_cent_%d", icent), Form("c_pt1_cent_%d", icent), 1400, 1400);
        gPad->SetLeftMargin(0.15);
        gPad->SetBottomMargin(0.2);
        gPad->SetRightMargin(0.05);
        gPad->SetTopMargin(0.05);

       
       
        leg = new TLegend(0.5, 0.8, 0.65, 0.93);
        leg->SetFillStyle(0);
        leg->SetFillColor(0);
        leg->SetBorderSize(0);
        leg->SetTextSize(0.027);


        auto h1_dphi_new_new = (TH1F*)fin_new_new->Get(Form("h1_dphi_cent%d", icent));
        auto h1_dphi_new_old = (TH1F*)fin_new_old->Get(Form("h1_dphi_cent%d", icent));
        auto h1_dphi_old_old = (TH1F*)fin_old_old->Get(Form("h1_dphi_cent%d", icent));
        
        if (!h1_dphi_new_new || !h1_dphi_new_old || !h1_dphi_old_old)
        {
            std::cerr << "Error: Could not project one or more histograms for centrality bin " << icent << "." << std::endl;
            continue;
        }
        std::vector<std::pair<TH1F*, std::string>> hists = {
            {h1_dphi_old_old, "old calib,"},
            {h1_dphi_new_new, "new calib"},
            {h1_dphi_new_old, "old calib w/ en. scale x0.9"},
        };
        // std::vector<float> sig = {};
        // int colors[] = {kRed+1, kAzure-2, kBlack , kRed+1, kAzure-2, kBlack};
        // int markers[] = { kFullCircle, kFullCircle, kFullCircle, kOpenCircle, kOpenCircle, kOpenCircle};
        // float markersize = 2.5;
        // float linewidth = 2.0;
        // float ymax = 0;
        float scale = 1.0;
        
        // for (size_t i = 0; i < hists.size(); ++i)
        // {
        //     auto h = hists[i].first;
        //     h->SetLineColor(colors[i]);
        //     h->SetLineWidth(linewidth*scale);
        //     h->SetMarkerStyle(markers[i]);
        //     h->SetMarkerSize(markersize*scale);
        //     h->SetMarkerColor(colors[i]);
        //     h->GetXaxis()->SetRangeUser(5, 55);
        //     h->GetXaxis()->SetNdivisions(505);
        //     h->GetYaxis()->SetTitle("Counts");
        //     h->GetYaxis()->SetTitleSize(0.4*scale);
        //     h->GetYaxis()->SetLabelSize(nom_textsize*scale);
        //     h->GetYaxis()->SetTitleOffset(1.2*scale);
        //     h->GetYaxis()->SetTitleSize(nom_textsize*scale);
        //     if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
        // }


        // for (auto h : { h1_dphi_new_new_eta08, h1_dphi_new_old_eta08, h1_dphi_old_old_eta08})
        // {
        //     auto f1 = new TF1("f1", Yeildv3, 0, TMath::Pi(), 3);
        //     float y0 = h->Integral(h->GetXaxis()->FindBin(0.8), h->GetXaxis()->FindBin(1.4))/(1.4 - 0.8);
        //     f1->SetParameters(y0, 0.00, 0.00);
        //     h->Fit(f1, "0RlQ", "", 0, 2.5);

        //     f1->SetNpx(32);
        //     auto h1_dphi_bkdg = (TH1F*)f1_v3->GetHistogram();
        //     double dphi_bins[N_DPHIBINS + 1];
        //     for (int ibin = 0; ibin <= h1_dphi_old_old->GetNbinsX(); ++ibin)
        //     {
        //         dphi_bins[ibin] = h1_dphi_old_old->GetXaxis()->GetBinLowEdge(ibin+1);
        //     }
        //     dphi_bins[N_DPHIBINS] = h1_dphi_old_old->GetXaxis()->GetBinUpEdge(N_DPHIBINS);
        //     h1_dphi_bkdg->SetBins(N_DPHIBINS, dphi_bins);
        //     h1_dphi_bkdg->SetName("h1_dphi_bkdg");

        //     auto h1_dphi_subbed = (TH1F*)h->Clone("h1_dphi_subbed");
        //     h1_dphi_subbed->Add(h1_dphi_bkdg, -1.0);
        //     // hists.push_back({h1_dphi_bkdg, Form("
        //     float s = h1_dphi_subbed->Integral(h1_dphi_subbed->GetXaxis()->FindBin((7.0/8.0)*TMath::Pi()), h1_dphi_subbed->GetXaxis()->FindBin((8.0/8.0)*TMath::Pi()));
            
        // }




        
        int colors[] = {kRed+1, kAzure-2, kBlack , kRed+1, kAzure-2, kBlack};
        int markers[] = { kFullCircle, kFullCircle, kFullCircle, kOpenCircle, kOpenCircle, kOpenCircle};
        float markersize = 2.5;
        float linewidth = 2.0;
        float ymax = 0;

        
        for (size_t i = 0; i < hists.size(); ++i)
        {
            auto h = hists[i].first;
            h->SetLineColor(colors[i]);
            h->SetLineWidth(linewidth*scale);
            h->SetMarkerStyle(markers[i]);
            h->SetMarkerSize(markersize*scale);
            h->SetMarkerColor(colors[i]);
            h->GetXaxis()->SetRangeUser(5, 55);
            h->GetXaxis()->SetNdivisions(505);
            h->GetYaxis()->SetTitle("Counts");
            h->GetXaxis()->SetTitle("#Delta#phi");

            h->GetYaxis()->SetTitleOffset(1.4*scale);
            if (h->GetMaximum() > ymax) ymax = h->GetMaximum();
        }
        c->cd();
        for (size_t i = 0; i < hists.size(); ++i) {
            auto h = hists[i].first;
            h->GetYaxis()->SetRangeUser(0, ymax * 0.5);
            if (i == 0) {
                h->Draw("PE");
            } else {
                h->Draw("PE same");
            }
            leg->AddEntry(h, Form("%s, N = %d", hists[i].second.c_str(), (int)h->Integral()), "lep");
        }

        float tx = 0.20;
        float ty = 0.9;
        tex->DrawLatex(tx, ty, sPHENIX_Tag.c_str());
        ty -= 0.05*scale;
        tex->DrawLatex(tx, ty, DataType_Tag.c_str());
        ty -= 0.05*scale;
        tex->DrawLatex(tx, ty, Form("25 #leq p_{T1} < 35 GeV"));
        ty -= 0.05*scale;
        tex->DrawLatex(tx, ty, Form(" p_{T2} #geq 10 GeV"));
        ty -= 0.05*scale;
        tex->DrawLatex(tx, ty, Form("%d-%d%%", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        leg->Draw("same");

       
        c->Update();
        c->SaveAs(Form("quickplot_sphi_cent%d.png", icent));
    }

    fin_new_new->Close();
    fin_new_old->Close();
    fin_old_old->Close();
    
    
    
    
    return quitplotpt();
    





}