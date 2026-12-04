#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>

const std::string &epfile_name = "/sphenix/user/tmengel/AuAu-Dijets/plots/ep_res.root";
const int COLORS[] = {kBlack, kRed , kAzure-2, kCyan, kViolet, kCyan, kOrange+2, kMagenta+2, kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.2;
const float LINE_WIDTH = 2.0;

std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
std::string DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";



void Plotter( 
    int runnumber = 54945
) 
{
    std::string input_file = Form("%d.root", runnumber);
    auto fin = TFile::Open(input_file.c_str(), "READ");
    auto t_tot = (TTree*)fin->Get("T_tot");
    auto t = (TTree*)fin->Get("T");
    float v2_sub1, v2_sub2, psi2_sub1, psi2_sub2;
    int nstrips_sub1, nstrips_sub2;
    bool flowfail_sub1, flowfail_sub2;
    float zvrtx;
    int centrality, global_event_id;
    t->SetBranchAddress("event_id", &global_event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("v2_sub1", &v2_sub1);
    t->SetBranchAddress("psi2_sub1", &psi2_sub1);
    t->SetBranchAddress("v2_sub2", &v2_sub2);
    t->SetBranchAddress("psi2_sub2", &psi2_sub2);
    t->SetBranchAddress("nstrips_sub1", &nstrips_sub1);
    t->SetBranchAddress("nstrips_sub2", &nstrips_sub2);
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
    auto epfile = TFile::Open(epfile_name.c_str(), "READ");
    auto profile = (TProfile*)epfile->Get("h_ep_res");
    auto hres = (TH1F*)profile->ProjectionX("h_ep_res_proj");

    const int N_BINS = hres->GetNbinsX();
    float BINS[N_BINS + 1];
    for (int i = 0; i < N_BINS; ++i) {
        BINS[i] = hres->GetBinLowEdge(i + 1);
    }
    BINS[N_BINS] = hres->GetBinLowEdge(N_BINS) + hres->GetBinWidth(N_BINS);

    const int VN_BINS = 250;
    float VN_BINS_RANGE[VN_BINS + 1];
    for (int i = 0; i < VN_BINS; ++i) {
        VN_BINS_RANGE[i] = -1.0 + i * (2.0 / VN_BINS);
    }
    VN_BINS_RANGE[VN_BINS] = 1.0;

    TH2F * h2_v2sub1_centrality = new TH2F("h2_v2sub1_centrality", "v2_sub1 vs Centrality", N_BINS, BINS, VN_BINS, VN_BINS_RANGE);
    TH2F * h2_v2sub2_centrality = new TH2F("h2_v2sub2_centrality", "v2_sub2 vs Centrality", N_BINS, BINS, VN_BINS, VN_BINS_RANGE);

    
    TH1F * h1_psi1 = new TH1F("h1_psi1", "Psi1 Distribution", 100, -TMath::Pi()/2, TMath::Pi()/2);
    h1_psi1->GetXaxis()->SetTitle("#Psi_{2}");
    h1_psi1->GetYaxis()->SetTitle("Counts");
    TH1F * h1_psi2 = new TH1F("h1_psi2", "Psi2 Distribution", 100, -TMath::Pi()/2, TMath::Pi()/2);
    h1_psi2->GetXaxis()->SetTitle("#Psi_{2}");
    h1_psi2->GetYaxis()->SetTitle("Counts");

    TH1F * h1_centrality = new TH1F("h1_centrality", "Centrality Distribution", 20, 0, 100);
    h1_centrality->GetXaxis()->SetTitle("Centrality [%]");
    h1_centrality->GetYaxis()->SetTitle("Counts");

    TH1F * h1_nstrips_sub1 = new TH1F("h1_nstrips_sub1", "Number of Strips Sub1", 24*3, 0, 24*3);
    h1_nstrips_sub1->GetXaxis()->SetTitle("# ieta");
    h1_nstrips_sub1->GetYaxis()->SetTitle("Counts");
    TH1F * h1_nstrips_sub2 = new TH1F("h1_nstrips_sub2", "Number of Strips Sub2", 24*3, 0, 24*3);
    h1_nstrips_sub2->GetXaxis()->SetTitle("# ieta");
    h1_nstrips_sub2->GetYaxis()->SetTitle("Counts");

    const float ETABINS_RANGE[] = {-0.5, 0.5, 1.5, 2.5, 3.5, 4.5, 5.5, 6.5, 7.5, 8.5, 9.5, 10.5, 11.5, 12.5, 13.5, 14.5, 
                                        15.5, 16.5, 17.5, 18.5, 19.5, 20.5, 21.5, 22.5, 23.5};
    const int ETABINS = sizeof(ETABINS_RANGE) / sizeof(ETABINS_RANGE[0]) - 1;

    TH2F * h2_nstrips_sub1_centrality = new TH2F("h2_nstrips_sub1_centrality", "Number of Strips Sub1 vs Centrality", N_BINS, BINS, 
                                                  ETABINS, ETABINS_RANGE);
    TH2F * h2_nstrips_sub2_centrality = new TH2F("h2_nstrips_sub2_centrality", "Number of Strips Sub2 vs Centrality", N_BINS, BINS, 
                                                  ETABINS, ETABINS_RANGE);
    h2_nstrips_sub1_centrality->GetXaxis()->SetTitle("Centrality [%]");
    h2_nstrips_sub1_centrality->GetYaxis()->SetTitle("N_{#eta}/N_{layer}");
    h2_nstrips_sub2_centrality->GetXaxis()->SetTitle("Centrality [%]");
    h2_nstrips_sub2_centrality->GetYaxis()->SetTitle("N_{#eta}/N_{layer}");

    TProfile * p_nstrips_sub1_centrality = new TProfile("p_nstrips_sub1_centrality", "Nstrips Sub1 vs Centrality", N_BINS, BINS);
    TProfile * p_nstrips_sub2_centrality = new TProfile("p_nstrips_sub2_centrality", "Nstrips Sub2 vs Centrality", N_BINS, BINS);
    p_nstrips_sub1_centrality->GetXaxis()->SetTitle("Centrality [%]");
    p_nstrips_sub1_centrality->GetYaxis()->SetTitle("#bar{N}_{#eta}/N_{layer}");
    p_nstrips_sub2_centrality->GetXaxis()->SetTitle("Centrality [%]");
    p_nstrips_sub2_centrality->GetYaxis()->SetTitle("#bar{N}_{#eta}/N_{layer}");


    TH1F * h1_zvrtx = new TH1F("h1_zvrtx", "Z Vertex Distribution", 100, -30, 30);
    h1_zvrtx->GetXaxis()->SetTitle("z [cm]");
    h1_zvrtx->GetYaxis()->SetTitle("Counts");

    h2_v2sub1_centrality->GetXaxis()->SetTitle("Centrality [%]");
    h2_v2sub1_centrality->GetYaxis()->SetTitle("v_{2,sub1}");
    h2_v2sub2_centrality->GetXaxis()->SetTitle("Centrality [%]");
    h2_v2sub2_centrality->GetYaxis()->SetTitle("v_{2,sub2}");
    TProfile * p_v2sub1_centrality = new TProfile("p_v2sub1_centrality", "v2_sub1 vs Centrality", N_BINS, BINS);
    TProfile * p_v2sub2_centrality = new TProfile("p_v2sub2_centrality", "v2_sub2 vs Centrality", N_BINS, BINS);
    p_v2sub1_centrality->GetXaxis()->SetTitle("Centrality [%]");
    p_v2sub1_centrality->GetYaxis()->SetTitle("v_{2,sub1}/Res{EP}");
    p_v2sub2_centrality->GetXaxis()->SetTitle("Centrality [%]");
    p_v2sub2_centrality->GetYaxis()->SetTitle("v_{2,sub2}/Res{EP}");

    for (int i = 0; i < nentries; ++i) {
        if (i % 1000000 == 0) {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }
        t->GetEntry(i);
        
        // Fill histograms
        h2_v2sub1_centrality->Fill(centrality, v2_sub1);
        h2_v2sub2_centrality->Fill(centrality, v2_sub2);
        float res = hres->GetBinContent(hres->FindBin(centrality));
        float resep = TMath::Sqrt(2.0*res);
        if (resep > 0) {
            p_v2sub1_centrality->Fill(centrality, v2_sub1 / resep);
            p_v2sub2_centrality->Fill(centrality, v2_sub2 / resep);
        } 
        h1_psi1->Fill(psi2_sub1);
        h1_psi2->Fill(psi2_sub2);
        h1_centrality->Fill(centrality);
        h1_nstrips_sub1->Fill(nstrips_sub1);
        h1_nstrips_sub2->Fill(nstrips_sub2);
        h1_zvrtx->Fill(zvrtx);
        h2_nstrips_sub1_centrality->Fill(centrality, nstrips_sub1/3.0);
        h2_nstrips_sub2_centrality->Fill(centrality, nstrips_sub2/3.0);
        p_nstrips_sub1_centrality->Fill(centrality, nstrips_sub1/3.0);
        p_nstrips_sub2_centrality->Fill(centrality, nstrips_sub2/3.0);

    } // End of event loop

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
    p_nstrips_sub1_centrality->SetLineColor(kRed);
    p_nstrips_sub1_centrality->SetMarkerStyle(kFullCircle);
    p_nstrips_sub1_centrality->SetMarkerColor(kRed);
    p_nstrips_sub1_centrality->SetMarkerSize(MARKER_SIZE);
    p_nstrips_sub1_centrality->SetLineWidth(LINE_WIDTH);
    p_nstrips_sub2_centrality->SetLineColor(kAzure-2);
    p_nstrips_sub2_centrality->SetMarkerStyle(kFullSquare);
    p_nstrips_sub2_centrality->SetMarkerColor(kAzure-2);
    p_nstrips_sub2_centrality->SetMarkerSize(MARKER_SIZE);
    p_nstrips_sub2_centrality->SetLineWidth(LINE_WIDTH);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    p_nstrips_sub1_centrality->GetYaxis()->SetTitle("#bar{N}_{#eta}/N_{layer}");
    p_nstrips_sub1_centrality->GetXaxis()->SetTitle("Centrality [%]");
    p_nstrips_sub1_centrality->GetXaxis()->SetRangeUser(-5, 105);
    p_nstrips_sub1_centrality->Draw("PE");
    p_nstrips_sub2_centrality->Draw("PE SAME");

    TLegend * leg = new TLegend(0.85,0.75,0.8,0.93);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(1);
    leg->SetTextSize(0.035);
    leg->AddEntry(p_nstrips_sub1_centrality, "N_{#eta}^{sub1}/N_{layer}", "pe");
    leg->AddEntry(p_nstrips_sub2_centrality, "N_{#eta}^{sub2}/N_{layer}", "pe");
    leg->Draw("SAME");

    float tx = 0.18;
    float ty = 0.88;
    for (const auto &tag : tags) {
        tex->DrawLatex(tx, ty, tag.c_str());
        ty -= 0.06;
    }
    c->SaveAs(Form("%d_nseeds.png", runnumber));

    delete c;
    delete leg;
    c = new TCanvas("c","c", 1200, 800);

    p_v2sub1_centrality->SetLineColor(kRed);
    p_v2sub1_centrality->SetMarkerStyle(kFullCircle);
    p_v2sub1_centrality->SetMarkerColor(kRed);
    p_v2sub1_centrality->SetMarkerSize(MARKER_SIZE);
    p_v2sub1_centrality->SetLineWidth(LINE_WIDTH);
    p_v2sub2_centrality->SetLineColor(kAzure-2);
    p_v2sub2_centrality->SetMarkerStyle(kFullSquare);
    p_v2sub2_centrality->SetMarkerColor(kAzure-2);
    p_v2sub2_centrality->SetMarkerSize(MARKER_SIZE);
    p_v2sub2_centrality->SetLineWidth(LINE_WIDTH);
    c = new TCanvas("c","c", 1200, 800);


    // auto starfile = TFile::Open("/sphenix/user/tmengel/AuAu-Dijets/plots/vnstar.root");
    // TDirectory * dir = starfile->GetDirectory("Figure 5a (Event Plane)");
    // auto star_v2 = (TGraphErrors*)dir->Get("Graph1D_y1");
    // TGraphErrors * star_v2_final = new TGraphErrors(star_v2->GetN());
    // auto star_ey1 = (TH2D*)dir->Get("Hist1D_y1_e1");
    // // divid by 100 
    // for (int i = 0; i < star_v2->GetN(); ++i) {
    //     double x, y, ex, ey;
    //     star_v2->GetPoint(i, x, y);
    //     ex = star_v2->GetErrorX(i);
    //     star_v2->SetPoint(i, x, y / 100.0);
    //     ey = star_ey1->GetBinContent(star_ey1->GetXaxis()->FindBin(x));
    //     star_v2_final->SetPoint(i, x, y / 100.0);
    //     star_v2_final->SetPointError(i, ex, ey / 100.0);
    //     star_v2->SetPointError(i, ex, ey/100);
    // }
    // star_v2_final->SetLineColor(kBlack);
    // star_v2_final->SetMarkerStyle(20);
    // star_v2_final->SetMarkerColor(kBlack);
    // star_v2_final->SetMarkerSize(MARKER_SIZE);
    // star_v2_final->SetLineWidth(LINE_WIDTH);

    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    
    p_v2sub1_centrality->GetYaxis()->SetTitle("v_{2}");
    p_v2sub1_centrality->GetYaxis()->SetRangeUser(0.0, 0.1);
    p_v2sub1_centrality->GetXaxis()->SetTitle("Centrality [%]");
    p_v2sub1_centrality->GetXaxis()->SetRangeUser(-5, 105);

    p_v2sub1_centrality->Draw("PE");
    p_v2sub2_centrality->Draw("PE SAME");
    // star_v2_final->Draw("PE SAME");
    leg = new TLegend(0.85,0.75,0.8,0.93);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(1);
    leg->SetTextSize(0.035);
    leg->AddEntry(p_v2sub1_centrality, "v_{2}^{sub1}", "pe");
    leg->AddEntry(p_v2sub2_centrality, "v_{2}^{sub2}", "pe");
    // leg->AddEntry(star_v2_final, "STAR v_{2}", "pe");
    leg->Draw("SAME");

    tx = 0.18;
    ty = 0.88;
    for (const auto &tag : tags) {
        tex->DrawLatex(tx, ty, tag.c_str());
        ty -= 0.06;
    }
    tex->SetTextSize(0.03);
    tx = 0.55;
    ty = 0.18;
    tex->SetTextFont(43);
    c->SaveAs(Form("%d_v2_centrality.png", runnumber));


   
    
    
    
   

    delete c;
    delete tex;

    auto fout = TFile::Open(Form("%d_v2_centrality.root", runnumber), "RECREATE");
    h2_v2sub1_centrality->Write();
    h2_v2sub2_centrality->Write();
    p_v2sub1_centrality->Write();
    p_v2sub2_centrality->Write();

    h1_psi1->Write();
    h1_psi2->Write();
    h1_centrality->Write();
    h1_nstrips_sub1->Write();
    h1_nstrips_sub2->Write();
    h1_zvrtx->Write();
    h2_nstrips_sub1_centrality->Write();
    h2_nstrips_sub2_centrality->Write();
    p_nstrips_sub1_centrality->Write();
    p_nstrips_sub2_centrality->Write();
    fout->Close();


    
    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------
}
