#include <sPhenixStyle.C>

#include <iostream>
#include <string>
#include <cstdio>
#include <regex>


const int COLORS[] = {kBlack, kRed , kAzure-2, kCyan, kViolet, kCyan, kOrange+2, kMagenta+2, kAzure-2};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullCross, kOpenCircle, kOpenSquare, kOpenTriangleUp};
const float MARKER_SIZE = 1.2;
const float LINE_WIDTH = 2.0;

std::string sPHENIX_Tag = "#it{#bf{sPHENIX}} Internal";
std::string DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";

void EPRes( 
    // int runnumber = 2024
    const std::string & input_file,
    const std::string & output_file 
) 
{
    std::regex re(R"((\d+)_w_(\d+))");
    std::smatch match;
    std::string path = input_file; // Assuming input_file is the full path
    int runnumber = 0;
    int cdbnumber = 0;
    if (std::regex_search(path, match, re) && match.size() == 3) {
        runnumber = std::stoi(match[1].str());
        cdbnumber = std::stoi(match[2].str());
        std::cout << "Run number: " << runnumber << ", CDB number: " << cdbnumber << std::endl;
    } else {
        std::cerr << "Run numbers not found in path\n";
        exit(1);
    }


    // std::string input_file = Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/mergedepres/%d_flat.root", runnumber);
    auto fin = TFile::Open(input_file.c_str(), "READ");
    auto t = (TTree*)fin->Get("T");
    float psi2_sub1, psi2_sub2;
    int centrality, global_event_id;
    float zvrtx;
    float v2_sub1, v2_sub2;
    bool flowfail_sub1, flowfail_sub2;
    float psi2_NS = -999, psi2_N = -999, psi2_S = -999;
    float psi2_NS_raw = -999, psi2_N_raw = -999, psi2_S_raw = -999;
    t->SetBranchAddress("event_id", &global_event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("centrality", &centrality);
    // t->SetBranchAddress("v2_sub1", &v2_sub1);
    // t->SetBranchAddress("psi2_sub1", &psi2_sub1);
    // t->SetBranchAddress("v2_sub2", &v2_sub2);
    // t->SetBranchAddress("psi2_sub2", &psi2_sub2);
    // t->SetBranchAddress("flowfail_sub1", &flowfail_sub1);
    // t->SetBranchAddress("flowfail_sub2", &flowfail_sub2);
    t->SetBranchAddress("psi2_NS", &psi2_NS);
    t->SetBranchAddress("psi2_N", &psi2_N);
    t->SetBranchAddress("psi2_S", &psi2_S);
    t->SetBranchAddress("psi2_NS_raw", &psi2_NS_raw);
    t->SetBranchAddress("psi2_N_raw", &psi2_N_raw);
    t->SetBranchAddress("psi2_S_raw", &psi2_S_raw);
    int nentries = t->GetEntries();

    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();

    // n events in scientific notation
    std::string events_tag = Form("%0.2e MB events", 1.0 * nentries);
    std::vector<std::string> tags = {sPHENIX_Tag,DataType_Tag, Form("Run %d, Calibrated w/ %d", runnumber, cdbnumber), events_tag};


    TProfile * p_psi2_res = new TProfile("p_psi2_res", "Psi2 Resolution", 10, 0, 100, "e");
    p_psi2_res->GetXaxis()->SetTitle("Centrality [%]");
    p_psi2_res->GetYaxis()->SetTitle("<R_{2}>");

    auto h1_psi2 = new TH1F("h1_psi2", "Psi2 Distribution", 100, -TMath::Pi()/2, TMath::Pi()/2);
    h1_psi2->GetXaxis()->SetTitle("#Psi_{2}");
    h1_psi2->GetYaxis()->SetTitle("Probability");

    TH2F * h2_psi2_cent = new TH2F("h2_psi2_cent", "Psi2 vs Centrality", 10, 0, 100, 100, -1.0, 1.0);
    h2_psi2_cent->GetXaxis()->SetTitle("Centrality [%]");
    h2_psi2_cent->GetYaxis()->SetTitle("#Psi_{2}");

    for (int i = 0; i < nentries; ++i) {
        t->GetEntry(i);
        // if (flowfail_sub1 || flowfail_sub2){continue;} // Skip events with flow fail
       
       
       
        float psi2N = psi2_N;
        float psi2S = psi2_S;
        float psi2NS = psi2_NS;
        float psi2N_raw = psi2_N_raw;
        float psi2S_raw = psi2_S_raw;
        float psi2NS_raw = psi2_NS_raw;
        if (psi2N == -999 || psi2S == -999 || psi2NS == -999 ) {
            std::cerr << "Error: psi2_N, psi2_S, or psi2_NS is -999 at entry " << i << std::endl;
            continue;
        }
        // float resAB = TMath::Cos(2.0*(psi2N-psi2S));
        // float resBA = TMath::Cos(2.0*(psi2S-psi2N));
        // take the positive root of the product
        // float RNS = resAB > 0 ? resAB : resBA > 0 ? resBA : -resAB;
        float RNS = TMath::Cos(2.0*(psi2S-psi2N));
        h2_psi2_cent->Fill(centrality, RNS);
        p_psi2_res->Fill(centrality, RNS);
        h1_psi2->Fill(psi2NS);
    } // End of event loop


    // TProfile * p_psi2_res_sqrt = new TProfile("p_psi2_res_sqrt", "Psi2 Resolution Sqrt", 20, 0, 100, "e");
    // p_psi2_res_sqrt->GetXaxis()->SetTitle("Centrality [%]");
    // p_psi2_res_sqrt->GetYaxis()->SetTitle("#sqrt{<R_{2}>}");

    TGraphErrors * p_psi2_res_sqrt = new TGraphErrors(p_psi2_res->GetNbinsX());
    p_psi2_res_sqrt->SetName("p_psi2_res_sqrt");
    p_psi2_res_sqrt->GetXaxis()->SetTitle("Centrality [%]");
    p_psi2_res_sqrt->GetYaxis()->SetTitle("R_{2}");
    auto p_psi2_cent = (TProfile*)h2_psi2_cent->ProfileX("p_psi2_cent");
    for (int i = 1; i <= p_psi2_cent->GetNbinsX(); ++i) {    
        float bin_content = p_psi2_cent->GetBinContent(i);
        float bin_error = p_psi2_cent->GetBinError(i);
        float sqrt2 = TMath::Sqrt(2.0);
        if (bin_content > 0) {
            float res_sqrt = TMath::Sqrt(2*bin_content);
            float res_error = res_sqrt*0.5*sqrt2*bin_error/bin_content; // error propagation
            float xerr = p_psi2_cent->GetBinWidth(i) * 0.5;
            p_psi2_res_sqrt->SetPoint(i-1, p_psi2_cent->GetBinCenter(i), res_sqrt);
            p_psi2_res_sqrt->SetPointError(i-1, xerr, res_error);
        } else {
            p_psi2_res_sqrt->SetPoint(i-1, p_psi2_cent->GetBinCenter(i), 0);
            p_psi2_res_sqrt->SetPointError(i-1, 0, 0);
        }
    }
    // for (int i = 1; i <= p_psi2_res->GetNbinsX(); ++i) {    
    //     float bin_content = p_psi2_res->GetBinContent(i);
    //     float bin_error = p_psi2_res->GetBinError(i);
    //     float sqrt2 = TMath::Sqrt(2.0);
    //     if (bin_content > 0) {
    //         float res_sqrt = TMath::Sqrt(2*bin_content);
    //         float res_error = res_sqrt*0.5*sqrt2*bin_error/bin_content; // error propagation
    //         float xerr = p_psi2_res->GetBinWidth(i) * 0.5;
    //         p_psi2_res_sqrt->SetPoint(i-1, p_psi2_res->GetBinCenter(i), res_sqrt);
    //         p_psi2_res_sqrt->SetPointError(i-1, xerr, res_error);
    //         // p_psi2_res_sqrt->SetBinContent(i, res_sqrt);
    //         // p_psi2_res_sqrt->SetBinError(i, res_error);
    //         std::cout << "Centrality bin " << i << ": <R2> = " << bin_content << ", sqrt(2*<R2>) = " << res_sqrt << " +/- " << res_error << std::endl;
    //     } else {
    //         // p_psi2_res_sqrt->SetBinContent(i, 0);
    //         // p_psi2_res_sqrt->SetBinError(i, 0);
    //         p_psi2_res_sqrt->SetPoint(i-1, p_psi2_res->GetBinCenter(i), 0);
    //         p_psi2_res_sqrt->SetPointError(i-1, 0, 0);
    //     }
    // }

    h1_psi2->Scale(1.0 / h1_psi2->GetEntries(), "width");

    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);


    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);
    tex->SetTextSize(0.035);

    c = new TCanvas("c","c", 1600, 800);
    c->Divide(2,1);
    c->cd(1);
    gPad->SetLeftMargin(0.15);
    gPad->SetRightMargin(0.05);
    gPad->SetBottomMargin(0.15);
    gPad->SetTopMargin(0.05);
    TLegend * leg = new TLegend(0.55,0.48,0.8,0.28);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(1);
    leg->SetTextSize(0.035);
    h1_psi2->SetLineColor(kBlack);
    h1_psi2->SetLineWidth(LINE_WIDTH);
    h1_psi2->SetMarkerStyle(MARKERS[0]);
    h1_psi2->SetMarkerSize(MARKER_SIZE);
    h1_psi2->SetMarkerColor(COLORS[0]);
    h1_psi2->GetYaxis()->SetRangeUser(0, 0.5);
    h1_psi2->Draw("E");
    TF1 * f1_const = new TF1("f1_const", "pol0", -TMath::Pi()/2, TMath::Pi()/2);
    f1_const->SetLineColor(kRed);
    f1_const->SetLineWidth(LINE_WIDTH);
    h1_psi2->Fit(f1_const, "NR", "", -TMath::Pi()/2, TMath::Pi()/2);
    f1_const->Draw("SAME");
    leg->AddEntry(h1_psi2, "#Psi_{2}^{sEPD}", "PLE");
    float chisqoverNDF = f1_const->GetChisquare() / f1_const->GetNDF();

    leg->AddEntry(f1_const, Form("#chi^{2}/NDF = %.2e", chisqoverNDF), "L");
    leg->Draw("SAME");
    c->Update();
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
    p_psi2_res_sqrt->SetLineColor(kBlack);
    p_psi2_res_sqrt->SetMarkerStyle(MARKERS[0]);
    p_psi2_res_sqrt->SetMarkerSize(MARKER_SIZE);
    p_psi2_res_sqrt->SetMarkerColor(COLORS[0]);
    p_psi2_res_sqrt->GetYaxis()->SetRangeUser(0, 1.0);
    p_psi2_res_sqrt->GetYaxis()->SetTitle("R_{2}");
    p_psi2_res_sqrt->GetXaxis()->SetTitle("Centrality [%]");
    p_psi2_res_sqrt->Draw("AP");
    c->Update();

    tex->DrawLatex(0.18, 0.88, "R_{2} = #sqrt{2*<cos(2(#Psi_{N} - #Psi_{S}))>}");

    std::string output_without_ext = output_file.substr(0, output_file.find_last_of('.'));
    c->SaveAs((output_without_ext + ".png").c_str());
    // c->SaveAs(Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/%d_flat.png", runnumber));
    delete c;
    // auto fout = TFile::Open(Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/%d_flat.root", runnumber), "RECREATE");
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    fout->cd();
    h1_psi2->Write();
    p_psi2_res->Write();
    p_psi2_res_sqrt->Write();
    h2_psi2_cent->Write();
    f1_const->Write();
    p_psi2_cent->Write();
    fout->Close();

    
    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------
}
