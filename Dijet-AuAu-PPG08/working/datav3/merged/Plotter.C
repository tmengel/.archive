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

void Plotter( 
    int runnumber = 2024
) 
{
    std::string input_file = Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav3/merged/%d.root", runnumber);
    // input_file = "all.root";
    auto fin = TFile::Open(input_file.c_str(), "READ");
    auto t_tot = (TTree*)fin->Get("T_tot");
    auto t = (TTree*)fin->Get("T");
    float psi2_sub1, psi2_sub2;
    int centrality, global_event_id;
    float zvrtx;
    float v2_sub1, v2_sub2;
    float random_cone_eta, random_cone_phi, random_cone_energy, random_cone_energy_cemc, random_cone_energy_hcalin, random_cone_energy_hcalout;
    float random_cone_eta_sub1, random_cone_phi_sub1, random_cone_energy_sub1, random_cone_energy_cemc_sub1, random_cone_energy_hcalin_sub1, random_cone_energy_hcalout_sub1;
    float lead_jet_pT, lead_jet_eta, lead_jet_phi;

    

    t->SetBranchAddress("event_id", &global_event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("v2_sub1", &v2_sub1);
    t->SetBranchAddress("psi2_sub1", &psi2_sub1);
    t->SetBranchAddress("v2_sub2", &v2_sub2);
    t->SetBranchAddress("psi2_sub2", &psi2_sub2);
    t->SetBranchAddress("random_cone_eta", &random_cone_eta);
    // t->SetBranchAddress("random_cone_phi", &random_cone_phi_sub1);
    // t->SetBranchAddress("random_cone_energy", &random_cone_energy_sub1);
    t->SetBranchAddress("random_cone_energy_cemc", &random_cone_energy_cemc);
    t->SetBranchAddress("random_cone_energy_hcalin", &random_cone_energy_hcalin);
    t->SetBranchAddress("random_cone_energy_hcalout", &random_cone_energy_hcalout);
    t->SetBranchAddress("random_cone_eta_sub1", &random_cone_eta_sub1);
    t->SetBranchAddress("random_cone_phi_sub1", &random_cone_phi_sub1);
    t->SetBranchAddress("random_cone_energy_sub1", &random_cone_energy_sub1);
    // t->SetBranchAddress("random_cone_energy_cemc_sub1", &random_cone_energy_cemc_sub1);
    // t->SetBranchAddress("random_cone_energy_hcalin_sub1", &random_cone_energy_hcalin_sub1);
    t->SetBranchAddress("lead_jet_pT", &lead_jet_pT);
    t->SetBranchAddress("lead_jet_eta", &lead_jet_eta);
    t->SetBranchAddress("lead_jet_phi", &lead_jet_phi);

    int nentries = t->GetEntries();

    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();

    // n events in scientific notation
    std::string events_tag = Form("%0.2e MB events", 1.0 * nentries);
    std::vector<std::string> tags = {sPHENIX_Tag,DataType_Tag, Form("Run %d", runnumber), events_tag};

    float BINS[] = {0, 5, 10, 20, 30, 40, 60, 80, 100};
    const int N_BINS = sizeof(BINS) / sizeof(float) - 1;
   
    const int DPHI_BINS = 12;
    float DPHI_BINS_RANGE[DPHI_BINS + 1];
    float DPHI_MIN =  0;
    float DPHI_MAX = TMath::Pi()/2;
    for (int i = 0; i <= DPHI_BINS; ++i) {
        DPHI_BINS_RANGE[i] = DPHI_MIN + i * (DPHI_MAX - DPHI_MIN) / DPHI_BINS;
    }

    const int RES_BINS = 40;
    float RES_BINS_RANGE[RES_BINS + 1];
    float RES_MIN = -20;
    float RES_MAX = 20;
    for (int i = 0; i <= RES_BINS; ++i) {
        RES_BINS_RANGE[i] = RES_MIN + i * (RES_MAX - RES_MIN) / RES_BINS;
    }   

    TH1F * h1_psi1 = new TH1F("h1_psi1", "Psi1 Distribution", 100, -TMath::Pi()/2, TMath::Pi()/2);
    h1_psi1->GetXaxis()->SetTitle("#Psi_{2}");
    h1_psi1->GetYaxis()->SetTitle("Counts");
    TH1F * h1_psi2 = new TH1F("h1_psi2", "Psi2 Distribution", 100, -TMath::Pi()/2, TMath::Pi()/2);
    h1_psi2->GetXaxis()->SetTitle("#Psi_{2}");
    h1_psi2->GetYaxis()->SetTitle("Counts");

    TH3F * h3_dpT_dphi_cent = new TH3F("h3_dpT_dphi_cent","h3_dpT_dphi_cent", RES_BINS, RES_BINS_RANGE, DPHI_BINS, DPHI_BINS_RANGE, N_BINS, BINS);
    h3_dpT_dphi_cent->GetXaxis()->SetTitle("#delta E_{T} [GeV]");
    h3_dpT_dphi_cent->GetYaxis()->SetTitle("#phi - #Psi_{2}");
    h3_dpT_dphi_cent->GetZaxis()->SetTitle("Centrality [%]");

    TH2F * h2_dpT_cent = new TH2F("h2_dpT_cent", "h2_dpT_cent", RES_BINS, RES_BINS_RANGE, N_BINS, BINS);
    h2_dpT_cent->GetXaxis()->SetTitle("#delta E_{T} [GeV]");
    h2_dpT_cent->GetYaxis()->SetTitle("Centrality [%]");

    TH1F * h1_lead_jet_pT = new TH1F("h1_lead_jet_pT", "Lead Jet p_{T} Distribution", 20, 0, 100);
    h1_lead_jet_pT->GetXaxis()->SetTitle("p_{T} [GeV]");
    h1_lead_jet_pT->GetYaxis()->SetTitle("Counts");

    for (int i = 0; i < nentries; ++i) {
        if (i % 1000000 == 0) {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }
        t->GetEntry(i);
        // if (lead_jet_pT > 10){
            // continue; // Skip events with lead jet pT > 20 GeV
        // }
        
        float dphi_a = random_cone_phi_sub1 - psi2_sub1;
        float dphi_b = random_cone_phi_sub1 - (psi2_sub1 + TMath::Pi());
        if (dphi_a > TMath::Pi()) dphi_a -= 2 * TMath::Pi();
        if (dphi_b > TMath::Pi()) dphi_b -= 2 * TMath::Pi();
        if (dphi_a < -TMath::Pi()) dphi_a += 2 * TMath::Pi();
        if (dphi_b < -TMath::Pi()) dphi_b += 2 * TMath::Pi();
        float dphi = TMath::Abs(dphi_a) < TMath::Abs(dphi_b) ? dphi_a : dphi_b;
        dphi = TMath::Abs(dphi);

   

        h1_psi1->Fill(psi2_sub1);
        h1_psi2->Fill(psi2_sub2);
        h3_dpT_dphi_cent->Fill(random_cone_energy_sub1, dphi, centrality);
        h1_lead_jet_pT->Fill(lead_jet_pT);
        h2_dpT_cent->Fill(random_cone_energy_sub1, centrality);

    
    } // End of event loop


    TH2F * h2s_dpT_dphi[N_BINS];
    TGraphErrors * g_dpT_dphi[N_BINS];
    TGraphErrors * g_dpT_dphi_mean[N_BINS];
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
    TLegend * leg = new TLegend(0.1,0.75,0.3,0.93);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetNColumns(3);
    leg->SetTextSize(0.03);
    for (int i = 0; i < N_BINS; ++i) {
        std::string name = Form("h2_dpT_dphi_cent_%d", i);
        h3_dpT_dphi_cent->GetZaxis()->SetRange(i + 1, i + 1);
        h2s_dpT_dphi[i] = (TH2F*)h3_dpT_dphi_cent->Project3D("xy");
        h2s_dpT_dphi[i]->SetName(name.c_str());
        h2s_dpT_dphi[i]->GetXaxis()->SetTitle("#delta E_{T} [GeV]");
        h2s_dpT_dphi[i]->GetYaxis()->SetTitle("#phi - #Psi_{2}");
        h2s_dpT_dphi[i]->GetZaxis()->SetTitle("Counts");
        g_dpT_dphi[i] = new TGraphErrors(h2s_dpT_dphi[i]->GetNbinsX());
        g_dpT_dphi[i]->SetName(Form("g_dpT_dphi_cent_%d", i));
        g_dpT_dphi[i]->GetYaxis()->SetTitle("#delta E_{T} [GeV]");
        g_dpT_dphi[i]->GetXaxis()->SetTitle("#phi - #Psi_{2}");
        g_dpT_dphi_mean[i] = new TGraphErrors(h2s_dpT_dphi[i]->GetNbinsX());
        g_dpT_dphi_mean[i]->SetName(Form("g_dpT_dphi_mean_cent_%d", i));
        g_dpT_dphi_mean[i]->GetYaxis()->SetTitle("#delta E_{T} [GeV]");
        g_dpT_dphi_mean[i]->GetXaxis()->SetTitle("#phi - #Psi_{2}");
        for (int j = 1; j <= h2s_dpT_dphi[i]->GetNbinsX(); ++j) {
            h2s_dpT_dphi[i]->GetXaxis()->SetRange(j, j);
            TH1D * h1_proj = (TH1D*)h2s_dpT_dphi[i]->ProjectionY("h1_proj", j, j);
            float std_dev = h1_proj->GetStdDev();
            float std_dev_error = h1_proj->GetRMSError();
            g_dpT_dphi[i]->SetPoint(j - 1, h2s_dpT_dphi[i]->GetXaxis()->GetBinCenter(j), std_dev);
            g_dpT_dphi[i]->SetPointError(j - 1, 0, std_dev_error);
            float mean = h1_proj->GetMean();
            float mean_error = h1_proj->GetMeanError();
            g_dpT_dphi_mean[i]->SetPoint(j - 1, h2s_dpT_dphi[i]->GetXaxis()->GetBinCenter(j), mean);
            g_dpT_dphi_mean[i]->SetPointError(j - 1, 0, mean_error);
            delete h1_proj;

        }
        g_dpT_dphi[i]->SetLineColor(COLORS[i % 9]);
        g_dpT_dphi[i]->SetMarkerStyle(MARKERS[i % 9]);
        g_dpT_dphi[i]->SetMarkerColor(COLORS[i % 9]);
        g_dpT_dphi[i]->SetMarkerSize(MARKER_SIZE);
        g_dpT_dphi[i]->SetLineWidth(LINE_WIDTH);
        g_dpT_dphi[i]->GetXaxis()->SetTitle("#phi - #Psi_{2}");
        g_dpT_dphi[i]->GetYaxis()->SetTitle("#sigma(#delta E_{T}) [GeV]");
        g_dpT_dphi[i]->GetXaxis()->SetRangeUser(0, TMath::Pi()/2);
        g_dpT_dphi_mean[i]->SetLineColor(COLORS[i % 9]);
        g_dpT_dphi_mean[i]->SetMarkerStyle(MARKERS[i % 9]);
        g_dpT_dphi_mean[i]->SetMarkerColor(COLORS[i % 9]);
        g_dpT_dphi_mean[i]->SetMarkerSize(MARKER_SIZE);
        g_dpT_dphi_mean[i]->SetLineWidth(LINE_WIDTH);
        g_dpT_dphi_mean[i]->GetXaxis()->SetTitle("#phi - #Psi_{2}");
        g_dpT_dphi_mean[i]->GetYaxis()->SetTitle("#mu(#delta E_{T}) [GeV]");
        g_dpT_dphi_mean[i]->GetXaxis()->SetRangeUser(0, TMath::Pi()/2);
        g_dpT_dphi[i]->GetYaxis()->SetRangeUser(0, 5.0);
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
    c->SaveAs(Form("%d_dpT_dphi_centralityraw.png", runnumber));
    delete c;
    auto fout = TFile::Open(Form("%d_dpT_dphi_centralityraw.root", runnumber), "RECREATE");
    for (int i = 0; i < N_BINS; ++i) {
        h2s_dpT_dphi[i]->Write();
        g_dpT_dphi[i]->Write();
        g_dpT_dphi_mean[i]->Write();
    }
    h1_psi1->Write();
    h1_psi2->Write();
    h1_lead_jet_pT->Write();
    h3_dpT_dphi_cent->Write();
    h2_dpT_cent->Write();

    fout->Close();

    // epfile->Close();

    
    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------
}
