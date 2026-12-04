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

void dPhiPlot( 
    int runnumber = 2024
) 
{
    std::string input_file = Form("/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/mergedxj_25/%d.root", runnumber);
    auto fin = TFile::Open(input_file.c_str(), "READ");
    auto t = (TTree*)fin->Get("T");
    float psi2_sub1, psi2_sub2;
    int centrality, global_event_id;
    float zvrtx;
    float v2_sub1, v2_sub2;
    float leading_jet_pT, leading_jet_eta, leading_jet_phi;
    std::vector<float> * sublead_jet_pT = 0;
    std::vector<float> * sublead_jet_eta = 0;
    std::vector<float> * sublead_jet_phi = 0;
    std::vector<float> * dphi = 0;
    std::vector<float> * deta = 0;
    std::vector<float> * xj = 0;
    t->SetBranchAddress("event_id", &global_event_id);
    t->SetBranchAddress("zvrtx", &zvrtx);
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("v2_sub1", &v2_sub1);
    t->SetBranchAddress("v2_sub2", &v2_sub2);
    t->SetBranchAddress("leading_jet_pT", &leading_jet_pT);
    t->SetBranchAddress("leading_jet_eta", &leading_jet_eta);
    t->SetBranchAddress("leading_jet_phi", &leading_jet_phi);
    t->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
    t->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
    t->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
    t->SetBranchAddress("dphi", &dphi);
    t->SetBranchAddress("deta", &deta);
    t->SetBranchAddress("xj", &xj);
    int nentries = t->GetEntries();


    const double CENTBINS[] = {0, 10, 20, 40, 60, 80, 100};
    const int NUM_CENTBINS = sizeof(CENTBINS) / sizeof(CENTBINS[0]) - 1;

    
    const int NUM_DPHI_BINS = 10;
    const double DPHI_MIN = 0.0;
    const double DPHI_MAX = TMath::Pi();
    double DPHI_BINS[NUM_DPHI_BINS + 1];
    for (int i = 0; i <= NUM_DPHI_BINS +1; ++i) { DPHI_BINS[i] = DPHI_MIN + i * (DPHI_MAX - DPHI_MIN) / NUM_DPHI_BINS; }

    const double DETA_BINS[] = {0.0, 0.8};
    const int NUM_DETA_BINS = sizeof(DETA_BINS) / sizeof(DETA_BINS[0]) - 1;


    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    TH3::SetDefaultSumw2();
    SetsPhenixStyle();

    TH2F * h2_dphi_cent[NUM_DETA_BINS];
    for (int i = 0; i < NUM_DETA_BINS; ++i) {
        h2_dphi_cent[i] = new TH2F( Form("h2_dphi_cent_detaGT0%d", static_cast<int>(DETA_BINS[i]*10)), Form("h2_dphi_cent_detaGT0%d", static_cast<int>(DETA_BINS[i]*10)), NUM_DPHI_BINS, DPHI_BINS, NUM_CENTBINS, CENTBINS);
        h2_dphi_cent[i]->GetXaxis()->SetTitle("#Delta#phi");
        h2_dphi_cent[i]->GetYaxis()->SetTitle("Centrality [%]");
        h2_dphi_cent[i]->GetZaxis()->SetTitle("Counts per event");
    }
    TH2F * h2_dphi_cent_full = new TH2F("h2_dphi_cent_full", "h2_dphi_cent_full", NUM_DPHI_BINS, DPHI_BINS, NUM_CENTBINS, CENTBINS);
    TH2F * h2_dphi_cent_all = new TH2F("h2_dphi_cent_all", "h2_dphi_cent_all", NUM_DPHI_BINS, DPHI_BINS, NUM_CENTBINS, CENTBINS);

    int NUM_LEAD_JETS[NUM_CENTBINS][NUM_DETA_BINS] = {{0}};
    int NUM_LEAD_JETS_TOTAL[NUM_CENTBINS] = {0};
    int NUM_LEAD_JETS_TOTAL_CUT[NUM_CENTBINS] = {0};
    double leadpT_min = 25;
    double leadpT_max = 35;
    double subleadpT_min = 10;

    // n events in scientific notation
    std::string events_tag = Form("%0.2e MB events", 1.0 * nentries);
    std::vector<std::string> tags = {sPHENIX_Tag, DataType_Tag , events_tag, "25 < p_{T,1} < 35 GeV", "p_{T,2} > 10 GeV"};
    for (int i = 0; i < nentries; ++i) {

        t->GetEntry(i);
        
        if ( leading_jet_pT < leadpT_min || leading_jet_pT > leadpT_max ){ continue; }// Leading jet pT cut
        
        
        bool valid_sublead = false;
        for (size_t j = 0; j < dphi->size(); ++j) {
           
            //  if ( sublead_jet_pT->at(j) < subleadpT_min ) { continue; }
            // float dphi_ = leading_jet_phi - sublead_jet_phi->at(j);
            // if (dphi_ > M_PI) dphi_ -= 2 * M_PI;
            // if (dphi_ < -M_PI) dphi_ += 2 * M_PI;
            // float deta_ = leading_jet_eta - sublead_jet_eta->at(j);
            float deta_ = deta->at(j);
            float dphi_ = dphi->at(j);
            if ( std::abs(deta_) < 0.9 ) { continue; }
            h2_dphi_cent_full->Fill(std::abs(dphi_), centrality);
            valid_sublead = true;
        }       
        if ( valid_sublead ) { 
            int icent = -1;
            for ( int c = 0; c < NUM_CENTBINS; ++c ) {
                if ( centrality >= CENTBINS[c] && centrality < CENTBINS[c+1] ) {
                    icent = c;
                    break;
                }
            }
            NUM_LEAD_JETS_TOTAL[icent] += 1;
        }

        valid_sublead = false;
        for (size_t j = 0; j < dphi->size(); ++j) {
                // float deta_ = leading_jet_eta - sublead_jet_eta->at(j);
                // float dphi_ = leading_jet_phi - sublead_jet_phi->at(j);
                // if (dphi_ > M_PI) dphi_ -= 2 * M_PI;
                // if (dphi_ < -M_PI) dphi_ += 2 * M_PI;
                float deta_ = deta->at(j);
                float dphi_ = dphi->at(j);
                // if ( std::abs(deta_) < 0.8 ) { continue; }
                // if ( sublead_jet_pT->at(j) < subleadpT_min ) { continue; }
                h2_dphi_cent_all->Fill(std::abs(dphi_), centrality);
                valid_sublead = true;
        }
        if ( valid_sublead ) {
            int icent = -1;
            for ( int c = 0; c < NUM_CENTBINS; ++c ) {
                if ( centrality >= CENTBINS[c] && centrality < CENTBINS[c+1] ) {
                    icent = c;
                    break;
                }
            }
            NUM_LEAD_JETS_TOTAL_CUT[icent] += 1;
        }



    } // End of event loop



    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextFont(42);
    tex->SetTextSize(0.035);
    TLegend * leg;

    for (int icent = 0; icent < NUM_CENTBINS; ++icent) {
        c = new TCanvas("c","c", 1200, 800);
        gPad->SetLeftMargin(0.15);
        gPad->SetRightMargin(0.05);
        gPad->SetBottomMargin(0.15);
        gPad->SetTopMargin(0.05);
        leg = new TLegend(0.55, 0.65, 0.85, 0.85);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.035);

        h2_dphi_cent_all->GetXaxis()->SetRangeUser(0, TMath::Pi());
        h2_dphi_cent_all->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        auto h1_all = (TH1D*)h2_dphi_cent_all->ProjectionX( Form("h1_dphi_cent%d_all", icent), icent+1, icent+1 );
        h1_all->SetLineColor(COLORS[NUM_DETA_BINS+1]);
        h1_all->SetMarkerColor(COLORS[NUM_DETA_BINS+1]);
        h1_all->SetMarkerStyle(MARKERS[NUM_DETA_BINS+1]);
        h1_all->SetMarkerSize(MARKER_SIZE);
        h1_all->SetLineWidth(LINE_WIDTH);
        h1_all->GetYaxis()->SetTitle("#frac{1}{N_{lead}} #frac{dN}{d#Delta#phi}");
        h1_all->GetYaxis()->SetTitleOffset(1.5);
        h1_all->GetYaxis()->SetTitleSize(0.05);
        h1_all->GetXaxis()->SetTitleSize(0.05);
        h1_all->GetXaxis()->SetTitleOffset(1.2);
        h1_all->GetXaxis()->SetTitle("#Delta#phi");
        if ( NUM_LEAD_JETS_TOTAL_CUT[icent] > 0 ) {
            h1_all->Scale( 1.0 / (1.0*NUM_LEAD_JETS_TOTAL_CUT[icent]), "width" );
        } else {
            std::cerr << "Warning: No leading jets found for centrality bin " << icent << " and all subleading jets" << std::endl;
            continue;
        }
        h1_all->GetYaxis()->SetRangeUser(0, h1_all->GetMaximum()*1.5);
        h1_all->Draw("E");
        leg->AddEntry( h1_all, "No |#Delta#eta| cut", "lep" );

        h2_dphi_cent_full->GetXaxis()->SetRangeUser(0, TMath::Pi());
        h2_dphi_cent_full->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        auto h1_full = (TH1D*)h2_dphi_cent_full->ProjectionX( Form("h1_dphi_cent%d_full", icent), icent+1, icent+1 );
        h1_full->SetLineColor(COLORS[NUM_DETA_BINS]);
        h1_full->SetMarkerColor(COLORS[NUM_DETA_BINS]);
        h1_full->SetMarkerStyle(MARKERS[NUM_DETA_BINS]);
        h1_full->SetMarkerSize(MARKER_SIZE);
        h1_full->SetLineWidth(LINE_WIDTH);
        if ( NUM_LEAD_JETS_TOTAL[icent] > 0 ) {
            h1_full->Scale( 1.0 / (1.0*NUM_LEAD_JETS_TOTAL[icent]), "width" );
        }else {
            std::cerr << "Warning: No leading jets found for centrality bin " << icent << " and full deta" << std::endl;
            continue;
        }
        h1_full->Draw("E SAME");
        leg->AddEntry( h1_full, "|#Delta#eta| > 0.6", "lep" );

        leg->Draw("SAME");
        c->Update();
        float tx = 0.18;
        float ty = 0.88;
        for (const auto &tag : tags) {
            tex->DrawLatex(tx, ty, tag.c_str());
            ty -= 0.06;
        }
        tex->DrawLatex(0.18, 0.92, Form("Centrality: %d - %d %%", static_cast<int>(CENTBINS[icent]), static_cast<int>(CENTBINS[icent+1])));
        c->SaveAs( Form("dphi_cent%d.png", icent) );
        delete c;
        delete leg;
    } // End of centrality loop


    auto fout = TFile::Open(Form("xj_%d.root", runnumber), "RECREATE");
    for (int i = 0; i < NUM_DETA_BINS; ++i) {
        h2_dphi_cent[i]->Write();
        delete h2_dphi_cent[i];
    }
    fout->Close();
    
    // END -----------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
        gSystem->Exit(0);
    // END done -----------------------------------------------
}
