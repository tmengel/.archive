#include <TFile.h>
#include <TTree.h>
#include <TH1F.h>
#include <TProfile.h>
#include <TMath.h>

#include <iostream>
#include <vector>
#include <algorithm>
#include <cmath>
#include <limits>

#include "DijetCuts.h"

inline bool accept_dijet_pair(float jet_pt1, float jet_pt2, float jet_eta1, float jet_eta2)
{
    if (jet_pt1 < PT1_RANGE.first || jet_pt1 > PT1_RANGE.second) { return false; }
    if (jet_pt2 < PT2_MIN) { return false; }
    if (DO_DETA_CUT && std::abs(jet_eta1 - jet_eta2) < DETA_CUT) { return false; } // delta eta cut
    return true;
}


int TreeParse(int run = 54967)
{
    auto file = TFile::Open("/sphenix/tg/tg01/jets/dlis/data/v101/runs/TREE_DIJET_v10_1_492_2024p020_v007_gl10-00054967.root", "READ");
    if (!file || file->IsZombie()) {
        std::cerr << "Error opening file!" << std::endl;
        return -1;
    }

    auto t = dynamic_cast<TTree*>(file->Get("ttree"));
    if (!t) {
        std::cerr << "Error retrieving TTree!" << std::endl;
        file->Close();
        return -1;
    }
    
    int centrality, minbias;
    float mbd_vertex_z;
    vector<float> * jet_e_3_sub =0;
    vector<float> * jet_pt_3_sub = 0;
    vector<float> * jet_eta_3_sub = 0;
    vector<float> * jet_phi_3_sub = 0;
    t->SetBranchAddress("centrality", &centrality);
    t->SetBranchAddress("minbias", &minbias);
    t->SetBranchAddress("mbd_vertex_z", &mbd_vertex_z);
    t->SetBranchAddress("jet_e_3_sub", &jet_e_3_sub);
    t->SetBranchAddress("jet_pt_3_sub", &jet_pt_3_sub);
    t->SetBranchAddress("jet_eta_3_sub", &jet_eta_3_sub);
    t->SetBranchAddress("jet_phi_3_sub", &jet_phi_3_sub);
    int nentries = t->GetEntries();
    std::cout << "Run: " << run << ", Entries: " << nentries << std::endl;


    auto fout = new TFile(Form("%d.root", run), "RECREATE");
    TH1F * h_jet_pt1[nCENTBINS];
    TH1F * h_jet_pt2[nCENTBINS];
    TH1F * h_jet_eta[nCENTBINS];
    TH1F * h_jet_dphi[nCENTBINS];
    for (int i = 0; i < nCENTBINS; ++i)
    {
        h_jet_pt1[i] = new TH1F(Form("h_jet_pt1_cent%d", i), Form("Jet p_{T} 1, Centrality %.0f-%.0f%%", CENTBINS[i], CENTBINS[i+1]), 100, 0, 100.0);
        h_jet_pt2[i] = new TH1F(Form("h_jet_pt2_cent%d", i), Form("Jet p_{T} 2, Centrality %.0f-%.0f%%", CENTBINS[i], CENTBINS[i+1]), 100, 0, 100.0);
        h_jet_eta[i] = new TH1F(Form("h_jet_eta_cent%d", i), Form("Jet #eta, Centrality %.0f-%.0f%%", CENTBINS[i], CENTBINS[i+1]), 32, -1.5, 1.5);
        h_jet_dphi[i] = new TH1F(Form("h_jet_dphi_cent%d", i), Form("Jet #Delta#phi, Centrality %.0f-%.0f%%", CENTBINS[i], CENTBINS[i+1]), 32, 0, TMath::Pi());
    }

    TProfile * p_njets_vs_centrality = new TProfile("p_njets_vs_centrality", "p_njets_vs_centrality", nCENTBINS, CENTBINS);
    TH1F * h_nlead_jets = new TH1F("h_nlead_jets", "h_nlead_jets", nCENTBINS, CENTBINS);

    for (int i = 0; i < nentries; ++i)
    {
        t->GetEntry(i);
        if (i % 100000 == 0) {
            std::cout << "Processing event " << i << " / " << nentries << ", Centrality: " << centrality << ", Vertex Z: " << mbd_vertex_z << std::endl;
        }

        if (!accept_event(mbd_vertex_z, centrality, minbias)) {
            continue; // skip event if not accepted
        }


        int jet_pt1_idx = -1, jet_pt2_idx = -1;
        float jet_pt1 = -1.0, jet_eta1 = -99.0, jet_phi1 = -99.0;
        float jet_pt2 = -1.0, jet_eta2 = -99.0, jet_phi2 = -99.0;
        int naccepted_jets = 0;
        for (size_t j = 0; j < jet_pt_3_sub->size(); ++j)
        {
            float jet_pt = jet_pt_3_sub->at(j);
            float jet_eta = jet_eta_3_sub->at(j);
            float jet_phi = jet_phi_3_sub->at(j);
            float jet_e = jet_e_3_sub->at(j);
            
            if (!accept_jet(jet_pt, jet_e, jet_eta, mbd_vertex_z, JETR)) 
            {
                continue; // skip jet if not accepted
            }

            naccepted_jets++;
            
            if ( jet_pt > jet_pt1 ) 
            {
                // move previous lead jet to second place
                jet_pt2 = jet_pt1;
                jet_eta2 = jet_eta1;
                jet_phi2 = jet_phi1;
                jet_pt2_idx = jet_pt1_idx;

                jet_pt1 = jet_pt;
                jet_eta1 = jet_eta;
                jet_phi1 = jet_phi;
                jet_pt1_idx = j;
            }
            else if ( jet_pt > jet_pt2 ) 
            { 
                // update second jet
                jet_pt2 = jet_pt;
                jet_eta2 = jet_eta;
                jet_phi2 = jet_phi;
                jet_pt2_idx = j;
            }
        }

        p_njets_vs_centrality->Fill(centrality, 1.0 * naccepted_jets);
        
        if ( !accept_dijet_pair(jet_pt1, jet_pt2, jet_eta1, jet_eta2) )
        {
            // first check that the lead jet is within pt range
            if (jet_pt1 >= PT1_RANGE.first && jet_pt1 <= PT1_RANGE.second)
            {
                // count the lead jet
                h_nlead_jets->Fill(centrality, 1.0);
            }

            continue; // skip if dijet pair is not accepted
        }

        h_nlead_jets->Fill(centrality, 1.0);

        // fill histograms
        int this_cent_bin = h_nlead_jets->FindBin(centrality) - 1;

        h_jet_pt1[this_cent_bin]->Fill(jet_pt1);
        h_jet_pt2[this_cent_bin]->Fill(jet_pt2);

        h_jet_eta[this_cent_bin]->Fill(jet_eta1);
        h_jet_eta[this_cent_bin]->Fill(jet_eta2);
        
        h_jet_dphi[this_cent_bin]->Fill(dphi_wrap(jet_phi1, jet_phi2));

        // std::cout << "Event " << i << ": Jet 1 pT: " << jet_pt1 << ", Jet 2 pT: " << jet_pt2
        //           << ", Jet 1 eta: " << jet_eta1 << ", Jet 2 eta: " << jet_eta2
        //           << ", Delta phi: " << dphi_wrap(jet_phi1, jet_phi2) << std::endl;
    } // end of event loop

    // normalize the histograms
    int colors[] = {kBlack, kRed, kAzure-2, kMagenta+2};
    fout->cd();
    for (int i = 0; i < nCENTBINS; ++i)
    {
        if (h_nlead_jets->GetBinContent(i+1) > 0)
        {
            h_jet_pt1[i]->Scale(1.0 / h_nlead_jets->GetBinContent(i+1), "width");
            h_jet_pt2[i]->Scale(1.0 / h_nlead_jets->GetBinContent(i+1), "width");
            h_jet_eta[i]->Scale(1.0 / h_nlead_jets->GetBinContent(i+1) , "width");
            h_jet_dphi[i]->Scale(1.0 / h_nlead_jets->GetBinContent(i+1), "width");
        }
        h_jet_pt1[i]->GetXaxis()->SetTitle("p_{T,1} [GeV]");
        h_jet_pt2[i]->GetXaxis()->SetTitle("p_{T,2} [GeV]");
        h_jet_eta[i]->GetXaxis()->SetTitle("#eta");
        h_jet_dphi[i]->GetXaxis()->SetTitle("#Delta#phi [rad]");
        h_jet_pt1[i]->GetYaxis()->SetTitle("#frac{1}{N_{lead}} #frac{dN_{lead}}{dp_{T,1}}");
        h_jet_pt2[i]->GetYaxis()->SetTitle("#frac{1}{N_{lead}} #frac{dN_{sublead}}{dp_{T,2}}");
        h_jet_eta[i]->GetYaxis()->SetTitle("#frac{1}{N_{lead}} #frac{dN_{jet}}{d#eta}");
        h_jet_dphi[i]->GetYaxis()->SetTitle("#frac{1}{N_{lead}} #frac{dN_{pair}}{d#Delta#phi}");
        h_jet_pt1[i]->SetLineColor(colors[0]);
        h_jet_pt2[i]->SetLineColor(colors[1]);
        h_jet_eta[i]->SetLineColor(colors[2]);
        h_jet_dphi[i]->SetLineColor(colors[3]);
        h_jet_pt1[i]->Write();
        h_jet_pt2[i]->Write();
        h_jet_eta[i]->Write();
        h_jet_dphi[i]->Write();

    }
    p_njets_vs_centrality->GetXaxis()->SetTitle("Centrality [%]");
    p_njets_vs_centrality->GetYaxis()->SetTitle("#langle N_{jets} #rangle");
    p_njets_vs_centrality->SetLineColor(kBlack);
    p_njets_vs_centrality->Write();
    h_nlead_jets->GetXaxis()->SetTitle("Centrality [%]");
    h_nlead_jets->GetYaxis()->SetTitle("N_{lead jets}");
    h_nlead_jets->SetLineColor(kBlack);
    h_nlead_jets->Write();

    fout->Close();
    file->Close();
    
    std::cout << "Finished processing. Output written to " << fout->GetName() << std::endl;
    return 0;

}