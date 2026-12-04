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

double Yeild(double *x, double *par)
{
    double y0 = par[0];
    double v2 = par[1];
    return y0 * (1.0 + 2.0 * v2 * TMath::Cos(2.0 * x[0]));

}

double dYeild(double *x, double *par)
{
    double y0 = par[0];
    double v2 = par[1];
    return y0 * (-4.0 * v2 * TMath::Sin(2.0 * x[0]));
}

double Yeildv3(double *x, double *par)
{
    double y0 = par[0];
    double v2 = par[1];
    double v3 = par[2];
    return y0 * (1.0 + 2.0 * v2 * TMath::Cos(2.0 * x[0]) + 2.0 * v3 * TMath::Cos(3.0 * x[0]));

}

double dYeildv3(double *x, double *par)
{
    double y0 = par[0];
    double v2 = par[1];
    double v3 = par[2];
    return y0 * (-4.0 * v2 * TMath::Sin(2.0 * x[0]) - 6.0 * v3 * TMath::Sin(3.0 * x[0]));
}
// /sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_ana502_2024p022_v001_newcalib.root


void dPhiEtaCutsPlot( 
    const std::string &input_file = "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees/TREE_JET_v13_30_new_ProdA_2024-00000030_skim.root",
    const std::string &output_file = "dPhiEtaCutsSim_plots.root",
    const std::string &plotdir = "./",
    const bool use_newname = false
) 
{
    
    if (input_file.find("dan") != std::string::npos) {
        DataType_Tag = "HIJING+Pythia";
    } else   {     
       DataType_Tag = "Au+Au#kern[0.2]{#sqrt{s_{NN}}} = 200 GeV";
    }

    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);
    // OPEN and init -------------------------------------------
        std::cout << "dPhiEtaCuts: Starting with input file: " << input_file << std::endl;
        auto fin = TFile::Open(input_file.c_str(), "READ");
        if (!fin || !fin->IsOpen()) {
            std::cerr << "Error: Could not open input file: " << input_file << std::endl;
            exit(-1);
        }
        
        auto t = (TTree*)fin->Get("T");
        if (!t) {
            std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
            exit(-1);
        }
        
        int event_id, centrality;
        float zvrtx;
        float leading_jet_pT, leading_jet_eta, leading_jet_phi;
        std::vector<float> *sublead_jet_pT = 0;
        std::vector<float> *sublead_jet_eta = 0;
        std::vector<float> *sublead_jet_phi = 0;
        std::vector<float> *deta = 0;
        std::vector<float> *dphi = 0;
        std::vector<float> *xj = 0;
        
        t->SetBranchAddress("event_id", &event_id);
        t->SetBranchAddress("zvrtx", &zvrtx);
        t->SetBranchAddress("centrality", &centrality);
        t->SetBranchAddress("leading_jet_pT", &leading_jet_pT);
        t->SetBranchAddress("leading_jet_eta", &leading_jet_eta);
        t->SetBranchAddress("leading_jet_phi", &leading_jet_phi);
        if (use_newname) {
            t->SetBranchAddress("sublead_jets_pT", &sublead_jet_pT);
            t->SetBranchAddress("sublead_jets_eta", &sublead_jet_eta);
            t->SetBranchAddress("sublead_jets_phi", &sublead_jet_phi);
        } else {
            t->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
            t->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
            t->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
        }
        // t->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
        // t->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
        // t->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
        t->SetBranchAddress("deta", &deta);
        t->SetBranchAddress("dphi", &dphi);
        t->SetBranchAddress("xj", &xj);
        
        int nentries = t->GetEntries();
        std::cout << "Number of entries in tree T: " << nentries << std::endl;

    // TTree Init done ------------------------------------------------
      
    std::cout << "dPhiEtaCuts: Processing input file..." << std::endl;
    const float CENTBINS[] = {0, 10, 30, 50, 90};
    const int N_CENTBINS = sizeof(CENTBINS) / sizeof(CENTBINS[0]) - 1;

    const int N_DPHIBINS = 32;
    float DPHIBINS[N_DPHIBINS + 1];
    for (int i = 0; i <= N_DPHIBINS; ++i) {
        DPHIBINS[i] = 0.0+ i * (TMath::Pi() / N_DPHIBINS);
    }

    const int N_PHIBINS = 32;
    float PHIBINS[N_PHIBINS + 1];
    for (int i = 0; i <= N_PHIBINS; ++i) {
        PHIBINS[i] = -TMath::Pi() + i * (2.0 * TMath::Pi() / N_PHIBINS);
    }

    
    const float PTBINS[] = { 8.4, 10.1, 12.1, 14.5, 17.4, 20.9, 25.0, 30.0, 36.0, 43.2, 51.8 }; 
    const int nPTBINS = sizeof(PTBINS) / sizeof(PTBINS[0]) - 1;


    TH2F * h2_dphi_cent = new TH2F("h2_dphi_cent", "h2_dphi_cent", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    TH2F * h2_dphi_cent_eta08 = new TH2F("h2_dphi_cent_eta08", "h2_dphi_cent_eta08", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
    TH2F * h2_phi_cent = new TH2F("h2_phi_cent", "h2_phi_cent", N_PHIBINS, PHIBINS, N_CENTBINS, CENTBINS);
    TH1F * h1_cents = new TH1F("h1_cents", "h1_cents", N_CENTBINS, CENTBINS);
    TH2F * h2_pt1_cent = new TH2F("h2_pt1_cent", "h2_pt1_cent", nPTBINS, PTBINS, N_CENTBINS, CENTBINS);
    TH2F * h2_pt2_cent = new TH2F("h2_pt2_cent", "h2_pt2_cent", nPTBINS, PTBINS, N_CENTBINS, CENTBINS);

    float NEVENTS[N_CENTBINS] = {0};
    float NPAIRS[N_CENTBINS] = {0};
    float NEVENTS_eta08[N_CENTBINS] = {0};
    // TTree processing -------------------------------------

    bool do_exclusive = false; // Set to true for exclusive cuts, false for inclusive cuts
    std::cout << "Starting event loop..." << std::endl;
    int fakes = 0;
    const float LEAD_PT_MIN = 25;
    const float LEAD_PT_MAX = 30;
    const float SUBLEAD_PT_MIN = 8.4;
    for (int i = 0; i < nentries; ++i) 
    {

        if (i % 10000 == 0) 
        {
            std::cout << "Processing entry " << i << " of " << nentries << std::endl;
        }

        t->GetEntry(i);
        if (centrality < 0 || centrality >= CENTBINS[N_CENTBINS]) 
        {
            continue; // Skip events with invalid centrality
        }

        int cent_bin = h1_cents->FindBin(centrality) - 1;
        h1_cents->Fill(centrality);
        if (cent_bin < 0 || cent_bin >= N_CENTBINS)
        {
            continue; // Skip events with out-of-range centrality
        }


        if( leading_jet_pT < LEAD_PT_MIN || leading_jet_pT > LEAD_PT_MAX )
        {
            continue; // Skip events with leading jet pT outside the desired range
        }

        h2_phi_cent->Fill(leading_jet_phi, centrality);
        h2_pt1_cent->Fill(leading_jet_pT, centrality);
        NEVENTS[cent_bin] += 1.0;

        float leading_sublead_jet_pT = -1;
        float leading_sublead_jet_eta = -1;
        float leading_sublead_jet_phi = -1;
        for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
        {
            if (sublead_jet_pT->at(ijet) > leading_sublead_jet_pT) 
            {
                leading_sublead_jet_pT = sublead_jet_pT->at(ijet);
                leading_sublead_jet_eta = sublead_jet_eta->at(ijet);
                leading_sublead_jet_phi = sublead_jet_phi->at(ijet);
            }
        }

        if (leading_sublead_jet_pT < SUBLEAD_PT_MIN)
        { // Skip events with leading subleading jet pT below threshold
            continue;
        }

        if (do_exclusive)
        {
            float deta_value = leading_sublead_jet_eta - leading_jet_eta;
            float dphi_value = leading_sublead_jet_phi - leading_jet_phi;
            if (dphi_value > TMath::Pi()) 
            { 
                dphi_value -= 2 * TMath::Pi(); 
            }
            if (dphi_value < -TMath::Pi()) 
            { 
                dphi_value += 2 * TMath::Pi(); 
            }
            dphi_value = fabs(dphi_value); // Use absolute value of dphi

            NPAIRS[cent_bin] += 1.0;
            h2_dphi_cent->Fill(dphi_value, centrality);
            h2_pt2_cent->Fill(leading_sublead_jet_pT, centrality);
            if (fabs(deta_value) > 0.8)
            {
                NEVENTS_eta08[cent_bin] += 1.0;
                h2_dphi_cent_eta08->Fill(dphi_value, centrality);
            }
        
        }
        else
        {            
            for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
            {
                if (sublead_jet_pT->at(ijet) < SUBLEAD_PT_MIN)
                {
                    continue; // Skip subleading jets below pT threshold
                }
                float deta_value = sublead_jet_eta->at(ijet) - leading_jet_eta;
                float dphi_value = sublead_jet_phi->at(ijet) - leading_jet_phi;
                if (dphi_value > TMath::Pi()) 
                { 
                    dphi_value -= 2 * TMath::Pi(); 
                }
                if (dphi_value < -TMath::Pi()) 
                { 
                    dphi_value += 2 * TMath::Pi(); 
                }

                dphi_value = fabs(dphi_value);

                NPAIRS[cent_bin] += 1.0;
                h2_dphi_cent->Fill(dphi_value, centrality);
                            h2_pt2_cent->Fill(leading_sublead_jet_pT, centrality);

                if (fabs(deta_value) > 0.8)
                {
                    NEVENTS_eta08[cent_bin] += 1.0;
                    h2_dphi_cent_eta08->Fill(dphi_value, centrality);
                }
            }
        }
        
    } // End of event loop

    for (int icent = 0; icent < N_CENTBINS; ++icent)
    {
        std::cout << "Centrality bin " << icent << " (" << CENTBINS[icent] << "-" << CENTBINS[icent+1] << "%): "
                  << "NEVENTS = " << NEVENTS[icent] 
                  << ", NPAIRS = " << NPAIRS[icent]
                  << ", NEVENTS(|deta|>0.8) = " << NEVENTS_eta08[icent]
                  << std::endl;
    }

    TCanvas * c;
    gStyle->SetOptStat(0);
    gStyle->SetOptFit(0);
    gStyle->SetOptTitle(0);

    TLatex * tex = new TLatex();
    tex->SetNDC();
    tex->SetTextSize(0.035);
    TLegend * leg;
    auto fout = TFile::Open(output_file.c_str(), "RECREATE");
    fout->cd();


    const float YI = 0.8;
    const float YF = 2.5;
    const float SI = (7.0/8.0)*TMath::Pi();
    const float SF = TMath::Pi();

    for (int icent = 0; icent < N_CENTBINS; ++icent)
    {
        c = new TCanvas(Form("c_cent%d", icent), Form("c_cent%d", icent), 800, 800);
        gPad->SetLeftMargin(0.2);
        gPad->SetRightMargin(0.05);
        gPad->SetBottomMargin(0.2);
        gPad->SetTopMargin(0.05);
        gPad->SetTicks(1);
        
        leg = new TLegend(0.25, 0.5, 0.45, 0.68);
        leg->SetFillStyle(0);
        leg->SetFillColor(0);
        leg->SetBorderSize(0);
        leg->SetTextSize(0.035);
        leg->SetTextFont(42);

        
        
        h2_dphi_cent->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        auto h1_dphi = (TH1F*)h2_dphi_cent->ProjectionX(Form("h1_dphi_cent%d", icent), icent+1, icent+1);
        h1_dphi->SetLineColor(kBlack);
        h1_dphi->SetLineWidth(LINE_WIDTH);
        h1_dphi->SetMarkerStyle(MARKERS[0]);
        h1_dphi->SetMarkerSize(MARKER_SIZE);
        h1_dphi->SetMarkerColor(COLORS[0]);
        h1_dphi->GetXaxis()->SetTitle("#Delta#phi");
        h1_dphi->Scale(1.0 / NEVENTS[icent], "width");
        h1_dphi->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
        h1_dphi->GetYaxis()->SetTitleOffset(1.8);
        h1_dphi->GetYaxis()->SetTitleSize(0.04);
        h1_dphi->GetXaxis()->SetTitleOffset(1.1);
        h1_dphi->GetXaxis()->SetTitleSize(0.05);
        float max_y = h1_dphi->GetMaximum() * 1.5;
        float min_y = 0.0;
        if(icent == 0)
        {
            max_y = h1_dphi->GetMaximum() * 2.7;
        }
        if(icent == 2)
        {
            max_y = h1_dphi->GetMaximum() * 1.5;
        }
        max_y = 0.55;
        h1_dphi->GetYaxis()->SetRangeUser(min_y, max_y);

        h1_dphi->Draw("PE");
        leg->AddEntry(h1_dphi, Form("|#Delta#eta| > 0.0"), "lep");

        h2_dphi_cent_eta08->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
        auto h1_dphi_eta08 = (TH1F*)h2_dphi_cent_eta08->ProjectionX(Form("h1_dphi_cent%d_eta08", icent), icent+1, icent+1);
        // h1_dphi_eta08->SetLineColor(COLORS[2]);
        // h1_dphi_eta08->SetLineWidth(LINE_WIDTH);
        // h1_dphi_eta08->SetMarkerStyle(MARKERS[2]);
        // h1_dphi_eta08->SetMarkerSize(MARKER_SIZE);
        // h1_dphi_eta08->SetMarkerColor(COLORS[2]);
        // h1_dphi_eta08->Scale(1.0 / NEVENTS[icent], "width");
        // h1_dphi_eta08->GetXaxis()->SetTitle("#Delta#phi");
        // h1_dphi_eta08->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
        // h1_dphi_eta08->GetYaxis()->SetTitleOffset(1.8);
        // h1_dphi_eta08->GetYaxis()->SetTitleSize(0.04);
        // h1_dphi_eta08->GetXaxis()->SetTitleOffset(1.1);
        // h1_dphi_eta08->GetXaxis()->SetTitleSize(0.05);
        // h1_dphi_eta08->GetYaxis()->SetRangeUser(min_y, max_y);

        

        float dX = h1_dphi->GetXaxis()->GetBinWidth(1);
        float x0 = h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(YI));
        int bin14 = h1_dphi->GetXaxis()->FindBin(YF);
        float x1 = h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(YF));
        dX = (x1-x0);
        float y0 = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(0.8), h1_dphi->GetXaxis()->FindBin(YF));
        float y0_eta08 = h1_dphi_eta08->Integral(h1_dphi_eta08->GetXaxis()->FindBin(0.8), h1_dphi_eta08->GetXaxis()->FindBin(YF));
        auto h1_dphi_eta08_scaled = (TH1F*)h1_dphi_eta08->Clone("h1_dphi_eta06_scaled");
        h1_dphi_eta08_scaled->Scale(y0 / y0_eta08);
        h1_dphi_eta08_scaled->SetLineColor(COLORS[2]);
        h1_dphi_eta08_scaled->SetLineWidth(LINE_WIDTH);
        h1_dphi_eta08_scaled->SetMarkerStyle(kFullCircle);
        h1_dphi_eta08_scaled->SetMarkerSize(MARKER_SIZE);
        h1_dphi_eta08_scaled->SetMarkerColor(COLORS[2]);
        h1_dphi_eta08_scaled->GetXaxis()->SetTitle("#Delta#phi");
        h1_dphi_eta08_scaled->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
        h1_dphi_eta08_scaled->GetYaxis()->SetTitleOffset(2.2);
        h1_dphi_eta08_scaled->GetYaxis()->SetTitleSize(0.04);
        h1_dphi_eta08_scaled->GetXaxis()->SetTitleOffset(1.1);
        h1_dphi_eta08_scaled->GetXaxis()->SetTitleSize(0.05);
        h1_dphi_eta08_scaled->GetYaxis()->SetRangeUser(min_y, max_y);

        h1_dphi_eta08_scaled->Draw("PEsame");


        leg->AddEntry(h1_dphi_eta08_scaled, Form("|#Delta#eta| > 0.8"), "lep");

 // shade the "signal" region between 3/4pi and pi
        TBox * boxs = new TBox(SI, 0, SF, max_y);
        boxs->SetFillColorAlpha(COLORS[1], 0.1);
        boxs->SetLineColor(COLORS[1]);
        boxs->SetLineWidth(LINE_WIDTH);
        boxs->Draw("same");
       

        // show the ZYAM for no deta cut
        float y0_dphi = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.4),"width")/(h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(1.4)) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(1.0)));
        std::cout << "y0_dphi: " << y0_dphi << std::endl;
        TBox * box = new TBox(1.0, 0, 1.4, y0_dphi);
        box->SetFillColorAlpha(COLORS[0], 0.3);
        box->SetLineColor(COLORS[0]);
        box->SetLineWidth(LINE_WIDTH);
        box->Draw("same");

        TLine * line = new TLine(0, y0_dphi, TMath::Pi(), y0_dphi);
        line->SetLineColor(COLORS[0]);
        line->SetLineWidth(LINE_WIDTH);
        line->SetLineStyle(2);
        line->Draw("same");
        // // unsubtracted signal in signal region
        auto h1_dphi_signal = (TH1F*)h1_dphi->Clone("h1_dphi_signal");
        h1_dphi_signal->GetXaxis()->SetRangeUser(SI, SF);

        auto h1_dphi_signal_subzyam = (TH1F*)h1_dphi_signal->Clone("h1_dphi_signal_subzyam");
        for (int ibin = 1; ibin <= h1_dphi_signal->GetNbinsX(); ++ibin)
        {
            float content = h1_dphi_signal->GetBinContent(ibin);
            float error = h1_dphi_signal->GetBinError(ibin);
            h1_dphi_signal_subzyam->SetBinContent(ibin, content - y0_dphi * dX);
            h1_dphi_signal_subzyam->SetBinError(ibin, error);
        }

        float sig_unsub = h1_dphi_signal->Integral(h1_dphi_signal->GetXaxis()->FindBin(SI), h1_dphi_signal->GetXaxis()->FindBin(SF));
        float sig_zyamsubbed = h1_dphi_signal_subzyam->Integral(h1_dphi_signal_subzyam->GetXaxis()->FindBin(SI), h1_dphi_signal_subzyam->GetXaxis()->FindBin(SF));

        // float sig_unsub = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(SI), h1_dphi->GetXaxis()->FindBin(SF), "width") * (h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(SF)) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(SI)));
        // std::cout << "sig_unsub: " << sig_unsub << std::endl;
        // leg->AddEntry(box, Form("ZYAM , Sig = %.2f", sig_unsub), "f");
        
        // float sig_zyam_sub = y0_dphi * (h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(SF)) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(SI)));
        std::cout << "sig_unsub: " << sig_unsub << ", sig_zyam_sub: " << sig_zyamsubbed << std::endl;
        // leg->AddEntry(line, Form("Flat Bkg, Sig = %.2f", sig_zyamsubbed), "l");

        TF1 * f1 = new TF1("f1", Yeild, 0, 2.5, 2);
        f1->SetParNames("Y0", "v2");
        f1->SetLineStyle(1);
        f1->SetParameter(0, y0_dphi);
        h1_dphi_eta08_scaled->Fit(f1, "QNR", "", 0, 2.5);
        f1->SetLineColor(COLORS[2]);
        f1->SetLineWidth(LINE_WIDTH);
        // f1->Draw("same");
        TF1 * f1_extended = new TF1("f1_extended", Yeild, 0, TMath::Pi(), 2);
        f1_extended->SetParameters(f1->GetParameter(0), f1->GetParameter(1));
        f1_extended->SetLineStyle(2);
        f1_extended->SetLineColor(COLORS[2]);
        f1_extended->SetLineWidth(LINE_WIDTH);
        // f1_extended->Draw("same");
        float sig_v2_sub = f1_extended->Integral(f1_extended->GetXaxis()->FindBin(SI), f1_extended->GetXaxis()->FindBin(SF))* (f1_extended->GetXaxis()->GetBinUpEdge(f1_extended->GetXaxis()->FindBin(SF)) - f1_extended->GetXaxis()->GetBinLowEdge(f1_extended->GetXaxis()->FindBin(SI)));
        std::cout << "sig_v2_sub: " << sig_v2_sub << std::endl;
        // leg->AddEntry(f1_extended, Form("Inclusive |#Delta#eta| < 0.8, Bkg w/ v_{2}, Sig = %.2f", sig_unsub - sig_v2_sub), "l");

        // fit now 06 to Yeildv3 function from 0 to 2 
        TF1 * f1_v3 = new TF1("f1_v3", Yeildv3, 0, 2.5, 3);
        f1_v3->SetParNames("Y0", "v2", "v3");
        f1_v3->SetLineStyle(1);
        f1_v3->SetParameter(0, y0_dphi);
        f1_v3->SetParameter(1, f1->GetParameter(1));
        h1_dphi_eta08_scaled->Fit(f1_v3, "QNR", "", 0, 2.5);
        f1_v3->SetLineColor(COLORS[3]);
        f1_v3->SetLineWidth(LINE_WIDTH);
        f1_v3->Draw("same");
        // leg->AddEntry(f1_v3, Form("|#Delta#eta| > 0.8, Y0 = %.2f, v2 = %.2f, v3 = %.2f", f1_v3->GetParameter(0), f1_v3->GetParameter(1), f1_v3->GetParameter(2)), "l");
        TF1 * f1_v3_extended = new TF1("f1_v3_extended", Yeildv3, 0, TMath::Pi(), 3);
        f1_v3_extended->SetParameters(f1_v3->GetParameter(0), f1_v3->GetParameter(1), f1_v3->GetParameter(2));
        f1_v3_extended->SetLineStyle(2);
        f1_v3_extended->SetLineColor(COLORS[3]);
        f1_v3_extended->SetLineWidth(LINE_WIDTH);
        f1_v3_extended->Draw("same");

        float sig_v3_sub = f1_v3_extended->Integral(f1_v3_extended->GetXaxis()->FindBin(SI), f1_v3_extended->GetXaxis()->FindBin(SF)) * (f1_v3_extended->GetXaxis()->GetBinUpEdge(f1_v3_extended->GetXaxis()->FindBin(SF)) - f1_v3_extended->GetXaxis()->GetBinLowEdge(f1_v3_extended->GetXaxis()->FindBin(SI)));
        // leg->AddEntry(f1_v3_extended, Form("Bkg |#Delta#eta| < 0.8, Sig = %.2f", sig_unsub - sig_v3_sub), "l");
        leg->AddEntry(f1_v3_extended, Form("fit: v_{2,2} = %.2f #pm %.2f, v_{3,2} = %.2f #pm %.2f", f1_v3->GetParameter(1), f1_v3->GetParError(1), f1_v3->GetParameter(2), f1_v3->GetParError(2)), "l");

        leg->Draw("same");

        

        tex->DrawLatex(0.25, 0.9, sPHENIX_Tag.c_str());
        tex->DrawLatex(0.25, 0.85, DataType_Tag.c_str());
        tex->DrawLatex(0.25, 0.8, Form("%.0f #leq p_{T1} < %.0f GeV", LEAD_PT_MIN, LEAD_PT_MAX));
        // tex->DrawLatex(0.2, 0.75, "p_{T2} #geq 10 GeV (Inclusive, only unmatched)");
        std::string subtag = do_exclusive ? Form("p_{T2} #geq %.0f GeV", SUBLEAD_PT_MIN) : Form("p_{T2} #geq %.0f GeV (Inclusive)", SUBLEAD_PT_MIN);
        tex->DrawLatex(0.25, 0.75, subtag.c_str());
        tex->DrawLatex(0.25, 0.7, Form("%d-%d%%", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        c->SaveAs(Form("%s/dPhi_Cent%d-%d.png", plotdir.c_str(), (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        c->SaveAs(Form("%s/dPhi_Cent%d-%d.pdf",  plotdir.c_str(), (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        
        fout->cd();
        h1_dphi->SetName(Form("h1_dphi_cent%d_deta0", icent));
        h1_dphi->GetXaxis()->SetTitle("#Delta#phi");
        h1_dphi->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
        h1_dphi_eta08->GetXaxis()->SetTitle("#Delta#phi");
        h1_dphi_eta08->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
        h1_dphi_eta08->SetName(Form("h1_dphi_cent%d_deta08", icent));
        h1_dphi->Write();
        h1_dphi_eta08->Write();
     
        c->Write();
        delete c;
        delete leg;
    }
 

    
    fout->cd();
    h2_dphi_cent->SetName("h2_dphi_eta0");
    h2_dphi_cent->GetXaxis()->SetTitle("#Delta#phi");
    h2_dphi_cent->GetYaxis()->SetTitle("Centrality [%]");
    h2_dphi_cent_eta08->GetXaxis()->SetTitle("#Delta#phi");
    h2_dphi_cent_eta08->SetName("h2_dphi_eta08");
    h2_dphi_cent->Write();
    h2_dphi_cent_eta08->Write();
    h2_pt1_cent->Write();
    h2_pt2_cent->Write();

    fout->Close();

    std::cout << "Finished processing " << nentries << " entries." << std::endl;
  
    // END ---------------------------------------------------------
        fin->Close();
        std::cout << "PlotTrees: Finished processing input file." << std::endl;
       
        return;
    // END done ----------------------------------------------------

}


void dPhiEtaCutsSim()
{
    std::vector<std::string> input_files = {
        "/sphenix/user/tmengel/AuAu-Dijets/new-jetsub/datav4/dans_sim_trees/TREE_JET_v13_30_new_ProdA_2024-00000030_skim.root",
        "/sphenix/user/tmengel/AuAu-Dijets/condor_skim/datav5/2024_2035.root",
        "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_ana502_2024p022_v001_newcalib.root",
        "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_newcalib.root",
        "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/rootfiles/jet15_new_newcdbtag_v007_oldcalib.root"
    };
    std::string outdir= "/sphenix/user/tmengel/AuAu-Dijets/calibcomp/dPhi";
    std::vector<std::string> outdirs =
    {
        outdir + "/Sim_ProdA_2024-jet30",
        outdir + "/Data_newcdbtag_v007_oldcalib_2024_2035",
        outdir + "/Data_ana502_2024p022_v001_newcalib",
        outdir + "/Data_newcdbtag_v007_newcalib",
        outdir + "/Data_newcdbtag_v007_oldcalib"
    };

    
    for (size_t i = 0; i < input_files.size(); ++i)
    {
        std::cout << "----------------------------------------\n\n" << std::endl;

        std::string input_file = input_files[i];
        std::string output_file = outdirs[i] + "/dPhiEtaCuts.root";
        gSystem->Exec(Form("mkdir -p %s", outdirs[i].c_str()));
        std::string plotdir = outdirs[i] + "/plots";
        gSystem->Exec(Form("mkdir -p %s", plotdir.c_str()));
        std::cout << "Processing file: " << input_file << std::endl;
        std::cout << "Output file: " << output_file << std::endl;
        std::cout << "Plot dir: " << plotdir << std::endl;
        if (i > 1){
            // new names
            dPhiEtaCutsPlot(input_file, output_file, plotdir, true);
        }
        else
        {
            dPhiEtaCutsPlot(input_file, output_file, plotdir, false);
        }
        // dPhiEtaCutsPlot(input_file, output_file, plotdir);
    }
    gSystem->Exit(0);
    
}
// {
    

//     // OPEN and init -------------------------------------------
//         std::cout << "dPhiEtaCuts: Starting with input file: " << input_file << std::endl;
//         auto fin = TFile::Open(input_file.c_str(), "READ");
//         if (!fin || !fin->IsOpen()) {
//             std::cerr << "Error: Could not open input file: " << input_file << std::endl;
//             exit(-1);
//         }
        
//         auto t = (TTree*)fin->Get("T");
//         if (!t) {
//             std::cerr << "Error: Could not find tree 'T' in the input file." << std::endl;
//             exit(-1);
//         }
        
//         int event_id, centrality;
//         float zvrtx;
//         float leading_jet_pT, leading_jet_eta, leading_jet_phi;
//         // float leading_jet_pT_truth, leading_jet_eta_truth, leading_jet_phi_truth;
//         std::vector<float> *sublead_jet_pT = 0;
//         std::vector<float> *sublead_jet_eta = 0;
//         std::vector<float> *sublead_jet_phi = 0;
//         // std::vector<float> *sublead_jet_pT_truth = 0;
//         // std::vector<float> *sublead_jet_eta_truth = 0;
//         // std::vector<float> *sublead_jet_phi_truth = 0;
//         std::vector<float> *deta = 0;
//         std::vector<float> *dphi = 0;
//         std::vector<float> *xj = 0;
        
//         t->SetBranchAddress("event_id", &event_id);
//         t->SetBranchAddress("zvrtx", &zvrtx);
//         t->SetBranchAddress("centrality", &centrality);
//         t->SetBranchAddress("leading_jet_pT", &leading_jet_pT);
//         t->SetBranchAddress("leading_jet_eta", &leading_jet_eta);
//         t->SetBranchAddress("leading_jet_phi", &leading_jet_phi);
//         t->SetBranchAddress("sublead_jet_pT", &sublead_jet_pT);
//         t->SetBranchAddress("sublead_jet_eta", &sublead_jet_eta);
//         t->SetBranchAddress("sublead_jet_phi", &sublead_jet_phi);
//         t->SetBranchAddress("deta", &deta);
//         t->SetBranchAddress("dphi", &dphi);
//         t->SetBranchAddress("xj", &xj);
        
//         int nentries = t->GetEntries();
//         std::cout << "Number of entries in tree T: " << nentries << std::endl;

//     // TTree Init done ------------------------------------------------
      
//     std::cout << "dPhiEtaCuts: Processing input file..." << std::endl;
//     const float CENTBINS[] = {0, 10, 30, 60};
//     const int N_CENTBINS = sizeof(CENTBINS) / sizeof(CENTBINS[0]) - 1;

//     const int N_DPHIBINS = 32;
//     float DPHIBINS[N_DPHIBINS + 1];
//     for (int i = 0; i <= N_DPHIBINS; ++i) {
//         DPHIBINS[i] = 0.0+ i * (TMath::Pi() / N_DPHIBINS);
//     }


//     TH2F * h2_dphi_cent = new TH2F("h2_dphi_cent", "h2_dphi_cent", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
//     TH2F * h2_dphi_cent_eta06 = new TH2F("h2_dphi_cent_eta06", "h2_dphi_cent_eta06", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
//     TH2F * h2_dphi_cent_eta08 = new TH2F("h2_dphi_cent_eta08", "h2_dphi_cent_eta08", N_DPHIBINS, DPHIBINS, N_CENTBINS, CENTBINS);
//     float NEVENTS[N_CENTBINS] = {0};
//     float NPAIRS[N_CENTBINS] = {0};
//     float NEVENTS_eta06[N_CENTBINS] = {0};
//     float NEVENTS_eta08[N_CENTBINS] = {0};
//     // TTree processing -------------------------------------

//     bool do_exclusive = false; // Set to true for exclusive cuts, false for inclusive cuts
//     std::cout << "Starting event loop..." << std::endl;
//     for (int i = 0; i < nentries; ++i) 
//     {

//         if (i % 10000 == 0) 
//         {
//             std::cout << "Processing entry " << i << " of " << nentries << std::endl;
//         }

//         t->GetEntry(i);
//         if (centrality < 0 || centrality >= CENTBINS[N_CENTBINS]) {
//             continue; // Skip events with invalid centrality
//         }
//         int cent_bin = -1;
//         for (int ibin = 0; ibin < N_CENTBINS; ++ibin)
//         {
//             if (centrality >= CENTBINS[ibin] && centrality < CENTBINS[ibin + 1])
//             {
//                 cent_bin = ibin;
//                 break;
//             }
//         }

//         NEVENTS[cent_bin] += 1.0;

//         float leading_sublead_jet_pT = -1;
//         float leading_sublead_jet_eta = -1;
//         float leading_sublead_jet_phi = -1;
//         for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
//         {
//             if (sublead_jet_pT->at(ijet) > leading_sublead_jet_pT) 
//             {
//                 leading_sublead_jet_pT = sublead_jet_pT->at(ijet);
//                 leading_sublead_jet_eta = sublead_jet_eta->at(ijet);
//                 leading_sublead_jet_phi = sublead_jet_phi->at(ijet);
//             }
//         }

//         if (leading_sublead_jet_pT < 10)
//         { // Skip events with leading subleading jet pT below threshold
//             continue;
//         }

//         if (do_exclusive)
//         {
//             float deta_value = leading_sublead_jet_eta - leading_jet_eta;
//             float dphi_value = leading_sublead_jet_phi - leading_jet_phi;
//             if (dphi_value > TMath::Pi()) 
//             { 
//                 dphi_value -= 2 * TMath::Pi(); 
//             }
//             if (dphi_value < -TMath::Pi()) 
//             { 
//                 dphi_value += 2 * TMath::Pi(); 
//             }
//             dphi_value = fabs(dphi_value); // Use absolute value of dphi

//             NPAIRS[cent_bin] += 1.0;
//             h2_dphi_cent->Fill(dphi_value, centrality);

//             if (fabs(deta_value) > 0.6)
//             {
//                 NEVENTS_eta06[cent_bin] += 1.0;
//                 h2_dphi_cent_eta06->Fill(dphi_value, centrality);
//             }
//             if (fabs(deta_value) > 0.8)
//             {
//                 NEVENTS_eta08[cent_bin] += 1.0;
//                 h2_dphi_cent_eta08->Fill(dphi_value, centrality);
//             }
        
//         }
//         else
//         {            
//             for (unsigned int ijet = 0; ijet < sublead_jet_pT->size(); ++ijet)
//             {
//                 if (sublead_jet_pT->at(ijet) < 10.0) 
//                 {
//                     continue; // Skip subleading jets below pT threshold
//                 }
//                 float deta_value = sublead_jet_eta->at(ijet) - leading_jet_eta;
//                 float dphi_value = sublead_jet_phi->at(ijet) - leading_jet_phi;
//                 if (dphi_value > TMath::Pi()) 
//                 { 
//                     dphi_value -= 2 * TMath::Pi(); 
//                 }
//                 if (dphi_value < -TMath::Pi()) 
//                 { 
//                     dphi_value += 2 * TMath::Pi(); 
//                 }
//                 dphi_value = fabs(dphi_value);

//                 NPAIRS[cent_bin] += 1.0;
//                 h2_dphi_cent->Fill(dphi_value, centrality);

//                 if (fabs(deta_value) > 0.6)
//                 {
//                 NEVENTS_eta06[cent_bin] += 1.0;
//                     h2_dphi_cent_eta06->Fill(dphi_value, centrality);
//                 }
//                 if (fabs(deta_value) > 0.8)
//                 {
//                     NEVENTS_eta08[cent_bin] += 1.0;
//                     h2_dphi_cent_eta08->Fill(dphi_value, centrality);
//                 }
//             }
//         }
        
//     } // End of event loop

//     TH1F * h1_dphi_zyam_subbed[N_CENTBINS];
//     TH1F * h1_dphi_v2_subbed[N_CENTBINS];
//     TH1F * h1_dphi_v3_subbed[N_CENTBINS];
//     for (int icent = 0; icent < N_CENTBINS; ++icent)
//     {
//         h2_dphi_cent->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi = (TH1F*)h2_dphi_cent->ProjectionX(Form("h1_dphi_cent%d", icent), icent+1, icent+1);
//         h2_dphi_cent_eta06->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi_eta06 = (TH1F*)h2_dphi_cent_eta06->ProjectionX(Form("h1_dphi_cent%d_eta06", icent), icent+1, icent+1);

//         float y0 = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.5));
//         float y0_eta06 = h1_dphi_eta06->Integral(h1_dphi_eta06->GetXaxis()->FindBin(1.0), h1_dphi_eta06->GetXaxis()->FindBin(1.5));
//         auto h1_dphi_eta06_scaled = (TH1F*)h1_dphi_eta06->Clone("h1_dphi_eta06_scaled");
//         h1_dphi_eta06_scaled->Scale(y0 / y0_eta06);

//         auto h1_dphi_zyamsub = (TH1F*)h1_dphi->Clone("h1_dphi_sub");
//         auto h1_dphi_v2sub = (TH1F*)h1_dphi->Clone("h1_dphi_v2sub");
//         auto h1_dphi_v3sub = (TH1F*)h1_dphi->Clone("h1_dphi_v3sub");



//     }

//     TCanvas * c;
//     gStyle->SetOptStat(0);
//     gStyle->SetOptFit(0);
//     gStyle->SetOptTitle(0);

//     TLatex * tex = new TLatex();
//     tex->SetNDC();
//     tex->SetTextFont(42);
//     tex->SetTextSize(0.035);
//     TLegend * leg;
//     auto fout = TFile::Open("dPhiEtaCuts_output.root", "RECREATE");
//     for (int icent = 0; icent < N_CENTBINS; ++icent)
//     {
//         c = new TCanvas(Form("c_cent%d", icent), Form("c_cent%d", icent), 800, 800);
//         gPad->SetLeftMargin(0.15);
//         gPad->SetRightMargin(0.05);
//         gPad->SetBottomMargin(0.15);
//         gPad->SetTopMargin(0.05);
//         gPad->SetTicks(1);
//         // gPad->SetLogy();
        
//         TLegend * leg = new TLegend(0.18, 0.50, 0.45, 0.68);
//         leg->SetFillStyle(0);
//         leg->SetFillColor(0);
//         leg->SetBorderSize(0);
//         // leg->SetTextFont(42);
        
//         h2_dphi_cent->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi = (TH1F*)h2_dphi_cent->ProjectionX(Form("h1_dphi_cent%d", icent), icent+1, icent+1);
//         h1_dphi->SetLineColor(kBlack);
//         h1_dphi->SetLineWidth(LINE_WIDTH);
//         h1_dphi->SetMarkerStyle(MARKERS[0]);
//         h1_dphi->SetMarkerSize(MARKER_SIZE);
//         h1_dphi->SetMarkerColor(COLORS[0]);
//         h1_dphi->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi->Scale(1.0 / NEVENTS[icent], "width");
//         h1_dphi->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi->GetYaxis()->SetTitleOffset(1.8);
//         float max_y = h1_dphi->GetMaximum()*2.5;
//         h1_dphi->GetYaxis()->SetRangeUser(0, max_y);
//         h1_dphi->Draw("PE");
//         leg->AddEntry(h1_dphi, Form("|#Delta#eta| > 0"), "lep");

       

//         // 06
//         h2_dphi_cent_eta06->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi_eta06 = (TH1F*)h2_dphi_cent_eta06->ProjectionX(Form("h1_dphi_cent%d_eta06", icent), icent+1, icent+1);
//         h1_dphi_eta06->SetLineColor(COLORS[2]);
//         h1_dphi_eta06->SetLineWidth(LINE_WIDTH);
//         h1_dphi_eta06->SetMarkerStyle(MARKERS[2]);
//         h1_dphi_eta06->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_eta06->SetMarkerColor(COLORS[2]);
//         h1_dphi_eta06->Scale(1.0 / NEVENTS[icent], "width");
//         // h1_dphi_eta06->Draw("PE same");
//         // leg->AddEntry(h1_dphi_eta06, Form("|#Delta#eta| > 0.6, N_{pair} = %.0f", NEVENTS_eta06[icent]), "lep");
        
//         // // 08   
//         h2_dphi_cent_eta08->GetYaxis()->SetRangeUser(CENTBINS[icent], CENTBINS[icent+1]);
//         auto h1_dphi_eta08 = (TH1F*)h2_dphi_cent_eta08->ProjectionX(Form("h1_dphi_cent%d_eta08", icent), icent+1, icent+1);
//         h1_dphi_eta08->SetLineColor(COLORS[3]);
//         h1_dphi_eta08->SetLineWidth(LINE_WIDTH);
//         h1_dphi_eta08->SetMarkerStyle(MARKERS[3]);
//         h1_dphi_eta08->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_eta08->SetMarkerColor(COLORS[3]);
//         h1_dphi_eta08->Scale(1.0 / NEVENTS[icent], "width");
//         // h1_dphi_eta08->Draw("PE same");
//         // leg->AddEntry(h1_dphi_eta08, Form("|#Delta#eta| > 0.8, N_{pair} = %.0f", NEVENTS_eta08[icent]), "lep");


//         float dX = h1_dphi->GetXaxis()->GetBinWidth(1);
//         float x0 = h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(1.0));
//         int bin14 = h1_dphi->GetXaxis()->FindBin(1.4);
//         float x1 = h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(1.5));
//         // std::cout << "x0: " << x0 << ", x1: " << x1 << ", dX: " << dX << std::endl;
//         dX = (x1-x0);
//         float y0 = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.5));
//         float y0_eta08 = h1_dphi_eta06->Integral(h1_dphi_eta06->GetXaxis()->FindBin(1.0), h1_dphi_eta06->GetXaxis()->FindBin(1.5));
//         // scale up h1_dphi_eta08 to match h1_dphi in the range [1.0, 1.4]
//         auto h1_dphi_eta06_scaled = (TH1F*)h1_dphi_eta06->Clone("h1_dphi_eta06_scaled");
//         h1_dphi_eta06_scaled->Scale(y0 / y0_eta08);
//         h1_dphi_eta06_scaled->SetLineColor(COLORS[2]);
//         h1_dphi_eta06_scaled->SetLineWidth(LINE_WIDTH);
//         h1_dphi_eta06_scaled->SetMarkerStyle(kFullCircle);
//         h1_dphi_eta06_scaled->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_eta06_scaled->SetMarkerColor(COLORS[2]);
//         h1_dphi_eta06_scaled->Draw("PE same");
//         leg->AddEntry(h1_dphi_eta06_scaled, Form("|#Delta#eta| > 0.6 (scaled)"), "lep");


//         // shade the "signal" region between 3/4pi and pi
//         TBox * boxs = new TBox(0.75 * TMath::Pi(), 0, TMath::Pi(), max_y);
//         boxs->SetFillColorAlpha(COLORS[1], 0.1);
//         boxs->SetLineColor(COLORS[1]);
//         boxs->SetLineWidth(LINE_WIDTH);
//         boxs->Draw("same");
//         // leg->AddEntry(box, "Signal region", "f");


//         // show the ZYAM for no deta cut
//         float y0_dphi = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(1.0), h1_dphi->GetXaxis()->FindBin(1.5),"width")/(h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(1.5)) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(1.0)));
//         std::cout << "y0_dphi: " << y0_dphi << std::endl;
//         // shade the area between 1.0 and 1.4 under the curve
//         TBox * box = new TBox(1.0, 0, 1.5, y0_dphi);
//         box->SetFillColorAlpha(COLORS[0], 0.3);
//         box->SetLineColor(COLORS[0]);
//         box->SetLineWidth(LINE_WIDTH);
//         box->Draw("same");
//         // leg->AddEntry(box, Form("ZYAM |#Delta#eta| > 0"), "f");
//         // draw a straigh line at y0_dphi
//         TLine * line = new TLine(0, y0_dphi, TMath::Pi(), y0_dphi);
//         line->SetLineColor(COLORS[0]);
//         line->SetLineWidth(LINE_WIDTH);
//         line->SetLineStyle(2);
//         line->Draw("same");
        
//         float sig_zyam = h1_dphi->Integral(h1_dphi->GetXaxis()->FindBin(0.75 * TMath::Pi()), h1_dphi->GetXaxis()->FindBin(TMath::Pi()));
//         float sig_zyam_sub = y0_dphi * (h1_dphi->GetXaxis()->GetBinUpEdge(h1_dphi->GetXaxis()->FindBin(TMath::Pi())) - h1_dphi->GetXaxis()->GetBinLowEdge(h1_dphi->GetXaxis()->FindBin(0.75 * TMath::Pi())));
//         std::cout << "sig_zyam: " << sig_zyam << ", sig_zyam_sub: " << sig_zyam_sub << std::endl;
//         leg->AddEntry(line, Form("ZYAM , Sig =%.2f", sig_zyam - sig_zyam_sub), "l");


//         TF1 * f1 = new TF1("f1", Yeild, 0, TMath::Pi()/2, 2);
//         f1->SetParNames("Y0", "v2");
//         f1->SetLineStyle(1);
//         f1->SetParameter(0, y0_dphi);
//         // f1->FixParameter(0, y0_dphi);
//         h1_dphi_eta06_scaled->Fit(f1, "QNR", "", 0, TMath::Pi()/2);
//         f1->SetLineColor(COLORS[2]);
//         f1->SetLineWidth(LINE_WIDTH);
//         // f1->Draw("same");
//         TF1 * f1_extended = new TF1("f1_extended", Yeild, 0, TMath::Pi(), 2);
//         f1_extended->SetParameters(f1->GetParameter(0), f1->GetParameter(1));
//         f1_extended->SetLineStyle(2);
//         f1_extended->SetLineColor(COLORS[2]);
//         f1_extended->SetLineWidth(LINE_WIDTH);
//         f1_extended->Draw("same");


//         float sig_v2_sub = f1_extended->Integral(f1_extended->GetXaxis()->FindBin(0.75 * TMath::Pi()), f1_extended->GetXaxis()->FindBin(TMath::Pi()));
        
//         std::cout << "sig_v2_sub: " << sig_v2_sub << std::endl;
//         leg->AddEntry(f1_extended, Form("Bkg w/ v_{2} , Sig = %.2f", sig_zyam - sig_v2_sub), "l");
        
       


//         // fit now 06 to Yeildv3 function from 0 to 2 
//         TF1 * f1_v3 = new TF1("f1_v3", Yeildv3, 0, 2.0, 3);
//         f1_v3->SetParNames("Y0", "v2", "v3");
//         f1_v3->SetLineStyle(1);
//         f1_v3->SetParameter(0, y0_dphi);
//         // f1_v3->FixParameter(0, y0_dphi);
//         f1_v3->SetParameter(1, f1->GetParameter(1));
//         // f1_v3->FixParameter(1, f1->GetParameter(1));
//         h1_dphi_eta06_scaled->Fit(f1_v3, "QNR", "", 0, 2.0);
//         f1_v3->SetLineColor(COLORS[3]);
//         f1_v3->SetLineWidth(LINE_WIDTH);
//         // f1_v3->Draw("same");
//         // leg->AddEntry(f1_v3, Form("|#Delta#eta| > 0.6, Y0 = %.2f, v2 = %.2f, v3 = %.2f", f1_v3->GetParameter(0), f1_v3->GetParameter(1), f1_v3->GetParameter(2)), "l");
//         // extend the fit from 2 to pi
//         TF1 * f1_v3_extended = new TF1("f1_v3_extended", Yeildv3, 0, TMath::Pi(), 3);
//         f1_v3_extended->SetParameters(f1_v3->GetParameter(0), f1_v3->GetParameter(1), f1_v3->GetParameter(2));
//         f1_v3_extended->SetLineStyle(2);
//         f1_v3_extended->SetLineColor(COLORS[3]);
//         f1_v3_extended->SetLineWidth(LINE_WIDTH);
//         f1_v3_extended->Draw("same");

//         float sig_v3_sub = f1_v3_extended->Integral(f1_v3_extended->GetXaxis()->FindBin(0.75 * TMath::Pi()), f1_v3_extended->GetXaxis()->FindBin(TMath::Pi()));
//         leg->AddEntry(f1_v3_extended, Form("Bkg w/ v_{2} & v_{3} , Sig = %.2f", sig_zyam - sig_v3_sub), "l");


//         // auto h1_dphi_eta08_scaled_sub = (TH1F*)h1_dphi_eta08_scaled->Clone("h1_dphi_eta08_scaled_sub");
//         // // flip 0,pi/2 and subtract
//         // for (int ibin = 1; ibin <= h1_dphi_eta08_scaled_sub->GetNbinsX(); ++ibin)
//         // {
//         //     // subtract first bin from last bin, second bin from second last bin, etc.
//         //     int ibin_flip = h1_dphi_eta08_scaled_sub->GetNbinsX() - ibin + 1;
//         //     float content = h1_dphi->GetBinContent(ibin) - h1_dphi_eta08_scaled->GetBinContent(ibin_flip);
//         //     float error = sqrt(pow(h1_dphi->GetBinError(ibin), 2) + pow(h1_dphi_eta08_scaled->GetBinError(ibin_flip), 2));
//         //     h1_dphi_eta08_scaled_sub->SetBinContent(ibin, content);
//         //     h1_dphi_eta08_scaled_sub->SetBinError(ibin, error);
//         // }
//         // h1_dphi_eta08_scaled_sub->SetLineColor(COLORS[5]);
//         // h1_dphi_eta08_scaled_sub->SetLineWidth(LINE_WIDTH);
//         // h1_dphi_eta08_scaled_sub->SetMarkerStyle(kOpenSquare);
//         // h1_dphi_eta08_scaled_sub->SetMarkerSize(MARKER_SIZE);
//         // h1_dphi_eta08_scaled_sub->SetMarkerColor(COLORS[5]);
//         // h1_dphi_eta08_scaled_sub->GetYaxis()->SetRangeUser(0, h1_dphi_eta08_scaled_sub->GetMaximum() * 2.1);
//         // h1_dphi_eta08_scaled_sub->GetXaxis()->SetTitle("#Delta#phi");
//         // h1_dphi_eta08_scaled_sub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         // h1_dphi_eta08_scaled_sub->GetYaxis()->SetTitleOffset(1.8);
//         // h1_dphi_eta08_scaled_sub->Draw("PE");
//         // leg->AddEntry(h1_dphi_eta08_scaled_sub, Form("|#Delta#eta| > 0.8 (scaled & sub.)"), "lep");


//         // float Y0 = h1_dphi_eta08->Integral(h1_dphi_eta08->GetXaxis()->FindBin(1.0), h1_dphi_eta08->GetXaxis()->FindBin(1.2)) / (h1_dphi_eta08->GetXaxis()->FindBin(1.2) - h1_dphi_eta08->GetXaxis()->FindBin(1.0));
//         // TF1 * f1_const = new TF1("bkg", Yeild, 0, TMath::Pi(), 2);
//         // f1_const->SetParNames("Y0", "v2");
//         // f1_const->SetLineStyle(2);
//         // f1_const->SetParameter(0, Y0);
//         // f1_const->FixParameter(0, Y0);
//         // h1_dphi_eta08->Fit(f1_const, "NR", "", 0, TMath::Pi()/2);
//         // f1_const->SetLineColor(COLORS[4]);
//         // f1_const->SetLineWidth(LINE_WIDTH);
//         // f1_const->Draw("same");
//         // leg->AddEntry(f1_const, Form("|#Delta#eta| > 0.8, Y0 = %.2f, v2 = %.2f", f1_const->GetParameter(0), f1_const->GetParameter(1)), "l");
        
//         leg->SetBorderSize(0);
//         // leg->SetTextFont(42);
//         leg->SetTextSize(0.03);
//         leg->Draw("same");

        

//         auto h1_dphi_zyamsub = (TH1F*)h1_dphi->Clone("h1_dphi_sub");
//         auto h1_dphi_v2sub = (TH1F*)h1_dphi->Clone("h1_dphi_v2sub");
//         auto h1_dphi_v3sub = (TH1F*)h1_dphi->Clone("h1_dphi_v3sub");

//         // convert zyam v2 and v3 to histos
//         auto h1_dphi_zyamfit = new TH1F("h1_dphi_zyamfit", "h1_dphi_zyamfit", N_DPHIBINS, DPHIBINS);
//         auto h1_dphi_v2fit = (TH1F*)f1_extended->GetHistogram()->Clone("h1_dphi_v2fit");
//         auto h1_dphi_v3fit = (TH1F*)f1_v3_extended->GetHistogram()->Clone("h1_dphi_v3fit");
//         // set bins to be identical to h1_dphi
//         h1_dphi_zyamfit->SetBins(h1_dphi->GetNbinsX(), h1_dphi->GetXaxis()->GetXbins()->GetArray());
//         for (int ibin = 1; ibin <= h1_dphi->GetNbinsX(); ++ibin)
//         {
//             h1_dphi_zyamfit->SetBinContent(ibin, y0_dphi);
//             h1_dphi_zyamfit->SetBinError(ibin, 0);
//         }
//         // h1_dphi_v2fit->SetBins(h1_dphi->GetNbinsX(), h1_dphi->GetXaxis()->GetXbins()->GetArray());
//         // h1_dphi_v3fit->SetBins(h1_dphi->GetNbinsX(), h1_dphi->GetXaxis()->GetXbins()->GetArray());
        
//         h1_dphi_zyamsub->Add(h1_dphi_zyamfit, -1);
//         h1_dphi_v2sub->Add(h1_dphi_v2fit, -1);
//         h1_dphi_v3sub->Add(h1_dphi_v3fit, -1);
        
//         h1_dphi_zyamsub->SetName(Form("h1_dphi_zyamsub_cent%d", icent));
//         h1_dphi_zyamsub->SetLineColor(COLORS[0]);
//         h1_dphi_zyamsub->SetLineWidth(LINE_WIDTH);
//         h1_dphi_zyamsub->SetMarkerStyle(MARKERS[0]);
//         h1_dphi_zyamsub->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_zyamsub->SetMarkerColor(COLORS[0]);
//         h1_dphi_zyamsub->GetYaxis()->SetRangeUser(0, h1_dphi_zyamsub->GetMaximum() * 2.1);
//         h1_dphi_zyamsub->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_zyamsub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_zyamsub->GetYaxis()->SetTitleOffset(1.8);
//         // h1_d
//         // phi_zyamsub->Draw("PE");
//         // leg->AddEntry(h1_dphi_zyamsub, Form("ZYAM sub., Sig = %.2f", sig_zyam - sig_zyam_sub), "lep");
        
//         h1_dphi_v2sub->SetName(Form("h1_dphi_v2sub_cent%d", icent));
//         h1_dphi_v2sub->SetLineColor(COLORS[2]);
//         h1_dphi_v2sub->SetLineWidth(LINE_WIDTH);
//         h1_dphi_v2sub->SetMarkerStyle(MARKERS[2]);
//         h1_dphi_v2sub->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_v2sub->SetMarkerColor(COLORS[2]);
//         h1_dphi_v2sub->GetYaxis()->SetRangeUser(0, h1_dphi_v2sub->GetMaximum() * 2.1);
//         h1_dphi_v2sub->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_v2sub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_v2sub->GetYaxis()->SetTitleOffset(1.8);
//         // h1_dphi_v2sub->Draw("PE");

//         h1_dphi_v3sub->SetName(Form("h1_dphi_v3sub_cent%d", icent));
//         h1_dphi_v3sub->SetLineColor(COLORS[3]);
//         h1_dphi_v3sub->SetLineWidth(LINE_WIDTH);
//         h1_dphi_v3sub->SetMarkerStyle(MARKERS[3]);
//         h1_dphi_v3sub->SetMarkerSize(MARKER_SIZE);
//         h1_dphi_v3sub->SetMarkerColor(COLORS[3]);
//         h1_dphi_v3sub->GetYaxis()->SetRangeUser(0, h1_dphi_v3sub->GetMaximum() * 2.1);
//         h1_dphi_v3sub->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_v3sub->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_v3sub->GetYaxis()->SetTitleOffset(1.8);


//         // for (int ibin = 1; ibin <= h1_dphi->GetNbinsX(); ++ibin)
//         // {
//         //     float content_zyam = h1_dphi->GetBinContent(ibin) - y0_dphi;
//         //     float error_zyam = h1_dphi->GetBinError(ibin);
//         //     if (content_zyam < 0) content_zyam = 0;
//         //     h1_dphi_zyamsub->SetBinContent(ibin, content_zyam);
//         //     h1_dphi_zyamsub->SetBinError(ibin, error_zyam);

//         //     // float content_v2 = h1_dphi->GetBinContent(ibin) - f1_extended->Eval(h1_dphi->GetXaxis()->GetBinCenter(ibin));
//         //     // float error_v2 = h1_dphi->GetBinError(ibin);
//         //     // if (content_v2 < 0) content_v2 = 0;
//         //     // h1_dphi_v2sub->SetBinContent(ibin, content_v2);
//         //     // h1_dphi_v2sub->SetBinError(ibin, error_v2);



//         tex->DrawLatex(0.2, 0.9, sPHENIX_Tag.c_str());
//         tex->DrawLatex(0.2, 0.85, DataType_Tag.c_str());
//         tex->DrawLatex(0.2, 0.8, "25 #leq p_{T1} #leq 35 GeV");
//         tex->DrawLatex(0.2, 0.75, "p_{T2} #geq 10 GeV (Inclusive)");
//         tex->DrawLatex(0.2, 0.7, Form("%d-%d%%", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
//         c->SaveAs(Form("dPhi_Cent%d-%d.png", (int)CENTBINS[icent], (int)CENTBINS[icent+1]));
        
//         fout->cd();
//         h1_dphi->SetName(Form("h1_dphi_cent%d_deta0", icent));
//         h1_dphi->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_eta06->SetName(Form("h1_dphi_cent%d_deta06", icent));
//         h1_dphi_eta06->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_eta06->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_eta08->GetXaxis()->SetTitle("#Delta#phi");
//         h1_dphi_eta08->GetYaxis()->SetTitle("#frac{1}{N_{evt}} #frac{dN_{pair}}{d#Delta#phi}");
//         h1_dphi_eta08->SetName(Form("h1_dphi_cent%d_deta08", icent));
//         h1_dphi->Write();
//         h1_dphi_eta06->Write();
//         h1_dphi_eta08->Write();
//         h1_dphi_zyamsub->Write();
//         h1_dphi_v2sub->Write();
//         h1_dphi_v3sub->Write();
//         h1_dphi_zyamfit->Write();
//         h1_dphi_v2fit->Write();
//         h1_dphi_v3fit->Write();
//         c->Write();
//         delete c;
//     }
//     fout->cd();
//     h2_dphi_cent->SetName("h2_dphi_eta0");
//     h2_dphi_cent->GetXaxis()->SetTitle("#Delta#phi");
//     h2_dphi_cent->GetYaxis()->SetTitle("Centrality [%]");
//     h2_dphi_cent_eta06->SetName("h2_dphi_eta06");
//     h2_dphi_cent_eta06->GetXaxis()->SetTitle("#Delta#phi");
//     h2_dphi_cent_eta06->GetYaxis()->SetTitle("Centrality [%]");
//     h2_dphi_cent_eta08->GetXaxis()->SetTitle("#Delta#phi");
    
//     h2_dphi_cent_eta08->SetName("h2_dphi_eta08");
//     h2_dphi_cent->Write();
//     h2_dphi_cent_eta06->Write();
//     h2_dphi_cent_eta08->Write();


   
//     fout->Close();

//     std::cout << "Finished processing " << nentries << " entries." << std::endl;
  
//     // END ---------------------------------------------------------
//         fin->Close();
//         std::cout << "PlotTrees: Finished processing input file." << std::endl;
//         gSystem->Exit(0);
//     // END done ----------------------------------------------------

// }

