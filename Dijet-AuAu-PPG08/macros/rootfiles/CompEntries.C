
#include <sPhenixStyle.C>


std::string GetFilePath(const std::string & dir,  const int segment)
{
    return Form("%s/DST_PI0_run2auau_ana502_2024p022_v001-00054912-%05d.root", dir.c_str(), segment);
}

bool fileExisits(const std::string & filename)
{
    auto f = TFile::Open(filename.c_str(), "READ");
    if (f && f->IsOpen()) {
        f->Close();
        return true;
    }
    return false;
}

TH3F * getiEtaiPhiInvMass(const std::string & filename, const std::string & histname = "h_ieta_iphi_invmass")
{
    auto f = TFile::Open(filename.c_str(), "READ");
    if (!f || !f->IsOpen()) {
        std::cerr << "Error: Could not open file: " << filename << std::endl;
        return nullptr;
    }
    auto h = (TH3F*)f->Get(histname.c_str());
    if (!h) {
        std::cerr << "Error: Could not find histogram '" << histname << "' in file: " << filename << std::endl;
        f->Close();
        return nullptr;
    }
    // h->SetDirectory(nullptr); // Detach histogram from file
    TH3F * h_copy = (TH3F*) h->Clone("h_copy");
    f->Close();
    return h_copy;
}

TH1F * getInvMass(const std::string & filename, const std::string & histname = "h_InvMass")
{
    auto f = TFile::Open(filename.c_str(), "READ");
    if (!f || !f->IsOpen()) {
        std::cerr << "Error: Could not open file: " << filename << std::endl;
        return nullptr;
    }
    auto h = (TH1F*)f->Get(histname.c_str());
    if (!h) {
        std::cerr << "Error: Could not find histogram '" << histname << "' in file: " << filename << std::endl;
        f->Close();
        return nullptr;
    }
    std::cout << "Mean inv mass: " << h->GetMean() << " GeV, entries: " << h->GetEntries() << std::endl;
    TH1F * h_copy = (TH1F*) h->DrawClone("h_copy");
    // h->SetDirectory(nullptr); // Detach histogram from file
    // f->Close();
    return h_copy;  
}

TH1F * getNclusters(const std::string & filename, const std::string & histname = "h_nclusters")
{
    auto f = TFile::Open(filename.c_str(), "READ");
    if (!f || !f->IsOpen()) {
        std::cerr << "Error: Could not open file: " << filename << std::endl;
        return nullptr;
    }
    auto h = (TH1F*)f->Get(histname.c_str());
    if (!h) {
        std::cerr << "Error: Could not find histogram '" << histname << "' in file: " << filename << std::endl;
        f->Close();
        return nullptr;
    }
    // int nclusters = static_cast<int>(h->GetMean() * h->GetEntries()); // Total number of clusters
    TH1F * h_copy = (TH1F*) h->Clone("h_copy");
    // f->Close();
    
    return h_copy;
}

int getNevents(const std::string & filename, const std::string & histname = "h_event")
{
    auto f = TFile::Open(filename.c_str(), "READ");
    if (!f || !f->IsOpen()) {
        std::cerr << "Error: Could not open file: " << filename << std::endl;
        return -1;
    }
    auto h = (TH1F*)f->Get(histname.c_str());

    if (!h) {
        std::cerr << "Error: Could not find histogram '" << histname << "' in file: " << filename << std::endl;
        f->Close();
        return -1;  
    }
    int nevents = static_cast<int>(h->GetBinContent(1)); // Total number of events
    f->Close();
    return nevents;
}

TF1* fitHistogram(TH1* h)
{
  TF1* f_sig_initial = new TF1("f_sig_initial", "[0]/[2]/2.5*exp(-0.5*((x-[1])/[2])^2)", 0.05, 0.25);

  f_sig_initial->SetParLimits(0, 0, 10);
  f_sig_initial->SetParLimits(1, 0.11, 0.18);
  f_sig_initial->SetParLimits(2, 0.007, 0.04);
  f_sig_initial->SetParameter(0, 0.1);
  f_sig_initial->SetParameter(1, 0.15);
  f_sig_initial->SetParameter(2, 0.015);

  h->Fit(f_sig_initial, "QN");

  TF1* fitFunc = new TF1("fitFunc", "[0]/[2]/2.5*exp(-0.5*((x-[1])/[2])^2) + [3] + [4]*x + [5]*x^2 + [6]*x^3", h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());

  fitFunc->SetParameter(0, f_sig_initial->GetParameter(0));
  fitFunc->SetParameter(1, f_sig_initial->GetParameter(1));
  fitFunc->SetParameter(2, f_sig_initial->GetParameter(2));
  fitFunc->SetParameter(3, 0.0);
  fitFunc->SetParameter(4, 0.0);
  fitFunc->SetParameter(5, 0.0);
  fitFunc->SetParameter(6, 0);

  fitFunc->SetParLimits(0, 0, 10);
  fitFunc->SetParLimits(1, 0.11, 0.2);
  fitFunc->SetParLimits(2, 0.007, 0.05);
  fitFunc->SetParLimits(3, -2, 1);
  fitFunc->SetParLimits(4, -1, 40);
  fitFunc->SetParLimits(5, -150, 50);
  fitFunc->SetParLimits(6, -1, 1);

  fitFunc->SetRange(0.06, 0.7);

  h->Fit("fitFunc", "QN");

  return fitFunc;
}


const int COLORS[] = {kBlack,  kAzure-2, kMagenta+2, kRed,  kGreen-2, kOrange+7};
const int MARKERS[] = { kFullCircle, kFullSquare, kFullTriangleUp, kFullTriangleDown, kFullDiamond, kFullStar};
const float MARKER_SIZE = 1.0;
const float LINE_WIDTH = 1.5;

int CompEntries(
    const std::string & dir_new = "/sphenix/user/tmengel/AuAu-Dijets/skimmer/rootfiles/new",
    const std::string & dir_old = "/sphenix/user/tmengel/AuAu-Dijets/skimmer/rootfiles/old",
    const std::string & merged_new  = "/sphenix/user/tmengel/AuAu-Dijets/skimmer/rootfiles/54912_new.root",
    const std::string & merged_old  = "/sphenix/user/tmengel/AuAu-Dijets/skimmer/rootfiles/54912_old.root",
    const int nsegments = 25
)
{

    std::cout << "Comparing entries between new and old datasets" << std::endl;

    SetsPhenixStyle();
    TH1::SetDefaultSumw2();
    TH2::SetDefaultSumw2();
    gStyle->SetOptStat(0);
    gStyle->SetOptTitle(0);
    gStyle->SetPalette(kBird);
    gErrorIgnoreLevel = kWarning;


    std::vector<std::pair<int, int> > nevents_per_segment {};
    for (int seg = 0; seg < nsegments; ++seg) {
        std::string file_new = GetFilePath(dir_new, seg);
        std::string file_old = GetFilePath(dir_old, seg);
        if (!fileExisits(file_new)) {
            std::cerr << "Warning: New file does not exist: " << file_new << std::endl;
            continue;
        }
        if (!fileExisits(file_old)) {
            std::cerr << "Warning: Old file does not exist: " << file_old << std::endl;
            continue;
        }
        int nevents_new = getNevents(file_new);
        int nevents_old = getNevents(file_old);
        if (nevents_new < 0 || nevents_old < 0) {
            std::cerr << "Error: Could not retrieve number of events for segment " << seg << std::endl;
            continue;
        }
        nevents_per_segment.emplace_back(nevents_new, nevents_old);
        if (nevents_new != nevents_old) {
            std::cerr << "Warning: Mismatch in number of events for segment " << seg 
                      << ": new = " << nevents_new << ", old = " << nevents_old << std::endl;
        }
        std::cout << "Segment " << seg << ": New events = " << nevents_new << ", Old events = " << nevents_old << std::endl;
    }

    std::cout << "Total segments processed: " << nevents_per_segment.size() << std::endl;
    int total_new = 0;
    int total_old = 0;
    for (const auto & p : nevents_per_segment) {
        total_new += p.first;
        total_old += p.second;
    }
    std::cout << "Total events - New: " << total_new << ", Old: " << total_old << std::endl;
    auto h1_invmass_new = (TH1F*) getInvMass(merged_new);
    h1_invmass_new->SetName("h1_invmass_new");
    auto h1_invmass_old = (TH1F*) getInvMass(merged_old);
    h1_invmass_old->SetName("h1_invmass_old");
    // auto h1_invmass_old = (TH1F*) getInvMass(merged_old)->Clone("h1_invmass_old");
    if (!h1_invmass_new || !h1_invmass_old) 
    {
        std::cerr << "Error: Could not retrieve invariant mass histograms from merged files." << std::endl;
        return -1;
    }
    // if ( h1_invmass_new && h1_invmass_old ) 
    // {
    //     auto c = new TCanvas("c", "c", 1200, 800);
    //     gPad->SetLeftMargin(0.15);
    //     gPad->SetBottomMargin(0.15);
    //     gPad->SetTopMargin(0.05);
    //     gPad->SetRightMargin(0.05);
    //     auto leg = new TLegend(0.6, 0.7, 0.9, 0.9);
    //     leg->SetBorderSize(0);
    //     leg->SetFillStyle(0);
    //     leg->SetTextFont(42);
    //     leg->SetTextSize(0.04);
    //     leg->SetNColumns(1);
    //     auto tex = new TLatex();
    //     tex->SetNDC();
    //     tex->SetTextFont(42);
    //     tex->SetTextSize(0.04);
    //     std::vector< std::string > tags = {"#it{#bf{sPHENIX}} Internal", "Run 54912 #sqrt{#it{s_{NN}}} = 200 GeV"};
    //     h1_invmass_new->SetLineColor(COLORS[1]);
    //     h1_invmass_new->SetMarkerColor(COLORS[1]);
    //     h1_invmass_new->SetMarkerStyle(MARKERS[1]);
    //     h1_invmass_new->SetMarkerSize(MARKER_SIZE);
    //     h1_invmass_new->SetLineWidth(LINE_WIDTH);
    //     h1_invmass_new->Scale(1.0/ (1.0*total_new));
    //     h1_invmass_old->SetLineColor(COLORS[2]);
    //     h1_invmass_old->SetMarkerColor(COLORS[2]);
    //     h1_invmass_old->SetMarkerStyle(MARKERS[2]);
    //     h1_invmass_old->SetMarkerSize(MARKER_SIZE);
    //     h1_invmass_old->SetLineWidth(LINE_WIDTH);
    //     h1_invmass_old->Scale(1.0/ (1.0*total_old));
    //     float bin_width = h1_invmass_new->GetXaxis()->GetBinWidth(1);
    //     // h1_invmass_new->Scale(1.0 / (1.0 * bin_width ));
    //     // h1_invmass_old->Scale(1.0 / (1.0 * bin_width ));
    //     h1_invmass_new->GetXaxis()->SetTitle("m_{#gamma#gamma} [GeV]");
    //     h1_invmass_new->GetYaxis()->SetTitle(Form("Counts / N_{events}"));
    //     h1_invmass_new->GetYaxis()->SetTitleOffset(1.5);
    //     float max_y = std::max(h1_invmass_new->GetMaximum(), h1_invmass_old->GetMaximum()) * 1.8;
    //     h1_invmass_new->GetYaxis()->SetRangeUser(0, max_y);
        
    //     // h1_invmass_new->Scale(1.0, "width");
    //     // h1_invmass_old->Scale(1.0, "width");
    //     h1_invmass_new->Draw("P");
    //     h1_invmass_old->Draw("P SAME");
        
    //     auto f_new = fitHistogram(h1_invmass_new);
    //     f_new->SetLineColor(COLORS[1]);
    //     f_new->SetLineWidth(LINE_WIDTH);
    //     f_new->Draw("SAME");
    //     float pi0_mass_new = f_new->GetParameter(1);
    //     float pi0_mass_new_err = f_new->GetParError(1);
    //     auto f_old = fitHistogram(h1_invmass_old);
    //     float pi0_mass_old = f_old->GetParameter(1);
    //     float pi0_mass_old_err = f_old->GetParError(1);
    //     f_old->SetLineColor(COLORS[2]);
    //     f_old->SetLineWidth(LINE_WIDTH);
    //     f_old->Draw("SAME");

    //     leg->AddEntry(h1_invmass_new, "New Calibration", "lep");
    //     leg->AddEntry(h1_invmass_old, "Old Calibration", "lep");
    //     leg->AddEntry(f_new, Form("m_{#pi^{0}} = %.3f GeV", pi0_mass_new), "l");
    //     leg->AddEntry(f_old, Form("m_{#pi^{0}} = %.3f GeV", pi0_mass_old), "l");
    //     leg->Draw("SAME");
    //     tex->DrawLatex(0.2, 0.88, tags[0].c_str());
    //     tex->DrawLatex(0.2, 0.83, tags[1].c_str());
    //     double percent_diff = 100.0 * (pi0_mass_new - pi0_mass_old) / pi0_mass_old;
    //     tex->DrawLatex(0.2, 0.75, Form("#delta m_{#pi^{0}} = %.1f%%", percent_diff));
    //     c->SaveAs("invmass_comparison.png");
    //     delete c;
    //     delete leg;
    //     delete tex;
    // }
    if ( h1_invmass_new && h1_invmass_old ) 
    {
        auto c = new TCanvas("c", "c", 1600, 1600);
        auto pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
        auto pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.3);
        pad1->SetBottomMargin(0);
        pad1->SetLeftMargin(0.15);
        pad1->SetRightMargin(0.05);
        pad1->SetTopMargin(0.05);
        pad2->SetTopMargin(0);
        pad2->SetLeftMargin(0.15);
        pad2->SetRightMargin(0.05);
        pad2->SetBottomMargin(0.3);
        pad1->Draw();
        pad2->Draw();
        pad1->cd();
        // gPad->SetLeftMargin(0.15);
        // gPad->SetBottomMargin(0.15);
        // gPad->SetTopMargin(0.05);
        // gPad->SetRightMargin(0.05);
        auto leg = new TLegend(0.6, 0.7, 0.9, 0.9);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.04);
        leg->SetNColumns(1);
        auto tex = new TLatex();
        tex->SetNDC();
        tex->SetTextFont(42);
        tex->SetTextSize(0.04);
        std::vector< std::string > tags = {"#it{#bf{sPHENIX}} Internal", "Run 54912 #sqrt{#it{s_{NN}}} = 200 GeV"};
        h1_invmass_new->SetLineColor(COLORS[1]);
        h1_invmass_new->SetMarkerColor(COLORS[1]);
        h1_invmass_new->SetMarkerStyle(MARKERS[1]);
        h1_invmass_new->SetMarkerSize(MARKER_SIZE);
        h1_invmass_new->SetLineWidth(LINE_WIDTH);
        h1_invmass_new->Scale(1.0/ (1.0*total_new));
        h1_invmass_old->SetLineColor(COLORS[2]);
        h1_invmass_old->SetMarkerColor(COLORS[2]);
        h1_invmass_old->SetMarkerStyle(MARKERS[2]);
        h1_invmass_old->SetMarkerSize(MARKER_SIZE);
        h1_invmass_old->SetLineWidth(LINE_WIDTH);
        h1_invmass_old->Scale(1.0/ (1.0*total_new));
        float bin_width = h1_invmass_new->GetXaxis()->GetBinWidth(1);
        h1_invmass_new->GetXaxis()->SetTitle("m_{#gamma#gamma} [GeV]");
        h1_invmass_new->GetYaxis()->SetTitle(Form("Counts / N_{events}"));
        h1_invmass_new->GetYaxis()->SetTitleOffset(1.5);
        float max_y = std::max(h1_invmass_new->GetMaximum(), h1_invmass_old->GetMaximum()) * 1.8;
        h1_invmass_new->GetYaxis()->SetRangeUser(-0.0001, max_y);
        
        // h1_invmass_new->Scale(1.0, "width");
        // h1_invmass_old->Scale(1.0, "width");
        h1_invmass_new->Draw("P");
        h1_invmass_old->Draw("P SAME");
        
        auto f_new = fitHistogram(h1_invmass_new);
        f_new->SetLineColor(COLORS[1]);
        f_new->SetLineWidth(LINE_WIDTH);
        f_new->Draw("SAME");
        float pi0_mass_new = f_new->GetParameter(1);
        float pi0_mass_new_err = f_new->GetParError(1);
        auto f_old = fitHistogram(h1_invmass_old);
        float pi0_mass_old = f_old->GetParameter(1);
        float pi0_mass_old_err = f_old->GetParError(1);
        f_old->SetLineColor(COLORS[2]);
        f_old->SetLineWidth(LINE_WIDTH);
        f_old->Draw("SAME");

        leg->AddEntry(h1_invmass_new, "New Calibration", "lep");
        leg->AddEntry(h1_invmass_old, "Old Calibration", "lep");
        leg->AddEntry(f_new, Form("m_{#pi^{0}} = %.3f GeV", pi0_mass_new), "l");
        leg->AddEntry(f_old, Form("m_{#pi^{0}} = %.3f GeV", pi0_mass_old), "l");
        leg->Draw("SAME");
        tex->DrawLatex(0.2, 0.88, tags[0].c_str());
        tex->DrawLatex(0.2, 0.83, tags[1].c_str());
        double percent_diff = 100.0 * (pi0_mass_new - pi0_mass_old) / pi0_mass_old;
        tex->DrawLatex(0.2, 0.75, Form("#delta m_{#pi^{0}} = %.1f%%", percent_diff));
        
        pad2->cd();
        auto h1_ratio = (TH1F*) h1_invmass_new->Clone("h1_ratio");
        h1_ratio->Divide(h1_invmass_old);
        h1_ratio->SetLineColor(kBlack);
        h1_ratio->SetMarkerColor(kBlack);
        h1_ratio->SetMarkerStyle(kFullCircle);
        h1_ratio->SetMarkerSize(MARKER_SIZE);
        h1_ratio->SetLineWidth(LINE_WIDTH);
        h1_ratio->GetXaxis()->SetTitle("m_{#gamma#gamma} [GeV]");
        h1_ratio->GetYaxis()->SetTitle("Ratio");
        
        h1_ratio->GetYaxis()->SetTitleOffset(1.5);
        // float max_y = std::max(h1_ratio->GetMaximum(), 1.0f) * 1.2;
        h1_ratio->GetYaxis()->SetRangeUser(0.47, 1.23);
        h1_ratio->GetYaxis()->SetNdivisions(505);
        h1_ratio->GetXaxis()->SetLabelSize(0.1);
        h1_ratio->GetYaxis()->SetLabelSize(0.1);
        h1_ratio->GetXaxis()->SetTitleSize(0.12);
        h1_ratio->GetYaxis()->SetTitleSize(0.12);
        h1_ratio->GetYaxis()->SetTitleOffset(0.5);
        h1_ratio->GetXaxis()->SetTitleOffset(1.0);
        h1_ratio->Draw("P");    
        auto f1 = new TF1("f1", "[0]", 0.21,1.2);
        f1->SetParameter(0, 1.0);
        f1->SetLineColor(kBlue);
        f1->SetLineWidth(LINE_WIDTH);
        h1_ratio->Fit(f1, "Q0RN", "", 0.21, 1.2);
        // f1->Draw("SAME");
        std::cout << "Fit chi2/ndf: " << f1->GetChisquare() << "/" << f1->GetNDF() << " = " << f1->GetChisquare()/f1->GetNDF() << std::endl;
        std::cout << "Fit constant: " << f1->GetParameter(0) << " +/- " << f1->GetParError(0) << std::endl;
        TLine * line = new TLine(0, 1, 1.2, 1);
        line->SetLineColor(kRed);
        line->SetLineStyle(2);
        line->SetLineWidth(2);
        line->Draw("SAME");

        
        
        
        c->SaveAs("invmass_comparison.png");
        delete c;
        delete leg;
        delete tex;
    }


    auto h1_nclusters_new = (TH1F*) getNclusters(merged_new, "h_nclusters")->Clone("h1_nclusters_new");
    auto h1_nclusters_old = (TH1F*) getNclusters(merged_old, "h_nclusters")->Clone("h1_nclusters_old");
    h1_nclusters_new->Rebin(4);
    h1_nclusters_old->Rebin(4);
    if (!h1_nclusters_new || !h1_nclusters_old) 
    {
        std::cerr << "Error: Could not retrieve nclusters histograms from merged files." << std::endl;
        return -1;
    }
    if ( h1_nclusters_new && h1_nclusters_old ) 
    {
        auto c = new TCanvas("c", "c", 1400, 1600);
        auto pad1 = new TPad("pad1", "pad1", 0, 0.3, 1, 1.0);
        auto pad2 = new TPad("pad2", "pad2", 0, 0.0, 1, 0.3);
        pad1->SetBottomMargin(0);
        pad1->SetLeftMargin(0.15);
        pad1->SetRightMargin(0.05);
        pad1->SetTopMargin(0.05);
        pad2->SetTopMargin(0);
        pad2->SetLeftMargin(0.15);
        pad2->SetRightMargin(0.05);
        pad2->SetBottomMargin(0.3);
        pad1->Draw();
        pad2->Draw();
        pad1->cd();
        // gPad->SetLeftMargin(0.15);
        // gPad->SetBottomMargin(0.15);
        // gPad->SetTopMargin(0.05);
        // gPad->SetRightMargin(0.05);
        pad1->SetLogy();
        auto leg = new TLegend(0.6, 0.7, 0.9, 0.9);
        leg->SetBorderSize(0);
        leg->SetFillStyle(0);
        leg->SetTextFont(42);
        leg->SetTextSize(0.04);
        leg->SetNColumns(1);
        auto tex = new TLatex();
        tex->SetNDC();
        tex->SetTextFont(42);
        tex->SetTextSize(0.04);
        std::vector< std::string > tags = {"#it{#bf{sPHENIX}} Internal", "Run 54912 #sqrt{#it{s_{NN}}} = 200 GeV"};
        h1_nclusters_new->GetXaxis()->SetRangeUser(0, 450);
        h1_nclusters_new->SetLineColor(COLORS[1]);
        h1_nclusters_new->SetMarkerColor(COLORS[1]);
        h1_nclusters_new->SetMarkerStyle(MARKERS[1]);
        h1_nclusters_new->SetMarkerSize(MARKER_SIZE+0.5);
        h1_nclusters_new->SetLineWidth(LINE_WIDTH);
        // h1_nclusters_new->Scale(1.0/ (1.0*total_new));
        h1_nclusters_old->GetXaxis()->SetRangeUser(0, 450);
        h1_nclusters_old->SetLineColor(COLORS[2]);
        h1_nclusters_old->SetMarkerColor(COLORS[2]);
        h1_nclusters_old->SetMarkerStyle(MARKERS[2]);
        h1_nclusters_old->SetMarkerSize(MARKER_SIZE+0.5);
        h1_nclusters_old->SetLineWidth(LINE_WIDTH);
        // h1_nclusters_old->Scale(1.0/ (1.0*total_old));
        float bin_width = h1_nclusters_new->GetXaxis()->GetBinWidth(1);
        h1_nclusters_new->GetXaxis()->SetTitle("N_{clusters} > 0.5 GeV");
        h1_nclusters_new->GetYaxis()->SetTitle(Form("Counts"));
        h1_nclusters_new->GetYaxis()->SetTitleOffset(1.5);
        // float max_y = std::max(h1_nclusters_new->GetMaximum(), h1_nclusters_old->GetMaximum()) * 10.0;
        // h1_nclusters_new->GetYaxis()->SetRangeUser(1, max_y);
        h1_nclusters_new->Draw("P");
        h1_nclusters_old->Draw("P SAME");
        leg->AddEntry(h1_nclusters_new, "New Calibration", "lep");
        leg->AddEntry(h1_nclusters_old, "Old Calibration", "lep");
        leg->Draw("SAME");
        tex->DrawLatex(0.2, 0.88, tags[0].c_str());
        tex->DrawLatex(0.2, 0.83, tags[1].c_str());

        pad2->cd();
        auto h1_ratio = (TH1F*) h1_nclusters_new->Clone("h1_ratio");
        h1_ratio->GetXaxis()->SetRangeUser(0, 450);
        h1_ratio->Divide(h1_nclusters_old);
        h1_ratio->SetLineColor(kBlack);
        h1_ratio->SetMarkerColor(kBlack);
        h1_ratio->SetMarkerStyle(kFullCircle);
        h1_ratio->SetMarkerSize(MARKER_SIZE);
        h1_ratio->SetLineWidth(LINE_WIDTH);
        h1_ratio->GetXaxis()->SetTitle("N_{clusters} > 0.5 GeV");
        h1_ratio->GetYaxis()->SetTitle(Form("Ratio"));
        
        h1_ratio->GetYaxis()->SetTitleOffset(1.5);
        // float max_y = std::max(h1_ratio->GetMaximum(), 1.0f) * 1.2;
        h1_ratio->GetYaxis()->SetRangeUser(0, 1.23);
        h1_ratio->GetYaxis()->SetNdivisions(505);
        h1_ratio->GetXaxis()->SetLabelSize(0.1);
        h1_ratio->GetYaxis()->SetLabelSize(0.1);
        h1_ratio->GetXaxis()->SetTitleSize(0.12);
        h1_ratio->GetYaxis()->SetTitleSize(0.12);
        h1_ratio->GetYaxis()->SetTitleOffset(0.5);
        h1_ratio->GetXaxis()->SetTitleOffset(1.0);
        h1_ratio->Draw("P");    
        TLine * line = new TLine(0, 1, 450, 1);
        line->SetLineColor(kRed);
        line->SetLineStyle(2);
        line->SetLineWidth(2);
        line->Draw("SAME");


        c->SaveAs("nclusters_comparison.png");
        delete c;
        delete leg;
        delete tex;
    }
    // if ( h1_nclusters_new && h1_nclusters_old ) 
    // {
    //     // ratio 
    //     auto c = new TCanvas("c", "c", 1200, 800);
    //     gPad->SetLeftMargin(0.15);
    //     gPad->SetBottomMargin(0.15);
    //     gPad->SetTopMargin(0.05);
    //     gPad->SetRightMargin(0.05);
    //     // gPad->SetLogy();
    //     auto leg = new TLegend(0.45, 0.7, 0.9, 0.9);
    //     leg->SetBorderSize(0);
    //     leg->SetFillStyle(0);
    //     leg->SetTextFont(42);
    //     leg->SetTextSize(0.04);
    //     leg->SetNColumns(1);
    //     auto tex = new TLatex();
    //     tex->SetNDC();
    //     tex->SetTextFont(42);
    //     tex->SetTextSize(0.04);
    //     std::vector< std::string > tags = {"#it{#bf{sPHENIX}} Internal", "Run 54912 #sqrt{#it{s_{NN}}} = 200 GeV"};
    //     h1_nclusters_new->GetXaxis()->SetRangeUser(0, 500);

    //     h1_nclusters_new->SetLineColor(COLORS[1]);
    //     h1_nclusters_new->SetMarkerColor(COLORS[1]);
    //     h1_nclusters_new->SetMarkerStyle(MARKERS[1]);
    //     h1_nclusters_new->SetMarkerSize(MARKER_SIZE);
    //     h1_nclusters_new->SetLineWidth(LINE_WIDTH);
    //     h1_nclusters_new->Scale(1.0/ (1.0*total_new));
    //     h1_nclusters_old->SetLineColor(COLORS[2]);
    //     h1_nclusters_old->SetMarkerColor(COLORS[2]);
    //     h1_nclusters_old->SetMarkerStyle(MARKERS[2]);
    //     h1_nclusters_old->SetMarkerSize(MARKER_SIZE);
    //     h1_nclusters_old->SetLineWidth(LINE_WIDTH);
    //     h1_nclusters_old->Scale(1.0/ (1.0*total_old));
    //     float bin_width = h1_nclusters_new->GetXaxis()->GetBinWidth(1);
    //     h1_nclusters_new->GetXaxis()->SetTitle("N_{clusters}");
    //     h1_nclusters_new->GetYaxis()->SetTitle(Form("Ratio New/Old"));

    //     auto h1_ratio = (TH1F*) h1_nclusters_new->Clone("h1_ratio");
    //     h1_ratio->GetXaxis()->SetRangeUser(0, 400);
    //     h1_ratio->Divide(h1_nclusters_old);
    //     h1_ratio->SetLineColor(COLORS[3]);
    //     h1_ratio->SetMarkerColor(COLORS[3]);
    //     h1_ratio->SetMarkerStyle(MARKERS[3]);
    //     h1_ratio->SetMarkerSize(MARKER_SIZE);
    //     h1_ratio->SetLineWidth(LINE_WIDTH);
        

    //     // float max_y = std::max(h1_ratio->GetMaximum(), 1.0f) * 1.2;
        
    //     // h1_ratio->GetYaxis()->SetRangeUser(0, max_y);
    //     h1_ratio->Draw("P");
    //     // h1_nclusters_new->GetYaxis()->SetRangeUser(1, max_y);
    //     // h1_nclusters_new->Draw("P");
    //     // h1_nclusters_old->Draw("P SAME");
    //     // leg->AddEntry(h1_nclusters_new, "New Calibration", "lep");
    //     // leg->AddEntry(h1_nclusters_old, "Old Calibration", "lep");
    //     // leg->Draw("SAME");
    //     tex->DrawLatex(0.2, 0.28, tags[0].c_str());
    //     tex->DrawLatex(0.2, 0.23, tags[1].c_str());
    //     c->SaveAs("nclusters_ratio.png");
    //     delete c;
    //     delete leg;
    //     delete tex;
    // }
        


    return 0;


}
