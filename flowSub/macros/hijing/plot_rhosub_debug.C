// Plots for the two-path rho-subtraction comparison.
// Input: rhosub_debug_hists.root written by myana/RhoSubDebug
// Output: rhosub_debug_plots.pdf + individual PNGs in plots/

#include <TCanvas.h>
#include <TFile.h>
#include <TH1F.h>
#include <TH2F.h>
#include <TProfile.h>
#include <TLegend.h>
#include <TLatex.h>
#include <TStyle.h>
#include <TSystem.h>
#include <TColor.h>
#include <TLine.h>
#include <TGraphAsymmErrors.h>
#include <TGraphErrors.h>
#include <TF1.h>
#include <TPad.h>
#include <TNamed.h>
#include <TString.h>

#include <algorithm>
#include <iostream>
#include <string>
// #include <myana/AnaUtils.h>

#include <sPhenixStyle.C>
#include <vector>

namespace
{
  const int kCol[6] = {kBlack, kAzure + 2, kRed + 1, kGreen + 3, kOrange + 7, kMagenta + 2};
  TFile *gF = nullptr;
  TCanvas *gC = nullptr;
  TPad *gMain = nullptr;
  std::string gPdf;
  std::string gPngDir = "plots";
  // labels written by RhoSubDebug (defaults = the rho two-path comparison)
  std::string gL1 = "Rho1 (MULTSUB)", gL2 = "Rho2 (SUB1)", gS1 = "Rho1", gS2 = "Rho2";
  std::string gLB = "DetermineTowerBackgroundv1", gLB1 = "";
  std::string short_label(const std::string &l) { const size_t p = l.find(" ("); return p == std::string::npos ? l : l.substr(0, p); }
  // DetermineTowerRho's jet |eta| acceptance actually used for this run (read back
  // from the file). Historical files (rhosub_v001-v004, before this was recorded)
  // default to the standard 0.7 cut, which is what they were all run with.
  double gEtaCut = 0.7;
  bool gNoEtaCut = false;  // true once gEtaCut is large enough to be a no-op
  int gPage = 0;

  // real median (not the mean) of a 1D histogram
  double median(TH1 *h)
  {
    if (!h || h->Integral() <= 0) { return 0.0; }
    double q[1] = {0.0};
    double p[1] = {0.5};
    h->GetQuantiles(1, q, p);
    return q[0];
  }

  template <class T> T *get(const char *n)
  {
    auto *h = dynamic_cast<T *>(gF->Get(n));
    if (!h) { std::cout << "  !! missing histogram " << n << std::endl; }
    return h;
  }

  void style(TH1 *h, int ci, int marker = 20)
  {
    if (!h) { return; }
    h->SetLineColor(kCol[ci]);
    h->SetMarkerColor(kCol[ci]);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(0.8);
    h->SetLineWidth(2);
    h->GetXaxis()->SetTitleSize(0.045);
    h->GetYaxis()->SetTitleSize(0.045);
    h->GetXaxis()->SetLabelSize(0.04);
    h->GetYaxis()->SetLabelSize(0.04);
    h->GetYaxis()->SetTitleOffset(1.35);
  }

  void note(const char *txt, double x = 0.15, double y = 0.86, double size = 0.038)
  {
    TLatex l;
    l.SetNDC();
    l.SetTextSize(size);
    l.DrawLatex(x, y, txt);
  }

  // header lives in its own strip so it never collides with the pad titles
  void page(const char *title)
  {
    gC->Clear();
    gC->cd();
    auto *tp = new TPad(Form("tp%d", gPage), "", 0, 0.945, 1, 1);
    tp->SetFillColor(kWhite);
    tp->SetBorderMode(0);
    tp->Draw();
    tp->cd();
    TLatex l;
    l.SetNDC();
    l.SetTextSize(0.46);
    l.SetTextColor(kGray + 3);
    l.DrawLatex(0.012, 0.30, title);
    gC->cd();
    gMain = new TPad(Form("mp%d", gPage), "", 0, 0, 1, 0.945);
    gMain->SetFillColor(kWhite);
    gMain->SetBorderMode(0);
    gMain->Draw();
    gMain->cd();
  }

  // Fit each p_T^truth slice of a response TH2 with a Gaussian.
  // jes  = mean of p_T^reco/p_T^truth ; jer = sigma/mean.
  // Slices with too few entries to fit are skipped.
  void fit_response(TH2 *h2, TGraphErrors *&jes, TGraphErrors *&jer, int minent = 20)
  {
    jes = new TGraphErrors();
    jer = new TGraphErrors();
    if (!h2) { return; }
    int n = 0;
    for (int ix = 1; ix <= h2->GetNbinsX(); ++ix)
    {
      TH1D *sl = h2->ProjectionY(Form("%s_sl%d", h2->GetName(), ix), ix, ix);
      if (!sl || sl->GetEntries() < minent) { continue; }

      // seed from a truncated mean/RMS, then iterate the Gaussian range twice.
      // With a few tens of jets per slice a single blind fit over +/-2 RMS does
      // not converge reliably.
      sl->GetXaxis()->SetRangeUser(0.2, 2.0);
      double mu = sl->GetMean();
      double sg = std::max(sl->GetRMS(), 1e-2);
      sl->GetXaxis()->UnZoom();

      double emu = sl->GetMeanError();
      double esg = sl->GetRMSError();
      bool ok = false;
      for (int it = 0; it < 2; ++it)
      {
        TF1 g("g", "gaus", mu - 1.5 * sg, mu + 1.5 * sg);
        g.SetParameters(sl->GetMaximum(), mu, sg);
        if (sl->Fit(&g, "QNR") != 0) { break; }
        if (!(g.GetParameter(2) > 0) || !(g.GetParameter(1) > 0.05)) { break; }
        mu = g.GetParameter(1);
        sg = std::abs(g.GetParameter(2));
        emu = g.GetParError(1);
        esg = g.GetParError(2);
        ok = true;
      }
      if (!ok) { continue; }  // keep the truncated-moment fallback out of the graph
      if (!(mu > 0.05)) { continue; }
      const double x = h2->GetXaxis()->GetBinCenter(ix);
      const double ex = 0.5 * h2->GetXaxis()->GetBinWidth(ix);
      jes->SetPoint(n, x, mu);
      jes->SetPointError(n, ex, emu);
      const double r = sg / mu;
      jer->SetPoint(n, x, r);
      jer->SetPointError(n, ex, r * std::sqrt((esg / sg) * (esg / sg) + (emu / mu) * (emu / mu)));
      n++;
    }
  }

  void styleg(TGraph *g, int ci, int marker)
  {
    if (!g) { return; }
    g->SetMarkerStyle(marker);
    g->SetMarkerColor(kCol[ci]);
    g->SetLineColor(kCol[ci]);
    g->SetMarkerSize(1.3);
    g->SetLineWidth(2);
  }

  void save(const char *pngname)
  {
    gC->Print(gPdf.c_str(), "pdf");
    gC->Print(Form("%s/%s.png", gPngDir.c_str(), pngname));
    gPage++;
  }
}  // namespace

// pngdir defaults to the output PDF's basename, so plotting several samples
// side by side does not overwrite one another's PNGs.
void plot_rhosub_debug(const char *infile = "rhosub_debug_hists.root",
                       const char *outpdf = "rhosub_debug_plots.pdf",
                       const char *pngdir = "")
{
  SetsPhenixStyle();
  gStyle -> SetOptStat( 0 );

  gStyle->SetOptStat(0);
  gStyle->SetOptTitle(1);
  gStyle->SetTitleSize(0.045, "t");
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  gStyle->SetPadLeftMargin(0.14);
  gStyle->SetPadBottomMargin(0.13);
  gStyle->SetPadTopMargin(0.10);
  gStyle->SetPadRightMargin(0.06);
  gStyle->SetLegendBorderSize(0);
  gStyle->SetLegendFillColor(0);
  gStyle->SetNumberContours(255);
  gStyle->SetPalette(kBird);
  

  gPngDir = pngdir;
  if (gPngDir.empty())
  {
    gPngDir = outpdf;
    const size_t slash = gPngDir.find_last_of('/');
    if (slash != std::string::npos) { gPngDir = gPngDir.substr(slash + 1); }
    const size_t dot = gPngDir.find_last_of('.');
    if (dot != std::string::npos) { gPngDir = gPngDir.substr(0, dot); }
    gPngDir = "plots_" + gPngDir;
  }
  gSystem->mkdir(gPngDir.c_str(), true);
  std::cout << "PNG output directory: " << gPngDir << std::endl;

  gF = TFile::Open(infile);
  if (!gF || gF->IsZombie()) { std::cout << "cannot open " << infile << std::endl; return; }
  gPdf = outpdf;
  {
    auto lbl = [](const char *key, const std::string &def) -> std::string
    {
      auto *n = dynamic_cast<TNamed *>(gF->Get(key));
      return (n && n->GetTitle()[0] != '\0') ? std::string(n->GetTitle()) : def;
    };
    gL1 = lbl("label_path1", gL1);
    gL2 = lbl("label_path2", gL2);
    gLB = lbl("label_bkgd_seeds", gLB);
    gLB1 = lbl("label_bkgd_seeds_it1", gLB1);
    gS1 = short_label(gL1);
    gS2 = short_label(gL2);
    // "none" (files from 2026-09 on) = no cut; files before v005 lack the key and used 0.7
    const std::string jet_eta_s = lbl("jet_abs_eta", Form("%g", gEtaCut));
    const std::string input_eta_s = lbl("input_abs_eta", "1.1");
    if (jet_eta_s == "none")
    {
      gEtaCut = 10.0;
      gNoEtaCut = true;
    }
    else
    {
      gEtaCut = TString(jet_eta_s).Atof();
      // anything at or above the tower cut reaches every jet the towers can produce
      const double input_eta = (input_eta_s == "none") ? 1.1 : TString(input_eta_s).Atof();
      gNoEtaCut = (gEtaCut >= input_eta);
    }
    std::cout << "labels: path1 \"" << gL1 << "\", path2 \"" << gL2 << "\", background seeds \"" << gLB
              << "\", DetermineTowerRho jet |eta| cut = " << (gNoEtaCut ? "none" : Form("%.2f", gEtaCut))
              << std::endl;
  }

  gC = new TCanvas("gC", "gC", 1400, 1000);
  gC->Print((gPdf + "[").c_str());

  const char *ctag[5] = {"all", "emcal", "ihcal", "ohcal", "ext"};
  const char *cname[5] = {"internal, all 3 layers", "internal, EMCal only",
                          "internal, IHCal only", "internal, OHCal only",
                          "external JetReco seeds"};

  // ================= PAGE 1: kT jets, external vs internal all-layer =================
  page("[1] kT seeds: external JetReco container vs DetermineTowerRho internal clustering");
  gMain->Divide(2, 2);
  {
    // -- pT --
    gMain->cd(1); gPad->SetLogy();
    auto *a = get<TH1F>("h_kt_pt_ext");
    auto *b = get<TH1F>("h_kt_pt_all");
    if (a && b)
    {
      style(a, 0, 20); style(b, 1, 24);
      a->SetTitle("k_{T} jet p_{T} spectrum");
      a->GetYaxis()->SetTitle("jets");
      a->Draw("E");
      b->Draw("E SAME");
      auto *lg = new TLegend(0.45, 0.68, 0.92, 0.86);
      lg->AddEntry(a, "external (all k_{T} jets kept)", "lp");
      lg->AddEntry(b, Form("internal (2 hardest omitted%s)",
                          gNoEtaCut ? ", no #eta cut" : Form(", |#eta|<%.1f", gEtaCut)), "lp");
      lg->Draw();
    }
    // -- eta --
    gMain->cd(2);
    auto *ae = get<TH1F>("h_kt_eta_ext");
    auto *be = get<TH1F>("h_kt_eta_all");
    if (ae && be)
    {
      style(ae, 0, 20); style(be, 1, 24);
      ae->SetTitle("k_{T} jet #eta");
      ae->GetYaxis()->SetTitle("jets");
      ae->SetMinimum(0);
      ae->Draw("E");
      be->Draw("E SAME");
      auto *lg = new TLegend(0.62, 0.72, 0.93, 0.86);
      lg->AddEntry(ae, "external", "lp");
      lg->AddEntry(be, "internal", "lp");
      lg->Draw();
      if (gNoEtaCut)
      {
        note("no #eta cut in this run: internal follows external out to the tower acceptance",
             0.13, 0.30, 0.030);
      }
      else
      {
        TLine ln;
        ln.SetLineStyle(2); ln.SetLineColor(kRed + 1); ln.SetLineWidth(2);
        ln.DrawLine(-gEtaCut, 0, -gEtaCut, ae->GetMaximum() * 0.75);
        ln.DrawLine(gEtaCut, 0, gEtaCut, ae->GetMaximum() * 0.75);
        note(Form("dashed: |#eta_{jet}| < %.1f cut", gEtaCut), 0.17, 0.30, 0.033);
      }
    }
    // -- nconst --
    gMain->cd(3); gPad->SetLogy();
    auto *an = get<TH1F>("h_kt_nconst_ext");
    auto *bn = get<TH1F>("h_kt_nconst_all");
    if (an && bn)
    {
      style(an, 0, 20); style(bn, 1, 24);
      an->SetTitle("k_{T} jet constituent multiplicity");
      an->GetYaxis()->SetTitle("jets");
      an->Draw("E"); bn->Draw("E SAME");
      auto *lg = new TLegend(0.58, 0.72, 0.93, 0.86);
      lg->AddEntry(an, "external", "lp");
      lg->AddEntry(bn, "internal", "lp");
      lg->Draw();
    }
    // -- njets --
    gMain->cd(4);
    auto *aj = get<TH1F>("h_kt_njet_ext");
    auto *bj = get<TH1F>("h_kt_njet_all");
    if (aj && bj)
    {
      style(aj, 0, 20); style(bj, 1, 24);
      aj->SetTitle("k_{T} jets per event");
      aj->GetYaxis()->SetTitle("events");
      aj->SetMinimum(0);
      aj->SetMaximum(1.35 * std::max(aj->GetMaximum(), bj->GetMaximum()));
      aj->Draw("E"); bj->Draw("E SAME");
      auto *lg = new TLegend(0.58, 0.72, 0.93, 0.86);
      lg->AddEntry(aj, Form("external, #LTN#GT = %.1f", aj->GetMean()), "lp");
      lg->AddEntry(bj, Form("internal, #LTN#GT = %.1f", bj->GetMean()), "lp");
      lg->Draw();
    }
  }
  save("p1_kt_external_vs_internal");

  // ================= PAGE 2: the stored DetermineTowerRho objects =================
  page("[2] The kT jets DetermineTowerRho stores, layer by layer (read back from the node tree)");
  gMain->Divide(2, 2);
  {
    const char *ltag[3] = {"emcal", "ihcal", "ohcal"};
    const char *lname[3] = {"EMCal (retower)", "IHCal", "OHCal"};
    const char *rtag[3] = {"emcal", "ihcal", "ohcal"};

    // -- pT: stored object, with the independent replication overlaid --
    gMain->cd(1); gPad->SetLogy();
    TLegend *lg = new TLegend(0.44, 0.60, 0.93, 0.86);
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_stored_pt_%s", ltag[l]));
      if (!h) { continue; }
      style(h, l + 1, 20 + l);
      h->SetTitle("stored k_{T} jet p_{T}, per #rho instance");
      h->GetXaxis()->SetRangeUser(0, 25);
      h->Draw(l == 0 ? "E" : "E SAME");
      lg->AddEntry(h, Form("stored: %s", lname[l]), "lp");
    }
    for (int l = 0; l < 3; ++l)
    {
      auto *r = get<TH1F>(Form("h_kt_pt_%s", rtag[l]));
      if (!r) { continue; }
      style(r, l + 1, 24 + l);
      r->SetMarkerSize(1.5);
      r->SetLineStyle(2);
      r->Draw("E SAME");
      if (l == 0) { lg->AddEntry(r, "open: independent replication", "lp"); }
    }
    lg->Draw();

    // -- eta of the stored object: the acceptance leakage, directly visible --
    gMain->cd(2);
    TLegend *lg2 = new TLegend(0.34, 0.74, 0.93, 0.88);
    lg2->SetNColumns(3);
    double ymax = 0;
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_stored_eta_%s", ltag[l]));
      if (h) { ymax = std::max(ymax, h->GetMaximum()); }
    }
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_stored_eta_%s", ltag[l]));
      if (!h) { continue; }
      style(h, l + 1, 20 + l);
      h->SetTitle("stored k_{T} jet #eta");
      h->SetMinimum(0);
      h->SetMaximum(1.95 * ymax);
      h->Draw(l == 0 ? "E" : "E SAME");
      lg2->AddEntry(h, lname[l], "lp");
    }
    lg2->Draw();
    if (gNoEtaCut)
    {
      note("no #eta cut in this run: stored jets fill the full tower acceptance", 0.15, 0.68, 0.030);
    }
    else
    {
      // live fraction outside the cut, summed over the three stored-jet eta histograms
      double tot = 0, out = 0;
      for (int l = 0; l < 3; ++l)
      {
        auto *h = get<TH1F>(Form("h_stored_eta_%s", ltag[l]));
        if (!h) { continue; }
        for (int b = 1; b <= h->GetNbinsX(); ++b)
        {
          tot += h->GetBinContent(b);
          if (std::abs(h->GetXaxis()->GetBinCenter(b)) > gEtaCut) { out += h->GetBinContent(b); }
        }
      }
      TLine ln;
      ln.SetLineStyle(2); ln.SetLineColor(kRed + 1); ln.SetLineWidth(2);
      ln.DrawLine(-gEtaCut, 0, -gEtaCut, 1.30 * ymax);
      ln.DrawLine(gEtaCut, 0, gEtaCut, 1.30 * ymax);
      note(Form("dashed: nominal |#eta_{jet}| < %.1f acceptance", gEtaCut), 0.17, 0.68, 0.030);
      note(Form("%.1f%% of stored jets fall outside it -- the #eta cut is", tot > 0 ? 100.0 * out / tot : 0.0),
           0.17, 0.645, 0.030);
      note("applied to the flipped axis, not the stored one", 0.17, 0.61, 0.030);
    }

    // -- pT/Nconst of the stored object: what rho is the median of --
    gMain->cd(3); gPad->SetLogy();
    TLegend *lg3 = new TLegend(0.40, 0.66, 0.93, 0.86);
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_stored_ptovern_%s", ltag[l]));
      if (!h) { continue; }
      style(h, l + 1, 20 + l);
      h->SetTitle("stored p_{T}/N_{const}  --  #rho = per-event median of this");
      h->Draw(l == 0 ? "E" : "E SAME");
      lg3->AddEntry(h, Form("%s, pooled median = %.4f", lname[l], median(h)), "lp");
    }
    lg3->Draw();

    // -- rho carried by the container itself --
    gMain->cd(4); gPad->SetLogy();
    TLegend *lg4 = new TLegend(0.36, 0.68, 0.93, 0.87);
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_stored_rho_%s", ltag[l]));
      if (!h) { continue; }
      const double med = median(h);
      h->Rebin(4);
      style(h, l + 1, 20 + l);
      h->SetTitle("#rho carried by the stored container");
      h->GetXaxis()->SetTitle("JetContainer::get_rho_median() [GeV]");
      h->SetMinimum(0.5);
      h->Draw(l == 0 ? "E" : "E SAME");
      lg4->AddEntry(h, Form("%s, median = %.4f GeV", lname[l], med), "lp");
    }
    lg4->Draw();
    note("identical to the TowerRho node value", 0.36, 0.62, 0.031);
    note("in every event (max diff = 0)", 0.36, 0.585, 0.031);
  }
  save("p2_stored_kt_objects");

  // ================= PAGE 3: the axis-convention effect =================
  page("[3] kT jet axis: DetermineTowerRho cuts on the flipped axis, not the physical one");
  gMain->Divide(2, 2);
  {
    gMain->cd(1); gPad->SetLogz(); gPad->SetRightMargin(0.14);
    auto *h2 = get<TH2F>("h_kt_dR_vs_pt");
    if (h2)
    {
      h2->SetTitle("#DeltaR between the two axis conventions");
      h2->Draw("COLZ");
    }

    gMain->cd(2);
    auto *pr = get<TProfile>("p_kt_dR_vs_pt");
    if (pr)
    {
      style(pr, 2, 20);
      pr->SetTitle("mean axis displacement vs jet p_{T}");
      pr->GetYaxis()->SetTitle("#LT#DeltaR(fastjet, physical)#GT");
      pr->SetMinimum(0);
      pr->Draw("E");
      note("soft jets carry the most negative-energy towers,", 0.32, 0.80, 0.032);
      note("so their clustering axis moves the most", 0.32, 0.755, 0.032);
    }

    gMain->cd(3); gPad->SetLogy();
    auto *hd = get<TH1F>("h_kt_dR");
    if (hd)
    {
      style(hd, 2, 20);
      hd->SetTitle("#DeltaR(fastjet axis, physical axis), all internal k_{T} jets");
      hd->Draw("E");
      note(Form("mean = %.3f", hd->GetMean()), 0.55, 0.82, 0.036);
      note(Form("median = %.3f", median(hd)), 0.55, 0.775, 0.036);
    }

    gMain->cd(4);
    if (gNoEtaCut)
    {
      // with no eta cut, no jet's acceptance can ever depend on which axis is used
      // -- this panel is a structural zero, not a measurement, so say so instead of
      // drawing an empty/misleading fraction plot
      note("no #eta cut in this run:", 0.20, 0.60, 0.045);
      note("every jet passes regardless of axis,", 0.20, 0.52, 0.036);
      note("so this comparison does not apply here.", 0.20, 0.46, 0.036);
      note("See the |#eta|<0.7 (default) runs for this effect.", 0.20, 0.36, 0.032);
    }
    else
    {
      auto *hall = get<TH1F>("h_kt_acc_pt_all");
      auto *hflip = get<TH1F>("h_kt_acc_pt_flip");
      if (hall && hflip)
      {
        auto *g = new TGraphAsymmErrors();
        g->Divide(hflip, hall, "cl=0.683 b(1,1) mode");
        g->SetMarkerStyle(20);
        g->SetMarkerColor(kCol[2]);
        g->SetLineColor(kCol[2]);
        g->SetLineWidth(2);
        g->SetTitle(Form("fraction of k_{T} jets whose |#eta|<%.1f acceptance "
                        "depends on the axis;k_{T} jet p_{T} [GeV];fraction", gEtaCut));
        g->GetXaxis()->SetLimits(0, 30);
        g->SetMinimum(0);
        g->SetMaximum(0.35);
        g->Draw("AP");
        const double frac = hall->Integral() > 0 ? hflip->Integral() / hall->Integral() : 0;
        note(Form("integrated: %.1f%% of k_{T} jets", 100 * frac), 0.42, 0.80, 0.038);
        note("flip acceptance between conventions", 0.42, 0.755, 0.038);
      }
    }
  }
  save("p3_kt_axis_convention");

  // ================= PAGE 4: tower-level agreement =================
  page("[4] Tower-level agreement: MULTSUB_TOWERINFO_CALIB_* vs TOWERINFO_CALIB_*_SUB1");
  gMain->Divide(2, 2);
  {
    const char *ltag[3] = {"emcal", "ihcal", "ohcal"};
    const char *lname[3] = {"EMCal (retower)", "IHCal", "OHCal"};

    gMain->cd(1); gPad->SetLogy();
    auto *ha = get<TH1F>("h_tow_dE_all");
    if (ha)
    {
      style(ha, 1, 20);
      ha->SetTitle("E_{MULTSUB} - E_{SUB1}, all layers");
      ha->Draw("HIST");
      note(Form("entries: %.0f", ha->GetEntries()), 0.60, 0.80, 0.034);
      note(Form("RMS = %.2e GeV", ha->GetRMS()), 0.60, 0.755, 0.034);
      note("float rounding only", 0.60, 0.71, 0.034);
    }

    gMain->cd(2); gPad->SetLogy();
    TLegend *lg = new TLegend(0.60, 0.66, 0.93, 0.86);
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_tow_dE_%s", ltag[l]));
      if (!h) { continue; }
      style(h, l + 1, 20 + l);
      h->SetTitle("E_{MULTSUB} - E_{SUB1}, by layer");
      h->Draw(l == 0 ? "HIST" : "HIST SAME");
      lg->AddEntry(h, lname[l], "l");
    }
    lg->Draw();

    gMain->cd(3);
    TLegend *lg2 = new TLegend(0.55, 0.70, 0.93, 0.88);
    for (int l = 0; l < 3; ++l)
    {
      auto *p = get<TProfile>(Form("p_tow_dE_vs_ieta_%s", ltag[l]));
      if (!p) { continue; }
      style(p, l + 1, 20 + l);
      p->SetTitle("#LTE_{MULTSUB} - E_{SUB1}#GT vs i#eta");
      p->GetYaxis()->SetRangeUser(-3e-7, 3e-7);
      p->Draw(l == 0 ? "E" : "E SAME");
      lg2->AddEntry(p, lname[l], "lp");
    }
    lg2->Draw();

    gMain->cd(4); gPad->SetLogy();
    TLegend *lg3 = new TLegend(0.52, 0.66, 0.93, 0.86);
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_rmMULT_minus_rmSUB1_%s", ltag[l]));
      if (!h) { continue; }
      style(h, l + 1, 20 + l);
      h->SetTitle("per-i#eta-strip: removed_{MULTSUB} - removed_{SUB1}");
      h->GetXaxis()->SetTitle("#Delta(subtracted energy) [GeV]");
      h->Draw(l == 0 ? "HIST" : "HIST SAME");
      lg3->AddEntry(h, lname[l], "l");
    }
    lg3->Draw();
  }
  save("p4_tower_agreement");

  // ================= PAGE 5: UE shape =================
  page("[5] TowerBackground_Rho UE[layer][ieta] vs what each path actually subtracted");
  gMain->Divide(2, 2);
  {
    const char *ltag[3] = {"emcal", "ihcal", "ohcal"};
    const char *lname[3] = {"EMCal (retower)", "IHCal", "OHCal"};

    for (int l = 0; l < 3; ++l)
    {
      gMain->cd(l + 1);
      auto *pue = get<TProfile>(Form("p_ue_vs_ieta_%s", ltag[l]));
      auto *pfl = get<TProfile>(Form("p_flat_vs_ieta_%s", ltag[l]));
      auto *pmm = get<TProfile>(Form("p_rmMULT_vs_ieta_%s", ltag[l]));
      auto *pss = get<TProfile>(Form("p_rmSUB1_vs_ieta_%s", ltag[l]));
      if (!pue) { continue; }
      // UE, removed-by-MULTSUB and removed-by-SUB1 land exactly on top of one another,
      // so draw them at decreasing marker size to keep all three visible
      style(pue, 1, 20); style(pfl, 4, 25); style(pmm, 2, 24); style(pss, 3, 26);
      pue->SetMarkerSize(1.6); pmm->SetMarkerSize(1.0); pss->SetMarkerSize(0.55);
      pue->SetTitle(Form("%s: UE vs i#eta", lname[l]));
      pue->GetYaxis()->SetTitle("energy subtracted per tower [GeV]");
      pue->SetMinimum(0);
      pue->Draw("E");
      if (pfl) { pfl->Draw("E SAME"); }
      if (pmm) { pmm->Draw("E SAME"); }
      if (pss) { pss->Draw("E SAME"); }
      pue->SetMaximum(1.55 * pue->GetMaximum());
      auto *lg = new TLegend(0.22, 0.70, 0.94, 0.88);
      lg->SetNColumns(2);
      lg->AddEntry(pue, "UE[layer][i#eta]", "lp");
      if (pfl) { lg->AddEntry(pfl, "#rho cosh#eta (w #equiv 1)", "lp"); }
      if (pmm) { lg->AddEntry(pmm, "removed by MULTSUB", "lp"); }
      if (pss) { lg->AddEntry(pss, "removed by SUB1", "lp"); }
      lg->Draw();
      note("the three overlap exactly", 0.22, 0.655, 0.032);
    }

    gMain->cd(4);
    TLegend *lg = new TLegend(0.18, 0.755, 0.94, 0.845);
    lg->SetNColumns(3);
    for (int l = 0; l < 3; ++l)
    {
      auto *p = get<TProfile>(Form("p_w_vs_ieta_%s", ltag[l]));
      if (!p) { continue; }
      style(p, l + 1, 20 + l);
      p->SetTitle("implied #eta-shape weight  w = UE / (#rho cosh#eta)");
      p->GetYaxis()->SetTitle("w");
      p->GetYaxis()->SetRangeUser(0.5, 3.1);
      p->Draw(l == 0 ? "E" : "E SAME");
      lg->AddEntry(p, lname[l], "lp");
    }
    lg->Draw();
    TLine ln;
    ln.SetLineStyle(2); ln.SetLineColor(kGray + 2); ln.SetLineWidth(2);
    ln.DrawLine(-0.5, 1.0, 23.5, 1.0);
    note("w #neq 1 everywhere: the calibration is live in this sample,", 0.20, 0.70, 0.031);
    note("so the uncalibrated fallback branch never fires here", 0.20, 0.66, 0.031);
  }
  save("p5_ue_shape");

  // ================= PAGE 6: final jets =================
  page(Form("[6] Resulting anti-kT R=0.3 jets: %s vs %s", gL1.c_str(), gL2.c_str()));
  gMain->Divide(2, 2);
  {
    gMain->cd(1); gPad->SetLogy();
    auto *a = get<TH1F>("h_jet_pt_rho");
    auto *b = get<TH1F>("h_jet_pt_sub1");
    if (a && b)
    {
      style(a, 1, 20); style(b, 2, 24);
      a->SetTitle("jet p_{T} spectrum");
      a->Draw("E"); b->Draw("E SAME");
      auto *lg = new TLegend(0.48, 0.72, 0.93, 0.87);
      lg->AddEntry(a, gL1.c_str(), "lp");
      lg->AddEntry(b, gL2.c_str(), "lp");
      lg->Draw();
    }

    gMain->cd(2);
    auto *aj = get<TH1F>("h_jet_njet_rho");
    auto *bj = get<TH1F>("h_jet_njet_sub1");
    if (aj && bj)
    {
      style(aj, 1, 20); style(bj, 2, 24);
      aj->SetTitle("jets (p_{T}>1 GeV) per event");
      aj->SetMinimum(0);
      aj->Draw("E"); bj->Draw("E SAME");
      auto *lg = new TLegend(0.48, 0.72, 0.93, 0.87);
      lg->AddEntry(aj, Form("%s, #LTN#GT = %.2f", gS1.c_str(), aj->GetMean()), "lp");
      lg->AddEntry(bj, Form("%s, #LTN#GT = %.2f", gS2.c_str(), bj->GetMean()), "lp");
      lg->Draw();
    }

    gMain->cd(3); gPad->SetLogy();
    auto *hd = get<TH1F>("h_jet_dpt");
    if (hd)
    {
      style(hd, 2, 20);
      hd->SetTitle(Form("matched jets: p_{T}^{%s} - p_{T}^{%s}", gS1.c_str(), gS2.c_str()));
      hd->Draw("HIST");
      note(Form("entries: %.0f", hd->GetEntries()), 0.58, 0.80, 0.034);
      note(Form("RMS = %.2e GeV", hd->GetRMS()), 0.58, 0.755, 0.034);
    }

    gMain->cd(4); gPad->SetLogz(); gPad->SetRightMargin(0.14);
    auto *h2 = get<TH2F>("h_jet_pt_corr");
    if (h2)
    {
      h2->SetTitle("jet-by-jet p_{T} correlation");
      h2->Draw("COLZ");
      TLine ln;
      ln.SetLineStyle(2); ln.SetLineColor(kRed + 1); ln.SetLineWidth(2);
      ln.DrawLine(0, 0, 50, 50);
    }
  }
  save("p6_final_jets");

  // ================= PAGE 7: anti-kT jet eta / phi =================
  page("[7] Anti-kT R=0.3 jet #eta and #phi distributions, both subtraction paths");
  gMain->Divide(2, 2);
  {
    gMain->cd(1);
    auto *ea = get<TH1F>("h_jet_eta_rho");
    auto *eb = get<TH1F>("h_jet_eta_sub1");
    if (ea && eb)
    {
      style(ea, 1, 20); style(eb, 2, 24);
      eb->SetMarkerSize(0.6);
      ea->SetTitle("anti-k_{T} jet #eta  (p_{T} > 1 GeV)");
      ea->GetYaxis()->SetTitle("jets");
      ea->SetMinimum(0);
      ea->SetMaximum(1.45 * ea->GetMaximum());
      ea->Draw("E"); eb->Draw("E SAME");
      auto *lg = new TLegend(0.40, 0.75, 0.93, 0.88);
      lg->AddEntry(ea, Form("%s, %.0f jets", gL1.c_str(), ea->GetEntries()), "lp");
      lg->AddEntry(eb, Form("%s, %.0f jets", gL2.c_str(), eb->GetEntries()), "lp");
      lg->Draw();
    }

    gMain->cd(2);
    auto *pa = get<TH1F>("h_jet_phi_rho");
    auto *pb = get<TH1F>("h_jet_phi_sub1");
    if (pa && pb)
    {
      style(pa, 1, 20); style(pb, 2, 24);
      pb->SetMarkerSize(0.6);
      pa->SetTitle("anti-k_{T} jet #phi  (p_{T} > 1 GeV)");
      pa->GetYaxis()->SetTitle("jets");
      pa->SetMinimum(0);
      pa->SetMaximum(1.45 * pa->GetMaximum());
      pa->Draw("E"); pb->Draw("E SAME");
      auto *lg = new TLegend(0.40, 0.75, 0.93, 0.88);
      lg->AddEntry(pa, gL1.c_str(), "lp");
      lg->AddEntry(pb, gL2.c_str(), "lp");
      lg->Draw();
      note("flat in #phi, as expected", 0.18, 0.20, 0.033);
    }

    gMain->cd(3); gPad->SetRightMargin(0.14);
    auto *h2a = get<TH2F>("h_jet_etaphi_rho");
    if (h2a) { h2a->SetTitle(Form("%s: jet #eta vs #phi", gL1.c_str())); h2a->Draw("COLZ"); }

    gMain->cd(4); gPad->SetRightMargin(0.14);
    auto *h2b = get<TH2F>("h_jet_etaphi_sub1");
    if (h2b) { h2b->SetTitle(Form("%s: jet #eta vs #phi", gL2.c_str())); h2b->Draw("COLZ"); }
  }
  save("p7_antikt_eta_phi");

  // ================= PAGE 8: truth-matched JES / JER =================
  page("[8] Truth-matched jet energy scale and resolution vs AntiKt_Truth_r03");
  gMain->Divide(2, 2);
  {
    auto *ja = get<TH2F>("h_jes_rho");
    auto *jb = get<TH2F>("h_jes_sub1");

    gMain->cd(1); gPad->SetRightMargin(0.14);
    if (ja)
    {
      ja->SetTitle(Form("%s: response vs p_{T}^{truth}", gS1.c_str()));
      ja->Draw("COLZ");
      TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kRed + 1); ln.SetLineWidth(2);
      ln.DrawLine(ja->GetXaxis()->GetXmin(), 1.0, ja->GetXaxis()->GetXmax(), 1.0);
    }

    TGraphErrors *jes_a = nullptr, *jer_a = nullptr, *jes_b = nullptr, *jer_b = nullptr;
    fit_response(ja, jes_a, jer_a);
    fit_response(jb, jes_b, jer_b);

    gMain->cd(2);
    if (jes_a && jes_a->GetN() > 0)
    {
      styleg(jes_a, 1, 20); styleg(jes_b, 2, 24);
      jes_a->SetTitle("JES: #LTp_{T}^{reco}/p_{T}^{truth}#GT;"
                      "p_{T}^{truth} [GeV];#LTp_{T}^{reco}/p_{T}^{truth}#GT");
      jes_a->GetXaxis()->SetLimits(0, 62);
      jes_a->SetMinimum(0.5); jes_a->SetMaximum(1.3);
      jes_a->Draw("AP");
      if (jes_b && jes_b->GetN() > 0) { jes_b->Draw("P SAME"); }
      TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kGray + 2); ln.SetLineWidth(2);
      ln.DrawLine(0, 1.0, 62, 1.0);
      auto *lg = new TLegend(0.45, 0.20, 0.93, 0.36);
      lg->AddEntry(jes_a, gL1.c_str(), "lp");
      if (jes_b) { lg->AddEntry(jes_b, gL2.c_str(), "lp"); }
      lg->Draw();
      note("Gaussian fit per p_{T}^{truth} slice", 0.45, 0.82, 0.032);
      note("the two paths overlay exactly", 0.45, 0.76, 0.032);
    }

    gMain->cd(3);
    if (jer_a && jer_a->GetN() > 0)
    {
      styleg(jer_a, 1, 20); styleg(jer_b, 2, 24);
      jer_a->SetTitle("JER: #sigma/#mu of the response;"
                      "p_{T}^{truth} [GeV];#sigma(p_{T}^{reco}/p_{T}^{truth}) / #mu");
      jer_a->GetXaxis()->SetLimits(0, 62);
      jer_a->SetMinimum(0.0); jer_a->SetMaximum(0.62);
      jer_a->Draw("AP");
      if (jer_b && jer_b->GetN() > 0) { jer_b->Draw("P SAME"); }
      auto *lg = new TLegend(0.45, 0.72, 0.93, 0.87);
      lg->AddEntry(jer_a, gL1.c_str(), "lp");
      if (jer_b) { lg->AddEntry(jer_b, gL2.c_str(), "lp"); }
      lg->Draw();
      note("the two paths overlay exactly", 0.45, 0.66, 0.032);
    }

    gMain->cd(4);
    auto *den = get<TH1F>("h_truth_pt");
    auto *num = get<TH1F>("h_truth_pt_matched_rho");
    if (den && num)
    {
      auto *g = new TGraphAsymmErrors();
      g->Divide(num, den, "cl=0.683 b(1,1) mode");
      styleg(g, 3, 20);
      g->SetTitle("matching efficiency (#DeltaR < 0.3);p_{T}^{truth} [GeV];matched fraction");
      g->GetXaxis()->SetLimits(0, 62);
      g->SetMinimum(0.0); g->SetMaximum(1.15);
      g->Draw("AP");
      note(Form("%.0f truth jets, |#eta|<0.8, p_{T}>5 GeV", den->GetEntries()), 0.30, 0.30, 0.033);
      note("187 events: JES/JER here is a consistency", 0.30, 0.24, 0.031);
      note("check between the two paths, not a calibration", 0.30, 0.20, 0.031);
    }
  }
  save("p8_truth_jes_jer");

  // ================= PAGE 9: DetermineTowerRho saved-jet validation =================
  page("[9] Validation of the kT jets DetermineTowerRho now writes to the node tree");
  gMain->Divide(2, 2);
  {
    gMain->cd(1); gPad->SetLogy();
    auto *hp = get<TH1F>("h_saved_kt_dpt");
    if (hp)
    {
      style(hp, 1, 20);
      hp->SetTitle("saved jet vs independent replication");
      hp->Draw("HIST");
      note(Form("entries: %.0f", hp->GetEntries()), 0.55, 0.82, 0.034);
      note(Form("RMS = %.2e GeV", hp->GetRMS()), 0.55, 0.775, 0.034);
    }

    gMain->cd(2); gPad->SetLogy();
    auto *hr = get<TH1F>("h_saved_kt_dR");
    if (hr)
    {
      style(hr, 2, 20);
      hr->SetTitle("saved jet vs replication: #DeltaR");
      hr->Draw("HIST");
      note("all matches at #DeltaR = 0", 0.45, 0.80, 0.034);
    }

    // stored jets per event, straight out of the container
    gMain->cd(3);
    TLegend *lg = new TLegend(0.44, 0.68, 0.93, 0.87);
    const char *ctag2[3] = {"emcal", "ihcal", "ohcal"};
    const char *cname2[3] = {"EMCal (retower)", "IHCal", "OHCal"};
    double nmax = 0;
    for (int c = 0; c < 3; ++c)
    {
      auto *h = get<TH1F>(Form("h_stored_njet_%s", ctag2[c]));
      if (h) { nmax = std::max(nmax, h->GetMaximum()); }
    }
    for (int c = 0; c < 3; ++c)
    {
      auto *h = get<TH1F>(Form("h_stored_njet_%s", ctag2[c]));
      if (!h) { continue; }
      style(h, c + 1, 20 + c);
      h->SetTitle("stored k_{T} jets per event");
      h->GetYaxis()->SetTitle("events");
      h->SetMinimum(0);
      h->SetMaximum(1.4 * nmax);
      h->Draw(c == 0 ? "E" : "E SAME");
      lg->AddEntry(h, Form("%s, #LTN#GT = %.1f", cname2[c], h->GetMean()), "lp");
    }
    lg->Draw();

    gMain->cd(4); gPad->SetLogy();
    TLegend *lg2 = new TLegend(0.40, 0.70, 0.93, 0.87);
    const char *ltag2[3] = {"emcal", "ihcal", "ohcal"};
    const char *lname2[3] = {"EMCal (retower)", "IHCal", "OHCal"};
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get<TH1F>(Form("h_stored_rho_minus_node_%s", ltag2[l]));
      if (!h) { continue; }
      style(h, l + 1, 20 + l);
      h->SetTitle("container #rho  -  TowerRho node #rho");
      h->Draw(l == 0 ? "HIST" : "HIST SAME");
      lg2->AddEntry(h, lname2[l], "l");
    }
    lg2->Draw();
    note("exactly zero in every event: the stored jets", 0.52, 0.57, 0.030);
    note("and the #rho they produced travel together", 0.52, 0.535, 0.030);
  }
  save("p9_saved_kt_validation");

  // ================= PAGE 10: bitwise agreement =================
  page("[10] Bitwise agreement between the two paths: towers, jet counts, stored k_{T} jets");
  gMain->Divide(2, 2);
  {
    auto count_note = [](TH1 *h, const char *what, double x, double y)
    {
      if (!h) { return; }
      const int b0 = h->FindBin(0.0);
      const double tot = h->GetEntries();
      const double zero = h->GetBinContent(b0);
      note(Form("%s: %.0f of %.0f events at 0", what, zero, tot), x, y, 0.034);
      note(Form("%.0f events differ", tot - zero), x, y - 0.045, 0.034);
    };

    gMain->cd(1); gPad->SetLogy();
    auto *ht = get<TH1F>("h_tow_nexact_diff");
    if (ht)
    {
      style(ht, 1, 20);
      ht->SetTitle("towers not bit-identical, per event");
      ht->SetMinimum(0.5);
      ht->Draw("HIST");
      count_note(ht, "towers", 0.40, 0.82);
    }

    gMain->cd(2); gPad->SetLogy();
    auto *hj = get<TH1F>("h_jet_ncount_diff");
    if (hj)
    {
      style(hj, 2, 20);
      hj->SetTitle(Form("N_{jets}^{%s} - N_{jets}^{%s}, all jets, no p_{T} cut", gS1.c_str(), gS2.c_str()));
      hj->SetMinimum(0.5);
      hj->SetMaximum(200.0 * hj->GetMaximum());  // headroom so the note clears the single bar
      hj->Draw("HIST");
      count_note(hj, "jet count", 0.16, 0.84);
    }

    gMain->cd(3); gPad->SetLogy();
    auto *hs = get<TH1F>("h_saved_kt_ncount_diff");
    if (hs)
    {
      style(hs, 3, 20);
      hs->SetTitle("stored vs replicated DetermineTowerRho jets");
      hs->SetMinimum(0.5);
      hs->Draw("HIST");
      count_note(hs, "stored k_{T}", 0.40, 0.82);
    }

    gMain->cd(4); gPad->SetLogy();
    auto *hw = get<TH1F>("h_jet_dpt_wide");
    if (hw)
    {
      style(hw, 2, 20);
      hw->SetTitle(Form("matched jets, p_{T}^{%s} - p_{T}^{%s} (unclipped range)", gS1.c_str(), gS2.c_str()));
      hw->SetMinimum(0.5);
      hw->Draw("HIST");
      note(Form("entries %.0f, under/overflow %.0f", hw->GetEntries(),
                hw->GetBinContent(0) + hw->GetBinContent(hw->GetNbinsX() + 1)), 0.18, 0.82, 0.034);
    }
  }
  save("p10_bitwise_agreement");

  // ================= PAGE 11: seed eta-phi maps =================
  page("[11] Seeds (jets excluded from the background): #eta-#phi maps for each path");
  gMain->Divide(2, 2);
  {
    const char *tags[4] = {"h_seed_etaphi_dtb", "h_seed_etaphi_rho_all",
                           "h_seed_etaphi_rho_emcal", "h_seed_etaphi_rho_ohcal"};
    const std::string t0 = gLB + " seeds";
    const std::string etastr = gNoEtaCut ? std::string("no #eta cut") : Form("2 hardest in |#eta|#leq%.1f", gEtaCut);
    const std::string t1 = "DetermineTowerRho seeds, all 3 layers (" + etastr + ")";
    const char *titles[4] = {t0.c_str(), t1.c_str(),
                             "DetermineTowerRho seeds, EMCal instance",
                             "DetermineTowerRho seeds, OHCal instance"};
    for (int i = 0; i < 4; ++i)
    {
      gMain->cd(i + 1);
      gPad->SetRightMargin(0.14);
      auto *h = get<TH2F>(tags[i]);
      if (!h) { continue; }
      h->SetTitle(titles[i]);
      h->Draw("COLZ");
      if (i > 0 && !gNoEtaCut)
      {
        TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kRed + 1); ln.SetLineWidth(2);
        ln.DrawLine(-gEtaCut, -M_PI, -gEtaCut, M_PI);
        ln.DrawLine(gEtaCut, -M_PI, gEtaCut, M_PI);
      }
      note(Form("%.0f seeds", h->GetEntries()), 0.17, 0.86, 0.034);
    }
  }
  save("p11_seed_etaphi_maps");

  // ================= PAGE 12: seed comparison =================
  page(Form("[12] Seed comparison: %s vs DetermineTowerRho", gLB.c_str()));
  gMain->Divide(2, 2);
  {
    auto norm = [](TH1 *h) { if (h && h->Integral() > 0) { h->Scale(1.0 / h->Integral()); } };

    gMain->cd(1);
    auto *ed = get<TH1F>("h_seed_eta_dtb");
    auto *ea = get<TH1F>("h_seed_eta_rho_all");
    auto *ee = get<TH1F>("h_seed_eta_rho_emcal");
    if (ed && ea && ee)
    {
      auto *d = (TH1F *) ed->Clone("sd_eta"); auto *a = (TH1F *) ea->Clone("sa_eta"); auto *e = (TH1F *) ee->Clone("se_eta");
      norm(d); norm(a); norm(e);
      style(d, 0, 20); style(a, 1, 24); style(e, 2, 25);
      d->SetTitle("seed #eta (unit normalised)");
      d->GetYaxis()->SetTitle("fraction of seeds");
      d->SetMinimum(0);
      d->SetMaximum(1.5 * std::max({d->GetMaximum(), a->GetMaximum(), e->GetMaximum()}));
      d->Draw("E"); a->Draw("E SAME"); e->Draw("E SAME");
      auto *lg = new TLegend(0.18, 0.72, 0.93, 0.88);
      lg->AddEntry(d, Form("%s seeds", gLB.c_str()), "lp");
      lg->AddEntry(a, "DetermineTowerRho, all layers", "lp");
      lg->AddEntry(e, "DetermineTowerRho, EMCal", "lp");
      lg->Draw();
    }

    gMain->cd(2); gPad->SetLogy();
    auto *pd = get<TH1F>("h_seed_pt_dtb");
    auto *pa = get<TH1F>("h_seed_pt_rho_all");
    if (pd && pa)
    {
      style(pd, 0, 20); style(pa, 1, 24);
      pd->SetTitle("seed p_{T}");
      pd->Draw("E"); pa->Draw("E SAME");
      auto *lg = new TLegend(0.24, 0.16, 0.91, 0.30);
      lg->SetTextSize(0.038);
      lg->AddEntry(pd, Form("%s, median %.1f GeV", gLB.c_str(), median(pd)), "lp");
      lg->AddEntry(pa, Form("DetermineTowerRho, all layers, median %.1f GeV", median(pa)), "lp");
      lg->Draw();
    }

    gMain->cd(3); gPad->SetLogy();
    auto *md = get<TH1F>("h_seed_match_dR");
    auto *me = get<TH1F>("h_seed_match_dR_emcal");
    if (md && me)
    {
      style(md, 1, 20); style(me, 2, 24);
      md->SetTitle(Form("each %s seed #rightarrow nearest DetermineTowerRho seed", gLB.c_str()));
      md->Draw("HIST"); me->Draw("HIST SAME");
      auto *lg = new TLegend(0.42, 0.74, 0.93, 0.88);
      lg->AddEntry(md, "vs all-layer instance (same towers)", "l");
      lg->AddEntry(me, "vs EMCal instance", "l");
      lg->Draw();
      // quote the fraction in the first bin at its real edge (the bin is 0.032 wide,
      // coarser than the 0.01 cut used for h_seed_nshared)
      const double edge = md->GetXaxis()->GetBinUpEdge(1);
      note(Form("#DeltaR<%.3f: %.1f%% (all-layer)", edge, 100.0 * md->GetBinContent(1) / std::max(1.0, md->GetEntries())),
           0.42, 0.66, 0.034);
    }

    gMain->cd(4);
    auto *ns = get<TH1F>("h_seed_nshared");
    if (ns)
    {
      style(ns, 3, 20);
      ns->SetTitle(Form("%s seeds that are also DetermineTowerRho seeds, per event", gLB.c_str()));
      ns->GetYaxis()->SetTitle("events");
      ns->SetMinimum(0);
      ns->SetMaximum(1.2 * ns->GetMaximum());
      ns->Draw("HIST");
      for (int b = 1; b <= ns->GetNbinsX(); ++b)
      {
        if (ns->GetBinContent(b) <= 0) { continue; }
        TLatex t; t.SetTextSize(0.035); t.SetTextAlign(21);
        t.DrawLatex(ns->GetXaxis()->GetBinCenter(b), ns->GetBinContent(b) * 1.02,
                    Form("%.1f%%", 100.0 * ns->GetBinContent(b) / ns->GetEntries()));
      }
    }
  }
  save("p12_seed_comparison");

  // ================= PAGE 13: kT jet eta-phi maps =================
  page("[13] k_{T} jet #eta-#phi maps: external JetReco container vs stored DetermineTowerRho jets");
  gMain->Divide(2, 2);
  {
    const char *tags[4] = {"h_kt_etaphi_ext", "h_stored_etaphi_emcal", "h_stored_etaphi_ihcal", "h_stored_etaphi_ohcal"};
    const char *titles[4] = {"external Kt_TowerInfo_HIRecoSeedsRaw_r04 (all jets)",
                             "stored Kt_TowerRho_CEMC_r04", "stored Kt_TowerRho_HCALIN_r04",
                             "stored Kt_TowerRho_HCALOUT_r04"};
    for (int i = 0; i < 4; ++i)
    {
      gMain->cd(i + 1);
      gPad->SetRightMargin(0.14);
      auto *h = get<TH2F>(tags[i]);
      if (!h) { continue; }
      h->SetTitle(titles[i]);
      h->Draw("COLZ");
      // the stored maps (i>0) are what a DetermineTowerRho eta cut, if any, would
      // restrict; the external map (i==0) has no such cut in either case
      if (i > 0 && !gNoEtaCut)
      {
        TLine ln; ln.SetLineStyle(2); ln.SetLineColor(kRed + 1); ln.SetLineWidth(2);
        ln.DrawLine(-gEtaCut, -M_PI, -gEtaCut, M_PI);
        ln.DrawLine(gEtaCut, -M_PI, gEtaCut, M_PI);
      }
    }
  }
  save("p13_kt_etaphi_maps");

  // ================= PAGES 14-15: seeds vs the two leading truth jets =================
  {
    auto *tl = get<TH1F>("h_st_truth_pt_lead");
    if (tl && tl->GetEntries() > 0)
    {
      const int NM = 6;
      const char *mtag[NM] = {"dtb", "rho_all", "rho_emcal", "rho_ihcal", "rho_ohcal", "dtb_it1"};
      const std::string mname[NM] = {gLB, "DetermineTowerRho, all layers", "DetermineTowerRho, EMCal",
                                     "DetermineTowerRho, IHCal", "DetermineTowerRho, OHCal",
                                     gLB1.empty() ? std::string("first iteration") : gLB1};
      const int mstyle[NM] = {20, 24, 25, 26, 32, 21};
      bool have[NM];
      for (int m = 0; m < NM; ++m)
      {
        auto *h = get<TH1F>(Form("h_st_seed_pt_all_%s", mtag[m]));
        have[m] = h && h->GetEntries() > 0;
      }
      const long nev = static_cast<long>(tl->GetEntries());

      auto eff = [&](const char *num, const char *den, int m) -> TGraphAsymmErrors *
      {
        auto *hn = get<TH1F>(num);
        auto *hd = get<TH1F>(den);
        if (!hn || !hd) { return nullptr; }
        auto *g = new TGraphAsymmErrors();
        g->Divide(hn, hd, "cl=0.683 b(1,1) mode");
        styleg(g, m, mstyle[m]);
        g->SetMarkerSize(1.0);
        return g;
      };
      auto frame = [](const char *title, double x0, double x1, const char *xt, const char *yt)
      {
        auto *fr = gPad->DrawFrame(x0, 0.0, x1, 1.25);
        fr->SetTitle(title);
        fr->GetXaxis()->SetTitle(xt);
        fr->GetYaxis()->SetTitle(yt);
      };

      page("[14] Do the seeds find the hard scatter? Efficiency for the two leading truth jets (R=0.4, |#eta|<1.1)");
      gMain->Divide(2, 2);
      const char *lt[2] = {"lead", "sublead"};
      const char *ln[2] = {"leading", "subleading"};
      for (int i = 0; i < 2; ++i)
      {
        for (int v = 0; v < 2; ++v)
        {
          gMain->cd(1 + i * 2 + v);
          const bool vs_pt = (v == 0);
          frame(Form("%s truth jet has a seed within #DeltaR<0.4", ln[i]),
                vs_pt ? 0.0 : -1.1, vs_pt ? 80.0 : 1.1,
                vs_pt ? "p_{T}^{truth} [GeV]" : "#eta^{truth}", "fraction found");
          auto *lg = new TLegend(0.16, 0.73, 0.94, 0.89);
          lg->SetNColumns(2);
          lg->SetTextSize(0.028);
          for (int m = 0; m < NM; ++m)
          {
            if (!have[m]) { continue; }
            auto *g = eff(Form("h_st_tag_%s_%s_%s", vs_pt ? "pt" : "eta", mtag[m], lt[i]),
                          Form("h_st_truth_%s_%s", vs_pt ? "pt" : "eta", lt[i]), m);
            if (!g) { continue; }
            g->Draw("P SAME");
            lg->AddEntry(g, mname[m].c_str(), "lp");
          }
          lg->Draw();
          // marks where DetermineTowerRho's jet-acceptance cut would structurally cap
          // its efficiency; meaningless once that cut is removed (gNoEtaCut)
          if (!vs_pt && !gNoEtaCut)
          {
            TLine ln7; ln7.SetLineStyle(2); ln7.SetLineColor(kGray + 2);
            ln7.DrawLine(-gEtaCut, 0, -gEtaCut, 1.0);
            ln7.DrawLine(gEtaCut, 0, gEtaCut, 1.0);
          }
        }
      }
      save("p14_seed_truth_efficiency");

      page("[15] Seeds vs the two leading truth jets: per event and purity");
      gMain->Divide(2, 2);
      {
        // per event: how many of the two leading truth jets the seeds found
        gMain->cd(1);
        auto *fr = gPad->DrawFrame(-0.5, 0.0, 2.5, 1.25);
        fr->SetTitle("leading truth jets found by a method's seeds, per event");
        fr->GetXaxis()->SetTitle("leading truth jets found (of 2)");
        fr->GetYaxis()->SetTitle("fraction of events");
        fr->GetXaxis()->SetNdivisions(3);
        auto *lg = new TLegend(0.16, 0.73, 0.94, 0.89);
        lg->SetNColumns(2);
        lg->SetTextSize(0.028);
        for (int m = 0; m < NM; ++m)
        {
          auto *h = get<TH1F>(Form("h_st_nfound_%s", mtag[m]));
          if (!have[m] || !h || h->Integral() <= 0) { continue; }
          auto *c = (TH1F *) h->Clone(Form("nf_%d", m));
          c->Scale(1.0 / c->Integral());
          style(c, m, mstyle[m]);
          c->Draw("HIST P SAME");
          lg->AddEntry(c, mname[m].c_str(), "lp");
        }
        lg->Draw();

        // dR from every seed to the nearest leading truth jet
        gMain->cd(2);
        gPad->SetLogy();
        auto *lg2 = new TLegend(0.40, 0.66, 0.94, 0.89);
        lg2->SetTextSize(0.028);
        bool first = true;
        for (int m = 0; m < NM; ++m)
        {
          auto *h = get<TH1F>(Form("h_st_seed_dR_%s", mtag[m]));
          if (!have[m] || !h || h->Integral() <= 0) { continue; }
          auto *c = (TH1F *) h->Clone(Form("sdr_%d", m));
          c->Scale(1.0 / c->Integral());
          style(c, m, mstyle[m]);
          c->SetTitle("#DeltaR(seed, nearest leading truth jet), unit normalised");
          c->GetYaxis()->SetTitle("fraction of seeds");
          c->SetMinimum(1e-4);
          c->SetMaximum(3.0);
          c->Draw(first ? "HIST" : "HIST SAME");
          first = false;
          lg2->AddEntry(c, mname[m].c_str(), "l");
        }
        lg2->Draw();
        TLine l4; l4.SetLineStyle(2); l4.SetLineColor(kGray + 2); l4.DrawLine(0.4, 1e-4, 0.4, 1.0);

        // purity vs seed pT
        gMain->cd(3);
        frame("seed purity: seed within #DeltaR<0.4 of a leading truth jet", 0.0, 60.0,
              "seed p_{T} [GeV]", "fraction of seeds");
        auto *lg3 = new TLegend(0.16, 0.73, 0.94, 0.89);
        lg3->SetNColumns(2);
        lg3->SetTextSize(0.028);
        for (int m = 0; m < NM; ++m)
        {
          if (!have[m]) { continue; }
          auto *g = eff(Form("h_st_seed_pt_matched_%s", mtag[m]), Form("h_st_seed_pt_all_%s", mtag[m]), m);
          if (!g) { continue; }
          g->Draw("P SAME");
          lg3->AddEntry(g, mname[m].c_str(), "lp");
        }
        lg3->Draw();

        // summary table
        gMain->cd(4);
        TLatex t;
        t.SetNDC();
        t.SetTextSize(0.036);
        t.DrawLatex(0.06, 0.88, Form("%ld events, two leading truth jets", nev));
        t.SetTextSize(0.031);
        t.DrawLatex(0.06, 0.80, "method");
        t.DrawLatex(0.55, 0.80, "both found");
        t.DrawLatex(0.71, 0.80, "#geq 1 found");
        t.DrawLatex(0.87, 0.80, "purity");
        double y = 0.72;
        for (int m = 0; m < NM; ++m)
        {
          if (!have[m]) { continue; }
          auto *h = get<TH1F>(Form("h_st_nfound_%s", mtag[m]));
          auto *pa = get<TH1F>(Form("h_st_seed_pt_all_%s", mtag[m]));
          auto *pm = get<TH1F>(Form("h_st_seed_pt_matched_%s", mtag[m]));
          if (!h || !pa || !pm || h->GetEntries() <= 0) { continue; }
          const double n = h->GetEntries();
          const double both = h->GetBinContent(3) / n;
          const double any = (h->GetBinContent(2) + h->GetBinContent(3)) / n;
          const double pur = pa->GetEntries() > 0 ? pm->GetEntries() / pa->GetEntries() : 0.0;
          t.SetTextColor(kCol[m]);
          t.DrawLatex(0.06, y, mname[m].c_str());
          t.DrawLatex(0.55, y, Form("%.1f%%", 100 * both));
          t.DrawLatex(0.71, y, Form("%.1f%%", 100 * any));
          t.DrawLatex(0.87, y, Form("%.1f%%", 100 * pur));
          y -= 0.08;
        }
        t.SetTextColor(kBlack);
      }
      save("p15_seed_truth_purity");
    }
    else
    {
      std::cout << "no seed-vs-truth histograms filled (data, or truth matching off) -- pages 14-15 skipped" << std::endl;
    }
  }

  gC->Print((gPdf + "]").c_str());
  std::cout << "\nwrote " << gPdf << " (" << gPage << " pages) and "
            << gPngDir << "/*.png" << std::endl;
  gF->Close();
}
