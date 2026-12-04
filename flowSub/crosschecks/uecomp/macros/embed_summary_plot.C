// Stitching and embedding QA across the seven samples of the embedding production (EmbedQA histograms, hadd-ed per
// sample by run_emcflow_chain.sh merge), sPHENIX style, one plot per page.
//
//   root -l -b -q 'embed_summary_plot.C+("<merged dir>", "<xsec_embed.txt>", "<out.pdf>")'
//
// Stitching: sigma_eff per sample; the leading truth jet pT spectrum of every sample weighted by sigma_eff / N (all
// samples on one page, the stitching windows marked); ratio of each sample to the next lower one (= 1 where both are
// fully efficient and the cross sections are consistent); the stitched spectrum by window; events per window;
// inclusive jets. Embedding QA: event selection per sample; z_vtx and centrality; sum E of the HIJING-only towers vs
// centrality relative to the Detroit sample (same HIJING events); embedded / HIJING-only sum E; jet response and
// position of the embedded energy vs truth pT; PYTHIA energy per layer vs leading pT; towers changed per event; bad
// towers; sEPD resolution. Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace esplot
{
  const int kNS = 7;
  const char *kSamples[kNS] = {"Detroit", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  const char *kLabels[kNS] = {"PYTHIA min. bias", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  // stitching windows in leading truth jet pT (GeV); Detroit: events without a truth jet > 10 GeV
  const double kLo[kNS] = {0, 10, 15, 20, 30, 40, 50}, kHi[kNS] = {10, 15, 20, 30, 40, 50, 1e9};
  const int kCol[kNS] = {kGray + 2, kAzure + 2, kTeal + 3, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 2};
  const int kMk[kNS] = {24, 20, 21, 22, 23, 33, 34};
  const char *kDets[3] = {"CEMC", "HCALIN", "HCALOUT"};
  const char *kDetLab[3] = {"EMCal", "IHCal", "OHCal"};
  void set_sphenix_style()
  {
    auto *s = new TStyle("sPHENIX", "sPHENIX style");
    s->SetFrameBorderMode(0);
    s->SetFrameFillColor(0);
    s->SetCanvasBorderMode(0);
    s->SetCanvasColor(0);
    s->SetPadBorderMode(0);
    s->SetPadColor(0);
    s->SetStatColor(0);
    s->SetPaperSize(28, 20);
    s->SetPadTopMargin(0.05);
    s->SetPadRightMargin(0.05);
    s->SetPadBottomMargin(0.16);
    s->SetPadLeftMargin(0.16);
    s->SetTitleXOffset(1.4);
    s->SetTitleYOffset(1.4);
    const int font = 42;
    const double tsize = 0.05;
    s->SetTextFont(font);
    s->SetTextSize(tsize);
    for (const char *a : {"x", "y", "z"})
    {
      s->SetLabelFont(font, a);
      s->SetTitleFont(font, a);
      s->SetLabelSize(tsize, a);
      s->SetTitleSize(tsize, a);
    }
    s->SetMarkerStyle(20);
    s->SetMarkerSize(1.2);
    s->SetEndErrorSize(0.);
    s->SetOptTitle(0);
    s->SetOptStat(0);
    s->SetPadTickX(1);
    s->SetPadTickY(1);
    s->SetLegendBorderSize(0);
    s->SetLegendFillColor(0);
    s->SetLegendFont(font);
    s->SetLegendTextSize(0.032);
    gROOT->SetStyle("sPHENIX");
    gROOT->ForceStyle();
  }
  void header(double x, double y, const std::string &l2, const std::string &l3 = "")
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.045);
    t.DrawLatex(x, y, "#bf{#it{sPHENIX}} Simulation");
    t.SetTextSize(0.034);
    t.DrawLatex(x, y - 0.048, "PYTHIA8 + HIJING, Au+Au 200 GeV");
    t.DrawLatex(x, y - 0.090, l2.c_str());
    if (!l3.empty()) t.DrawLatex(x, y - 0.132, l3.c_str());
  }
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
  TLegend *legend(double x0, double y0, double x1, double y1)
  {
    auto *lg = new TLegend(x0, y0, x1, y1);
    lg->SetFillStyle(1001);
    lg->SetFillColor(kWhite);
    lg->SetBorderSize(0);
    return lg;
  }
  void style(TAttLine *l, TAttMarker *m, int k)
  {
    l->SetLineColor(kCol[k]);
    l->SetLineWidth(2);
    m->SetMarkerColor(kCol[k]);
    m->SetMarkerStyle(kMk[k]);
    m->SetMarkerSize(1.3);
  }
  // mean (or RMS) of the y projection per x bin of h, for columns with at least nmin entries
  TGraphErrors *column_stat(TH2 *h, bool rms, double nmin, double xlo = -1e9)
  {
    auto *g = new TGraphErrors();
    for (int x = 1; x <= h->GetNbinsX(); ++x)
    {
      if (h->GetXaxis()->GetBinCenter(x) < xlo) continue;
      auto *p = h->ProjectionY("_cs", x, x);
      if (p->GetEntries() >= nmin)
      {
        const int n = g->GetN();
        g->SetPoint(n, h->GetXaxis()->GetBinCenter(x), rms ? p->GetRMS() : p->GetMean());
        g->SetPointError(n, 0, rms ? p->GetRMSError() : p->GetMeanError());
      }
      delete p;
    }
    return g;
  }
}  // namespace esplot

void embed_summary_plot(const char *mergeddir = "/sphenix/tg/tg01/jets/tmengel/hijing_emb/emcflow/merged",
                        const char *xsecfile = "/sphenix/user/tmengel/flowSub/crosschecks/uecomp/output/xsec_embed.txt",
                        const char *outpdf = "embed_summary.pdf")
{
  using namespace esplot;
  set_sphenix_style();
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");

  // ---- inputs
  std::map<std::string, double> sig, sigrms;
  {
    std::ifstream in(xsecfile);
    std::string line;
    while (std::getline(in, line))
    {
      if (line.empty() || line[0] == '#') continue;
      std::istringstream ss(line);
      std::string t;
      int nf;
      double n, l, s, r;
      ss >> t >> nf >> n >> l >> s >> r;
      sig[t] = s;
      sigrms[t] = r / std::sqrt(std::max(1, nf));
    }
  }
  TFile *f[kNS];
  double nev[kNS];
  for (int k = 0; k < kNS; ++k)
  {
    f[k] = TFile::Open(Form("%s/qa_%s.root", mergeddir, kSamples[k]));
    auto *hn = f[k] ? dynamic_cast<TH1 *>(f[k]->Get("h_nevt")) : nullptr;
    nev[k] = hn ? hn->GetBinContent(1) : 0;
    fprintf(out, "%-8s events %.0f  sigma_eff %.6g pb (stat. %.2g %%)\n", kSamples[k], nev[k], sig[kSamples[k]], 100 * sigrms[kSamples[k]] / std::max(1e-30, sig[kSamples[k]]));
  }
  auto get1 = [&](int k, const char *n) { return f[k] ? dynamic_cast<TH1 *>(f[k]->Get(n)) : nullptr; };
  auto get2 = [&](int k, const char *n) { return f[k] ? dynamic_cast<TH2 *>(f[k]->Get(n)) : nullptr; };

  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto page = [&]()
  {
    c->Print(outpdf);
    c->Clear();
    c->SetLogy(0);
    c->SetLogx(0);
  };

  // ================= stitching
  // ---- sigma_eff per sample
  {
    c->SetLogy(1);
    frame("fr_sig", "jet trigger threshold (GeV)", "#sigma_{eff} (pb)", 0, 60, 1, 1e17);
    auto *g = new TGraphErrors();
    for (int k = 1; k < kNS; ++k)
    {
      const double thr = std::stod(std::string(kSamples[k]).substr(3));
      g->SetPoint(g->GetN(), thr, sig[kSamples[k]]);
      g->SetPointError(g->GetN() - 1, 0, sigrms[kSamples[k]]);
    }
    g->SetMarkerStyle(20);
    g->SetMarkerSize(1.6);
    g->Draw("p same");
    TLine l(0, sig["Detroit"], 60, sig["Detroit"]);
    l.SetLineStyle(2);
    l.SetLineColor(kGray + 2);
    l.SetLineWidth(2);
    l.Draw();
    TLatex t;
    t.SetTextFont(42);
    t.SetTextSize(0.032);
    t.SetTextColor(kGray + 2);
    t.DrawLatex(30, sig["Detroit"] * 4, Form("PYTHIA min. bias: %.1f mb", sig["Detroit"] * 1e-9));
    t.SetTextColor(kBlack);
    for (int k = 1; k < kNS; ++k)
    {
      const double thr = std::stod(std::string(kSamples[k]).substr(3));
      const double v = sig[kSamples[k]];
      t.DrawLatex(thr + 1.2, v * 1.6, v >= 1e6 ? Form("%.3g #mub", v * 1e-6) : (v >= 1e3 ? Form("%.3g nb", v * 1e-3) : Form("%.3g pb", v)));
    }
    header(0.20, 0.88, "effective cross section = #sigma_{gen} #times trigger efficiency", "from PHGenIntegral, 300 DSTs per sample");
    page();
  }
  // ---- weighted leading-pT spectra, all samples
  TH1D *spec[kNS] = {nullptr};
  for (int k = 0; k < kNS; ++k)
  {
    auto *h = get1(k, "h_leadpt");
    if (!h || nev[k] <= 0) continue;
    spec[k] = dynamic_cast<TH1D *>(h->Clone(Form("spec_%s", kSamples[k])));
    spec[k]->SetDirectory(nullptr);
    spec[k]->Sumw2();
    for (int b = 1; b <= spec[k]->GetNbinsX(); ++b)
    {
      if (h->GetBinContent(b) < 10)
      {
        spec[k]->SetBinContent(b, 0);
        spec[k]->SetBinError(b, 0);
      }
    }
    spec[k]->Scale(sig[kSamples[k]] / nev[k], "width");
    style(spec[k], spec[k], k);
  }
  {
    c->SetLogy(1);
    frame("fr_spec", "leading truth jet p_{T} (GeV)", "d#sigma/dp_{T} (pb/GeV)", 0, 80, 1e-3, 1e10);
    auto *lg = legend(0.70, 0.52, 0.93, 0.88);
    for (int k = 0; k < kNS; ++k)
    {
      if (!spec[k]) continue;
      spec[k]->Draw("same e");
      lg->AddEntry(spec[k], kLabels[k], "lp");
    }
    TLine bl;
    bl.SetLineStyle(3);
    bl.SetLineColor(kGray + 1);
    for (double b : {10., 15., 20., 30., 40., 50.}) bl.DrawLine(b, 1e-3, b, 1e4);
    lg->Draw();
    header(0.20, 0.88, "each sample weighted by #sigma_{eff} / N", "R = 0.4, |#eta| < 1.1; dotted: window edges");
    page();
  }
  // ---- ratio of each sample to the next lower one
  {
    frame("fr_ratio", "leading truth jet p_{T} (GeV)", "ratio to the next lower sample", 0, 80, 0.5, 1.6);
    TLine one(0, 1, 80, 1);
    one.SetLineStyle(2);
    one.Draw();
    auto *lg = legend(0.66, 0.30, 0.93, 0.44);
    fprintf(out, "==== ratio to the next lower sample, plateau (threshold + 5 GeV to the last bin with >= 100 events in both)\n");
    for (int k = 1; k < kNS; ++k)
    {
      if (!spec[k] || !spec[k - 1]) continue;
      if (k == 1)
      {
        // Detroit has ~100 events with a jet > 10 GeV: one number for 10-20 GeV instead of a curve
        auto *hj = get1(1, "h_leadpt");
        auto *hd = get1(0, "h_leadpt");
        const double nj = hj->Integral(hj->FindBin(10.01), hj->FindBin(19.99)), nd = hd->Integral(hd->FindBin(10.01), hd->FindBin(19.99));
        const double r = nd > 0 ? (sig["Jet10"] * nj / nev[1]) / (sig["Detroit"] * nd / nev[0]) : NAN;
        fprintf(out, "Jet10 / Detroit, 10-20 GeV integral: %.3f +- %.3f (%.0f Detroit events)\n", r, nd > 0 ? r / std::sqrt(nd) : NAN, nd);
        TLatex t;
        t.SetNDC();
        t.SetTextFont(42);
        t.SetTextSize(0.032);
        t.DrawLatex(0.20, 0.24, Form("Jet10 / PYTHIA min. bias, 10-20 GeV: %.2f #pm %.2f (%.0f min.-bias events)", r, nd > 0 ? r / std::sqrt(nd) : 0., nd));
        continue;
      }
      auto *r = dynamic_cast<TH1D *>(spec[k]->Clone(Form("ratio_%d", k)));
      r->SetDirectory(nullptr);
      r->Rebin(2);
      auto *d = dynamic_cast<TH1D *>(spec[k - 1]->Clone(Form("den_%d", k)));
      d->Rebin(2);
      auto *hk = get1(k, "h_leadpt");
      auto *hd = get1(k - 1, "h_leadpt");
      r->Divide(d);
      // keep bins with >= 100 raw events in both samples
      double sw = 0, s = 0;
      const double thr = kLo[k];
      for (int b = 1; b <= r->GetNbinsX(); ++b)
      {
        const double x0 = r->GetXaxis()->GetBinLowEdge(b), x1 = r->GetXaxis()->GetBinUpEdge(b);
        const double nk = hk->Integral(hk->FindBin(x0 + 0.01), hk->FindBin(x1 - 0.01));
        const double nd = hd->Integral(hd->FindBin(x0 + 0.01), hd->FindBin(x1 - 0.01));
        if (nk < 100 || nd < 100)
        {
          r->SetBinContent(b, 0);
          r->SetBinError(b, 0);
          continue;
        }
        if (x0 >= thr + 5 && r->GetBinError(b) > 0)
        {
          const double w = 1 / (r->GetBinError(b) * r->GetBinError(b));
          sw += w;
          s += w * r->GetBinContent(b);
        }
      }
      auto *g = new TGraphErrors();
      for (int b = 1; b <= r->GetNbinsX(); ++b)
      {
        if (r->GetBinContent(b) <= 0 || r->GetXaxis()->GetBinLowEdge(b) < thr) continue;
        g->SetPoint(g->GetN(), r->GetBinCenter(b), r->GetBinContent(b));
        g->SetPointError(g->GetN() - 1, 0, r->GetBinError(b));
      }
      style(g, g, k);
      g->Draw("p same");
      lg->AddEntry(g, Form("%s / %s", kLabels[k], kLabels[k - 1]), "p");
      fprintf(out, "%s / %s: %.3f +- %.3f\n", kSamples[k], kSamples[k - 1], sw > 0 ? s / sw : NAN, sw > 0 ? 1 / std::sqrt(sw) : NAN);
    }
    lg->Draw();
    header(0.20, 0.88, "from the higher threshold on; 1 = both triggers fully", "efficient and the cross sections consistent");
    page();
  }
  // ---- stitched spectrum by window
  {
    c->SetLogy(1);
    frame("fr_st", "leading truth jet p_{T} (GeV)", "d#sigma/dp_{T} (pb/GeV)", 0, 80, 1e-3, 1e10);
    auto *lg = legend(0.66, 0.52, 0.93, 0.88);
    fprintf(out, "==== stitched windows: raw events in window / of the sample\n");
    for (int k = 1; k < kNS; ++k)
    {
      if (!spec[k]) continue;
      auto *w = dynamic_cast<TH1D *>(spec[k]->Clone(Form("win_%d", k)));
      w->SetDirectory(nullptr);
      for (int b = 1; b <= w->GetNbinsX(); ++b)
      {
        const double x = w->GetXaxis()->GetBinCenter(b);
        if (x < kLo[k] || x >= kHi[k])
        {
          w->SetBinContent(b, 0);
          w->SetBinError(b, 0);
        }
      }
      w->SetFillColorAlpha(kCol[k], 0.35);
      w->Draw("same hist");
      w->Draw("same e");
      lg->AddEntry(w, Form("%s: %g-%s GeV", kLabels[k], kLo[k], k == kNS - 1 ? "" : Form("%g", kHi[k])), "f");
      auto *h = get1(k, "h_leadpt");
      const double nwin = h->Integral(h->FindBin(kLo[k] + 0.01), k == kNS - 1 ? h->GetNbinsX() + 1 : h->FindBin(kHi[k] - 0.01));
      fprintf(out, "%-8s [%g, %g): %.0f events (%.1f %% of %.0f)\n", kSamples[k], kLo[k], kHi[k], nwin, 100 * nwin / nev[k], nev[k]);
    }
    lg->Draw();
    header(0.20, 0.88, "stitched: each window from one sample", "Detroit (no jet > 10 GeV) not shown");
    page();
  }
  // ---- raw events per window
  {
    auto *h = new TH1D("h_win", ";;events in the stitching window", kNS, -0.5, kNS - 0.5);
    for (int k = 0; k < kNS; ++k)
    {
      h->GetXaxis()->SetBinLabel(k + 1, kLabels[k]);
      if (k == 0)
      {
        auto *hn = get1(0, "h_nevt");
        h->SetBinContent(1, hn ? hn->GetBinContent(1) - hn->GetBinContent(6) : 0);
        continue;
      }
      auto *hl = get1(k, "h_leadpt");
      if (hl) h->SetBinContent(k + 1, hl->Integral(hl->FindBin(kLo[k] + 0.01), k == kNS - 1 ? hl->GetNbinsX() + 1 : hl->FindBin(kHi[k] - 0.01)));
    }
    h->SetFillColor(kAzure - 9);
    h->SetLineColor(kAzure + 2);
    h->SetMinimum(0);
    h->SetMaximum(1.6 * h->GetMaximum());
    h->GetXaxis()->SetLabelSize(0.045);
    h->Draw("hist");
    TLatex t;
    t.SetTextFont(42);
    t.SetTextSize(0.03);
    t.SetTextAlign(21);
    for (int k = 0; k < kNS; ++k) t.DrawLatex(k, h->GetBinContent(k + 1) * 1.03, Form("%.2fM", h->GetBinContent(k + 1) * 1e-6));
    header(0.20, 0.88, "statistics of the stitched sample", "all events, before the min.-bias and vertex selection");
    page();
  }
  // ---- inclusive jets, weighted, all samples
  {
    c->SetLogy(1);
    frame("fr_inc", "truth jet p_{T} (GeV)", "d#sigma/dp_{T} (pb/GeV), all jets", 0, 80, 1e-3, 1e11);
    auto *lg = legend(0.70, 0.52, 0.93, 0.88);
    for (int k = 0; k < kNS; ++k)
    {
      auto *h0 = get1(k, "h_jetpt");
      if (!h0 || nev[k] <= 0) continue;
      auto *h = dynamic_cast<TH1D *>(h0->Clone(Form("inc_%d", k)));
      h->SetDirectory(nullptr);
      h->Sumw2();
      for (int b = 1; b <= h->GetNbinsX(); ++b)
      {
        if (h0->GetBinContent(b) < 10)
        {
          h->SetBinContent(b, 0);
          h->SetBinError(b, 0);
        }
      }
      h->Scale(sig[kSamples[k]] / nev[k], "width");
      style(h, h, k);
      h->Draw("same e");
      lg->AddEntry(h, kLabels[k], "lp");
    }
    lg->Draw();
    header(0.20, 0.88, "inclusive truth jets, R = 0.4, |#eta| < 1.1", "each sample weighted by #sigma_{eff} / N");
    page();
  }

  // ================= embedding QA
  // ---- event selection per sample
  {
    const char *cat[3] = {"min. bias & |z| < 60 cm", "truth jet > 10 GeV", "calorimeter nodes ok"};
    const int bin[3] = {5, 6, 2};
    const int cc[3] = {kAzure + 2, kOrange + 7, kGray + 2};
    const int mm[3] = {20, 21, 24};
    auto *fr = new TH1D("fr_sel", ";;fraction of events", kNS, -0.5, kNS - 0.5);
    for (int k = 0; k < kNS; ++k) fr->GetXaxis()->SetBinLabel(k + 1, kLabels[k]);
    fr->SetMinimum(0);
    fr->SetMaximum(1.5);
    fr->GetXaxis()->SetLabelSize(0.045);
    fr->Draw("axis");
    auto *lg = legend(0.60, 0.22, 0.93, 0.40);
    fprintf(out, "==== event selection fractions\n");
    for (int i = 0; i < 3; ++i)
    {
      auto *g = new TGraphErrors();
      for (int k = 0; k < kNS; ++k)
      {
        auto *hn = get1(k, "h_nevt");
        if (!hn || hn->GetBinContent(1) <= 0) continue;
        g->SetPoint(g->GetN(), k, hn->GetBinContent(bin[i]) / hn->GetBinContent(1));
        if (i == 0) fprintf(out, "%-8s MB&z %.4f  jet>10 %.4f  towers ok %.4f\n", kSamples[k], hn->GetBinContent(5) / hn->GetBinContent(1), hn->GetBinContent(6) / hn->GetBinContent(1), hn->GetBinContent(2) / hn->GetBinContent(1));
      }
      g->SetMarkerStyle(mm[i]);
      g->SetMarkerSize(1.8);
      g->SetMarkerColor(cc[i]);
      g->SetLineColor(cc[i]);
      g->Draw("p same");
      lg->AddEntry(g, cat[i], "p");
    }
    lg->Draw();
    header(0.20, 0.88, "event selection per sample", "same HIJING events in every sample");
    page();
  }
  // ---- z_vtx and centrality, normalized
  for (const char *hn : {"h_zvtx", "h_centile"})
  {
    const bool z = std::string(hn) == "h_zvtx";
    double ymax = 0;
    TH1 *h[kNS] = {nullptr};
    for (int k = 0; k < kNS; ++k)
    {
      auto *h0 = get1(k, hn);
      if (!h0 || h0->Integral() <= 0) continue;
      h[k] = dynamic_cast<TH1 *>(h0->Clone(Form("%s_%d", hn, k)));
      h[k]->SetDirectory(nullptr);
      h[k]->Scale(1 / h[k]->Integral());
      ymax = std::max(ymax, h[k]->GetMaximum());
    }
    frame(Form("fr_%s", hn), z ? "MBD z_{vtx} (cm)" : "centrality (%)", "fraction of events", z ? -60 : 0, z ? 60 : 100, 0, 1.6 * ymax);
    auto *lg = legend(0.72, 0.52, 0.93, 0.88);
    for (int k = 0; k < kNS; ++k)
    {
      if (!h[k]) continue;
      h[k]->SetLineColor(kCol[k]);
      h[k]->SetLineWidth(2);
      h[k]->SetLineStyle(k == 0 ? 1 : 2);
      h[k]->Draw("hist same");
      lg->AddEntry(h[k], kLabels[k], "l");
    }
    lg->Draw();
    header(0.20, 0.88, z ? "vertex of the HIJING event, reused by PYTHIA" : "MBD centrality (simulation scales)", z ? "curves overlap: same HIJING events" : "curves overlap; spikes at 52-60 % from the calibration bins");
    page();
  }
  // ---- HIJING-only sum E vs centrality relative to Detroit (same HIJING events: must be 1)
  {
    frame("fr_hij", "centrality (%)", "#Sigma E_{HIJING only} / #Sigma E_{HIJING only}(Detroit)", 0, 100, 0.99, 1.014);
    TLine one(0, 1, 100, 1);
    one.SetLineStyle(2);
    one.Draw();
    auto *lg = legend(0.72, 0.20, 0.93, 0.46);
    auto *hr = get2(0, "h2_sumE_hij_cent_CEMC");
    TProfile *pr = hr ? hr->ProfileX("pr_hij_ref") : nullptr;
    fprintf(out, "==== HIJING-only EMCal sum E, ratio to Detroit, 0-80 %%\n");
    for (int k = 1; k < kNS; ++k)
    {
      auto *h = get2(k, "h2_sumE_hij_cent_CEMC");
      if (!h || !pr) continue;
      auto *p = h->ProfileX(Form("pr_hij_%d", k));
      auto *g = new TGraphErrors();
      double dmax = 0;
      for (int b = 1; b <= p->GetNbinsX(); ++b)
      {
        if (p->GetBinContent(b) <= 0 || pr->GetBinContent(b) <= 0 || p->GetBinCenter(b) > 80) continue;
        const double r = p->GetBinContent(b) / pr->GetBinContent(b);
        g->SetPoint(g->GetN(), p->GetBinCenter(b) + (k - 3.5) * 0.4, r);
        dmax = std::max(dmax, std::abs(r - 1));
      }
      style(g, g, k);
      g->Draw("p same");
      lg->AddEntry(g, kLabels[k], "p");
      fprintf(out, "%-8s max |ratio - 1| %.4f\n", kSamples[k], dmax);
    }
    lg->Draw();
    header(0.20, 0.88, "EMCal, HIJING-only towers", "only the waveform-sim draws differ between samples");
    page();
  }
  // ---- embedded / HIJING-only sum E vs centrality
  {
    frame("fr_ratioE", "centrality (%)", "#Sigma E_{embedded} / #Sigma E_{HIJING only} - 1", 0, 100, 1e-4, 10);
    c->SetLogy(1);
    auto *lg = legend(0.72, 0.18, 0.93, 0.48);
    for (int k = 0; k < kNS; ++k)
    {
      auto *he = get2(k, "h2_sumE_emb_cent_CEMC");
      auto *hh = get2(k, "h2_sumE_hij_cent_CEMC");
      if (!he || !hh) continue;
      auto *pe = he->ProfileX(Form("pe_%d", k));
      auto *ph = hh->ProfileX(Form("ph_%d", k));
      auto *g = new TGraphErrors();
      for (int b = 1; b <= pe->GetNbinsX(); ++b)
      {
        if (ph->GetBinContent(b) <= 0) continue;
        const double v = (pe->GetBinContent(b) / ph->GetBinContent(b)) - 1;
        if (v > 0) g->SetPoint(g->GetN(), pe->GetBinCenter(b), v);
      }
      style(g, g, k);
      g->Draw("lp same");
      lg->AddEntry(g, kLabels[k], "lp");
    }
    lg->Draw();
    header(0.20, 0.88, "EMCal: energy added by the PYTHIA event", "relative to the HIJING-only towers");
    page();
  }
  // ---- response and centroid vs truth pT, all samples
  struct RPage
  {
    const char *h, *yt, *l2;
    bool rms;
    double y0, y1;
  };
  for (const auto &rp : std::vector<RPage>{{"h2_resp_all", "<#Sigma_{R<0.4} #DeltaE_{T}> / p_{T}^{truth}", "response to the embedded jet, three layers", false, 0, 1.4},
                                          {"h2_resp_emc", "<#Sigma_{R<0.4} #DeltaE_{T}^{EMCal}> / p_{T}^{truth}", "response to the embedded jet, EMCal", false, 0, 1.0},
                                          {"h2_deta", "<#eta_{#DeltaE} - #eta_{jet}>", "position of the embedded energy: #eta (vertex check)", false, -0.05, 0.08},
                                          {"h2_dphi", "<#phi_{#DeltaE} - #phi_{jet}>", "position of the embedded energy: #phi", false, -0.05, 0.08},
                                          {"h2_deta", "RMS(#eta_{#DeltaE} - #eta_{jet})", "spread of the embedded energy around the axis: #eta", true, 0, 0.08}})
  {
    frame(Form("fr_%s_%d", rp.h, rp.rms), "leading truth jet p_{T} (GeV), |#eta| < 0.7", rp.yt, 10, 70, rp.y0, rp.y1);
    if (rp.y0 < 0)
    {
      TLine z(10, 0, 70, 0);
      z.SetLineStyle(2);
      z.DrawClone();
    }
    auto *lg = legend(0.70, 0.20, 0.93, 0.50);
    fprintf(out, "==== %s%s, mean over the pT range with >= 500 events per GeV\n", rp.h, rp.rms ? " (RMS)" : "");
    for (int k = 1; k < kNS; ++k)
    {
      auto *h = get2(k, rp.h);
      if (!h) continue;
      auto *g = column_stat(h, rp.rms, 500, kLo[k]);
      style(g, g, k);
      g->Draw("p same");
      lg->AddEntry(g, kLabels[k], "p");
      double s = 0;
      for (int i = 0; i < g->GetN(); ++i) s += g->GetY()[i];
      fprintf(out, "%-8s %.4f (%d bins)\n", kSamples[k], g->GetN() ? s / g->GetN() : NAN, g->GetN());
    }
    lg->Draw();
    header(0.20, 0.88, rp.l2, "embedded minus HIJING-only towers, no UE");
    page();
  }
  // ---- PYTHIA energy per layer vs leading pT, all samples
  for (int l = 0; l < 3; ++l)
  {
    frame(Form("fr_sde_%d", l), "leading truth jet p_{T} (GeV)", Form("<#Sigma (E_{emb} - E_{HIJ})> %s (GeV)", kDetLab[l]), 0, 60, 0, l == 0 ? 90 : (l == 1 ? 10 : 50));
    auto *lg = legend(0.72, 0.18, 0.93, 0.50);
    for (int k = 0; k < kNS; ++k)
    {
      auto *h = get2(k, Form("h2_sumdE_lead_%s", kDets[l]));
      if (!h) continue;
      auto *g = column_stat(h, false, 300, k == 0 ? -1 : kLo[k]);
      style(g, g, k);
      g->Draw("p same");
      lg->AddEntry(g, kLabels[k], "p");
    }
    lg->Draw();
    header(0.20, 0.88, Form("PYTHIA energy in the %s vs the leading jet", kDetLab[l]), "each sample in its own window");
    page();
  }
  // ---- towers changed per event and bad towers, per sample
  {
    auto *fr = new TH1D("fr_nd", ";;towers with |E_{emb} - E_{HIJ}| > 0.5 GeV per event", kNS, -0.5, kNS - 0.5);
    for (int k = 0; k < kNS; ++k) fr->GetXaxis()->SetBinLabel(k + 1, kLabels[k]);
    fr->SetMinimum(0);
    fr->SetMaximum(35);
    fr->GetXaxis()->SetLabelSize(0.045);
    fr->Draw("axis");
    auto *lg = legend(0.20, 0.50, 0.40, 0.66);
    const int cc[3] = {kRed + 1, kAzure + 2, kGreen + 2};
    const int mm[3] = {20, 21, 22};
    fprintf(out, "==== towers changed per event (mean); towers bad in > 1 %% of events (and in >= 1 event)\n");
    for (int l = 0; l < 3; ++l)
    {
      auto *g = new TGraphErrors();
      for (int k = 0; k < kNS; ++k)
      {
        auto *h = get1(k, Form("h_ndiff_%s", kDets[l]));
        auto *bm = get2(k, Form("h2_bad_map_%s", kDets[l]));
        if (!h) continue;
        g->SetPoint(g->GetN(), k + (l - 1) * 0.12, h->GetMean());
        g->SetPointError(g->GetN() - 1, 0, h->GetMeanError());
        int nbad = 0, nany = 0;
        if (bm)
        {
          for (int ix = 1; ix <= bm->GetNbinsX(); ++ix)
          {
            for (int iy = 1; iy <= bm->GetNbinsY(); ++iy)
            {
              const double v = bm->GetBinContent(ix, iy);
              nany += v > 0;
              nbad += v > 0.01 * nev[k];
            }
          }
        }
        fprintf(out, "%-8s %-8s changed %.2f  bad in > 1 %% of events %d (ever %d)\n", kSamples[k], kDets[l], h->GetMean(), nbad, nany);
      }
      g->SetMarkerStyle(mm[l]);
      g->SetMarkerSize(1.8);
      g->SetMarkerColor(cc[l]);
      g->SetLineColor(cc[l]);
      g->Draw("p same");
      lg->AddEntry(g, kDetLab[l], "p");
    }
    lg->Draw();
    header(0.20, 0.88, "towers changed by the PYTHIA event, per event", "grows with the jet p_{T}; tiny for PYTHIA min. bias");
    page();
  }
  // ---- sEPD resolution vs centrality, all samples
  {
    frame("fr_sepd", "centrality (%)", "<cos 2(#Psi_{2}^{sEPD} - #Psi_{RP})>", 0, 100, 0, 1.1);
    auto *lg = legend(0.72, 0.52, 0.93, 0.88);
    for (int k = 0; k < kNS; ++k)
    {
      auto *p = f[k] ? dynamic_cast<TProfile *>(f[k]->Get("p_cos_sepd_rp")) : nullptr;
      if (!p) continue;
      auto *g = new TGraphErrors();
      for (int b = 1; b <= p->GetNbinsX(); ++b)
      {
        if (p->GetBinEntries(b) > 0) g->SetPoint(g->GetN(), p->GetBinCenter(b) + (k - 3) * 0.3, p->GetBinContent(b));
      }
      style(g, g, k);
      g->Draw("p same");
      lg->AddEntry(g, kLabels[k], "p");
    }
    lg->Draw();
    header(0.20, 0.88, "sEPD (both sides) vs the HIJING reaction plane", "from the central DST_MBD_EPD, identical in all samples");
    page();
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("embed_summary_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
