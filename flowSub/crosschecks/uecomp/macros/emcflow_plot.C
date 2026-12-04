// Plots of the EMCal-only estimator scores (emcflow_ana.C), sPHENIX style: MB (estimator on the HIJING-only EMCal)
// and embedded samples, per config and centrality.
//
//   root -l -b -q 'emcflow_plot.C+("<ana.root>", "<out.pdf>", "<sample label>")'
//
// gain(c) = (MSE_none - MSE_c) / (MSE_none - MSE_oracle), MSE of the cone error err = S - A - 2 sum_n Re(q_n C_n)
// (true pedestal), oracle = the HIJING tower modulation of the cone's layers with n = 1-4.
// Pages (main configs only: plain sums, T = 5 / 8 / 12 GeV with R = 0.2 and one iteration, the 0.2-cone truth-jet
// oracle, the v2-only truth): gain vs centrality per cone set; gain vs leading truth pT per centrality class (when
// the file has the p2_mselead_*_c* profiles: the stitched sample); the stitched leading-pT spectrum; gain vs seed
// threshold per mask radius at 0-10 and 30-50 %; RMS |q2 - q2^HIJ| and the masked area. Tables of all 30 configs
// in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile2D.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace efplot
{
  constexpr int kNCfg = 30, kNT = 4, kNR = 3;
  const float kT[kNT] = {3, 5, 8, 12};
  const float kR[kNR] = {0.2, 0.3, 0.4};
  int cfg(int iT, int iR, int it) { return 2 + (((iT * kNR) + iR) * 2) + it - 1; }
  std::string label(int c)
  {
    if (c == 0) return "no jet exclusion";
    if (c == 1) return "ring fits, no exclusion";
    if (c == 26) return "#eta strips around seeds > 5 GeV";
    if (c == 27) return "mask truth jets, R = 0.4 (oracle)";
    if (c == 28) return "mask truth jets > 20 GeV, R = 0.4 (oracle)";
    if (c == 29) return "mask truth jets, R = 0.2 (oracle)";
    if (c == kNCfg) return "no modulation";
    if (c == kNCfg + 1) return "HIJING-only towers, n = 1-4";
    if (c == kNCfg + 2) return "true v_{2} only";
    const int k = c - 2, it = (k % 2) + 1, iR = (k / 2) % kNR, iT = (k / 2) / kNR;
    return Form("mask seeds > %.0f GeV, R = %.1f%s", kT[iT], kR[iR], it == 2 ? ", 2 iter." : "");
  }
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
    s->SetLegendTextSize(0.03);
    gROOT->SetStyle("sPHENIX");
    gROOT->ForceStyle();
  }
  void header(double x, double y, const std::string &l2, const std::string &l3 = "", const std::string &l4 = "")
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.045);
    t.DrawLatex(x, y, "#bf{#it{sPHENIX}} Simulation");
    t.SetTextSize(0.034);
    t.DrawLatex(x, y - 0.048, "Au+Au #sqrt{s_{NN}} = 200 GeV");
    t.DrawLatex(x, y - 0.090, l2.c_str());
    if (!l3.empty()) t.DrawLatex(x, y - 0.132, l3.c_str());
    if (!l4.empty()) t.DrawLatex(x, y - 0.174, l4.c_str());
  }
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
}  // namespace efplot

void emcflow_plot(const char *anafile, const char *outpdf, const char *samplelab = "PYTHIA8 dijets embedded in HIJING")
{
  using namespace efplot;
  set_sphenix_style();
  TFile f(anafile);
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());

  // gain of config cf in centrality range [c0, c1) for a profile p2_mse_<set>_<s>
  auto gain = [&](TProfile2D *p, int cf, int c0, int c1)
  {
    auto m = [&](int k)
    {
      double sw = 0, s = 0;
      for (int y = p->GetYaxis()->FindBin(c0 + 0.1); y <= p->GetYaxis()->FindBin(c1 - 0.1); ++y)
      {
        const int b = p->GetBin(k + 1, y);
        sw += p->GetBinEntries(b);
        s += p->GetBinContent(b) * p->GetBinEntries(b);
      }
      return sw > 0 ? s / sw : NAN;
    };
    const double n = m(kNCfg), o = m(kNCfg + 1), v = m(cf);
    return (n - o) > 0 ? (n - v) / (n - o) : NAN;
  };
  auto mean_vs_cent = [&](TProfile2D *p, int cf, int c0, int c1)
  {
    double sw = 0, s = 0;
    for (int y = p->GetYaxis()->FindBin(c0 + 0.1); y <= p->GetYaxis()->FindBin(c1 - 0.1); ++y)
    {
      const int b = p->GetBin(cf + 1, y);
      sw += p->GetBinEntries(b);
      s += p->GetBinContent(b) * p->GetBinEntries(b);
    }
    return sw > 0 ? s / sw : NAN;
  };
  // 50-70: beyond 70 % the all-layer HIJING benchmark (q / sum E) is unstable, sum E ~ 0 in the noise
  const std::vector<std::pair<int, int>> classes = {{0, 10}, {10, 30}, {30, 50}, {50, 70}};
  struct Set
  {
    const char *name, *label, *shortlab;
    bool mb;
  };
  const std::vector<Set> sets = {{"rc_all_mb", "MB (HIJING-only EMCal), random cones, all layers", "random cones, all layers", true},
                                 {"rc_all_emb", "embedded, random cones, all layers", "random cones, all layers", false},
                                 {"rc_emc_emb", "embedded, random cones, EMCal only", "random cones, EMCal only", false},
                                 {"jc_all_emb", "embedded, cones on truth jets, all layers", "cones on the truth jets", false}};
  const std::vector<int> show = {0, 1, cfg(1, 0, 1), cfg(1, 0, 2), cfg(1, 2, 2), cfg(0, 0, 2), cfg(2, 0, 2), cfg(3, 0, 2), 26, 27, 29, kNCfg + 2};
  const int cols[12] = {kGray + 2, kBlack, kAzure + 2, kAzure + 2, kViolet + 1, kGreen + 2, kOrange + 7, kRed + 1, kTeal + 2, kBlack, kBlack, kGray + 1};
  const int mks[12] = {24, 20, 25, 21, 22, 23, 33, 34, 26, 27, 28, 1};

  // ---- tables: all configs per set and class
  for (const auto &st : sets)
  {
    auto *p = dynamic_cast<TProfile2D *>(f.Get(Form("p2_mse_%s", st.name)));
    if (!p) continue;
    fprintf(out, "==== gain, %s; classes 0-10 / 10-30 / 30-50 / 50-70 %%\n", st.label);
    for (int cf = 0; cf < kNCfg + 3; ++cf)
    {
      fprintf(out, "%2d %-40s:", cf, label(cf).c_str());
      for (const auto &[c0, c1] : classes) fprintf(out, "  %+.3f", gain(p, cf, c0, c1));
      fprintf(out, "\n");
    }
    fprintf(out, "   best per class:");
    for (const auto &[c0, c1] : classes)
    {
      int bc = -1;
      double bg = -1e9;
      for (int cf = 0; cf < kNCfg; ++cf)
      {
        if (cf >= 27) continue;  // oracles
        const double g = gain(p, cf, c0, c1);
        if (std::isfinite(g) && g > bg)
        {
          bg = g;
          bc = cf;
        }
      }
      fprintf(out, "  [%s %+.3f]", bc >= 0 ? label(bc).c_str() : "-", bg);
    }
    fprintf(out, "\n");
  }
  // ---- pages: gain vs centrality (main configs only; the tables above have all 30)
  const std::vector<int> showp = {0, cfg(1, 0, 1), cfg(2, 0, 1), cfg(3, 0, 1), 29, kNCfg + 2};
  const int colsp[6] = {kGray + 2, kAzure + 2, kRed + 1, kGreen + 2, kBlack, kGray + 1};
  const int mksp[6] = {24, 21, 20, 22, 27, 1};
  const int lsp[6] = {1, 1, 1, 1, 2, 3};
  auto legend = [&](double x0, double y0, double x1, double y1)
  {
    auto *lg = new TLegend(x0, y0, x1, y1);
    lg->SetFillStyle(1001);
    lg->SetFillColor(kWhite);
    lg->SetBorderSize(0);
    lg->SetTextSize(0.032);
    return lg;
  };
  // gain of the showp configs vs the y variable of profile p in nb bins of width w (centrality or leading pT)
  auto draw_gain = [&](TProfile2D *p, int nb, double w, double ymin, TLegend *lg)
  {
    for (size_t k = 0; k < showp.size(); ++k)
    {
      auto *g = new TGraph();
      for (int b = 0; b < nb; ++b)
      {
        const double v = gain(p, showp[k], w * b, w * (b + 1));
        if (std::isfinite(v)) g->SetPoint(g->GetN(), (w * b) + (w / 2), std::max(ymin + 0.05, v));
      }
      g->SetLineColor(colsp[k]);
      g->SetMarkerColor(colsp[k]);
      g->SetMarkerStyle(mksp[k]);
      g->SetMarkerSize(1.4);
      g->SetLineWidth(2);
      g->SetLineStyle(lsp[k]);
      g->Draw(mksp[k] > 1 ? "lp same" : "l same");
      if (lg) lg->AddEntry(g, label(showp[k]).c_str(), mksp[k] > 1 ? "lp" : "l");
    }
  };
  const double ylo = -0.5, yhi = 1.9;  // header and legend above the y = 1 line
  for (const auto &st : sets)
  {
    auto *p = dynamic_cast<TProfile2D *>(f.Get(Form("p2_mse_%s", st.name)));
    if (!p) continue;
    frame(Form("fr_%s", st.name), "centrality (%)", "modulation gain", 0, 70, ylo, yhi);
    TLine z(0, 0, 70, 0), o(0, 1, 70, 1);
    z.SetLineStyle(2);
    o.SetLineStyle(2);
    z.DrawClone();
    o.DrawClone();
    auto *lg = legend(0.61, 0.68, 0.94, 0.92);
    draw_gain(p, 7, 10, ylo, lg);
    lg->Draw();
    header(0.20, 0.88, st.mb ? "HIJING-only EMCal (no jets)" : samplelab, st.shortlab, "1 = HIJING-only towers, 0 = none");
    c->Print(outpdf);
  }
  // ---- pages: gain vs leading truth pT per centrality class (embedded sets; the stitched file is the natural input)
  for (const auto &st : sets)
  {
    if (st.mb) continue;
    for (int cl = 0; cl < 3; ++cl)
    {
      const std::string sn = std::string(st.name).substr(0, std::string(st.name).rfind('_'));  // rc_all_emb -> rc_all
      auto *p = dynamic_cast<TProfile2D *>(f.Get(cl == 0 ? Form("p2_mselead_%s", sn.c_str()) : Form("p2_mselead_%s_c%d", sn.c_str(), cl)));
      if (!p || p->GetEntries() == 0) continue;
      const char *cls[3] = {"0-10%", "10-30%", "30-50%"};
      frame(Form("frL_%s_%d", st.name, cl), "leading truth jet p_{T} (GeV)", "modulation gain", 0, 60, ylo, yhi);
      TLine z(0, 0, 60, 0), o(0, 1, 60, 1);
      z.SetLineStyle(2);
      o.SetLineStyle(2);
      z.DrawClone();
      o.DrawClone();
      auto *lg = legend(0.61, 0.68, 0.94, 0.92);
      draw_gain(p, 12, 5, ylo, lg);
      lg->Draw();
      header(0.20, 0.88, samplelab, Form("%s, %s", st.shortlab, cls[cl]), "1 = HIJING-only towers, 0 = none");
      c->Print(outpdf);
      fprintf(out, "==== gain vs leading pT, %s, %s (bins of 5 GeV from 0)\n", st.label, cls[cl]);
      for (int k : showp)
      {
        fprintf(out, "%2d %-40s:", k, label(k).c_str());
        for (int b = 0; b < 12; ++b) fprintf(out, " %+.2f", gain(p, k, 5 * b, 5 * (b + 1)));
        fprintf(out, "\n");
      }
    }
  }
  // ---- stitched leading-pT spectrum (weighted) with the per-trigger composition
  if (auto *hl = dynamic_cast<TH2D *>(f.Get("h2_lead")))
  {
    auto *hr = dynamic_cast<TH1D *>(f.Get("h_lead_raw"));
    auto *px = hl->ProjectionX("px_lead");
    if (px->GetEntries() > 0 && hr && hr->GetMaximum() > 0 && px->GetMaximum() > 0)
    {
      c->SetLogy(1);
      px->SetLineColor(kBlack);
      px->SetLineWidth(2);
      px->SetMarkerStyle(20);
      px->GetYaxis()->SetTitle("weighted events per GeV (arb.)");
      px->SetMinimum(px->GetMaximum() * 1e-13);
      px->SetMaximum(px->GetMaximum() * 50);
      px->Draw("e");
      header(0.20, 0.88, samplelab, "leading truth jet p_{T}, stitched");
      c->Print(outpdf);
      c->SetLogy(0);
    }
  }
  // ---- pages: gain vs threshold per radius (one iteration), 0-10 and 30-50 %
  for (const auto &st : sets)
  {
    auto *p = dynamic_cast<TProfile2D *>(f.Get(Form("p2_mse_%s", st.name)));
    if (!p) continue;
    for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
    {
      frame(Form("frT_%s_%d", st.name, c0), "seed threshold T (GeV)", "modulation gain", 0, 14, ylo, yhi);
      TLine o(0, 1, 14, 1);
      o.SetLineStyle(2);
      o.DrawClone();
      auto *lg = legend(0.64, 0.72, 0.94, 0.92);
      const int rc[kNR] = {kAzure + 2, kGreen + 2, kRed + 1};
      const int rm[kNR] = {20, 21, 22};
      for (int iR = 0; iR < kNR; ++iR)
      {
        auto *g = new TGraph();
        for (int iT = 0; iT < kNT; ++iT)
        {
          const double v = gain(p, cfg(iT, iR, 1), c0, c1);
          if (std::isfinite(v)) g->SetPoint(g->GetN(), kT[iT], std::max(ylo + 0.05, v));
        }
        g->SetLineColor(rc[iR]);
        g->SetMarkerColor(rc[iR]);
        g->SetMarkerStyle(rm[iR]);
        g->SetMarkerSize(1.4);
        g->SetLineWidth(2);
        g->Draw("lp same");
        lg->AddEntry(g, Form("mask radius R = %.1f", kR[iR]), "lp");
      }
      const double g0 = gain(p, 1, c0, c1), g2 = gain(p, cfg(2, 0, 2), c0, c1);
      TLine l0(0, std::max(ylo + 0.05, g0), 14, std::max(ylo + 0.05, g0));
      l0.SetLineColor(kGray + 2);
      l0.SetLineStyle(3);
      l0.SetLineWidth(2);
      l0.DrawClone();
      lg->AddEntry(l0.Clone(), "no exclusion", "l");
      lg->Draw();
      header(0.20, 0.88, st.mb ? "HIJING-only EMCal (no jets)" : samplelab, Form("%s, %d-%d%%", st.shortlab, c0, c1), "seed masks, one iteration");
      fprintf(out, "second iteration at T = 8, R = 0.2, %s %d-%d%%: %+.3f\n", st.name, c0, c1, g2 - gain(p, cfg(2, 0, 1), c0, c1));
      c->Print(outpdf);
    }
  }
  // ---- |q2 - q2^HIJ,emc| and masked area vs centrality
  for (const char *q : {"p2_dq2_emb", "p2_dq2_mb", "p2_area_emb"})
  {
    auto *p = dynamic_cast<TProfile2D *>(f.Get(q));
    if (!p) continue;
    const bool isarea = std::string(q).find("area") != std::string::npos;
    frame(Form("fr_%s", q), "centrality (%)", isarea ? "masked fraction of the EMCal" : "RMS |q_{2} - q_{2}^{HIJING, EMCal}|", 0, 70, 0, isarea ? 0.5 : 0.15);
    auto *lg = legend(0.61, 0.68, 0.94, 0.92);
    for (size_t k = 0; k < showp.size(); ++k)
    {
      if (showp[k] >= kNCfg) continue;
      auto *g = new TGraph();
      for (int b = 0; b < 7; ++b)
      {
        const double v = mean_vs_cent(p, showp[k], 10 * b, 10 * (b + 1));
        if (std::isfinite(v)) g->SetPoint(g->GetN(), (10 * b) + 5, isarea ? v : std::sqrt(v));
      }
      g->SetLineColor(colsp[k]);
      g->SetMarkerColor(colsp[k]);
      g->SetMarkerStyle(mksp[k]);
      g->SetMarkerSize(1.4);
      g->SetLineWidth(2);
      g->SetLineStyle(lsp[k]);
      g->Draw("lp same");
      lg->AddEntry(g, label(showp[k]).c_str(), "lp");
    }
    lg->Draw();
    header(0.20, 0.88, std::string(q).find("_mb") != std::string::npos ? "HIJING-only EMCal (no jets)" : samplelab);
    c->Print(outpdf);
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("emcflow_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
