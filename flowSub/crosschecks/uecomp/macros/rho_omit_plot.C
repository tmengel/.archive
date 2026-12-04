// Plots of the rho omitted-jet scan (rho_omit_ana.C) in the sPHENIX style, MB HIJING and the stitched Jet sample.
//
//   root -l -b -q 'rho_omit_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// One plot per page:
//   A  mean R = 0.4 pedestal error (all layers) vs omitted jets k, per centrality class; MB and jets
//   B  its event-by-event RMS vs k
//   C  jets - MB: the shift of the pedestal from the real jets in the event, vs k
//   D  layer bias (sum ped N / sum E_true - 1) vs k, per layer, 0-10 % and 30-50 %
//   E  jets: mean pedestal error vs number of truth jets (pT > 10 GeV), one curve per k, per centrality class
//   F  jets: mean pedestal error vs leading truth-jet pT, one curve per k, 0-10 %
// Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace roplot
{
  constexpr int kK = 6;
  const char *kLayer[4] = {"EMCal (retowered)", "Inner HCal", "Outer HCal", "All layers"};
  const std::vector<std::pair<int, int>> kCls = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const int kClsCol[4] = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 2};
  const int kKCol[kK] = {kBlack, kAzure + 2, kRed + 1, kGreen + 2, kOrange + 7, kViolet + 1};
  const int kKMk[kK] = {20, 21, 33, 22, 23, 34};
  const char *kSampleLab[2] = {"HIJING, 0-20 fm", "PYTHIA8 dijets embedded in HIJING"};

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
    s->SetHistLineWidth(2.);
    s->SetEndErrorSize(0.);
    s->SetOptTitle(0);
    s->SetOptStat(0);
    s->SetPadTickX(1);
    s->SetPadTickY(1);
    s->SetLegendBorderSize(0);
    s->SetLegendFillColor(0);
    s->SetLegendFont(font);
    s->SetLegendTextSize(0.038);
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
    t.SetTextSize(0.038);
    t.DrawLatex(x, y - 0.052, "Au+Au #sqrt{s_{NN}} = 200 GeV");
    t.DrawLatex(x, y - 0.100, l2.c_str());
    if (!l3.empty())
    {
      t.DrawLatex(x, y - 0.148, l3.c_str());
    }
    if (!l4.empty())
    {
      t.DrawLatex(x, y - 0.196, l4.c_str());
    }
  }
  TLegend *leg(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  // mean and rms (with errors) of the x axis of h3 vs k, for centrality range [c0, c1)
  void mean_rms_vs_k(TH3D *h, int c0, int c1, TH1D *mean, TH1D *rms)
  {
    const int y0 = h->GetYaxis()->FindBin(c0 + 1e-3), y1 = h->GetYaxis()->FindBin(c1 - 1e-3);
    for (int k = 1; k <= kK; ++k)
    {
      TH1D *p = h->ProjectionX(Form("%s_%d_%d_%d", h->GetName(), c0, c1, k), y0, y1, k, k);
      const double n = p->GetEffectiveEntries();
      if (n > 1)
      {
        mean->SetBinContent(k, p->GetMean());
        mean->SetBinError(k, p->GetMeanError());
        rms->SetBinContent(k, p->GetRMS());
        rms->SetBinError(k, p->GetRMSError());
      }
      delete p;
    }
  }
  TH1D *kframe(const char *name, const char *ytitle)
  {
    auto *h = new TH1D(name, Form(";omitted hardest jets k;%s", ytitle), kK, -0.5, kK - 0.5);
    h->GetXaxis()->SetNdivisions(kK, false);
    return h;
  }
  void sty(TH1 *h, int col, int mk, bool open = false)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(open ? (mk == 20 ? 24 : mk == 21 ? 25 : mk == 33 ? 27 : mk == 22 ? 26 : mk == 23 ? 32 : 28) : mk);
    h->SetMarkerSize(1.4);
    h->SetLineWidth(2);
  }
  // draw h as points shifted by dx in x, without x errors
  void draw_shift(TH1 *h, double dx)
  {
    auto *g = new TGraphErrors();
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      if (h->GetBinContent(b) == 0 && h->GetBinError(b) == 0)
      {
        continue;
      }
      const int n = g->GetN();
      g->SetPoint(n, h->GetXaxis()->GetBinCenter(b) + dx, h->GetBinContent(b));
      g->SetPointError(n, 0, h->GetBinError(b));
    }
    g->SetLineColor(h->GetLineColor());
    g->SetMarkerColor(h->GetMarkerColor());
    g->SetMarkerStyle(h->GetMarkerStyle());
    g->SetMarkerSize(h->GetMarkerSize());
    g->SetLineWidth(2);
    g->Draw("p same");
  }
}  // namespace roplot

void rho_omit_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace roplot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  const char *nomlab = "#rho: kT R = 0.4 median (MULT), nominal k = 2";

  // ---- A, B, C: all layers, R = 0.4 cone
  TH1D *mean[2][4], *rms[2][4];
  for (int s = 0; s < 2; ++s)
  {
    auto *h = dynamic_cast<TH3D *>(F[s]->Get("h3_pederr_L3"));
    for (int j = 0; j < 4; ++j)
    {
      mean[s][j] = kframe(Form("mean_%d_%d", s, j), "");
      rms[s][j] = kframe(Form("rms_%d_%d", s, j), "");
      if (h)
      {
        mean_rms_vs_k(h, kCls[j].first, kCls[j].second, mean[s][j], rms[s][j]);
      }
      sty(mean[s][j], kClsCol[j], 20, s == 1);
      sty(rms[s][j], kClsCol[j], 20, s == 1);
    }
  }
  fprintf(out, "==== R = 0.4 random-cone pedestal error, all layers: sum_cone (ped_true - ped_k)/cosh, mean / RMS (GeV), k = 0..5\n");
  for (int s = 0; s < 2; ++s)
  {
    for (int j = 0; j < 4; ++j)
    {
      fprintf(out, "%-5s %2d-%2d%%:", s ? "jets" : "MB", kCls[j].first, kCls[j].second);
      for (int k = 1; k <= kK; ++k)
      {
        fprintf(out, "  %+.2f / %.2f", mean[s][j]->GetBinContent(k), rms[s][j]->GetBinContent(k));
      }
      fprintf(out, "\n");
    }
  }
  for (int page = 0; page < 2; ++page)
  {
    TH1D *(*H)[4] = page == 0 ? mean : rms;
    double lo = 1e9, hi = -1e9;
    for (int s = 0; s < 2; ++s)
    {
      for (int j = 0; j < 4; ++j)
      {
        for (int k = 1; k <= kK; ++k)
        {
          lo = std::min(lo, H[s][j]->GetBinContent(k));
          hi = std::max(hi, H[s][j]->GetBinContent(k));
        }
      }
    }
    if (page == 1)
    {
      lo = 0;
    }
    auto *fr = kframe(Form("frA%d", page), page == 0 ? "#LT#Sigma_{cone}(ped_{true} - ped_{#rho}) / cosh #eta#GT (GeV)" : "RMS of #Sigma_{cone}(ped_{true} - ped_{#rho}) / cosh #eta (GeV)");
    fr->SetMinimum(page == 0 ? lo - 0.15 * (hi - lo) : 0);
    fr->SetMaximum(hi + 0.75 * (hi - lo));
    fr->Draw("axis");
    if (page == 0 && lo < 0 && hi > 0)
    {
      TLine z(-0.5, 0, kK - 0.5, 0);
      z.SetLineStyle(2);
      z.DrawClone();
    }
    auto *l = leg(0.62, 0.62, 0.93, 0.93);
    l->SetNColumns(2);
    l->SetHeader("MB    Jets");
    for (int j = 0; j < 4; ++j)
    {
      for (int s = 0; s < 2; ++s)
      {
        draw_shift(H[s][j], (s ? 0.06 : -0.06) + 0.03 * (j - 1.5));
        l->AddEntry(H[s][j], s ? Form("%d-%d%%", kCls[j].first, kCls[j].second) : " ", "p");
      }
    }
    l->Draw();
    header(0.20, 0.88, "Random cones R = 0.4, all layers", nomlab, "> 0: under-subtraction vs known HIJING");
    c->Print(outpdf);
  }
  // C: jets - MB
  {
    auto *fr = kframe("frC", "#LTped. error#GT_{jets} - #LTped. error#GT_{MB} (GeV)");
    TH1D *d[4];
    double lo = 1e9, hi = -1e9;
    fprintf(out, "==== jets - MB mean pedestal error (GeV), k = 0..5\n");
    for (int j = 0; j < 4; ++j)
    {
      d[j] = dynamic_cast<TH1D *>(mean[1][j]->Clone(Form("d%d", j)));
      d[j]->Add(mean[0][j], -1);
      sty(d[j], kClsCol[j], 20);
      fprintf(out, "%2d-%2d%%:", kCls[j].first, kCls[j].second);
      for (int k = 1; k <= kK; ++k)
      {
        lo = std::min(lo, d[j]->GetBinContent(k));
        hi = std::max(hi, d[j]->GetBinContent(k));
        fprintf(out, "  %+.2f +- %.2f", d[j]->GetBinContent(k), d[j]->GetBinError(k));
      }
      fprintf(out, "\n");
    }
    const double span = std::max(hi, 0.) - std::min(lo, 0.);
    fr->SetMinimum(std::min(lo, 0.) - 0.15 * span);
    fr->SetMaximum(std::max(hi, 0.) + 1.2 * span);
    fr->Draw("axis");
    TLine z(-0.5, 0, kK - 0.5, 0);
    z.SetLineStyle(2);
    z.DrawClone();
    auto *l = leg(0.70, 0.66, 0.93, 0.93);
    for (int j = 0; j < 4; ++j)
    {
      draw_shift(d[j], 0.05 * (j - 1.5));
      l->AddEntry(d[j], Form("%d-%d%%", kCls[j].first, kCls[j].second), "p");
    }
    l->Draw();
    header(0.20, 0.88, "Random cones R = 0.4, all layers", "Shift of the pedestal from the real jets", "< 0: jets pull #rho up (over-subtraction)");
    c->Print(outpdf);
  }

  // ---- D: layer bias vs k
  fprintf(out, "==== layer bias sum ped N / sum E_true - 1, mean, k = 0..5\n");
  for (int l = 0; l < 3; ++l)
  {
    for (int jc : {0, 2})
    {
      TH1D *m[2], *r[2];
      double lo = 1e9, hi = -1e9;
      for (int s = 0; s < 2; ++s)
      {
        m[s] = kframe(Form("bm_%d_%d_%d", l, jc, s), "");
        r[s] = kframe(Form("br_%d_%d_%d", l, jc, s), "");
        if (auto *h = dynamic_cast<TH3D *>(F[s]->Get(Form("h3_bias_L%d", l))))
        {
          mean_rms_vs_k(h, kCls[jc].first, kCls[jc].second, m[s], r[s]);
        }
        sty(m[s], s ? kRed + 1 : kBlack, s ? 21 : 20);
        fprintf(out, "%-18s %-5s %2d-%2d%%:", kLayer[l], s ? "jets" : "MB", kCls[jc].first, kCls[jc].second);
        for (int k = 1; k <= kK; ++k)
        {
          lo = std::min(lo, m[s]->GetBinContent(k));
          hi = std::max(hi, m[s]->GetBinContent(k));
          fprintf(out, "  %+.3f", m[s]->GetBinContent(k));
        }
        fprintf(out, "\n");
      }
      auto *fr = kframe(Form("frD%d%d", l, jc), "#LT#Sigma ped_{#rho} N / #Sigma E_{true}#GT - 1");
      fr->SetMinimum(std::min(lo, 0.) - 0.2 * (hi - lo));
      fr->SetMaximum(std::max(hi, 0.) + 0.9 * (hi - lo));
      fr->Draw("axis");
      TLine z(-0.5, 0, kK - 0.5, 0);
      z.SetLineStyle(2);
      z.DrawClone();
      auto *lg = leg(0.66, 0.74, 0.93, 0.90);
      for (int s = 0; s < 2; ++s)
      {
        draw_shift(m[s], s ? 0.06 : -0.06);
        lg->AddEntry(m[s], s ? "PYTHIA8 + HIJING" : "HIJING MB", "p");
      }
      lg->Draw();
      header(0.20, 0.88, Form("%s, %d-%d%%", kLayer[l], kCls[jc].first, kCls[jc].second), "Layer pedestal vs known HIJING energy", nomlab);
      c->Print(outpdf);
    }
  }

  // ---- E: jets, vs number of truth jets
  auto *pNj = dynamic_cast<TProfile3D *>(fj.Get("p3_pederr_nj"));
  if (pNj)
  {
    fprintf(out, "==== jets: mean pedestal error (GeV) vs number of R = 0.4 truth jets pT > 10 GeV (0..5+), per k\n");
    for (int j = 0; j < 4; ++j)
    {
      const int y0 = pNj->GetXaxis()->FindBin(kCls[j].first + 1e-3), y1 = pNj->GetXaxis()->FindBin(kCls[j].second - 1e-3);
      TH1D *g[kK];
      double lo = 1e9, hi = -1e9;
      fprintf(out, "%2d-%2d%%\n", kCls[j].first, kCls[j].second);
      for (int k = 0; k < kK; ++k)
      {
        g[k] = new TH1D(Form("nj_%d_%d", j, k), ";R = 0.4 truth jets with p_{T} > 10 GeV;#LT#Sigma_{cone}(ped_{true} - ped_{#rho}) / cosh #eta#GT (GeV)", 6, -0.5, 5.5);
        fprintf(out, "   k=%d:", k);
        for (int n = 1; n <= 6; ++n)
        {
          double sw = 0, swx = 0, swx2 = 0;
          for (int y = y0; y <= y1; ++y)
          {
            const int b = pNj->GetBin(y, n, k + 1);
            const double w = pNj->GetBinEntries(b);
            sw += w;
            swx += pNj->GetBinContent(b) * w;
            swx2 += std::pow(pNj->GetBinError(b), 2) * w * w;
          }
          if (sw > 0)
          {
            g[k]->SetBinContent(n, swx / sw);
            g[k]->SetBinError(n, std::sqrt(swx2) / sw);
            lo = std::min(lo, swx / sw);
            hi = std::max(hi, swx / sw);
            fprintf(out, "  %+.2f", swx / sw);
          }
          else
          {
            fprintf(out, "    -  ");
          }
        }
        fprintf(out, "\n");
        sty(g[k], kKCol[k], kKMk[k]);
      }
      g[0]->GetXaxis()->SetBinLabel(6, "#geq 5");
      for (int n = 1; n <= 5; ++n)
      {
        g[0]->GetXaxis()->SetBinLabel(n, Form("%d", n - 1));
      }
      g[0]->GetXaxis()->SetLabelSize(0.06);
      g[0]->SetMinimum(lo - 0.2 * (hi - lo));
      g[0]->SetMaximum(hi + 0.9 * (hi - lo));
      g[0]->Draw("axis");
      auto *l = leg(0.62, 0.64, 0.93, 0.93);
      l->SetNColumns(2);
      for (int k = 0; k < kK; ++k)
      {
        draw_shift(g[k], g[k]->GetBinWidth(1) * 0.05 * (k - 2.5));
        l->AddEntry(g[k], Form("k = %d%s", k, k == 2 ? " (nom.)" : ""), "p");
      }
      l->Draw();
      header(0.20, 0.88, Form("%s, %d-%d%%", kSampleLab[1], kCls[j].first, kCls[j].second), "Random cones R = 0.4, all layers", "|#eta_{jet}| < 1.1");
      c->Print(outpdf);
    }
  }

  // ---- F: jets, vs leading truth-jet pT, 0-10 %
  auto *pLead = dynamic_cast<TProfile3D *>(fj.Get("p3_pederr_lead"));
  if (pLead)
  {
    for (int j : {0, 2})
    {
      const int y0 = pLead->GetXaxis()->FindBin(kCls[j].first + 1e-3), y1 = pLead->GetXaxis()->FindBin(kCls[j].second - 1e-3);
      TH1D *g[kK];
      double lo = 1e9, hi = -1e9;
      for (int k = 0; k < kK; ++k)
      {
        g[k] = new TH1D(Form("ld_%d_%d", j, k), ";leading truth jet p_{T} (GeV);#LT#Sigma_{cone}(ped_{true} - ped_{#rho}) / cosh #eta#GT (GeV)", 16, 0, 80);
        for (int n = 1; n <= 16; ++n)
        {
          double sw = 0, swx = 0, swx2 = 0;
          for (int y = y0; y <= y1; ++y)
          {
            const int b = pLead->GetBin(y, n, k + 1);
            const double w = pLead->GetBinEntries(b);
            sw += w;
            swx += pLead->GetBinContent(b) * w;
            swx2 += std::pow(pLead->GetBinError(b), 2) * w * w;
          }
          if (sw > 0 && pLead->GetYaxis()->GetBinLowEdge(n) >= 10)
          {
            g[k]->SetBinContent(n, swx / sw);
            g[k]->SetBinError(n, std::sqrt(swx2) / sw);
            lo = std::min(lo, swx / sw);
            hi = std::max(hi, swx / sw);
          }
        }
        sty(g[k], kKCol[k], kKMk[k]);
      }
      g[0]->GetXaxis()->SetRangeUser(10, 80);
      g[0]->SetMinimum(lo - 0.2 * (hi - lo));
      g[0]->SetMaximum(hi + 0.9 * (hi - lo));
      g[0]->Draw("axis");
      auto *l = leg(0.62, 0.64, 0.93, 0.93);
      l->SetNColumns(2);
      for (int k = 0; k < kK; ++k)
      {
        draw_shift(g[k], g[k]->GetBinWidth(1) * 0.05 * (k - 2.5));
        l->AddEntry(g[k], Form("k = %d%s", k, k == 2 ? " (nom.)" : ""), "p");
      }
      l->Draw();
      header(0.20, 0.88, Form("%s, %d-%d%%", kSampleLab[1], kCls[j].first, kCls[j].second), "Random cones R = 0.4, all layers");
      c->Print(outpdf);
    }
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("rho_omit_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
