// Seed-check pages (seedcmp_fill.C): iterative seeds vs the jstg03 rho method, sPHENIX style, one plot per page.
//
//   root -l -b -q 'seedcmp_plot.C+("<dir with seeds_<sample>.root and seeds_stitched.root>", "<out.pdf>")'
//
// Stitched efficiency (seeds_stitched.root, w_*): vs truth pT per centrality class (iterative 2nd / 1st iteration, rho
// any layer, rho of the HIJING-only towers = chance coincidence; lower panel rho / iterative 2nd), rho per layer, vs
// centrality per truth-pT bin, vs the angle to the reaction plane, vs truth eta. Per sample (seeds_<sample>.root, u_*):
// seeds per event, fraction of seeds not on a truth jet, seed eta-phi maps and eta distributions in minimum bias,
// rho seed pT, efficiency per sample. Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TPave.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TStyle.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace scplot
{
  const int NK = 7;
  const char *kSet[NK] = {"it1", "it2", "rho", "rhoE", "rhoI", "rhoO", "rhohij"};
  const char *kLab[NK] = {"iterative, 1st iteration", "iterative, 2nd iteration", "#rho, any layer", "#rho, EMCal", "#rho, IHCal", "#rho, OHCal", "#rho, HIJING-only towers (chance)"};
  const int kCol[NK] = {kAzure - 4, kAzure + 2, kRed + 1, kOrange + 7, kGreen + 2, kMagenta + 2, kGray + 2};
  const int kMk[NK] = {24, 20, 21, 22, 23, 33, 25};
  const char *kCl[5] = {"0-10%", "10-30%", "30-50%", "50-80%", "0-80%"};
  const char *kPb[3] = {"10-20 GeV", "20-30 GeV", "30-60 GeV"};
  const int kNS = 7;
  const char *kSamples[kNS] = {"Detroit", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  const char *kSLab[kNS] = {"PYTHIA min. bias", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  const int kSCol[kNS] = {kGray + 2, kAzure + 2, kTeal + 3, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 2};
  const int kSMk[kNS] = {24, 20, 21, 22, 23, 33, 34};
  const double kTopFrac = 0.66;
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
    s->SetNumberContours(60);
    gROOT->SetStyle("sPHENIX");
    gROOT->ForceStyle();
  }
  void header(double x, double y, const std::string &l2, const std::string &l3 = "", double sz = 1)
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.045 * sz);
    t.DrawLatex(x, y, "#bf{#it{sPHENIX}} Simulation");
    t.SetTextSize(0.034 * sz);
    t.DrawLatex(x, y - 0.048 * sz, "PYTHIA8 + HIJING, Au+Au 200 GeV");
    t.DrawLatex(x, y - 0.090 * sz, l2.c_str());
    if (!l3.empty()) t.DrawLatex(x, y - 0.132 * sz, l3.c_str());
  }
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
  TLegend *legend(double x0, double y0, double x1, double y1, double sz = 1)
  {
    auto *lg = new TLegend(x0, y0, x1, y1);
    lg->SetFillStyle(1001);
    lg->SetFillColor(kWhite);
    lg->SetBorderSize(0);
    lg->SetTextSize(0.032 * sz);
    return lg;
  }
  void pads(TCanvas *c, TPad *&top, TPad *&bot)
  {
    c->cd();
    top = new TPad("top", "", 0, 1 - kTopFrac, 1, 1);
    top->SetBottomMargin(0.02);
    top->SetTopMargin(0.05 / kTopFrac);
    top->Draw();
    bot = new TPad("bot", "", 0, 0, 1, 1 - kTopFrac);
    bot->SetTopMargin(0.03);
    bot->SetBottomMargin(0.16 / (1 - kTopFrac));
    bot->Draw();
  }
  TH1D *frame_top(const char *name, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";;%s", yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->GetXaxis()->SetLabelSize(0);
    f->GetYaxis()->SetLabelSize(0.05 / kTopFrac);
    f->GetYaxis()->SetTitleSize(0.05 / kTopFrac);
    f->GetYaxis()->SetTitleOffset(1.4 * kTopFrac);
    f->Draw("axis");
    return f;
  }
  TH1D *frame_bot(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    const double s = 1 / (1 - kTopFrac);
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->GetXaxis()->SetLabelSize(0.05 * s);
    f->GetXaxis()->SetTitleSize(0.05 * s);
    f->GetXaxis()->SetTitleOffset(1.1);
    f->GetYaxis()->SetLabelSize(0.042 * s);
    f->GetYaxis()->SetTitleSize(0.042 * s);
    f->GetYaxis()->SetTitleOffset(1.5 * (1 - kTopFrac));
    f->GetYaxis()->SetNdivisions(503);
    f->Draw("axis");
    return f;
  }
  // profile -> graph (bins with entries), x offset
  TGraphErrors *prof(TProfile *p, double dx, int col, int mk)
  {
    auto *g = new TGraphErrors();
    for (int b = 1; p && b <= p->GetNbinsX(); ++b)
    {
      if (p->GetBinEntries(b) <= 0 || p->GetBinEffectiveEntries(b) < 10) continue;
      const int n = g->GetN();
      g->SetPoint(n, p->GetBinCenter(b) + dx, p->GetBinContent(b));
      g->SetPointError(n, 0, p->GetBinError(b));
    }
    g->SetMarkerStyle(mk);
    g->SetMarkerColor(col);
    g->SetLineColor(col);
    g->SetMarkerSize(1.3);
    return g;
  }
  TGraphErrors *prof_ratio(TProfile *a, TProfile *b)
  {
    auto *g = new TGraphErrors();
    for (int i = 1; a && b && i <= a->GetNbinsX(); ++i)
    {
      if (a->GetBinEffectiveEntries(i) < 10 || b->GetBinEffectiveEntries(i) < 10 || b->GetBinContent(i) <= 0 || a->GetBinContent(i) <= 0) continue;
      const double r = a->GetBinContent(i) / b->GetBinContent(i);
      const int n = g->GetN();
      g->SetPoint(n, a->GetBinCenter(i), r);
      g->SetPointError(n, 0, r * std::hypot(a->GetBinError(i) / a->GetBinContent(i), b->GetBinError(i) / b->GetBinContent(i)));
    }
    g->SetMarkerStyle(20);
    g->SetMarkerSize(1.2);
    return g;
  }
  // weighted mean of profile bins [x0, x1)
  double pmean(TProfile *p, double x0, double x1)
  {
    double s = 0, w = 0;
    for (int b = 1; p && b <= p->GetNbinsX(); ++b)
    {
      if (p->GetBinCenter(b) < x0 || p->GetBinCenter(b) >= x1) continue;
      s += p->GetBinContent(b) * p->GetBinEntries(b);
      w += p->GetBinEntries(b);
    }
    return w > 0 ? s / w : NAN;
  }
}  // namespace scplot

void seedcmp_plot(const char *dir, const char *outpdf)
{
  using namespace scplot;
  set_sphenix_style();
  TFile *fs = TFile::Open(Form("%s/seeds_stitched.root", dir));
  TFile *f[kNS];
  for (int s = 0; s < kNS; ++s) f[s] = TFile::Open(Form("%s/seeds_%s.root", dir, kSamples[s]));
  auto P = [](TFile *ff, const std::string &n) { return ff ? dynamic_cast<TProfile *>(ff->Get(n.c_str())) : nullptr; };
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto page = [&]()
  {
    c->Print(outpdf);
    c->Clear();
    c->SetLogz(0);
    c->SetRightMargin(0.05);
  };

  // ---- table: efficiency per class and truth-pT bin (stitched)
  fprintf(out, "==== efficiency (truth R = 0.4 jets, |eta| < 0.7, seed within dR < 0.4), stitched; truth pT 10-20 / 20-30 / 30-60 GeV\n");
  const double cb[5][2] = {{0, 10}, {10, 30}, {30, 50}, {50, 80}, {0, 80}};
  for (int cl = 0; cl < 5; ++cl)
  {
    for (int k = 0; k < NK; ++k)
    {
      fprintf(out, "%-7s %-34s", kCl[cl], kLab[k]);
      for (int b = 0; b < 3; ++b) fprintf(out, "  %.3f", pmean(P(fs, Form("w_eff_cent_%s_p%d", kSet[k], b)), cb[cl][0], cb[cl][1]));
      fprintf(out, "\n");
    }
  }
  fprintf(out, "==== seeds per event (PYTHIA min. bias / Jet30), 0-10 / 10-30 / 30-50 / 50-80 %%\n");
  for (int k = 0; k < NK; ++k)
  {
    fprintf(out, "%-34s", kLab[k]);
    for (int s : {0, 4})
    {
      for (int cl = 0; cl < 4; ++cl) fprintf(out, " %.2f", pmean(P(f[s], Form("u_nseed_%s", kSet[k])), cb[cl][0], cb[cl][1]));
      fprintf(out, "  |");
    }
    fprintf(out, "\n");
  }
  fprintf(out, "==== fraction of seeds not on a truth jet (> 0.4 from every truth jet > 5 GeV), Jet30, 0-10 / 10-30 / 30-50 / 50-80 %%\n");
  for (int k = 0; k < NK; ++k)
  {
    fprintf(out, "%-34s", kLab[k]);
    for (int cl = 0; cl < 4; ++cl) fprintf(out, " %.3f", pmean(P(f[4], Form("u_fake_%s", kSet[k])), cb[cl][0], cb[cl][1]));
    fprintf(out, "\n");
  }

  // ---- efficiency vs truth pT per class: iterative vs rho (ratio rho / iterative 2nd)
  for (int cl = 0; cl < 4; ++cl)
  {
    TPad *top, *bot;
    pads(c, top, bot);
    top->cd();
    frame_top(Form("fe_%d", cl), "seed efficiency", 10, 70, 0, 1.45);
    TLine one(10, 1, 70, 1);
    one.SetLineStyle(2);
    one.DrawClone();
    auto *lg = legend(0.58, 0.62, 0.94, 0.91, 1 / kTopFrac);
    for (int k : {0, 1, 2, 6})
    {
      auto *g = prof(P(fs, Form("w_eff_pt_%s_c%d", kSet[k], cl)), (k - 2) * 0.25, kCol[k], kMk[k]);
      g->Draw("p same");
      lg->AddEntry(g, kLab[k], "p");
    }
    lg->Draw();
    header(0.20, 0.86, Form("truth jets R = 0.4, |#eta| < 0.7, %s", kCl[cl]), "found: seed within #DeltaR < 0.4", 1 / kTopFrac);
    bot->cd();
    frame_bot(Form("feb_%d", cl), "truth jet p_{T} (GeV)", "#rho / iter. 2nd", 10, 70, 0.4, 1.6);
    TLine o2(10, 1, 70, 1);
    o2.SetLineStyle(2);
    o2.DrawClone();
    prof_ratio(P(fs, Form("w_eff_pt_rho_c%d", cl)), P(fs, Form("w_eff_pt_it2_c%d", cl)))->Draw("p same");
    page();
  }
  // ---- rho per layer vs the union
  for (int cl : {0, 2})
  {
    frame(Form("fl_%d", cl), "truth jet p_{T} (GeV)", "seed efficiency", 10, 70, 0, 1.45);
    TLine one(10, 1, 70, 1);
    one.SetLineStyle(2);
    one.Draw();
    auto *lg = legend(0.62, 0.66, 0.94, 0.92);
    for (int k : {2, 3, 4, 5})
    {
      auto *g = prof(P(fs, Form("w_eff_pt_%s_c%d", kSet[k], cl)), (k - 3.5) * 0.25, kCol[k], kMk[k]);
      g->Draw("p same");
      lg->AddEntry(g, kLab[k], "p");
    }
    lg->Draw();
    header(0.20, 0.88, Form("#rho seeds per layer, %s", kCl[cl]), "2 seed jets per layer");
    page();
  }
  // ---- efficiency vs centrality per truth-pT bin
  for (int b = 0; b < 3; ++b)
  {
    TPad *top, *bot;
    pads(c, top, bot);
    top->cd();
    frame_top(Form("fc_%d", b), "seed efficiency", 0, 90, 0, 1.45);
    TLine one(0, 1, 90, 1);
    one.SetLineStyle(2);
    one.DrawClone();
    auto *lg = legend(0.58, 0.62, 0.94, 0.91, 1 / kTopFrac);
    for (int k : {0, 1, 2, 6})
    {
      auto *g = prof(P(fs, Form("w_eff_cent_%s_p%d", kSet[k], b)), (k - 2) * 0.5, kCol[k], kMk[k]);
      g->Draw("p same");
      lg->AddEntry(g, kLab[k], "p");
    }
    lg->Draw();
    header(0.20, 0.86, Form("truth jets R = 0.4, |#eta| < 0.7, p_{T} %s", kPb[b]), "found: seed within #DeltaR < 0.4", 1 / kTopFrac);
    bot->cd();
    frame_bot(Form("fcb_%d", b), "centrality (%)", "#rho / iter. 2nd", 0, 90, 0.4, 1.6);
    TLine o2(0, 1, 90, 1);
    o2.SetLineStyle(2);
    o2.DrawClone();
    prof_ratio(P(fs, Form("w_eff_cent_rho_p%d", b)), P(fs, Form("w_eff_cent_it2_p%d", b)))->Draw("p same");
    page();
  }
  // ---- reaction-plane dependence
  const char *gl[3] = {"0-10%", "10-30%", "30-50%"};
  for (int b = 0; b < 2; ++b)
  {
    for (int g = 0; g < 3; g += 2)
    {
      frame(Form("fd_%d_%d", b, g), "|#phi_{jet} - #Psi_{RP}|", "seed efficiency", 0, M_PI / 2, 0, 1.45);
      auto *lg = legend(0.58, 0.70, 0.94, 0.92);
      for (int k : {1, 2, 6})
      {
        auto *gr = prof(P(fs, Form("w_eff_dphi_%s_p%d_g%d", kSet[k], b, g)), (k - 1.5) * 0.02, kCol[k], kMk[k]);
        gr->Draw("p same");
        lg->AddEntry(gr, kLab[k], "p");
      }
      lg->Draw();
      header(0.20, 0.88, Form("truth p_{T} %s, %s", kPb[b], gl[g]), "in plane (0) to out of plane (#pi/2)");
      page();
    }
  }
  // ---- efficiency vs truth eta (eta window of the rho seed jets)
  {
    frame("fy", "truth jet #eta", "seed efficiency", -1.1, 1.1, 0, 1.45);
    auto *lg = legend(0.62, 0.62, 0.94, 0.92);
    for (int k : {1, 2, 3, 4, 5})
    {
      auto *g = prof(P(fs, Form("w_eff_eta_%s", kSet[k])), (k - 3) * 0.01, kCol[k], kMk[k]);
      g->Draw("p same");
      lg->AddEntry(g, kLab[k], "p");
    }
    lg->Draw();
    header(0.20, 0.88, "truth p_{T} 20-40 GeV, 0-80%", "rho seed jets: event tower range shrunk by R");
    page();
  }
  // ---- seeds per event vs centrality (min. bias and Jet30)
  for (int s : {0, 4})
  {
    frame(Form("fn_%d", s), "centrality (%)", "seeds per event", 0, 90, 0, 8);
    auto *lg = legend(0.62, 0.66, 0.94, 0.92);
    for (int k : {0, 1, 2, 3})
    {
      auto *g = prof(P(f[s], Form("u_nseed_%s", kSet[k])), (k - 1.5) * 0.5, kCol[k], kMk[k]);
      g->Draw("p same");
      lg->AddEntry(g, kLab[k], "p");
    }
    lg->Draw();
    header(0.20, 0.88, Form("%s, per event", kSLab[s]), "#rho: 2 seed jets per layer by construction");
    page();
  }
  // ---- fraction of seeds not on a truth jet, Jet10 and Jet30
  for (int s : {1, 4})
  {
    frame(Form("ff_%d", s), "centrality (%)", "fraction of seeds not on a truth jet", 0, 90, 0, 1.45);
    auto *lg = legend(0.62, 0.62, 0.94, 0.92);
    for (int k : {1, 2, 3, 4, 5})
    {
      auto *g = prof(P(f[s], Form("u_fake_%s", kSet[k])), (k - 3) * 0.5, kCol[k], kMk[k]);
      g->Draw("p same");
      lg->AddEntry(g, kLab[k], "p");
    }
    lg->Draw();
    header(0.20, 0.88, Form("%s: seeds > 0.4 from every truth jet > 5 GeV", kSLab[s]), "");
    page();
  }
  // ---- seed maps and eta distributions, PYTHIA min. bias
  for (int k : {1, 3, 4, 5})
  {
    auto *h = f[0] ? dynamic_cast<TH2D *>(f[0]->Get(Form("u_map_%s", kSet[k]))) : nullptr;
    if (!h || h->GetEntries() == 0) continue;
    c->SetRightMargin(0.17);
    h->GetZaxis()->SetTitle("seeds");
    h->GetZaxis()->SetTitleOffset(1.3);
    h->Draw("colz");
    TPave box(0.18, 0.80, 0.62, 0.93, 0, "NDC");
    box.SetFillColor(kWhite);
    box.Draw();
    header(0.20, 0.88, Form("%s, PYTHIA min. bias", kLab[k]));
    page();
  }
  for (int s : {0, 4})
  {
    double ymax = 0;
    std::vector<TH1D *> hs;
    for (int k : {1, 3, 4, 5})
    {
      auto *h = f[s] ? dynamic_cast<TH1D *>(f[s]->Get(Form("u_seedeta_%s", kSet[k]))) : nullptr;
      if (!h || h->Integral() <= 0)
      {
        hs.push_back(nullptr);
        continue;
      }
      h = dynamic_cast<TH1D *>(h->Clone(Form("seta_%d_%d", s, k)));
      h->Scale(1 / h->Integral());
      ymax = std::max(ymax, h->GetMaximum());
      hs.push_back(h);
    }
    frame(Form("fse_%d", s), "seed #eta", "fraction of seeds", -1.1, 1.1, 0, 1.6 * ymax);
    auto *lg = legend(0.66, 0.66, 0.94, 0.92);
    int i = 0;
    for (int k : {1, 3, 4, 5})
    {
      auto *h = hs[i++];
      if (!h) continue;
      h->SetLineColor(kCol[k]);
      h->SetLineWidth(2);
      h->Draw("hist same");
      lg->AddEntry(h, kLab[k], "l");
    }
    lg->Draw();
    header(0.20, 0.88, Form("seed #eta, %s", kSLab[s]), "");
    page();
  }
  // ---- rho seed pT at 0-10 %, min. bias vs Jet30
  {
    c->SetLogy(1);
    frame("fsp", "seed p_{T} (GeV)", "seeds per event", -5, 50, 1e-6, 1e4);  // legend above the curves
    auto *lg = legend(0.56, 0.72, 0.95, 0.92, 0.78);
    auto *hn0 = f[0] ? dynamic_cast<TH1D *>(f[0]->Get("h_cent")) : nullptr;
    auto *hn4 = f[4] ? dynamic_cast<TH1D *>(f[4]->Get("h_cent")) : nullptr;
    for (int s : {0, 4})
    {
      for (int k : {3, 5})
      {
        auto *h = f[s] ? dynamic_cast<TH1D *>(f[s]->Get(Form("u_seedpt_%s_c0", kSet[k]))) : nullptr;
        auto *hn = s ? hn4 : hn0;
        if (!h || !hn) continue;
        h = dynamic_cast<TH1D *>(h->Clone(Form("sp_%d_%d", s, k)));
        const double nev = hn->Integral(1, 2);
        if (nev > 0) h->Scale(1 / nev);
        h->SetLineColor(kCol[k]);
        h->SetLineStyle(s ? 1 : 2);
        h->SetLineWidth(2);
        h->Draw("hist same");
        const double ovf = h->GetBinContent(h->GetNbinsX() + 1) / std::max(1e-30, h->Integral(0, h->GetNbinsX() + 1));
        lg->AddEntry(h, ovf > 1e-3 ? Form("%s, %s (%.1f%% > 50 GeV)", kLab[k], kSLab[s], 100 * ovf) : Form("%s, %s", kLab[k], kSLab[s]), "l");
      }
    }
    lg->Draw();
    header(0.20, 0.88, "#rho seed jet p_{T}, 0-10%", "dashed: PYTHIA min. bias, solid: Jet30");
    c->Print(outpdf);
    c->Clear();
    c->SetLogy(0);
  }
  // ---- per-sample efficiency vs truth pT (no window), 0-10 %
  for (int k : {1, 2})
  {
    frame(Form("fps_%d", k), "truth jet p_{T} (GeV)", "seed efficiency", 10, 70, 0, 1.45);
    auto *lg = legend(0.70, 0.56, 0.94, 0.92);
    for (int s = 1; s < kNS; ++s)
    {
      auto *g = prof(P(f[s], Form("u_eff_pt_%s_c0", kSet[k])), (s - 3.5) * 0.15, kSCol[s], kSMk[s]);
      g->Draw("p same");
      lg->AddEntry(g, kSLab[s], "p");
    }
    lg->Draw();
    header(0.20, 0.88, Form("%s, 0-10%%, each sample", kLab[k]), "no stitching window");
    page();
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("seedcmp_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
