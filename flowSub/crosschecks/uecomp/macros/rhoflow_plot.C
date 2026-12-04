// Rho + EMCal flow subtraction vs the standard iterative subtraction with flow, from jes_fill.C and rc_fill.C with
// source "rhoflow" (trees of macros/embed/Fun4All_RhoFlow_Sim.C), sPHENIX style, one plot per page.
//
//   root -l -b -q 'rhoflow_plot.C+("<dir with jes_rf_stitched.root and rc_rf_<sample>.root>", "<out.pdf>")'
//
// Methods: iterative with calo flow (Sub1Flow, the reference: ratio panels are x / iterative with flow), rho with the
// EMCal n = 1-4 modulation (RhoFlow), rho without flow (RhoSub), iterative without flow (Sub1); rho with the n = 2
// term only (RhoFlow2) on its own page. Pages:
//   flow estimators (PYTHIA min. bias): <cos 2(Psi2 - Psi_RP)> and <v2> vs centrality, EMCal estimator vs iterative;
//   random cones R = 0.4, all layers (PYTHIA min. bias): sigma(dpT) and <dpT> vs centrality; <dpT> and sigma(dpT) vs
//     |phi_cone - Psi_RP| at 0-10 / 10-30 / 30-50 %; <dpT> at 0-10 % per jet sample; n = 2 vs n = 1-4;
//   JES / JER (stitched, R = 0.4 and 0.2) vs truth pT per class, and the UE residual (pT_sub - pT_PYTHIA only) /
//     pT_truth (mean, RMS).
// Numbers in <out>.txt.
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TROOT.h>
#include <TStyle.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace rfplot
{
  // methods: index into the fill sets; 0 = reference
  const int kNM = 5;
  const char *kM[kNM] = {"sub1flow", "rhoflow", "rhosub", "sub1", "rhoflow2"};
  const char *kMLab[kNM] = {"iterative, calo flow (n = 2)", "#rho + EMCal flow (n = 1-4)", "#rho, no flow", "iterative, no flow", "#rho + EMCal flow (n = 2 only)"};
  const int kMCol[kNM] = {kAzure + 2, kRed + 1, kRed + 1, kAzure + 2, kOrange + 7};
  const int kMMk[kNM] = {20, 21, 25, 24, 22};
  const int kMain = 4;  // methods on the main pages
  const char *kSamples[7] = {"Detroit", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  const char *kSLab[7] = {"PYTHIA min. bias", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  const char *kCl[5] = {"0-10%", "10-30%", "30-50%", "50-80%", "0-80%"};
  const int kClB[5][2] = {{0, 10}, {10, 30}, {30, 50}, {50, 80}, {0, 80}};
  const char *kRtag[2] = {"r04", "r02"};
  const char *kRlab[2] = {"R = 0.4, |#eta| < 0.7", "R = 0.2, |#eta| < 0.9"};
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
  const double kTopFrac = 0.66;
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
  void style(TGraphErrors *g, int col, int mk)
  {
    g->SetMarkerStyle(mk);
    g->SetMarkerColor(col);
    g->SetLineColor(col);
    g->SetMarkerSize(1.3);
  }
  void hline(double x0, double x1, double y)
  {
    TLine l(x0, y, x1, y);
    l.SetLineStyle(2);
    l.DrawClone();
  }
  // Gaussian core of h (as jes_plot.C): mean, sigma and errors
  bool core(TH1D *h, double &mu, double &emu, double &sig, double &esig)
  {
    if (h->GetEffectiveEntries() < 30) return false;
    auto *hc = dynamic_cast<TH1D *>(h->Clone("_coarse"));
    hc->Rebin(4);
    hc->GetXaxis()->SetRange(hc->FindBin(0.15), hc->GetNbinsX());
    double m = hc->GetBinCenter(hc->GetMaximumBin()), s = std::max(0.05, std::min(0.5, hc->GetRMS()));
    delete hc;
    TF1 g("g", "gaus", -1, 3);
    for (int it = 0; it < 2; ++it)
    {
      g.SetParameters(h->GetMaximum(), m, s);
      if (h->Fit(&g, "Q0R", "", m - 1.5 * s, m + 1.5 * s) != 0) return false;
      m = g.GetParameter(1);
      s = std::abs(g.GetParameter(2));
    }
    mu = m;
    emu = g.GetParError(1);
    sig = s;
    esig = g.GetParError(2);
    return std::isfinite(mu) && sig > 0;
  }
  // a series of (x, y, ey); NaN y = no point
  struct Ser
  {
    std::vector<double> x, y, e;
  };
  TGraphErrors *graph(const Ser &s, double dx)
  {
    auto *g = new TGraphErrors();
    for (size_t i = 0; i < s.x.size(); ++i)
    {
      if (!std::isfinite(s.y[i])) continue;
      const int n = g->GetN();
      g->SetPoint(n, s.x[i] + dx, s.y[i]);
      g->SetPointError(n, 0, s.e[i]);
    }
    return g;
  }
  // a op b point by point (same x): op 0 difference, 1 ratio
  TGraphErrors *combine(const Ser &a, const Ser &b, int op, double dx)
  {
    auto *g = new TGraphErrors();
    for (size_t i = 0; i < a.x.size() && i < b.x.size(); ++i)
    {
      const double va = a.y[i], vb = b.y[i];
      if (!std::isfinite(va) || !std::isfinite(vb) || (op && vb == 0)) continue;
      const int n = g->GetN();
      g->SetPoint(n, a.x[i] + dx, op ? va / vb : va - vb);
      g->SetPointError(n, 0, op ? std::abs(va / vb) * std::hypot(a.e[i] / va, b.e[i] / vb) : std::hypot(a.e[i], b.e[i]));
    }
    return g;
  }
  // mean (q = 0) or RMS (q = 1) of the y projection per x bin of a TH2, up to xmax
  Ser th2_stat(TH2D *h, int q, double xmax)
  {
    Ser s;
    for (int b = 1; h && b <= h->GetNbinsX(); ++b)
    {
      if (h->GetXaxis()->GetBinCenter(b) > xmax) continue;
      auto *p = h->ProjectionY("_ps", b, b);
      const bool ok = p->GetEffectiveEntries() > 100;
      s.x.push_back(h->GetXaxis()->GetBinCenter(b));
      s.y.push_back(ok ? (q ? p->GetRMS() : p->GetMean()) : NAN);
      s.e.push_back(ok ? (q ? p->GetRMSError() : p->GetMeanError()) : NAN);
      delete p;
    }
    return s;
  }
  Ser prof_ser(TProfile *p, double xmax)
  {
    Ser s;
    for (int b = 1; p && b <= p->GetNbinsX(); ++b)
    {
      if (p->GetXaxis()->GetBinCenter(b) > xmax) continue;
      const bool ok = p->GetBinEntries(b) > 100;
      s.x.push_back(p->GetXaxis()->GetBinCenter(b));
      s.y.push_back(ok ? p->GetBinContent(b) : NAN);
      s.e.push_back(ok ? p->GetBinError(b) : NAN);
    }
    return s;
  }
}  // namespace rfplot

void rhoflow_plot(const char *dir, const char *outpdf)
{
  using namespace rfplot;
  set_sphenix_style();
  TFile *frc[7];
  for (int s = 0; s < 7; ++s) frc[s] = TFile::Open(Form("%s/rc_rf_%s.root", dir, kSamples[s]));
  TFile *fj = TFile::Open(Form("%s/jes_rf_stitched.root", dir));
  TFile *mb = frc[0];
  auto get = [](TFile *f, const std::string &n) { return f ? f->Get(n.c_str()) : nullptr; };
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto page = [&]()
  {
    c->Print(outpdf);
    c->Clear();
  };

  // ======== flow estimators
  {
    const char *est[2] = {"emc", "it"};
    const char *elab[2] = {"EMCal ring fit (#rho + flow)", "iterative calo flow"};
    const int ecol[2] = {kRed + 1, kAzure + 2};
    const int emk[2] = {21, 20};
    fprintf(out, "==== flow estimators, PYTHIA min. bias: <cos 2(Psi2 - Psi_RP)> / <v2_est> per 5 %% centrality bin\n");
    for (int q = 0; q < 2; ++q)
    {
      frame(Form("fe_%d", q), "centrality (%)", q ? "#LTv_{2}^{est}#GT" : "#LTcos 2(#Psi_{2}^{est} - #Psi_{RP})#GT", 0, 90, 0, q ? 0.25 : 1.2);
      auto *lg = legend(0.58, 0.80, 0.94, 0.91);
      Ser sv[2];
      for (int e = 0; e < 2; ++e)
      {
        sv[e] = prof_ser(dynamic_cast<TProfile *>(get(mb, Form("p_%s_%s", q ? "v2" : "res", est[e]))), 90);
        auto *g = graph(sv[e], (e - 0.5) * 0.6);
        style(g, ecol[e], emk[e]);
        g->Draw("p same");
        lg->AddEntry(g, elab[e], "p");
      }
      lg->Draw();
      header(0.20, 0.88, q ? "v_{2} = |q_{2}| of the estimator" : "event-plane resolution w.r.t. the HIJING reaction plane", "PYTHIA min. bias");
      page();
      fprintf(out, "%s:", q ? "v2  " : "res ");
      for (size_t i = 0; i < sv[0].x.size(); ++i)
      {
        fprintf(out, "  %2.0f%%: %.3f / %.3f", sv[0].x[i], sv[0].y[i], sv[1].y[i]);
      }
      fprintf(out, "   (EMCal / iterative)\n");
    }
  }

  // ======== random cones (PYTHIA min. bias, all layers)
  fprintf(out, "==== random cones R = 0.4, all layers, PYTHIA min. bias: <dpT> / sigma(dpT) [GeV], corrected definition\n");
  fprintf(out, "%-8s", "class");
  for (int m = 0; m < kNM; ++m) fprintf(out, " %-32s", kMLab[m]);
  fprintf(out, " true UE fluct.\n");
  for (int cl = 0; cl < 5; ++cl)
  {
    fprintf(out, "%-8s", kCl[cl]);
    for (int m = 0; m < kNM; ++m)
    {
      auto *h = dynamic_cast<TH2D *>(get(mb, Form("h2_dpt_%s_all", kM[m])));
      auto *p = h ? h->ProjectionY("_pt", kClB[cl][0] / 5 + 1, kClB[cl][1] / 5) : nullptr;
      fprintf(out, " %+7.3f / %6.3f                ", p ? p->GetMean() : NAN, p ? p->GetRMS() : NAN);
      delete p;
    }
    auto *hh = dynamic_cast<TH2D *>(get(mb, "h2_hij_all"));
    double s2 = 0, sw = 0;
    for (int b = kClB[cl][0] / 5 + 1; hh && b <= kClB[cl][1] / 5; ++b)
    {
      auto *p = hh->ProjectionY("_ph", b, b);
      s2 += p->GetRMS() * p->GetRMS() * p->GetEntries();
      sw += p->GetEntries();
      delete p;
    }
    fprintf(out, " %6.3f\n", sw > 0 ? std::sqrt(s2 / sw) : NAN);
  }
  for (int q = 1; q >= 0; --q)
  {
    Ser sv[kNM];
    for (int m = 0; m < kNM; ++m) sv[m] = th2_stat(dynamic_cast<TH2D *>(get(mb, Form("h2_dpt_%s_all", kM[m]))), q, 90);
    TPad *top, *bot;
    pads(c, top, bot);
    top->cd();
    frame_top(Form("frc_%d", q), q ? "#sigma(#deltap_{T}) (GeV)" : "#LT#deltap_{T}#GT (GeV)", 0, 90, q ? 0 : -0.6, q ? 12 : 0.6);
    if (!q) hline(0, 90, 0);
    auto *lg = legend(0.58, q ? 0.56 : 0.62, 0.94, 0.91, 1 / kTopFrac);
    for (int m = 0; m < kMain; ++m)
    {
      auto *g = graph(sv[m], (m - 1.5) * 0.5);
      style(g, kMCol[m], kMMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, kMLab[m], "p");
    }
    if (q)
    {
      auto *g = graph(th2_stat(dynamic_cast<TH2D *>(get(mb, "h2_hij_all")), 1, 90), 0);
      style(g, kGray + 2, 27);
      g->Draw("p same");
      lg->AddEntry(g, "true UE fluctuation", "p");
    }
    lg->Draw();
    header(0.20, 0.86, "random cones R = 0.4, all layers", "PYTHIA min. bias", 1 / kTopFrac);
    bot->cd();
    frame_bot(Form("frcb_%d", q), "centrality (%)", q ? "ratio to iter. + flow" : "diff. to iter. + flow", 0, 90, q ? 0.8 : -0.3, q ? 1.2 : 0.3);
    hline(0, 90, q ? 1 : 0);
    for (int m = 1; m < kMain; ++m)
    {
      auto *g = combine(sv[m], sv[0], q, (m - 1.5) * 0.5);
      style(g, kMCol[m], kMMk[m]);
      g->Draw("p same");
    }
    page();
  }
  // vs |phi - Psi_RP|
  fprintf(out, "==== random cones vs |phi_cone - Psi_RP| (8 bins 0 - pi/2), PYTHIA min. bias: <dpT> in-plane / out-of-plane bin [GeV]\n");
  for (int q = 0; q < 2; ++q)
  {
    for (int cl = 0; cl < 3; ++cl)
    {
      Ser sv[kNM];
      for (int m = 0; m < kNM; ++m)
      {
        auto *h3 = dynamic_cast<TH3D *>(get(mb, Form("h3_dphi_%s", kM[m])));
        for (int b = 1; h3 && b <= h3->GetNbinsY(); ++b)
        {
          auto *p = h3->ProjectionZ("_pz", kClB[cl][0] / 5 + 1, kClB[cl][1] / 5, b, b);
          const bool ok = p->GetEffectiveEntries() > 100;
          sv[m].x.push_back(h3->GetYaxis()->GetBinCenter(b));
          sv[m].y.push_back(ok ? (q ? p->GetRMS() : p->GetMean()) : NAN);
          sv[m].e.push_back(ok ? (q ? p->GetRMSError() : p->GetMeanError()) : NAN);
          delete p;
        }
        if (!q && !sv[m].y.empty())
        {
          fprintf(out, "%-7s %-32s %+.3f / %+.3f\n", kCl[cl], kMLab[m], sv[m].y.front(), sv[m].y.back());
        }
      }
      const double y0 = q ? 0 : (cl == 2 ? -2 : -3), y1 = q ? (cl == 0 ? 9 : 6) : (cl == 2 ? 2 : 3);
      frame(Form("fdp_%d_%d", q, cl), "|#phi_{cone} - #Psi_{RP}|", q ? "#sigma(#deltap_{T}) (GeV)" : "#LT#deltap_{T}#GT (GeV)", 0, M_PI / 2, y0, y1);
      if (!q) hline(0, M_PI / 2, 0);
      auto *lg = legend(0.58, 0.72, 0.94, 0.91);
      for (int m = 0; m < kMain; ++m)
      {
        auto *g = graph(sv[m], (m - 1.5) * 0.02);
        style(g, kMCol[m], kMMk[m]);
        g->Draw("p same");
        lg->AddEntry(g, kMLab[m], "p");
      }
      lg->Draw();
      header(0.20, 0.88, Form("random cones R = 0.4, all layers, %s", kCl[cl]), q ? "PYTHIA min. bias" : "PYTHIA min. bias; flat = modulation removed");
      page();
    }
  }
  // per jet sample, 0-10 % and 30-50 %
  fprintf(out, "==== random cones, corrected <dpT> per sample [GeV] at 0-10 %% / 30-50 %%\n");
  for (int cl : {0, 2})
  {
    auto *fsm = frame(Form("fsm_%d", cl), "", "#LT#deltap_{T}#GT (GeV)", -0.5, 6.5, -2, 1);
    fsm->GetXaxis()->SetLabelSize(0);  // sample names below
    fsm->GetXaxis()->SetNdivisions(7);
    hline(-0.5, 6.5, 0);
    auto *lg = legend(0.58, 0.72, 0.94, 0.91);
    for (int m = 0; m < kMain; ++m)
    {
      Ser s;
      for (int k = 0; k < 7; ++k)
      {
        auto *h = dynamic_cast<TH2D *>(get(frc[k], Form("h2_dpt_%s_all", kM[m])));
        auto *p = h ? h->ProjectionY("_psm", kClB[cl][0] / 5 + 1, kClB[cl][1] / 5) : nullptr;
        s.x.push_back(k);
        s.y.push_back(p ? p->GetMean() : NAN);
        s.e.push_back(p ? p->GetMeanError() : NAN);
        delete p;
      }
      fprintf(out, "%-7s %-32s", kCl[cl], kMLab[m]);
      for (int k = 0; k < 7; ++k) fprintf(out, " %+.3f", s.y[k]);
      fprintf(out, "\n");
      auto *g = graph(s, (m - 1.5) * 0.08);
      style(g, kMCol[m], kMMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, kMLab[m], "p");
    }
    TLatex t;
    t.SetTextFont(42);
    t.SetTextSize(0.032);
    t.SetTextAlign(23);
    for (int k = 0; k < 7; ++k) t.DrawLatex(k, -2.08, kSLab[k]);
    lg->Draw();
    header(0.20, 0.88, Form("random cones R = 0.4, all layers, %s", kCl[cl]), "#deltap_{T} = UE_{true} - UE_{estimated}, every cone");
    page();
  }
  // n = 2 only vs n = 1-4
  {
    Ser sv[kNM];
    for (int m = 0; m < kNM; ++m) sv[m] = th2_stat(dynamic_cast<TH2D *>(get(mb, Form("h2_dpt_%s_all", kM[m]))), 1, 90);
    frame("fh", "centrality (%)", "#sigma(#deltap_{T}) ratio", 0, 90, 0.85, 1.15);
    hline(0, 90, 1);
    auto *lg = legend(0.48, 0.74, 0.94, 0.91);
    const int pairs[3][2] = {{4, 1}, {1, 2}, {4, 2}};
    const char *plab[3] = {"#rho + flow: n = 2 only / n = 1-4", "#rho + flow (n = 1-4) / #rho, no flow", "#rho + flow (n = 2 only) / #rho, no flow"};
    const int pcol[3] = {kOrange + 7, kRed + 1, kGray + 2};
    const int pmk[3] = {22, 21, 26};
    for (int k = 0; k < 3; ++k)
    {
      auto *g = combine(sv[pairs[k][0]], sv[pairs[k][1]], 1, (k - 1) * 0.5);
      style(g, pcol[k], pmk[k]);
      g->Draw("p same");
      lg->AddEntry(g, plab[k], "p");
    }
    lg->Draw();
    header(0.20, 0.88, "random cones R = 0.4, all layers", "PYTHIA min. bias");
    page();
  }

  // ======== JES / JER and UE residual (stitched)
  for (int r = 0; r < 2; ++r)
  {
    // Gaussian core per method and class (the PYTHIA-only reference too)
    auto points = [&](const char *set, int cl, int q) -> Ser
    {
      Ser s;
      auto *h2 = dynamic_cast<TH2D *>(get(fj, Form("h2_resp_%s_%s_c%d", set, kRtag[r], cl)));
      for (int b = 1; h2 && b <= h2->GetNbinsX();)
      {
        const int w = h2->GetXaxis()->GetBinLowEdge(b) < 40 ? 1 : 2;
        s.x.push_back(0.5 * (h2->GetXaxis()->GetBinLowEdge(b) + h2->GetXaxis()->GetBinUpEdge(b + w - 1)));
        auto *py = h2->ProjectionY("_py", b, b + w - 1);
        double mu, emu, sg, esg;
        if (core(py, mu, emu, sg, esg))
        {
          s.y.push_back(q ? sg / mu : mu);
          s.e.push_back(q ? (sg / mu) * std::hypot(esg / sg, emu / mu) : emu);
        }
        else
        {
          s.y.push_back(NAN);
          s.e.push_back(NAN);
        }
        delete py;
        b += w;
      }
      return s;
    };
    auto value_at = [](const Ser &s, double x)
    {
      for (size_t i = 0; i < s.x.size(); ++i)
      {
        if (std::abs(s.x[i] - x) < 1.0) return s.y[i];
      }
      return static_cast<double>(NAN);
    };
    fprintf(out, "==== %s: JES / JER (Gaussian core) at truth pT 21 / 31 / 42 GeV\n", kRtag[r]);
    for (int q = 0; q < 2; ++q)
    {
      for (int cl = 0; cl < 4; ++cl)
      {
        Ser sv[kNM], py = points("pyo", cl, q);
        for (int m = 0; m < kNM; ++m) sv[m] = points(kM[m], cl, q);
        if (q == 1)
        {
          for (int m = 0; m < kNM; ++m)
          {
            Ser sj = points(kM[m], cl, 0);
            fprintf(out, "%-7s %-32s", kCl[cl], kMLab[m]);
            for (double x : {21.0, 31.0, 42.0}) fprintf(out, "  %.3f / %.3f", value_at(sj, x), value_at(sv[m], x));
            fprintf(out, "\n");
          }
        }
        TPad *top, *bot;
        pads(c, top, bot);
        top->cd();
        frame_top(Form("fj_%d_%d_%d", r, q, cl), q ? "JER = #sigma / #mu" : "JES = #LTp_{T}^{reco} / p_{T}^{truth}#GT", 10, 70, q ? 0 : 0.3, q ? 1 : 1.45);
        if (!q) hline(10, 70, 1);
        auto *lg = legend(0.57, 0.62, 0.93, 0.91, 0.85 / kTopFrac);
        auto *gp = graph(py, 0);
        style(gp, kGray + 2, 24);
        gp->Draw("p same");
        lg->AddEntry(gp, "PYTHIA-only towers (no UE)", "p");
        for (int m = 0; m < kMain; ++m)
        {
          auto *g = graph(sv[m], (m - 1.5) * 0.25);
          style(g, kMCol[m], kMMk[m]);
          g->Draw("p same");
          lg->AddEntry(g, kMLab[m], "p");
        }
        lg->Draw();
        header(0.20, 0.86, Form("%s, %s", kRlab[r], kCl[cl]), "Gaussian core of p_{T}^{reco} / p_{T}^{truth}", 1 / kTopFrac);
        bot->cd();
        frame_bot(Form("fjb_%d_%d_%d", r, q, cl), "truth jet p_{T} (GeV)", "ratio to iter. + flow", 10, 70, q ? 0.7 : 0.9, q ? 1.3 : 1.1);
        hline(10, 70, 1);
        for (int m = 1; m < kMain; ++m)
        {
          auto *g = combine(sv[m], sv[0], 1, (m - 1.5) * 0.25);
          style(g, kMCol[m], kMMk[m]);
          g->Draw("p same");
        }
        page();
      }
    }
    // UE residual (pT_sub - pT_PYTHIA only) / pT_truth: RMS (ratio panel) and mean (difference panel)
    fprintf(out, "==== %s: UE residual (pT_emb - pT_PYTHIA-only) / pT_truth, mean / RMS at truth pT 21 / 31 / 43 GeV\n", kRtag[r]);
    for (int q = 1; q >= 0; --q)
    {
      for (int cl = 0; cl < 4; ++cl)
      {
        Ser sv[kNM];
        for (int m = 0; m < kNM; ++m)
        {
          auto *h2 = dynamic_cast<TH2D *>(get(fj, Form("h2_dsub_%s_%s_c%d", kM[m], kRtag[r], cl)));
          for (int b = 1; h2 && b <= h2->GetNbinsX(); ++b)
          {
            auto *p = h2->ProjectionY("_pd", b, b);
            const bool ok = p->GetEffectiveEntries() > 30;
            sv[m].x.push_back(h2->GetXaxis()->GetBinCenter(b));
            sv[m].y.push_back(ok ? (q ? p->GetRMS() : p->GetMean()) : NAN);
            sv[m].e.push_back(ok ? (q ? p->GetRMSError() : p->GetMeanError()) : NAN);
            delete p;
          }
          if (q == 1 && h2)
          {
            fprintf(out, "%-7s %-32s", kCl[cl], kMLab[m]);
            for (double x : {21.0, 31.0, 43.0})
            {
              auto *p = h2->ProjectionY("_pt", h2->GetXaxis()->FindBin(x - 0.9), h2->GetXaxis()->FindBin(x + 0.9));
              fprintf(out, "  %+.3f / %.3f", p->GetMean(), p->GetRMS());
              delete p;
            }
            fprintf(out, "\n");
          }
        }
        TPad *top, *bot;
        pads(c, top, bot);
        top->cd();
        frame_top(Form("fr_%d_%d_%d", r, q, cl), q ? "RMS (p_{T}^{emb} - p_{T}^{PYTHIA only}) / p_{T}^{truth}" : "#LT(p_{T}^{emb} - p_{T}^{PYTHIA only}) / p_{T}^{truth}#GT", 10, 70, q ? 0 : -0.3, q ? 0.8 : 0.5);
        if (!q) hline(10, 70, 0);
        auto *lg = legend(0.57, 0.66, 0.93, 0.91, 0.85 / kTopFrac);
        for (int m = 0; m < kMain; ++m)
        {
          auto *g = graph(sv[m], (m - 1.5) * 0.25);
          style(g, kMCol[m], kMMk[m]);
          g->Draw("p same");
          lg->AddEntry(g, kMLab[m], "p");
        }
        lg->Draw();
        header(0.20, 0.86, Form("%s, %s", kRlab[r], kCl[cl]), q ? "UE fluctuation left under the jet" : "UE left under the jet", 1 / kTopFrac);
        bot->cd();
        frame_bot(Form("frb_%d_%d_%d", r, q, cl), "truth jet p_{T} (GeV)", q ? "ratio to iter. + flow" : "diff. to iter. + flow", 10, 70, q ? 0.4 : -0.06, q ? 1.2 : 0.06);
        hline(10, 70, q ? 1 : 0);
        for (int m = 1; m < kMain; ++m)
        {
          auto *g = combine(sv[m], sv[0], q, (m - 1.5) * 0.25);
          style(g, kMCol[m], kMMk[m]);
          g->Draw("p same");
        }
        page();
      }
    }
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("rhoflow_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
