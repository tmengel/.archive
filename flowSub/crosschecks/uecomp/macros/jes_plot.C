// JES / JER pages from jes_fill.C (stitched: the per-sample outputs hadd-ed, each sample in its leading-pT window with
// weight sigma_eff / N), sPHENIX style, one plot per page.
//
//   root -l -b -q 'jes_plot.C+("<jes_stitched.root>", "<out.pdf>")'
//
// JES = mean, JER = sigma / mean of a Gaussian fit to the core of pT_reco / pT_truth (two iterations in +-1.5 sigma
// around the peak, searched above 0.15). Partners: PYTHIA-only towers (no UE), iterative Sub1 (no flow), rho (the
// unsubtracted "raw" set of jes_fill.C is not shown). Pages:
//   A, per R: JES and JER vs truth pT per centrality class (PYTHIA-only, iterative, rho) with the ratio rho / iterative;
//      the UE residual (pT_sub - pT_PYTHIA only) / pT_truth, mean (lower panel rho -
//      iterative) and RMS (lower panel rho / iterative), per class; matching efficiency; response distributions at
//      30-35 GeV;
//   B, R = 0.2 vs R = 0.4: JES and JER per class for each method, lower panel R = 0.2 / R = 0.4;
//   C, 2D: pT_reco / pT_truth vs truth pT (each truth-pT column normalised, Gaussian-core JES overlaid) per method,
//      class and R; the UE residual vs truth pT for 0-10 and 50-80 %.
// Numbers in <out>.txt.
#include <TCanvas.h>
#include <TF1.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TPave.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace jesplot
{
  const char *kSets[4] = {"pyo", "raw", "sub1", "rhosub"};
  const char *kSetLab[4] = {"PYTHIA-only towers (no UE)", "embedded, no subtraction", "embedded, iterative (no flow)", "embedded, #rho subtraction"};
  const char *kSetShort[4] = {"PYTHIA-only", "no subtraction", "iterative", "#rho"};
  const int kCol[4] = {kGray + 2, kOrange + 7, kAzure + 2, kRed + 1};
  const int kMk[4] = {24, 25, 20, 21};
  const char *kCl[5] = {"0-10%", "10-30%", "30-50%", "50-80%", "0-80%"};
  const char *kRtag[2] = {"r04", "r02"};
  const char *kRlab[2] = {"R = 0.4, |#eta| < 0.7", "R = 0.2, |#eta| < 0.9"};
  const char *kRshort[2] = {"R = 0.4", "R = 0.2"};
  const int kNB = 25;  // truth-pT points: 2 GeV bins 10-40, 4 GeV bins 40-80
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
  // sz: text scale for pads shorter than the canvas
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
  // canvas split into a main pad (70 %) and a ratio pad (30 %); returns the main pad scale for text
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
  // Gaussian core of h: mean, sigma and errors; false if too few entries
  bool core(TH1D *h, double &mu, double &emu, double &sig, double &esig)
  {
    if (h->GetEffectiveEntries() < 30) return false;
    // peak search on 4x coarser bins above 0.15: subtracted jets with pT ~ 0 (1-3 % of the matches) make a spike at 0
    // that can exceed the fine-binned peak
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
  struct Pt
  {
    bool ok{false};
    double x{0}, jes{0}, ejes{0}, jer{0}, ejer{0};
  };
  void style(TGraphErrors *g, int col, int mk)
  {
    g->SetMarkerStyle(mk);
    g->SetMarkerColor(col);
    g->SetLineColor(col);
    g->SetMarkerSize(1.3);
  }
  // graph of a quantity (0 JES, 1 JER) of a point set, with an x offset
  TGraphErrors *graph(const std::vector<Pt> &v, int q, double dx)
  {
    auto *g = new TGraphErrors();
    for (const auto &p : v)
    {
      if (!p.ok) continue;
      const int n = g->GetN();
      g->SetPoint(n, p.x + dx, q ? p.jer : p.jes);
      g->SetPointError(n, 0, q ? p.ejer : p.ejes);
    }
    return g;
  }
  // ratio a / b point by point (same bins), uncorrelated errors
  TGraphErrors *pt_ratio(const std::vector<Pt> &a, const std::vector<Pt> &b, int q, double dx)
  {
    auto *g = new TGraphErrors();
    for (size_t i = 0; i < a.size(); ++i)
    {
      if (!a[i].ok || !b[i].ok) continue;
      const double va = q ? a[i].jer : a[i].jes, vb = q ? b[i].jer : b[i].jes;
      const double ea = q ? a[i].ejer : a[i].ejes, eb = q ? b[i].ejer : b[i].ejes;
      if (vb == 0) continue;
      const int n = g->GetN();
      g->SetPoint(n, a[i].x + dx, va / vb);
      g->SetPointError(n, 0, std::abs(va / vb) * std::hypot(ea / va, eb / vb));
    }
    return g;
  }
}  // namespace jesplot

void jes_plot(const char *infile, const char *outpdf)
{
  using namespace jesplot;
  set_sphenix_style();
  TFile f(infile);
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

  // ---- Gaussian-core JES / JER per set, R, class and truth-pT bin
  std::vector<Pt> P[4][2][5];
  for (int s = 0; s < 4; ++s)
  {
    for (int r = 0; r < 2; ++r)
    {
      for (int cl = 0; cl < 5; ++cl)
      {
        auto &v = P[s][r][cl];
        auto *h2 = dynamic_cast<TH2D *>(f.Get(Form("h2_resp_%s_%s_c%d", kSets[s], kRtag[r], cl)));
        for (int b = 1; h2 && b <= h2->GetNbinsX();)
        {
          const int w = h2->GetXaxis()->GetBinLowEdge(b) < 40 ? 1 : 2;
          Pt p;
          p.x = 0.5 * (h2->GetXaxis()->GetBinLowEdge(b) + h2->GetXaxis()->GetBinUpEdge(b + w - 1));
          auto *py = h2->ProjectionY("_py", b, b + w - 1);
          double mu, emu, sg, esg;
          if (core(py, mu, emu, sg, esg))
          {
            p.ok = true;
            p.jes = mu;
            p.ejes = emu;
            p.jer = sg / mu;
            p.ejer = (sg / mu) * std::hypot(esg / sg, emu / mu);
          }
          delete py;
          v.push_back(p);
          b += w;
        }
        if (v.empty()) v.resize(kNB);
      }
    }
  }
  auto at = [&](int s, int r, int cl, double x) -> const Pt *
  {
    for (const auto &p : P[s][r][cl])
    {
      if (p.ok && std::abs(p.x - x) < 1.0) return &p;
    }
    return nullptr;
  };

  // ---- tables
  for (int r = 0; r < 2; ++r)
  {
    fprintf(out, "==== %s: JES / JER (Gaussian core) at truth pT 20-22, 30-32, 40-44 GeV\n", kRtag[r]);
    for (int cl = 0; cl < 5; ++cl)
    {
      for (int s : {0, 2, 3})
      {
        fprintf(out, "%-7s %-34s", kCl[cl], kSetLab[s]);
        for (double x : {21.0, 31.0, 42.0})
        {
          const Pt *p = at(s, r, cl, x);
          fprintf(out, "  %.3f / %.3f", p ? p->jes : NAN, p ? p->jer : NAN);
        }
        fprintf(out, "\n");
      }
      fprintf(out, "%-7s %-34s", kCl[cl], "ratio rho / iterative");
      for (double x : {21.0, 31.0, 42.0})
      {
        const Pt *a = at(3, r, cl, x), *b = at(2, r, cl, x);
        fprintf(out, "  %.3f / %.3f", a && b ? a->jes / b->jes : NAN, a && b ? a->jer / b->jer : NAN);
      }
      fprintf(out, "\n");
    }
  }
  fprintf(out, "==== R = 0.2 / R = 0.4: JES / JER ratio at truth pT 20-22, 30-32, 40-44 GeV\n");
  for (int cl = 0; cl < 5; ++cl)
  {
    for (int s : {0, 2, 3})
    {
      fprintf(out, "%-7s %-34s", kCl[cl], kSetLab[s]);
      for (double x : {21.0, 31.0, 42.0})
      {
        const Pt *a = at(s, 1, cl, x), *b = at(s, 0, cl, x);
        fprintf(out, "  %.3f / %.3f", a && b ? a->jes / b->jes : NAN, a && b ? a->jer / b->jer : NAN);
      }
      fprintf(out, "\n");
    }
  }

  // ================= A: methods, per R
  for (int r = 0; r < 2; ++r)
  {
    // JES and JER with rho / iterative
    for (int q = 0; q < 2; ++q)
    {
      for (int cl = 0; cl < 4; ++cl)
      {
        TPad *top, *bot;
        pads(c, top, bot);
        top->cd();
        frame_top(Form("ft_%d_%d_%d", r, q, cl), q ? "JER = #sigma / #mu" : "JES = #LTp_{T}^{reco} / p_{T}^{truth}#GT", 10, 70, q ? 0 : 0.3, q ? 1.0 : 1.5);
        if (!q)
        {
          TLine one(10, 1, 70, 1);
          one.SetLineStyle(2);
          one.DrawClone();
        }
        auto *lg = legend(0.57, 0.70, 0.93, 0.91, 0.85 / kTopFrac);
        for (int s : {0, 2, 3})
        {
          auto *g = graph(P[s][r][cl], q, (s - 2) * 0.3);
          style(g, kCol[s], kMk[s]);
          if (g->GetN()) g->Draw("p same");
          lg->AddEntry(g, kSetLab[s], "p");
        }
        lg->Draw();
        header(0.20, 0.86, Form("%s, %s", kRlab[r], kCl[cl]), "Gaussian core of p_{T}^{reco} / p_{T}^{truth}", 1 / kTopFrac);
        bot->cd();
        frame_bot(Form("fb_%d_%d_%d", r, q, cl), "truth jet p_{T} (GeV)", "#rho / iterative", 10, 70, q ? 0.7 : 0.9, q ? 1.3 : 1.1);
        TLine one(10, 1, 70, 1);
        one.SetLineStyle(2);
        one.DrawClone();
        auto *gr = pt_ratio(P[3][r][cl], P[2][r][cl], q, 0);
        style(gr, kBlack, 20);
        gr->Draw("p same");
        page();
      }
    }
    // UE residual: mean (lower panel rho - iterative) and RMS (lower panel rho / iterative)
    fprintf(out, "==== %s: UE residual (pT_emb - pT_PYTHIA-only) / pT_truth, mean / RMS at truth pT 20-22, 30-32, 40-44 GeV\n", kRtag[r]);
    for (int mode = 0; mode < 2; ++mode)
    {
      for (int cl = 0; cl < 4; ++cl)
      {
        std::vector<double> val[4], err[4], xs;
        for (int s = 2; s < 4; ++s)
        {
          auto *h2 = dynamic_cast<TH2D *>(f.Get(Form("h2_dsub_%s_%s_c%d", kSets[s], kRtag[r], cl)));
          for (int b = 1; h2 && b <= h2->GetNbinsX(); ++b)
          {
            auto *p = h2->ProjectionY("_pd", b, b);
            const bool ok = p->GetEffectiveEntries() > 30;
            val[s].push_back(ok ? (mode ? p->GetRMS() : p->GetMean()) : NAN);
            err[s].push_back(ok ? (mode ? p->GetRMSError() : p->GetMeanError()) : NAN);
            if (s == 2) xs.push_back(h2->GetXaxis()->GetBinCenter(b));
            delete p;
          }
          if (mode == 0 && h2)
          {
            fprintf(out, "%-7s %-34s", kCl[cl], kSetLab[s]);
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
        frame_top(Form("fdt_%d_%d_%d", r, mode, cl), mode ? "RMS (p_{T}^{emb} - p_{T}^{PYTHIA only}) / p_{T}^{truth}" : "#LT(p_{T}^{emb} - p_{T}^{PYTHIA only}) / p_{T}^{truth}#GT", 10, 70, mode ? 0 : -0.3, mode ? 0.8 : 0.5);
        if (!mode)
        {
          TLine z(10, 0, 70, 0);
          z.SetLineStyle(2);
          z.DrawClone();
        }
        auto *lg = legend(0.60, 0.78, 0.94, 0.91, 1 / kTopFrac);
        for (int s = 2; s < 4; ++s)
        {
          auto *g = new TGraphErrors();
          for (size_t i = 0; i < xs.size(); ++i)
          {
            if (!std::isfinite(val[s][i])) continue;
            g->SetPoint(g->GetN(), xs[i] + (s - 2.5) * 0.3, val[s][i]);
            g->SetPointError(g->GetN() - 1, 0, err[s][i]);
          }
          style(g, kCol[s], kMk[s]);
          g->Draw("p same");
          lg->AddEntry(g, kSetLab[s], "p");
        }
        lg->Draw();
        header(0.20, 0.86, Form("%s, %s", kRlab[r], kCl[cl]), mode ? "UE fluctuation left after subtraction" : "UE left after subtraction (detector response removed)", 1 / kTopFrac);
        bot->cd();
        frame_bot(Form("fdb_%d_%d_%d", r, mode, cl), "truth jet p_{T} (GeV)", mode ? "#rho / iterative" : "#rho - iterative", 10, 70, mode ? 0.85 : -0.06, mode ? 1.15 : 0.06);
        TLine ref(10, mode ? 1 : 0, 70, mode ? 1 : 0);
        ref.SetLineStyle(2);
        ref.DrawClone();
        auto *gr = new TGraphErrors();
        for (size_t i = 0; i < xs.size(); ++i)
        {
          if (!std::isfinite(val[2][i]) || !std::isfinite(val[3][i]) || (mode && val[2][i] == 0)) continue;
          const double v = mode ? val[3][i] / val[2][i] : val[3][i] - val[2][i];
          const double e = mode ? v * std::hypot(err[3][i] / val[3][i], err[2][i] / val[2][i]) : std::hypot(err[3][i], err[2][i]);
          gr->SetPoint(gr->GetN(), xs[i], v);
          gr->SetPointError(gr->GetN() - 1, 0, e);
        }
        style(gr, kBlack, 20);
        gr->Draw("p same");
        page();
      }
    }
    // matching efficiency, 0-10 % and 50-80 %
    for (int cl : {0, 3})
    {
      frame(Form("fr_eff_%d_%d", r, cl), "truth jet p_{T} (GeV)", "matching efficiency", 10, 70, 0, 1.6);
      TLine one(10, 1, 70, 1);
      one.SetLineStyle(2);
      one.Draw();
      auto *lg = legend(0.60, 0.20, 0.94, 0.37);
      auto *ht = dynamic_cast<TH1D *>(f.Get(Form("h_truth_%s_c%d", kRtag[r], cl)));
      for (int s : {0, 2, 3})
      {
        auto *hm = dynamic_cast<TH1D *>(f.Get(Form("h_match_%s_%s_c%d", kSets[s], kRtag[r], cl)));
        if (!ht || !hm) continue;
        auto *e = dynamic_cast<TH1D *>(hm->Clone(Form("eff_%d_%d_%d", r, cl, s)));
        e->Divide(e, ht, 1, 1, "B");
        e->SetMarkerStyle(kMk[s]);
        e->SetMarkerColor(kCol[s]);
        e->SetLineColor(kCol[s]);
        e->Draw("p same");
        lg->AddEntry(e, kSetLab[s], "p");
      }
      lg->Draw();
      header(0.20, 0.88, Form("%s, %s", kRlab[r], kCl[cl]), Form("closest reco jet within #DeltaR < %.2f", r ? 0.15 : 0.3));
      page();
    }
    // response distributions at 30-35 GeV, 0-10 %
    {
      TH1D *p[4] = {nullptr};
      double ymax = 0;
      for (int s : {0, 2, 3})
      {
        auto *h2 = dynamic_cast<TH2D *>(f.Get(Form("h2_resp_%s_%s_c0", kSets[s], kRtag[r])));
        if (!h2) continue;
        p[s] = h2->ProjectionY(Form("dist_%d_%d", r, s), h2->GetXaxis()->FindBin(30.1), h2->GetXaxis()->FindBin(34.9));
        p[s]->Rebin(3);
        if (p[s]->Integral() > 0) p[s]->Scale(1 / p[s]->Integral());
        ymax = std::max(ymax, p[s]->GetMaximum());
      }
      frame(Form("fr_dist_%d", r), "p_{T}^{reco} / p_{T}^{truth}", "fraction of matched jets", -0.2, 2.0, 0, 1.6 * ymax);
      auto *lg = legend(0.60, 0.75, 0.94, 0.92);
      for (int s : {0, 2, 3})
      {
        if (!p[s]) continue;
        p[s]->SetLineColor(kCol[s]);
        p[s]->SetLineWidth(2);
        p[s]->Draw("hist same");
        lg->AddEntry(p[s], kSetLab[s], "l");
      }
      lg->Draw();
      header(0.20, 0.88, Form("%s, 0-10%%", kRlab[r]), "truth p_{T} 30-35 GeV");
      page();
    }
  }

  // ================= B: R = 0.2 vs R = 0.4 per method, ratio R = 0.2 / R = 0.4
  for (int q = 0; q < 2; ++q)
  {
    for (int cl = 0; cl < 4; ++cl)
    {
      TPad *top, *bot;
      pads(c, top, bot);
      top->cd();
      frame_top(Form("fRt_%d_%d", q, cl), q ? "JER = #sigma / #mu" : "JES = #LTp_{T}^{reco} / p_{T}^{truth}#GT", 10, 70, q ? 0 : 0.3, q ? 1.0 : 1.5);
      if (!q)
      {
        TLine one(10, 1, 70, 1);
        one.SetLineStyle(2);
        one.DrawClone();
      }
      auto *lg = legend(0.66, 0.50, 0.94, 0.91, 1 / kTopFrac);
      for (int s : {0, 2, 3})
      {
        for (int r = 0; r < 2; ++r)
        {
          auto *g = graph(P[s][r][cl], q, (s - 2) * 0.3 + r * 0.15);
          style(g, kCol[s], r ? (s == 0 ? 26 : (s == 2 ? 24 : 25)) : (s == 0 ? 22 : kMk[s]));
          if (g->GetN()) g->Draw("p same");
          lg->AddEntry(g, Form("%s, %s", kSetShort[s], kRshort[r]), "p");
        }
      }
      lg->Draw();
      header(0.20, 0.86, Form("%s, |#eta| < 1.1 - R", kCl[cl]), "filled R = 0.4, open R = 0.2", 1 / kTopFrac);
      bot->cd();
      frame_bot(Form("fRb_%d_%d", q, cl), "truth jet p_{T} (GeV)", "0.2 / 0.4", 10, 70, q ? 0.6 : 0.82, q ? 1.6 : 1.04);
      TLine one(10, 1, 70, 1);
      one.SetLineStyle(2);
      one.DrawClone();
      for (int s : {0, 2, 3})
      {
        auto *gr = pt_ratio(P[s][1][cl], P[s][0][cl], q, (s - 2) * 0.3);
        style(gr, kCol[s], kMk[s]);
        gr->Draw("p same");
      }
      page();
    }
  }

  // ================= C: 2D distributions
  auto colnorm = [](TH2D *h, const char *name, int rebiny)
  {
    auto *n = dynamic_cast<TH2D *>(h->Clone(name));
    n->SetDirectory(nullptr);
    n->RebinY(rebiny);
    for (int x = 1; x <= n->GetNbinsX(); ++x)
    {
      double s = 0;
      for (int y = 0; y <= n->GetNbinsY() + 1; ++y) s += n->GetBinContent(x, y);
      for (int y = 1; y <= n->GetNbinsY(); ++y) n->SetBinContent(x, y, s > 0 ? n->GetBinContent(x, y) / s : 0);
    }
    return n;
  };
  for (int r = 0; r < 2; ++r)
  {
    for (int s : {0, 2, 3})
    {
      for (int cl = 0; cl < 4; ++cl)
      {
        if (s == 0 && cl > 0) break;  // PYTHIA-only: no centrality dependence, one page (0-80 %)
        const int clh = s == 0 ? 4 : cl;
        auto *h2 = dynamic_cast<TH2D *>(f.Get(Form("h2_resp_%s_%s_c%d", kSets[s], kRtag[r], clh)));
        if (!h2) continue;
        auto *n = colnorm(h2, Form("n2_%d_%d_%d", r, s, cl), 4);
        c->SetRightMargin(0.17);
        c->SetLogz(1);
        n->GetYaxis()->SetRangeUser(-0.5, s == 1 ? 3.0 : 2.0);
        n->GetXaxis()->SetRangeUser(10, 70);
        n->SetMinimum(1e-4);
        n->SetMaximum(0.5);
        n->GetZaxis()->SetTitle("fraction of truth jets per p_{T} bin");
        n->GetZaxis()->SetTitleOffset(1.3);
        n->Draw("colz");
        auto *g = graph(P[s][r][clh], 0, 0);
        style(g, kBlack, 20);
        g->SetMarkerSize(1.0);
        g->Draw("p same");
        TLine one(10, 1, 70, 1);
        one.SetLineStyle(2);
        one.Draw();
        TPave box(0.18, 0.71, 0.66, 0.93, 0, "NDC");
        box.SetFillColor(kWhite);
        box.Draw();
        header(0.20, 0.88, Form("%s, %s", kSetLab[s], kCl[clh]), Form("%s; points: Gaussian-core JES", kRlab[r]));
        page();
      }
    }
    // UE residual 2D, 0-10 and 50-80 %
    for (int s : {2, 3})
    {
      for (int cl : {0, 3})
      {
        auto *h2 = dynamic_cast<TH2D *>(f.Get(Form("h2_dsub_%s_%s_c%d", kSets[s], kRtag[r], cl)));
        if (!h2) continue;
        auto *n = colnorm(h2, Form("nd_%d_%d_%d", r, s, cl), 4);
        c->SetRightMargin(0.17);
        c->SetLogz(1);
        n->GetYaxis()->SetRangeUser(-1.0, 1.0);
        n->GetXaxis()->SetRangeUser(10, 70);
        n->SetMinimum(1e-4);
        n->SetMaximum(0.5);
        n->GetZaxis()->SetTitle("fraction of truth jets per p_{T} bin");
        n->GetZaxis()->SetTitleOffset(1.3);
        n->Draw("colz");
        TLine z(10, 0, 70, 0);
        z.SetLineStyle(2);
        z.Draw();
        TPave box(0.18, 0.75, 0.62, 0.93, 0, "NDC");
        box.SetFillColor(kWhite);
        box.Draw();
        header(0.20, 0.88, Form("UE residual, %s, %s", kSetShort[s], kCl[cl]), kRlab[r]);
        page();
      }
    }
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("jes_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
