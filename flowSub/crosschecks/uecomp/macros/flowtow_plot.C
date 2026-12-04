// Plots of the tower-benchmark flow study (flowtow_ana.C) in the sPHENIX style, MB HIJING and the stitched Jet sample.
//
//   root -l -b -q 'flowtow_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// One plot per page:
//   A  validation: recomputed masks / fits vs the methods' q2
//   B  benchmark: HIJING tower-energy v2 wrt Psi2^RP vs centrality (column-normalized map with mean / median / bands)
//   C  residual v2_m(Psi2^RP) - v2_tower(Psi2^RP) vs centrality per method (maps); summary of mean and RMS
//   D  full modulation-vector error <|q2 - q2^tower|> vs centrality
//   E  plane and autocorrelation vs the excluded flow area, per centrality class and sample:
//      <|q2| - |q2^tower|>, <cos 2(Psi - Psi^tower)>, <cos 2(Psi - Psi2^RP)>, <|q2 - q2^tower|>; the method and its mask
//      applied to the HIJING tower energy alone (the effect of the exclusion by itself); excluded-area distributions
// Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace ftplot
{
  const char *kSampleLab[2] = {"HIJING, 0-20 fm", "PYTHIA8 dijets embedded in HIJING"};
  struct M
  {
    const char *name, *label;
    int col, mk;
  };
  const std::vector<M> kM = {{"iter", "Iterative (calo plane, strips)", kAzure + 2, 20},
                             {"cf", "CaloFlow (calo plane, cones)", kGreen + 2, 33},
                             {"cfnorej", "CaloFlow, no jet rejection", kOrange + 7, 27},
                             {"iternom", "Iterative nominal (as applied, #Psi_{2}^{sEPD})", kViolet + 1, 22}};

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
    s->SetLegendTextSize(0.032);
    s->SetPalette(kBird);
    s->SetNumberContours(80);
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
    if (!l3.empty())
    {
      t.DrawLatex(x, y - 0.132, l3.c_str());
    }
    if (!l4.empty())
    {
      t.DrawLatex(x, y - 0.174, l4.c_str());
    }
  }
  TLegend *leg(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  TGraphErrors *graph(TH1 *h, double dx, int col, int mk, double xmin = -1e9, double xmax = 1e9)
  {
    auto *g = new TGraphErrors();
    auto *p = dynamic_cast<TProfile *>(h);
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double x = h->GetXaxis()->GetBinCenter(b);
      const bool empty = p ? p->GetBinEntries(b) <= 0 : (h->GetBinContent(b) == 0 && h->GetBinError(b) == 0);
      if (x < xmin || x > xmax || empty)
      {
        continue;
      }
      const int n = g->GetN();
      g->SetPoint(n, x + dx, h->GetBinContent(b));
      g->SetPointError(n, 0, h->GetBinError(b));
    }
    g->SetLineColor(col);
    g->SetMarkerColor(col);
    g->SetMarkerStyle(mk);
    g->SetMarkerSize(mk == 33 || mk == 27 ? 1.8 : 1.3);
    g->SetLineWidth(2);
    return g;
  }
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
  double quantile(TH1D *h, double q)
  {
    double x = 0;
    h->ComputeIntegral();
    h->GetQuantiles(1, &x, &q);
    return x;
  }
}  // namespace ftplot

void flowtow_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace ftplot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto H2 = [&](int s, const std::string &n) { return dynamic_cast<TH2D *>(F[s]->Get(n.c_str())); };
  auto PP = [&](int s, const std::string &n) { return dynamic_cast<TProfile2D *>(F[s]->Get(n.c_str())); };

  // column-normalized map with mean / median / 16-84 / 5-95 %
  auto draw_map = [&](TH2D *h, int s, const std::string &tag, const std::string &label, const char *ytitle, double ylo, double yhi, int reb, const std::string &extra)
  {
    const int nc = h->GetNbinsY();
    auto *m = new TH2D(Form("M_%d_%s", s, tag.c_str()), Form(";centrality (%%);%s", ytitle), nc, 0, 100, h->GetNbinsX() / reb, h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
    std::vector<double> xs, mean, q05, q16, q50, q84, q95;
    for (int b = 1; b <= nc; ++b)
    {
      TH1D *p = h->ProjectionX(Form("M_%d_%s_%d", s, tag.c_str(), b), b, b);
      p->Rebin(reb);
      const double n = p->Integral(0, p->GetNbinsX() + 1);
      const double xc = h->GetYaxis()->GetBinCenter(b);
      if (n > 0 && xc < 90)
      {
        for (int y = 1; y <= p->GetNbinsX(); ++y)
        {
          m->SetBinContent(b, y, p->GetBinContent(y) / n);
        }
        xs.push_back(xc);
        mean.push_back(p->GetMean());
        q05.push_back(quantile(p, 0.05));
        q16.push_back(quantile(p, 0.16));
        q50.push_back(quantile(p, 0.50));
        q84.push_back(quantile(p, 0.84));
        q95.push_back(quantile(p, 0.95));
      }
      delete p;
    }
    c->SetRightMargin(0.13);
    c->SetLogz(1);
    m->GetXaxis()->SetRangeUser(0, 90);
    m->GetYaxis()->SetRangeUser(ylo, yhi);
    m->SetMinimum(1e-5);
    m->SetMaximum(0.5);
    m->GetZaxis()->SetTitle("fraction of the centrality bin");
    m->GetZaxis()->SetTitleOffset(1.2);
    m->Draw("colz");
    auto mk = [&](const std::vector<double> &y, int style)
    {
      auto *g = new TGraph(static_cast<int>(xs.size()), xs.data(), y.data());
      g->SetLineStyle(style);
      g->SetLineColor(kRed + 1);
      g->SetLineWidth(3);
      g->Draw("l same");
      return g;
    };
    auto *g50 = mk(q50, 1);
    auto *g16 = mk(q16, 2);
    mk(q84, 2);
    auto *g05 = mk(q05, 3);
    mk(q95, 3);
    auto *gm = new TGraph(static_cast<int>(xs.size()), xs.data(), mean.data());
    gm->SetMarkerStyle(20);
    gm->SetMarkerSize(1.0);
    gm->Draw("p same");
    TLine z(0, 0, 90, 0);
    z.SetLineStyle(2);
    z.SetLineColor(kGray + 2);
    z.DrawClone();
    auto *lg = leg(0.50, 0.70, 0.86, 0.92);
    lg->AddEntry(gm, "mean", "p");
    lg->AddEntry(g50, "median", "l");
    lg->AddEntry(g16, "16-84%", "l");
    lg->AddEntry(g05, "5-95%", "l");
    lg->Draw();
    header(0.19, 0.89, kSampleLab[s], label, extra);
    c->Print(outpdf);
    c->SetLogz(0);
    c->SetRightMargin(0.05);
    fprintf(out, "%-5s %-12s", s ? "jets" : "MB", tag.c_str());
    for (int k = 0; k < 8; ++k)
    {
      TH1D *p = h->ProjectionX(Form("Q_%d_%s_%d", s, tag.c_str(), k), (2 * k) + 1, (2 * k) + 2);
      if (p->Integral() > 0)
      {
        fprintf(out, " | %+.4f [%+.3f,%+.3f]", quantile(p, 0.5), quantile(p, 0.16), quantile(p, 0.84));
      }
      delete p;
    }
    fprintf(out, "\n");
  };
  // mean / RMS per 10 % class from a TH2D (x = value)
  auto mean_rms = [&](TH2D *h, const std::string &tag, TH1D *&mean, TH1D *&rms)
  {
    mean = new TH1D((tag + "_m").c_str(), "", 10, 0, 100);
    rms = new TH1D((tag + "_r").c_str(), "", 10, 0, 100);
    for (int b = 1; b <= 10; ++b)
    {
      TH1D *p = h->ProjectionX(Form("%s_%d", tag.c_str(), b), (2 * b) - 1, 2 * b);
      if (p->GetEffectiveEntries() > 2)
      {
        mean->SetBinContent(b, p->GetMean());
        mean->SetBinError(b, p->GetMeanError());
        rms->SetBinContent(b, p->GetRMS());
        rms->SetBinError(b, p->GetRMSError());
      }
      delete p;
    }
  };

  // ---- A: validation
  fprintf(out, "==== validation: mean |q_recomputed - q_method| (MB / jets), 10%% classes 0-10 ... 70-80\n");
  {
    frame("frA", "centrality (%)", "#LT|q_{2}^{recomputed} - q_{2}^{method}|#GT", 0, 80, 0, 0.01);
    auto *lg = leg(0.52, 0.74, 0.93, 0.93);
    int k = 0;
    for (const char *v : {"iter", "cf"})
    {
      for (int s = 0; s < 2; ++s)
      {
        TH1D *m = nullptr, *r = nullptr;
        mean_rms(H2(s, Form("h2_valid_%s", v)), Form("va_%s_%d", v, s), m, r);
        auto *g = graph(m, (s ? 0.5 : -0.5) + k, k ? kGreen + 2 : kAzure + 2, s ? (k ? 27 : 24) : (k ? 33 : 20), 0, 80);
        g->Draw("p same");
        lg->AddEntry(g, Form("%s, %s", k ? "CaloFlow ring fits + cones" : "Iterative strips", s ? "jets" : "MB"), "p");
        fprintf(out, "%-5s %-5s:", v, s ? "jets" : "MB");
        for (int b = 1; b <= 8; ++b)
        {
          fprintf(out, " %.4f", m->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
      ++k;
    }
    lg->Draw();
    header(0.20, 0.88, "masks and fits recomputed from the tower energies", "vs the methods' own q_{2}");
    c->Print(outpdf);
  }

  // ---- B: benchmark
  fprintf(out, "==== maps: median [16%%, 84%%] per 10%% class 0-10 ... 70-80\n");
  for (int s = 0; s < 2; ++s)
  {
    draw_map(H2(s, "h2_tv2_tower"), s, "tower", "Benchmark: HIJING tower energy, all layers", "v_{2}^{tower} wrt #Psi_{2}^{RP} (event by event)", -0.6, 1.0, 2, "#Sigma E cos 2(#phi - #Psi_{2}^{RP}) / #Sigma E");
  }

  // ---- C: residual maps and summary
  struct R
  {
    const char *name, *label, *extra;
    bool jets;
  };
  const std::vector<R> res = {{"iter", "Iterative calo strips, wrt #Psi_{2}^{RP}", "benchmark: all layers", true},
                              {"cf", "CaloFlow all layers, wrt #Psi_{2}^{RP}", "benchmark: all layers", true},
                              {"cfnorej", "CaloFlow no jet rejection, wrt #Psi_{2}^{RP}", "benchmark: all layers", true},
                              {"iternom", "Iterative nominal (as applied, #Psi_{2}^{sEPD})", "benchmark: all layers, wrt #Psi_{2}^{RP}", true},
                              {"cfL0", "CaloFlow EMCal, wrt #Psi_{2}^{RP}", "benchmark: EMCal towers", false},
                              {"cfL1", "CaloFlow inner HCal, wrt #Psi_{2}^{RP}", "benchmark: inner HCal towers", false},
                              {"cfL2", "CaloFlow outer HCal, wrt #Psi_{2}^{RP}", "benchmark: outer HCal towers", false},
                              {"iter_hij", "Iterative strips on the HIJING towers only", "exclusion effect alone", true},
                              {"cf_hij", "CaloFlow cones + fits on the HIJING towers only", "exclusion effect alone", true}};
  for (int s = 0; s < 2; ++s)
  {
    for (const auto &r : res)
    {
      if (s == 1 && !r.jets)
      {
        continue;
      }
      if (s == 0 && (std::string(r.name) == "iter_hij" || std::string(r.name) == "cf_hij"))
      {
        continue;  // identical to the methods in MB (no PYTHIA)
      }
      TH2D *h = H2(s, std::string("h2_tres_") + r.name);
      if (h && h->GetEntries() > 0)
      {
        draw_map(h, s, std::string("res_") + r.name, r.label, "v_{2}(#Psi_{2}^{RP}) - v_{2}^{tower}(#Psi_{2}^{RP})", -0.4, 0.4, 4, r.extra);
      }
    }
  }
  for (int page = 0; page < 2; ++page)
  {
    frame(Form("frC%d", page), "centrality (%)", page ? "RMS of v_{2} - v_{2}^{tower} (wrt #Psi_{2}^{RP})" : "#LTv_{2} - v_{2}^{tower}#GT (wrt #Psi_{2}^{RP})", 0, 80, page ? 0 : -0.07, page ? 0.25 : 0.05);
    if (page == 0)
    {
      TLine z(0, 0, 80, 0);
      z.SetLineStyle(2);
      z.DrawClone();
    }
    auto *lg = leg(0.52, 0.68, 0.93, 0.93);
    fprintf(out, "==== %s of v2 - v2_tower wrt Psi2^RP, 10%% classes 0-10 ... 70-80\n", page ? "RMS" : "mean");
    for (size_t k = 0; k < kM.size(); ++k)
    {
      for (int s = 0; s < 2; ++s)
      {
        TH1D *m = nullptr, *r = nullptr;
        mean_rms(H2(s, std::string("h2_tres_") + kM[k].name), Form("cr_%d_%zu_%d", page, k, s), m, r);
        TH1D *h = page ? r : m;
        auto *g = graph(h, 0.8 * (k - 1.5) + (s ? 0.3 : -0.3), kM[k].col, s ? (kM[k].mk == 33 ? 27 : kM[k].mk + 4) : kM[k].mk, 0, 80);
        g->Draw("p same");
        if (s == 0)
        {
          lg->AddEntry(g, kM[k].label, "p");
        }
        fprintf(out, "%-5s %-8s:", s ? "jets" : "MB", kM[k].name);
        for (int b = 1; b <= 8; ++b)
        {
          fprintf(out, " %+.4f", h->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
    }
    lg->Draw();
    header(0.20, 0.88, "filled: HIJING MB, open: PYTHIA8 + HIJING", "benchmark: HIJING tower energy");
    c->Print(outpdf);
  }

  // ---- D: full vector error vs centrality
  {
    frame("frD", "centrality (%)", "#LT|q_{2} - q_{2}^{tower}|#GT", 0, 80, 0, 0.3);
    auto *lg = leg(0.52, 0.68, 0.93, 0.93);
    fprintf(out, "==== mean |q2 - q2_tower| (full modulation vector), 10%% classes\n");
    for (size_t k = 0; k < kM.size(); ++k)
    {
      for (int s = 0; s < 2; ++s)
      {
        TH1D *m = nullptr, *r = nullptr;
        mean_rms(H2(s, std::string("h2_dq_") + kM[k].name), Form("dq_%zu_%d", k, s), m, r);
        auto *g = graph(m, 0.8 * (k - 1.5) + (s ? 0.3 : -0.3), kM[k].col, s ? (kM[k].mk == 33 ? 27 : kM[k].mk + 4) : kM[k].mk, 0, 80);
        g->Draw("p same");
        if (s == 0)
        {
          lg->AddEntry(g, kM[k].label, "p");
        }
        fprintf(out, "%-5s %-8s:", s ? "jets" : "MB", kM[k].name);
        for (int b = 1; b <= 8; ++b)
        {
          fprintf(out, " %.4f", m->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
    }
    lg->Draw();
    header(0.20, 0.88, "filled: HIJING MB, open: PYTHIA8 + HIJING", "q_{2} = |q_{2}| e^{2i#Psi}: amplitude and plane together");
    c->Print(outpdf);
  }

  // ---- E: vs excluded area
  struct Q
  {
    const char *pre, *ytitle, *tag;
    double y0, y1;
    bool zero, one;
  };
  const std::vector<Q> qs = {{"p2_dmag_", "#LT|q_{2}| - |q_{2}^{tower}|#GT", "dmag", -0.03, 0.06, true, false},
                             {"p2_cos_", "#LTcos 2(#Psi - #Psi^{tower})#GT", "cos", 0, 1.5, false, true},
                             {"p2_cosrp_", "#LTcos 2(#Psi - #Psi_{2}^{RP})#GT", "cosrp", 0, 1.5, false, true},
                             {"p2_dq_", "#LT|q_{2} - q_{2}^{tower}|#GT", "dq", 0, 0.12, false, false}};
  struct S
  {
    const char *name, *label;
    int col, mk;
  };
  const std::vector<S> series = {{"iter", "Iterative (method)", kAzure + 2, 20},
                                 {"iter_hij", "Iterative strips, HIJING towers only", kAzure + 2, 24},
                                 {"cf", "CaloFlow (method)", kGreen + 2, 33},
                                 {"cf_hij", "CaloFlow cones, HIJING towers only", kGreen + 2, 27}};
  const std::vector<std::pair<int, int>> classes = {{0, 10}, {10, 30}, {30, 50}};
  for (const auto &q : qs)
  {
    fprintf(out, "==== %s vs excluded area (bins of 0.05)\n", q.ytitle);
    for (int s = 0; s < 2; ++s)
    {
      for (const auto &[c0, c1] : classes)
      {
        frame(Form("frE_%s_%d_%d", q.tag, s, c0), "excluded flow area (fraction of the towers)", q.ytitle, 0, 0.8, q.y0, q.y1);
        if (q.zero)
        {
          TLine z(0, 0, 0.8, 0);
          z.SetLineStyle(2);
          z.DrawClone();
        }
        if (q.one)
        {
          TLine o(0, 1, 0.8, 1);
          o.SetLineStyle(2);
          o.DrawClone();
        }
        auto *lg = leg(0.52, 0.68, 0.93, 0.93);
        std::vector<S> ser = series;
        if (std::string(q.tag) == "cosrp")
        {
          ser.push_back({"tower", "Benchmark (all HIJING towers)", kBlack, 21});
        }
        for (size_t k = 0; k < ser.size(); ++k)
        {
          TProfile2D *p = PP(s, std::string(q.pre) + ser[k].name);
          if (!p)
          {
            continue;
          }
          TProfile *px = p->ProfileX(Form("E_%s_%d_%d_%zu", q.tag, s, c0, k), p->GetYaxis()->FindBin(c0 + 0.1), p->GetYaxis()->FindBin(c1 - 0.1));
          // drop area bins with few entries
          for (int b = 1; b <= px->GetNbinsX(); ++b)
          {
            if (px->GetBinEntries(b) < 20 && s == 0)
            {
              px->SetBinEntries(b, 0);
            }
          }
          auto *g = graph(px, 0.004 * (static_cast<double>(k) - 1.5), ser[k].col, ser[k].mk);
          g->Draw("p same");
          lg->AddEntry(g, ser[k].label, "p");
          fprintf(out, "%-5s %2d-%2d%% %-9s:", s ? "jets" : "MB", c0, c1, ser[k].name);
          for (int b = 1; b <= 16; ++b)
          {
            if (px->GetBinEntries(b) > 0)
            {
              fprintf(out, " %.2f:%+.4f", px->GetXaxis()->GetBinCenter(b), px->GetBinContent(b));
            }
          }
          fprintf(out, "\n");
        }
        lg->Draw();
        header(0.20, 0.88, kSampleLab[s], Form("%d-%d%%, calorimeter planes", c0, c1));
        c->Print(outpdf);
      }
    }
  }
  // excluded-area distributions
  for (int s = 0; s < 2; ++s)
  {
    c->SetLogy(1);
    frame(Form("frEa%d", s), "excluded flow area (fraction of the towers)", "fraction of events", 0, 1, 1e-5, 10);
    auto *lg = leg(0.52, 0.70, 0.93, 0.93);
    fprintf(out, "==== %s: mean excluded flow area per 10%% class (iter / cf)\n", s ? "jets" : "MB");
    int k = 0;
    for (const char *f : {"iter", "cf"})
    {
      for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
      {
        TH2D *h = H2(s, Form("h2_area_%s", f));
        TH1D *p = h->ProjectionX(Form("ea_%d_%s_%d", s, f, c0), h->GetYaxis()->FindBin(c0 + 0.1), h->GetYaxis()->FindBin(c1 - 0.1));
        if (p->Integral() <= 0)
        {
          continue;
        }
        p->Rebin(2);
        p->Scale(1. / p->Integral());
        p->SetLineColor(k < 2 ? kAzure + 2 : kGreen + 2);
        p->SetLineStyle(c0 == 0 ? 1 : 2);
        p->SetLineWidth(3);
        p->Draw("hist same");
        lg->AddEntry(p, Form("%s, %d-%d%%", std::string(f) == "iter" ? "Iterative strips" : "CaloFlow cones", c0, c1), "l");
        ++k;
      }
      TH2D *h = H2(s, Form("h2_area_%s", f));
      fprintf(out, "%-5s:", f);
      for (int b = 1; b <= 8; ++b)
      {
        TH1D *p = h->ProjectionX(Form("eam_%d_%s_%d", s, f, b), (2 * b) - 1, 2 * b);
        fprintf(out, " %.3f", p->GetMean());
        delete p;
      }
      fprintf(out, "\n");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[s], "area excluded from the flow fit");
    c->Print(outpdf);
    c->SetLogy(0);
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("flowtow_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
