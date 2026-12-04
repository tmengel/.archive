// Plots of the sEPD-plane vs calorimeter-plane flow modulation (sepd_ana.C), sPHENIX style.
//
//   root -l -b -q 'sepd_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// Error of the applied modulation vs the HIJING tower-energy benchmark, RMS over events of |q_app - q_t|
// (the per-tower modulation error, RMS over phi, is sqrt(2) times this):
//   no modulation              sqrt<|q_t|^2>
//   sEPD, raw v2_obs           sqrt(<o^2> - 2<o proj> + <|q_t|^2>)            (the nominal iterative: o = iter2_bkg_v2)
//   sEPD, v2_obs / R           sqrt(<o^2>/R^2 - 2<o proj>/R + <|q_t|^2>)      R = <cos 2(Psi_E - Psi2^RP)> (true)
//   sEPD, CaloFlow v2_obs      as raw, o = cf_v2_sepd
//   sEPD, best constant        sqrt(<|q_t|^2> - <proj>^2): the floor for any amplitude fixed per centrality
//   calo planes                sqrt<|q_m - q_t|^2>, m = iterative, CaloFlow
// One plot per page: the error vs centrality (MB, jets); the fraction of the modulation variance removed,
// 1 - MSE / <|q_t|^2> (MB, jets); the v2 measurement <v2_obs>/R vs the benchmark <v2_tower(Psi2^RP)>; the error vs the
// flow-excluded area at 0-10 % (MB, jets). Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TH1D.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <functional>
#include <map>
#include <string>
#include <vector>

namespace seplot
{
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
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
  struct Ser
  {
    std::string key, label;
    int col, mk, ls;
  };
  const std::vector<Ser> kSer = {{"none", "no modulation", kGray + 2, 0, 2},
                                 {"nom", "sEPD, raw v_{2}^{obs} (nominal)", kViolet + 1, 22, 1},
                                 {"nomR", "sEPD, v_{2}^{obs} / R", kRed + 1, 23, 1},
                                 {"cfE", "sEPD, CaloFlow v_{2}^{obs}", kOrange + 7, 34, 1},
                                 {"best", "sEPD, best constant amplitude", kBlack, 25, 1},
                                 {"iter", "Iterative, calo plane", kAzure + 2, 20, 1},
                                 {"cf", "CaloFlow, calo plane", kGreen + 2, 33, 1}};
}  // namespace seplot

void sepd_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace seplot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());

  // moments -> errors, for a getter g(name) returning the mean of a moment in one bin
  auto errors = [](const std::function<double(const std::string &)> &g, double R)
  {
    std::map<std::string, double> e;
    const double qt2 = g("qt2"), proj = g("proj");
    auto raw = [&](int k, double c) { return std::sqrt(std::max(0.0, (c * c * g(Form("o%dsq", k))) - (2 * c * g(Form("o%dproj", k))) + qt2)); };
    e["none"] = std::sqrt(qt2);
    e["nom"] = raw(0, 1);
    e["nomR"] = R > 0.02 ? raw(0, 1 / R) : NAN;
    e["cfE"] = raw(2, 1);
    e["best"] = std::sqrt(std::max(0.0, qt2 - (proj * proj)));
    e["iter"] = std::sqrt(g("dq2_iter"));
    e["cf"] = std::sqrt(g("dq2_cf"));
    return e;
  };

  // ---- error vs centrality, and the fraction of the modulation variance removed
  std::map<std::string, std::vector<double>> err[2];
  std::vector<double> xs[2], Rs[2], qt2s[2];
  for (int s = 0; s < 2; ++s)
  {
    std::map<std::string, TProfile *> p;
    for (const char *q : {"proj", "qt2", "o0sq", "o0proj", "o2sq", "o2proj", "dq2_iter", "dq2_cf", "cosE"})
    {
      p[q] = dynamic_cast<TProfile *>(F[s]->Get(Form("p1_%s", q))->Clone(Form("c_%d_%s", s, q)));
      p[q]->Rebin(2);
    }
    p["o1sq"] = p["o0sq"];
    p["o1proj"] = p["o0proj"];
    for (int b = 1; b <= 8; ++b)
    {
      if (p["qt2"]->GetBinEntries(b) <= 0)
      {
        continue;
      }
      auto g = [&](const std::string &n) { return p.count(n) ? p[n]->GetBinContent(b) : 0.0; };
      const double R = g("cosE");
      auto e = errors(g, R);
      xs[s].push_back(p["qt2"]->GetXaxis()->GetBinCenter(b));
      Rs[s].push_back(R);
      qt2s[s].push_back(g("qt2"));
      for (const auto &se : kSer)
      {
        err[s][se.key].push_back(e[se.key]);
      }
    }
  }
  fprintf(out, "==== RMS |q_app - q_t| vs centrality (10%% classes 0-10 ... 70-80); R = true sEPD resolution\n");
  for (int s = 0; s < 2; ++s)
  {
    fprintf(out, "%-5s R          :", s ? "jets" : "MB");
    for (double r : Rs[s])
    {
      fprintf(out, " %.3f", r);
    }
    fprintf(out, "\n");
    for (const auto &se : kSer)
    {
      fprintf(out, "%-5s %-10s :", s ? "jets" : "MB", se.key.c_str());
      for (double v : err[s][se.key])
      {
        fprintf(out, " %.4f", v);
      }
      fprintf(out, "\n");
    }
  }
  for (int page = 0; page < 2; ++page)
  {
    for (int s = 0; s < 2; ++s)
    {
      double hi = 0;
      for (const auto &se : kSer)
      {
        for (size_t i = 0; i < xs[s].size(); ++i)
        {
          const double v = page ? 1 - (std::pow(err[s][se.key][i], 2) / qt2s[s][i]) : err[s][se.key][i];
          if (std::isfinite(v))
          {
            hi = std::max(hi, v);
          }
        }
      }
      frame(Form("fr%d%d", page, s), "centrality (%)", page ? "fraction of the modulation variance removed" : "RMS |q_{2}^{applied} - q_{2}^{tower}|", 0, 80, page ? -0.6 : 0, page ? 2.0 : hi * 2.0);
      if (page)
      {
        TLine z(0, 0, 80, 0);
        z.SetLineStyle(2);
        z.DrawClone();
      }
      auto *lg = leg(0.60, 0.60, 0.94, 0.93);
      for (const auto &se : kSer)
      {
        if (page && se.key == "none")
        {
          continue;
        }
        auto *g = new TGraph();
        for (size_t i = 0; i < xs[s].size(); ++i)
        {
          const double v = page ? 1 - (std::pow(err[s][se.key][i], 2) / qt2s[s][i]) : err[s][se.key][i];
          if (std::isfinite(v))
          {
            g->SetPoint(g->GetN(), xs[s][i], v);
          }
        }
        g->SetLineColor(se.col);
        g->SetMarkerColor(se.col);
        g->SetLineStyle(se.ls);
        g->SetLineWidth(3);
        g->SetMarkerStyle(se.mk > 0 ? se.mk : 1);
        g->SetMarkerSize(se.mk == 33 ? 1.8 : 1.4);
        g->Draw(se.mk > 0 ? "lp same" : "l same");
        lg->AddEntry(g, se.label.c_str(), se.mk > 0 ? "lp" : "l");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[s], "vs HIJING tower modulation", page ? "1 - MSE / #LT|q_{2}^{tower}|^{2}#GT" : "");
      c->Print(outpdf);
    }
  }
  if (true)
  {
    fprintf(out, "==== fraction of the modulation variance removed, 1 - MSE/<|q_t|^2>\n");
    for (int s = 0; s < 2; ++s)
    {
      for (const auto &se : kSer)
      {
        fprintf(out, "%-5s %-10s :", s ? "jets" : "MB", se.key.c_str());
        for (size_t i = 0; i < xs[s].size(); ++i)
        {
          fprintf(out, " %+.3f", 1 - (std::pow(err[s][se.key][i], 2) / qt2s[s][i]));
        }
        fprintf(out, "\n");
      }
    }
  }

  // ---- v2 measurement with the sEPD plane
  fprintf(out, "==== v2 measurement: <v2_obs>/R vs the benchmark <v2_tower(Psi2^RP)> (10%% classes)\n");
  for (int s = 0; s < 2; ++s)
  {
    frame(Form("frv%d", s), "centrality (%)", "#LTv_{2}#GT", 0, 80, 0, 0.12);
    auto *lg = leg(0.48, 0.68, 0.93, 0.93);
    std::map<std::string, TProfile *> p;
    for (const char *q : {"o0", "o1", "o2", "cosE", "v2rp_t"})
    {
      p[q] = dynamic_cast<TProfile *>(F[s]->Get(Form("p1_%s", q))->Clone(Form("v_%d_%s", s, q)));
      p[q]->Rebin(2);
    }
    struct V
    {
      const char *key, *label;
      int col, mk;
      bool corr;
    };
    const std::vector<V> vs = {{"v2rp_t", "Benchmark: tower v_{2} wrt #Psi_{2}^{RP}", kBlack, 0, false},
                               {"o0", "nominal v_{2}^{obs}(#Psi_{sEPD}), raw", kViolet + 1, 26, false},
                               {"o0", "nominal v_{2}^{obs}(#Psi_{sEPD}) / R", kViolet + 1, 22, true},
                               {"o2", "CaloFlow v_{2}^{obs}(#Psi_{sEPD}) / R", kGreen + 2, 33, true}};
    for (const auto &v : vs)
    {
      auto *g = new TGraph();
      fprintf(out, "%-5s %-28s:", s ? "jets" : "MB", v.label);
      for (int b = 1; b <= 8; ++b)
      {
        if (p[v.key]->GetBinEntries(b) <= 0)
        {
          continue;
        }
        const double y = p[v.key]->GetBinContent(b) / (v.corr ? p["cosE"]->GetBinContent(b) : 1.0);
        g->SetPoint(g->GetN(), p[v.key]->GetXaxis()->GetBinCenter(b), y);
        fprintf(out, " %.4f", y);
      }
      fprintf(out, "\n");
      g->SetLineColor(v.col);
      g->SetMarkerColor(v.col);
      g->SetLineWidth(3);
      g->SetMarkerStyle(v.mk > 0 ? v.mk : 1);
      g->SetMarkerSize(v.mk == 33 ? 1.8 : 1.4);
      g->Draw(v.mk > 0 ? "p same" : "l same");
      lg->AddEntry(g, v.label, v.mk > 0 ? "p" : "l");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[s], "R = #LTcos 2(#Psi_{sEPD} - #Psi_{2}^{RP})#GT (true)");
    c->Print(outpdf);
  }

  // ---- error vs flow-excluded area, 0-10 %
  fprintf(out, "==== 0-10%%: RMS |q_app - q_t| vs flow-excluded area (bins of 0.05)\n");
  for (int s = 0; s < 2; ++s)
  {
    frame(Form("fra%d", s), "flow-excluded area (fraction of the towers)", "RMS |q_{2}^{applied} - q_{2}^{tower}|", 0, 0.8, 0, 0.09);
    auto *lg = leg(0.48, 0.66, 0.93, 0.93);
    // calo planes vs their own area; sEPD variants vs the iterative area (the nominal) and the CaloFlow area
    struct A
    {
      const char *suffix, *key, *label;
      int col, mk;
    };
    const std::vector<A> as = {{"iter", "iter", "Iterative calo plane (vs strip area)", kAzure + 2, 20},
                               {"cf", "cf", "CaloFlow calo plane (vs cone area)", kGreen + 2, 33},
                               {"iter", "nom", "sEPD, nominal raw (vs strip area)", kViolet + 1, 22},
                               {"iter", "nomR", "sEPD, v_{2}^{obs} / R (vs strip area)", kRed + 1, 23},
                               {"iter", "best", "sEPD, best constant (vs strip area)", kBlack, 25}};
    for (const auto &a : as)
    {
      std::map<std::string, TProfile *> px;
      for (const char *q : {"proj", "qt2", "o0sq", "o0proj", "o2sq", "o2proj", "dq2_iter", "dq2_cf", "cosE"})
      {
        auto *p2 = dynamic_cast<TProfile2D *>(F[s]->Get(Form("p2_%s_%s", q, a.suffix)));
        px[q] = p2->ProfileX(Form("a_%d_%s_%s_%s", s, a.suffix, a.key, q), 1, 2);
      }
      // the resolution at 0-10 % from the centrality profile (not per area bin)
      auto *pc = dynamic_cast<TProfile *>(F[s]->Get("p1_cosE"));
      const double R = (pc->GetBinContent(1) * pc->GetBinEntries(1) + pc->GetBinContent(2) * pc->GetBinEntries(2)) / (pc->GetBinEntries(1) + pc->GetBinEntries(2));
      auto *g = new TGraph();
      fprintf(out, "%-5s %-26s:", s ? "jets" : "MB", a.label);
      for (int b = 1; b <= px["qt2"]->GetNbinsX(); ++b)
      {
        if (px["qt2"]->GetBinEntries(b) < (s ? 5 : 30))
        {
          continue;
        }
        auto gg = [&](const std::string &n) { return px.count(n) ? px[n]->GetBinContent(b) : 0.0; };
        const double y = errors(gg, R)[a.key];
        if (!std::isfinite(y))
        {
          continue;
        }
        g->SetPoint(g->GetN(), px["qt2"]->GetXaxis()->GetBinCenter(b), y);
        fprintf(out, " %.2f:%.4f", px["qt2"]->GetXaxis()->GetBinCenter(b), y);
      }
      fprintf(out, "\n");
      g->SetLineColor(a.col);
      g->SetMarkerColor(a.col);
      g->SetLineWidth(2);
      g->SetMarkerStyle(a.mk);
      g->SetMarkerSize(a.mk == 33 ? 1.8 : 1.4);
      g->Draw("lp same");
      lg->AddEntry(g, a.label, "lp");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[s], "0-10%");
    c->Print(outpdf);
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("sepd_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
