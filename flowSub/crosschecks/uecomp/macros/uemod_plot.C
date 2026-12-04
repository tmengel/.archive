// Which method modulates the UE best: the flow configurations of the UE-subtraction scan (uesub_ana.C) compared with
// the TRUE pedestal for every method, so that only the applied modulation differs. sPHENIX style.
//
//   root -l -b -q 'uemod_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// Per flow configuration f, cone set and 10 % class (true pedestal throughout; err = sum_cone (E_HIJING - UE)/cosh):
//   gain     = (MSE_none - MSE_f) / (MSE_none - MSE_oracle4): the fraction of the achievable modulation gain realized
//              (1 = as good as the true tower modulation n = 1-4, 0 = no better than no modulation, < 0 harmful)
//   moderr   = sqrt(max(0, MSE_f - MSE_oracle4)): the error added by the modulation estimate (GeV)
//   b        = residual cos 2(phi_cone - Psi2^RP) modulation of <err> (GeV)
//   dbias    = <err>_f - <err>_oracle4 on the truth-jet cones: bias induced by the modulation estimate [jets]
// Flows per method (iter, rho, cf): nominal, own, own4, cone4, cone2, cone24, sepd, sepd2 (+ cfmodel for cf); the
// method-independent options none, all, all4 and the references oracle / oracle4 are listed once.
// Pages: gain vs centrality per method and cone set; best realistic option of each method vs centrality; dbias.
// Tables in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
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
#include <map>
#include <string>
#include <vector>

namespace umplot
{
  const std::vector<std::string> kMeth = {"iter", "rho", "cf"};
  const std::map<std::string, std::string> kMethLab = {{"iter", "Iterative"}, {"rho", "Per-layer #rho"}, {"cf", "CaloFlow"}};
  const std::vector<std::string> kOwnFlows = {"nominal", "own", "own4", "cone4", "cone2", "cone24", "sepd", "sepd2", "emc_cone2", "emc_cone24"};
  const std::vector<std::string> kCommon = {"none", "all", "all4", "emc_all", "emc_all4", "oracle", "oracle4"};
  const std::map<std::string, std::string> kLab = {{"none", "no modulation"},
                                                   {"nominal", "nominal (as applied)"},
                                                   {"own", "calo plane, own flow mask, v_{2}"},
                                                   {"own4", "calo plane, own flow mask, n = 1-4"},
                                                   {"cone4", "calo plane, 0.4 cones on seeds, v_{2}"},
                                                   {"cone2", "calo plane, 0.2 cones on seeds, v_{2}"},
                                                   {"cone24", "calo plane, 0.2 cones on seeds, n = 1-4"},
                                                   {"all", "calo plane, no exclusion, v_{2}"},
                                                   {"all4", "calo plane, no exclusion, n = 1-4"},
                                                   {"sepd", "sEPD plane, own-mask projection"},
                                                   {"sepd2", "sEPD plane, 0.2-cone projection"},
                                                   {"cfmodel", "CaloFlow UE model n = 1-4"},
                                                   {"oracle", "oracle: true tower v_{2}"},
                                                   {"oracle4", "oracle: true tower n = 1-4"},
                                                   {"emc_all", "EMCal only, no exclusion, v_{2}"},
                                                   {"emc_all4", "EMCal only, no exclusion, n = 1-4"},
                                                   {"emc_cone2", "EMCal only, 0.2 cones on seeds, v_{2}"},
                                                   {"emc_cone24", "EMCal only, 0.2 cones on seeds, n = 1-4"}};
  const std::map<std::string, int> kCol = {{"none", kGray + 2},   {"nominal", kViolet + 1}, {"own", kAzure + 2},   {"own4", kAzure + 2}, {"cone4", kCyan + 2},
                                           {"cone2", kTeal + 2},  {"cone24", kTeal + 2},    {"all", kOrange + 7},  {"all4", kOrange + 7}, {"sepd", kRed + 1},
                                           {"sepd2", kPink + 6},  {"cfmodel", kGreen + 2},  {"oracle", kBlack},    {"oracle4", kBlack},
                                           {"emc_all", kMagenta + 1}, {"emc_all4", kMagenta + 1}, {"emc_cone2", kRed + 2}, {"emc_cone24", kRed + 2}};
  const std::map<std::string, int> kMk = {{"none", 24},  {"nominal", 22}, {"own", 25},  {"own4", 21},  {"cone4", 26},   {"cone2", 32},  {"cone24", 23},
                                          {"all", 27},   {"all4", 33},    {"sepd", 20}, {"sepd2", 24}, {"cfmodel", 34}, {"oracle", 1},  {"oracle4", 1},
                                          {"emc_all", 28}, {"emc_all4", 29}, {"emc_cone2", 26}, {"emc_cone24", 22}};
  const char *kSampleLab[2] = {"HIJING, 0-20 fm", "PYTHIA8 dijets embedded in HIJING"};
  const int kMethCol[3] = {kAzure + 2, kRed + 1, kGreen + 2};
  const int kMethMk[3] = {20, 21, 33};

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
    s->SetLegendTextSize(0.028);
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
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
  struct Stat
  {
    double mse{NAN}, mean{NAN}, b{NAN};
  };
}  // namespace umplot

void uemod_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace umplot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());

  // statistics with the true pedestal; method-independent flows are read from the "iter" copy
  auto stat = [&](int s, const std::string &cone, const std::string &m, const std::string &f, int k) -> Stat
  {
    Stat st;
    const std::string mm = (f == "none" || f == "all" || f == "all4" || f == "emc_all" || f == "emc_all4" || f == "oracle" || f == "oracle4") ? "iter" : m;
    const std::string key = mm + "_true_" + f;
    auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_%s_%s", cone.c_str(), key.c_str())));
    auto *p = dynamic_cast<TProfile2D *>(F[s]->Get(Form("p2_%sphi_%s", cone.c_str(), key.c_str())));
    if (!h || !p)
    {
      return st;
    }
    TH1D *x = h->ProjectionX(Form("x_%d_%s_%s_%d", s, cone.c_str(), key.c_str(), k), (2 * k) + 1, (2 * k) + 2);
    if (x->GetEffectiveEntries() > 5)
    {
      st.mean = x->GetMean();
      st.mse = (x->GetRMS() * x->GetRMS()) + (st.mean * st.mean);
    }
    delete x;
    TProfile *px = p->ProfileX(Form("px_%d_%s_%s_%d", s, cone.c_str(), key.c_str(), k), (2 * k) + 1, (2 * k) + 2);
    double S = 0, Sx = 0, Sy = 0, Sxx = 0, Sxy = 0;
    for (int b = 1; b <= px->GetNbinsX(); ++b)
    {
      const double w = px->GetBinEntries(b);
      if (w <= 0)
      {
        continue;
      }
      const double xx = std::cos(2 * px->GetXaxis()->GetBinCenter(b)), yy = px->GetBinContent(b);
      S += w;
      Sx += w * xx;
      Sy += w * yy;
      Sxx += w * xx * xx;
      Sxy += w * xx * yy;
    }
    const double den = (S * Sxx) - (Sx * Sx);
    if (den > 0)
    {
      st.b = ((S * Sxy) - (Sx * Sy)) / den;
    }
    delete px;
    return st;
  };
  auto gain = [&](int s, const std::string &cone, const std::string &m, const std::string &f, int k)
  {
    const double n = stat(s, cone, m, "none", k).mse, o = stat(s, cone, m, "oracle4", k).mse, v = stat(s, cone, m, f, k).mse;
    return (n - o) > 0 ? (n - v) / (n - o) : NAN;
  };
  auto moderr = [&](int s, const std::string &cone, const std::string &m, const std::string &f, int k)
  {
    const double o = stat(s, cone, m, "oracle4", k).mse, v = stat(s, cone, m, f, k).mse;
    return std::sqrt(std::max(0.0, v - o));
  };
  auto flows_of = [](const std::string &m)
  {
    std::vector<std::string> v = kOwnFlows;
    if (m == "cf")
    {
      v.push_back("cfmodel");
    }
    return v;
  };

  const std::vector<std::pair<int, std::string>> sets = {{0, "rc"}, {1, "rc"}, {1, "jc"}};
  const char *setLab[3] = {"MB, random cones", "jets, random cones (> 0.8 from the leading jets)", "jets, cones on truth jets (pT > 10, |eta| < 0.7)"};

  // ---- tables
  for (size_t si = 0; si < sets.size(); ++si)
  {
    const auto &[s, cone] = sets[si];
    fprintf(out, "==== %s, TRUE pedestal: gain / moderr (GeV) / b (GeV), classes 0-10 ... 70-80 %%\n", setLab[si]);
    fprintf(out, "reference RMSE (GeV): none / oracle4:");
    for (int k = 0; k < 8; ++k)
    {
      fprintf(out, "  %.2f/%.2f", std::sqrt(stat(s, cone, "iter", "none", k).mse), std::sqrt(stat(s, cone, "iter", "oracle4", k).mse));
    }
    fprintf(out, "\n");
    auto row = [&](const std::string &m, const std::string &f)
    {
      fprintf(out, "%-4s %-8s:", m.c_str(), f.c_str());
      for (int k = 0; k < 8; ++k)
      {
        fprintf(out, "  %+5.2f/%4.2f/%+5.2f", gain(s, cone, m, f, k), moderr(s, cone, m, f, k), stat(s, cone, m, f, k).b);
      }
      fprintf(out, "\n");
    };
    for (const auto &f : kCommon)
    {
      row("all", f);
    }
    for (const auto &m : kMeth)
    {
      for (const auto &f : flows_of(m))
      {
        row(m, f);
      }
    }
    if (cone == "jc")
    {
      fprintf(out, "==== %s: bias induced by the modulation, <err>_f - <err>_oracle4 (GeV)\n", setLab[si]);
      auto brow = [&](const std::string &m, const std::string &f)
      {
        fprintf(out, "%-4s %-8s:", m.c_str(), f.c_str());
        for (int k = 0; k < 8; ++k)
        {
          fprintf(out, "  %+5.2f", stat(s, cone, m, f, k).mean - stat(s, cone, m, "oracle4", k).mean);
        }
        fprintf(out, "\n");
      };
      for (const auto &f : std::vector<std::string>{"none", "all", "all4"})
      {
        brow("all", f);
      }
      for (const auto &m : kMeth)
      {
        for (const auto &f : flows_of(m))
        {
          brow(m, f);
        }
      }
    }
  }
  // ---- best realistic option per method (including the method-independent all / all4)
  fprintf(out, "==== best modulation option of each method (its own options; true pedestal), by gain; classes 0-10 ... 70-80 %% (70-80 %%: oracle undefined)\n");
  std::map<std::string, std::vector<std::pair<std::string, double>>> best;  // key "<si>_<m>"
  for (size_t si = 0; si < sets.size(); ++si)
  {
    const auto &[s, cone] = sets[si];
    fprintf(out, "-- %s\n", setLab[si]);
    for (const auto &m : kMeth)
    {
      fprintf(out, "%-4s:", m.c_str());
      std::vector<std::pair<std::string, double>> bv;
      for (int k = 0; k < 8; ++k)
      {
        std::string bf;
        double bg = -1e9;
        const std::vector<std::string> cand = flows_of(m);  // the method's own options; all / all4 are listed separately
        for (const auto &f : cand)
        {
          const double g = gain(s, cone, m, f, k);
          if (std::isfinite(g) && g > bg)
          {
            bg = g;
            bf = f;
          }
        }
        bv.emplace_back(bf, bg);
        if (bf.empty())
        {
          fprintf(out, "  %d0%%: n/a", k);
          continue;
        }
        fprintf(out, "  %d0%%: %s %+.2f [nominal %+.2f, no exclusion n=1-4 %+.2f]", k, bf.c_str(), bg, gain(s, cone, m, "nominal", k), gain(s, cone, m, "all4", k));
      }
      fprintf(out, "\n");
      best[Form("%zu_%s", si, m.c_str())] = bv;
    }
  }

  // ---- pages: gain vs centrality per method
  for (size_t si = 0; si < sets.size(); ++si)
  {
    const auto &[s, cone] = sets[si];
    for (const auto &m : kMeth)
    {
      frame(Form("fr_%zu_%s", si, m.c_str()), "centrality (%)", "fraction of the achievable modulation gain", 0, 70, -1.0, 2.0);
      TLine z(0, 0, 70, 0), o(0, 1, 70, 1);
      z.SetLineStyle(2);
      o.SetLineStyle(2);
      z.DrawClone();
      o.DrawClone();
      auto *lg = new TLegend(0.52, 0.58, 0.94, 0.93);
      lg->SetFillStyle(0);
      lg->SetBorderSize(0);
      std::vector<std::string> show = {"nominal", "own4", "cone24", "emc_cone24", "all4", "emc_all4"};
      if (m == "cf")
      {
        show.push_back("cfmodel");
      }
      for (const auto &f : show)
      {
        auto *g = new TGraph();
        for (int k = 0; k < 7; ++k)
        {
          const double v = gain(s, cone, m, f, k);
          if (std::isfinite(v))
          {
            g->SetPoint(g->GetN(), (10 * k) + 5, std::max(-0.99, v));
          }
        }
        g->SetLineColor(kCol.at(f));
        g->SetMarkerColor(kCol.at(f));
        g->SetMarkerStyle(kMk.at(f));
        g->SetMarkerSize(1.4);
        g->SetLineWidth(2);
        g->Draw("lp same");
        lg->AddEntry(g, kLab.at(f).c_str(), "lp");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[s], Form("%s modulation, true pedestal", kMethLab.at(m).c_str()), cone == "rc" ? "random cones R = 0.4" : "cones on truth jets, R = 0.4");
      c->Print(outpdf);
    }
    // best of each method on one page
    frame(Form("frb_%zu", si), "centrality (%)", "fraction of the achievable modulation gain", 0, 70, -1.0, 2.0);
    TLine z(0, 0, 70, 0), o(0, 1, 70, 1);
    z.SetLineStyle(2);
    o.SetLineStyle(2);
    z.DrawClone();
    o.DrawClone();
    auto *lg = new TLegend(0.52, 0.66, 0.94, 0.93);
    lg->SetFillStyle(0);
    lg->SetBorderSize(0);
    for (size_t im = 0; im < kMeth.size(); ++im)
    {
      const auto &m = kMeth[im];
      // the method's best option over 0-50 % (one fixed configuration per method)
      std::string bf;
      double bsum = -1e9;
      std::vector<std::string> cand = flows_of(m);
      for (const auto &f : cand)
      {
        double sum = 0;
        int n = 0;
        for (int k = 0; k < 5; ++k)
        {
          const double v = gain(s, cone, m, f, k);
          if (std::isfinite(v))
          {
            sum += v;
            ++n;
          }
        }
        if (n > 0 && sum / n > bsum)
        {
          bsum = sum / n;
          bf = f;
        }
      }
      for (const std::string f : {bf, std::string("nominal")})
      {
        auto *g = new TGraph();
        for (int k = 0; k < 7; ++k)
        {
          const double v = gain(s, cone, m, f, k);
          if (std::isfinite(v))
          {
            g->SetPoint(g->GetN(), (10 * k) + 5 + (im - 1.0) * 0.8, std::max(-0.99, v));
          }
        }
        g->SetLineColor(kMethCol[im]);
        g->SetMarkerColor(kMethCol[im]);
        g->SetMarkerStyle(f == "nominal" ? kMethMk[im] + 4 : kMethMk[im]);
        g->SetLineStyle(f == "nominal" ? 2 : 1);
        g->SetMarkerSize(1.5);
        g->SetLineWidth(2);
        g->Draw("lp same");
        lg->AddEntry(g, Form("%s: %s", kMethLab.at(m).c_str(), f == "nominal" ? "nominal" : kLab.at(f).c_str()), "lp");
      }
      fprintf(out, "%s %s: best fixed option over 0-50%% = %s (mean gain %.2f)\n", setLab[si], m.c_str(), bf.c_str(), bsum);
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[s], "best fixed option per method (0-50%), true pedestal", cone == "rc" ? "random cones R = 0.4" : "cones on truth jets, R = 0.4");
    c->Print(outpdf);
  }
  // ---- page: modulation-induced bias on the jet cones
  {
    frame("frbias", "centrality (%)", "#LTerr#GT_{f} - #LTerr#GT_{oracle} on truth-jet cones (GeV)", 0, 80, -4, 2);
    TLine z(0, 0, 80, 0);
    z.SetLineStyle(2);
    z.DrawClone();
    auto *lg = new TLegend(0.52, 0.66, 0.94, 0.93);
    lg->SetFillStyle(0);
    lg->SetBorderSize(0);
    const std::vector<std::pair<std::string, std::string>> sel = {{"iter", "nominal"}, {"iter", "own4"}, {"iter", "cone24"}, {"rho", "own4"}, {"cf", "cfmodel"}, {"cf", "cone24"}, {"iter", "all4"}};
    for (const auto &[m, f] : sel)
    {
      auto *g = new TGraph();
      for (int k = 0; k < 8; ++k)
      {
        const double v = stat(1, "jc", m, f, k).mean - stat(1, "jc", m, "oracle4", k).mean;
        if (std::isfinite(v))
        {
          g->SetPoint(g->GetN(), (10 * k) + 5, v);
        }
      }
      const int im = m == "iter" ? 0 : (m == "rho" ? 1 : 2);
      g->SetLineColor(f == "all4" ? kOrange + 7 : kMethCol[im]);
      g->SetMarkerColor(f == "all4" ? kOrange + 7 : kMethCol[im]);
      g->SetMarkerStyle(kMk.at(f));
      g->SetMarkerSize(1.4);
      g->SetLineWidth(2);
      g->Draw("lp same");
      lg->AddEntry(g, Form("%s: %s", f == "all4" ? "any" : kMethLab.at(m).c_str(), kLab.at(f).c_str()), "lp");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], "bias from the modulation estimate", "cones on truth jets, R = 0.4, true pedestal");
    c->Print(outpdf);
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("uemod_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
