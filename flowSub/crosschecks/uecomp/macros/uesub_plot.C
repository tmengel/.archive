// Summary of the flow-modulated UE subtraction scan (uesub_ana.C), sPHENIX style.
//
//   root -l -b -q 'uesub_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// Per method (iter, rho, cf), pedestal (own, true), flow configuration, cone set (rc = random cones; jc = truth-jet
// cones, jets only) and 10 % centrality class:
//   RMSE  = sqrt(<err^2>)  (bias included; the ranking metric)
//   mean  = <err>
//   b     = residual flow modulation: <err>(dphi) fitted with a + b cos 2 dphi, dphi = |phi_cone - Psi2^RP|
// Hybrid (random cones): per bin of the own flow-excluded area, the better of the calo-plane and the sEPD-plane
// vector (q2 only: own vs sepd; harmonics 1-4: own4 vs sepd) -> RMSE of the per-area optimum, and the area above which
// the sEPD plane wins.
// Ranking: the best realistic configuration (own pedestal; oracle flows excluded) per method, sample, cone set, class.
// Pages: RMSE vs centrality per method and cone set (key flows, oracle dashed); b vs centrality; hybrid crossover.
// Full tables in <out>.txt.
#include <TCanvas.h>
#include <TF1.h>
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

namespace usplot
{
  const std::vector<std::string> kMeth = {"iter", "rho", "cf"};
  const std::map<std::string, std::string> kMethLab = {{"iter", "Iterative"}, {"rho", "Per-layer #rho"}, {"cf", "CaloFlow"}};
  const std::vector<std::string> kFlow = {"none", "nominal", "own", "own4", "cone4", "cone2", "cone24", "all", "all4", "sepd", "sepd2", "oracle", "oracle4", "cfmodel"};
  const std::map<std::string, std::string> kFlowLab = {{"none", "no modulation"},
                                                       {"nominal", "nominal (as the method applies it)"},
                                                       {"own", "calo plane, own mask, v_{2}"},
                                                       {"own4", "calo plane, own mask, n = 1-4"},
                                                       {"cone4", "calo plane, 0.4 cones, v_{2}"},
                                                       {"cone2", "calo plane, 0.2 cones, v_{2}"},
                                                       {"cone24", "calo plane, 0.2 cones, n = 1-4"},
                                                       {"all", "calo plane, no exclusion, v_{2}"},
                                                       {"all4", "calo plane, no exclusion, n = 1-4"},
                                                       {"sepd", "sEPD plane, own-mask projection"},
                                                       {"sepd2", "sEPD plane, 0.2-cone projection"},
                                                       {"oracle", "oracle flow v_{2} (own pedestal)"},
                                                       {"oracle4", "oracle flow n = 1-4 (own pedestal)"},
                                                       {"cfmodel", "CaloFlow UE model n = 1-4"}};
  const std::map<std::string, int> kFlowCol = {{"none", kGray + 2},     {"nominal", kViolet + 1}, {"own", kAzure + 2},  {"own4", kAzure + 2},
                                               {"cone4", kCyan + 2},     {"cone2", kTeal + 2},     {"cone24", kTeal + 2}, {"all", kOrange + 7},
                                               {"all4", kOrange + 7},    {"sepd", kRed + 1},       {"sepd2", kPink + 6},  {"oracle", kBlack},
                                               {"oracle4", kBlack},      {"cfmodel", kGreen + 2}};
  const std::map<std::string, int> kFlowMk = {{"none", 24}, {"nominal", 22}, {"own", 25}, {"own4", 21}, {"cone4", 26}, {"cone2", 32}, {"cone24", 23},
                                              {"all", 27},  {"all4", 33},    {"sepd", 20}, {"sepd2", 24}, {"oracle", 1},  {"oracle4", 1}, {"cfmodel", 34}};
  const std::vector<std::string> kShow = {"none", "nominal", "own", "own4", "cone24", "all4", "sepd", "cfmodel", "oracle4"};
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
    double rmse{NAN}, mean{NAN}, b{NAN}, n{0};
  };
}  // namespace usplot

void uesub_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace usplot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());

  // stats per (sample, cone, method, ped, flow, class)
  auto stat = [&](int s, const std::string &cone, const std::string &key, int k) -> Stat
  {
    Stat st;
    auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_%s_%s", cone.c_str(), key.c_str())));
    auto *p = dynamic_cast<TProfile2D *>(F[s]->Get(Form("p2_%sphi_%s", cone.c_str(), key.c_str())));
    if (!h || !p)
    {
      return st;
    }
    TH1D *x = h->ProjectionX(Form("x_%d_%s_%s_%d", s, cone.c_str(), key.c_str(), k), (2 * k) + 1, (2 * k) + 2);
    st.n = x->GetEffectiveEntries();
    if (st.n > 5)
    {
      st.mean = x->GetMean();
      st.rmse = std::sqrt((x->GetRMS() * x->GetRMS()) + (st.mean * st.mean));
    }
    delete x;
    // b from <err>(dphi): weighted least squares of a + b cos 2 dphi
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

  // ---- full tables
  const std::vector<std::pair<int, std::string>> sets = {{0, "rc"}, {1, "rc"}, {1, "jc"}};
  const char *setLab[3] = {"MB, random cones", "jets, random cones (> 0.8 from the leading jets)", "jets, cones on truth jets (pT > 10, |eta| < 0.7)"};
  for (size_t si = 0; si < sets.size(); ++si)
  {
    const auto &[s, cone] = sets[si];
    fprintf(out, "==== %s: RMSE / mean / b (GeV), R = 0.4, classes 0-10 / 10-20 / 20-30 / 30-40 / 40-50 / 50-60 / 60-70 / 70-80 %%\n", setLab[si]);
    for (const auto &m : kMeth)
    {
      for (const char *p : {"own", "true"})
      {
        for (const auto &f : kFlow)
        {
          fprintf(out, "%-4s %-4s %-8s:", m.c_str(), p, f.c_str());
          for (int k = 0; k < 8; ++k)
          {
            const Stat st = stat(s, cone, m + "_" + p + "_" + f, k);
            fprintf(out, "  %5.2f/%+5.2f/%+5.2f", st.rmse, st.mean, st.b);
          }
          fprintf(out, "\n");
        }
      }
    }
  }

  // ---- hybrid calo/sEPD by area (random cones)
  fprintf(out, "==== hybrid (random cones): per bin of the own flow-excluded area take the lower MSE of calo plane / sEPD plane\n");
  fprintf(out, "     RMSE calo-only, sEPD-only, hybrid; area above which the sEPD plane wins (first such bin), per 10%% class\n");
  std::map<std::string, std::vector<double>> hybridRmse;  // key "<s>_<m>_<variant>"
  for (int s = 0; s < 2; ++s)
  {
    for (const auto &m : kMeth)
    {
      for (const auto &[calo, sepd] : std::vector<std::pair<std::string, std::string>>{{"own", "sepd"}, {"own4", "sepd"}})
      {
        auto *pc = dynamic_cast<TProfile2D *>(F[s]->Get(Form("p2_rcarea_%s_own_%s", m.c_str(), calo.c_str())));
        auto *pe = dynamic_cast<TProfile2D *>(F[s]->Get(Form("p2_rcarea_%s_own_%s", m.c_str(), sepd.c_str())));
        if (!pc || !pe)
        {
          continue;
        }
        fprintf(out, "%-5s %-4s %-5s|%-5s:", s ? "jets" : "MB", m.c_str(), calo.c_str(), sepd.c_str());
        std::vector<double> hr;
        for (int k = 0; k < 8; ++k)
        {
          double nC = 0, sC = 0, sE = 0, sH = 0;
          double cross = NAN;
          for (int a = 1; a <= pc->GetNbinsX(); ++a)
          {
            double n = 0, mc = 0, me = 0;
            for (int y = (2 * k) + 1; y <= (2 * k) + 2; ++y)
            {
              const int b = pc->GetBin(a, y);
              const double nn = pc->GetBinEntries(b);
              n += nn;
              mc += nn * pc->GetBinContent(b);
              me += nn * pe->GetBinContent(b);
            }
            if (n <= 0)
            {
              continue;
            }
            nC += n;
            sC += mc;
            sE += me;
            sH += std::min(mc, me);
            if (std::isnan(cross) && me < mc && n > 20)
            {
              cross = pc->GetXaxis()->GetBinLowEdge(a);
            }
          }
          if (nC > 0)
          {
            fprintf(out, "  %5.2f %5.2f %5.2f @%4.2f", std::sqrt(sC / nC), std::sqrt(sE / nC), std::sqrt(sH / nC), cross);
            hr.push_back(std::sqrt(sH / nC));
          }
          else
          {
            hr.push_back(NAN);
          }
        }
        fprintf(out, "\n");
        hybridRmse[Form("%d_%s_%s", s, m.c_str(), calo.c_str())] = hr;
      }
    }
  }

  // ---- ranking: best realistic configuration (own pedestal, no oracle flows), by RMSE and by width (bias removed)
  for (int byWidth = 0; byWidth < 2; ++byWidth)
  {
  fprintf(out, "==== best realistic configuration (own pedestal, oracle flows excluded) by %s; per class: flow value [runner-up]\n",
          byWidth ? "WIDTH sigma = sqrt(RMSE^2 - mean^2) (a constant offset is calibratable)" : "RMSE (bias included)");
  for (size_t si = 0; si < sets.size(); ++si)
  {
    const auto &[s, cone] = sets[si];
    fprintf(out, "-- %s\n", setLab[si]);
    for (const auto &m : kMeth)
    {
      fprintf(out, "%-4s:", m.c_str());
      for (int k = 0; k < 8; ++k)
      {
        std::string best, second;
        double rb = 1e9, r2 = 1e9;
        for (const auto &f : kFlow)
        {
          if (f == "oracle" || f == "oracle4")
          {
            continue;
          }
          const Stat stf = stat(s, cone, m + "_own_" + f, k);
          const double r = byWidth ? std::sqrt(std::max(0.0, (stf.rmse * stf.rmse) - (stf.mean * stf.mean))) : stf.rmse;
          if (!std::isfinite(r))
          {
            continue;
          }
          if (r < rb)
          {
            second = best;
            r2 = rb;
            best = f;
            rb = r;
          }
          else if (r < r2)
          {
            second = f;
            r2 = r;
          }
        }
        auto val = [&](const std::string &f)
        {
          const Stat st = stat(s, cone, m + "_own_" + f, k);
          return byWidth ? std::sqrt(std::max(0.0, (st.rmse * st.rmse) - (st.mean * st.mean))) : st.rmse;
        };
        fprintf(out, "  %d0%%: %s %.2f [%s %.2f] (nominal %.2f, none %.2f, oracle4 %.2f)", k, best.c_str(), rb, second.c_str(), r2, val("nominal"), val("none"), val("oracle4"));
      }
      fprintf(out, "\n");
    }
  }
  }
  // ---- jet-cone bias (mean) per flow, own pedestal
  fprintf(out, "==== jets, cones on truth jets: mean error (GeV) per flow, own pedestal, classes 0-10 ... 70-80\n");
  for (const auto &m : kMeth)
  {
    for (const auto &f : kFlow)
    {
      fprintf(out, "%-4s %-8s:", m.c_str(), f.c_str());
      for (int k = 0; k < 8; ++k)
      {
        fprintf(out, " %+5.2f", stat(1, "jc", m + "_own_" + f, k).mean);
      }
      fprintf(out, "\n");
    }
  }

  // ---- pages: RMSE vs centrality
  for (size_t si = 0; si < sets.size(); ++si)
  {
    const auto &[s, cone] = sets[si];
    for (const auto &m : kMeth)
    {
      double hi = 0;
      std::map<std::string, std::vector<double>> v;
      for (const auto &f : kShow)
      {
        for (int k = 0; k < 8; ++k)
        {
          const double r = stat(s, cone, m + "_own_" + f, k).rmse;
          v[f].push_back(r);
          if (std::isfinite(r))
          {
            hi = std::max(hi, r);
          }
        }
      }
      frame(Form("fr_%zu_%s", si, m.c_str()), "centrality (%)", "RMS of #Sigma_{cone}(E^{HIJING} - UE) / cosh #eta (GeV)", 0, 80, 0, hi * 1.9);
      auto *lg = new TLegend(0.52, 0.53, 0.94, 0.93);
      lg->SetFillStyle(0);
      lg->SetBorderSize(0);
      for (const auto &f : kShow)
      {
        auto *g = new TGraph();
        for (int k = 0; k < 8; ++k)
        {
          if (std::isfinite(v[f][k]))
          {
            g->SetPoint(g->GetN(), (10 * k) + 5, v[f][k]);
          }
        }
        g->SetLineColor(kFlowCol.at(f));
        g->SetMarkerColor(kFlowCol.at(f));
        g->SetMarkerStyle(kFlowMk.at(f) > 1 ? kFlowMk.at(f) : 1);
        g->SetMarkerSize(1.4);
        g->SetLineWidth(2);
        g->SetLineStyle(f.rfind("oracle", 0) == 0 ? 2 : 1);
        g->Draw(kFlowMk.at(f) > 1 ? "lp same" : "l same");
        lg->AddEntry(g, kFlowLab.at(f).c_str(), kFlowMk.at(f) > 1 ? "lp" : "l");
      }
      // common floor: true pedestal and oracle flow (identical for every method)
      {
        auto *g = new TGraph();
        for (int k = 0; k < 8; ++k)
        {
          const double r = stat(s, cone, m + "_true_oracle4", k).rmse;
          if (std::isfinite(r))
          {
            g->SetPoint(g->GetN(), (10 * k) + 5, r);
          }
        }
        g->SetLineColor(kGray + 1);
        g->SetLineStyle(3);
        g->SetLineWidth(3);
        g->Draw("l same");
        lg->AddEntry(g, "full oracle: true pedestal + flow n = 1-4", "l");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[s], Form("%s pedestal", kMethLab.at(m).c_str()), cone == "rc" ? "random cones R = 0.4" : "cones on truth jets, R = 0.4");
      c->Print(outpdf);
    }
  }
  // ---- pages: residual modulation b vs centrality (own pedestal)
  for (size_t si = 0; si < sets.size(); ++si)
  {
    const auto &[s, cone] = sets[si];
    for (const auto &m : kMeth)
    {
      frame(Form("frb_%zu_%s", si, m.c_str()), "centrality (%)", "residual modulation b (GeV): #LTerr#GT = a + b cos 2#Delta#phi", 0, 80, -3, 3);
      TLine z(0, 0, 80, 0);
      z.SetLineStyle(2);
      z.DrawClone();
      auto *lg = new TLegend(0.52, 0.62, 0.94, 0.93);
      lg->SetFillStyle(0);
      lg->SetBorderSize(0);
      for (const auto &f : std::vector<std::string>{"none", "nominal", "own", "own4", "sepd", "cfmodel", "oracle4"})
      {
        auto *g = new TGraph();
        for (int k = 0; k < 8; ++k)
        {
          const double b = stat(s, cone, m + "_own_" + f, k).b;
          if (std::isfinite(b))
          {
            g->SetPoint(g->GetN(), (10 * k) + 5, b);
          }
        }
        g->SetLineColor(kFlowCol.at(f));
        g->SetMarkerColor(kFlowCol.at(f));
        g->SetMarkerStyle(kFlowMk.at(f) > 1 ? kFlowMk.at(f) : 1);
        g->SetMarkerSize(1.4);
        g->SetLineWidth(2);
        g->SetLineStyle(f.rfind("oracle", 0) == 0 ? 2 : 1);
        g->Draw(kFlowMk.at(f) > 1 ? "lp same" : "l same");
        lg->AddEntry(g, kFlowLab.at(f).c_str(), kFlowMk.at(f) > 1 ? "lp" : "l");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[s], Form("%s pedestal", kMethLab.at(m).c_str()), cone == "rc" ? "random cones R = 0.4" : "cones on truth jets, R = 0.4");
      c->Print(outpdf);
    }
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("uesub_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
