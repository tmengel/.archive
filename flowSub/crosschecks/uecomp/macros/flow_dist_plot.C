// Full event-by-event v2 distributions vs centrality (flow_ana.C output), sPHENIX style, MB HIJING and the stitched Jet
// sample.
//
//   root -l -b -q 'flow_dist_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// One plot per page:
//   A  v2 vs centrality per estimator: each 5 % centrality column normalized to unit area (colour, log scale), with the
//      mean (points), the median (solid) and the 16-84 % (dashed) and 5-95 % (dotted) quantiles
//   B  per 10 % centrality class: the distributions of the truth (E_T- and count-weighted, all layers) and of the
//      estimators overlaid, unit area, log scale
//   C  event-by-event v2_reco vs v2_truth^ET (all layers) for iterative, CaloFlow and the nominal iterative v2, three
//      centrality classes, with the correlation coefficient
// Quantiles in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace fdplot
{
  const char *kSampleLab[2] = {"HIJING, 0-20 fm", "PYTHIA8 dijets embedded in HIJING"};
  struct Est
  {
    const char *hist, *label;
    int col, style;
    bool jets;  // also drawn for the jet sample
  };
  const std::vector<Est> kEst = {{"truthET", "HIJING truth, E_{T}-weighted", kBlack, 1, true},
                                 {"truthN", "HIJING truth, count-weighted", kGray + 1, 2, true},
                                 {"iterrp", "Iterative calo strips, wrt #Psi_{2}^{RP}", kAzure + 2, 1, true},
                                 {"cf", "CaloFlow all layers, wrt #Psi_{2}^{RP}", kGreen + 2, 1, true},
                                 {"cfnorej", "CaloFlow no jet rejection, wrt #Psi_{2}^{RP}", kOrange + 7, 1, false},
                                 {"iter2", "Iterative nominal (as applied, #Psi_{2}^{sEPD})", kViolet + 1, 1, true},
                                 {"iter1", "Iterative 1st iteration (#Psi_{2}^{sEPD})", kRed + 1, 1, false},
                                 {"cfL0", "CaloFlow EMCal, wrt #Psi_{2}^{RP}", kRed + 2, 7, false},
                                 {"cfL1", "CaloFlow inner HCal, wrt #Psi_{2}^{RP}", kAzure + 3, 7, false},
                                 {"cfL2", "CaloFlow outer HCal, wrt #Psi_{2}^{RP}", kGreen + 3, 7, false}};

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
  void header(double x, double y, const std::string &l2, const std::string &l3 = "", const std::string &l4 = "", int col = kBlack)
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextColor(col);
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
  double quantile(TH1D *h, double q)
  {
    double x = 0;
    const double p = q;
    h->ComputeIntegral();
    h->GetQuantiles(1, &x, &p);
    return x;
  }
}  // namespace fdplot

void flow_dist_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace fdplot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto get = [&](int s, const char *q) { return dynamic_cast<TH2D *>(F[s]->Get(Form("h2_v2_%s", q))); };

  // ---- map drawing: x = centrality (5 % bins), y = value, each column normalized; mean, median, 16-84 / 5-95 % bands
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
    auto mk = [&](const std::vector<double> &y, int style, int col)
    {
      auto *g = new TGraph(static_cast<int>(xs.size()), xs.data(), y.data());
      g->SetLineStyle(style);
      g->SetLineColor(col);
      g->SetLineWidth(3);
      g->Draw("l same");
      return g;
    };
    auto *g50 = mk(q50, 1, kRed + 1);
    auto *g16 = mk(q16, 2, kRed + 1);
    mk(q84, 2, kRed + 1);
    auto *g05 = mk(q05, 3, kRed + 1);
    mk(q95, 3, kRed + 1);
    auto *gm = new TGraph(static_cast<int>(xs.size()), xs.data(), mean.data());
    gm->SetMarkerStyle(20);
    gm->SetMarkerColor(kBlack);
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
    fprintf(out, "%-5s %-10s\n", s ? "jets" : "MB", tag.c_str());
    for (int k = 0; k < 8; ++k)
    {
      TH1D *p = h->ProjectionX(Form("Q_%d_%s_%d", s, tag.c_str(), k), (2 * k) + 1, (2 * k) + 2);
      if (p->Integral() > 0)
      {
        fprintf(out, "   %2d-%2d%%: %+.3f %+.3f %+.3f %+.3f %+.3f   mean %+.4f\n", 10 * k, 10 * (k + 1), quantile(p, 0.05), quantile(p, 0.16), quantile(p, 0.5), quantile(p, 0.84),
                quantile(p, 0.95), p->GetMean());
      }
      delete p;
    }
  };

  // ---- A: v2 distributions
  fprintf(out, "==== v2 distributions: quantiles per 10%% centrality class, 5 / 16 / 50 / 84 / 95 %% and mean\n");
  for (int s = 0; s < 2; ++s)
  {
    for (const auto &e : kEst)
    {
      if (s == 1 && !e.jets)
      {
        continue;
      }
      TH2D *h = get(s, e.hist);
      if (h && h->GetEntries() > 0)
      {
        draw_map(h, s, e.hist, e.label, "v_{2} (event by event)", -0.6, 1.0, 2, "");
      }
    }
  }

  // ---- A2: residuals v2_reco - v2_truth^ET, event by event
  fprintf(out, "==== residuals v2_reco - v2_truth^ET: quantiles per 10%% centrality class, 5 / 16 / 50 / 84 / 95 %% and mean\n");
  struct Res
  {
    const char *name, *label, *truth;
    bool jets;
  };
  const std::vector<Res> res = {{"iter", "Iterative calo strips, wrt #Psi_{2}^{RP}", "truth: all layers", true},
                                {"cf", "CaloFlow all layers, wrt #Psi_{2}^{RP}", "truth: all layers", true},
                                {"cfnorej", "CaloFlow no jet rejection, wrt #Psi_{2}^{RP}", "truth: all layers", true},
                                {"iternom", "Iterative nominal (as applied, #Psi_{2}^{sEPD})", "truth: all layers (wrt #Psi_{2}^{RP})", true},
                                {"cfL0", "CaloFlow EMCal, wrt #Psi_{2}^{RP}", "truth: EMCal face", false},
                                {"cfL1", "CaloFlow inner HCal, wrt #Psi_{2}^{RP}", "truth: inner HCal face", false},
                                {"cfL2", "CaloFlow outer HCal, wrt #Psi_{2}^{RP}", "truth: outer HCal face", false}};
  for (int s = 0; s < 2; ++s)
  {
    for (const auto &r : res)
    {
      if (s == 1 && !r.jets)
      {
        continue;
      }
      auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_res_%s", r.name)));
      if (h && h->GetEntries() > 0)
      {
        draw_map(h, s, std::string("res_") + r.name, r.label, "v_{2}^{reco} - v_{2}^{truth, E_{T}} (event by event)", -0.6, 0.6, 4, r.truth);
      }
    }
  }

  // ---- B: per centrality class, overlays
  const std::vector<const char *> overlay = {"truthET", "truthN", "iterrp", "cf", "iter2"};
  for (int s = 0; s < 2; ++s)
  {
    for (int k = 0; k < 8; ++k)
    {
      c->SetLogy(1);
      auto *fr = new TH1D(Form("frB%d%d", s, k), ";v_{2} (event by event);probability density", 100, -0.6, 1.0);
      fr->SetMinimum(1e-3);
      fr->SetMaximum(2e3);
      fr->Draw("axis");
      auto *lg = leg(0.52, 0.66, 0.93, 0.93);
      for (const char *q : overlay)
      {
        TH2D *h = get(s, q);
        if (!h)
        {
          continue;
        }
        TH1D *p = h->ProjectionX(Form("B_%d_%d_%s", s, k, q), (2 * k) + 1, (2 * k) + 2);
        const double n = p->Integral(0, p->GetNbinsX() + 1);
        if (n <= 0)
        {
          continue;
        }
        p->Rebin(2);
        p->Scale(1. / (n * p->GetBinWidth(1)));
        for (const auto &e : kEst)
        {
          if (std::string(e.hist) == q)
          {
            p->SetLineColor(e.col);
            p->SetLineStyle(e.style);
            lg->AddEntry(p, e.label, "l");
          }
        }
        p->SetLineWidth(3);
        p->Draw("hist same");
      }
      lg->Draw();
      header(0.19, 0.88, kSampleLab[s], Form("%d-%d%%", 10 * k, 10 * (k + 1)), "unit area, failures left out; truth at the calo faces");
      c->Print(outpdf);
      c->SetLogy(0);
    }
  }

  // ---- C: event-by-event correlation, MB
  fprintf(out, "==== MB: correlation of v2_reco with v2_truth^ET (all layers), event by event\n");
  const char *cn[3] = {"iter", "cf", "iternom"};
  const char *cl[3] = {"Iterative calo strips, wrt #Psi_{2}^{RP}", "CaloFlow all layers, wrt #Psi_{2}^{RP}", "Iterative nominal (as applied, #Psi_{2}^{sEPD})"};
  for (int k = 0; k < 3; ++k)
  {
    auto *h3 = dynamic_cast<TH3D *>(fm.Get(Form("h3_corr_%s", cn[k])));
    if (!h3)
    {
      continue;
    }
    for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {30, 40}, {60, 70}})
    {
      h3->GetZaxis()->SetRange(h3->GetZaxis()->FindBin(c0 + 0.1), h3->GetZaxis()->FindBin(c1 - 0.1));
      auto *h2 = dynamic_cast<TH2D *>(h3->Project3D("yx"));
      h2->SetName(Form("C_%d_%d", k, c0));
      h2->Scale(1. / h2->Integral());
      c->SetRightMargin(0.13);
      c->SetLogz(1);
      h2->GetXaxis()->SetTitle("v_{2}^{reco} (event by event)");
      h2->GetYaxis()->SetTitle("v_{2}^{truth, E_{T}} (calorimeter faces)");
      h2->GetZaxis()->SetTitle("fraction of events");
      h2->GetZaxis()->SetTitleOffset(1.2);
      h2->SetMinimum(1e-6);
      h2->Draw("colz");
      TLine d(-0.3, -0.3, 0.5, 0.5);
      d.SetLineStyle(2);
      d.SetLineColor(kRed + 1);
      d.SetLineWidth(2);
      d.DrawClone();
      const double r = h2->GetCorrelationFactor();
      header(0.19, 0.89, kSampleLab[0], cl[k], Form("%d-%d%%, correlation %.2f", c0, c1, r));
      c->Print(outpdf);
      c->SetLogz(0);
      c->SetRightMargin(0.05);
      fprintf(out, "%-8s %2d-%2d%%: r = %.3f, <reco> %.4f, <truth> %.4f, RMS reco %.4f, RMS truth %.4f\n", cn[k], c0, c1, r, h2->GetMean(1), h2->GetMean(2), h2->GetRMS(1), h2->GetRMS(2));
    }
    h3->GetZaxis()->SetRange(0, 0);
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("flow_dist_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
