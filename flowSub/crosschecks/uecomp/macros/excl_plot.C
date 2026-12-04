// Plots of the seed-exclusion study (excl_ana.C) in the sPHENIX style, MB HIJING and the stitched Jet sample.
//
//   root -l -b -q 'excl_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// Masks: iterative UE cones, iterative flow strips, per-layer rho UE (omitted kT jets), CaloFlow (UE and flow).
// One plot per page:
//   A  excluded fraction of the layer vs centrality, per layer (MB filled, jets open)
//   B  excluded fraction vs |phi - Psi2^RP|, 0-10 % and 30-50 %, MB and jets
//   C  truth-jet exclusion (>= 50 % of the jet's PYTHIA E_T inside the mask): efficiency vs pT (0-10 %), vs centrality
//      (pT 20-60 GeV) and vs |phi_jet - Psi2| (0-10 %, pT 20-60), for all / leading / subleading jets; mean containment vs pT
//   D  wasted exclusion (excluded towers outside every truth-jet footprint) vs centrality and vs leading truth pT;
//      fraction of seed regions with a truth jet within 0.4
//   E  purity (PYTHIA / total E_T excluded) vs centrality, leading truth pT and |phi - Psi2|; PYTHIA capture (excluded /
//      all PYTHIA E_T); HIJING selection bias (excluded HIJING E_T / ring-mean expectation) vs centrality
// Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace explot
{
  constexpr int kM = 4;
  const char *kMN[kM] = {"iterUE", "iterFlow", "rhoUE", "cf"};
  const char *kML[kM] = {"Iterative, UE (cones)", "Iterative, flow (#eta strips)", "Per-layer #rho, UE", "CaloFlow, UE + flow"};
  const int kMC[kM] = {kAzure + 2, kViolet + 1, kRed + 1, kGreen + 2};
  const int kMk[kM] = {20, 22, 21, 33};
  const int kMkOpen[kM] = {24, 26, 25, 27};
  const char *kLayer[4] = {"EMCal (retowered)", "Inner HCal", "Outer HCal", "All layers"};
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
    s->SetLegendTextSize(0.036);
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
    t.SetTextSize(0.036);
    t.DrawLatex(x, y - 0.050, "Au+Au #sqrt{s_{NN}} = 200 GeV");
    t.DrawLatex(x, y - 0.095, l2.c_str());
    if (!l3.empty())
    {
      t.DrawLatex(x, y - 0.140, l3.c_str());
    }
    if (!l4.empty())
    {
      t.DrawLatex(x, y - 0.185, l4.c_str());
    }
  }
  TLegend *leg(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  TGraphErrors *graph(TH1 *h, double dx, int col, int mk)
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
    g->SetLineColor(col);
    g->SetMarkerColor(col);
    g->SetMarkerStyle(mk);
    g->SetMarkerSize(mk == 33 || mk == 27 ? 1.8 : 1.4);
    g->SetLineWidth(2);
    return g;
  }
  // mean of the x axis of h2 (x = value, y = centrality) per centrality bin, rebinned by `reb`
  TH1D *mean_vs_cent(TH2D *h, const char *name, int reb = 2)
  {
    auto *o = new TH1D(name, "", h->GetNbinsY() / reb, h->GetYaxis()->GetXmin(), h->GetYaxis()->GetXmax());
    for (int b = 1; b <= o->GetNbinsX(); ++b)
    {
      TH1D *p = h->ProjectionX(Form("%s_p%d", name, b), ((b - 1) * reb) + 1, b * reb);
      if (p->GetEffectiveEntries() > 1)
      {
        o->SetBinContent(b, p->GetMean());
        o->SetBinError(b, p->GetMeanError());
      }
      delete p;
    }
    return o;
  }
  // efficiency num / den with binomial errors from the effective entries of den
  TH1D *eff(TH1D *num, TH1D *den, const char *name)
  {
    auto *e = dynamic_cast<TH1D *>(den->Clone(name));
    e->Reset();
    for (int b = 1; b <= e->GetNbinsX(); ++b)
    {
      const double d = den->GetBinContent(b);
      if (d <= 0)
      {
        continue;
      }
      const double neff = den->GetBinError(b) > 0 ? d * d / std::pow(den->GetBinError(b), 2) : 0;
      const double r = num->GetBinContent(b) / d;
      e->SetBinContent(b, r);
      e->SetBinError(b, neff > 0 ? std::sqrt(std::max(r * (1 - r), 1e-6) / neff) : 0);
    }
    return e;
  }
  TH1D *hratio(TH1D *num, TH1D *den, const char *name)
  {
    auto *r = dynamic_cast<TH1D *>(num->Clone(name));
    r->Reset();
    for (int b = 1; b <= r->GetNbinsX(); ++b)
    {
      if (den->GetBinContent(b) > 0)
      {
        r->SetBinContent(b, num->GetBinContent(b) / den->GetBinContent(b));
        r->SetBinError(b, 1e-9);
      }
    }
    return r;
  }
  struct Frame
  {
    TH1D *h;
  };
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
}  // namespace explot

void excl_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace explot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto get2 = [&](int s, const std::string &n) { return dynamic_cast<TH2D *>(F[s]->Get(n.c_str())); };
  auto get3 = [&](int s, const std::string &n) { return dynamic_cast<TH3D *>(F[s]->Get(n.c_str())); };

  // ---- A: area vs centrality, per layer
  fprintf(out, "==== excluded fraction of the layer (mean), centrality 0-10 / 10-20 / 30-40 / 50-60 / 70-80 %%\n");
  for (int l = 0; l < 4; ++l)
  {
    frame(Form("frA%d", l), "centrality (%)", "excluded fraction of the layer", 0, 100, 0, 1.15);
    auto *lg = leg(0.56, 0.60, 0.93, 0.93);
    for (int m = 0; m < kM; ++m)
    {
      for (int s = 0; s < 2; ++s)
      {
        auto *h = get2(s, Form("h2_area_%s_L%d", kMN[m], l));
        if (!h)
        {
          continue;
        }
        TH1D *a = mean_vs_cent(h, Form("a_%d_%d_%d", l, m, s));
        auto *g = graph(a, (s ? 0.8 : -0.8), kMC[m], s ? kMkOpen[m] : kMk[m]);
        g->Draw("p same");
        if (s == 1)
        {
          lg->AddEntry(g, kML[m], "p");
        }
        fprintf(out, "%-18s %-9s %-5s:", kLayer[l], kMN[m], s ? "jets" : "MB");
        for (int b : {1, 2, 4, 6, 8})
        {
          fprintf(out, "  %.3f", a->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
    }
    lg->Draw();
    header(0.20, 0.88, kLayer[l], "filled: HIJING MB, open: PYTHIA8 + HIJING", "area excluded by the seeds");
    c->Print(outpdf);
  }

  // ---- B: area vs |phi - Psi2|
  fprintf(out, "==== excluded fraction vs |phi - Psi2| (8 bins, 0 = in plane), all layers\n");
  for (int s = 0; s < 2; ++s)
  {
    for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
    {
      std::vector<TH1D *> hs;
      double hi = 0;
      for (int m = 0; m < kM; ++m)
      {
        auto *p = dynamic_cast<TProfile2D *>(F[s]->Get(Form("p2_areaphi_%s_L3", kMN[m])));
        if (!p)
        {
          hs.push_back(nullptr);
          continue;
        }
        const int b0 = p->GetXaxis()->FindBin(c0 + 0.1), b1 = p->GetXaxis()->FindBin(c1 - 0.1);
        TH1D *h = p->ProfileY(Form("B_%d_%d_%d", s, c0, m), b0, b1);
        hs.push_back(h);
        fprintf(out, "%-5s %2d-%2d%% %-9s:", s ? "jets" : "MB", c0, c1, kMN[m]);
        for (int b = 1; b <= h->GetNbinsX(); ++b)
        {
          fprintf(out, " %.3f", h->GetBinContent(b));
          hi = std::max(hi, h->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
      frame(Form("frB%d%d", s, c0), "|#phi - #Psi_{2}^{RP}|", "excluded fraction", 0, M_PI / 2, 0, hi * 1.6);
      auto *lg = leg(0.56, 0.66, 0.93, 0.93);
      for (int m = 0; m < kM; ++m)
      {
        if (!hs[m])
        {
          continue;
        }
        auto *g = graph(hs[m], 0.01 * (m - 1.5), kMC[m], kMk[m]);
        g->Draw("p same");
        lg->AddEntry(g, kML[m], "p");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[s], Form("%d-%d%%, all layers", c0, c1));
      c->Print(outpdf);
    }
  }

  // ---- C: truth-jet exclusion efficiency (jets)
  auto *jall = get3(1, "h3_jall");
  if (jall && jall->GetEntries() > 0)
  {
    const int ptb0 = jall->GetXaxis()->FindBin(20.1), ptb1 = jall->GetXaxis()->GetNbins();
    fprintf(out, "==== truth-jet exclusion efficiency (>= 50%% of its PYTHIA E_T inside the mask)\n");
    for (int j = -1; j < 2; ++j)  // -1 = all, 0 leading, 1 subleading
    {
      const std::string sel = j < 0 ? "all truth jets" : (j == 0 ? "leading truth jet" : "subleading truth jet");
      TH3D *den = j < 0 ? jall : get3(1, Form("h3_lall_%d", j));
      auto num = [&](int m) { return j < 0 ? get3(1, Form("h3_jexcl_%s", kMN[m])) : get3(1, Form("h3_lexcl_%s_%d", kMN[m], j)); };
      // vs pT, 0-10 %
      {
        frame(Form("frC1%d", j), "p_{T}^{truth} (GeV)", "fraction of truth jets excluded", 10, 60, 0, 1.75);
        auto *lg = leg(0.56, 0.66, 0.93, 0.93);
        TH1D *d = den->ProjectionX(Form("C1d%d", j), 1, 2, 1, den->GetNbinsZ());
        for (int m = 0; m < kM; ++m)
        {
          TH1D *n = num(m)->ProjectionX(Form("C1n%d%d", j, m), 1, 2, 1, den->GetNbinsZ());
          TH1D *e = eff(n, d, Form("C1e%d%d", j, m));
          auto *g = graph(e, 0.4 * (m - 1.5), kMC[m], kMk[m]);
          g->Draw("p same");
          lg->AddEntry(g, kML[m], "p");
          fprintf(out, "%-22s 0-10%% vs pT (10-15 ... 55-60): %-9s", sel.c_str(), kMN[m]);
          for (int b = 1; b <= e->GetNbinsX(); ++b)
          {
            fprintf(out, " %.3f", e->GetBinContent(b));
          }
          fprintf(out, "\n");
        }
        TLine one(10, 1, 60, 1);
        one.SetLineStyle(2);
        one.DrawClone();
        lg->Draw();
        header(0.20, 0.88, kSampleLab[1], Form("0-10%%, %s, |#eta| < 0.7", sel.c_str()), "excluded: #geq 50% of its PYTHIA E_{T} masked");
        c->Print(outpdf);
      }
      // vs centrality, pT 20-60
      {
        frame(Form("frC2%d", j), "centrality (%)", "fraction of truth jets excluded", 0, 100, 0, 1.75);
        auto *lg = leg(0.56, 0.66, 0.93, 0.93);
        TH1D *d = den->ProjectionY(Form("C2d%d", j), ptb0, ptb1, 1, den->GetNbinsZ());
        d->Rebin(2);
        for (int m = 0; m < kM; ++m)
        {
          TH1D *n = num(m)->ProjectionY(Form("C2n%d%d", j, m), ptb0, ptb1, 1, den->GetNbinsZ());
          n->Rebin(2);
          TH1D *e = eff(n, d, Form("C2e%d%d", j, m));
          auto *g = graph(e, 0.8 * (m - 1.5), kMC[m], kMk[m]);
          g->Draw("p same");
          lg->AddEntry(g, kML[m], "p");
          fprintf(out, "%-22s pT 20-60 vs centrality (10%% bins): %-9s", sel.c_str(), kMN[m]);
          for (int b = 1; b <= 8; ++b)
          {
            fprintf(out, " %.3f", e->GetBinContent(b));
          }
          fprintf(out, "\n");
        }
        TLine one(0, 1, 100, 1);
        one.SetLineStyle(2);
        one.DrawClone();
        lg->Draw();
        header(0.20, 0.88, kSampleLab[1], Form("%s, p_{T} = 20-60 GeV, |#eta| < 0.7", sel.c_str()), "excluded: #geq 50% of its PYTHIA E_{T} masked");
        c->Print(outpdf);
      }
      // vs |phi - Psi2|, 0-10 %, pT 20-60
      {
        frame(Form("frC3%d", j), "|#phi_{jet} - #Psi_{2}^{RP}|", "fraction of truth jets excluded", 0, M_PI / 2, 0, 1.75);
        auto *lg = leg(0.56, 0.66, 0.93, 0.93);
        TH1D *d = den->ProjectionZ(Form("C3d%d", j), ptb0, ptb1, 1, 2);
        for (int m = 0; m < kM; ++m)
        {
          TH1D *n = num(m)->ProjectionZ(Form("C3n%d%d", j, m), ptb0, ptb1, 1, 2);
          TH1D *e = eff(n, d, Form("C3e%d%d", j, m));
          auto *g = graph(e, 0.01 * (m - 1.5), kMC[m], kMk[m]);
          g->Draw("p same");
          lg->AddEntry(g, kML[m], "p");
          fprintf(out, "%-22s 0-10%% pT 20-60 vs |phi-Psi2| (in -> out): %-9s", sel.c_str(), kMN[m]);
          for (int b = 1; b <= e->GetNbinsX(); ++b)
          {
            fprintf(out, " %.3f", e->GetBinContent(b));
          }
          fprintf(out, "\n");
        }
        TLine one(0, 1, M_PI / 2, 1);
        one.SetLineStyle(2);
        one.DrawClone();
        lg->Draw();
        header(0.20, 0.88, kSampleLab[1], Form("0-10%%, %s, p_{T} = 20-60 GeV", sel.c_str()), "excluded: #geq 50% of its PYTHIA E_{T} masked");
        c->Print(outpdf);
      }
    }
    // mean containment vs pT, 0-10 % and 30-50 %
    for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
    {
      frame(Form("frCc%d", c0), "p_{T}^{truth} (GeV)", "#LTPYTHIA E_{T} of the jet inside the mask#GT / jet", 10, 60, 0, 1.75);
      auto *lg = leg(0.56, 0.66, 0.93, 0.93);
      fprintf(out, "==== mean containment vs pT, %d-%d%%\n", c0, c1);
      for (int m = 0; m < kM; ++m)
      {
        auto *p = dynamic_cast<TProfile3D *>(fj.Get(Form("p3_cont_%s", kMN[m])));
        auto *h = new TH1D(Form("Cc_%d_%d", c0, m), "", p->GetNbinsX(), p->GetXaxis()->GetXmin(), p->GetXaxis()->GetXmax());
        const int y0 = p->GetYaxis()->FindBin(c0 + 0.1), y1 = p->GetYaxis()->FindBin(c1 - 0.1);
        fprintf(out, "%-9s", kMN[m]);
        for (int x = 1; x <= p->GetNbinsX(); ++x)
        {
          double sw = 0, swx = 0;
          for (int y = y0; y <= y1; ++y)
          {
            for (int z = 1; z <= p->GetNbinsZ(); ++z)
            {
              const int b = p->GetBin(x, y, z);
              sw += p->GetBinEntries(b);
              swx += p->GetBinContent(b) * p->GetBinEntries(b);
            }
          }
          if (sw > 0)
          {
            h->SetBinContent(x, swx / sw);
            h->SetBinError(x, 1e-9);
          }
          fprintf(out, " %.3f", sw > 0 ? swx / sw : 0);
        }
        fprintf(out, "\n");
        auto *g = graph(h, 0.4 * (m - 1.5), kMC[m], kMk[m]);
        g->Draw("p same");
        lg->AddEntry(g, kML[m], "p");
      }
      TLine one(10, 1, 60, 1);
      one.SetLineStyle(2);
      one.DrawClone();
      lg->Draw();
      header(0.20, 0.88, kSampleLab[1], Form("%d-%d%%, truth jets |#eta| < 0.7", c0, c1), "containment of the jet's PYTHIA E_{T} (dR < 0.4)");
      c->Print(outpdf);
    }
  }

  // ---- D: wasted exclusion
  fprintf(out, "==== wasted fraction of the excluded area (towers outside every truth-jet footprint, pT > 10), all layers; centrality 0-10 / 10-20 / 30-40 / 50-60 / 70-80 %%\n");
  {
    frame("frD1", "centrality (%)", "wasted fraction of the excluded area", 0, 100, 0, 1.75);
    auto *lg = leg(0.56, 0.66, 0.93, 0.93);
    for (int m = 0; m < kM; ++m)
    {
      auto *h = get2(1, Form("h2_wasted_%s_L3", kMN[m]));
      TH1D *a = mean_vs_cent(h, Form("D1_%d", m));
      auto *g = graph(a, 0.8 * (m - 1.5), kMC[m], kMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, kML[m], "p");
      fprintf(out, "jets %-9s:", kMN[m]);
      for (int b : {1, 2, 4, 6, 8})
      {
        fprintf(out, "  %.3f", a->GetBinContent(b));
      }
      fprintf(out, "\n");
    }
    TLine one(0, 1, 100, 1);
    one.SetLineStyle(2);
    one.DrawClone();
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], "all layers; MB: every excluded tower is wasted", "wasted: outside dR < 0.4 of all truth jets p_{T} > 10 GeV");
    c->Print(outpdf);
  }
  {
    frame("frD2", "leading truth jet p_{T} (GeV)", "wasted fraction of the excluded area", 10, 60, 0, 1.75);
    auto *lg = leg(0.56, 0.66, 0.93, 0.93);
    fprintf(out, "==== wasted fraction vs leading truth pT (0-10%%; 10-15 ... 55-60)\n");
    for (int m = 0; m < kM; ++m)
    {
      auto *p = dynamic_cast<TProfile2D *>(fj.Get(Form("p2_wasted_%s", kMN[m])));
      TProfile *px = p->ProfileX(Form("D2_%d", m), 1, 2);
      auto *h = new TH1D(Form("D2h_%d", m), "", px->GetNbinsX(), px->GetXaxis()->GetXmin(), px->GetXaxis()->GetXmax());
      fprintf(out, "%-9s", kMN[m]);
      for (int b = 1; b <= px->GetNbinsX(); ++b)
      {
        if (px->GetBinEntries(b) > 0 && px->GetXaxis()->GetBinLowEdge(b) >= 10)
        {
          h->SetBinContent(b, px->GetBinContent(b));
          h->SetBinError(b, px->GetBinError(b));
          fprintf(out, " %.3f", px->GetBinContent(b));
        }
      }
      fprintf(out, "\n");
      auto *g = graph(h, 0.4 * (m - 1.5), kMC[m], kMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, kML[m], "p");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], "0-10%, all layers", "wasted: outside dR < 0.4 of all truth jets p_{T} > 10 GeV");
    c->Print(outpdf);
  }
  if (auto *r = get3(1, "h3_region"))
  {
    frame("frD3", "centrality (%)", "seed regions with a truth jet within 0.4", 0, 100, 0, 1.75);
    auto *lg = leg(0.56, 0.70, 0.93, 0.93);
    fprintf(out, "==== fraction of seed regions with a truth jet (pT > 10) within 0.4 of the axis; centrality 10%% bins\n");
    for (int m : {0, 2, 3})
    {
      TH1D *a = r->ProjectionY(Form("D3a%d", m), m + 1, m + 1, 1, 2);
      TH1D *n = r->ProjectionY(Form("D3n%d", m), m + 1, m + 1, 2, 2);
      a->Rebin(2);
      n->Rebin(2);
      TH1D *e = eff(n, a, Form("D3e%d", m));
      auto *g = graph(e, 0.8 * (m - 1.5), kMC[m], kMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, m == 0 ? "Iterative (2nd-iteration seeds)" : kML[m], "p");
      fprintf(out, "%-9s", kMN[m]);
      for (int b = 1; b <= 8; ++b)
      {
        fprintf(out, " %.3f", e->GetBinContent(b));
      }
      fprintf(out, "\n");
    }
    TLine one(0, 1, 100, 1);
    one.SetLineStyle(2);
    one.DrawClone();
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], "seed regions matched to a truth jet");
    c->Print(outpdf);
  }

  // ---- E: purity, capture, HIJING selection bias
  auto sumq = [&](int s, const char *q, int m) { return get2(s, Form("s2_%s_%s_L3", q, kMN[m])); };
  // vs centrality
  struct PageE
  {
    const char *num, *den, *ytitle, *tag;
    int sample;
    double ymax;
  };
  const std::vector<PageE> pagesE = {
      {"pyth", "tot", "purity: PYTHIA E_{T} / excluded E_{T}", "purity", 1, 0.6},
      {"pyth", "pall", "PYTHIA E_{T} captured: excluded / all", "capture", 1, 1.75},
      {"hij", "hexp", "excluded HIJING E_{T} / ring-mean expectation", "hijbias", 0, 0},
      {"hij", "hexp", "excluded HIJING E_{T} / ring-mean expectation", "hijbias", 1, 0}};
  for (const auto &pg : pagesE)
  {
    std::vector<TH1D *> hs(kM, nullptr);
    double lo = 1e9, hi = -1e9;
    fprintf(out, "==== %s (%s) vs centrality (10%% bins)\n", pg.tag, pg.sample ? "jets" : "MB");
    for (int m = 0; m < kM; ++m)
    {
      TH1D *n = sumq(pg.sample, pg.num, m)->ProjectionX(Form("En_%s_%d_%d", pg.tag, pg.sample, m));
      TH1D *d = sumq(pg.sample, pg.den, m)->ProjectionX(Form("Ed_%s_%d_%d", pg.tag, pg.sample, m));
      n->Rebin(2);
      d->Rebin(2);
      hs[m] = hratio(n, d, Form("E_%s_%d_%d", pg.tag, pg.sample, m));
      fprintf(out, "%-9s", kMN[m]);
      for (int b = 1; b <= 8; ++b)
      {
        fprintf(out, " %.3f", hs[m]->GetBinContent(b));
        if (hs[m]->GetBinContent(b) != 0)
        {
          lo = std::min(lo, hs[m]->GetBinContent(b));
          hi = std::max(hi, hs[m]->GetBinContent(b));
        }
      }
      fprintf(out, "\n");
    }
    const double y0 = pg.ymax > 0 ? 0 : std::min(lo, 1.0) - 0.1 * (hi - lo);
    const double y1 = pg.ymax > 0 ? pg.ymax : hi + 0.9 * (hi - lo);
    frame(Form("frE%s%d", pg.tag, pg.sample), "centrality (%)", pg.ytitle, 0, 100, y0, y1);
    if (pg.ymax <= 0)
    {
      TLine one(0, 1, 100, 1);
      one.SetLineStyle(2);
      one.DrawClone();
    }
    auto *lg = leg(0.56, 0.66, 0.93, 0.93);
    for (int m = 0; m < kM; ++m)
    {
      auto *g = graph(hs[m], 0.8 * (m - 1.5), kMC[m], kMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, kML[m], "p");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[pg.sample], "all layers");
    c->Print(outpdf);
  }
  // purity per layer, 0-10 %
  fprintf(out, "==== purity per layer, 0-10%% (EMCal / IHCal / OHCal / all)\n");
  for (int m = 0; m < kM; ++m)
  {
    fprintf(out, "%-9s", kMN[m]);
    for (int l = 0; l < 4; ++l)
    {
      auto *n = get2(1, Form("s2_pyth_%s_L%d", kMN[m], l));
      auto *d = get2(1, Form("s2_tot_%s_L%d", kMN[m], l));
      const double nn = n->Integral(1, 2, 1, n->GetNbinsY()), dd = d->Integral(1, 2, 1, d->GetNbinsY());
      fprintf(out, " %.3f", dd > 0 ? nn / dd : 0);
    }
    fprintf(out, "\n");
  }
  // purity vs leading truth pT, 0-10 %
  {
    frame("frE2", "leading truth jet p_{T} (GeV)", "purity: PYTHIA E_{T} / excluded E_{T}", 10, 60, 0, 0.8);
    auto *lg = leg(0.56, 0.66, 0.93, 0.93);
    fprintf(out, "==== purity vs leading truth pT, 0-10%% (10-15 ... 55-60)\n");
    for (int m = 0; m < kM; ++m)
    {
      TH1D *n = get3(1, Form("s3_pyth_%s", kMN[m]))->ProjectionX(Form("E2n%d", m), 1, 2, 1, 1);
      TH1D *d = get3(1, Form("s3_tot_%s", kMN[m]))->ProjectionX(Form("E2d%d", m), 1, 2, 1, 1);
      TH1D *r = hratio(n, d, Form("E2r%d", m));
      for (int b = 1; b <= r->GetNbinsX(); ++b)
      {
        if (r->GetXaxis()->GetBinLowEdge(b) < 10)
        {
          r->SetBinContent(b, 0);
          r->SetBinError(b, 0);
        }
      }
      fprintf(out, "%-9s", kMN[m]);
      for (int b = 3; b <= r->GetNbinsX(); ++b)
      {
        fprintf(out, " %.3f", r->GetBinContent(b));
      }
      fprintf(out, "\n");
      auto *g = graph(r, 0.4 * (m - 1.5), kMC[m], kMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, kML[m], "p");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], "0-10%, all layers");
    c->Print(outpdf);
  }
  // purity vs |phi - Psi2|, 0-10 %
  {
    frame("frE3", "|#phi_{tower} - #Psi_{2}^{RP}|", "purity: PYTHIA E_{T} / excluded E_{T}", 0, M_PI / 2, 0, 0.8);
    auto *lg = leg(0.56, 0.66, 0.93, 0.93);
    fprintf(out, "==== purity vs |phi - Psi2|, 0-10%% (in -> out)\n");
    for (int m = 0; m < kM; ++m)
    {
      TH1D *n = sumq(1, "pyth", m)->ProjectionY(Form("E3n%d", m), 1, 2);
      TH1D *d = sumq(1, "tot", m)->ProjectionY(Form("E3d%d", m), 1, 2);
      TH1D *r = hratio(n, d, Form("E3r%d", m));
      fprintf(out, "%-9s", kMN[m]);
      for (int b = 1; b <= r->GetNbinsX(); ++b)
      {
        fprintf(out, " %.3f", r->GetBinContent(b));
      }
      fprintf(out, "\n");
      auto *g = graph(r, 0.01 * (m - 1.5), kMC[m], kMk[m]);
      g->Draw("p same");
      lg->AddEntry(g, kML[m], "p");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], "0-10%, all layers");
    c->Print(outpdf);
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("excl_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
