// Seed plots (seed_ana.C) in the sPHENIX style, MB HIJING and the stitched Jet sample.
//
//   root -l -b -q 'seed_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// One plot per page:
//   A  (eta, phi) hit maps of the seeds per method and sample, all centralities, per event
//   B  eta and phi projections per method and sample, four centrality classes, per event
//   C  seeds per event: mean vs centrality (all methods), distribution at 0-10 %
//   D  iterative method: D of the 1st-iteration seeds that became 2nd-iteration seeds vs the others; fraction of
//      2nd-iteration seeds whose raw jet was a 1st-iteration seed; subtracted pT of the 2nd-iteration seeds
//   E  efficiency to find R = 0.4 truth jets (pT > 10, |eta| < 0.7) with a seed within dR < 0.3 (jets): vs truth pT,
//      vs centrality, vs |phi_jet - Psi2^RP|
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>

namespace seedplot
{
  constexpr int kNM = 6;
  const char *kSM[kNM] = {"iter2", "rho", "rhoE", "rhoI", "rhoO", "cf"};
  const char *kLab[kNM] = {"Iterative (2nd it.)", "#rho, all layers", "#rho, EMCal", "#rho, Inner HCal", "#rho, Outer HCal", "CaloFlow"};
  const int kCol[kNM] = {kAzure + 2, kRed + 1, kOrange + 7, kMagenta + 1, kPink + 9, kGreen + 2};
  const int kMk[kNM] = {20, 21, 25, 26, 32, 33};
  const float kMs[kNM] = {1.3, 1.2, 1.2, 1.3, 1.3, 1.7};
  const std::vector<std::pair<int, int>> kCls = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const int kClsCol[4] = {kRed + 1, kOrange + 7, kGreen + 2, kAzure + 2};
  const char *kSampleLab[2] = {"HIJING, 0-20 fm", "PYTHIA8 dijets embedded in HIJING"};

  void set_sphenix_style()
  {
    auto *s = new TStyle("sPHENIXseed", "sPHENIX style");
    s->SetFrameBorderMode(0);
    s->SetFrameFillColor(0);
    s->SetCanvasBorderMode(0);
    s->SetCanvasColor(0);
    s->SetPadBorderMode(0);
    s->SetPadColor(0);
    s->SetStatColor(0);
    s->SetPaperSize(28, 20);  // landscape: ROOT's PDF writer only fills the page correctly with this layout
    s->SetPadTopMargin(0.05);
    s->SetPadRightMargin(0.05);
    s->SetPadBottomMargin(0.16);
    s->SetPadLeftMargin(0.16);
    s->SetTitleXOffset(1.4);
    s->SetTitleYOffset(1.4);
    for (const char *a : {"x", "y", "z"})
    {
      s->SetLabelFont(42, a);
      s->SetTitleFont(42, a);
      s->SetLabelSize(0.05, a);
      s->SetTitleSize(0.05, a);
    }
    s->SetTextFont(42);
    s->SetTextSize(0.05);
    s->SetMarkerStyle(20);
    s->SetMarkerSize(1.2);
    s->SetHistLineWidth(2.);
    s->SetEndErrorSize(0.);
    s->SetOptTitle(0);
    s->SetOptStat(0);
    s->SetOptFit(0);
    s->SetPadTickX(1);
    s->SetPadTickY(1);
    s->SetLegendBorderSize(0);
    s->SetLegendFillColor(0);
    s->SetLegendFont(42);
    s->SetLegendTextSize(0.036);
    s->SetPalette(kBird);
    s->SetNumberContours(80);
    gROOT->SetStyle("sPHENIXseed");
    gROOT->ForceStyle();
  }
  void header(double x, double y, int sample, const std::string &e1 = "", const std::string &e2 = "")
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.045);
    t.DrawLatex(x, y, "#bf{#it{sPHENIX}} Simulation");
    t.SetTextSize(0.038);
    t.DrawLatex(x, y - 0.052, "Au+Au #sqrt{s_{NN}} = 200 GeV");
    t.DrawLatex(x, y - 0.100, kSampleLab[sample]);
    if (!e1.empty())
    {
      t.DrawLatex(x, y - 0.148, e1.c_str());
    }
    if (!e2.empty())
    {
      t.DrawLatex(x, y - 0.196, e2.c_str());
    }
  }
  TLegend *leg(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  void sty(TH1 *h, int col, int mk, float ms = 1.2)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(ms);
    h->SetLineWidth(2);
  }
  void yrange(std::vector<TH1 *> hs, double top = 0.45, bool zero = true)
  {
    double lo = 1e30, hi = -1e30;
    for (auto *h : hs)
    {
      for (int b = 1; b <= h->GetNbinsX(); ++b)
      {
        if (h->GetBinContent(b) == 0 && h->GetBinError(b) == 0)
        {
          continue;
        }
        lo = std::min(lo, h->GetBinContent(b) - h->GetBinError(b));
        hi = std::max(hi, h->GetBinContent(b) + h->GetBinError(b));
      }
    }
    if (lo > hi)
    {
      return;
    }
    if (zero)
    {
      lo = std::min(lo, 0.0);
    }
    const double d = hi - lo > 0 ? hi - lo : 1;
    for (auto *h : hs)
    {
      h->SetMinimum(lo);
      h->SetMaximum(hi + d * top / (1 - top));
    }
  }
  double nevents(TFile *f, int lo, int hi)
  {
    // weighted events in a centrality range, from the seed-count histogram (one entry per event)
    auto *h = dynamic_cast<TH2D *>(f->Get("h2_nseed_iter2"));
    return h ? h->Integral(0, h->GetNbinsX() + 1, h->GetYaxis()->FindBin(lo + 0.1), h->GetYaxis()->FindBin(hi - 0.1)) : 0;
  }
  // efficiency histogram from numerator / denominator TH3 projections (weighted, binomial errors)
  TH1D *eff(TH3D *num, TH3D *den, int axis, double lo1, double hi1, double lo2, double hi2, const std::string &name)
  {
    // axis: 0 = pT, 1 = centrality, 2 = dphi; the other two ranges given in order (pT, cent, dphi minus axis)
    TH3D *n = num, *d = den;
    auto setr = [](TH3D *h, int ax, double lo, double hi)
    {
      TAxis *a = ax == 0 ? h->GetXaxis() : (ax == 1 ? h->GetYaxis() : h->GetZaxis());
      a->SetRange(a->FindBin(lo + 1e-4), a->FindBin(hi - 1e-4));
    };
    int others[2], k = 0;
    for (int a = 0; a < 3; ++a)
    {
      if (a != axis)
      {
        others[k++] = a;
      }
    }
    for (TH3D *h : {n, d})
    {
      h->GetXaxis()->SetRange(0, 0);
      h->GetYaxis()->SetRange(0, 0);
      h->GetZaxis()->SetRange(0, 0);
      setr(h, others[0], lo1, hi1);
      setr(h, others[1], lo2, hi2);
    }
    const char *opt = axis == 0 ? "x" : (axis == 1 ? "y" : "z");
    // Project3D's argument is the axis option; its output name is reused, so clone at once
    auto *hn = static_cast<TH1D *>(n->Project3D(opt)->Clone((name + "_n").c_str()));
    auto *hd = static_cast<TH1D *>(d->Project3D(opt)->Clone((name + "_d").c_str()));
    auto *r = static_cast<TH1D *>(hn->Clone(name.c_str()));
    r->Divide(hn, hd, 1, 1, "B");
    for (TH3D *h : {n, d})
    {
      h->GetXaxis()->SetRange(0, 0);
      h->GetYaxis()->SetRange(0, 0);
      h->GetZaxis()->SetRange(0, 0);
    }
    return r;
  }
}  // namespace seedplot

void seed_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace seedplot;
  set_sphenix_style();
  TFile fmb(mbfile), fjet(jetfile);
  TFile *F[2] = {&fmb, &fjet};
  const std::string pdf = outpdf;
  FILE *txt = fopen((pdf.substr(0, pdf.rfind('.')) + ".txt").c_str(), "w");
  TCanvas c("c", "c", 1000, 714);
  c.Print((pdf + "[").c_str());

  // ---- A: hit maps
  for (int s = 0; s < 2; ++s)
  {
    const double nev = nevents(F[s], 0, 100);
    for (int m = 0; m < kNM; ++m)
    {
      auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_map_%s_c4", kSM[m])));
      if (!h || nev <= 0)
      {
        continue;
      }
      c.Clear();
      c.SetRightMargin(0.17);
      c.SetTopMargin(0.13);
      auto *hm = static_cast<TH2D *>(h->Clone(Form("A_%d_%d", s, m)));
      hm->Scale(1. / nev);
      hm->GetXaxis()->SetTitle("Seed #eta");
      hm->GetYaxis()->SetTitle("Seed #phi (rad)");
      hm->GetZaxis()->SetTitle("Seeds per event");
      hm->GetZaxis()->SetTitleOffset(1.3);
      hm->Draw("colz");
      TLatex t;
      t.SetNDC();
      t.SetTextSize(0.04);
      t.DrawLatex(0.16, 0.95, "#bf{#it{sPHENIX}} Simulation, Au+Au #sqrt{s_{NN}} = 200 GeV");
      t.DrawLatex(0.16, 0.90, Form("%s: %s seeds, centrality 0-100%%", kSampleLab[s], kLab[m]));
      c.Print(pdf.c_str());
      c.SetRightMargin(0.05);
      c.SetTopMargin(0.05);
    }
  }

  // ---- B: eta / phi projections in centrality classes
  for (int s = 0; s < 2; ++s)
  {
    for (int m = 0; m < kNM; ++m)
    {
      for (int axis = 0; axis < 2; ++axis)
      {
        c.Clear();
        std::vector<TH1 *> hs;
        auto *lg = leg(0.66, 0.70, 0.93, 0.92);
        for (int k = 0; k < 4; ++k)
        {
          auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_map_%s_c%d", kSM[m], k)));
          const double nev = nevents(F[s], kCls[k].first, kCls[k].second);
          if (!h || nev <= 0)
          {
            continue;
          }
          TH1D *p = axis == 0 ? h->ProjectionX(Form("B_%d_%d_%d_%d", s, m, axis, k)) : h->ProjectionY(Form("B_%d_%d_%d_%d", s, m, axis, k));
          p->Scale(1. / nev / p->GetBinWidth(1));
          sty(p, kClsCol[k], 20 + k);
          hs.push_back(p);
          lg->AddEntry(p, Form("%d-%d%%", kCls[k].first, kCls[k].second), "p");
        }
        if (hs.empty())
        {
          continue;
        }
        yrange(hs);
        hs[0]->GetXaxis()->SetTitle(axis == 0 ? "Seed #eta" : "Seed #phi (rad)");
        hs[0]->GetYaxis()->SetTitle(axis == 0 ? "dN_{seed}/d#eta per event" : "dN_{seed}/d#phi per event");
        hs[0]->Draw("E1");
        for (size_t i = 1; i < hs.size(); ++i)
        {
          hs[i]->Draw("E1 same");
        }
        header(0.2, 0.88, s, Form("%s seeds", kLab[m]));
        lg->Draw();
        c.Print(pdf.c_str());
      }
    }
  }

  // ---- C: seeds per event
  fprintf(txt, "==== mean seeds per event, classes 0-10 10-30 30-50 50-80 %%\n");
  for (int s = 0; s < 2; ++s)
  {
    c.Clear();
    std::vector<TH1 *> hs;
    auto *lg = leg(0.62, 0.62, 0.93, 0.92);
    for (int m = 0; m < kNM; ++m)
    {
      auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_nseed_%s", kSM[m])));
      if (!h)
      {
        continue;
      }
      TH1D *mean = h->ProjectionY(Form("C_%d_%d", s, m));
      mean->Reset();
      for (int b = 1; b <= h->GetNbinsY(); ++b)
      {
        TH1D *p = h->ProjectionX("ctmp", b, b);
        if (p->GetEffectiveEntries() > 20)
        {
          mean->SetBinContent(b, p->GetMean());
          mean->SetBinError(b, p->GetMeanError());
        }
        delete p;
      }
      sty(mean, kCol[m], kMk[m], kMs[m]);
      hs.push_back(mean);
      lg->AddEntry(mean, kLab[m], "p");
      fprintf(txt, "%-5s %-22s", s == 0 ? "MB" : "jets", kSM[m]);
      for (const auto &[lo, hi] : kCls)
      {
        TH1D *p = h->ProjectionX("ctmp2", h->GetYaxis()->FindBin(lo + 0.1), h->GetYaxis()->FindBin(hi - 0.1));
        fprintf(txt, "  %.3f", p->GetMean());
        delete p;
      }
      fprintf(txt, "\n");
    }
    yrange(hs);
    for (auto *h : hs)
    {
      h->GetXaxis()->SetRangeUser(0, 80);
    }
    hs[0]->GetXaxis()->SetTitle("Centrality (%)");
    hs[0]->GetYaxis()->SetTitle("#LT N_{seed} #GT per event");
    hs[0]->Draw("E1");
    for (size_t i = 1; i < hs.size(); ++i)
    {
      hs[i]->Draw("E1 same");
    }
    header(0.2, 0.88, s, "Accepted seeds");
    lg->Draw();
    c.Print(pdf.c_str());

    // distribution at 0-10 %
    c.Clear();
    c.SetLogy();
    hs.clear();
    auto *lg2 = leg(0.62, 0.62, 0.93, 0.92);
    for (int m : {0, 1, 5})
    {
      auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_nseed_%s", kSM[m])));
      TH1D *p = h->ProjectionX(Form("C2_%d_%d", s, m), h->GetYaxis()->FindBin(0.1), h->GetYaxis()->FindBin(9.9));
      if (p->Integral() <= 0)
      {
        continue;
      }
      p->Scale(1. / p->Integral());
      sty(p, kCol[m], kMk[m], kMs[m]);
      hs.push_back(p);
      lg2->AddEntry(p, kLab[m], "p");
    }
    if (!hs.empty())
    {
      for (auto *h : hs)
      {
        h->SetMinimum(1e-5);
        h->SetMaximum(20);
        h->GetXaxis()->SetRangeUser(-0.5, 25.5);
      }
      hs[0]->GetXaxis()->SetTitle("N_{seed} per event");
      hs[0]->GetYaxis()->SetTitle("Fraction of events");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      header(0.2, 0.88, s, "Accepted seeds, centrality 0-10%");
      lg2->Draw();
      c.Print(pdf.c_str());
    }
    c.SetLogy(0);
  }

  // ---- D: iterative method
  fprintf(txt, "\n==== iterative: fraction of 2nd-iteration seeds whose raw jet was a 1st-iteration seed; mean D promoted / other, classes 0-10 10-30 30-50 50-80 %%\n");
  for (int s = 0; s < 2; ++s)
  {
    auto *hp = dynamic_cast<TH2D *>(F[s]->Get("h2_iter1D_promoted"));
    auto *ho = dynamic_cast<TH2D *>(F[s]->Get("h2_iter1D_other"));
    if (!hp || !ho)
    {
      continue;
    }
    c.Clear();
    c.SetLogy();
    std::vector<TH1 *> hs;
    auto *lg = leg(0.56, 0.70, 0.93, 0.92);
    TH1D *a = hp->ProjectionX(Form("D_p_%d", s));
    TH1D *b = ho->ProjectionX(Form("D_o_%d", s));
    for (auto [h, col, mk, lab] : {std::make_tuple(a, kAzure + 2, 20, "Became 2nd-iteration seeds"), std::make_tuple(b, kGray + 2, 24, "Other 1st-iteration seeds")})
    {
      if (h->Integral() <= 0)
      {
        continue;
      }
      h->Scale(1. / h->Integral() / h->GetBinWidth(1));
      sty(h, col, mk);
      hs.push_back(h);
      lg->AddEntry(h, lab, "p");
    }
    if (!hs.empty())
    {
      for (auto *h : hs)
      {
        h->SetMinimum(1e-4);
        h->SetMaximum(20);
        h->GetXaxis()->SetRangeUser(0, 25);
      }
      hs[0]->GetXaxis()->SetTitle("D = max E_{T}^{tower} / #LT E_{T}^{tower} #GT");
      hs[0]->GetYaxis()->SetTitle("Probability density");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      header(0.2, 0.88, s, "Iterative, 1st-iteration seeds (D > 3)", "0-100%");
      lg->Draw();
      c.Print(pdf.c_str());
    }
    c.SetLogy(0);

    // promoted D per centrality class
    c.Clear();
    c.SetLogy();
    hs.clear();
    auto *lgc = leg(0.66, 0.70, 0.93, 0.92);
    for (int k = 0; k < 4; ++k)
    {
      TH1D *p = hp->ProjectionX(Form("Dc_%d_%d", s, k), hp->GetYaxis()->FindBin(kCls[k].first + 0.1), hp->GetYaxis()->FindBin(kCls[k].second - 0.1));
      if (p->Integral() <= 0)
      {
        continue;
      }
      p->Scale(1. / p->Integral() / p->GetBinWidth(1));
      sty(p, kClsCol[k], 20 + k);
      hs.push_back(p);
      lgc->AddEntry(p, Form("%d-%d%%", kCls[k].first, kCls[k].second), "p");
    }
    if (!hs.empty())
    {
      for (auto *h : hs)
      {
        h->SetMinimum(1e-4);
        h->SetMaximum(20);
        h->GetXaxis()->SetRangeUser(0, 25);
      }
      hs[0]->GetXaxis()->SetTitle("D = max E_{T}^{tower} / #LT E_{T}^{tower} #GT");
      hs[0]->GetYaxis()->SetTitle("Probability density");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      header(0.2, 0.88, s, "Iterative: 1st-iteration seeds that", "became 2nd-iteration seeds");
      lgc->Draw();
      c.Print(pdf.c_str());
    }
    c.SetLogy(0);

    // 2nd-iteration subtracted pT per centrality class
    auto *h2pt = dynamic_cast<TH2D *>(F[s]->Get("h2_iter2_pt"));
    c.Clear();
    c.SetLogy();
    hs.clear();
    auto *lgp = leg(0.66, 0.70, 0.93, 0.92);
    for (int k = 0; k < 4; ++k)
    {
      TH1D *p = h2pt->ProjectionX(Form("P2_%d_%d", s, k), h2pt->GetYaxis()->FindBin(kCls[k].first + 0.1), h2pt->GetYaxis()->FindBin(kCls[k].second - 0.1));
      const double nev = nevents(F[s], kCls[k].first, kCls[k].second);
      if (p->Integral() <= 0 || nev <= 0)
      {
        continue;
      }
      p->Scale(1. / nev / p->GetBinWidth(1));
      sty(p, kClsCol[k], 20 + k);
      hs.push_back(p);
      lgp->AddEntry(p, Form("%d-%d%%", kCls[k].first, kCls[k].second), "p");
    }
    if (!hs.empty())
    {
      double mx = 0;
      for (auto *h : hs)
      {
        mx = std::max(mx, h->GetMaximum());
      }
      for (auto *h : hs)
      {
        h->SetMinimum(mx * 1e-6);
        h->SetMaximum(mx * 20);
        h->GetXaxis()->SetRangeUser(0, 80);
      }
      hs[0]->GetXaxis()->SetTitle("Subtracted p_{T} of the 2nd-iteration seed (GeV)");
      hs[0]->GetYaxis()->SetTitle("dN_{seed}/dp_{T} per event (GeV^{-1})");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      header(0.2, 0.88, s, "Iterative, 2nd-iteration seeds (p_{T} > 7 GeV)");
      lgp->Draw();
      c.Print(pdf.c_str());
    }
    c.SetLogy(0);

    auto *hf = dynamic_cast<TH2D *>(F[s]->Get("h2_iter2_from"));
    fprintf(txt, "%-5s", s == 0 ? "MB" : "jets");
    for (const auto &[lo, hi] : kCls)
    {
      const int b1 = hf->GetYaxis()->FindBin(lo + 0.1), b2 = hf->GetYaxis()->FindBin(hi - 0.1);
      const double y = hf->Integral(1, 1, b1, b2), n = hf->Integral(1, 2, b1, b2);
      TH1D *pa = hp->ProjectionX("dpa", b1, b2), *pb = ho->ProjectionX("dpb", b1, b2);
      fprintf(txt, "  %.3f (D %.2f / %.2f)", n > 0 ? y / n : NAN, pa->GetMean(), pb->GetMean());
      delete pa;
      delete pb;
    }
    fprintf(txt, "\n");
  }

  // ---- E: efficiency (jets)
  TH3D *den = dynamic_cast<TH3D *>(fjet.Get("h3_tj_all"));
  std::string numfmt = "h3_tj_found_%s";  // numerator name pattern used by eff_page (switched for leading jets)
  std::string jetlab = "R = 0.4 truth jets, |#eta| < 0.7";
  if (den && den->GetEntries() > 0)
  {
    auto eff_page = [&](int axis, double lo1, double hi1, double lo2, double hi2, const std::string &l1, const std::string &l2, const char *xtitle,
                        const std::vector<int> &meths, const std::string &tag)
    {
      c.Clear();
      std::vector<TH1 *> hs;
      auto *lg = leg(0.56, 0.72, 0.95, 0.93);
      lg->SetNColumns(2);
      lg->SetTextSize(0.032);
      for (int m : meths)
      {
        auto *num = dynamic_cast<TH3D *>(fjet.Get(Form(numfmt.c_str(), kSM[m])));
        TH1D *e = eff(num, den, axis, lo1, hi1, lo2, hi2, Form("E_%s_%d", tag.c_str(), m));
        sty(e, kCol[m], kMk[m], kMs[m]);
        hs.push_back(e);
        lg->AddEntry(e, kLab[m], "p");
      }
      for (auto *h : hs)
      {
        h->SetMinimum(0);
        h->SetMaximum(1.6);
        if (axis == 1)
        {
          h->GetXaxis()->SetRangeUser(0, 80);
        }
      }
      hs[0]->GetXaxis()->SetTitle(xtitle);
      hs[0]->GetYaxis()->SetTitle("Efficiency (seed within #DeltaR < 0.3)");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      TLine one(hs[0]->GetXaxis()->GetBinLowEdge(hs[0]->GetXaxis()->GetFirst()), 1, hs[0]->GetXaxis()->GetBinUpEdge(hs[0]->GetXaxis()->GetLast()), 1);
      one.SetLineStyle(2);
      one.SetLineColor(kGray + 2);
      one.DrawClone();
      header(0.2, 0.88, 1, l1, l2);
      lg->Draw();
      c.Print(pdf.c_str());
      return hs;
    };
    const std::vector<int> all = {0, 1, 2, 3, 4, 5};
    // vs truth pT
    for (const auto &[lo, hi] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}, {0, 80}})
    {
      eff_page(0, lo, hi, 0, M_PI / 2, "R = 0.4 truth jets, |#eta| < 0.7", Form("Centrality %d-%d%%", lo, hi), "p_{T}^{truth} (GeV)", all, Form("pt%d", lo * 100 + hi));
    }
    // vs centrality
    fprintf(txt, "\n==== efficiency (seed within dR < 0.3 of an R = 0.4 truth jet, |eta| < 0.7), classes 0-10 10-30 30-50 50-80 %%\n");
    for (const auto &[plo, phi] : std::vector<std::pair<int, int>>{{10, 20}, {20, 30}, {30, 60}})
    {
      auto hs = eff_page(1, plo, phi, 0, M_PI / 2, "R = 0.4 truth jets, |#eta| < 0.7", Form("%d < p_{T}^{truth} < %d GeV", plo, phi), "Centrality (%)", all,
                         Form("c%d", plo));
      for (size_t i = 0; i < all.size(); ++i)
      {
        auto *num = dynamic_cast<TH3D *>(fjet.Get(Form("h3_tj_found_%s", kSM[all[i]])));
        fprintf(txt, "pT %2d-%2d  %-6s", plo, phi, kSM[all[i]]);
        for (const auto &[lo, hi] : kCls)
        {
          const int x1 = den->GetXaxis()->FindBin(plo + 1e-3), x2 = den->GetXaxis()->FindBin(phi - 1e-3);
          const int y1 = den->GetYaxis()->FindBin(lo + 1e-3), y2 = den->GetYaxis()->FindBin(hi - 1e-3);
          const double nn = num->Integral(x1, x2, y1, y2, 1, den->GetNbinsZ());
          const double dd = den->Integral(x1, x2, y1, y2, 1, den->GetNbinsZ());
          fprintf(txt, "  %.3f", dd > 0 ? nn / dd : NAN);
        }
        fprintf(txt, "\n");
      }
    }
    // vs angle to the reaction plane
    for (const auto &[plo, phi] : std::vector<std::pair<int, int>>{{10, 20}, {20, 60}})
    {
      for (const auto &[lo, hi] : std::vector<std::pair<int, int>>{{0, 10}, {10, 30}})
      {
        eff_page(2, plo, phi, lo, hi, Form("R = 0.4 truth jets, %d < p_{T}^{truth} < %d GeV", plo, phi), Form("Centrality %d-%d%%", lo, hi),
                 "|#phi_{jet} - #Psi_{2}^{RP}| (rad)", all, Form("a%d_%d", plo, lo));
      }
    }

    // ---- leading and subleading truth jet inside the calorimeter (|eta| < 0.7)
    fprintf(txt, "\n==== efficiency for the leading / subleading truth jet with |eta| < 0.7 (pT > 10 GeV), classes 0-10 10-30 30-50 50-80 %%\n");
    for (int k = 0; k < 2; ++k)
    {
      TH3D *dk = dynamic_cast<TH3D *>(fjet.Get(Form("h3_lj%d_all", k)));
      if (!dk || dk->GetEntries() <= 0)
      {
        continue;
      }
      den = dk;
      numfmt = Form("h3_lj%d_found_%%s", k);
      const std::string which = k == 0 ? "Leading" : "Subleading";
      for (const auto &[lo, hi] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
      {
        eff_page(0, lo, hi, 0, M_PI / 2, which + " truth jet (R = 0.4), |#eta| < 0.7", Form("Centrality %d-%d%%", lo, hi), "p_{T}^{truth} (GeV)", all,
                 Form("l%dpt%d", k, lo));
      }
      for (const auto &[plo, phi] : std::vector<std::pair<int, int>>{{10, 30}, {30, 60}})
      {
        eff_page(1, plo, phi, 0, M_PI / 2, which + " truth jet (R = 0.4), |#eta| < 0.7", Form("%d < p_{T}^{truth} < %d GeV", plo, phi), "Centrality (%)", all,
                 Form("l%dc%d", k, plo));
        for (int m : all)
        {
          auto *num = dynamic_cast<TH3D *>(fjet.Get(Form(numfmt.c_str(), kSM[m])));
          fprintf(txt, "%-10s pT %2d-%2d  %-6s", which.c_str(), plo, phi, kSM[m]);
          for (const auto &[lo, hi] : kCls)
          {
            const int x1 = dk->GetXaxis()->FindBin(plo + 1e-3), x2 = dk->GetXaxis()->FindBin(phi - 1e-3);
            const int y1 = dk->GetYaxis()->FindBin(lo + 1e-3), y2 = dk->GetYaxis()->FindBin(hi - 1e-3);
            const double nn = num->Integral(x1, x2, y1, y2, 1, dk->GetNbinsZ());
            const double dd = dk->Integral(x1, x2, y1, y2, 1, dk->GetNbinsZ());
            fprintf(txt, "  %.3f", dd > 0 ? nn / dd : NAN);
          }
          fprintf(txt, "\n");
        }
      }
      eff_page(2, 10, 30, 0, 10, which + " truth jet, 10 < p_{T}^{truth} < 30 GeV", "Centrality 0-10%", "|#phi_{jet} - #Psi_{2}^{RP}| (rad)", all,
               Form("l%da", k));
    }
  }

  // ---- F: per-layer rho diagnostics
  if (dynamic_cast<TH3D *>(fjet.Get("h3_jetET_L0")))
  {
    const char *kL[3] = {"EMCal", "Inner HCal", "Outer HCal"};
    const int kLc[3] = {kOrange + 7, kMagenta + 1, kPink + 9};
    fprintf(txt, "\n==== per-layer rho diagnostics, centrality 0-10 / 30-50 %%\n");
    // layer share of the jet E_T vs truth pT
    {
      c.Clear();
      std::vector<TH1 *> hs;
      auto *lg = leg(0.66, 0.72, 0.93, 0.92);
      for (int l = 0; l < 3; ++l)
      {
        auto *p = dynamic_cast<TProfile2D *>(fjet.Get(Form("p2_share_L%d", l)));
        TH1D *x = p->ProfileX(Form("F1_%d", l))->ProjectionX(Form("F1x_%d", l));
        sty(x, kLc[l], 20 + l);
        hs.push_back(x);
        lg->AddEntry(x, kL[l], "p");
      }
      for (auto *h : hs)
      {
        h->SetMinimum(0);
        h->SetMaximum(1.0);
      }
      hs[0]->GetXaxis()->SetTitle("p_{T}^{truth} (GeV)");
      hs[0]->GetYaxis()->SetTitle("Layer share of the jet E_{T} (#DeltaR < 0.4)");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      header(0.2, 0.88, 1, "R = 0.4 truth jets, |#eta| < 0.7, 0-100%");
      lg->Draw();
      c.Print(pdf.c_str());
    }
    // per layer: jet E_T in the layer vs truth pT, against the seed threshold and the UE fluctuation
    for (int l = 0; l < 3; ++l)
    {
      for (const auto &[lo, hi] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
      {
        auto *h3 = dynamic_cast<TH3D *>(fjet.Get(Form("h3_jetET_L%d", l)));
        h3->GetZaxis()->SetRange(h3->GetZaxis()->FindBin(lo + 0.1), h3->GetZaxis()->FindBin(hi - 0.1));
        auto *h2 = static_cast<TH2D *>(h3->Project3D("xy"));  // y = jet E_T, x = truth pT
        h3->GetZaxis()->SetRange(0, 0);
        TH1D *mean = h2->ProjectionX(Form("F2m_%d_%d", l, lo));
        mean->Reset();
        for (int b = 1; b <= h2->GetNbinsX(); ++b)
        {
          TH1D *py = h2->ProjectionY("f2tmp", b, b);
          if (py->GetEffectiveEntries() > 10)
          {
            mean->SetBinContent(b, py->GetMean());
            mean->SetBinError(b, py->GetRMS());  // band: event-by-event spread
          }
          delete py;
        }
        auto *s2 = dynamic_cast<TH2D *>(fjet.Get(Form("h2_seed2_L%d", l)));
        TH1D *ps2 = s2->ProjectionX("f2s2", s2->GetYaxis()->FindBin(lo + 0.1), s2->GetYaxis()->FindBin(hi - 0.1));
        const double seed2 = ps2->GetMean();
        auto *rc = dynamic_cast<TH2D *>(fmb.Get(Form("h2_rcsig_L%d", l)));
        double sig = NAN;
        if (rc && rc->GetEntries() > 0)
        {
          TH1D *pr = rc->ProjectionX("f2rc", rc->GetYaxis()->FindBin(lo + 0.1), rc->GetYaxis()->FindBin(hi - 0.1));
          sig = pr->GetRMS();
        }
        c.Clear();
        sty(mean, kLc[l], 20);
        mean->SetFillColorAlpha(kLc[l], 0.25);
        mean->SetMinimum(0);
        mean->SetMaximum(std::max(mean->GetMaximum(), seed2) * 1.7);
        mean->GetXaxis()->SetTitle("p_{T}^{truth} (GeV)");
        mean->GetYaxis()->SetTitle(Form("Jet E_{T} in the %s (GeV)", kL[l]));
        mean->Draw("E2");
        mean->Draw("P same");
        TLine ls(10, seed2, 60, seed2);
        ls.SetLineColor(kBlack);
        ls.SetLineWidth(2);
        ls.SetLineStyle(2);
        ls.DrawClone();
        TLine lsig(10, sig, 60, sig);
        lsig.SetLineColor(kGray + 2);
        lsig.SetLineWidth(2);
        lsig.SetLineStyle(3);
        if (std::isfinite(sig))
        {
          lsig.DrawClone();
        }
        auto *lg = leg(0.56, 0.62, 0.93, 0.80);
        lg->AddEntry(mean, "Jet E_{T} in the layer (mean, band = RMS)", "pf");
        auto *l1 = new TLine();
        l1->SetLineStyle(2);
        l1->SetLineWidth(2);
        lg->AddEntry(l1, "2nd-hardest #rho seed E_{T} (mean)", "l");
        auto *l2 = new TLine();
        l2->SetLineStyle(3);
        l2->SetLineWidth(2);
        l2->SetLineColor(kGray + 2);
        lg->AddEntry(l2, "UE fluctuation, R = 0.4 (MB)", "l");
        lg->Draw();
        header(0.2, 0.88, 1, Form("%s, centrality %d-%d%%", kL[l], lo, hi));
        c.Print(pdf.c_str());
        fprintf(txt, "%-11s %2d-%2d%%: 2nd seed E_T %.2f GeV, UE sigma (R=0.4) %.2f GeV, jet E_T in layer at pT 20-25 / 40-45 GeV: %.2f / %.2f GeV\n", kL[l], lo, hi, seed2, sig,
                mean->GetBinContent(mean->FindBin(22.5)), mean->GetBinContent(mean->FindBin(42.5)));
      }
    }
    // efficiency vs jet E_T in the layer / 2nd-seed E_T
    for (const auto &[lo, hi] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
    {
      c.Clear();
      std::vector<TH1 *> hs;
      auto *lg = leg(0.20, 0.55, 0.50, 0.72);
      for (int l = 0; l < 3; ++l)
      {
        auto *h3 = dynamic_cast<TH3D *>(fjet.Get(Form("h3_ratio_L%d", l)));
        const int y1 = h3->GetYaxis()->FindBin(lo + 0.1), y2 = h3->GetYaxis()->FindBin(hi - 0.1);
        TH1D *all = h3->ProjectionX(Form("F3a_%d_%d", l, lo), y1, y2, 1, 2);
        TH1D *fnd = h3->ProjectionX(Form("F3f_%d_%d", l, lo), y1, y2, 2, 2);
        all->Rebin(3);
        fnd->Rebin(3);
        auto *e = static_cast<TH1D *>(fnd->Clone(Form("F3e_%d_%d", l, lo)));
        e->Divide(fnd, all, 1, 1, "B");
        sty(e, kLc[l], 20 + l);
        hs.push_back(e);
        lg->AddEntry(e, kL[l], "p");
      }
      for (auto *h : hs)
      {
        h->SetMinimum(0);
        h->SetMaximum(1.45);
      }
      hs[0]->GetXaxis()->SetTitle("Jet E_{T} in the layer / 2nd-hardest #rho seed E_{T}");
      hs[0]->GetYaxis()->SetTitle(Form("Efficiency of that layer (#DeltaR < %.1f)", 0.3));
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      TLine one(0, 1, 3, 1);
      one.SetLineStyle(2);
      one.DrawClone();
      header(0.2, 0.88, 1, "R = 0.4 truth jets, p_{T} > 10 GeV, |#eta| < 0.7", Form("Centrality %d-%d%%", lo, hi));
      lg->Draw();
      c.Print(pdf.c_str());
    }
    // dR to the nearest seed of each layer, 20 < pT < 40 GeV
    for (const auto &[lo, hi] : std::vector<std::pair<int, int>>{{0, 10}, {30, 50}})
    {
      c.Clear();
      c.SetLogy();
      std::vector<TH1 *> hs;
      auto *lg = leg(0.66, 0.72, 0.93, 0.92);
      for (int l = 0; l < 3; ++l)
      {
        auto *h3 = dynamic_cast<TH3D *>(fjet.Get(Form("h3_dr_L%d", l)));
        TH1D *p = h3->ProjectionX(Form("F4_%d_%d", l, lo), h3->GetYaxis()->FindBin(20.1), h3->GetYaxis()->FindBin(39.9), h3->GetZaxis()->FindBin(lo + 0.1),
                                  h3->GetZaxis()->FindBin(hi - 0.1));
        if (p->Integral() <= 0)
        {
          continue;
        }
        p->Scale(1. / p->Integral());
        sty(p, kLc[l], 20 + l);
        hs.push_back(p);
        lg->AddEntry(p, kL[l], "p");
        fprintf(txt, "%-11s %2d-%2d%%, pT 20-40: fraction with the nearest seed within 0.3 / 0.4 / beyond 1.0: %.3f / %.3f / %.3f\n", kL[l], lo, hi,
                p->Integral(1, p->FindBin(0.299)), p->Integral(1, p->FindBin(0.399)), p->Integral(p->FindBin(1.001), p->GetNbinsX() + 1));
      }
      if (hs.empty())
      {
        c.SetLogy(0);
        continue;
      }
      for (auto *h : hs)
      {
        h->SetMinimum(1e-4);
        h->SetMaximum(20);
      }
      hs[0]->GetXaxis()->SetTitle("#DeltaR(truth jet, nearest #rho seed of the layer)");
      hs[0]->GetYaxis()->SetTitle("Fraction of truth jets");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      TLine cut(0.3, 1e-4, 0.3, 1);
      cut.SetLineStyle(2);
      cut.DrawClone();
      header(0.2, 0.88, 1, "R = 0.4 truth jets, 20 < p_{T} < 40 GeV, |#eta| < 0.7", Form("Centrality %d-%d%%", lo, hi));
      lg->Draw();
      c.Print(pdf.c_str());
      c.SetLogy(0);
    }
  }

  c.Print((pdf + "]").c_str());
  fclose(txt);
  std::cout << "seed_plot: wrote " << pdf << std::endl;
}
