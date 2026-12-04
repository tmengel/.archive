// Plots of the pedestal checks (ue_ana.C) in the sPHENIX style, MB HIJING and the stitched Jet sample.
//
//   root -l -b -q 'ue_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// <mb.root> / <jets.root>: hadd of the ue_ana.C blocks (jets = Jet10 + Jet20 + Jet30, already weighted).
// One plot per page:
//   A  pedestal per tower vs centrality, per layer and sample, with method / true below
//   B  pedestal bias (layer sum vs known HIJING energy): mean, then event-by-event RMS, vs centrality, per layer
//   C  pedestal bias per eta ring, 0-10 %, per layer and sample
//   D  embedded - PYTHIA vs MB energy scale, per layer (jets)
//   E  random cones relative to the actual HIJING energy in the cone (tower by tower; jets: minus the PYTHIA
//      E_T in the cone): mean and RMS vs centrality (R = 0.4), RMS vs R (0-10 %), mean vs |phi - Psi2^RP|;
//      the pedestal-estimate error alone (vs the exact ring mean); PYTHIA E_T in the cones
// Pages whose histograms are empty are skipped. Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TProfile.h>
#include <TProfile2D.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace ueplot
{
  const char *kMeth[4] = {"iter", "rho", "cf", "true"};
  const char *kMethLab[4] = {"Iterative", "Per-layer #rho", "CaloFlow", "Known HIJING"};
  const int kMethCol[4] = {kAzure + 2, kRed + 1, kGreen + 2, kBlack};
  const int kMethMk[4] = {20, 21, 33, 24};
  const float kMethMs[4] = {1.3, 1.2, 1.7, 1.3};
  const char *kLayer[3] = {"EMCal (retowered)", "Inner HCal", "Outer HCal"};
  const float kRv[5] = {0.2, 0.3, 0.4, 0.5, 0.6};
  const std::vector<std::pair<int, int>> kCls = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const char *kSampleLab[2] = {"HIJING, 0-20 fm", "PYTHIA8 dijets embedded in HIJING"};

  // ---- sPHENIX style (rootmacros/sPhenixStyle.C, SetsPhenixStyle)
  void set_sphenix_style()
  {
    auto *s = new TStyle("sPHENIX", "sPHENIX style");
    const int icol = 0;
    s->SetFrameBorderMode(icol);
    s->SetFrameFillColor(icol);
    s->SetCanvasBorderMode(icol);
    s->SetCanvasColor(icol);
    s->SetPadBorderMode(icol);
    s->SetPadColor(icol);
    s->SetStatColor(icol);
    s->SetPaperSize(28, 20);  // landscape: ROOT's PDF writer only fills the page correctly with this layout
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
    s->SetLineStyleString(2, "[12 12]");
    s->SetEndErrorSize(0.);
    s->SetOptTitle(0);
    s->SetOptStat(0);
    s->SetOptFit(0);
    s->SetPadTickX(1);
    s->SetPadTickY(1);
    s->SetLegendBorderSize(0);
    s->SetLegendFillColor(0);
    s->SetLegendFont(font);
    s->SetLegendTextSize(0.038);
    s->SetPalette(kBird);
    s->SetNumberContours(80);
    gROOT->SetStyle("sPHENIX");
    gROOT->ForceStyle();
  }

  void header(double x, double y, int sample, const std::string &extra1 = "", const std::string &extra2 = "")
  {
    TLatex t;
    t.SetNDC();
    t.SetTextFont(42);
    t.SetTextSize(0.045);
    t.DrawLatex(x, y, "#bf{#it{sPHENIX}} Simulation");
    t.SetTextSize(0.038);
    t.DrawLatex(x, y - 0.052, "Au+Au #sqrt{s_{NN}} = 200 GeV");
    t.DrawLatex(x, y - 0.100, kSampleLab[sample]);
    if (!extra1.empty())
    {
      t.DrawLatex(x, y - 0.148, extra1.c_str());
    }
    if (!extra2.empty())
    {
      t.DrawLatex(x, y - 0.196, extra2.c_str());
    }
  }
  TLegend *leg(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  void sty(TH1 *h, int m)
  {
    h->SetLineColor(kMethCol[m]);
    h->SetMarkerColor(kMethCol[m]);
    h->SetMarkerStyle(kMethMk[m]);
    h->SetMarkerSize(kMethMs[m]);
    h->SetLineWidth(2);
  }
  bool filled(TH1 *h) { return h && h->GetEntries() > 0; }
  std::pair<TH1D *, TH1D *> mean_rms(TH2D *h, const std::string &tag)
  {
    TH1D *mean = h->ProjectionY((tag + "_mean").c_str());
    TH1D *rms = h->ProjectionY((tag + "_rms").c_str());
    mean->Reset();
    rms->Reset();
    for (int b = 1; b <= h->GetNbinsY(); ++b)
    {
      TH1D *p = h->ProjectionX(Form("%s_b%d", tag.c_str(), b), b, b);
      if (p->GetEffectiveEntries() > 20)
      {
        mean->SetBinContent(b, p->GetMean());
        mean->SetBinError(b, p->GetMeanError());
        rms->SetBinContent(b, p->GetRMS());
        rms->SetBinError(b, p->GetRMSError());
      }
      delete p;
    }
    return {mean, rms};
  }
  void yrange(std::vector<TH1 *> hs, double top_frac = 0.45, double xlo = -1e30, double xhi = 1e30)
  {
    double lo = 1e30, hi = -1e30;
    for (auto *h : hs)
    {
      for (int b = 1; b <= h->GetNbinsX(); ++b)
      {
        const double c = h->GetBinCenter(b);
        if (c < xlo || c > xhi || (h->GetBinContent(b) == 0 && h->GetBinError(b) == 0))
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
    const double d = (hi - lo) > 0 ? hi - lo : std::abs(hi) + 1e-6;
    for (auto *h : hs)
    {
      h->SetMinimum(lo - 0.08 * d);
      h->SetMaximum(hi + d * top_frac / (1 - top_frac));
    }
  }
  void hline(double x1, double x2, double y)
  {
    TLine l(x1, y, x2, y);
    l.SetLineStyle(2);
    l.SetLineColor(kGray + 2);
    l.DrawClone();
  }
  double class_mean(TH2D *h, int lo, int hi, double *rms = nullptr)
  {
    TH1D *p = h->ProjectionX("cm_tmp", h->GetYaxis()->FindBin(lo + 0.1), h->GetYaxis()->FindBin(hi - 0.1));
    const double m = p->GetMean();
    if (rms)
    {
      *rms = p->GetRMS();
    }
    delete p;
    return m;
  }
}  // namespace ueplot

void ue_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace ueplot;
  set_sphenix_style();
  TFile fmb(mbfile);
  TFile fjet(jetfile);
  TFile *F[2] = {&fmb, &fjet};
  const std::string pdf = outpdf;
  FILE *txt = fopen((pdf.substr(0, pdf.rfind('.')) + ".txt").c_str(), "w");
  auto p2 = [&](int s, const std::string &n) { return dynamic_cast<TProfile2D *>(F[s]->Get(n.c_str())); };
  auto h2 = [&](int s, const std::string &n) { return dynamic_cast<TH2D *>(F[s]->Get(n.c_str())); };

  TCanvas c("c", "c", 1000, 714);
  c.Print((pdf + "[").c_str());

  // ---- A: pedestal vs centrality with ratio to true
  fprintf(txt, "==== pedestal per tower (GeV, mean over 24 eta strips) and method / true, classes 0-10 10-30 30-50 50-80 %%\n");
  for (int s = 0; s < 2; ++s)
  {
    for (int l = 0; l < 3; ++l)
    {
      c.Clear();
      auto *top = new TPad("top", "", 0, 0.32, 1, 1);
      auto *bot = new TPad("bot", "", 0, 0, 1, 0.32);
      top->SetBottomMargin(0.02);
      bot->SetTopMargin(0.03);
      bot->SetBottomMargin(0.36);
      top->SetLogy();
      top->Draw();
      bot->Draw();
      std::vector<TH1D *> px(4, nullptr);
      for (int m = 0; m < 4; ++m)
      {
        TProfile2D *p = p2(s, Form("p2_ue_%s_L%d", kMeth[m], l));
        if (filled(p))
        {
          px[m] = p->ProfileX(Form("A_%d_%d_%d", s, l, m))->ProjectionX(Form("Ax_%d_%d_%d", s, l, m));
          sty(px[m], m);
        }
      }
      if (!px[0])
      {
        continue;
      }
      top->cd();
      px[0]->GetXaxis()->SetRangeUser(0, 90);
      px[0]->GetXaxis()->SetLabelSize(0);
      px[0]->GetYaxis()->SetTitle("Pedestal E per tower (GeV)");
      px[0]->GetYaxis()->SetTitleSize(0.065);
      px[0]->GetYaxis()->SetLabelSize(0.06);
      px[0]->GetYaxis()->SetTitleOffset(1.1);
      double ymax = 0, ymin = 1e9;
      for (auto *h : px)
      {
        if (h)
        {
          ymax = std::max(ymax, h->GetMaximum());
          for (int b = 1; b <= h->GetNbinsX(); ++b)
          {
            if (h->GetBinContent(b) > 0 && h->GetBinCenter(b) < 90)
            {
              ymin = std::min(ymin, h->GetBinContent(b));
            }
          }
        }
      }
      px[0]->SetMaximum(ymax * 30);
      px[0]->SetMinimum(ymin * 0.5);
      px[0]->Draw("E1");
      for (int m = 1; m < 4; ++m)
      {
        if (px[m])
        {
          px[m]->Draw("E1 same");
        }
      }
      header(0.2, 0.86, s, kLayer[l]);
      auto *lg = leg(0.64, 0.66, 0.93, 0.92);
      for (int m = 0; m < 4; ++m)
      {
        if (px[m])
        {
          lg->AddEntry(px[m], kMethLab[m], "p");
        }
      }
      lg->Draw();
      bot->cd();
      std::vector<TH1 *> rs;
      for (int m = 0; m < 3; ++m)
      {
        if (!px[m] || !px[3])
        {
          continue;
        }
        auto *r = static_cast<TH1D *>(px[m]->Clone(Form("Ar_%d_%d_%d", s, l, m)));
        r->Divide(px[3]);
        rs.push_back(r);
      }
      if (!rs.empty())
      {
        for (auto *r : rs)
        {
          r->SetMinimum(0.2);
          r->SetMaximum(1.25);
        }
        rs[0]->GetXaxis()->SetTitle("Centrality (%)");
        rs[0]->GetYaxis()->SetTitle("Method / known");
        rs[0]->GetXaxis()->SetTitleSize(0.13);
        rs[0]->GetXaxis()->SetLabelSize(0.12);
        rs[0]->GetYaxis()->SetTitleSize(0.11);
        rs[0]->GetYaxis()->SetLabelSize(0.10);
        rs[0]->GetYaxis()->SetTitleOffset(0.6);
        rs[0]->GetYaxis()->SetNdivisions(505);
        rs[0]->GetXaxis()->SetLabelSize(0.12);
        rs[0]->Draw("E1");
        for (size_t i = 1; i < rs.size(); ++i)
        {
          rs[i]->Draw("E1 same");
        }
        hline(0, 90, 1);
      }
      c.Print(pdf.c_str());
      for (int m = 0; m < 4; ++m)
      {
        if (!px[m])
        {
          continue;
        }
        fprintf(txt, "%-5s %-18s %-5s", s == 0 ? "MB" : "jets", kLayer[l], kMeth[m]);
        for (const auto &[lo, hi] : kCls)
        {
          double sw = 0, sv = 0, st = 0;
          for (int b = px[m]->FindBin(lo + 0.1); b <= px[m]->FindBin(hi - 0.1); ++b)
          {
            sw += 1;
            sv += px[m]->GetBinContent(b);
            st += px[3] ? px[3]->GetBinContent(b) : NAN;
          }
          fprintf(txt, "  %.4f (%.3f)", sv / sw, px[3] ? sv / st : NAN);
        }
        fprintf(txt, "\n");
      }
    }
  }

  // ---- B: layer bias vs centrality, mean and event-by-event RMS
  const bool have_true = filled(h2(0, "h2_bias_iter_L0"));
  if (have_true)
  {
    fprintf(txt, "\n==== layer pedestal vs known HIJING energy, sum(ped N)/sum(E) - 1: mean / event-by-event RMS, classes 0-10 10-30 30-50 50-80 %%\n");
    for (int what = 0; what < 2; ++what)
    {
      for (int l = 0; l < 3; ++l)
      {
        for (int s = 0; s < 2; ++s)
        {
          c.Clear();
          c.cd();
          std::vector<TH1 *> hs;
          auto *lg = leg(0.64, 0.74, 0.93, 0.92);
          for (int m = 0; m < 3; ++m)
          {
            TH2D *h = h2(s, Form("h2_bias_%s_L%d", kMeth[m], l));
            if (!filled(h))
            {
              continue;
            }
            auto [mean, rms] = mean_rms(h, Form("B_%d_%d_%d_%d", what, l, s, m));
            TH1D *x = what == 0 ? mean : rms;
            if (what == 0)
            {
              x->Scale(100);
            }
            else
            {
              x->Scale(100);
            }
            sty(x, m);
            hs.push_back(x);
            lg->AddEntry(x, kMethLab[m], "p");
            if (what == 0)
            {
              fprintf(txt, "%-5s %-18s %-5s", s == 0 ? "MB" : "jets", kLayer[l], kMeth[m]);
              for (const auto &[lo, hi] : kCls)
              {
                double r = 0;
                const double mm = class_mean(h, lo, hi, &r);
                fprintf(txt, "  %+6.2f%% / %5.2f%%", 100 * mm, 100 * r);
              }
              fprintf(txt, "\n");
            }
          }
          if (hs.empty())
          {
            continue;
          }
          yrange(hs, 0.45, 0, 80);
          hs[0]->GetXaxis()->SetRangeUser(0, 80);
          hs[0]->GetXaxis()->SetTitle("Centrality (%)");
          hs[0]->GetYaxis()->SetTitle(what == 0 ? "#LT pedestal / known #GT - 1 (%)" : "Event-by-event RMS (%)");
          hs[0]->Draw("E1");
          for (size_t i = 1; i < hs.size(); ++i)
          {
            hs[i]->Draw("E1 same");
          }
          if (what == 0)
          {
            hline(0, 80, 0);
          }
          header(0.2, 0.88, s, kLayer[l], what == 0 ? "Layer pedestal bias" : "Layer pedestal resolution");
          lg->Draw();
          c.Print(pdf.c_str());
        }
      }
    }

    // ---- C: per-ring bias vs eta strip, 0-10 %
    for (int s = 0; s < 2; ++s)
    {
      for (int l = 0; l < 3; ++l)
      {
        c.Clear();
        std::vector<TH1 *> hs;
        auto *lg = leg(0.64, 0.74, 0.93, 0.92);
        for (int m = 0; m < 3; ++m)
        {
          TProfile2D *p = p2(s, Form("p2_bias_%s_L%d", kMeth[m], l));
          if (!filled(p))
          {
            continue;
          }
          TH1D *py = p->ProfileY(Form("C_%d_%d_%d", s, l, m), p->GetXaxis()->FindBin(0.1), p->GetXaxis()->FindBin(9.9))->ProjectionX(Form("Cx_%d_%d_%d", s, l, m));
          py->Scale(100);
          sty(py, m);
          hs.push_back(py);
          lg->AddEntry(py, kMethLab[m], "p");
        }
        if (hs.empty())
        {
          continue;
        }
        yrange(hs, 0.45);
        hs[0]->GetXaxis()->SetTitle("Tower #eta bin");
        hs[0]->GetYaxis()->SetTitle("Pedestal / known - 1 (%)");
        hs[0]->Draw("E1");
        for (size_t i = 1; i < hs.size(); ++i)
        {
          hs[i]->Draw("E1 same");
        }
        hline(0, 24, 0);
        header(0.2, 0.88, s, kLayer[l], "Centrality 0-10%");
        lg->Draw();
        c.Print(pdf.c_str());
      }
    }
  }

  // ---- D: energy scale embedded - PYTHIA vs MB
  if (filled(h2(1, "h2_scale_L0")))
  {
    c.Clear();
    std::vector<TH1 *> hs;
    auto *lg = leg(0.64, 0.74, 0.93, 0.92);
    const int col[3] = {kAzure + 2, kOrange + 7, kMagenta + 2};
    fprintf(txt, "\n==== energy scale, sum(E_embedded - E_PYTHIA) / sum(E_MB), same HIJING event, classes 0-10 10-30 30-50 50-80 %%\n");
    for (int l = 0; l < 3; ++l)
    {
      auto [mean, rms] = mean_rms(h2(1, Form("h2_scale_L%d", l)), Form("D_%d", l));
      mean->SetLineColor(col[l]);
      mean->SetMarkerColor(col[l]);
      mean->SetMarkerStyle(20 + l);
      hs.push_back(mean);
      lg->AddEntry(mean, kLayer[l], "p");
      fprintf(txt, "%-18s", kLayer[l]);
      for (const auto &[lo, hi] : kCls)
      {
        fprintf(txt, "  %.4f", class_mean(h2(1, Form("h2_scale_L%d", l)), lo, hi));
      }
      fprintf(txt, "\n");
    }
    yrange(hs, 0.45, 0, 80);
    hs[0]->GetXaxis()->SetRangeUser(0, 80);
    hs[0]->GetXaxis()->SetTitle("Centrality (%)");
    hs[0]->GetYaxis()->SetTitle("#Sigma(E_{emb} - E_{PYTHIA}) / #Sigma E_{MB}");
    hs[0]->Draw("E1");
    for (size_t i = 1; i < hs.size(); ++i)
    {
      hs[i]->Draw("E1 same");
    }
    hline(0, 80, 1);
    header(0.2, 0.88, 1, "Same HIJING event, embedded vs MB production");
    lg->Draw();
    c.Print(pdf.c_str());
  }

  // ---- E: random cones, relative to the actual HIJING energy in the cone (tower by tower)
  //   err  = delta pT_m - E_T^PYTHIA(cone) = sum_cone (E_T^HIJING - ped_m / cosh)   [MB: E_T^PYTHIA = 0]
  //          m = iter, rho, cf, and "true" = the exact ring-mean pedestal (the phi-averaged floor)
  //   pederr = delta pT_m - delta pT_true = sum_cone (ped_true - ped_m) / cosh   (pedestal-estimate error alone)
  auto add_label = [](int m) { return m == 3 ? std::string("Exact ring mean") : std::string(kMethLab[m]); };
  if (filled(h2(0, "h2_err_iter_R2")))
  {
    fprintf(txt, "\n==== random cones relative to the actual HIJING energy in the cone: delta pT - E_T^PYTHIA, mean / RMS (GeV), classes 0-10 10-30 30-50 50-80 %%\n");
    fprintf(txt, "     (true = exact ring-mean pedestal: the floor of any phi-averaged pedestal)\n");
    for (int s = 0; s < 2; ++s)
    {
      for (int r = 0; r < 5; ++r)
      {
        for (int m = 0; m < 4; ++m)
        {
          TH2D *h = h2(s, Form("h2_err_%s_R%d", kMeth[m], r));
          if (!filled(h))
          {
            continue;
          }
          fprintf(txt, "%-5s R=%.1f %-5s", s == 0 ? "MB" : "jets", kRv[r], kMeth[m]);
          for (const auto &[lo, hi] : kCls)
          {
            double rr = 0;
            const double mm = class_mean(h, lo, hi, &rr);
            fprintf(txt, "  %+5.2f / %5.2f", mm, rr);
          }
          fprintf(txt, "\n");
        }
      }
    }
    fprintf(txt, "\n==== pedestal-estimate error per cone, delta pT_m - delta pT_true: mean / RMS (GeV), classes 0-10 10-30 30-50 50-80 %%\n");
    for (int s = 0; s < 2; ++s)
    {
      for (int r = 0; r < 5; ++r)
      {
        for (int m = 0; m < 3; ++m)
        {
          TH2D *h = h2(s, Form("h2_pederr_%s_R%d", kMeth[m], r));
          if (!filled(h))
          {
            continue;
          }
          fprintf(txt, "%-5s R=%.1f %-5s", s == 0 ? "MB" : "jets", kRv[r], kMeth[m]);
          for (const auto &[lo, hi] : kCls)
          {
            double rr = 0;
            const double mm = class_mean(h, lo, hi, &rr);
            fprintf(txt, "  %+5.2f / %5.2f", mm, rr);
          }
          fprintf(txt, "\n");
        }
      }
    }
    if (filled(h2(1, "h2_pyth_R2")))
    {
      fprintf(txt, "\n==== PYTHIA E_T in the random cones (jets): mean / RMS (GeV), classes 0-10 10-30 30-50 50-80 %%\n");
      for (int r = 0; r < 5; ++r)
      {
        fprintf(txt, "jets  R=%.1f", kRv[r]);
        for (const auto &[lo, hi] : kCls)
        {
          double rr = 0;
          const double mm = class_mean(h2(1, Form("h2_pyth_R%d", r)), lo, hi, &rr);
          fprintf(txt, "  %+5.2f / %5.2f", mm, rr);
        }
        fprintf(txt, "\n");
      }
    }

    // generic page: one quantity vs centrality for a set of methods
    auto vs_cent = [&](int s, const char *hname, const std::vector<int> &meths, int what, const char *ytitle, const std::string &l1, const std::string &l2)
    {
      c.Clear();
      std::vector<TH1 *> hs;
      auto *lg = leg(0.62, 0.68, 0.93, 0.92);
      for (int m : meths)
      {
        TH2D *h = h2(s, Form(hname, kMeth[m]));
        if (!filled(h))
        {
          continue;
        }
        auto [mean, rms] = mean_rms(h, Form("V_%s_%d_%d_%d", hname, s, m, what));
        TH1D *x = what == 0 ? mean : rms;
        sty(x, m);
        hs.push_back(x);
        lg->AddEntry(x, add_label(m).c_str(), "p");
      }
      if (hs.empty())
      {
        return;
      }
      yrange(hs, 0.45, 0, 80);
      if (what == 1)
      {
        hs[0]->SetMinimum(0);
      }
      hs[0]->GetXaxis()->SetRangeUser(0, 80);
      hs[0]->GetXaxis()->SetTitle("Centrality (%)");
      hs[0]->GetYaxis()->SetTitle(ytitle);
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      if (what == 0)
      {
        hline(0, 80, 0);
      }
      header(0.2, 0.88, s, l1, l2);
      lg->Draw();
      c.Print(pdf.c_str());
    };
    for (int s = 0; s < 2; ++s)
    {
      vs_cent(s, "h2_err_%s_R2", {0, 1, 2, 3}, 0, "#LT#deltap_{T} - E_{T}^{PYTHIA}#GT (GeV)", "Random cones, R = 0.4", "Unmodulated pedestal vs actual HIJING E_{T}");
      vs_cent(s, "h2_err_%s_R2", {0, 1, 2, 3}, 1, "#sigma(#deltap_{T} - E_{T}^{PYTHIA}) (GeV)", "Random cones, R = 0.4", "Unmodulated pedestal vs actual HIJING E_{T}");
      vs_cent(s, "h2_pederr_%s_R2", {0, 1, 2}, 0, "#LT#deltap_{T} - #deltap_{T}^{ring}#GT (GeV)", "Random cones, R = 0.4", "Pedestal-estimate error");
      vs_cent(s, "h2_pederr_%s_R2", {0, 1, 2}, 1, "#sigma(#deltap_{T} - #deltap_{T}^{ring}) (GeV)", "Random cones, R = 0.4", "Pedestal-estimate error");

      // widths vs R, 0-10 %
      for (int kind = 0; kind < 2; ++kind)
      {
        c.Clear();
        std::vector<TH1 *> hs;
        auto *lg = leg(0.2, 0.50, 0.57, 0.68);
        const double edges[6] = {0.15, 0.25, 0.35, 0.45, 0.55, 0.65};
        for (int m = 0; m < (kind == 0 ? 4 : 3); ++m)
        {
          auto *x = new TH1D(Form("WR_%d_%d_%d", s, kind, m), "", 5, edges);
          bool any = false;
          for (int r = 0; r < 5; ++r)
          {
            TH2D *h = h2(s, Form(kind == 0 ? "h2_err_%s_R%d" : "h2_pederr_%s_R%d", kMeth[m], r));
            if (!filled(h))
            {
              continue;
            }
            double rr = 0;
            class_mean(h, 0, 10, &rr);
            x->SetBinContent(r + 1, rr);
            x->SetBinError(r + 1, 1e-6);
            any = true;
          }
          if (!any)
          {
            continue;
          }
          sty(x, m);
          hs.push_back(x);
          lg->AddEntry(x, add_label(m).c_str(), "p");
        }
        if (hs.empty())
        {
          continue;
        }
        yrange(hs, 0.45);
        hs[0]->SetMinimum(0);
        hs[0]->GetXaxis()->SetTitle("Cone radius R");
        hs[0]->GetYaxis()->SetTitle(kind == 0 ? "#sigma(#deltap_{T} - E_{T}^{PYTHIA}) (GeV)" : "#sigma(#deltap_{T} - #deltap_{T}^{ring}) (GeV)");
        hs[0]->Draw("P");
        for (size_t i = 1; i < hs.size(); ++i)
        {
          hs[i]->Draw("P same");
        }
        header(0.2, 0.88, s, "Random cones, centrality 0-10%", kind == 0 ? "Unmodulated pedestal vs actual HIJING E_{T}" : "Pedestal-estimate error");
        lg->Draw();
        c.Print(pdf.c_str());
      }

      // mean vs angle to the reaction plane, R = 0.4
      for (int k : {0, 2})
      {
        c.Clear();
        std::vector<TH1 *> hs;
        auto *lg = leg(0.62, 0.68, 0.93, 0.92);
        const auto [lo, hi] = kCls[k];
        for (int m = 0; m < 4; ++m)
        {
          TProfile2D *p = p2(s, Form("p2_err_%s_R2", kMeth[m]));
          if (!filled(p))
          {
            continue;
          }
          TProfile *py = p->ProfileY(Form("EA_%d_%d_%d", s, k, m), p->GetXaxis()->FindBin(lo + 0.1), p->GetXaxis()->FindBin(hi - 0.1));
          py->SetErrorOption("");
          TH1D *x = py->ProjectionX(Form("EAx_%d_%d_%d", s, k, m));
          sty(x, m);
          hs.push_back(x);
          lg->AddEntry(x, add_label(m).c_str(), "p");
        }
        if (hs.empty())
        {
          continue;
        }
        yrange(hs, 0.45);
        hs[0]->GetXaxis()->SetTitle("|#phi_{cone} - #Psi_{2}^{RP}| (rad)");
        hs[0]->GetYaxis()->SetTitle("#LT#deltap_{T} - E_{T}^{PYTHIA}#GT (GeV)");
        hs[0]->Draw("E1");
        for (size_t i = 1; i < hs.size(); ++i)
        {
          hs[i]->Draw("E1 same");
        }
        hline(0, M_PI / 2, 0);
        header(0.2, 0.88, s, Form("Random cones, R = 0.4, centrality %d-%d%%", lo, hi), "Unmodulated pedestal vs actual HIJING E_{T}");
        lg->Draw();
        c.Print(pdf.c_str());
      }
    }

    // PYTHIA E_T in the cones (jets)
    if (filled(h2(1, "h2_pyth_R2")))
    {
      c.Clear();
      std::vector<TH1 *> hs;
      auto *lg = leg(0.62, 0.62, 0.93, 0.92);
      const int col[5] = {kAzure + 2, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 2};
      for (int r = 0; r < 5; ++r)
      {
        auto [mean, rms] = mean_rms(h2(1, Form("h2_pyth_R%d", r)), Form("PY_%d", r));
        mean->SetLineColor(col[r]);
        mean->SetMarkerColor(col[r]);
        mean->SetMarkerStyle(20 + r);
        hs.push_back(mean);
        lg->AddEntry(mean, Form("R = %.1f", kRv[r]), "p");
      }
      yrange(hs, 0.45, 0, 80);
      hs[0]->SetMinimum(0);
      hs[0]->GetXaxis()->SetRangeUser(0, 80);
      hs[0]->GetXaxis()->SetTitle("Centrality (%)");
      hs[0]->GetYaxis()->SetTitle("#LT E_{T}^{PYTHIA} in cone #GT (GeV)");
      hs[0]->Draw("E1");
      for (size_t i = 1; i < hs.size(); ++i)
      {
        hs[i]->Draw("E1 same");
      }
      header(0.2, 0.88, 1, "Random cones, #DeltaR > 0.8 from the two leading jets");
      lg->Draw();
      c.Print(pdf.c_str());
    }
  }

  c.Print((pdf + "]").c_str());
  fclose(txt);
  std::cout << "ue_plot: wrote " << pdf << std::endl;
}
