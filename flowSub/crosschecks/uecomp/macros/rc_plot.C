// Random-cone delta pT pages from rc_fill.C (one file per sample, rc_<sample>.root), sPHENIX style, one plot per page.
//
//   root -l -b -q 'rc_plot.C+("<dir with rc_<sample>.root>", "<out.pdf>")'
//
// Reference sample: PYTHIA min. bias (Detroit; the cones see the HIJING UE, PYTHIA adds < 0.2 GeV per cone).
// delta pT = true UE - estimated UE per R = 0.4 cone (subtracted E_T minus the PYTHIA E_T in the cone); the standard
// definition (subtracted E_T of cones > 0.8 from every truth jet) is compared. sigma = RMS of delta pT.
// Pages: delta pT distributions per centrality class (iterative, rho); <delta pT> vs centrality (lower panel rho -
// iterative); sigma(delta pT) vs centrality with the true UE fluctuation of the cone (RMS of the HIJING-only cone E_T at
// fixed centrality: what subtracting the centrality-average UE leaves) (lower panel rho / iterative); the same per
// layer; standard vs PYTHIA-corrected definition; <delta pT> and sigma per jet sample (dependence on the hard
// scattering). Numbers in <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
#include <TGraphErrors.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPad.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace rcplot
{
  const char *kMeth[2] = {"sub1", "rhosub"};
  const char *kMethLab[2] = {"iterative (no flow)", "#rho subtraction"};
  const int kMCol[2] = {kAzure + 2, kRed + 1};
  const int kMMk[2] = {20, 21};
  const char *kLay[4] = {"all", "CEMC", "HCALIN", "HCALOUT"};
  const char *kLayLab[4] = {"EMCal + IHCal + OHCal", "EMCal (retowered)", "IHCal", "OHCal"};
  const int kNS = 7;
  const char *kSamples[kNS] = {"Detroit", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  const char *kSLab[kNS] = {"PYTHIA min. bias", "Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50"};
  const int kSCol[kNS] = {kGray + 2, kAzure + 2, kTeal + 3, kGreen + 2, kOrange + 7, kRed + 1, kMagenta + 2};
  const int kSMk[kNS] = {24, 20, 21, 22, 23, 33, 34};
  const double kTopFrac = 0.66;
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
  // mean (q = 0) or RMS (q = 1) of the y projection per centrality bin, up to cmax
  TGraphErrors *cent_stat(TH2D *h, int q, double dx, double cmax = 90)
  {
    auto *g = new TGraphErrors();
    for (int b = 1; h && b <= h->GetNbinsX(); ++b)
    {
      if (h->GetXaxis()->GetBinCenter(b) > cmax) continue;
      auto *p = h->ProjectionY("_ps", b, b);
      if (p->GetEntries() > 100)
      {
        const int n = g->GetN();
        g->SetPoint(n, h->GetXaxis()->GetBinCenter(b) + dx, q ? p->GetRMS() : p->GetMean());
        g->SetPointError(n, 0, q ? p->GetRMSError() : p->GetMeanError());
      }
      delete p;
    }
    return g;
  }
  // a op b point by point (same bins): op 0 difference, 1 ratio
  TGraphErrors *combine(TGraphErrors *a, TGraphErrors *b, int op)
  {
    auto *g = new TGraphErrors();
    for (int i = 0; i < a->GetN(); ++i)
    {
      for (int j = 0; j < b->GetN(); ++j)
      {
        if (std::abs(a->GetX()[i] - b->GetX()[j]) > 1) continue;
        const double va = a->GetY()[i], vb = b->GetY()[j], ea = a->GetEY()[i], eb = b->GetEY()[j];
        if (op && vb == 0) continue;
        const int n = g->GetN();
        g->SetPoint(n, 0.5 * (a->GetX()[i] + b->GetX()[j]), op ? va / vb : va - vb);
        g->SetPointError(n, 0, op ? std::abs(va / vb) * std::hypot(ea / va, eb / vb) : std::hypot(ea, eb));
      }
    }
    return g;
  }
}  // namespace rcplot

void rc_plot(const char *dir, const char *outpdf)
{
  using namespace rcplot;
  set_sphenix_style();
  TFile *f[kNS];
  for (int s = 0; s < kNS; ++s) f[s] = TFile::Open(Form("%s/rc_%s.root", dir, kSamples[s]));
  TFile *ref = f[0];
  auto h2 = [&](TFile *ff, const std::string &n) { return ff ? dynamic_cast<TH2D *>(ff->Get(n.c_str())) : nullptr; };
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto page = [&]()
  {
    c->Print(outpdf);
    c->Clear();
    c->SetLogy(0);
  };

  // ---- table: per class, all layers, PYTHIA min. bias
  const int cb[5][2] = {{0, 10}, {10, 30}, {30, 50}, {50, 80}, {0, 80}};
  fprintf(out, "==== PYTHIA min. bias, all layers, R = 0.4 random cones: <dpT> / sigma(dpT) [GeV]; true UE <E_T> / RMS at fixed 5 %% centrality (averaged)\n");
  fprintf(out, "%-8s %-22s %-22s %-22s %-22s %-18s\n", "class", "iterative (corr.)", "rho (corr.)", "iterative (standard)", "rho (standard)", "true UE fluct.");
  for (const auto &k : cb)
  {
    fprintf(out, "%3d-%-3d %%", k[0], k[1]);
    const int b0 = k[0] / 5 + 1, b1 = k[1] / 5;
    for (const char *def : {"dpt", "dptx"})
    {
      for (int m = 0; m < 2; ++m)
      {
        auto *h = h2(ref, Form("h2_%s_%s_all", def, kMeth[m]));
        auto *p = h ? h->ProjectionY("_pt", b0, b1) : nullptr;
        fprintf(out, "  %+7.3f / %6.3f       ", p ? p->GetMean() : NAN, p ? p->GetRMS() : NAN);
        delete p;
      }
    }
    // true UE fluctuation: RMS at fixed 5 % centrality, averaged over the class bins (cone-weighted)
    auto *hh = h2(ref, "h2_hij_all");
    double s2 = 0, sw = 0;
    for (int b = b0; hh && b <= b1; ++b)
    {
      auto *p = hh->ProjectionY("_ph", b, b);
      s2 += p->GetRMS() * p->GetRMS() * p->GetEntries();
      sw += p->GetEntries();
      delete p;
    }
    fprintf(out, "  %6.3f\n", sw > 0 ? std::sqrt(s2 / sw) : NAN);
  }

  // ---- distributions per class
  for (int k = 0; k < 4; ++k)
  {
    c->SetLogy(1);
    TH1D *p[2] = {nullptr, nullptr};
    double ymax = 0;
    for (int m = 0; m < 2; ++m)
    {
      auto *h = h2(ref, Form("h2_dpt_%s_all", kMeth[m]));
      if (!h) continue;
      p[m] = h->ProjectionY(Form("dist_%d_%d", k, m), cb[k][0] / 5 + 1, cb[k][1] / 5);
      p[m]->Rebin(5);
      if (p[m]->Integral() > 0) p[m]->Scale(1 / p[m]->Integral(), "width");
      ymax = std::max(ymax, p[m]->GetMaximum());
    }
    frame(Form("fr_dist_%d", k), "#deltap_{T} = UE_{true} - UE_{estimated} (GeV)", "probability density (1/GeV)", -25, 25, 1e-6, 2e3 * ymax);  // legend and header above the peak
    auto *lg = legend(0.56, 0.74, 0.94, 0.88);
    for (int m = 0; m < 2; ++m)
    {
      if (!p[m]) continue;
      p[m]->SetLineColor(kMCol[m]);
      p[m]->SetLineWidth(2);
      p[m]->Draw("hist same");
      lg->AddEntry(p[m], Form("%s: #mu = %.2f, #sigma = %.2f GeV", m ? "#rho" : "iterative", p[m]->GetMean(), p[m]->GetRMS()), "l");
    }
    lg->Draw();
    header(0.20, 0.88, Form("random cones R = 0.4, %d-%d%%", cb[k][0], cb[k][1]), "PYTHIA min. bias, all layers");
    page();
  }

  // ---- mean and sigma vs centrality per layer set, with lower panels
  for (int l = 0; l < 4; ++l)
  {
    for (int q = 0; q < 2; ++q)
    {
      TPad *top, *bot;
      pads(c, top, bot);
      top->cd();
      const double ymax = q ? (l == 0 ? 12 : (l == 1 ? 8 : (l == 2 ? 1.5 : 4))) : (l == 0 ? 0.6 : (l == 1 ? 0.5 : (l == 2 ? 0.1 : 0.3)));
      frame_top(Form("ft_%d_%d", l, q), q ? "#sigma(#deltap_{T}) (GeV)" : "#LT#deltap_{T}#GT (GeV)", 0, 90, q ? 0 : -ymax, ymax);
      if (!q)
      {
        TLine z(0, 0, 90, 0);
        z.SetLineStyle(2);
        z.DrawClone();
      }
      auto *lg = legend(0.62, q ? 0.62 : 0.70, 0.94, 0.91, 1 / kTopFrac);
      TGraphErrors *g[2];
      for (int m = 0; m < 2; ++m)
      {
        g[m] = cent_stat(h2(ref, Form("h2_dpt_%s_%s", kMeth[m], kLay[l])), q, (m - 0.5) * 0.6);
        style(g[m], kMCol[m], kMMk[m]);
        g[m]->Draw("p same");
        lg->AddEntry(g[m], kMethLab[m], "p");
      }
      if (q)
      {
        auto *gt = cent_stat(h2(ref, Form("h2_hij_%s", kLay[l])), 1, 0);
        style(gt, kGray + 2, 24);
        gt->Draw("p same");
        lg->AddEntry(gt, "true UE fluctuation", "p");
      }
      lg->Draw();
      header(0.20, 0.86, Form("random cones R = 0.4, %s", kLayLab[l]), "PYTHIA min. bias; #deltap_{T} = UE_{true} - UE_{estimated}", 1 / kTopFrac);
      bot->cd();
      frame_bot(Form("fb_%d_%d", l, q), "centrality (%)", q ? "#rho / iterative" : "#rho - iterative", 0, 90, q ? 0.9 : -0.5 * ymax, q ? 1.15 : 0.5 * ymax);
      TLine ref1(0, q ? 1 : 0, 90, q ? 1 : 0);
      ref1.SetLineStyle(2);
      ref1.DrawClone();
      auto *gr = combine(g[1], g[0], q);
      style(gr, kBlack, 20);
      gr->Draw("p same");
      page();
    }
  }

  // ---- standard vs PYTHIA-corrected definition (all layers)
  for (int q = 0; q < 2; ++q)
  {
    frame(Form("fr_def_%d", q), "centrality (%)", q ? "#sigma(#deltap_{T}) (GeV)" : "#LT#deltap_{T}#GT (GeV)", 0, 90, q ? 0 : -0.6, q ? 12 : 0.6);
    if (!q)
    {
      TLine z(0, 0, 90, 0);
      z.SetLineStyle(2);
      z.DrawClone();
    }
    auto *lg = legend(0.64, 0.66, 0.94, 0.91);
    for (int m = 0; m < 2; ++m)
    {
      auto *ga = cent_stat(h2(ref, Form("h2_dpt_%s_all", kMeth[m])), q, (m - 0.5) * 0.6);
      auto *gb = cent_stat(h2(ref, Form("h2_dptx_%s_all", kMeth[m])), q, (m - 0.5) * 0.6 + 0.3);
      style(ga, kMCol[m], kMMk[m]);
      style(gb, kMCol[m], kMMk[m] + 4);
      ga->Draw("p same");
      gb->Draw("p same");
      lg->AddEntry(ga, Form("%s, true - est. UE", m ? "#rho" : "iterative"), "p");
      lg->AddEntry(gb, Form("%s, standard", m ? "#rho" : "iterative"), "p");
    }
    lg->Draw();
    header(0.20, 0.88, "random cones R = 0.4, all layers", "standard: subtracted E_{T}, cones > 0.8 from jets");
    page();
  }

  // ---- per jet sample: <dpT> and sigma vs centrality (corrected definition, all layers)
  fprintf(out, "==== per sample, all layers, corrected dpT: <dpT> / sigma at 0-10 %% and 30-50 %% [GeV]\n");
  for (int m = 0; m < 2; ++m)
  {
    for (int q = 0; q < 2; ++q)
    {
      frame(Form("fr_s_%d_%d", m, q), "centrality (%)", q ? "#sigma(#deltap_{T}) (GeV)" : "#LT#deltap_{T}#GT (GeV)", 0, 90, q ? 0 : -1.6, q ? 12 : 1.6);
      if (!q)
      {
        TLine z(0, 0, 90, 0);
        z.SetLineStyle(2);
        z.DrawClone();
      }
      // <dpT>: 4-column strip between the header and the zero line
      auto *lg = q ? legend(0.70, 0.50, 0.94, 0.91) : legend(0.20, 0.60, 0.94, 0.72);
      if (!q) lg->SetNColumns(4);
      for (int s = 0; s < kNS; ++s)
      {
        auto *g = cent_stat(h2(f[s], Form("h2_dpt_%s_all", kMeth[m])), q, (s - 3) * 0.25);
        style(g, kSCol[s], kSMk[s]);
        g->Draw("p same");
        lg->AddEntry(g, kSLab[s], "p");
        if (q == 0)
        {
          auto *h = h2(f[s], Form("h2_dpt_%s_all", kMeth[m]));
          if (h)
          {
            auto *p0 = h->ProjectionY("_s0", 1, 2);
            auto *p1 = h->ProjectionY("_s1", 7, 10);
            fprintf(out, "%-8s %-20s  0-10%%: %+.3f / %.3f   30-50%%: %+.3f / %.3f\n", kSamples[s], kMeth[m], p0->GetMean(), p0->GetRMS(), p1->GetMean(), p1->GetRMS());
            delete p0;
            delete p1;
          }
        }
      }
      lg->Draw();
      header(0.20, 0.88, Form("random cones R = 0.4, %s, all layers", kMethLab[m]), "#deltap_{T} = UE_{true} - UE_{estimated}, every cone");
      page();
    }
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("rc_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
