// Plots of the flow-estimation study (flow_ana.C) in the sPHENIX style, MB HIJING and the stitched Jet sample.
//
//   root -l -b -q 'flow_plot.C+("<mb.root>", "<jets.root>", "<out.pdf>")'
//
// One plot per page:
//   1  v2 wrt Psi2^RP vs the HIJING truth at the calorimeter faces (E_T- and count-weighted): per method and sample,
//      CaloFlow per layer, mean and RMS of v2_reco - v2_truth^ET, response at 20-40 %, jets: vs leading truth-jet pT
//   2  failures: flagged fraction, |v2| > 0.5 fraction, v2 distributions (central and peripheral), strips used,
//      failure vs number of 2nd-iteration seeds
//   3  event planes: resolution <cos 2(Psi - Psi2^RP)> vs centrality (MB, jets), Psi - Psi2^RP distributions, jets: vs
//      leading truth-jet pT; v2 wrt the calo and sEPD planes, raw and divided by the resolution, vs the truth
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
#include <TProfile.h>
#include <TProfile2D.h>
#include <TROOT.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace flplot
{
  const char *kSampleLab[2] = {"HIJING, 0-20 fm", "PYTHIA8 dijets embedded in HIJING"};
  struct Meth
  {
    const char *name, *label;
    int col, mk;
  };
  const std::vector<Meth> kMeth = {{"iter", "Iterative (calo strips, #Psi_{2}^{RP})", kAzure + 2, 20},
                                   {"cf", "CaloFlow, all layers", kGreen + 2, 33},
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
    s->SetLegendTextSize(0.034);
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
  // points of h (bins with entries), x shifted by dx
  TGraphErrors *graph(TH1 *h, double dx, int col, int mk, double xmin = -1e9, double xmax = 1e9)
  {
    auto *g = new TGraphErrors();
    auto *p = dynamic_cast<TProfile *>(h);
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double x = h->GetXaxis()->GetBinCenter(b);
      if (x < xmin || x > xmax || (p ? p->GetBinEntries(b) <= 0 : (h->GetBinContent(b) == 0 && h->GetBinError(b) == 0)))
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
  // truth curve as a line
  TGraph *line(TProfile *p, int col, int style)
  {
    auto *g = new TGraph();
    for (int b = 1; b <= p->GetNbinsX(); ++b)
    {
      if (p->GetBinEntries(b) > 0 && p->GetXaxis()->GetBinCenter(b) < 80)
      {
        g->SetPoint(g->GetN(), p->GetXaxis()->GetBinCenter(b), p->GetBinContent(b));
      }
    }
    g->SetLineColor(col);
    g->SetLineStyle(style);
    g->SetLineWidth(3);
    return g;
  }
  // mean and RMS of h2 (x = value) per centrality bin, rebinned
  void mean_rms(TH2D *h, TH1D *&mean, TH1D *&rms, const char *tag, int reb = 2)
  {
    mean = new TH1D(Form("%s_mean", tag), "", h->GetNbinsY() / reb, 0, 100);
    rms = new TH1D(Form("%s_rms", tag), "", h->GetNbinsY() / reb, 0, 100);
    for (int b = 1; b <= mean->GetNbinsX(); ++b)
    {
      TH1D *p = h->ProjectionX(Form("%s_%d", tag, b), ((b - 1) * reb) + 1, b * reb);
      if (p->GetEffectiveEntries() > 2)
      {
        mean->SetBinContent(b, p->GetMean());
        mean->SetBinError(b, p->GetMeanError());
        rms->SetBinContent(b, p->GetRMS());
        rms->SetBinError(b, p->GetRMSError());
      }
      delete p;
    }
  }
}  // namespace flplot

void flow_plot(const char *mbfile, const char *jetfile, const char *outpdf)
{
  using namespace flplot;
  set_sphenix_style();
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto P = [&](int s, const std::string &n) { return dynamic_cast<TProfile *>(F[s]->Get(n.c_str())); };
  auto H2 = [&](int s, const std::string &n) { return dynamic_cast<TH2D *>(F[s]->Get(n.c_str())); };
  auto rebin2 = [](TProfile *p, const char *name)
  {
    auto *q = dynamic_cast<TProfile *>(p->Clone(name));
    q->Rebin(2);
    return q;
  };

  // ======== part 1: v2 wrt Psi2^RP vs truth
  fprintf(out, "==== part 1: <v2> wrt Psi2^RP; centrality 0-10 / 10-20 / 20-30 / 30-40 / 40-50 / 50-60 / 60-70 / 70-80 %%\n");
  for (int s = 0; s < 2; ++s)
  {
    frame(Form("fr1_%d", s), "centrality (%)", "#LTv_{2}#GT wrt #Psi_{2}^{RP}", 0, 80, 0, 0.16);
    auto *lg = leg(0.52, 0.62, 0.93, 0.93);
    TProfile *tET = rebin2(P(s, "p1_tET_cf"), Form("tET%d", s));
    TProfile *tN = rebin2(P(s, "p1_tN_cf"), Form("tN%d", s));
    auto *gE = line(tET, kBlack, 1);
    auto *gN = line(tN, kGray + 1, 2);
    gE->Draw("l same");
    gN->Draw("l same");
    lg->AddEntry(gE, "HIJING truth, E_{T}-weighted", "l");
    lg->AddEntry(gN, "HIJING truth, count-weighted", "l");
    auto prt = [&](const char *name, TProfile *p)
    {
      fprintf(out, "%-5s %-24s:", s ? "jets" : "MB", name);
      for (int b = 1; b <= 8; ++b)
      {
        fprintf(out, " %.4f", p->GetBinContent(b));
      }
      fprintf(out, "\n");
    };
    prt("truth E_T (all layers)", tET);
    prt("truth N (all layers)", tN);
    for (size_t k = 0; k < kMeth.size(); ++k)
    {
      TProfile *r = rebin2(P(s, Form("p1_reco_%s", kMeth[k].name)), Form("r1_%d_%zu", s, k));
      auto *g = graph(r, 0.8 * (k - 1.5), kMeth[k].col, kMeth[k].mk, 0, 80);
      g->Draw("p same");
      lg->AddEntry(g, kMeth[k].label, "p");
      prt(kMeth[k].name, r);
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[s], "v_{2} wrt the true reaction plane", "truth: calorimeter faces, layer-E_{T} weighted");
    c->Print(outpdf);
  }
  // CaloFlow per layer vs its face (MB)
  {
    frame("fr1L", "centrality (%)", "#LTv_{2}#GT wrt #Psi_{2}^{RP}", 0, 80, 0, 0.16);
    auto *lg = leg(0.52, 0.62, 0.93, 0.93);
    const char *ln[3] = {"EMCal", "Inner HCal", "Outer HCal"};
    const int lc[3] = {kRed + 1, kAzure + 2, kGreen + 2};
    const int lm[3] = {20, 21, 33};
    for (int l = 0; l < 3; ++l)
    {
      TProfile *tE = rebin2(P(0, Form("p1_tET_cfL%d", l)), Form("tEL%d", l));
      TProfile *tN = rebin2(P(0, Form("p1_tN_cfL%d", l)), Form("tNL%d", l));
      TProfile *r = rebin2(P(0, Form("p1_reco_cfL%d", l)), Form("rL%d", l));
      auto *gE = line(tE, lc[l], 1);
      auto *gN = line(tN, lc[l], 2);
      gE->Draw("l same");
      gN->Draw("l same");
      auto *g = graph(r, 0.8 * (l - 1), lc[l], lm[l], 0, 80);
      g->Draw("p same");
      lg->AddEntry(g, Form("%s: CaloFlow (points), truth E_{T} / N", ln[l]), "p");
      fprintf(out, "MB    CaloFlow %-10s reco / truth E_T / truth N:", ln[l]);
      for (int b = 1; b <= 8; ++b)
      {
        fprintf(out, " %.4f/%.4f/%.4f", r->GetBinContent(b), tE->GetBinContent(b), tN->GetBinContent(b));
      }
      fprintf(out, "\n");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[0], "per layer, truth at the layer's face", "solid: E_{T}-weighted, dashed: count-weighted");
    c->Print(outpdf);
  }
  // residual mean and RMS
  for (int page = 0; page < 2; ++page)
  {
    frame(Form("fr1r%d", page), "centrality (%)", page ? "RMS of v_{2}^{reco} - v_{2}^{truth, E_{T}}" : "#LTv_{2}^{reco} - v_{2}^{truth, E_{T}}#GT", 0, 80, page ? 0 : -0.1, page ? 0.25 : 0.08);
    if (page == 0)
    {
      TLine z(0, 0, 100, 0);
      z.SetLineStyle(2);
      z.DrawClone();
    }
    auto *lg = leg(0.52, 0.66, 0.93, 0.93);
    fprintf(out, "==== %s of v2_reco - v2_truth^ET (MB / jets)\n", page ? "RMS" : "mean");
    for (size_t k = 0; k < kMeth.size(); ++k)
    {
      for (int s = 0; s < 2; ++s)
      {
        TH1D *mean = nullptr, *rms = nullptr;
        mean_rms(H2(s, Form("h2_res_%s", kMeth[k].name)), mean, rms, Form("res_%d_%zu_%d", page, k, s));
        TH1D *h = page ? rms : mean;
        auto *g = graph(h, 0.8 * (k - 1.5) + (s ? 0.3 : -0.3), kMeth[k].col, s ? (kMeth[k].mk == 33 ? 27 : kMeth[k].mk + 4) : kMeth[k].mk, 0, 80);
        g->Draw("p same");
        if (s == 0)
        {
          lg->AddEntry(g, kMeth[k].label, "p");
        }
        fprintf(out, "%-5s %-8s:", s ? "jets" : "MB", kMeth[k].name);
        for (int b = 1; b <= 8; ++b)
        {
          fprintf(out, " %+.4f", h->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
    }
    lg->Draw();
    header(0.20, 0.88, "filled: HIJING MB, open: PYTHIA8 + HIJING", "v_{2} wrt #Psi_{2}^{RP}, event by event", "failures excluded");
    c->Print(outpdf);
  }
  // response at 20-40 %
  {
    frame("fr1resp", "v_{2}^{truth, E_{T}} (calorimeter faces)", "#LTv_{2}^{reco}#GT", -0.05, 0.25, -0.05, 0.4);
    TLine d(-0.05, -0.05, 0.25, 0.25);
    d.SetLineStyle(2);
    d.DrawClone();
    auto *lg = leg(0.52, 0.70, 0.93, 0.93);
    fprintf(out, "==== response at 20-40%% (MB): slope / intercept of <v2_reco> vs v2_truth^ET in 0.02-0.15\n");
    for (size_t k = 0; k < kMeth.size(); ++k)
    {
      auto *p2 = dynamic_cast<TProfile2D *>(fm.Get(Form("p2_resp_%s", kMeth[k].name)));
      TProfile *px = p2->ProfileX(Form("resp%zu", k), p2->GetYaxis()->FindBin(20.1), p2->GetYaxis()->FindBin(39.9));
      auto *g = graph(px, 0.001 * (k - 1.5), kMeth[k].col, kMeth[k].mk);
      g->Draw("p same");
      lg->AddEntry(g, kMeth[k].label, "p");
      TF1 f(Form("lin%zu", k), "pol1", 0.02, 0.15);
      px->Fit(&f, "QN0R");
      fprintf(out, "%-8s slope %.3f intercept %+.4f\n", kMeth[k].name, f.GetParameter(1), f.GetParameter(0));
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[0], "20-40%, v_{2} wrt #Psi_{2}^{RP}");
    c->Print(outpdf);
  }
  // jets: residual vs leading truth pT, 0-10 % and 20-40 %
  for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {20, 40}})
  {
    frame(Form("fr1lead%d", c0), "leading truth jet p_{T} (GeV)", "#LTv_{2}^{reco} - v_{2}^{truth, E_{T}}#GT", 10, 60, -0.06, 0.08);
    TLine z(10, 0, 60, 0);
    z.SetLineStyle(2);
    z.DrawClone();
    auto *lg = leg(0.52, 0.66, 0.93, 0.93);
    fprintf(out, "==== jets %d-%d%%: v2_reco - v2_truth^ET vs leading truth pT (10-15 ... 55-60)\n", c0, c1);
    for (size_t k = 0; k < kMeth.size(); ++k)
    {
      auto *p2 = dynamic_cast<TProfile2D *>(fj.Get(Form("p2_reslead_%s", kMeth[k].name)));
      TProfile *px = p2->ProfileX(Form("rl%d%zu", c0, k), p2->GetYaxis()->FindBin(c0 + 0.1), p2->GetYaxis()->FindBin(c1 - 0.1));
      auto *g = graph(px, 0.4 * (k - 1.5), kMeth[k].col, kMeth[k].mk, 10, 60);
      g->Draw("p same");
      lg->AddEntry(g, kMeth[k].label, "p");
      fprintf(out, "%-8s", kMeth[k].name);
      for (int b = 3; b <= px->GetNbinsX(); ++b)
      {
        fprintf(out, " %+.4f", px->GetBinContent(b));
      }
      fprintf(out, "\n");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], Form("%d-%d%%, v_{2} wrt #Psi_{2}^{RP}", c0, c1));
    c->Print(outpdf);
  }

  // ======== part 2: failures and impossible values
  {
    struct FD
    {
      const char *name, *label;
      int col, mk;
    };
    const std::vector<FD> fd = {{"iter1", "Iterative, 1st iteration", kRed + 1, 21},
                                {"iter2", "Iterative, 2nd iteration (nominal)", kAzure + 2, 20},
                                {"iter", "Iterative, calo-plane twin", kViolet + 1, 22},
                                {"cf", "CaloFlow", kGreen + 2, 33},
                                {"cfnorej", "CaloFlow, no jet rejection", kOrange + 7, 27}};
    fprintf(out, "==== part 2: flagged flow failures, fraction vs centrality (5%% bins: 0-5, 5-10, ..., 95-100)\n");
    for (int s = 0; s < 2; ++s)
    {
      frame(Form("fr2f%d", s), "centrality (%)", "flow-failure fraction", 0, 100, 0, 1.6);
      auto *lg = leg(0.52, 0.66, 0.93, 0.93);
      for (size_t k = 0; k < fd.size(); ++k)
      {
        TProfile *p = P(s, Form("p1_fail_%s", fd[k].name));
        auto *g = graph(p, 0.5 * (k - 2.0), fd[k].col, fd[k].mk);
        g->Draw("p same");
        lg->AddEntry(g, fd[k].label, "p");
        fprintf(out, "%-5s %-8s:", s ? "jets" : "MB", fd[k].name);
        for (int b = 1; b <= 20; ++b)
        {
          fprintf(out, " %.3f", p->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[s], "flagged by the method (v_{2} set to 0)");
      c->Print(outpdf);
    }
    const std::vector<FD> qd = {{"iter1", "Iterative, 1st iteration", kRed + 1, 21},
                                {"iter2", "Iterative, 2nd iteration (nominal)", kAzure + 2, 20},
                                {"iterrp", "Iterative, wrt #Psi_{2}^{RP}", kViolet + 1, 22},
                                {"cf", "CaloFlow, all layers", kGreen + 2, 33},
                                {"cfL2", "CaloFlow, outer HCal", kOrange + 7, 27}};
    fprintf(out, "==== |v2| > 0.5 (not flagged), fraction vs centrality (5%% bins)\n");
    for (int s = 0; s < 2; ++s)
    {
      double hi = 0;
      for (const auto &q : qd)
      {
        hi = std::max(hi, P(s, Form("p1_big_%s", q.name))->GetMaximum());
      }
      frame(Form("fr2b%d", s), "centrality (%)", "fraction with |v_{2}| > 0.5", 0, 100, 0, std::max(0.02, hi * 1.8));
      auto *lg = leg(0.52, 0.66, 0.93, 0.93);
      for (size_t k = 0; k < qd.size(); ++k)
      {
        TProfile *p = P(s, Form("p1_big_%s", qd[k].name));
        auto *g = graph(p, 0.5 * (k - 2.0), qd[k].col, qd[k].mk);
        g->Draw("p same");
        lg->AddEntry(g, qd[k].label, "p");
        fprintf(out, "%-5s %-8s:", s ? "jets" : "MB", qd[k].name);
        for (int b = 1; b <= 20; ++b)
        {
          fprintf(out, " %.4f", p->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[s], "|v_{2}| > 0.5: 1 + 2v_{2} cos 2#Delta#phi < 0 somewhere", "events not flagged as failures");
      c->Print(outpdf);
    }
    fprintf(out, "==== non-finite v2 without the failure flag: max fraction over centrality (MB / jets)\n");
    for (const char *q : {"iter1", "iter2", "iter2c", "iterrp", "cf", "cfL0", "cfL1", "cfL2", "cfnorej", "truthEMC"})
    {
      fprintf(out, "%-8s %.4f / %.4f\n", q, P(0, Form("p1_nan_%s", q))->GetMaximum(), P(1, Form("p1_nan_%s", q))->GetMaximum());
    }
    // v2 distributions, MB, 0-10 % and 70-90 %
    for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {70, 90}})
    {
      c->SetLogy(1);
      auto *fr = frame(Form("fr2d%d", c0), "v_{2} (event by event)", "normalized counts", -1.5, 1.5, 1e-6, 10);
      (void) fr;
      auto *lg = leg(0.52, 0.66, 0.93, 0.93);
      std::vector<std::pair<const char *, const char *>> dq = {{"iter1", "Iterative, 1st iteration (#Psi_{2}^{sEPD})"},
                                                               {"iter2", "Iterative, 2nd iteration (#Psi_{2}^{sEPD})"},
                                                               {"iterrp", "Iterative, wrt #Psi_{2}^{RP}"},
                                                               {"cf", "CaloFlow, wrt #Psi_{2}^{RP}"},
                                                               {"truthEMC", "HIJING truth, EMCal face"}};
      const int dc[5] = {kRed + 1, kAzure + 2, kViolet + 1, kGreen + 2, kBlack};
      fprintf(out, "==== MB %d-%d%%: v2 distribution, fraction below -0.5 / above 0.5, RMS\n", c0, c1);
      for (size_t k = 0; k < dq.size(); ++k)
      {
        TH2D *h = H2(0, Form("h2_v2_%s", dq[k].first));
        TH1D *p = h->ProjectionX(Form("d%d%zu", c0, k), h->GetYaxis()->FindBin(c0 + 0.1), h->GetYaxis()->FindBin(c1 - 0.1));
        if (p->Integral() <= 0)
        {
          continue;
        }
        const double n = p->Integral(0, p->GetNbinsX() + 1);
        fprintf(out, "%-8s %.4f / %.4f, RMS %.3f\n", dq[k].first, p->Integral(0, p->FindBin(-0.5001)) / n, p->Integral(p->FindBin(0.5001), p->GetNbinsX() + 1) / n, p->GetRMS());
        p->Scale(1. / (n * p->GetBinWidth(1)));
        p->Rebin(4);
        p->Scale(0.25);
        p->SetLineColor(dc[k]);
        p->SetLineWidth(2);
        p->Draw("hist same");
        lg->AddEntry(p, dq[k].second, "l");
      }
      lg->Draw();
      header(0.20, 0.88, kSampleLab[0], Form("%d-%d%%", c0, c1), "flagged failures left out");
      c->Print(outpdf);
      c->SetLogy(0);
    }
    // strips used, 0-10 %
    {
      frame("fr2s", "#eta strips used for the flow fit", "fraction of events", -0.5, 24.5, 0, 0.6);
      auto *lg = leg(0.52, 0.74, 0.93, 0.93);
      const char *sn[2] = {"iter1", "iter2"};
      const int scol[2] = {kRed + 1, kAzure + 2};
      for (int k = 0; k < 2; ++k)
      {
        for (int s = 0; s < 2; ++s)
        {
          TH2D *h = H2(s, Form("h2_nstrips_%s", sn[k]));
          TH1D *p = h->ProjectionX(Form("st%d%d", k, s), 1, 2);
          if (p->Integral() <= 0)
          {
            continue;
          }
          p->Scale(1. / p->Integral());
          p->SetLineColor(scol[k]);
          p->SetLineStyle(s ? 2 : 1);
          p->SetLineWidth(3);
          p->Draw("hist same");
          lg->AddEntry(p, Form("%s iteration, %s", k ? "2nd" : "1st", s ? "PYTHIA8 + HIJING" : "HIJING MB"), "l");
          fprintf(out, "strips %s %s 0-10%%: fraction with 0 strips %.3f, mean %.1f\n", sn[k], s ? "jets" : "MB", p->GetBinContent(1), p->GetMean());
        }
      }
      lg->Draw();
      header(0.20, 0.88, "0-10%", "24 strips; a seed removes its strip #pm 4");
      c->Print(outpdf);
    }
    // failure vs number of 2nd-iteration seeds
    {
      frame("fr2n", "2nd-iteration seeds", "nominal flow-failure fraction", -0.5, 10.5, 0, 1.6);
      auto *lg = leg(0.52, 0.74, 0.93, 0.93);
      for (int s = 0; s < 2; ++s)
      {
        auto *p2 = dynamic_cast<TProfile2D *>(F[s]->Get("p2_failseed"));
        TProfile *px = p2->ProfileX(Form("fs%d", s), 1, p2->GetNbinsY());
        auto *g = graph(px, s ? 0.1 : -0.1, s ? kRed + 1 : kBlack, s ? 25 : 20);
        g->Draw("p same");
        lg->AddEntry(g, kSampleLab[s], "p");
        fprintf(out, "nominal failure vs n seeds (0..10) %s:", s ? "jets" : "MB");
        for (int b = 1; b <= px->GetNbinsX(); ++b)
        {
          fprintf(out, " %.3f", px->GetBinContent(b));
        }
        fprintf(out, "\n");
      }
      lg->Draw();
      header(0.20, 0.88, "all centralities", "iterative, 2nd iteration");
      c->Print(outpdf);
    }
  }

  // ======== part 3: event planes
  struct PD
  {
    const char *name, *label;
    int col, mk;
  };
  const std::vector<PD> pd = {{"part", "HIJING particle plane, EMCal face (E_{T})", kBlack, 24},
                              {"iter", "Iterative calo plane (strips)", kAzure + 2, 20},
                              {"cf", "CaloFlow calo plane", kGreen + 2, 33},
                              {"cfnorej", "CaloFlow, no jet rejection", kOrange + 7, 27},
                              {"sepd", "sEPD (N+S)", kRed + 1, 21}};
  fprintf(out, "==== part 3: resolution <cos 2(Psi - Psi2^RP)>, centrality 10%% bins 0-10 ... 70-80\n");
  for (int s = 0; s < 2; ++s)
  {
    frame(Form("fr3%d", s), "centrality (%)", "#LTcos 2(#Psi_{2} - #Psi_{2}^{RP})#GT", 0, 80, 0, 1.6);
    auto *lg = leg(0.52, 0.66, 0.93, 0.93);
    for (size_t k = 0; k < pd.size(); ++k)
    {
      TProfile *p = rebin2(P(s, Form("p1_cos_%s", pd[k].name)), Form("cos%d%zu", s, k));
      auto *g = graph(p, 0.8 * (k - 2.0), pd[k].col, pd[k].mk, 0, 80);
      g->Draw("p same");
      lg->AddEntry(g, pd[k].label, "p");
      fprintf(out, "%-5s %-8s:", s ? "jets" : "MB", pd[k].name);
      for (int b = 1; b <= 8; ++b)
      {
        fprintf(out, " %.3f", p->GetBinContent(b));
      }
      fprintf(out, "\n");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[s], "resolution wrt #Psi_{2}^{RP}");
    c->Print(outpdf);
  }
  for (const auto &[c0, c1] : std::vector<std::pair<int, int>>{{0, 10}, {20, 40}})
  {
    frame(Form("fr3d%d", c0), "#Psi_{2} - #Psi_{2}^{RP}", "normalized counts", -M_PI / 2, M_PI / 2, 0, 2.2);
    auto *lg = leg(0.52, 0.66, 0.93, 0.93);
    for (size_t k = 0; k < pd.size(); ++k)
    {
      TH2D *h = H2(0, Form("h2_dpsi_%s", pd[k].name));
      TH1D *p = h->ProjectionX(Form("dp%d%zu", c0, k), h->GetYaxis()->FindBin(c0 + 0.1), h->GetYaxis()->FindBin(c1 - 0.1));
      if (p->Integral() <= 0)
      {
        continue;
      }
      p->Rebin(3);
      p->Scale(1. / (p->Integral() * p->GetBinWidth(1)));
      p->SetLineColor(pd[k].col);
      p->SetLineWidth(3);
      p->Draw("hist same");
      lg->AddEntry(p, pd[k].label, "l");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[0], Form("%d-%d%%", c0, c1));
    c->Print(outpdf);
  }
  {
    frame("fr3lead", "leading truth jet p_{T} (GeV)", "#LTcos 2(#Psi_{2} - #Psi_{2}^{RP})#GT", 10, 60, 0, 1.4);
    auto *lg = leg(0.52, 0.66, 0.93, 0.93);
    fprintf(out, "==== jets 20-40%%: resolution vs leading truth pT (10-15 ... 55-60)\n");
    for (size_t k = 0; k < pd.size(); ++k)
    {
      auto *p2 = dynamic_cast<TProfile2D *>(fj.Get(Form("p2_coslead_%s", pd[k].name)));
      TProfile *px = p2->ProfileX(Form("cl%zu", k), p2->GetYaxis()->FindBin(20.1), p2->GetYaxis()->FindBin(39.9));
      auto *g = graph(px, 0.4 * (k - 2.0), pd[k].col, pd[k].mk, 10, 60);
      g->Draw("p same");
      lg->AddEntry(g, pd[k].label, "p");
      fprintf(out, "%-8s", pd[k].name);
      for (int b = 3; b <= px->GetNbinsX(); ++b)
      {
        fprintf(out, " %.3f", px->GetBinContent(b));
      }
      fprintf(out, "\n");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[1], "20-40%");
    c->Print(outpdf);
  }
  // v2 wrt the calo and sEPD planes, raw and divided by the resolution, vs truth (MB): one page per plane
  fprintf(out, "==== MB: v2 wrt the calo / sEPD planes, raw and / true resolution (10%% bins)\n");
  for (int plane = 0; plane < 2; ++plane)
  {
    frame(Form("fr3v%d", plane), "centrality (%)", "#LTv_{2}#GT", 0, 80, 0, plane ? 0.16 : 0.25);
    auto *lg = leg(0.50, 0.62, 0.93, 0.93);
    TProfile *tET = rebin2(P(0, "p1_tET_cf"), Form("tET3%d", plane));
    TProfile *tN = rebin2(P(0, "p1_tN_cf"), Form("tN3%d", plane));
    auto *gE = line(tET, kBlack, 1);
    auto *gN = line(tN, kGray + 1, 2);
    gE->Draw("l same");
    gN->Draw("l same");
    lg->AddEntry(gE, "HIJING truth, E_{T}-weighted", "l");
    lg->AddEntry(gN, "HIJING truth, count-weighted", "l");
    const char *cn[2] = {"iter", "cf"};
    const char *cl[2] = {"Iterative", "CaloFlow"};
    const int ccol[2] = {kAzure + 2, kGreen + 2};
    for (int k = 0; k < 2; ++k)
    {
      TProfile *v = rebin2(P(0, Form(plane ? "p1_v2sepd_%s" : "p1_v2calo_%s", cn[k])), Form("v3_%d_%d", plane, k));
      TProfile *r = rebin2(P(0, plane ? "p1_cos_sepd" : Form("p1_cos_%s", cn[k])), Form("r3_%d_%d", plane, k));
      TH1D *vc = v->ProjectionX(Form("v3c_%d_%d", plane, k));
      vc->Divide(r->ProjectionX(Form("r3x_%d_%d", plane, k)));
      auto *g1 = graph(v, -0.9 + k * 0.6, ccol[k], k ? 27 : 24, 0, 80);
      auto *g2 = graph(vc, -0.6 + k * 0.6, ccol[k], k ? 33 : 20, 0, 80);
      g1->Draw("p same");
      g2->Draw("p same");
      lg->AddEntry(g1, Form(plane ? "%s: v_{2}(#Psi_{sEPD})" : "%s: v_{2}(#Psi_{calo}) = |q_{2}|", cl[k]), "p");
      lg->AddEntry(g2, Form(plane ? "%s: v_{2}(#Psi_{sEPD}) / R_{sEPD}" : "%s: |q_{2}| / R_{calo}", cl[k]), "p");
      fprintf(out, "%-8s %s raw:", cn[k], plane ? "sEPD" : "calo");
      for (int b = 1; b <= 8; ++b)
      {
        fprintf(out, " %.4f", v->GetBinContent(b));
      }
      fprintf(out, "\n%-8s %s / R:", cn[k], plane ? "sEPD" : "calo");
      for (int b = 1; b <= 8; ++b)
      {
        fprintf(out, " %.4f", vc->GetBinContent(b));
      }
      fprintf(out, "\n");
    }
    lg->Draw();
    header(0.20, 0.88, kSampleLab[0], plane ? "sEPD (N+S) plane" : "calorimeter's own plane (autocorrelated)", "R = #LTcos 2(#Psi - #Psi_{2}^{RP})#GT (true resolution)");
    c->Print(outpdf);
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("flow_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
