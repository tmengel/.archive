// Summary of the CaloFlow performance analysis (tools/caloflow_ana.cc, merged per sample).
//
//   root -l -b -q 'tools/caloflow_ana_summary.C("<dir with HISTS_CALOFLOW_ANA_<sample>.root>", "<out base>")'
//
// Writes <out base>.pdf and <out base>.txt. Missing samples are skipped.
//
// Pages
//   1  events, input completeness, Psi2-mode cross-check
//   2  truth v2 (vertex, at the EMCal radius, input) and calorimeter v2 (ALL, wrt Psi_2), MB
//   3  calorimeter / truth v2 per layer and instance, every sample
//   4  event-plane resolution: sEPD, calorimeter own plane per layer; sEPD-corrected v2 / truth
//   5  non-flow left by the masking: |v2(embedded) - v2(MB)| for the same HIJING event, and bias
//   6  same vs leading truth jet pT
//   7  masking efficiency: leading truth jet inside a mask vs pT, per instance and sample
//   8  masking cost and purity: HIJING E_T masked, internal regions per event, regions on a truth jet
//   9  algorithm health: failure, convergence, iterations; MB masking bias v2 - v2(no rejection)
//  10  is a negative / > 0.5 v2 physical? per-event v2 of truth and calorimeter, fraction < 0 and |q2| > 0.5
//  11  v2 residuals: v2(calo, wrt Psi_2) - v2(truth), mean and RMS per layer
//  12  Psi2 residuals: calo vs truth plane, vs the particles' own plane, sEPD vs truth plane
//  13  masking, more: subleading jet, distance to the nearest region, region pointing and E_T, purity vs
//      significance, unmatched regions, |dv2| with the leading jet found / missed, embedded E_T vs jet pT
//  14  data vs simulation (MB): v2 wrt sEPD, Psi2(calo) - Psi2(sEPD), sEPD S-N, regions, failures
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TPaveText.h>
#include <TProfile.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

namespace
{
  const std::vector<std::string> kSamples = {"mb", "jet10", "jet20", "jet30"};
  const std::vector<std::string> kData = {"data54912"};  // shown on the events page and the data-vs-sim page
  const std::vector<std::string> kInst = {"CaloFlow", "CaloFlow_NoRej", "CaloFlow_Iter", "CaloFlow_Truth"};
  const std::map<std::string, std::string> kLabel = {
      {"CaloFlow", "internal rejection"}, {"CaloFlow_NoRej", "no rejection"},
      {"CaloFlow_Iter", "iterative seeds (strips)"}, {"CaloFlow_Truth", "truth jets (oracle)"}};
  const std::map<std::string, int> kColor = {
      {"CaloFlow", kRed + 1}, {"CaloFlow_NoRej", kGray + 2}, {"CaloFlow_Iter", kBlue + 1}, {"CaloFlow_Truth", kGreen + 2}};
  const std::vector<std::pair<int, int>> kCentCls = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const char *kSlot[4] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
  const int kSlotColor[4] = {kRed + 1, kOrange + 1, kBlue + 1, kBlack};

  std::map<std::string, TFile *> F;

  template <class T>
  T *get(const std::string &s, const std::string &name)
  {
    auto it = F.find(s);
    if (it == F.end() || !it->second) return nullptr;
    return dynamic_cast<T *>(it->second->Get(name.c_str()));
  }

  // entries-weighted mean of a profile over [lo, hi) centrality
  double pmean(TProfile *p, int lo, int hi, double *err = nullptr)
  {
    if (!p) return NAN;
    double sw = 0, s = 0, e2 = 0;
    for (int b = 1; b <= p->GetNbinsX(); ++b)
    {
      const double c = p->GetBinCenter(b);
      if (c < lo || c >= hi) continue;
      const double n = p->GetBinEntries(b);
      if (n <= 0) continue;
      sw += n;
      s += n * p->GetBinContent(b);
      e2 += n * n * p->GetBinError(b) * p->GetBinError(b);
    }
    if (err) *err = sw > 0 ? std::sqrt(e2) / sw : NAN;
    return sw > 0 ? s / sw : NAN;
  }

  // fraction covered = cov / all, projected over a centrality range and pT above ptmin
  double frac2(TH2D *cov, TH2D *all, int clo, int chi, double ptmin)
  {
    if (!cov || !all) return NAN;
    const int y1 = all->GetYaxis()->FindBin(clo + 0.5), y2 = all->GetYaxis()->FindBin(chi - 0.5);
    const int x1 = all->GetXaxis()->FindBin(ptmin + 1e-3);
    const double a = all->Integral(x1, all->GetNbinsX() + 1, y1, y2);
    return a > 0 ? cov->Integral(x1, cov->GetNbinsX() + 1, y1, y2) / a : NAN;
  }

  TH1D *eff_vs_pt(TH2D *cov, TH2D *all, int clo, int chi, const std::string &name)
  {
    if (!cov || !all) return nullptr;
    const int y1 = all->GetYaxis()->FindBin(clo + 0.5), y2 = all->GetYaxis()->FindBin(chi - 0.5);
    TH1D *a = all->ProjectionX((name + "_a").c_str(), y1, y2);
    TH1D *c = cov->ProjectionX((name + "_c").c_str(), y1, y2);
    a->Rebin(2);
    c->Rebin(2);
    c->Divide(c, a, 1, 1, "B");
    c->SetName(name.c_str());
    return c;
  }

  TH1D *prof_ratio(TProfile *num, TProfile *den, const std::string &name)
  {
    if (!num || !den) return nullptr;
    TH1D *r = num->ProjectionX(name.c_str());
    TH1D *d = den->ProjectionX((name + "_d").c_str());
    r->Divide(d);
    return r;
  }

  // projection of a (value, centrality) TH2 over [lo, hi) %
  TH1D *cproj(TH2D *h, int lo, int hi, const std::string &name)
  {
    if (!h) return nullptr;
    return h->ProjectionX(name.c_str(), h->GetYaxis()->FindBin(lo + 0.5), h->GetYaxis()->FindBin(hi - 0.5));
  }
  // <cos 2 x> of a distribution of folded plane differences
  double mean_cos2(TH1D *h)
  {
    if (!h || h->Integral() <= 0) return NAN;
    double s = 0;
    for (int b = 1; b <= h->GetNbinsX(); ++b) s += h->GetBinContent(b) * std::cos(2 * h->GetBinCenter(b));
    return s / h->Integral();
  }
  // per centrality bin: mean (what = 0) or RMS (what = 1) of a (value, centrality) TH2
  TH1D *cstat(TH2D *h, int what, const std::string &name)
  {
    if (!h) return nullptr;
    TH1D *r = h->ProjectionY(name.c_str());
    r->Reset();
    for (int b = 1; b <= h->GetNbinsY(); ++b)
    {
      TH1D *p = h->ProjectionX((name + Form("_%d", b)).c_str(), b, b);
      if (p->GetEntries() > 10)
      {
        r->SetBinContent(b, what == 0 ? p->GetMean() : p->GetRMS());
        r->SetBinError(b, what == 0 ? p->GetMeanError() : p->GetRMSError());
      }
      delete p;
    }
    return r;
  }

  void style(TH1 *h, int color, int marker = 20)
  {
    if (!h) return;
    h->SetLineColor(color);
    h->SetMarkerColor(color);
    h->SetMarkerStyle(marker);
    h->SetMarkerSize(0.8);
    h->SetStats(false);
  }

  void frame(TH1 *h, const char *title, double lo, double hi)
  {
    h->SetTitle(title);
    h->SetMinimum(lo);
    h->SetMaximum(hi);
  }
}  // namespace

void caloflow_ana_summary(const char *indir, const char *outbase)
{
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.045);
  gStyle->SetLegendTextSize(0.032);
  gStyle->SetLegendBorderSize(0);
  gStyle->SetPaperSize(28, 20);  // same aspect as the canvas, so the plots fill the PDF page
  std::vector<std::string> all_samples = kSamples;
  all_samples.insert(all_samples.end(), kData.begin(), kData.end());
  for (const auto &s : all_samples)
  {
    const std::string f = std::string(indir) + "/HISTS_CALOFLOW_ANA_" + s + ".root";
    if (gSystem->AccessPathName(f.c_str())) continue;
    F[s] = TFile::Open(f.c_str());
  }
  if (F.empty())
  {
    printf("caloflow_ana_summary: no HISTS_CALOFLOW_ANA_<sample>.root in %s\n", indir);
    return;
  }
  const std::string pdf = std::string(outbase) + ".pdf";
  const std::string txt = std::string(outbase) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto both = [&](const char *line)
  {
    printf("%s", line);
    fprintf(out, "%s", line);
  };
  char buf[4096];

  TCanvas c("c", "c", 1400, 1000);
  c.Print((pdf + "[").c_str());

  // ---- page 1: bookkeeping
  {
    c.Clear();
    TPaveText pt(0.02, 0.02, 0.98, 0.98, "NDC");
    pt.SetTextAlign(12);
    pt.SetTextFont(82);
    pt.SetTextSize(0.018);
    pt.SetFillColor(0);
    pt.AddText("CaloFlow performance: events and checks");
    both("==== events and checks\n");
    for (const auto &[s, f] : F)
    {
      auto *ev = get<TH1D>(s, "h_events");
      auto *sg = get<TH1D>(s, "h_segments");
      auto *mc = get<TH1D>(s, "h_modecheck");
      snprintf(buf, sizeof(buf), "%-6s segments read %6.0f missing %3.0f (MB partner missing %3.0f) | events %9.0f selected %9.0f matched to MB %9.0f | "
                                 "stored v2 vs recomputed: sepd %.0f agree %.0f differ, calo %.0f agree %.0f differ\n",
               s.c_str(), sg->GetBinContent(1), sg->GetBinContent(2), sg->GetBinContent(3), ev->GetBinContent(1), ev->GetBinContent(4), ev->GetBinContent(5),
               mc->GetBinContent(1), mc->GetBinContent(2), mc->GetBinContent(4), mc->GetBinContent(5));
      both(buf);
      pt.AddText(buf);
    }
    pt.AddText("selection: MB flag, |z_{vtx}| < 60 cm; centrality from the MBD");
    pt.Draw();
    c.Print(pdf.c_str());
  }

  // ---- page 2: truth vs calo v2, MB
  const std::string ref = F.count("mb") ? "mb" : F.begin()->first;
  {
    c.Clear();
    c.Divide(2, 1);
    c.cd(1);
    auto *t = get<TProfile>(ref, "p_truth_v2");
    auto *te = get<TProfile>(ref, "p_truth_v2_emcal");
    auto *tm = get<TProfile>(ref, "p_truth_v2_model");
    TH1D *ht = t->ProjectionX("pg2_t");
    frame(ht, Form("%s: v2 wrt #Psi_{2};centrality (%%);v2", ref.c_str()), 0, 0.14);
    style(ht, kBlack, 20);
    ht->Draw("E1");
    TH1D *he = te->ProjectionX("pg2_te");
    style(he, kBlack, 24);
    he->Draw("E1 same");
    TH1D *hm = tm->ProjectionX("pg2_tm");
    style(hm, kGray + 1, 25);
    hm->Draw("hist P same");
    TLegend l(0.12, 0.6, 0.6, 0.88);
    l.AddEntry(ht, "truth HIJING, E_{T}-weighted", "p");
    l.AddEntry(he, "truth, charged #phi at EMCal radius", "p");
    l.AddEntry(hm, "afterburner input", "p");
    std::vector<TH1D *> keep;
    for (const auto &i : kInst)
    {
      auto *p = get<TProfile>(ref, i + "_p_v2_rp_ALL");
      if (!p) continue;
      TH1D *h = p->ProjectionX(("pg2_" + i).c_str());
      style(h, kColor.at(i), 21);
      h->Draw("E1 same");
      l.AddEntry(h, ("calo ALL, " + kLabel.at(i)).c_str(), "p");
      keep.push_back(h);
    }
    l.Draw();
    c.cd(2);
    // event-by-event correlation, CaloFlow, 10-30 %
    auto *h2 = get<TH2D>(ref, "CaloFlow_h2_v2_vs_truth_c1");
    if (h2)
    {
      h2->SetTitle(Form("%s CaloFlow 10-30%%: corr %.2f;truth v2;calo v2 ALL", ref.c_str(), h2->GetCorrelationFactor()));
      h2->Draw("colz");
      TLine d(-0.3, -0.3, 0.3, 0.3);
      d.SetLineStyle(2);
      d.Draw();
      c.Print(pdf.c_str());
    }
    else
    {
      c.Print(pdf.c_str());
    }
  }

  // ---- page 3: calo / truth per layer and instance
  both("\n==== calorimeter v2 (wrt Psi_2) / truth HIJING v2 (E_T)   [instance: CEMC HCALIN HCALOUT ALL]\n");
  {
    c.Clear();
    c.Divide(2, 2);
    int pad = 0;
    for (const auto &s : kSamples)
    {
      if (!F.count(s)) continue;
      c.cd(++pad);
      auto *t = get<TProfile>(s, "p_truth_v2");
      bool first = true;
      TLegend *l = new TLegend(0.5, 0.65, 0.88, 0.88);
      for (const auto &i : kInst)
      {
        for (int sl = 0; sl < 4; ++sl)
        {
          auto *p = get<TProfile>(s, i + "_p_v2_rp_" + kSlot[sl]);
          if (!p) continue;
          if (i != "CaloFlow" && sl != 3) continue;  // layers only for the main instance
          TH1D *r = prof_ratio(p, t, "pg3_" + s + i + kSlot[sl]);
          style(r, i == "CaloFlow" ? kSlotColor[sl] : kColor.at(i), i == "CaloFlow" ? 20 : 24);
          if (first)
          {
            frame(r, Form("%s: calo v2 / truth v2;centrality (%%);ratio", s.c_str()), 0, 1.2);
            r->Draw("E1");
            first = false;
          }
          else
          {
            r->Draw("E1 same");
          }
          l->AddEntry(r, (i == "CaloFlow" ? std::string(kSlot[sl]) + ", internal" : "ALL, " + kLabel.at(i)).c_str(), "p");
        }
        // table
        auto *pa = get<TProfile>(s, i + "_p_v2_rp_ALL");
        if (!pa) continue;
        snprintf(buf, sizeof(buf), "%-6s %-15s", s.c_str(), i.c_str());
        both(buf);
        for (const auto &[lo, hi] : kCentCls)
        {
          snprintf(buf, sizeof(buf), " | %2d-%2d%%:", lo, hi);
          both(buf);
          const double tr = pmean(t, lo, hi);
          for (int sl = 0; sl < 4; ++sl)
          {
            snprintf(buf, sizeof(buf), " %.2f", pmean(get<TProfile>(s, i + "_p_v2_rp_" + kSlot[sl]), lo, hi) / tr);
            both(buf);
          }
        }
        both("\n");
      }
      l->Draw();
    }
    c.Print(pdf.c_str());
    for (const auto &s : kSamples)
    {
      if (!F.count(s)) continue;
      snprintf(buf, sizeof(buf), "%-6s truth v2:", s.c_str());
      both(buf);
      for (const auto &[lo, hi] : kCentCls)
      {
        double e = 0;
        const double v = pmean(get<TProfile>(s, "p_truth_v2"), lo, hi, &e);
        snprintf(buf, sizeof(buf), " %d-%d%% %.4f+-%.4f (EMCal-radius %.4f)", lo, hi, v, e, pmean(get<TProfile>(s, "p_truth_v2_emcal"), lo, hi));
        both(buf);
      }
      both("\n");
    }
  }

  // ---- page 4: event-plane resolution
  both("\n==== event-plane resolution <cos 2(Psi - Psi_2)>   [sEPD | calo own plane CEMC HCALIN HCALOUT ALL], CaloFlow\n");
  {
    c.Clear();
    c.Divide(2, 1);
    c.cd(1);
    TH1D *hs = get<TProfile>(ref, "p_res_sepd")->ProjectionX("pg4_sepd");
    frame(hs, Form("%s: <cos 2(#Psi - #Psi_{2})>;centrality (%%);resolution", ref.c_str()), 0, 1);
    style(hs, kMagenta + 1, 29);
    hs->Draw("E1");
    TLegend l(0.55, 0.65, 0.88, 0.88);
    l.AddEntry(hs, "sEPD N+S", "p");
    for (int sl = 0; sl < 4; ++sl)
    {
      auto *p = get<TProfile>(ref, std::string("CaloFlow_p_res_self_") + kSlot[sl]);
      TH1D *h = p->ProjectionX(Form("pg4_self%d", sl));
      style(h, kSlotColor[sl], 20);
      h->Draw("E1 same");
      l.AddEntry(h, Form("calo %s (own plane)", kSlot[sl]), "p");
    }
    l.Draw();
    c.cd(2);
    // v2 wrt the sEPD plane, corrected by the (known) resolution, over truth
    TLegend *l2 = new TLegend(0.5, 0.7, 0.88, 0.88);
    bool first = true;
    for (const auto &s : kSamples)
    {
      if (!F.count(s)) continue;
      auto *v = get<TProfile>(s, "CaloFlow_p_v2_sepd_ALL");
      auto *res = get<TProfile>(s, "p_res_sepd");
      auto *t = get<TProfile>(s, "p_truth_v2");
      TH1D *h = v->ProjectionX(("pg4_" + s).c_str());
      h->Divide(res->ProjectionX(("pg4r_" + s).c_str()));
      h->Divide(t->ProjectionX(("pg4t_" + s).c_str()));
      style(h, s == "mb" ? kBlack : (s == "jet10" ? kBlue + 1 : (s == "jet20" ? kGreen + 2 : kRed + 1)), 20);
      if (first)
      {
        frame(h, "calo v2{sEPD} / R_{sEPD} / truth v2 (CaloFlow ALL);centrality (%);ratio", 0, 1.5);
        h->Draw("E1");
        first = false;
      }
      else
      {
        h->Draw("E1 same");
      }
      l2->AddEntry(h, s.c_str(), "p");
    }
    l2->Draw();
    c.Print(pdf.c_str());
    for (const auto &[lo, hi] : kCentCls)
    {
      snprintf(buf, sizeof(buf), "%-6s %2d-%2d%%: sEPD %.3f (S %.3f, N %.3f, S-N %.3f) | calo", ref.c_str(), lo, hi, pmean(get<TProfile>(ref, "p_res_sepd"), lo, hi),
               pmean(get<TProfile>(ref, "p_res_sepdS"), lo, hi), pmean(get<TProfile>(ref, "p_res_sepdN"), lo, hi), pmean(get<TProfile>(ref, "p_res_sepdSN"), lo, hi));
      both(buf);
      for (int sl = 0; sl < 4; ++sl)
      {
        snprintf(buf, sizeof(buf), " %.3f", pmean(get<TProfile>(ref, std::string("CaloFlow_p_res_self_") + kSlot[sl]), lo, hi));
        both(buf);
      }
      snprintf(buf, sizeof(buf), " (calo S-N %.3f)\n", pmean(get<TProfile>(ref, "CaloFlow_p_res_selfSN"), lo, hi));
      both(buf);
    }
  }

  // ---- page 5: non-flow left by the masking
  both("\n==== same HIJING event, v2(embedded) - v2(MB), ALL wrt Psi_2: mean / mean |.|   (CaloFlow_Truth vs MB CaloFlow)\n");
  {
    c.Clear();
    c.Divide(3, 2);
    int col = 0;
    for (const auto &s : {"jet10", "jet20", "jet30"})
    {
      if (!F.count(s)) continue;
      ++col;
      for (int row = 0; row < 2; ++row)
      {
        c.cd(col + 3 * row);
        TLegend *l = new TLegend(0.12, 0.62, 0.6, 0.88);
        bool first = true;
        for (const auto &i : kInst)
        {
          auto *p = get<TProfile>(s, i + (row == 0 ? "_p_absdv2_match" : "_p_dv2_match"));
          if (!p) continue;
          TH1D *h = p->ProjectionX(Form("pg5_%s_%s_%d", s, i.c_str(), row));
          style(h, kColor.at(i), 20);
          if (first)
          {
            frame(h, Form("%s: %s;centrality (%%);%s", s, row == 0 ? "<|v2_{emb} - v2_{MB}|>" : "<v2_{emb} - v2_{MB}>", row == 0 ? "<|#Delta v2|>" : "<#Delta v2>"),
                  row == 0 ? 0 : -0.06, row == 0 ? 0.3 : 0.03);
            h->Draw("E1");
            first = false;
          }
          else
          {
            h->Draw("E1 same");
          }
          l->AddEntry(h, kLabel.at(i).c_str(), "p");
        }
        if (row == 1)
        {
          auto *tr = get<TProfile>(s, "p_dv2_truth_emb");
          if (tr)
          {
            TH1D *h = tr->ProjectionX(Form("pg5_tr_%s", s));
            style(h, kBlack, 25);
            h->Draw("hist P same");
            l->AddEntry(h, "truth: HIJING+embedded - HIJING", "p");
          }
        }
        l->Draw();
      }
      for (const auto &i : kInst)
      {
        auto *pm = get<TProfile>(s, i + "_p_dv2_match");
        auto *pa = get<TProfile>(s, i + "_p_absdv2_match");
        if (!pm) continue;
        snprintf(buf, sizeof(buf), "%-6s %-15s", s, i.c_str());
        both(buf);
        for (const auto &[lo, hi] : kCentCls)
        {
          snprintf(buf, sizeof(buf), " | %2d-%2d%%: %+.4f / %.4f", lo, hi, pmean(pm, lo, hi), pmean(pa, lo, hi));
          both(buf);
        }
        both("\n");
      }
    }
    c.Print(pdf.c_str());
  }

  // ---- page 6: |dv2| vs leading truth jet
  {
    c.Clear();
    c.Divide(3, 1);
    int pad = 0;
    for (const auto &s : {"jet10", "jet20", "jet30"})
    {
      if (!F.count(s)) continue;
      c.cd(++pad);
      TLegend *l = new TLegend(0.12, 0.65, 0.6, 0.88);
      bool first = true;
      for (const auto &i : kInst)
      {
        auto *p = get<TProfile>(s, i + "_p_absdv2_match_lead");
        if (!p) continue;
        TH1D *h = p->ProjectionX(Form("pg6_%s_%s", s, i.c_str()));
        style(h, kColor.at(i), 20);
        if (first)
        {
          frame(h, Form("%s: <|#Delta v2|> vs leading truth jet;leading truth jet p_{T} (GeV);<|#Delta v2|>", s), 0, 0.3);
          h->Draw("E1");
          first = false;
        }
        else
        {
          h->Draw("E1 same");
        }
        l->AddEntry(h, kLabel.at(i).c_str(), "p");
      }
      l->Draw();
    }
    c.Print(pdf.c_str());
  }

  // ---- page 7: masking efficiency
  both("\n==== leading truth jet (|eta| < 0.7) inside a mask, pT > 20 GeV   [0-10 10-30 30-50 50-80 %]\n");
  {
    c.Clear();
    c.Divide(3, 2);
    int col = 0;
    for (const auto &s : {"jet10", "jet20", "jet30"})
    {
      if (!F.count(s)) continue;
      ++col;
      for (int row = 0; row < 2; ++row)
      {
        c.cd(col + 3 * row);
        const int clo = row == 0 ? 0 : 50, chi = row == 0 ? 10 : 80;
        TLegend *l = new TLegend(0.4, 0.15, 0.88, 0.4);
        bool first = true;
        for (const auto &i : kInst)
        {
          if (i == "CaloFlow_NoRej") continue;
          TH1D *e = eff_vs_pt(get<TH2D>(s, i + "_h2_lead_cov"), get<TH2D>(s, i + "_h2_lead_all"), clo, chi, Form("pg7_%s_%s_%d", s, i.c_str(), row));
          if (!e) continue;
          style(e, kColor.at(i), 20);
          if (first)
          {
            frame(e, Form("%s %d-%d%%: leading truth jet masked;truth p_{T} (GeV);efficiency", s, clo, chi), 0, 1.05);
            e->Draw("E1");
            first = false;
          }
          else
          {
            e->Draw("E1 same");
          }
          l->AddEntry(e, kLabel.at(i).c_str(), "p");
        }
        l->Draw();
      }
      for (const auto &i : kInst)
      {
        if (i == "CaloFlow_NoRej" || !get<TH2D>(s, i + "_h2_lead_all")) continue;
        snprintf(buf, sizeof(buf), "%-6s %-15s", s, i.c_str());
        both(buf);
        for (const auto &[lo, hi] : kCentCls)
        {
          snprintf(buf, sizeof(buf), " %.3f", frac2(get<TH2D>(s, i + "_h2_lead_cov"), get<TH2D>(s, i + "_h2_lead_all"), lo, hi, 20));
          both(buf);
        }
        snprintf(buf, sizeof(buf), "   | all truth jets > 10 GeV, 0-80%%: %.3f\n", frac2(get<TH2D>(s, i + "_h2_tjet_cov"), get<TH2D>(s, i + "_h2_tjet_all"), 0, 80, 10));
        both(buf);
      }
    }
    c.Print(pdf.c_str());
  }

  // ---- page 8: masking cost and purity
  both("\n==== masking cost and purity   [0-10 10-30 30-50 50-80 %]\n");
  {
    c.Clear();
    c.Divide(2, 2);
    const char *what[3] = {"_p_hij_et_masked", "_p_nreg_int", "_p_emb_et_masked"};
    const char *title[3] = {"HIJING truth E_{T} inside the masks;centrality (%);fraction",
                            "internal regions per event;centrality (%);regions",
                            "embedded truth E_{T} inside the masks;centrality (%);fraction"};
    for (int k = 0; k < 3; ++k)
    {
      c.cd(k + 1);
      TLegend *l = new TLegend(0.45, 0.65, 0.88, 0.88);
      bool first = true;
      for (const auto &s : kSamples)
      {
        if (!F.count(s) || (k == 2 && s == "mb")) continue;
        for (const auto &i : kInst)
        {
          if (i == "CaloFlow_NoRej" || (k == 1 && i != "CaloFlow")) continue;
          if (s != "jet30" && s != "mb" && i != "CaloFlow") continue;  // keep the pad readable
          auto *p = get<TProfile>(s, i + what[k]);
          if (!p) continue;
          TH1D *h = p->ProjectionX(Form("pg8_%d_%s_%s", k, s.c_str(), i.c_str()));
          style(h, kColor.at(i), s == "mb" ? 24 : (s == "jet10" ? 25 : (s == "jet20" ? 26 : 20)));
          if (first)
          {
            frame(h, title[k], 0, k == 1 ? 6 : 1);
            h->Draw("E1");
            first = false;
          }
          else
          {
            h->Draw("E1 same");
          }
          l->AddEntry(h, (s + ", " + kLabel.at(i)).c_str(), "p");
        }
      }
      l->Draw();
    }
    c.cd(4);
    // purity of internal regions: fraction on a truth jet, per sample
    TLegend *l = new TLegend(0.12, 0.65, 0.5, 0.88);
    bool first = true;
    for (const auto &s : {"jet10", "jet20", "jet30"})
    {
      if (!F.count(s)) continue;
      auto *m = get<TH2D>(s, "CaloFlow_h2_reg_match");
      auto *a = get<TH2D>(s, "CaloFlow_h2_reg_all");
      TH1D *hm = m->ProjectionY(Form("pg8m_%s", s));
      TH1D *ha = a->ProjectionY(Form("pg8a_%s", s));
      hm->Divide(hm, ha, 1, 1, "B");
      style(hm, std::string(s) == "jet10" ? kBlue + 1 : (std::string(s) == "jet20" ? kGreen + 2 : kRed + 1), 20);
      if (first)
      {
        frame(hm, "internal regions within 0.4 of a truth jet > 5 GeV;centrality (%);fraction", 0, 1.05);
        hm->Draw("E1");
        first = false;
      }
      else
      {
        hm->Draw("E1 same");
      }
      l->AddEntry(hm, s, "p");
    }
    l->Draw();
    c.Print(pdf.c_str());
    for (const auto &s : kSamples)
    {
      if (!F.count(s)) continue;
      for (const auto &i : kInst)
      {
        if (i == "CaloFlow_NoRej" || !get<TProfile>(s, i + "_p_hij_et_masked")) continue;
        snprintf(buf, sizeof(buf), "%-6s %-15s HIJING E_T masked", s.c_str(), i.c_str());
        both(buf);
        for (const auto &[lo, hi] : kCentCls)
        {
          snprintf(buf, sizeof(buf), " %.3f", pmean(get<TProfile>(s, i + "_p_hij_et_masked"), lo, hi));
          both(buf);
        }
        if (s != "mb")
        {
          both(" | embedded E_T masked");
          for (const auto &[lo, hi] : kCentCls)
          {
            snprintf(buf, sizeof(buf), " %.3f", pmean(get<TProfile>(s, i + "_p_emb_et_masked"), lo, hi));
            both(buf);
          }
        }
        if (i == "CaloFlow")
        {
          both(" | internal regions/event");
          for (const auto &[lo, hi] : kCentCls)
          {
            snprintf(buf, sizeof(buf), " %.2f", pmean(get<TProfile>(s, i + "_p_nreg_int"), lo, hi));
            both(buf);
          }
          if (s != "mb")
          {
            auto *m = get<TH2D>(s, "CaloFlow_h2_reg_match");
            auto *a = get<TH2D>(s, "CaloFlow_h2_reg_all");
            snprintf(buf, sizeof(buf), " | on a truth jet %.3f", a->Integral() > 0 ? m->Integral() / a->Integral() : NAN);
            both(buf);
          }
        }
        both("\n");
      }
    }
  }

  // ---- page 9: algorithm health and MB masking bias
  both("\n==== health (0-80 %): failure fraction, converged fraction, mean iterations; MB: v2 - v2(no rejection)\n");
  {
    c.Clear();
    c.Divide(2, 2);
    const char *what[3] = {"_p_fail", "_p_conv", "_p_niter"};
    const char *title[3] = {"failure fraction;centrality (%);", "converged fraction;centrality (%);", "iterations;centrality (%);"};
    for (int k = 0; k < 3; ++k)
    {
      c.cd(k + 1);
      TLegend *l = new TLegend(0.45, 0.65, 0.88, 0.88);
      bool first = true;
      for (const auto &s : kSamples)
      {
        auto *p = get<TProfile>(s, std::string("CaloFlow") + what[k]);
        if (!p) continue;
        TH1D *h = p->ProjectionX(Form("pg9_%d_%s", k, s.c_str()));
        style(h, s == "mb" ? kBlack : (s == "jet10" ? kBlue + 1 : (s == "jet20" ? kGreen + 2 : kRed + 1)), 20);
        if (first)
        {
          frame(h, title[k], 0, k == 2 ? 6 : 1.05);
          h->Draw("E1");
          first = false;
        }
        else
        {
          h->Draw("E1 same");
        }
        l->AddEntry(h, (s + ", internal rejection").c_str(), "p");
      }
      l->Draw();
    }
    c.cd(4);
    TLegend *l = new TLegend(0.12, 0.7, 0.6, 0.88);
    bool first = true;
    for (const auto &i : {"CaloFlow", "CaloFlow_Iter"})
    {
      auto *p = get<TProfile>("mb", std::string(i) + "_p_dv2_mask_mb");
      if (!p) continue;
      TH1D *h = p->ProjectionX(Form("pg9_mask_%s", i));
      style(h, kColor.at(i), 20);
      if (first)
      {
        frame(h, "MB: v2 - v2(no rejection), same event;centrality (%);<#Delta v2>", -0.02, 0.02);
        h->Draw("E1");
        first = false;
      }
      else
      {
        h->Draw("E1 same");
      }
      l->AddEntry(h, kLabel.at(i).c_str(), "p");
    }
    l->Draw();
    c.Print(pdf.c_str());
    for (const auto &s : kSamples)
    {
      for (const auto &i : kInst)
      {
        auto *pf = get<TProfile>(s, i + "_p_fail");
        if (!pf) continue;
        snprintf(buf, sizeof(buf), "%-6s %-15s failure %.3f converged %.4f iterations %.2f", s.c_str(), i.c_str(), pmean(pf, 0, 80),
                 pmean(get<TProfile>(s, i + "_p_conv"), 0, 80), pmean(get<TProfile>(s, i + "_p_niter"), 0, 80));
        both(buf);
        if (s == "mb" && i != "CaloFlow_NoRej")
        {
          both(" | v2 - v2(no rejection)");
          for (const auto &[lo, hi] : kCentCls)
          {
            snprintf(buf, sizeof(buf), " %+.4f", pmean(get<TProfile>(s, i + "_p_dv2_mask_mb"), lo, hi));
            both(buf);
          }
        }
        both("\n");
      }
    }
  }


  const std::vector<std::string> sim_jets = {"jet10", "jet20", "jet30"};
  auto scol = [](const std::string &s)
  { return s == "mb" ? kBlack : (s == "jet10" ? kBlue + 1 : (s == "jet20" ? kGreen + 2 : (s == "jet30" ? kRed + 1 : kMagenta + 1))); };

  // ---- page 10: physicality of the per-event v2
  both("\n==== per-event v2: fraction of events with v2 < 0 (wrt Psi_2; truth | calo CEMC HCALIN HCALOUT ALL | ALL wrt sEPD) and with |q2| > 0.5 (CEMC HCALIN HCALOUT ALL), CaloFlow\n");
  if (F.count(ref))
  {
    c.Clear();
    c.Divide(2, 2);
    for (int k = 0; k < 2; ++k)
    {
      c.cd(k + 1);
      const int lo = k == 0 ? 10 : 50, hi = k == 0 ? 30 : 80;
      TH1D *ht = cproj(get<TH2D>(ref, "h2_truth_v2evt"), lo, hi, Form("pg10_t%d", k));
      TH1D *hc = cproj(get<TH2D>(ref, "CaloFlow_h2_v2evt_rp"), lo, hi, Form("pg10_c%d", k));
      TH1D *hs = cproj(get<TH2D>(ref, "CaloFlow_h2_v2evt_sepd"), lo, hi, Form("pg10_s%d", k));
      if (!ht || !hc) continue;
      for (TH1D *h : {ht, hc, hs})
        if (h && h->Integral() > 0) h->Scale(1. / h->Integral());
      style(ht, kBlack, 20);
      style(hc, kRed + 1, 21);
      style(hs, kMagenta + 1, 22);
      ht->SetTitle(Form("%s %d-%d%%: v2 of one event;v2;fraction of events", ref.c_str(), lo, hi));
      ht->SetMaximum(1.3 * std::max({ht->GetMaximum(), hc->GetMaximum(), hs ? hs->GetMaximum() : 0.}));
      ht->Draw("hist");
      hc->Draw("hist same");
      if (hs) hs->Draw("hist same");
      TLegend *l = new TLegend(0.55, 0.65, 0.88, 0.88);
      l->AddEntry(ht, "truth HIJING particles, wrt #Psi_{2}", "l");
      l->AddEntry(hc, "calo ALL, wrt #Psi_{2}", "l");
      if (hs) l->AddEntry(hs, "calo ALL, wrt #Psi_{sEPD}", "l");
      l->Draw();
      TLine z(0, 0, 0, ht->GetMaximum());
      z.SetLineStyle(2);
      z.DrawClone();
    }
    c.cd(3);
    TLegend *l3 = new TLegend(0.12, 0.62, 0.55, 0.88);
    TH1D *hft = get<TProfile>(ref, "p_truth_fneg")->ProjectionX("pg10_ft");
    style(hft, kBlack, 20);
    frame(hft, "fraction of events with v2 < 0;centrality (%);fraction", 0, 0.6);
    hft->Draw("E1");
    l3->AddEntry(hft, "truth HIJING particles, wrt #Psi_{2}", "p");
    for (int sl = 0; sl < 4; ++sl)
    {
      TH1D *h = get<TProfile>(ref, std::string("CaloFlow_p_fneg_rp_") + kSlot[sl])->ProjectionX(Form("pg10_fn%d", sl));
      style(h, kSlotColor[sl], 21);
      h->Draw("E1 same");
      l3->AddEntry(h, Form("calo %s, wrt #Psi_{2}", kSlot[sl]), "p");
    }
    TH1D *hfs = get<TProfile>(ref, "CaloFlow_p_fneg_sepd_ALL")->ProjectionX("pg10_fs");
    style(hfs, kMagenta + 1, 22);
    hfs->Draw("E1 same");
    l3->AddEntry(hfs, "calo ALL, wrt #Psi_{sEPD}", "p");
    l3->Draw();
    c.cd(4);
    TLegend *l4 = new TLegend(0.12, 0.65, 0.55, 0.88);
    for (int sl = 0; sl < 4; ++sl)
    {
      TH1D *h = get<TProfile>(ref, std::string("CaloFlow_p_fbig_") + kSlot[sl])->ProjectionX(Form("pg10_fb%d", sl));
      style(h, kSlotColor[sl], 21);
      if (sl == 0)
      {
        frame(h, "fraction of events with |q_{2}| > 0.5 (before the failure flag);centrality (%);fraction", 0, 0.1);
        h->Draw("E1");
      }
      else
      {
        h->Draw("E1 same");
      }
      l4->AddEntry(h, kSlot[sl], "p");
    }
    l4->Draw();
    c.Print(pdf.c_str());
    for (const auto &[lo, hi] : kCentCls)
    {
      snprintf(buf, sizeof(buf), "%-6s %2d-%2d%%: v2<0 truth %.3f | calo", ref.c_str(), lo, hi, pmean(get<TProfile>(ref, "p_truth_fneg"), lo, hi));
      both(buf);
      for (int sl = 0; sl < 4; ++sl)
      {
        snprintf(buf, sizeof(buf), " %.3f", pmean(get<TProfile>(ref, std::string("CaloFlow_p_fneg_rp_") + kSlot[sl]), lo, hi));
        both(buf);
      }
      snprintf(buf, sizeof(buf), " | sEPD %.3f | |q2|>0.5", pmean(get<TProfile>(ref, "CaloFlow_p_fneg_sepd_ALL"), lo, hi));
      both(buf);
      for (int sl = 0; sl < 4; ++sl)
      {
        snprintf(buf, sizeof(buf), " %.4f", pmean(get<TProfile>(ref, std::string("CaloFlow_p_fbig_") + kSlot[sl]), lo, hi));
        both(buf);
      }
      both("\n");
    }
  }

  // ---- page 11: v2 residuals
  both("\n==== v2 residual v2(calo, wrt Psi_2) - v2(truth): mean / RMS   [CEMC HCALIN HCALOUT ALL | ALL vs truth at EMCal radius], CaloFlow\n");
  if (F.count(ref))
  {
    c.Clear();
    c.Divide(2, 2);
    for (int what = 0; what < 2; ++what)
    {
      c.cd(what + 1);
      TLegend *l = new TLegend(0.55, 0.65, 0.88, 0.88);
      for (int sl = 0; sl < 4; ++sl)
      {
        TH1D *h = cstat(get<TH2D>(ref, std::string("CaloFlow_h2_dv2_rp_") + kSlot[sl]), what, Form("pg11_%d_%d", what, sl));
        style(h, kSlotColor[sl], 20);
        if (sl == 0)
        {
          frame(h, what == 0 ? "mean of v2(calo) - v2(truth);centrality (%);<#Delta v2>" : "RMS of v2(calo) - v2(truth);centrality (%);RMS(#Delta v2)",
                what == 0 ? -0.08 : 0, what == 0 ? 0.02 : 0.3);
          h->Draw("E1");
        }
        else
        {
          h->Draw("E1 same");
        }
        l->AddEntry(h, kSlot[sl], "p");
      }
      TH1D *he = cstat(get<TH2D>(ref, "CaloFlow_h2_dv2_emcal_ALL"), what, Form("pg11_e%d", what));
      style(he, kGray + 1, 24);
      he->Draw("E1 same");
      l->AddEntry(he, "ALL vs truth at EMCal radius", "p");
      l->Draw();
    }
    for (int k = 0; k < 2; ++k)
    {
      c.cd(k + 3);
      const int lo = k == 0 ? 10 : 50, hi = k == 0 ? 30 : 80;
      TLegend *l = new TLegend(0.6, 0.65, 0.88, 0.88);
      for (int sl = 0; sl < 4; ++sl)
      {
        TH1D *h = cproj(get<TH2D>(ref, std::string("CaloFlow_h2_dv2_rp_") + kSlot[sl]), lo, hi, Form("pg11_d%d_%d", k, sl));
        if (h->Integral() > 0) h->Scale(1. / h->Integral());
        style(h, kSlotColor[sl], 20);
        h->SetTitle(Form("%s %d-%d%%: v2(calo) - v2(truth);#Delta v2;fraction of events", ref.c_str(), lo, hi));
        h->Draw(sl == 0 ? "hist" : "hist same");
        l->AddEntry(h, kSlot[sl], "l");
      }
      l->Draw();
    }
    c.Print(pdf.c_str());
    for (const auto &[lo, hi] : kCentCls)
    {
      snprintf(buf, sizeof(buf), "%-6s %2d-%2d%%:", ref.c_str(), lo, hi);
      both(buf);
      for (int sl = 0; sl < 4; ++sl)
      {
        TH1D *h = cproj(get<TH2D>(ref, std::string("CaloFlow_h2_dv2_rp_") + kSlot[sl]), lo, hi, Form("t11_%d_%d", lo, sl));
        snprintf(buf, sizeof(buf), " %s %+.4f / %.4f", kSlot[sl], h->GetMean(), h->GetRMS());
        both(buf);
      }
      TH1D *he = cproj(get<TH2D>(ref, "CaloFlow_h2_dv2_emcal_ALL"), lo, hi, Form("t11_e%d", lo));
      snprintf(buf, sizeof(buf), " | ALL vs EMCal-radius truth %+.4f / %.4f\n", he->GetMean(), he->GetRMS());
      both(buf);
    }
  }

  // ---- page 12: Psi2 residuals
  both("\n==== Psi2 residuals: RMS (rad) and <cos 2 dPsi>   [calo CEMC HCALIN HCALOUT ALL - Psi_2 | calo ALL - particles' own plane | particles - Psi_2 | sEPD - Psi_2], CaloFlow\n");
  if (F.count(ref))
  {
    c.Clear();
    c.Divide(2, 2);
    c.cd(1);
    TLegend *l = new TLegend(0.12, 0.62, 0.55, 0.88);
    for (int sl = 0; sl < 4; ++sl)
    {
      TH1D *h = cstat(get<TH2D>(ref, std::string("CaloFlow_h2_dpsi_rp_") + kSlot[sl]), 1, Form("pg12_rp%d", sl));
      style(h, kSlotColor[sl], 20);
      if (sl == 0)
      {
        frame(h, "RMS of #Psi_{2} residual;centrality (%);RMS(#Delta#Psi_{2}) (rad)", 0, 1.0);
        h->Draw("E1");
      }
      else
      {
        h->Draw("E1 same");
      }
      l->AddEntry(h, Form("calo %s - #Psi_{2}", kSlot[sl]), "p");
    }
    TH1D *hp = cstat(get<TH2D>(ref, "CaloFlow_h2_dpsi_part_ALL"), 1, "pg12_part");
    style(hp, kBlack, 24);
    hp->Draw("E1 same");
    l->AddEntry(hp, "calo ALL - particles' own plane", "p");
    TH1D *hpr = cstat(get<TH2D>(ref, "h2_dpsi_part_rp"), 1, "pg12_prp");
    style(hpr, kGray + 1, 25);
    hpr->Draw("E1 same");
    l->AddEntry(hpr, "particles' own plane - #Psi_{2}", "p");
    TH1D *hsr = cstat(get<TH2D>(ref, "h2_dpsi_sepd_rp"), 1, "pg12_srp");
    style(hsr, kMagenta + 1, 29);
    hsr->Draw("E1 same");
    l->AddEntry(hsr, "sEPD - #Psi_{2}", "p");
    TLine flat(0, M_PI / std::sqrt(12.), 100, M_PI / std::sqrt(12.));
    flat.SetLineStyle(2);
    flat.DrawClone();
    l->AddEntry((TObject *)nullptr, "dashed: no correlation (#pi/#sqrt{12})", "");
    l->Draw();
    for (int k = 0; k < 3; ++k)
    {
      c.cd(k + 2);
      const int lo = std::vector<int>{0, 10, 50}[k], hi = std::vector<int>{10, 30, 80}[k];
      TLegend *lk = new TLegend(0.6, 0.65, 0.88, 0.88);
      const std::vector<std::pair<std::string, std::string>> curves = {
          {"CaloFlow_h2_dpsi_rp_ALL", "calo ALL - #Psi_{2}"}, {"CaloFlow_h2_dpsi_part_ALL", "calo ALL - particles"},
          {"h2_dpsi_part_rp", "particles - #Psi_{2}"}, {"h2_dpsi_sepd_rp", "sEPD - #Psi_{2}"}};
      const int cols[4] = {kBlack, kRed + 1, kGray + 1, kMagenta + 1};
      double ymax = 0;
      std::vector<TH1D *> hs;
      for (size_t i = 0; i < curves.size(); ++i)
      {
        TH1D *h = cproj(get<TH2D>(ref, curves[i].first), lo, hi, Form("pg12_d%d_%zu", k, i));
        if (h->Integral() > 0) h->Scale(1. / h->Integral());
        style(h, cols[i], 20);
        ymax = std::max(ymax, h->GetMaximum());
        hs.push_back(h);
      }
      for (size_t i = 0; i < hs.size(); ++i)
      {
        hs[i]->SetTitle(Form("%s %d-%d%%: #Psi_{2} residuals;#Delta#Psi_{2} (rad);fraction of events", ref.c_str(), lo, hi));
        hs[i]->SetMaximum(1.3 * ymax);
        hs[i]->SetMinimum(0);
        hs[i]->Draw(i == 0 ? "hist" : "hist same");
        lk->AddEntry(hs[i], curves[i].second.c_str(), "l");
      }
      lk->Draw();
    }
    c.Print(pdf.c_str());
    for (const auto &[lo, hi] : kCentCls)
    {
      snprintf(buf, sizeof(buf), "%-6s %2d-%2d%%:", ref.c_str(), lo, hi);
      both(buf);
      for (int sl = 0; sl < 4; ++sl)
      {
        TH1D *h = cproj(get<TH2D>(ref, std::string("CaloFlow_h2_dpsi_rp_") + kSlot[sl]), lo, hi, Form("t12_%d_%d", lo, sl));
        snprintf(buf, sizeof(buf), " %s %.3f (%.3f)", kSlot[sl], h->GetRMS(), mean_cos2(h));
        both(buf);
      }
      for (const auto &[name, lab] : std::vector<std::pair<std::string, std::string>>{{"CaloFlow_h2_dpsi_part_ALL", "calo-part"}, {"h2_dpsi_part_rp", "part-RP"}, {"h2_dpsi_sepd_rp", "sEPD-RP"}})
      {
        TH1D *h = cproj(get<TH2D>(ref, name), lo, hi, Form("t12_%d_%s", lo, lab.c_str()));
        snprintf(buf, sizeof(buf), " | %s %.3f (%.3f)", lab.c_str(), h->GetRMS(), mean_cos2(h));
        both(buf);
      }
      both("\n");
    }
  }

  // ---- page 13: masking, more
  both("\n==== masking, more (0-80 %)   [subleading truth jet > 20 GeV masked | median dR of 20-40 GeV truth jets to the nearest region | regions on a truth jet with E_T/sigma > 5 | unmatched regions/event | |dv2| leading jet > 10 GeV found / missed (fraction missed)]\n");
  {
    c.Clear();
    c.Divide(3, 2);
    // (1) subleading efficiency vs pT, 0-80 %
    c.cd(1);
    TLegend *l1 = new TLegend(0.4, 0.15, 0.88, 0.4);
    bool first = true;
    for (const auto &s : sim_jets)
    {
      if (!F.count(s)) continue;
      for (const auto &i : {"CaloFlow", "CaloFlow_Iter"})
      {
        TH1D *e = eff_vs_pt(get<TH2D>(s, std::string(i) + "_h2_sub_cov"), get<TH2D>(s, std::string(i) + "_h2_sub_all"), 0, 80, Form("pg13_sub_%s_%s", s.c_str(), i));
        if (!e) continue;
        style(e, scol(s), std::string(i) == "CaloFlow" ? 20 : 24);
        if (first)
        {
          frame(e, "subleading truth jet (|#eta| < 0.7) masked, 0-80%;truth p_{T} (GeV);efficiency", 0, 1.05);
          e->Draw("E1");
          first = false;
        }
        else
        {
          e->Draw("E1 same");
        }
        l1->AddEntry(e, (s + ", " + kLabel.at(i)).c_str(), "p");
      }
    }
    l1->Draw();
    // (2) distance of 20-40 GeV truth jets to the nearest region, jet30
    c.cd(2);
    TLegend *l2 = new TLegend(0.45, 0.65, 0.88, 0.88);
    first = true;
    for (const auto &i : kInst)
    {
      auto *h2 = get<TH2D>("jet30", i + "_h2_tjet_drmin");
      if (!h2 || i == "CaloFlow_NoRej") continue;  // no regions at all
      TH1D *h = h2->ProjectionX(Form("pg13_dr_%s", i.c_str()), h2->GetYaxis()->FindBin(20.01), h2->GetYaxis()->FindBin(39.99));
      if (h->Integral() > 0) h->Scale(1. / h->Integral());
      style(h, kColor.at(i), 20);
      h->SetTitle("jet30: 20-40 GeV truth jets to the nearest region;#DeltaR;fraction");
      h->GetXaxis()->SetRangeUser(0, 1.5);
      h->Draw(first ? "hist" : "hist same");
      first = false;
      l2->AddEntry(h, kLabel.at(i).c_str(), "l");
    }
    l2->Draw();
    // (3) region window E_T vs matched truth jet pT
    c.cd(3);
    TLegend *l3 = new TLegend(0.12, 0.7, 0.5, 0.88);
    first = true;
    for (const auto &s : sim_jets)
    {
      auto *h2 = get<TH2D>(s, "CaloFlow_h2_reg_et_pt");
      if (!h2) continue;
      TProfile *p = h2->ProfileX(Form("pg13_et_%s", s.c_str()));
      style(p, scol(s), 20);
      p->SetTitle("internal region: window E_{T} vs matched truth jet;truth jet p_{T} (GeV);<window E_{T}> (GeV)");
      p->SetMinimum(0);
      p->SetMaximum(40);
      p->Draw(first ? "E1" : "E1 same");
      first = false;
      l3->AddEntry(p, s.c_str(), "p");
    }
    l3->Draw();
    // (4) purity vs significance
    c.cd(4);
    TLegend *l4 = new TLegend(0.5, 0.15, 0.88, 0.4);
    first = true;
    for (const auto &s : sim_jets)
    {
      auto *m = get<TH2D>(s, "CaloFlow_h2_reg_sig_match");
      auto *a = get<TH2D>(s, "CaloFlow_h2_reg_sig_all");
      if (!m || !a) continue;
      TH1D *hm = m->ProjectionX(Form("pg13_pm_%s", s.c_str()));
      TH1D *ha = a->ProjectionX(Form("pg13_pa_%s", s.c_str()));
      hm->Rebin(2);
      ha->Rebin(2);
      hm->Divide(hm, ha, 1, 1, "B");
      style(hm, scol(s), 20);
      if (first)
      {
        frame(hm, "internal regions on a truth jet > 5 GeV;region E_{T} / #sigma;purity", 0, 1.05);
        hm->Draw("E1");
        first = false;
      }
      else
      {
        hm->Draw("E1 same");
      }
      l4->AddEntry(hm, s.c_str(), "p");
    }
    l4->Draw();
    // (5) |dv2| with the leading jet found / missed, jet30
    c.cd(5);
    TLegend *l5 = new TLegend(0.12, 0.62, 0.6, 0.88);
    first = true;
    for (const auto &i : {"CaloFlow", "CaloFlow_Iter"})
    {
      for (int fm = 0; fm < 2; ++fm)
      {
        auto *p = get<TProfile>("jet30", std::string(i) + (fm == 0 ? "_p_absdv2_lead_found" : "_p_absdv2_lead_missed"));
        if (!p) continue;
        TH1D *h = p->ProjectionX(Form("pg13_fm_%s_%d", i, fm));
        style(h, kColor.at(i), fm == 0 ? 20 : 24);
        if (first)
        {
          frame(h, "jet30: <|v2_{emb} - v2_{MB}|>, leading truth jet > 10 GeV;centrality (%);<|#Delta v2|>", 0, 0.4);
          h->Draw("E1");
          first = false;
        }
        else
        {
          h->Draw("E1 same");
        }
        l5->AddEntry(h, (kLabel.at(i) + (fm == 0 ? ", jet masked" : ", jet missed")).c_str(), "p");
      }
    }
    l5->Draw();
    // (6) embedded E_T masked vs leading truth jet pT
    c.cd(6);
    TLegend *l6 = new TLegend(0.45, 0.15, 0.88, 0.4);
    first = true;
    for (const auto &s : sim_jets)
    {
      for (const auto &i : {"CaloFlow", "CaloFlow_Iter", "CaloFlow_Truth"})
      {
        auto *p = get<TProfile>(s, std::string(i) + "_p_emb_et_masked_lead");
        if (!p || s != "jet30") continue;
        TH1D *h = p->ProjectionX(Form("pg13_em_%s_%s", s.c_str(), i));
        style(h, kColor.at(i), 20);
        if (first)
        {
          frame(h, "jet30: embedded truth E_{T} inside the masks;leading truth jet p_{T} (GeV);fraction", 0, 1.05);
          h->Draw("E1");
          first = false;
        }
        else
        {
          h->Draw("E1 same");
        }
        l6->AddEntry(h, kLabel.at(i).c_str(), "p");
      }
    }
    l6->Draw();
    c.Print(pdf.c_str());
    for (const auto &s : sim_jets)
    {
      if (!F.count(s)) continue;
      for (const auto &i : {"CaloFlow", "CaloFlow_Iter", "CaloFlow_Truth"})
      {
        if (!get<TH2D>(s, std::string(i) + "_h2_sub_all")) continue;
        auto *h2 = get<TH2D>(s, std::string(i) + "_h2_tjet_drmin");
        TH1D *dr = h2->ProjectionX(Form("t13_dr_%s_%s", s.c_str(), i), h2->GetYaxis()->FindBin(20.01), h2->GetYaxis()->FindBin(39.99));
        double q = NAN, half = 0.5;
        if (dr->Integral() > 0) dr->GetQuantiles(1, &q, &half);
        auto *pf = get<TProfile>(s, std::string(i) + "_p_absdv2_lead_found");
        auto *pm = get<TProfile>(s, std::string(i) + "_p_absdv2_lead_missed");
        const double nf = pf ? pf->GetEntries() : 0, nm = pm ? pm->GetEntries() : 0;
        snprintf(buf, sizeof(buf), "%-6s %-15s sub %.3f | median dR %.3f", s.c_str(), i,
                 frac2(get<TH2D>(s, std::string(i) + "_h2_sub_cov"), get<TH2D>(s, std::string(i) + "_h2_sub_all"), 0, 80, 20), q);
        both(buf);
        if (std::string(i) == "CaloFlow")
        {
          auto *m = get<TH2D>(s, "CaloFlow_h2_reg_sig_match");
          auto *a = get<TH2D>(s, "CaloFlow_h2_reg_sig_all");
          const int b5 = a->GetXaxis()->FindBin(5.01);
          const double pa = a->Integral(b5, a->GetNbinsX() + 1, 1, a->GetNbinsY());
          snprintf(buf, sizeof(buf), " | purity(sig>5) %.3f | unmatched/event %.2f", pa > 0 ? m->Integral(b5, m->GetNbinsX() + 1, 1, m->GetNbinsY()) / pa : NAN,
                   pmean(get<TProfile>(s, "CaloFlow_p_nreg_fake"), 0, 80));
          both(buf);
        }
        snprintf(buf, sizeof(buf), " | |dv2| found %.4f missed %.4f (missed %.3f)\n", pmean(pf, 0, 80), pmean(pm, 0, 80), nf + nm > 0 ? nm / (nf + nm) : NAN);
        both(buf);
      }
    }
  }

  // ---- page 14: data vs simulation
  both("\n==== data vs simulation (MB HIJING), CaloFlow, 0-10 10-30 30-50 50-80 %   [v2(ALL) wrt sEPD | RMS and <cos 2> of Psi2(calo ALL) - Psi2(sEPD) | <cos 2(Psi_S - Psi_N)> sEPD | internal regions/event | failure]\n");
  for (const auto &d : kData)
  {
    if (!F.count(d) || !F.count("mb")) continue;
    c.Clear();
    c.Divide(3, 2);
    const std::vector<std::pair<std::string, std::string>> prof = {
        {"CaloFlow_p_v2_sepd_ALL", "v2 ALL wrt #Psi_{sEPD} (not resolution corrected);centrality (%);v2"},
        {"p_res_sepdSN", "<cos 2(#Psi_{sEPD,S} - #Psi_{sEPD,N})>;centrality (%);"},
        {"CaloFlow_p_nreg_int", "internal regions per event;centrality (%);regions"},
        {"CaloFlow_p_maskfrac", "masked fraction of good towers;centrality (%);fraction"},
        {"CaloFlow_p_fail", "failure fraction;centrality (%);fraction"}};
    const double lo[5] = {-0.01, -0.05, 0, 0, 0}, hi[5] = {0.06, 0.15, 6, 0.3, 0.3};
    for (size_t k = 0; k < prof.size(); ++k)
    {
      c.cd(k + 1);
      TLegend *l = new TLegend(0.6, 0.75, 0.88, 0.88);
      int n = 0;
      for (const auto &s : {std::string("mb"), d})
      {
        auto *p = get<TProfile>(s, prof[k].first);
        if (!p) continue;
        TH1D *h = p->ProjectionX(Form("pg14_%zu_%s", k, s.c_str()));
        style(h, scol(s), s == "mb" ? 24 : 20);
        if (n++ == 0)
        {
          frame(h, prof[k].second.c_str(), lo[k], hi[k]);
          h->Draw("E1");
        }
        else
        {
          h->Draw("E1 same");
        }
        l->AddEntry(h, s == "mb" ? "HIJING MB (sim)" : d.c_str(), "p");
      }
      l->Draw();
    }
    c.cd(6);
    TLegend *l = new TLegend(0.55, 0.7, 0.88, 0.88);
    int n = 0;
    for (const auto &s : {std::string("mb"), d})
    {
      TH1D *h = cproj(get<TH2D>(s, "CaloFlow_h2_dpsi_sepd_ALL"), 10, 50, Form("pg14_dpsi_%s", s.c_str()));
      if (!h) continue;
      if (h->Integral() > 0) h->Scale(1. / h->Integral());
      style(h, scol(s), 20);
      h->SetTitle("10-50%: #Psi_{2}(calo ALL) - #Psi_{2}(sEPD);#Delta#Psi_{2} (rad);fraction of events");
      h->SetMinimum(0);
      h->Draw(n++ == 0 ? "hist" : "hist same");
      l->AddEntry(h, s == "mb" ? "HIJING MB (sim)" : d.c_str(), "l");
    }
    l->Draw();
    c.Print(pdf.c_str());
    for (const auto &s : {std::string("mb"), d})
    {
      snprintf(buf, sizeof(buf), "%-10s", s.c_str());
      both(buf);
      for (const auto &[clo, chi] : kCentCls)
      {
        TH1D *h = cproj(get<TH2D>(s, "CaloFlow_h2_dpsi_sepd_ALL"), clo, chi, Form("t14_%s_%d", s.c_str(), clo));
        snprintf(buf, sizeof(buf), " | %2d-%2d%%: %.4f, %.3f (%.3f), %.3f, %.2f, %.3f", clo, chi, pmean(get<TProfile>(s, "CaloFlow_p_v2_sepd_ALL"), clo, chi), h->GetRMS(), mean_cos2(h),
                 pmean(get<TProfile>(s, "p_res_sepdSN"), clo, chi), pmean(get<TProfile>(s, "CaloFlow_p_nreg_int"), clo, chi), pmean(get<TProfile>(s, "CaloFlow_p_fail"), clo, chi));
        both(buf);
      }
      both("\n");
    }
  }

  c.Print((pdf + "]").c_str());
  fclose(out);
  printf("caloflow_ana_summary: wrote %s and %s\n", pdf.c_str(), txt.c_str());
}
