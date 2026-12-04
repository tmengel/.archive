// Data results of the CaloFlow analysis, overlaid on HIJING MB simulation (everything that needs no truth).
//
//   root -l -b -q 'tools/caloflow_data_summary.C("<ana dir>", "<out base>", "data54912")'
//
// Reads HISTS_CALOFLOW_ANA_<data>.root and HISTS_CALOFLOW_ANA_mb.root from <ana dir> (the merged outputs of
// tools/caloflow_ana.cc) and writes <out base>.pdf and <out base>.txt.
//
// sEPD resolution from the sub-events: R_sub = sqrt(<cos 2(Psi_S - Psi_N)>), chi_sub from R(chi_sub) = R_sub,
// R_full = R(sqrt(2) chi_sub), R(chi) = sqrt(pi)/2 chi exp(-chi^2/2) [I0(chi^2/2) + I1(chi^2/2)] (k = 1).
// In simulation the same estimate is compared with the true <cos 2(Psi_sEPD - Psi_2)>.
//
// Pages
//   1  v2 of the calorimeter wrt the sEPD plane (raw): data vs sim per method, data per layer
//   2  sEPD resolution: sub-event S-N, derived full resolution (data, sim) and the true one (sim);
//      resolution-corrected v2{sEPD} data vs sim, with the sim truth v2 and 0.63 x truth for reference
//   3  calorimeter plane vs sEPD plane per layer: <cos 2 dPsi> vs centrality and distributions; calo S-N
//   4  per-event v2 (wrt sEPD, and the own-plane |q2|) data vs sim; fraction of events with v2{sEPD} < 0
//   5  jet masking in data: regions per event, masked fraction, region E_T spectrum, significance, eta
//   6  health: failure fraction, convergence, iterations, q2 statistical error
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TProfile.h>
#include <TStyle.h>
#include <TSystem.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace
{
  const char *kSlotD[4] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
  const int kSlotColD[4] = {kRed + 1, kOrange + 1, kBlue + 1, kBlack};
  const std::vector<std::pair<int, int>> kClsD = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const int kData = kMagenta + 1;
  const int kSim = kBlack;

  double res_chi(double chi)
  {
    const double x = chi * chi / 2;
    return std::sqrt(M_PI) / 2 * chi * std::exp(-x) * (TMath::BesselI0(x) + TMath::BesselI1(x));
  }
  // full-event resolution from the two-sub-event correlation <cos 2(Psi_A - Psi_B)>
  double res_full(double cosAB)
  {
    if (!(cosAB > 0)) return NAN;
    const double rsub = std::sqrt(cosAB);
    double lo = 0, hi = 10;
    for (int i = 0; i < 60; ++i)
    {
      const double mid = 0.5 * (lo + hi);
      (res_chi(mid) < rsub ? lo : hi) = mid;
    }
    return res_chi(std::sqrt(2.) * 0.5 * (lo + hi));
  }

  TH1D *proj(TFile *f, const std::string &name, const std::string &tag)
  {
    auto *p = f ? dynamic_cast<TProfile *>(f->Get(name.c_str())) : nullptr;
    return p ? p->ProjectionX((name + "_" + tag).c_str()) : nullptr;
  }
  TLegend *mkleg(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    return l;
  }
  void sty(TH1 *h, int col, int mk, const char *title = nullptr, double lo = NAN, double hi = NAN)
  {
    if (!h) return;
    h->SetStats(false);
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(0.9);
    if (title) h->SetTitle(title);
    if (std::isfinite(lo)) h->SetMinimum(lo);
    if (std::isfinite(hi)) h->SetMaximum(hi);
  }
  // y range covering every finite point of the given histograms
  void autorange(std::vector<TH1 *> hs, double pad = 0.15, bool zero = false, double xmax = 1e30)
  {
    double lo = 1e30, hi = -1e30;
    for (auto *h : hs)
    {
      if (!h) continue;
      for (int b = 1; b <= h->GetNbinsX(); ++b)
      {
        if (h->GetBinContent(b) == 0 && h->GetBinError(b) == 0) continue;
        if (h->GetBinCenter(b) > xmax) continue;
        lo = std::min(lo, h->GetBinContent(b) - h->GetBinError(b));
        hi = std::max(hi, h->GetBinContent(b) + h->GetBinError(b));
      }
    }
    if (lo > hi) return;
    if (zero) lo = std::min(lo, 0.);
    const double d = (hi - lo) * pad;
    for (auto *h : hs)
    {
      if (!h) continue;
      h->SetMinimum(lo - d);
      h->SetMaximum(hi + (hi - lo) * 0.6);  // room for the legend above the points
    }
  }
  // per-bin full sEPD resolution from the S-N profile
  TH1D *res_hist(TFile *f, const std::string &tag)
  {
    TH1D *sn = proj(f, "p_res_sepdSN", tag + "_sn");
    if (!sn) return nullptr;
    TH1D *r = static_cast<TH1D *>(sn->Clone(("res_full_" + tag).c_str()));
    for (int b = 1; b <= sn->GetNbinsX(); ++b)
    {
      const double c = sn->GetBinContent(b), e = sn->GetBinError(b);
      const double R = res_full(c);
      r->SetBinContent(b, std::isfinite(R) ? R : 0);
      // error by propagating the S-N error through the (monotonic) mapping
      const double Rp = res_full(c + e), Rm = res_full(std::max(c - e, 1e-6));
      r->SetBinError(b, std::isfinite(R) && std::isfinite(Rp) && std::isfinite(Rm) ? 0.5 * std::abs(Rp - Rm) : 0);
    }
    return r;
  }
  TH1D *cproj(TFile *f, const std::string &name, int lo, int hi, const std::string &tag)
  {
    auto *h = f ? dynamic_cast<TH2D *>(f->Get(name.c_str())) : nullptr;
    if (!h) return nullptr;
    TH1D *p = h->ProjectionX((name + "_" + tag).c_str(), h->GetYaxis()->FindBin(lo + 0.5), h->GetYaxis()->FindBin(hi - 0.5));
    return p;
  }
  double mean_cos2(TH1D *h)
  {
    if (!h || h->Integral() <= 0) return NAN;
    double s = 0;
    for (int b = 1; b <= h->GetNbinsX(); ++b) s += h->GetBinContent(b) * std::cos(2 * h->GetBinCenter(b));
    return s / h->Integral();
  }
  // per centrality bin <cos 2 x> of a (dPsi, centrality) TH2
  TH1D *cos2_vs_cent(TFile *f, const std::string &name, const std::string &tag)
  {
    auto *h = f ? dynamic_cast<TH2D *>(f->Get(name.c_str())) : nullptr;
    if (!h) return nullptr;
    TH1D *r = h->ProjectionY((name + "_c2_" + tag).c_str());
    r->Reset();
    for (int b = 1; b <= h->GetNbinsY(); ++b)
    {
      TH1D *p = h->ProjectionX(Form("%s_c2_%s_%d", name.c_str(), tag.c_str(), b), b, b);
      const double n = p->Integral();
      if (n > 20)
      {
        double s = 0, s2 = 0;
        for (int i = 1; i <= p->GetNbinsX(); ++i)
        {
          const double c = std::cos(2 * p->GetBinCenter(i));
          s += p->GetBinContent(i) * c;
          s2 += p->GetBinContent(i) * c * c;
        }
        r->SetBinContent(b, s / n);
        r->SetBinError(b, std::sqrt(std::max(0., s2 / n - (s / n) * (s / n)) / n));
      }
      delete p;
    }
    return r;
  }
  // average of the 10 % bins inside [lo, hi); bins with content and error 0 are empty unless keepzero
  // (a failure fraction of exactly 0 is a real value)
  double binmean(TH1D *h, int lo, int hi, bool keepzero = false)
  {
    if (!h) return NAN;
    double s = 0;
    int n = 0;
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double c = h->GetBinCenter(b);
      if (c < lo || c >= hi || (!keepzero && h->GetBinContent(b) == 0 && h->GetBinError(b) == 0)) continue;
      s += h->GetBinContent(b);
      ++n;
    }
    return n ? s / n : NAN;
  }
}  // namespace

void caloflow_data_summary(const char *anadir, const char *outbase, const char *data = "data54912")
{
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.045);
  gStyle->SetLegendTextSize(0.032);
  gStyle->SetLegendBorderSize(0);
  gStyle->SetPaperSize(28, 20);
  TFile *fd = TFile::Open(Form("%s/HISTS_CALOFLOW_ANA_%s.root", anadir, data));
  TFile *fs = TFile::Open(Form("%s/HISTS_CALOFLOW_ANA_mb.root", anadir));
  if (!fd || !fs)
  {
    printf("caloflow_data_summary: need HISTS_CALOFLOW_ANA_%s.root and HISTS_CALOFLOW_ANA_mb.root in %s\n", data, anadir);
    return;
  }
  const std::string pdf = std::string(outbase) + ".pdf";
  FILE *out = fopen((std::string(outbase) + ".txt").c_str(), "w");
  char buf[2048];
  auto both = [&](const char *s)
  {
    printf("%s", s);
    fprintf(out, "%s", s);
  };
  const std::string dlab = data;
  const char *slab = "HIJING MB sim";

  TCanvas c("cd", "cd", 1400, 1000);
  c.Print((pdf + "[").c_str());

  // ---- page 1: raw v2 wrt sEPD
  {
    c.Clear();
    c.Divide(2, 1);
    c.cd(1);
    TLegend *l = mkleg(0.12, 0.68, 0.6, 0.88);
    std::vector<TH1 *> hs;
    const std::vector<std::pair<std::string, std::string>> inst = {{"CaloFlow", "internal rejection"}, {"CaloFlow_NoRej", "no rejection"}, {"CaloFlow_Iter", "iterative seeds"}};
    const int mk[3] = {20, 21, 22};
    for (size_t i = 0; i < inst.size(); ++i)
    {
      TH1D *hd = proj(fd, inst[i].first + "_p_v2_sepd_ALL", "p1d");
      TH1D *hm = proj(fs, inst[i].first + "_p_v2_sepd_ALL", "p1s");
      sty(hd, kData, mk[i]);
      sty(hm, kSim, mk[i] + 4);
      hs.push_back(hd);
      hs.push_back(hm);
      l->AddEntry(hd, (dlab + ", " + inst[i].second).c_str(), "p");
      l->AddEntry(hm, (std::string(slab) + ", " + inst[i].second).c_str(), "p");
    }
    autorange(hs, 0.15, true);
    hs[0]->SetTitle("calo ALL: v2 wrt #Psi_{2}^{sEPD} (raw, not resolution corrected);centrality (%);v2");
    hs[0]->Draw("E1");
    for (size_t i = 1; i < hs.size(); ++i) hs[i]->Draw("E1 same");
    l->Draw();
    c.cd(2);
    TLegend *l2 = mkleg(0.12, 0.7, 0.5, 0.88);
    std::vector<TH1 *> h2;
    for (int s = 0; s < 4; ++s)
    {
      TH1D *h = proj(fd, std::string("CaloFlow_p_v2_sepd_") + kSlotD[s], "p1l");
      sty(h, kSlotColD[s], 20);
      h2.push_back(h);
      l2->AddEntry(h, kSlotD[s], "p");
    }
    autorange(h2, 0.15, true, 80);
    h2[0]->GetXaxis()->SetRangeUser(0, 80);
    h2[0]->SetTitle((dlab + ": v2 wrt #Psi_{2}^{sEPD} per layer (raw), internal rejection, 0-80%;centrality (%);v2").c_str());
    h2[0]->Draw("E1");
    for (int s = 1; s < 4; ++s) h2[s]->Draw("E1 same");
    l2->Draw();
    c.Print(pdf.c_str());
  }

  // ---- page 2: resolution and corrected v2
  TH1D *rd = res_hist(fd, "d"), *rs = res_hist(fs, "s");
  TH1D *corr_d = proj(fd, "CaloFlow_p_v2_sepd_ALL", "p2d");
  TH1D *corr_s = proj(fs, "CaloFlow_p_v2_sepd_ALL", "p2s");
  for (auto [h, r] : {std::pair<TH1D *, TH1D *>{corr_d, rd}, {corr_s, rs}})
  {
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double R = r->GetBinContent(b);
      if (R > 0.05)
      {
        h->SetBinError(b, std::hypot(h->GetBinError(b) / R, h->GetBinContent(b) * r->GetBinError(b) / (R * R)));
        h->SetBinContent(b, h->GetBinContent(b) / R);
      }
      else
      {
        h->SetBinContent(b, 0);
        h->SetBinError(b, 0);
      }
    }
  }
  TH1D *truth = proj(fs, "p_truth_v2", "p2t");
  TH1D *truth63 = truth ? static_cast<TH1D *>(truth->Clone("truth63")) : nullptr;
  if (truth63) truth63->Scale(0.63);
  {
    c.Clear();
    c.Divide(2, 1);
    c.cd(1);
    TH1D *snd = proj(fd, "p_res_sepdSN", "p2snd");
    TH1D *sns = proj(fs, "p_res_sepdSN", "p2sns");
    TH1D *rtrue = proj(fs, "p_res_sepd", "p2rt");
    sty(snd, kData, 24);
    sty(sns, kSim, 24);
    sty(rd, kData, 20);
    sty(rs, kSim, 20);
    sty(rtrue, kGreen + 2, 25);
    autorange({snd, sns, rd, rs, rtrue}, 0.1, true);
    rd->SetTitle("sEPD event-plane resolution;centrality (%);");
    rd->Draw("E1");
    for (auto *h : {rs, snd, sns, rtrue}) h->Draw("E1 same");
    rd->Draw("E1 same");
    TLegend *l = mkleg(0.3, 0.66, 0.88, 0.88);
    l->AddEntry(rd, (dlab + ": R from S-N sub-events").c_str(), "p");
    l->AddEntry(rs, (std::string(slab) + ": R from S-N sub-events").c_str(), "p");
    l->AddEntry(rtrue, (std::string(slab) + ": true <cos 2(#Psi_{sEPD} - #Psi_{2})>").c_str(), "p");
    l->AddEntry(snd, (dlab + ": <cos 2(#Psi_{S} - #Psi_{N})>").c_str(), "p");
    l->AddEntry(sns, (std::string(slab) + ": <cos 2(#Psi_{S} - #Psi_{N})>").c_str(), "p");
    l->Draw();
    c.cd(2);
    sty(corr_d, kData, 20);
    sty(corr_s, kSim, 20);
    sty(truth, kGreen + 2, 25);
    sty(truth63, kGray + 1, 26);
    autorange({corr_d, corr_s, truth, truth63}, 0.1, true);
    corr_d->SetTitle("calo ALL v2{sEPD} / R_{sEPD} (internal rejection);centrality (%);v2");
    corr_d->Draw("E1");
    for (auto *h : {corr_s, truth, truth63})
      if (h) h->Draw("E1 same");
    corr_d->Draw("E1 same");  // data on top: it sits on the sim points at 20-40 %
    TLegend *l2 = mkleg(0.45, 0.7, 0.88, 0.88);
    l2->AddEntry(corr_d, dlab.c_str(), "p");
    l2->AddEntry(corr_s, slab, "p");
    l2->AddEntry(truth, "sim: truth HIJING v2 (E_{T})", "p");
    l2->AddEntry(truth63, "sim: 0.63 #times truth (calo response)", "p");
    l2->Draw();
    c.Print(pdf.c_str());
  }
  both("==== sEPD resolution and v2{sEPD}, CaloFlow ALL   [<cos 2(Psi_S - Psi_N)> | R_full from S-N | (sim) true R | v2 raw | v2 / R]\n");
  for (const auto &[lo, hi] : kClsD)
  {
    for (auto [f, lab, R, v] : std::vector<std::tuple<TFile *, std::string, TH1D *, TH1D *>>{{fd, dlab, rd, corr_d}, {fs, "mb sim", rs, corr_s}})
    {
      snprintf(buf, sizeof(buf), "%2d-%2d%% %-10s S-N %.3f | R %.3f | true R %.3f | v2 raw %.4f | v2/R %.4f\n", lo, hi, lab.c_str(),
               binmean(proj(f, "p_res_sepdSN", Form("t%d%s", lo, lab.c_str())), lo, hi), binmean(R, lo, hi),
               f == fs ? binmean(proj(fs, "p_res_sepd", Form("t2%d", lo)), lo, hi) : NAN,
               binmean(proj(f, "CaloFlow_p_v2_sepd_ALL", Form("t3%d%s", lo, lab.c_str())), lo, hi), binmean(v, lo, hi));
      both(buf);
    }
    snprintf(buf, sizeof(buf), "%2d-%2d%% sim truth v2 %.4f (x 0.63 = %.4f)\n", lo, hi, binmean(truth, lo, hi), 0.63 * binmean(truth, lo, hi));
    both(buf);
  }

  // ---- page 3: calo plane vs sEPD plane
  {
    c.Clear();
    c.Divide(2, 2);
    c.cd(1);
    TLegend *l = mkleg(0.5, 0.65, 0.88, 0.88);
    std::vector<TH1 *> hs;
    for (int s = 0; s < 4; ++s)
    {
      TH1D *hd = cos2_vs_cent(fd, std::string("CaloFlow_h2_dpsi_sepd_") + kSlotD[s], "d");
      TH1D *hm = cos2_vs_cent(fs, std::string("CaloFlow_h2_dpsi_sepd_") + kSlotD[s], "s");
      sty(hd, kSlotColD[s], 20);
      sty(hm, kSlotColD[s], 24);
      hs.push_back(hd);
      hs.push_back(hm);
      l->AddEntry(hd, Form("%s (filled: %s, open: sim)", kSlotD[s], data), "p");
    }
    autorange(hs, 0.1, true);
    hs[0]->SetTitle("<cos 2(#Psi_{2}^{calo} - #Psi_{2}^{sEPD})> per layer;centrality (%);");
    hs[0]->Draw("E1");
    for (size_t i = 1; i < hs.size(); ++i) hs[i]->Draw("E1 same");
    l->Draw();
    c.cd(2);
    TH1D *snd = proj(fd, "CaloFlow_p_res_selfSN", "p3d");
    TH1D *sns = proj(fs, "CaloFlow_p_res_selfSN", "p3s");
    sty(snd, kData, 20);
    sty(sns, kSim, 24);
    autorange({snd, sns}, 0.1, true);
    snd->SetTitle("calo ALL sub-events: <cos 2(#Psi_{2}^{S} - #Psi_{2}^{N})>;centrality (%);");
    snd->Draw("E1");
    sns->Draw("E1 same");
    TLegend *l2 = mkleg(0.55, 0.75, 0.88, 0.88);
    l2->AddEntry(snd, dlab.c_str(), "p");
    l2->AddEntry(sns, slab, "p");
    l2->Draw();
    for (int k = 0; k < 2; ++k)
    {
      c.cd(3 + k);
      const int lo = k == 0 ? 10 : 30, hi = k == 0 ? 30 : 50;
      TH1D *hd = cproj(fd, "CaloFlow_h2_dpsi_sepd_ALL", lo, hi, Form("p3dd%d", k));
      TH1D *hm = cproj(fs, "CaloFlow_h2_dpsi_sepd_ALL", lo, hi, Form("p3ds%d", k));
      for (auto *h : {hd, hm})
        if (h->Integral() > 0) h->Scale(1. / h->Integral());
      sty(hd, kData, 20);
      sty(hm, kSim, 24);
      hd->SetMinimum(0);
      hd->SetMaximum(1.4 * std::max(hd->GetMaximum(), hm->GetMaximum()));
      hd->SetTitle(Form("%d-%d%%: #Psi_{2}^{calo ALL} - #Psi_{2}^{sEPD};#Delta#Psi_{2} (rad);fraction of events", lo, hi));
      hd->Draw("hist");
      hm->Draw("hist same");
      TLegend *l3 = mkleg(0.6, 0.75, 0.88, 0.88);
      l3->AddEntry(hd, Form("%s <cos2> %.3f", data, mean_cos2(hd)), "l");
      l3->AddEntry(hm, Form("sim <cos2> %.3f", mean_cos2(hm)), "l");
      l3->Draw();
    }
    c.Print(pdf.c_str());
  }
  both("\n==== <cos 2(Psi_calo - Psi_sEPD)>   [CEMC HCALIN HCALOUT ALL] and calo ALL S-N\n");
  for (const auto &[lo, hi] : kClsD)
  {
    for (auto [f, lab] : std::vector<std::pair<TFile *, std::string>>{{fd, dlab}, {fs, "mb sim"}})
    {
      snprintf(buf, sizeof(buf), "%2d-%2d%% %-10s", lo, hi, lab.c_str());
      both(buf);
      for (int s = 0; s < 4; ++s)
      {
        snprintf(buf, sizeof(buf), " %.3f", mean_cos2(cproj(f, std::string("CaloFlow_h2_dpsi_sepd_") + kSlotD[s], lo, hi, Form("t3%d%d%s", lo, s, lab.c_str()))));
        both(buf);
      }
      snprintf(buf, sizeof(buf), " | calo S-N %.3f\n", binmean(proj(f, "CaloFlow_p_res_selfSN", Form("t4%d%s", lo, lab.c_str())), lo, hi));
      both(buf);
    }
  }

  // ---- page 4: per-event v2
  {
    c.Clear();
    c.Divide(2, 2);
    for (int k = 0; k < 2; ++k)
    {
      c.cd(1 + k);
      const char *plane = k == 0 ? "sepd" : "self";
      TLegend *l = mkleg(0.55, 0.65, 0.88, 0.88);
      std::vector<TH1D *> hs;
      for (auto [lo, hi, st] : std::vector<std::tuple<int, int, int>>{{10, 30, 1}, {50, 80, 2}})
      {
        TH1D *hd = cproj(fd, std::string("CaloFlow_h2_v2evt_") + plane, lo, hi, Form("p4d%d%d", k, lo));
        TH1D *hm = cproj(fs, std::string("CaloFlow_h2_v2evt_") + plane, lo, hi, Form("p4s%d%d", k, lo));
        for (auto *h : {hd, hm})
          if (h->Integral() > 0) h->Scale(1. / h->Integral());
        sty(hd, kData, 20);
        sty(hm, kSim, 24);
        hd->SetLineStyle(st);
        hm->SetLineStyle(st);
        hs.push_back(hd);
        hs.push_back(hm);
        l->AddEntry(hd, Form("%s %d-%d%%", data, lo, hi), "l");
        l->AddEntry(hm, Form("sim %d-%d%%", lo, hi), "l");
      }
      double mx = 0;
      for (auto *h : hs) mx = std::max(mx, h->GetMaximum());
      hs[0]->SetMaximum(1.3 * mx);
      hs[0]->SetMinimum(0);
      hs[0]->SetTitle(k == 0 ? "calo ALL v2 of one event wrt #Psi_{2}^{sEPD};v2;fraction of events" : "calo ALL |q_{2}| of one event (own plane);|q_{2}|;fraction of events");
      if (k == 1) hs[0]->GetXaxis()->SetRangeUser(0, 0.5);
      hs[0]->Draw("hist");
      for (size_t i = 1; i < hs.size(); ++i) hs[i]->Draw("hist same");
      l->Draw();
    }
    c.cd(3);
    TH1D *fd_ = proj(fd, "CaloFlow_p_fneg_sepd_ALL", "p4fd");
    TH1D *fs_ = proj(fs, "CaloFlow_p_fneg_sepd_ALL", "p4fs");
    sty(fd_, kData, 20);
    sty(fs_, kSim, 24);
    autorange({fd_, fs_}, 0.1, true);
    fd_->SetTitle("fraction of events with v2{sEPD} < 0 (calo ALL);centrality (%);fraction");
    fd_->Draw("E1");
    fs_->Draw("E1 same");
    TLegend *l3 = mkleg(0.55, 0.75, 0.88, 0.88);
    l3->AddEntry(fd_, dlab.c_str(), "p");
    l3->AddEntry(fs_, slab, "p");
    l3->Draw();
    c.cd(4);
    TLegend *l4 = mkleg(0.12, 0.7, 0.5, 0.88);
    std::vector<TH1 *> hs;
    for (int s = 0; s < 4; ++s)
    {
      TH1D *h = proj(fd, std::string("CaloFlow_p_fbig_") + kSlotD[s], "p4b");
      sty(h, kSlotColD[s], 20);
      hs.push_back(h);
      l4->AddEntry(h, kSlotD[s], "p");
    }
    autorange(hs, 0.1, true);
    hs[0]->SetTitle((dlab + ": fraction of events with |q_{2}| > 0.5 (before the failure flag);centrality (%);fraction").c_str());
    hs[0]->Draw("E1");
    for (int s = 1; s < 4; ++s) hs[s]->Draw("E1 same");
    l4->Draw();
    c.Print(pdf.c_str());
  }

  // ---- page 5: masking in data
  {
    c.Clear();
    c.Divide(3, 2);
    const std::vector<std::pair<std::string, std::string>> prof = {
        {"CaloFlow_p_nreg_int", "internal regions per event;centrality (%);regions"},
        {"CaloFlow_p_maskfrac", "masked fraction of good towers;centrality (%);fraction"},
        {"CaloFlow_Iter_p_nreg_ext", "iterative seeds per event;centrality (%);seeds"}};
    for (size_t k = 0; k < prof.size(); ++k)
    {
      c.cd(k + 1);
      TH1D *hd = proj(fd, prof[k].first, Form("p5d%zu", k));
      TH1D *hm = proj(fs, prof[k].first, Form("p5s%zu", k));
      sty(hd, kData, 20);
      sty(hm, kSim, 24);
      autorange({hd, hm}, 0.1, true);
      hd->SetTitle(prof[k].second.c_str());
      hd->Draw("E1");
      hm->Draw("E1 same");
      TLegend *l = mkleg(0.55, 0.75, 0.88, 0.88);
      l->AddEntry(hd, dlab.c_str(), "p");
      l->AddEntry(hm, slab, "p");
      l->Draw();
    }
    // region E_T spectra per event, two classes
    c.cd(4);
    gPad->SetLogy();
    TLegend *l4 = mkleg(0.5, 0.65, 0.88, 0.88);
    bool first = true;
    for (auto [lo, hi, st] : std::vector<std::tuple<int, int, int>>{{0, 10, 1}, {10, 30, 2}})
    {
      for (auto [f, col, lab] : std::vector<std::tuple<TFile *, int, std::string>>{{fd, kData, dlab}, {fs, kSim, "sim"}})
      {
        TH1D *h = cproj(f, "CaloFlow_h2_reg_all", lo, hi, Form("p5e%d%s", lo, lab.c_str()));
        auto *ev = dynamic_cast<TH2D *>(f->Get("CaloFlow_h2_v2evt_self"));
        const double nev = ev ? ev->Integral(1, ev->GetNbinsX() + 1, ev->GetYaxis()->FindBin(lo + 0.5), ev->GetYaxis()->FindBin(hi - 0.5)) : 0;
        if (nev > 0) h->Scale(1. / nev);
        sty(h, col, 20);
        h->SetLineStyle(st);
        h->SetTitle("internal region window E_{T} (per selected event);window E_{T} (GeV);regions per event per GeV");
        h->SetMinimum(1e-5);
        h->Draw(first ? "hist" : "hist same");
        first = false;
        l4->AddEntry(h, Form("%s %d-%d%%", lab.c_str(), lo, hi), "l");
      }
    }
    l4->Draw();
    // significance and eta
    for (int k = 0; k < 2; ++k)
    {
      c.cd(5 + k);
      const std::string name = k == 0 ? "CaloFlow_h_reg_sig" : "CaloFlow_h_reg_eta";
      auto *hd = dynamic_cast<TH1D *>(fd->Get(name.c_str()));
      auto *hm = dynamic_cast<TH1D *>(fs->Get(name.c_str()));
      if (!hd || !hm) continue;
      hd = static_cast<TH1D *>(hd->Clone((name + "_d").c_str()));
      hm = static_cast<TH1D *>(hm->Clone((name + "_s").c_str()));
      for (auto *h : {hd, hm})
        if (h->Integral() > 0) h->Scale(1. / h->Integral());
      sty(hd, kData, 20);
      sty(hm, kSim, 24);
      hd->SetMinimum(0);
      hd->SetMaximum(1.3 * std::max(hd->GetMaximum(), hm->GetMaximum()));
      hd->SetTitle(k == 0 ? "internal regions: E_{T} / #sigma (all centralities);E_{T} / #sigma;fraction" : "internal regions: #eta (all centralities);#eta;fraction");
      if (k == 0) hd->GetXaxis()->SetRangeUser(0, 20);
      hd->Draw("hist");
      hm->Draw("hist same");
      TLegend *l = mkleg(0.55, 0.75, 0.88, 0.88);
      l->AddEntry(hd, dlab.c_str(), "l");
      l->AddEntry(hm, slab, "l");
      l->Draw();
    }
    c.Print(pdf.c_str());
    c.cd(4);
    gPad->SetLogy(0);
  }
  both("\n==== masking   [internal regions/event | masked fraction | iterative seeds/event]\n");
  for (const auto &[lo, hi] : kClsD)
  {
    for (auto [f, lab] : std::vector<std::pair<TFile *, std::string>>{{fd, dlab}, {fs, "mb sim"}})
    {
      const char *u = lab.c_str();
      snprintf(buf, sizeof(buf), "%2d-%2d%% %-10s %.2f | %.3f | %.2f\n", lo, hi, u, binmean(proj(f, "CaloFlow_p_nreg_int", Form("t5a%d%s", lo, u)), lo, hi, true),
               binmean(proj(f, "CaloFlow_p_maskfrac", Form("t5b%d%s", lo, u)), lo, hi, true), binmean(proj(f, "CaloFlow_Iter_p_nreg_ext", Form("t5c%d%s", lo, u)), lo, hi, true));
      both(buf);
    }
  }

  // ---- page 6: health
  {
    c.Clear();
    c.Divide(2, 2);
    const std::vector<std::pair<std::string, std::string>> prof = {
        {"CaloFlow_p_fail", "failure fraction;centrality (%);fraction"},
        {"CaloFlow_p_conv", "converged fraction;centrality (%);fraction"},
        {"CaloFlow_p_niter", "iterations;centrality (%);iterations"},
        {"CaloFlow_p_q2err", "statistical error of q_{2} (ALL);centrality (%);#sigma(q_{2})"}};
    for (size_t k = 0; k < prof.size(); ++k)
    {
      c.cd(k + 1);
      TH1D *hd = proj(fd, prof[k].first, Form("p6d%zu", k));
      TH1D *hm = proj(fs, prof[k].first, Form("p6s%zu", k));
      sty(hd, kData, 20);
      sty(hm, kSim, 24);
      autorange({hd, hm}, 0.1, true);
      hd->SetTitle(prof[k].second.c_str());
      hd->Draw("E1");
      hm->Draw("E1 same");
      TLegend *l = mkleg(0.55, 0.75, 0.88, 0.88);
      l->AddEntry(hd, dlab.c_str(), "p");
      l->AddEntry(hm, slab, "p");
      l->Draw();
    }
    c.Print(pdf.c_str());
  }
  both("\n==== health   [failure | converged | iterations | q2 error ALL]\n");
  for (const auto &[lo, hi] : kClsD)
  {
    for (auto [f, lab] : std::vector<std::pair<TFile *, std::string>>{{fd, dlab}, {fs, "mb sim"}})
    {
      const char *u = lab.c_str();
      snprintf(buf, sizeof(buf), "%2d-%2d%% %-10s %.3f | %.4f | %.2f | %.4f\n", lo, hi, u, binmean(proj(f, "CaloFlow_p_fail", Form("t6a%d%s", lo, u)), lo, hi, true),
               binmean(proj(f, "CaloFlow_p_conv", Form("t6b%d%s", lo, u)), lo, hi, true), binmean(proj(f, "CaloFlow_p_niter", Form("t6c%d%s", lo, u)), lo, hi, true),
               binmean(proj(f, "CaloFlow_p_q2err", Form("t6d%d%s", lo, u)), lo, hi));
      both(buf);
    }
  }

  c.Print((pdf + "]").c_str());
  fclose(out);
  printf("caloflow_data_summary: wrote %s and %s.txt\n", pdf.c_str(), outbase);
}
