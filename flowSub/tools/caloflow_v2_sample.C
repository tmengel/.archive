// Calorimeter v2 of one simulated sample, wrt the truth reaction plane and the sEPD plane, with the number-weighted
// HIJING truth v2 as the reference.
//
//   root -l -b -q 'tools/caloflow_v2_sample.C("<ana dir>", "<out base>", "jet30")'
//
// Reads HISTS_CALOFLOW_ANA_<sample>.root and writes <out base>.pdf/.txt. Embedded samples use CaloFlow_Truth
// (R = 0.4 cones around the PYTHIA truth jets, pT > 5 GeV); MB uses CaloFlow_NoRej (no embedded jet to mask).
// The truth is the HIJING particles only (|eta| < 1.1, final state), so it is the flow the calorimeter should see
// once the embedded jet is removed.
//   number-weighted truth = sum cos 2(phi - Psi2) / N over all HIJING particles (kTruthFirstPtBin = 1 would drop the
//   0-0.5 GeV bin), rebuilt from the per-pT-bin sums; the
//   E_T-weighted p_truth_v2 is only used for the statistical errors)
//
// Pages
//   1  ALL layers: truth, calo v2{RP}, v2{sEPD} raw and / R; calo / truth
//   2  per layer: v2{RP} and v2{sEPD}/R with the truth, and calo{RP} / truth per layer
//   3  HIJING truth v2 vs pT in the four centrality classes, and the share of particles per pT bin
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TProfile.h>
#include <TStyle.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace
{
  const std::vector<std::pair<int, int>> kClsS = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const char *kSlotS[4] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
  const int kSlotColS[4] = {kRed + 1, kOrange + 1, kBlue + 1, kBlack};
  // CaloFlowTree default truth pT bins
  const std::vector<double> kPtEdgesS = {0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 20.0};
  const int kTruthFirstPtBin = 0;  // first truth pT bin used (0 = all pT; 1 would be pT > 0.5 GeV)
  TFile *FS = nullptr;

  TH1D *projS(const std::string &n, const std::string &tag)
  {
    auto *p = dynamic_cast<TProfile *>(FS->Get(n.c_str()));
    return p ? p->ProjectionX((n + "_" + tag).c_str()) : nullptr;
  }
  double res_chiS(double chi)
  {
    const double x = chi * chi / 2;
    return std::sqrt(M_PI) / 2 * chi * std::exp(-x) * (TMath::BesselI0(x) + TMath::BesselI1(x));
  }
  double res_fullS(double cosAB)
  {
    if (!(cosAB > 0)) return NAN;
    const double rsub = std::sqrt(cosAB);
    double lo = 0, hi = 10;
    for (int i = 0; i < 60; ++i)
    {
      const double mid = 0.5 * (lo + hi);
      (res_chiS(mid) < rsub ? lo : hi) = mid;
    }
    return res_chiS(std::sqrt(2.) * 0.5 * (lo + hi));
  }
  TH1D *corrS(const std::string &inst, const std::string &slot, const std::string &tag)
  {
    TH1D *v = projS(inst + "_p_v2_sepd_" + slot, tag + "_raw");
    TH1D *sn = projS("p_res_sepdSN", tag + "_sn");
    if (!v || !sn) return nullptr;
    TH1D *r = static_cast<TH1D *>(v->Clone(("corr_" + slot + tag).c_str()));
    for (int b = 1; b <= r->GetNbinsX(); ++b)
    {
      const double c = sn->GetBinContent(b), e = sn->GetBinError(b);
      const double R = res_fullS(c);
      if (!std::isfinite(R) || R < 0.05 || v->GetBinContent(b) == 0)
      {
        r->SetBinContent(b, 0);
        r->SetBinError(b, 0);
        continue;
      }
      const double dR = 0.5 * std::abs(res_fullS(c + e) - res_fullS(std::max(c - e, 1e-6)));
      const double y = v->GetBinContent(b) / R;
      r->SetBinContent(b, y);
      r->SetBinError(b, std::abs(y) * std::hypot(v->GetBinError(b) / v->GetBinContent(b), std::isfinite(dR) ? dR / R : 0));
    }
    return r;
  }
  // number-weighted HIJING truth v2 per centrality bin, from the per-pT-bin sums (sum over pT bins of N v2 / N),
  // skipping the lowest kTruthFirstPtBin bins (pT < kPtEdgesS[kTruthFirstPtBin])
  TH1D *numweighted(const std::string &tag)
  {
    auto *v = dynamic_cast<TH2D *>(FS->Get("h_truth_pt_v2"));
    auto *n = dynamic_cast<TH2D *>(FS->Get("h_truth_pt_n"));
    auto *ref = dynamic_cast<TProfile *>(FS->Get("p_truth_v2"));
    if (!v || !n || !ref) return nullptr;
    TH1D *r = ref->ProjectionX(("truth_num_" + tag).c_str());
    r->Reset();
    for (int b = 1; b <= r->GetNbinsX(); ++b)
    {
      const int y = v->GetYaxis()->FindBin(r->GetBinCenter(b));
      const double sn = n->Integral(1 + kTruthFirstPtBin, n->GetNbinsX(), y, y);
      if (sn <= 0) continue;
      r->SetBinContent(b, v->Integral(1 + kTruthFirstPtBin, v->GetNbinsX(), y, y) / sn);
      // statistical error scaled from the E_T-weighted profile (same events, similar per-event spread)
      r->SetBinError(b, ref->GetBinError(b));
    }
    return r;
  }
  TH1D *ratioS(TH1D *a, TH1D *b, const std::string &name)
  {
    if (!a || !b) return nullptr;
    TH1D *r = static_cast<TH1D *>(a->Clone(name.c_str()));
    for (int i = 1; i <= r->GetNbinsX(); ++i)
    {
      const double x = a->GetBinContent(i), y = b->GetBinContent(i);
      if (x == 0 || y == 0)
      {
        r->SetBinContent(i, 0);
        r->SetBinError(i, 0);
        continue;
      }
      r->SetBinContent(i, x / y);
      r->SetBinError(i, std::abs(x / y) * std::hypot(a->GetBinError(i) / x, b->GetBinError(i) / y));
    }
    return r;
  }
  void styS(TH1 *h, int col, int mk, int ls = 1, bool cent = true)
  {
    if (!h) return;
    h->SetStats(false);
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(1.0);
    h->SetLineStyle(ls);
    if (cent) h->GetXaxis()->SetRangeUser(0, 80);
  }
  TLegend *legS(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  double clsS(TH1D *h, int lo, int hi)
  {
    if (!h) return NAN;
    double sw = 0, s = 0;
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double c = h->GetBinCenter(b), e = h->GetBinError(b);
      if (c < lo || c >= hi || e <= 0) continue;
      sw += 1 / (e * e);
      s += h->GetBinContent(b) / (e * e);
    }
    return sw > 0 ? s / sw : NAN;
  }
}  // namespace

void caloflow_v2_sample(const char *anadir, const char *outbase, const char *sample = "jet30")
{
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.045);
  gStyle->SetLegendTextSize(0.032);
  gStyle->SetPaperSize(28, 20);
  const std::string s = sample;
  FS = TFile::Open((std::string(anadir) + "/HISTS_CALOFLOW_ANA_" + s + ".root").c_str());
  if (!FS || FS->IsZombie())
  {
    printf("caloflow_v2_sample: no histograms for %s\n", sample);
    return;
  }
  const bool emb = s != "mb";
  const std::string inst = emb ? "CaloFlow_Truth" : "CaloFlow_NoRej";
  const std::string what = emb ? s + " embedded, truth-jet mask" : "HIJING MB, no rejection";
  const std::string pdf = std::string(outbase) + ".pdf";
  FILE *out = fopen((std::string(outbase) + ".txt").c_str(), "w");
  char buf[1024];
  auto both = [&](const char *t)
  {
    printf("%s", t);
    fprintf(out, "%s", t);
  };

  TCanvas c("cs", "cs", 1400, 1000);
  c.Print((pdf + "[").c_str());

  TH1D *tnum = numweighted("p1");
  TH1D *rp = projS(inst + "_p_v2_rp_ALL", "p1");
  TH1D *raw = projS(inst + "_p_v2_sepd_ALL", "p1");
  TH1D *cor = corrS(inst, "ALL", "p1");

  // ---- page 1
  {
    c.Clear();
    c.Divide(2, 1);
    c.cd(1);
    styS(tnum, kGray + 2, 0, 2);
    tnum->SetLineWidth(2);
    styS(rp, kBlack, 20);
    styS(raw, kAzure + 1, 24);
    styS(cor, kAzure + 2, 21);
    tnum->SetMinimum(0);
    tnum->SetMaximum(0.14);
    tnum->SetTitle((what + ": v2, ALL layers;centrality (%);v_{2}").c_str());
    tnum->Draw("hist");
    rp->Draw("E1 same");
    raw->Draw("E1 same");
    if (cor) cor->Draw("E1 same");
    auto *l = legS(0.15, 0.66, 0.6, 0.88);
    l->AddEntry(tnum, "HIJING truth v2", "l");
    l->AddEntry(rp, "calo v2 wrt #Psi_{2}^{RP} (truth)", "p");
    l->AddEntry(raw, "calo v2 wrt #Psi_{2}^{sEPD}, raw", "p");
    if (cor) l->AddEntry(cor, "calo v2{sEPD} / R_{sEPD}", "p");
    l->Draw();

    c.cd(2);
    struct R { TH1D *a, *b; const char *lab; int col, mk; };
    const std::vector<R> rs = {{rp, tnum, "calo v2{RP} / truth", kBlack, 20},
                               {cor, tnum, "calo v2{sEPD}/R / truth", kAzure + 2, 21}};
    auto *l2 = legS(0.15, 0.7, 0.6, 0.88);
    bool first = true;
    int k = 0;
    for (const auto &r : rs)
    {
      TH1D *h = ratioS(r.a, r.b, Form("r1_%d", k++));
      if (!h) continue;
      styS(h, r.col, r.mk);
      h->SetMinimum(0.4);
      h->SetMaximum(1.5);
      h->SetTitle((what + ": calo / truth;centrality (%);ratio").c_str());
      h->Draw(first ? "E1" : "E1 same");
      first = false;
      l2->AddEntry(h, r.lab, "p");
    }
    TLine one(0, 1, 80, 1);
    one.SetLineStyle(2);
    one.DrawClone();
    l2->Draw();
    c.Print(pdf.c_str());
  }

  // ---- page 2: per layer
  {
    c.Clear();
    c.Divide(3, 1);
    for (int k = 0; k < 2; ++k)
    {
      c.cd(1 + k);
      auto *l = legS(0.15, 0.68, 0.6, 0.88);
      TH1D *t = static_cast<TH1D *>(tnum->Clone(Form("tnum_l%d", k)));
      t->SetMinimum(0);
      t->SetMaximum(0.14);
      t->SetTitle(Form("%s: %s per layer;centrality (%%);v_{2}", what.c_str(), k == 0 ? "v2 wrt #Psi_{2}^{RP}" : "v2{sEPD} / R"));
      t->Draw("hist");
      l->AddEntry(t, "HIJING truth v2", "l");
      for (int sl = 0; sl < 4; ++sl)
      {
        TH1D *h = k == 0 ? projS(inst + "_p_v2_rp_" + kSlotS[sl], "p2") : corrS(inst, kSlotS[sl], "p2");
        if (!h) continue;
        styS(h, kSlotColS[sl], sl == 3 ? 20 : 24);
        h->Draw("E1 same");
        l->AddEntry(h, kSlotS[sl], "p");
      }
      l->Draw();
    }
    c.cd(3);
    auto *l = legS(0.15, 0.7, 0.6, 0.88);
    bool first = true;
    for (int sl = 0; sl < 4; ++sl)
    {
      TH1D *h = ratioS(projS(inst + "_p_v2_rp_" + kSlotS[sl], "p2r"), tnum, Form("rl_%d", sl));
      if (!h) continue;
      styS(h, kSlotColS[sl], sl == 3 ? 20 : 24);
      h->SetMinimum(0.4);
      h->SetMaximum(1.2);
      h->SetTitle("calo v2{RP} / HIJING truth v2, per layer;centrality (%);ratio");
      h->Draw(first ? "E1" : "E1 same");
      first = false;
      l->AddEntry(h, kSlotS[sl], "p");
    }
    l->Draw();
    c.Print(pdf.c_str());
  }

  // ---- page 3: truth v2(pT)
  auto *hv = dynamic_cast<TH2D *>(FS->Get("h_truth_pt_v2"));
  auto *hn = dynamic_cast<TH2D *>(FS->Get("h_truth_pt_n"));
  const int npt = static_cast<int>(kPtEdgesS.size()) - 1;
  std::vector<TH1D *> v2pt, share;
  {
    c.Clear();
    c.Divide(2, 1);
    const int cols[4] = {kRed + 1, kOrange + 1, kGreen + 2, kBlue + 1};
    for (size_t k = 0; k < kClsS.size(); ++k)
    {
      const auto [lo, hi] = kClsS[k];
      const int y1 = hv->GetYaxis()->FindBin(lo + 0.5), y2 = hv->GetYaxis()->FindBin(hi - 0.5);
      auto *a = new TH1D(Form("v2pt_%zu", k), "HIJING truth v2 (number-weighted) vs p_{T};p_{T} (GeV);v_{2}", npt, kPtEdgesS.data());
      auto *b = new TH1D(Form("share_%zu", k), "share of HIJING particles per p_{T} bin;p_{T} (GeV);fraction", npt, kPtEdgesS.data());
      const double ntot = hn->Integral(1, npt, y1, y2);
      for (int i = 1; i <= npt; ++i)
      {
        const double nn = hn->Integral(i, i, y1, y2);
        if (nn <= 0) continue;
        a->SetBinContent(i, hv->Integral(i, i, y1, y2) / nn);
        b->SetBinContent(i, nn / ntot);
      }
      styS(a, cols[k], 20, 1, false);
      styS(b, cols[k], 20, 1, false);
      a->GetXaxis()->SetRangeUser(0, 10);
      b->GetXaxis()->SetRangeUser(0, 10);
      v2pt.push_back(a);
      share.push_back(b);
    }
    c.cd(1);
    auto *l = legS(0.6, 0.7, 0.88, 0.88);
    for (size_t k = 0; k < v2pt.size(); ++k)
    {
      v2pt[k]->SetMinimum(0);
      v2pt[k]->SetMaximum(0.3);
      v2pt[k]->Draw(k == 0 ? "hist" : "hist same");
      l->AddEntry(v2pt[k], Form("%d-%d%%", kClsS[k].first, kClsS[k].second), "l");
    }
    l->Draw();
    c.cd(2);
    gPad->SetLogy();
    for (size_t k = 0; k < share.size(); ++k)
    {
      share[k]->SetMinimum(1e-5);
      share[k]->SetMaximum(2);
      share[k]->Draw(k == 0 ? "hist" : "hist same");
    }
    l->Draw();
    c.Print(pdf.c_str());
  }
  c.Print((pdf + "]").c_str());

  snprintf(buf, sizeof(buf), "==== %s (%s), ALL layers, classes 0-10 10-30 30-50 50-80 %%\n", what.c_str(), inst.c_str());
  both(buf);
  both("class   | truth   | v2{RP}  | v2{sEPD} raw | v2{sEPD}/R | R_sEPD | RP/truth | sEPD/R/truth\n");
  TH1D *sn = projS("p_res_sepdSN", "txt");
  for (const auto &[lo, hi] : kClsS)
  {
    const double tn = clsS(tnum, lo, hi), r = clsS(rp, lo, hi), cr = clsS(cor, lo, hi);
    snprintf(buf, sizeof(buf), "%2d-%2d%%  | %.4f  | %.4f  | %.4f       | %.4f     | %.3f  | %.3f    | %.3f\n", lo, hi, tn, r, clsS(raw, lo, hi), cr,
             res_fullS(clsS(sn, lo, hi)), r / tn, cr / tn);
    both(buf);
  }
  both("\nper layer, v2{RP} / truth:\n");
  for (int sl = 0; sl < 4; ++sl)
  {
    TH1D *h = projS(inst + "_p_v2_rp_" + kSlotS[sl], "txtl");
    snprintf(buf, sizeof(buf), "%-8s", kSlotS[sl]);
    both(buf);
    for (const auto &[lo, hi] : kClsS)
    {
      snprintf(buf, sizeof(buf), " %.3f", clsS(h, lo, hi) / clsS(tnum, lo, hi));
      both(buf);
    }
    both("\n");
  }
  both("\nHIJING truth v2 (number-weighted) per pT bin [share of particles]:\n");
  for (size_t k = 0; k < kClsS.size(); ++k)
  {
    snprintf(buf, sizeof(buf), "%2d-%2d%%:", kClsS[k].first, kClsS[k].second);
    both(buf);
    for (int i = 1; i <= npt; ++i)
    {
      snprintf(buf, sizeof(buf), " %g-%g: %.3f [%.3f]", kPtEdgesS[i - 1], kPtEdgesS[i], v2pt[k]->GetBinContent(i), share[k]->GetBinContent(i));
      both(buf);
    }
    both("\n");
  }
  fclose(out);
  printf("caloflow_v2_sample: wrote %s and %s.txt\n", pdf.c_str(), outbase);
}
