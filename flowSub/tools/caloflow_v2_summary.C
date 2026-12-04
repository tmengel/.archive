// Calorimeter v2 with the truth-jet oracle mask, wrt the truth reaction plane and the sEPD plane, HIJING MB and
// the embedded jet samples.
//
//   root -l -b -q 'tools/caloflow_v2_summary.C("<ana dir>", "<out base>")'
//
// Reads the merged HISTS_CALOFLOW_ANA_<sample>.root (mb, jet10, jet20, jet30) and writes <out base>.pdf/.txt.
// Instances: jet samples use CaloFlow_Truth (R = 0.4 cones around the PYTHIA truth jets, pT > 5 GeV); MB has no
// embedded jet, so the oracle masks nothing there and the MB curve is CaloFlow_NoRej.
// v2{sEPD} is shown raw and divided by the full-event sEPD resolution from the S-N sub-events (k = 1 resolution
// function, validated against the true resolution in sim).
//
// Pages
//   1  per sample: calo v2 ALL wrt Psi2^RP, v2{sEPD} raw, v2{sEPD}/R, and the HIJING truth v2 (E_T weighted)
//   2  all samples overlaid: v2{RP}, v2{sEPD}/R, and both divided by MB (closure of the oracle: 1 = no residual
//      non-flow), plus calo / truth
//   3  per layer (CEMC, HCALIN, HCALOUT, ALL): v2{RP} and v2{sEPD}/R, all samples
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TMath.h>
#include <TProfile.h>
#include <TStyle.h>
#include <TSystem.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <vector>

namespace
{
  const std::vector<std::string> kSamplesV = {"mb", "jet10", "jet20", "jet30"};
  const std::vector<std::pair<int, int>> kClsV = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const char *kSlotV[4] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
  std::map<std::string, TFile *> FV;

  int colV(const std::string &s)
  {
    if (s == "mb") return kBlack;
    if (s == "jet10") return kBlue + 1;
    if (s == "jet20") return kGreen + 2;
    return kRed + 1;
  }
  int mkV(const std::string &s)
  {
    if (s == "mb") return 20;
    if (s == "jet10") return 21;
    if (s == "jet20") return 22;
    return 33;
  }
  std::string instV(const std::string &s) { return s == "mb" ? "CaloFlow_NoRej" : "CaloFlow_Truth"; }
  std::string labV(const std::string &s) { return s == "mb" ? "HIJING MB (no jet to mask)" : s + " embedded, truth-jet mask"; }

  TH1D *projV(const std::string &s, const std::string &n, const std::string &tag)
  {
    auto it = FV.find(s);
    auto *p = it == FV.end() ? nullptr : dynamic_cast<TProfile *>(it->second->Get(n.c_str()));
    return p ? p->ProjectionX((n + "_" + s + "_" + tag).c_str()) : nullptr;
  }

  double res_chiV(double chi)
  {
    const double x = chi * chi / 2;
    return std::sqrt(M_PI) / 2 * chi * std::exp(-x) * (TMath::BesselI0(x) + TMath::BesselI1(x));
  }
  double res_fullV(double cosAB)
  {
    if (!(cosAB > 0)) return NAN;
    const double rsub = std::sqrt(cosAB);
    double lo = 0, hi = 10;
    for (int i = 0; i < 60; ++i)
    {
      const double mid = 0.5 * (lo + hi);
      (res_chiV(mid) < rsub ? lo : hi) = mid;
    }
    return res_chiV(std::sqrt(2.) * 0.5 * (lo + hi));
  }
  // v2{sEPD} / R per centrality bin; R from this sample's own S-N correlation, errors of both propagated
  TH1D *corrV(const std::string &s, const std::string &slot, const std::string &tag)
  {
    TH1D *v = projV(s, instV(s) + "_p_v2_sepd_" + slot, tag + "_raw");
    TH1D *sn = projV(s, "p_res_sepdSN", tag + "_sn");
    if (!v || !sn) return nullptr;
    TH1D *r = static_cast<TH1D *>(v->Clone((std::string("corr_") + s + slot + tag).c_str()));
    for (int b = 1; b <= r->GetNbinsX(); ++b)
    {
      const double c = sn->GetBinContent(b), e = sn->GetBinError(b);
      const double R = res_fullV(c);
      if (!std::isfinite(R) || R < 0.05 || v->GetBinContent(b) == 0)
      {
        r->SetBinContent(b, 0);
        r->SetBinError(b, 0);
        continue;
      }
      const double dR = 0.5 * std::abs(res_fullV(c + e) - res_fullV(std::max(c - e, 1e-6)));
      const double y = v->GetBinContent(b) / R;
      r->SetBinContent(b, y);
      r->SetBinError(b, std::abs(y) * std::hypot(v->GetBinError(b) / v->GetBinContent(b), std::isfinite(dR) ? dR / R : 0));
    }
    return r;
  }
  TH1D *ratioV(TH1D *a, TH1D *b, const std::string &name)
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
  void styV(TH1 *h, int col, int mk, int ls = 1)
  {
    if (!h) return;
    h->SetStats(false);
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(1.0);
    h->SetLineStyle(ls);
    h->GetXaxis()->SetRangeUser(0, 80);
  }
  TLegend *legV(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  // mean of a 10%-binned histogram over [lo, hi) weighted by 1/err^2
  double clsV(TH1D *h, int lo, int hi)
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

void caloflow_v2_summary(const char *anadir, const char *outbase)
{
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.045);
  gStyle->SetLegendTextSize(0.032);
  gStyle->SetPaperSize(28, 20);
  for (const auto &s : kSamplesV)
  {
    const std::string f = std::string(anadir) + "/HISTS_CALOFLOW_ANA_" + s + ".root";
    if (!gSystem->AccessPathName(f.c_str())) FV[s] = TFile::Open(f.c_str());
  }
  const std::string pdf = std::string(outbase) + ".pdf";
  FILE *out = fopen((std::string(outbase) + ".txt").c_str(), "w");
  char buf[1024];
  auto both = [&](const char *t)
  {
    printf("%s", t);
    fprintf(out, "%s", t);
  };

  TCanvas c("cv", "cv", 1400, 1000);
  c.Print((pdf + "[").c_str());

  // ---- page 1: per sample
  {
    c.Clear();
    c.Divide(2, 2);
    int pad = 0;
    for (const auto &s : kSamplesV)
    {
      c.cd(++pad);
      if (!FV.count(s)) continue;
      TH1D *rp = projV(s, instV(s) + "_p_v2_rp_ALL", "p1");
      TH1D *raw = projV(s, instV(s) + "_p_v2_sepd_ALL", "p1");
      TH1D *cor = corrV(s, "ALL", "p1");
      TH1D *tru = projV(s, "p_truth_v2", "p1");
      styV(tru, kGray + 2, 0, 2);
      tru->SetLineWidth(2);
      styV(rp, kBlack, 20);
      styV(raw, kAzure + 1, 24);
      styV(cor, kAzure + 2, 21);
      tru->SetMinimum(0);
      tru->SetMaximum(0.16);
      tru->SetTitle((labV(s) + ": calo v2 (ALL layers);centrality (%);v_{2}").c_str());
      tru->Draw("hist");
      rp->Draw("E1 same");
      raw->Draw("E1 same");
      if (cor) cor->Draw("E1 same");
      auto *l = legV(0.45, 0.65, 0.88, 0.88);
      l->AddEntry(tru, "HIJING truth v2 (E_{T}-weighted)", "l");
      l->AddEntry(rp, "calo v2 wrt #Psi_{2}^{RP} (truth)", "p");
      l->AddEntry(raw, "calo v2 wrt #Psi_{2}^{sEPD}, raw", "p");
      if (cor) l->AddEntry(cor, "calo v2{sEPD} / R_{sEPD}", "p");
      l->Draw();
    }
    c.Print(pdf.c_str());
  }

  // ---- page 2: overlays and ratios to MB
  {
    c.Clear();
    c.Divide(3, 2);
    std::map<std::string, TH1D *> rp, cor, tru;
    for (const auto &s : kSamplesV)
    {
      if (!FV.count(s)) continue;
      rp[s] = projV(s, instV(s) + "_p_v2_rp_ALL", "p2");
      cor[s] = corrV(s, "ALL", "p2");
      tru[s] = projV(s, "p_truth_v2", "p2");
    }
    const char *t[2] = {"calo v2 wrt #Psi_{2}^{RP};centrality (%);v_{2}", "calo v2{sEPD} / R_{sEPD};centrality (%);v_{2}"};
    for (int k = 0; k < 2; ++k)
    {
      auto &m = k == 0 ? rp : cor;
      // value
      c.cd(1 + k);
      auto *l = legV(0.4, 0.68, 0.88, 0.88);
      bool first = true;
      for (const auto &s : kSamplesV)
      {
        TH1D *h = m.count(s) ? m[s] : nullptr;
        if (!h) continue;
        styV(h, colV(s), mkV(s));
        h->SetMinimum(0);
        h->SetMaximum(0.12);
        h->SetTitle(t[k]);
        h->Draw(first ? "E1" : "E1 same");
        first = false;
        l->AddEntry(h, labV(s).c_str(), "p");
      }
      if (tru.count("mb"))
      {
        TH1D *tr = static_cast<TH1D *>(tru["mb"]->Clone(Form("tr_%d", k)));
        styV(tr, kGray + 2, 0, 2);
        tr->SetLineWidth(2);
        tr->Draw("hist same");
        l->AddEntry(tr, "HIJING truth v2", "l");
      }
      l->Draw();
      // ratio to MB
      c.cd(4 + k);
      auto *l2 = legV(0.4, 0.72, 0.88, 0.88);
      first = true;
      for (const auto &s : kSamplesV)
      {
        if (s == "mb" || !m.count(s) || !m.count("mb")) continue;
        TH1D *r = ratioV(m[s], m["mb"], Form("r%d_%s", k, s.c_str()));
        if (!r) continue;
        styV(r, colV(s), mkV(s));
        r->SetMinimum(0.7);
        r->SetMaximum(1.4);
        r->SetTitle(Form("%s, embedded / MB (same HIJING events);centrality (%%);ratio", k == 0 ? "v2 wrt #Psi_{2}^{RP}" : "v2{sEPD} / R"));
        r->Draw(first ? "E1" : "E1 same");
        first = false;
        l2->AddEntry(r, s.c_str(), "p");
      }
      TLine one(0, 1, 80, 1);
      one.SetLineStyle(2);
      one.DrawClone();
      l2->Draw();
    }
    // calo / truth
    c.cd(3);
    {
      auto *l = legV(0.4, 0.68, 0.88, 0.88);
      bool first = true;
      for (const auto &s : kSamplesV)
      {
        if (!rp.count(s) || !tru.count(s)) continue;
        TH1D *r = ratioV(rp[s], tru[s], "ct_" + s);
        styV(r, colV(s), mkV(s));
        r->SetMinimum(0.3);
        r->SetMaximum(1.0);
        r->SetTitle("calo v2{RP} / HIJING truth v2;centrality (%);ratio");
        r->Draw(first ? "E1" : "E1 same");
        first = false;
        l->AddEntry(r, labV(s).c_str(), "p");
      }
      l->Draw();
    }
    // v2{sEPD}/R vs v2{RP}
    c.cd(6);
    {
      auto *l = legV(0.4, 0.68, 0.88, 0.88);
      bool first = true;
      for (const auto &s : kSamplesV)
      {
        if (!rp.count(s) || !cor.count(s)) continue;
        TH1D *r = ratioV(cor[s], rp[s], "sr_" + s);
        if (!r) continue;
        styV(r, colV(s), mkV(s));
        r->SetMinimum(0.7);
        r->SetMaximum(1.4);
        r->SetTitle("v2{sEPD}/R  /  v2{RP};centrality (%);ratio");
        r->Draw(first ? "E1" : "E1 same");
        first = false;
        l->AddEntry(r, labV(s).c_str(), "p");
      }
      TLine one(0, 1, 80, 1);
      one.SetLineStyle(2);
      one.DrawClone();
      l->Draw();
    }
    c.Print(pdf.c_str());

    both("==== calo v2 ALL with the truth-jet oracle (MB: no rejection), classes 0-10 10-30 30-50 50-80 %\n");
    both("     columns: HIJING truth | v2{RP} | v2{sEPD} raw | v2{sEPD}/R | R_sEPD\n");
    for (const auto &s : kSamplesV)
    {
      if (!FV.count(s)) continue;
      TH1D *raw = projV(s, instV(s) + "_p_v2_sepd_ALL", "txt");
      TH1D *sn = projV(s, "p_res_sepdSN", "txt");
      for (const auto &[lo, hi] : kClsV)
      {
        const double R = res_fullV(clsV(sn, lo, hi));
        snprintf(buf, sizeof(buf), "%-6s %2d-%2d%% | %.4f | %.4f | %.4f | %.4f | %.3f\n", s.c_str(), lo, hi, clsV(tru[s], lo, hi), clsV(rp[s], lo, hi),
                 clsV(raw, lo, hi), clsV(cor[s], lo, hi), R);
        both(buf);
      }
    }
    both("\n==== embedded / MB (same HIJING events): v2{RP} | v2{sEPD}/R\n");
    for (const auto &s : kSamplesV)
    {
      if (s == "mb" || !rp.count(s)) continue;
      snprintf(buf, sizeof(buf), "%-6s", s.c_str());
      both(buf);
      for (const auto &[lo, hi] : kClsV)
      {
        snprintf(buf, sizeof(buf), " | %d-%d%%: %.3f %.3f", lo, hi, clsV(rp[s], lo, hi) / clsV(rp["mb"], lo, hi), clsV(cor[s], lo, hi) / clsV(cor["mb"], lo, hi));
        both(buf);
      }
      both("\n");
    }
  }

  // ---- page 3: per layer
  {
    c.Clear();
    c.Divide(4, 2);
    for (int sl = 0; sl < 4; ++sl)
    {
      for (int k = 0; k < 2; ++k)
      {
        c.cd(1 + sl + 4 * k);
        auto *l = legV(0.3, 0.72, 0.88, 0.88);
        bool first = true;
        for (const auto &s : kSamplesV)
        {
          if (!FV.count(s)) continue;
          TH1D *h = k == 0 ? projV(s, instV(s) + "_p_v2_rp_" + kSlotV[sl], "p3") : corrV(s, kSlotV[sl], "p3");
          if (!h) continue;
          styV(h, colV(s), mkV(s));
          h->SetMinimum(0);
          h->SetMaximum(0.12);
          h->SetTitle(Form("%s: %s;centrality (%%);v_{2}", kSlotV[sl], k == 0 ? "v2 wrt #Psi_{2}^{RP}" : "v2{sEPD} / R"));
          h->Draw(first ? "E1" : "E1 same");
          first = false;
          l->AddEntry(h, s.c_str(), "p");
        }
        l->Draw();
      }
    }
    c.Print(pdf.c_str());
  }

  c.Print((pdf + "]").c_str());
  fclose(out);
  printf("caloflow_v2_summary: wrote %s and %s.txt\n", pdf.c_str(), outbase);
}
