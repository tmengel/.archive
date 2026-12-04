// Diagnostics of the jet exclusion (masking) in CaloFlow, simulation and data.
//
//   root -l -b -q 'tools/caloflow_exclusion_summary.C("<ana dir>", "<out base>", "data54912")'
//
// Reads the merged HISTS_CALOFLOW_ANA_<sample>.root (mb, jet10, jet20, jet30, <data>) and writes <out base>.pdf/.txt.
// Methods: CaloFlow = internal flow-aware rejection, CaloFlow_Iter = iterative-method seeds (eta strips),
// CaloFlow_Truth = truth jets (embedded sim only); CaloFlow_NoRej is the reference without exclusion.
//
// Pages
//   1  where the excluded regions are: eta-phi maps (regions per event) and their phi / eta projections
//   2  how many: regions per event, per centrality class; iterations of the internal search
//   3  orientation: fraction of regions within 45 deg of the event plane (0.5 = no preference), vs centrality,
//      relative to the truth plane (sim), the sEPD plane and the calorimeter's own no-rejection plane
//   4  cost: masked fraction of good towers, internal cones vs iterative strips (per layer in the text file)
//   5  effect on v2: v2 - v2(no rejection) (ALL wrt the sEPD plane), mean and RMS vs centrality and vs the
//      number of regions in the event
//   6  agreement of the two methods: internal regions near an iterative seed, seeds near an internal region
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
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
  const std::vector<std::pair<int, int>> kClsE = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const char *kSlotE[4] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
  std::map<std::string, TFile *> FE;
  std::string kDataE;

  int colE(const std::string &s)
  {
    if (s == "mb") return kBlack;
    if (s == "jet10") return kBlue + 1;
    if (s == "jet20") return kGreen + 2;
    if (s == "jet30") return kRed + 1;
    return kMagenta + 1;  // data
  }
  int mkE(const std::string &s) { return s.rfind("data", 0) == 0 ? 20 : 24; }
  std::string labE(const std::string &s) { return s == "mb" ? "HIJING MB sim" : (s.rfind("jet", 0) == 0 ? s + " embedded sim" : s); }

  template <class T>
  T *getE(const std::string &s, const std::string &n)
  {
    auto it = FE.find(s);
    return it == FE.end() ? nullptr : dynamic_cast<T *>(it->second->Get(n.c_str()));
  }
  TLegend *legE(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  void styE(TH1 *h, int col, int mk)
  {
    if (!h) return;
    h->SetStats(false);
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(0.9);
  }
  void rangeE(std::vector<TH1 *> hs, bool zero = true, double xmax = 1e30)
  {
    double lo = 1e30, hi = -1e30;
    for (auto *h : hs)
    {
      if (!h) continue;
      for (int b = 1; b <= h->GetNbinsX(); ++b)
      {
        if ((h->GetBinContent(b) == 0 && h->GetBinError(b) == 0) || h->GetBinCenter(b) > xmax) continue;
        lo = std::min(lo, h->GetBinContent(b) - h->GetBinError(b));
        hi = std::max(hi, h->GetBinContent(b) + h->GetBinError(b));
      }
    }
    if (lo > hi) return;
    if (zero) lo = std::min(lo, 0.);
    for (auto *h : hs)
      if (h)
      {
        h->SetMinimum(lo - 0.05 * (hi - lo));
        h->SetMaximum(hi + 0.6 * (hi - lo));
      }
  }
  double nsel(const std::string &s)
  {
    auto *h = getE<TH1D>(s, "h_events");
    return h ? h->GetBinContent(4) : 0;
  }
  TH1D *projE(const std::string &s, const std::string &n, const std::string &tag)
  {
    auto *p = getE<TProfile>(s, n);
    return p ? p->ProjectionX((n + "_" + s + "_" + tag).c_str()) : nullptr;
  }
  TH1D *cprojE(const std::string &s, const std::string &n, int lo, int hi, const std::string &tag)
  {
    auto *h = getE<TH2D>(s, n);
    if (!h) return nullptr;
    return h->ProjectionX((n + "_" + s + "_" + tag).c_str(), h->GetYaxis()->FindBin(lo + 0.5), h->GetYaxis()->FindBin(hi - 0.5));
  }
  // fraction of a folded |dphi| distribution (0..pi/2) below pi/4, per centrality bin, with binomial error
  TH1D *inplane(const std::string &s, const std::string &n, const std::string &tag)
  {
    auto *h = getE<TH2D>(s, n);
    if (!h) return nullptr;
    TH1D *r = h->ProjectionY((n + "_" + s + "_ip_" + tag).c_str());
    r->Reset();
    const int bq = h->GetXaxis()->FindBin(M_PI / 4 - 1e-6);
    for (int b = 1; b <= h->GetNbinsY(); ++b)
    {
      const double all = h->Integral(1, h->GetNbinsX(), b, b);
      if (all < 20) continue;
      const double f = h->Integral(1, bq, b, b) / all;
      r->SetBinContent(b, f);
      r->SetBinError(b, std::sqrt(f * (1 - f) / all));
    }
    return r;
  }
  double inplane_cls(const std::string &s, const std::string &n, int lo, int hi)
  {
    auto *h = getE<TH2D>(s, n);
    if (!h) return NAN;
    const int y1 = h->GetYaxis()->FindBin(lo + 0.5), y2 = h->GetYaxis()->FindBin(hi - 0.5);
    const double all = h->Integral(1, h->GetNbinsX(), y1, y2);
    return all > 0 ? h->Integral(1, h->GetXaxis()->FindBin(M_PI / 4 - 1e-6), y1, y2) / all : NAN;
  }
  double pmeanE(TProfile *p, int lo, int hi)
  {
    if (!p) return NAN;
    double sw = 0, s = 0;
    for (int b = 1; b <= p->GetNbinsX(); ++b)
    {
      const double c = p->GetBinCenter(b);
      if (c < lo || c >= hi) continue;
      sw += p->GetBinEntries(b);
      s += p->GetBinEntries(b) * p->GetBinContent(b);
    }
    return sw > 0 ? s / sw : NAN;
  }
}  // namespace

void caloflow_exclusion_summary(const char *anadir, const char *outbase, const char *data = "data54912")
{
  gStyle->SetOptStat(0);
  gStyle->SetTitleFontSize(0.045);
  gStyle->SetLegendTextSize(0.03);
  gStyle->SetPaperSize(28, 20);
  gStyle->SetPalette(kBird);
  kDataE = data;
  for (const std::string s : {"mb", "jet10", "jet20", "jet30", kDataE.c_str()})
  {
    const std::string f = std::string(anadir) + "/HISTS_CALOFLOW_ANA_" + s + ".root";
    if (!gSystem->AccessPathName(f.c_str())) FE[s] = TFile::Open(f.c_str());
  }
  const bool have_data = FE.count(kDataE) > 0;
  const std::string pdf = std::string(outbase) + ".pdf";
  FILE *out = fopen((std::string(outbase) + ".txt").c_str(), "w");
  char buf[2048];
  auto both = [&](const char *t)
  {
    printf("%s", t);
    fprintf(out, "%s", t);
  };
  std::vector<std::string> cmp = {"mb", "jet30"};
  if (have_data) cmp.insert(cmp.begin(), kDataE);

  TCanvas c("ce", "ce", 1400, 1000);
  c.Print((pdf + "[").c_str());

  // ---- page 1: maps
  {
    c.Clear();
    c.Divide(3, 2);
    int pad = 0;
    for (const auto &s : cmp)
    {
      c.cd(++pad);
      gPad->SetRightMargin(0.14);
      auto *m = getE<TH2D>(s, "CaloFlow_h2_reg_etaphi");
      if (!m) continue;
      TH2D *mm = static_cast<TH2D *>(m->Clone(("map_" + s).c_str()));
      if (nsel(s) > 0) mm->Scale(1. / nsel(s));
      mm->SetTitle((labE(s) + ": internal regions per event;#eta;#phi").c_str());
      mm->Draw("colz");
    }
    // phi and eta projections, per event, internal regions
    for (int k = 0; k < 2; ++k)
    {
      c.cd(4 + k);
      auto *l = legE(0.55, 0.72, 0.88, 0.88);
      std::vector<TH1 *> hs;
      for (const auto &s : cmp)
      {
        auto *m = getE<TH2D>(s, "CaloFlow_h2_reg_etaphi");
        if (!m) continue;
        TH1D *h = k == 0 ? m->ProjectionY(("phi_" + s).c_str()) : m->ProjectionX(("eta_" + s).c_str());
        if (h->Integral() > 0) h->Scale(1. / h->Integral());
        styE(h, colE(s), mkE(s));
        h->SetTitle(k == 0 ? "internal regions: #phi (normalized);#phi;fraction" : "internal regions: #eta (normalized);#eta;fraction");
        hs.push_back(h);
        l->AddEntry(h, labE(s).c_str(), "l");
      }
      rangeE(hs);
      for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "hist" : "hist same");
      l->Draw();
    }
    // iterative seeds in data (or MB)
    c.cd(6);
    gPad->SetRightMargin(0.14);
    const std::string s6 = have_data ? kDataE : "mb";
    if (auto *m = getE<TH2D>(s6, "CaloFlow_Iter_h2_reg_etaphi"))
    {
      TH2D *mm = static_cast<TH2D *>(m->Clone("map_iter"));
      if (nsel(s6) > 0) mm->Scale(1. / nsel(s6));
      mm->SetTitle((labE(s6) + ": iterative seeds per event;#eta;#phi").c_str());
      mm->Draw("colz");
    }
    c.Print(pdf.c_str());
    // hot-spot check: the largest phi-bin excess over the mean, per sample
    both("==== where the internal regions are: max / mean over the 64 phi bins and over the 48 eta bins (a hot tower shows up as a large ratio)\n");
    for (const auto &s : cmp)
    {
      auto *m = getE<TH2D>(s, "CaloFlow_h2_reg_etaphi");
      if (!m) continue;
      TH1D *hp = m->ProjectionY(("hp_" + s).c_str());
      TH1D *he = m->ProjectionX(("he_" + s).c_str(), 0, -1);
      const double mp = hp->Integral() / hp->GetNbinsX(), me = he->Integral(he->FindBin(-1.0), he->FindBin(1.0)) / (he->FindBin(1.0) - he->FindBin(-1.0) + 1);
      // hottest single (eta, phi) cell relative to the average cell in |eta| < 1
      double cmax = 0, csum = 0;
      int ncell = 0, bx = 0, by = 0;
      for (int ix = m->GetXaxis()->FindBin(-0.99); ix <= m->GetXaxis()->FindBin(0.99); ++ix)
        for (int iy = 1; iy <= m->GetNbinsY(); ++iy)
        {
          const double v = m->GetBinContent(ix, iy);
          csum += v;
          ++ncell;
          if (v > cmax)
          {
            cmax = v;
            bx = ix;
            by = iy;
          }
        }
      snprintf(buf, sizeof(buf), "%-10s %.0f regions | phi max/mean %.2f | eta max/mean %.2f | hottest cell (eta %.2f, phi %.2f) %.1f x the mean cell\n", s.c_str(), m->GetEntries(),
               mp > 0 ? hp->GetMaximum() / mp : NAN, me > 0 ? he->GetMaximum() / me : NAN, m->GetXaxis()->GetBinCenter(bx), m->GetYaxis()->GetBinCenter(by),
               csum > 0 ? cmax / (csum / ncell) : NAN);
      both(buf);
    }
  }

  // ---- page 2: multiplicity
  {
    c.Clear();
    c.Divide(3, 2);
    for (size_t k = 0; k < 3; ++k)
    {
      c.cd(k + 1);
      gPad->SetLogy();
      const auto [lo, hi] = kClsE[k];
      auto *l = legE(0.5, 0.7, 0.88, 0.88);
      bool first = true;
      for (const auto &s : cmp)
      {
        TH1D *h = cprojE(s, "CaloFlow_h2_nreg", lo, hi, Form("n%zu", k));
        if (!h || h->Integral() <= 0) continue;
        h->Scale(1. / h->Integral());
        styE(h, colE(s), mkE(s));
        h->SetTitle(Form("internal regions per event, %d-%d%%;regions;fraction of events", lo, hi));
        h->SetMinimum(1e-5);
        h->SetMaximum(2);
        h->GetXaxis()->SetRangeUser(-0.5, 15.5);
        h->Draw(first ? "hist" : "hist same");
        first = false;
        l->AddEntry(h, Form("%s, mean %.2f", labE(s).c_str(), h->GetMean()), "l");
      }
      l->Draw();
    }
    for (size_t k = 0; k < 2; ++k)
    {
      c.cd(4 + k);
      const char *n = k == 0 ? "CaloFlow_Iter_h2_nreg" : "CaloFlow_h2_niter";
      const auto [lo, hi] = kClsE[1];
      if (k == 0) gPad->SetLogy();
      auto *l = legE(0.5, 0.7, 0.88, 0.88);
      bool first = true;
      for (const auto &s : cmp)
      {
        TH1D *h = cprojE(s, n, lo, hi, Form("m%zu", k));
        if (!h || h->Integral() <= 0) continue;
        h->Scale(1. / h->Integral());
        styE(h, colE(s), mkE(s));
        h->SetTitle(k == 0 ? Form("iterative seeds per event, %d-%d%%;seeds;fraction of events", lo, hi) : Form("internal search: iterations, %d-%d%%;iterations;fraction of events", lo, hi));
        if (k == 0)
        {
          h->SetMinimum(1e-5);
          h->SetMaximum(2);
          h->GetXaxis()->SetRangeUser(-0.5, 10.5);
        }
        else
        {
          h->SetMinimum(0);
          h->SetMaximum(1.1);
        }
        h->Draw(first ? "hist" : "hist same");
        first = false;
        l->AddEntry(h, labE(s).c_str(), "l");
      }
      l->Draw();
    }
    c.cd(6);
    auto *l = legE(0.5, 0.7, 0.88, 0.88);
    std::vector<TH1 *> hs;
    for (const auto &s : cmp)
    {
      TH1D *h = projE(s, "CaloFlow_p_nreg_int", "p2");
      styE(h, colE(s), mkE(s));
      hs.push_back(h);
      if (h) l->AddEntry(h, labE(s).c_str(), "p");
    }
    rangeE(hs);
    hs[0]->SetTitle("mean internal regions per event;centrality (%);regions");
    for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "E1" : "E1 same");
    l->Draw();
    c.Print(pdf.c_str());
  }

  // ---- page 3: orientation relative to the event plane
  both("\n==== orientation: fraction of excluded regions within 45 deg of the plane (0.5 = no preference), 0-10 10-30 30-50 50-80 %\n");
  {
    c.Clear();
    c.Divide(3, 2);
    struct Curve { std::string s, n, lab; int col, mk; };
    const std::vector<std::vector<Curve>> pads = {
        {{"mb", "CaloFlow_h2_reg_dphi_rp", "MB sim, internal, wrt #Psi_{2}^{RP}", kBlack, 24},
         {"jet30", "CaloFlow_h2_reg_dphi_rp", "jet30, internal, wrt #Psi_{2}^{RP}", kRed + 1, 24},
         {"jet30", "CaloFlow_h2_reg_dphi_rp_fake", "jet30, internal not on a truth jet", kOrange + 1, 25},
         {"jet30", "CaloFlow_Truth_h2_reg_dphi_rp", "jet30, truth jets (oracle)", kGreen + 2, 26}},
        {{"mb", "CaloFlow_h2_reg_dphi_sepd", "MB sim, internal", kBlack, 24},
         {"jet30", "CaloFlow_h2_reg_dphi_sepd", "jet30, internal", kRed + 1, 24},
         {kDataE, "CaloFlow_h2_reg_dphi_sepd", kDataE + ", internal", kMagenta + 1, 20},
         {kDataE, "CaloFlow_Iter_h2_reg_dphi_sepd", kDataE + ", iterative seeds", kBlue + 1, 21}},
        {{"mb", "CaloFlow_h2_reg_dphi_calo", "MB sim, internal", kBlack, 24},
         {"jet30", "CaloFlow_h2_reg_dphi_calo", "jet30, internal", kRed + 1, 24},
         {kDataE, "CaloFlow_h2_reg_dphi_calo", kDataE + ", internal", kMagenta + 1, 20},
         {kDataE, "CaloFlow_Iter_h2_reg_dphi_calo", kDataE + ", iterative seeds", kBlue + 1, 21}}};
    const char *titles[3] = {"regions within 45#circ of #Psi_{2}^{RP} (sim);centrality (%);fraction",
                             "regions within 45#circ of #Psi_{2}^{sEPD};centrality (%);fraction",
                             "regions within 45#circ of the calo no-rejection plane;centrality (%);fraction"};
    for (size_t k = 0; k < pads.size(); ++k)
    {
      c.cd(k + 1);
      auto *l = legE(0.15, 0.68, 0.88, 0.88);
      std::vector<TH1 *> hs;
      for (const auto &cv : pads[k])
      {
        TH1D *h = inplane(cv.s, cv.n, Form("p3_%zu", k));
        if (!h) continue;
        styE(h, cv.col, cv.mk);
        hs.push_back(h);
        l->AddEntry(h, cv.lab.c_str(), "p");
      }
      if (hs.empty()) continue;
      for (auto *h : hs)
      {
        h->SetMinimum(0.3);
        h->SetMaximum(1.0);
        h->GetXaxis()->SetRangeUser(0, 80);
      }
      hs[0]->SetTitle(titles[k]);
      for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "E1" : "E1 same");
      TLine half(0, 0.5, 80, 0.5);
      half.SetLineStyle(2);
      half.DrawClone();
      l->Draw();
    }
    // distributions at 10-30 %
    for (size_t k = 0; k < 3; ++k)
    {
      c.cd(4 + k);
      auto *l = legE(0.15, 0.72, 0.88, 0.88);
      std::vector<TH1 *> hs;
      for (const auto &cv : pads[k])
      {
        TH1D *h = cprojE(cv.s, cv.n, 10, 30, Form("p3d_%zu", k));
        if (!h || h->Integral() <= 0) continue;
        h->Scale(1. / h->Integral());
        styE(h, cv.col, cv.mk);
        hs.push_back(h);
        l->AddEntry(h, cv.lab.c_str(), "l");
      }
      if (hs.empty()) continue;
      for (auto *h : hs)
      {
        h->SetMinimum(0);
        h->SetMaximum(0.12);
        h->SetTitle("10-30%: |#phi_{region} - #Psi_{2}| (uniform = 1/18 per bin);|#Delta#phi| (rad);fraction");
      }
      for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "hist" : "hist same");
      TLine flat(0, 1. / 18, M_PI / 2, 1. / 18);
      flat.SetLineStyle(2);
      flat.DrawClone();
      l->Draw();
    }
    c.Print(pdf.c_str());
    for (const auto &rows : pads)
    {
      for (const auto &cv : rows)
      {
        if (!getE<TH2D>(cv.s, cv.n)) continue;
        snprintf(buf, sizeof(buf), "%-48s %s:", cv.lab.c_str(), cv.n.substr(cv.n.find("dphi")).c_str());
        both(buf);
        for (const auto &[lo, hi] : kClsE)
        {
          snprintf(buf, sizeof(buf), " %.3f", inplane_cls(cv.s, cv.n, lo, hi));
          both(buf);
        }
        both("\n");
      }
    }
  }

  // ---- page 4: cost per layer
  both("\n==== masked fraction of good towers per layer (CEMC HCALIN HCALOUT), 0-10 / 10-30 %\n");
  {
    // the mask is one (eta, phi) shape applied to every layer, so the per-layer fractions agree to < 1%;
    // the pages show the ALL fraction, the text file lists the layers
    c.Clear();
    c.Divide(2, 1);
    for (int m = 0; m < 2; ++m)
    {
      c.cd(1 + m);
      const std::string inst = m == 0 ? "CaloFlow" : "CaloFlow_Iter";
      auto *l = legE(0.5, 0.72, 0.88, 0.88);
      std::vector<TH1 *> hs;
      for (const auto &s : cmp)
      {
        TH1D *h = projE(s, inst + "_p_maskfrac", Form("p4_%d", m));
        if (!h) continue;
        styE(h, colE(s), mkE(s));
        hs.push_back(h);
        l->AddEntry(h, labE(s).c_str(), "p");
      }
      if (hs.empty()) continue;
      for (auto *h : hs)
      {
        h->SetMinimum(0);
        h->SetMaximum(0.8);
        h->GetXaxis()->SetRangeUser(0, 80);
      }
      hs[0]->SetTitle(Form("%s: masked fraction of good towers (all layers);centrality (%%);fraction", m == 0 ? "internal regions, R = 0.4 cones" : "iterative seeds, #eta strips #pm0.4"));
      for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "E1" : "E1 same");
      l->Draw();
    }
    c.Print(pdf.c_str());
    for (const auto &s : cmp)
    {
      for (const std::string inst : {"CaloFlow", "CaloFlow_Iter"})
      {
        snprintf(buf, sizeof(buf), "%-10s %-14s", s.c_str(), inst.c_str());
        both(buf);
        for (int k = 0; k < 2; ++k)
        {
          const auto [lo, hi] = kClsE[k];
          snprintf(buf, sizeof(buf), " | %d-%d%%:", lo, hi);
          both(buf);
          for (int sl = 0; sl < 3; ++sl)
          {
            snprintf(buf, sizeof(buf), " %.3f", pmeanE(getE<TProfile>(s, inst + "_p_maskfrac_" + kSlotE[sl]), lo, hi));
            both(buf);
          }
        }
        both("\n");
      }
    }
  }

  // ---- page 5: effect on v2
  both("\n==== v2 - v2(no rejection), calo ALL wrt the sEPD plane: mean / RMS, 0-10 10-30 30-50 50-80 %\n");
  {
    c.Clear();
    c.Divide(3, 2);
    for (int m = 0; m < 2; ++m)
    {
      const std::string inst = m == 0 ? "CaloFlow" : "CaloFlow_Iter";
      for (int what = 0; what < 2; ++what)
      {
        c.cd(1 + what + 3 * m);
        auto *l = legE(0.15, 0.72, 0.6, 0.88);
        std::vector<TH1 *> hs;
        for (const auto &s : cmp)
        {
          auto *h2 = getE<TH2D>(s, inst + "_h2_dv2mask");
          if (!h2) continue;
          TH1D *r = h2->ProjectionY((inst + s + Form("_st%d", what)).c_str());
          r->Reset();
          for (int b = 1; b <= h2->GetNbinsY(); ++b)
          {
            TH1D *p = h2->ProjectionX(Form("%s%s_b%d_%d", inst.c_str(), s.c_str(), b, what), b, b);
            if (p->GetEntries() > 20)
            {
              r->SetBinContent(b, what == 0 ? p->GetMean() : p->GetRMS());
              r->SetBinError(b, what == 0 ? p->GetMeanError() : p->GetRMSError());
            }
            delete p;
          }
          styE(r, colE(s), mkE(s));
          hs.push_back(r);
          l->AddEntry(r, labE(s).c_str(), "p");
        }
        if (hs.empty()) continue;
        rangeE(hs, true, 80);
        for (auto *h : hs) h->GetXaxis()->SetRangeUser(0, 80);
        hs[0]->SetTitle(Form("%s: %s of v2 - v2(no rejection);centrality (%%);%s", m == 0 ? "internal" : "iterative strips", what == 0 ? "mean" : "RMS", what == 0 ? "<#Delta v2>" : "RMS(#Delta v2)"));
        for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "E1" : "E1 same");
        TLine z(0, 0, 80, 0);
        z.SetLineStyle(2);
        z.DrawClone();
        l->Draw();
      }
      c.cd(3 + 3 * m);
      auto *l = legE(0.15, 0.72, 0.6, 0.88);
      std::vector<TH1 *> hs;
      for (const auto &s : cmp)
      {
        TH1D *h = projE(s, inst + "_p_dv2mask_nreg", Form("p5_%d", m));
        if (!h) continue;
        auto *pr = getE<TProfile>(s, inst + "_p_dv2mask_nreg");
        for (int b = 1; b <= h->GetNbinsX(); ++b)
          if (pr->GetBinEntries(b) < 200)
          {
            h->SetBinContent(b, 0);
            h->SetBinError(b, 0);
          }
        styE(h, colE(s), mkE(s));
        hs.push_back(h);
        l->AddEntry(h, labE(s).c_str(), "p");
      }
      if (hs.empty()) continue;
      rangeE(hs, true, 12);
      for (auto *h : hs) h->GetXaxis()->SetRangeUser(-0.5, 12.5);
      hs[0]->SetTitle(Form("%s: <v2 - v2(no rejection)> vs regions in the event;regions;<#Delta v2>", m == 0 ? "internal" : "iterative strips"));
      for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "E1" : "E1 same");
      TLine z(-0.5, 0, 12.5, 0);
      z.SetLineStyle(2);
      z.DrawClone();
      l->Draw();
    }
    c.Print(pdf.c_str());
    for (const auto &s : cmp)
    {
      for (const std::string inst : {"CaloFlow", "CaloFlow_Iter"})
      {
        snprintf(buf, sizeof(buf), "%-10s %-14s", s.c_str(), inst.c_str());
        both(buf);
        for (const auto &[lo, hi] : kClsE)
        {
          TH1D *p = cprojE(s, inst + "_h2_dv2mask", lo, hi, Form("t5%d", lo));
          snprintf(buf, sizeof(buf), " | %+.4f / %.4f", p ? p->GetMean() : NAN, p ? p->GetRMS() : NAN);
          both(buf);
        }
        both("\n");
      }
    }
  }

  // ---- page 6: agreement of the methods
  both("\n==== internal regions within 0.4 of an iterative seed | iterative seeds within 0.4 of an internal region, 0-10 10-30 30-50 %\n");
  {
    c.Clear();
    c.Divide(2, 1);
    for (int k = 0; k < 2; ++k)
    {
      c.cd(k + 1);
      auto *l = legE(0.5, 0.72, 0.88, 0.88);
      std::vector<TH1 *> hs;
      for (const auto &s : cmp)
      {
        TH1D *h = projE(s, k == 0 ? "CaloFlow_p_ovl_int" : "CaloFlow_p_ovl_iter", "p6");
        if (!h) continue;
        styE(h, colE(s), mkE(s));
        hs.push_back(h);
        l->AddEntry(h, labE(s).c_str(), "p");
      }
      if (hs.empty()) continue;
      for (auto *h : hs)
      {
        h->SetMinimum(0);
        h->SetMaximum(1.3);
        h->GetXaxis()->SetRangeUser(0, 80);
      }
      hs[0]->SetTitle(k == 0 ? "internal regions with an iterative seed within 0.4;centrality (%);fraction" : "iterative seeds with an internal region within 0.4;centrality (%);fraction");
      for (size_t i = 0; i < hs.size(); ++i) hs[i]->Draw(i == 0 ? "E1" : "E1 same");
      l->Draw();
    }
    c.Print(pdf.c_str());
    for (const auto &s : cmp)
    {
      snprintf(buf, sizeof(buf), "%-10s", s.c_str());
      both(buf);
      for (int k = 0; k < 3; ++k)
      {
        const auto [lo, hi] = kClsE[k];
        snprintf(buf, sizeof(buf), " | %d-%d%%: %.3f %.3f", lo, hi, pmeanE(getE<TProfile>(s, "CaloFlow_p_ovl_int"), lo, hi), pmeanE(getE<TProfile>(s, "CaloFlow_p_ovl_iter"), lo, hi));
        both(buf);
      }
      both("\n");
    }
  }

  c.Print((pdf + "]").c_str());
  fclose(out);
  printf("caloflow_exclusion_summary: wrote %s and %s.txt\n", pdf.c_str(), outbase);
}
