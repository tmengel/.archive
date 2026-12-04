// Is the Jet10 / Jet20 normalisation step phase space that Jet20 cannot generate (pT-hat < 10 GeV)?
//
//   root -l -b -q 'pthat_diag_plot.C+("<dir of pthat_jet*.root>", "<xsec.txt>", "<out.pdf>")'
//
// Inputs: pthat_diag outputs (leading R = 0.4 truth jet |eta| < 1.1 vs PYTHIA pT-hat and process code, per
// sample and block), weights sigma_eff / N per sample. Jet20 is generated with pT-hat > 10 GeV, Jet30 with
// pT-hat > 15 GeV; Jet10 is minimum bias (no pT-hat cut). If Jet10 events with pT-hat < 10 GeV make up the
// missing ~25 % above 20 GeV, Jet20 / Jet10(pT-hat >= 10) is 1 where Jet20 / Jet10 is 0.77.
//
// Pages
//   1  dsigma/dpT_lead per sample, Jet10 with pT-hat >= 10 and Jet20 with pT-hat >= 15; ratios
//      Jet20 / Jet10 (all and pT-hat >= 10) above 20 GeV, Jet30 / Jet20 (all and pT-hat >= 15) above 30 GeV
//   2  pT-hat distributions (normalised) in leading-jet bins, Jet10 / Jet20 / Jet30
//   3  fraction of events below the next sample's pT-hat cut vs pT_lead: Jet10 pT-hat < 10, Jet20 pT-hat < 15
//   4  PYTHIA process codes of Jet10 events, pT_lead >= 20 GeV
#include <TCanvas.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystemDirectory.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace
{
  const std::map<int, int> kColP = {{10, kBlue + 1}, {20, kGreen + 2}, {30, kRed + 1}};
  const std::map<int, double> kPtHatMin = {{10, 0}, {20, 10}, {30, 15}};

  std::map<int, double> read_xsec_p(const char *file)
  {
    std::map<int, double> xs;
    std::ifstream in(file);
    std::string line;
    while (std::getline(in, line))
    {
      if (line.empty() || line[0] == '#')
      {
        continue;
      }
      std::istringstream ss(line);
      std::string name;
      int nf;
      double n, lumi, sig;
      ss >> name >> nf >> n >> lumi >> sig;
      xs[std::stoi(name.substr(3))] = sig;
    }
    return xs;
  }
  void sty(TH1 *h, int col, int mk, int ls = 1)
  {
    h->SetStats(false);
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(0.8);
    h->SetLineStyle(ls);
  }
  TLegend *legp(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  // weighted mean of a ratio histogram over bin centres in [lo, hi]
  std::pair<double, double> wmean(TH1D *r, double lo, double hi)
  {
    double sw = 0, s = 0;
    for (int b = 1; b <= r->GetNbinsX(); ++b)
    {
      const double c = r->GetBinCenter(b), e = r->GetBinError(b);
      if (c < lo || c > hi || e <= 0)
      {
        continue;
      }
      sw += 1 / (e * e);
      s += r->GetBinContent(b) / (e * e);
    }
    return {sw > 0 ? s / sw : NAN, sw > 0 ? 1 / std::sqrt(sw) : NAN};
  }
}  // namespace

void pthat_diag_plot(const char *indir, const char *xsecfile, const char *outpdf = "pthat_diag.pdf")
{
  gStyle->SetOptStat(0);
  gStyle->SetPaperSize(28, 20);
  gStyle->SetLegendTextSize(0.032);
  const std::string pdf = outpdf;
  FILE *txt = fopen((pdf.substr(0, pdf.rfind('.')) + ".txt").c_str(), "w");
  const auto xs = read_xsec_p(xsecfile);

  // ---- sum the blocks
  std::map<int, TH2D *> h2pt, h2pr;
  std::map<int, double> nev;
  double unpaired = 0;
  TSystemDirectory dir("in", indir);
  for (TObject *o : *dir.GetListOfFiles())
  {
    const std::string name = o->GetName();
    if (name.rfind("pthat_jet", 0) != 0 || name.size() < 5 || name.substr(name.size() - 5) != ".root")
    {
      continue;
    }
    const int s = std::stoi(name.substr(9, 2));
    TFile f((std::string(indir) + "/" + name).c_str());
    auto *a = dynamic_cast<TH2D *>(f.Get("h2_lead_pthat"));
    auto *b = dynamic_cast<TH2D *>(f.Get("h2_lead_proc"));
    auto *u = dynamic_cast<TH1D *>(f.Get("h_unmatched"));
    auto *p = dynamic_cast<TParameter<double> *>(f.Get("nevents"));
    if (!a || !b || !p)
    {
      continue;
    }
    if (!h2pt.count(s))
    {
      h2pt[s] = static_cast<TH2D *>(a->Clone(Form("pt_%d", s)));
      h2pt[s]->SetDirectory(nullptr);
      h2pr[s] = static_cast<TH2D *>(b->Clone(Form("pr_%d", s)));
      h2pr[s]->SetDirectory(nullptr);
    }
    else
    {
      h2pt[s]->Add(a);
      h2pr[s]->Add(b);
    }
    nev[s] += p->GetVal();
    unpaired += u ? u->GetEntries() : 0;
  }
  for (const auto &[s, n] : nev)
  {
    const double w = xs.count(s) ? xs.at(s) / n : 0;
    h2pt[s]->Scale(w);
    h2pr[s]->Scale(w);
    fprintf(txt, "jet%d: %.0f events, weight %.6g pb\n", s, n, w);
  }
  fprintf(txt, "unpaired events (no tree entry for the DST event): %.0f\n", unpaired);
  if (!h2pt.count(10) || !h2pt.count(20) || !h2pt.count(30))
  {
    std::cout << "pthat_diag_plot: missing samples in " << indir << std::endl;
    fclose(txt);
    return;
  }

  // leading-jet spectrum of a sample with pT-hat >= cut (dsigma/dpT, 1 GeV bins)
  auto lead = [&](int s, double cut, const char *tag)
  {
    TH2D *h = h2pt[s];
    TH1D *r = h->ProjectionX(Form("lead_%d_%s", s, tag), h->GetYaxis()->FindBin(cut + 1e-3), h->GetNbinsY() + 1);
    r->SetDirectory(nullptr);
    return r;
  };
  TH1D *j10 = lead(10, 0, "all"), *j10c = lead(10, 10, "hat10");
  TH1D *j20 = lead(20, 0, "all"), *j20c = lead(20, 15, "hat15");
  TH1D *j30 = lead(30, 0, "all");

  TCanvas c("c", "c", 1100, 900);
  c.Print((pdf + "[").c_str());

  // ---- page 1
  {
    c.Clear();
    c.Divide(1, 2);
    c.cd(1);
    gPad->SetLogy();
    sty(j10, kBlue + 1, 20);
    sty(j10c, kAzure + 7, 24);
    sty(j20, kGreen + 2, 21);
    sty(j20c, kSpring - 6, 25);
    sty(j30, kRed + 1, 22);
    j10->SetTitle("leading R = 0.4 truth jet |#eta| < 1.1, each sample alone;p_{T,lead} (GeV);d#sigma/dp_{T} (pb/GeV)");
    j10->GetXaxis()->SetRangeUser(10, 70);
    j10->SetMinimum(1e-4);
    j10->Draw("E1");
    j10c->Draw("E1 same");
    j20->Draw("E1 same");
    j20c->Draw("E1 same");
    j30->Draw("E1 same");
    auto *l = legp(0.5, 0.6, 0.88, 0.88);
    l->AddEntry(j10, "Jet10 (MB + 10 GeV jet filter)", "p");
    l->AddEntry(j10c, "Jet10, #hat{p}_{T} #geq 10 GeV", "p");
    l->AddEntry(j20, "Jet20 (#hat{p}_{T} > 10, 20 GeV filter)", "p");
    l->AddEntry(j20c, "Jet20, #hat{p}_{T} #geq 15 GeV", "p");
    l->AddEntry(j30, "Jet30 (#hat{p}_{T} > 15, 30 GeV filter)", "p");
    l->Draw();

    c.cd(2);
    auto ratio = [](TH1D *a, TH1D *b, const char *n)
    {
      auto *r = static_cast<TH1D *>(a->Clone(n));
      r->Divide(b);
      return r;
    };
    TH1D *r_a = ratio(j20, j10, "r20_10");
    TH1D *r_b = ratio(j20, j10c, "r20_10c");
    TH1D *r_c = ratio(j30, j20, "r30_20");
    TH1D *r_d = ratio(j30, j20c, "r30_20c");
    sty(r_a, kBlue + 1, 20);
    sty(r_b, kAzure + 7, 24);
    sty(r_c, kRed + 1, 22);
    sty(r_d, kOrange + 1, 26);
    r_a->SetTitle(";p_{T,lead} (GeV);ratio");
    r_a->GetXaxis()->SetRangeUser(20, 60);
    r_a->SetMinimum(0.5);
    r_a->SetMaximum(1.4);
    r_a->Draw("E1");
    r_b->Draw("E1 same");
    // Jet30 ratios only above 30 GeV
    for (TH1D *r : {r_c, r_d})
    {
      for (int b = 1; b <= r->GetNbinsX(); ++b)
      {
        if (r->GetBinCenter(b) < 30)
        {
          r->SetBinContent(b, 0);
          r->SetBinError(b, 0);
        }
      }
      r->Draw("E1 same");
    }
    TLine one(20, 1, 60, 1);
    one.SetLineStyle(2);
    one.DrawClone();
    auto *l2 = legp(0.12, 0.7, 0.6, 0.92);
    l2->AddEntry(r_a, "Jet20 / Jet10", "p");
    l2->AddEntry(r_b, "Jet20 / Jet10(#hat{p}_{T} #geq 10)", "p");
    l2->AddEntry(r_c, "Jet30 / Jet20 (above 30 GeV)", "p");
    l2->AddEntry(r_d, "Jet30 / Jet20(#hat{p}_{T} #geq 15) (above 30 GeV)", "p");
    l2->Draw();
    c.Print(pdf.c_str());

    for (auto [r, lo, label] : {std::make_tuple(r_a, 20.0, "Jet20 / Jet10"), std::make_tuple(r_b, 20.0, "Jet20 / Jet10(pThat >= 10)"),
                                std::make_tuple(r_c, 32.0, "Jet30 / Jet20"), std::make_tuple(r_d, 32.0, "Jet30 / Jet20(pThat >= 15)")})
    {
      const auto [m1, e1] = wmean(r, lo, lo + 5);
      const auto [m2, e2] = wmean(r, lo, 60);
      fprintf(txt, "%-28s  %g-%g GeV: %.3f +- %.3f   %g-60 GeV: %.3f +- %.3f\n", label, lo, lo + 5, m1, e1, lo, m2, e2);
    }
  }

  // ---- page 2: pT-hat distributions in leading-jet bins
  {
    c.Clear();
    c.Divide(2, 2);
    const std::vector<std::pair<int, int>> bins = {{20, 22}, {25, 27}, {30, 33}, {35, 40}};
    for (size_t k = 0; k < bins.size(); ++k)
    {
      c.cd(k + 1);
      gPad->SetLogy();
      auto *l = legp(0.55, 0.7, 0.88, 0.88);
      bool first = true;
      for (int s : {10, 20, 30})
      {
        TH2D *h = h2pt[s];
        TH1D *p = h->ProjectionY(Form("hat_%d_%zu", s, k), h->GetXaxis()->FindBin(bins[k].first + 0.5), h->GetXaxis()->FindBin(bins[k].second - 0.5));
        if (p->Integral() <= 0)
        {
          continue;
        }
        p->Scale(1. / p->Integral());
        sty(p, kColP.at(s), 20);
        p->SetTitle(Form("p_{T,lead} %d-%d GeV;#hat{p}_{T} (GeV);fraction", bins[k].first, bins[k].second));
        p->GetXaxis()->SetRangeUser(0, 60);
        p->SetMinimum(1e-4);
        p->SetMaximum(1);
        p->Draw(first ? "hist" : "hist same");
        first = false;
        l->AddEntry(p, Form("Jet%d", s), "l");
      }
      l->Draw();
    }
    c.Print(pdf.c_str());
  }

  // ---- page 3: fraction below the next sample's pT-hat cut
  {
    c.Clear();
    auto frac_below = [&](int s, double cut, const char *n)
    {
      TH2D *h = h2pt[s];
      TH1D *all = h->ProjectionX(Form("fa_%s", n), 0, h->GetNbinsY() + 1);
      TH1D *low = h->ProjectionX(Form("fl_%s", n), 0, h->GetYaxis()->FindBin(cut - 1e-3));
      TH1D *r = static_cast<TH1D *>(low->Clone(n));
      r->Divide(low, all, 1, 1, "B");
      return r;
    };
    TH1D *f10 = frac_below(10, 10, "f10");
    TH1D *f20 = frac_below(20, 15, "f20");
    sty(f10, kBlue + 1, 20);
    sty(f20, kGreen + 2, 21);
    f10->SetTitle("fraction of events below the next sample's #hat{p}_{T} cut;p_{T,lead} (GeV);fraction");
    f10->GetXaxis()->SetRangeUser(10, 60);
    f10->SetMinimum(0);
    f10->SetMaximum(1);
    f10->Draw("E1");
    f20->Draw("E1 same");
    auto *l = legp(0.5, 0.75, 0.88, 0.88);
    l->AddEntry(f10, "Jet10: #hat{p}_{T} < 10 GeV", "p");
    l->AddEntry(f20, "Jet20: #hat{p}_{T} < 15 GeV", "p");
    l->Draw();
    c.Print(pdf.c_str());
    fprintf(txt, "Jet10 fraction with pThat < 10:");
    for (int x : {20, 22, 25, 30, 35})
    {
      const int b = f10->FindBin(x + 0.5);
      fprintf(txt, "  %d-%d GeV %.3f +- %.3f", x, x + 1, f10->GetBinContent(b), f10->GetBinError(b));
    }
    fprintf(txt, "\nJet20 fraction with pThat < 15:");
    for (int x : {30, 32, 35, 40})
    {
      const int b = f20->FindBin(x + 0.5);
      fprintf(txt, "  %d-%d GeV %.3f +- %.3f", x, x + 1, f20->GetBinContent(b), f20->GetBinError(b));
    }
    fprintf(txt, "\n");
  }

  // ---- page 4: process codes of Jet10 above 20 GeV
  {
    c.Clear();
    TH2D *h = h2pr[10];
    TH1D *p = h->ProjectionY("proc10", h->GetXaxis()->FindBin(20.5), h->GetNbinsX() + 1);
    sty(p, kBlue + 1, 20);
    p->SetTitle("Jet10, p_{T,lead} #geq 20 GeV: PYTHIA process code (101 non-diffractive, 103/104 single-, 105 double-, 106 central-diffractive);process code;#sigma (pb)");
    p->GetXaxis()->SetRangeUser(95, 125);
    p->Draw("hist");
    c.Print(pdf.c_str());
    fprintf(txt, "Jet10 pT_lead >= 20 GeV, process code fractions:");
    for (int b = 1; b <= p->GetNbinsX(); ++b)
    {
      if (p->GetBinContent(b) > 0)
      {
        fprintf(txt, "  %d: %.4f", static_cast<int>(p->GetBinLowEdge(b)), p->GetBinContent(b) / p->Integral());
      }
    }
    fprintf(txt, "\n");
  }

  c.Print((pdf + "]").c_str());
  fclose(txt);
  std::cout << "pthat_diag_plot: wrote " << pdf << std::endl;
  std::ifstream in((pdf.substr(0, pdf.rfind('.')) + ".txt").c_str());
  std::cout << in.rdbuf();
}
