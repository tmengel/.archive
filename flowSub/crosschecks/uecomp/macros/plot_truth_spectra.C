// Truth-jet spectra of the stitched Jet10/20/30 sample (stitch_jets.C), to check that the stitching is smooth.
//
//   root -l -b -q 'plot_truth_spectra.C("<stitched.root>", "<tree dir>", "<xsec.txt>", "<out.pdf>", first, nseg [, "<rawhist dir>"])'
// With a rawhist dir, page 4 sums the per-block histograms of raw_lead_hist.C (stitch_part.sh rawhist) instead of
// reading every per-sample tree.
//
// Pages
//   1  leading R = 0.4 truth jet (|eta| < 1.1, the jet that selects the sample): dsigma/dpT, total and per
//      sample, and total / smooth fit
//   2  all R = 0.4 truth jets with |eta| < 1.1, same
//   3  all R = 0.2 truth jets with |eta| < 1.1, same
//   4  cross-section check without the windows: each sample on its own, weight sigma_eff / N, leading-jet
//      spectrum; where two samples are both fully efficient (pT_lead above both filters) they must agree
//
// The fit is A pT^-n exp(-b pT) over the plotted range; it only serves as a smooth reference, so a step at
// the 20 or 30 GeV boundaries shows up in the ratio. The stitched sample covers events with a leading
// |eta| < 1.1 jet above 10 GeV, so the inclusive spectra are shown above 10 GeV.
#include <TCanvas.h>
#include <TChain.h>
#include <TF1.h>
#include <TFile.h>
#include <TH1D.h>
#include <TLegend.h>
#include <TLine.h>
#include <TNamed.h>
#include <TPad.h>
#include <TParameter.h>
#include <TStyle.h>
#include <TSystemDirectory.h>
#include <TTree.h>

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
  const std::vector<int> kSamples = {10, 20, 30};
  const std::map<int, int> kCol = {{10, kBlue + 1}, {20, kGreen + 2}, {30, kRed + 1}};
  // 1 GeV bins from 10 to 80 GeV
  const std::vector<double> kEdges = []
  {
    std::vector<double> e;
    for (int x = 10; x <= 80; ++x)
    {
      e.push_back(x);
    }
    return e;
  }();

  TH1D *book(const std::string &name, const std::string &title)
  {
    auto *h = new TH1D(name.c_str(), title.c_str(), kEdges.size() - 1, kEdges.data());
    h->Sumw2();
    h->SetStats(false);
    return h;
  }
  // counts per bin -> dsigma/dpT
  void per_gev(TH1D *h)
  {
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double w = h->GetBinWidth(b);
      h->SetBinContent(b, h->GetBinContent(b) / w);
      h->SetBinError(b, h->GetBinError(b) / w);
    }
  }
  void style(TH1 *h, int col, int mk)
  {
    h->SetLineColor(col);
    h->SetMarkerColor(col);
    h->SetMarkerStyle(mk);
    h->SetMarkerSize(0.9);
  }
  TLegend *leg(double x1, double y1, double x2, double y2)
  {
    auto *l = new TLegend(x1, y1, x2, y2);
    l->SetFillStyle(0);
    l->SetBorderSize(0);
    return l;
  }
  std::map<int, double> read_xsec(const char *file)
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

  // one page: total and per-sample spectra (top), total / fit (bottom)
  void spectrum_page(TCanvas &c, const std::string &pdf, TH1D *tot, const std::map<int, TH1D *> &parts, const std::string &title, FILE *txt)
  {
    c.Clear();
    auto *top = new TPad("top", "", 0, 0.32, 1, 1);
    auto *bot = new TPad("bot", "", 0, 0, 1, 0.32);
    top->SetBottomMargin(0.02);
    bot->SetTopMargin(0.02);
    bot->SetBottomMargin(0.3);
    top->SetLogy();
    top->Draw();
    bot->Draw();
    top->cd();
    style(tot, kBlack, 20);
    tot->SetTitle((title + ";;d#sigma/dp_{T} (pb/GeV)").c_str());
    tot->GetXaxis()->SetLabelSize(0);
    tot->Draw("E1");
    auto *l = leg(0.55, 0.62, 0.88, 0.88);
    l->AddEntry(tot, "stitched", "p");
    for (const auto &[s, h] : parts)
    {
      style(h, kCol.at(s), 24);
      h->SetLineStyle(2);
      h->Draw("hist same");
      l->AddEntry(h, Form("from Jet%d", s), "l");
    }
    tot->Draw("E1 same");
    l->Draw();

    TF1 f("f", "[0]*pow(x,-[1])*exp(-[2]*x)", kEdges.front(), kEdges.back());
    f.SetParameters(tot->GetBinContent(1) * std::pow(kEdges[0], 5), 5, 0.01);
    tot->Fit(&f, "QRN0");
    bot->cd();
    auto *r = static_cast<TH1D *>(tot->Clone((std::string(tot->GetName()) + "_ratio").c_str()));
    for (int b = 1; b <= r->GetNbinsX(); ++b)
    {
      const double fv = f.Integral(r->GetBinLowEdge(b), r->GetBinLowEdge(b + 1)) / r->GetBinWidth(b);
      r->SetBinContent(b, fv > 0 ? tot->GetBinContent(b) / fv : 0);
      r->SetBinError(b, fv > 0 ? tot->GetBinError(b) / fv : 0);
    }
    r->SetTitle(";p_{T} (GeV);stitched / fit");
    r->GetXaxis()->SetLabelSize(0.1);
    r->GetXaxis()->SetTitleSize(0.11);
    r->GetYaxis()->SetLabelSize(0.08);
    r->GetYaxis()->SetTitleSize(0.09);
    r->GetYaxis()->SetTitleOffset(0.45);
    r->GetXaxis()->SetLabelSize(0.09);
    r->SetMinimum(0.6);
    r->SetMaximum(1.4);
    r->Draw("E1");
    TLine one(kEdges.front(), 1, kEdges.back(), 1);
    one.SetLineStyle(2);
    one.DrawClone();
    for (double x : {20.0, 30.0})
    {
      TLine v(x, 0.6, x, 1.4);
      v.SetLineColor(kGray + 1);
      v.SetLineStyle(3);
      v.DrawClone();
    }
    c.Print(pdf.c_str());
    fprintf(txt, "%s: fit n = %.2f, b = %.4f, chi2/ndf = %.1f/%d; stitched/fit around the boundaries:", title.c_str(), f.GetParameter(1),
            f.GetParameter(2), f.GetChisquare(), f.GetNDF());
    for (double x : {19.0, 21.0, 29.0, 31.5})
    {
      const int b = r->FindBin(x);
      fprintf(txt, "  [%g-%g] %.3f +- %.3f", r->GetBinLowEdge(b), r->GetBinLowEdge(b + 1), r->GetBinContent(b), r->GetBinError(b));
    }
    fprintf(txt, "\n");
  }
}  // namespace

void plot_truth_spectra(const char *stitched = "TREE_UECOMP_jets_stitched.root",
                        const char *treedir = "/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/v001_10092026",
                        const char *xsecfile = "xsec.txt", const char *outpdf = "truth_spectra.pdf", int first = 0, int nseg = 1000,
                        const char *rawhistdir = "")
{
  gStyle->SetOptStat(0);
  gStyle->SetPaperSize(28, 20);
  gStyle->SetLegendTextSize(0.035);
  const std::string pdf = outpdf;
  const std::string txtname = pdf.substr(0, pdf.rfind('.')) + ".txt";
  FILE *txt = fopen(txtname.c_str(), "w");

  // ---- stitched spectra
  TFile fin(stitched);
  auto *t = dynamic_cast<TTree *>(fin.Get("T"));
  if (!t)
  {
    std::cout << "plot_truth_spectra: no tree in " << stitched << std::endl;
    return;
  }
  if (auto *meta = dynamic_cast<TNamed *>(fin.Get("stitch_info")))
  {
    fprintf(txt, "%s\n", meta->GetTitle());
  }
  t->SetBranchStatus("*", false);
  for (const char *b : {"weight", "stitch_sample", "lead_pt", "tjet04_pt", "tjet04_eta", "tjet02_pt", "tjet02_eta"})
  {
    t->SetBranchStatus(b, true);
  }
  float w = 0;
  float lead = 0;
  int samp = 0;
  std::vector<float> *pt4 = nullptr, *eta4 = nullptr, *pt2 = nullptr, *eta2 = nullptr;
  t->SetBranchAddress("weight", &w);
  t->SetBranchAddress("lead_pt", &lead);
  t->SetBranchAddress("stitch_sample", &samp);
  t->SetBranchAddress("tjet04_pt", &pt4);
  t->SetBranchAddress("tjet04_eta", &eta4);
  t->SetBranchAddress("tjet02_pt", &pt2);
  t->SetBranchAddress("tjet02_eta", &eta2);

  TH1D *hlead = book("lead", "");
  TH1D *hinc4 = book("inc4", "");
  TH1D *hinc2 = book("inc2", "");
  std::map<int, TH1D *> plead, pinc4, pinc2;
  for (int s : kSamples)
  {
    plead[s] = book(Form("lead_%d", s), "");
    pinc4[s] = book(Form("inc4_%d", s), "");
    pinc2[s] = book(Form("inc2_%d", s), "");
  }
  const Long64_t n = t->GetEntries();
  for (Long64_t i = 0; i < n; ++i)
  {
    t->GetEntry(i);
    hlead->Fill(lead, w);
    plead[samp]->Fill(lead, w);
    for (size_t j = 0; j < pt4->size(); ++j)
    {
      if (std::abs((*eta4)[j]) < 1.1)
      {
        hinc4->Fill((*pt4)[j], w);
        pinc4[samp]->Fill((*pt4)[j], w);
      }
    }
    for (size_t j = 0; j < pt2->size(); ++j)
    {
      if (std::abs((*eta2)[j]) < 1.1)
      {
        hinc2->Fill((*pt2)[j], w);
        pinc2[samp]->Fill((*pt2)[j], w);
      }
    }
  }
  for (TH1D *h : {hlead, hinc4, hinc2})
  {
    per_gev(h);
  }
  for (int s : kSamples)
  {
    per_gev(plead[s]);
    per_gev(pinc4[s]);
    per_gev(pinc2[s]);
  }

  TCanvas c("c", "c", 1000, 900);
  c.Print((pdf + "[").c_str());
  spectrum_page(c, pdf, hlead, plead, Form("leading R = 0.4 truth jet, |#eta| < 1.1 (%lld events)", n), txt);
  spectrum_page(c, pdf, hinc4, pinc4, "all R = 0.4 truth jets, |#eta| < 1.1", txt);
  spectrum_page(c, pdf, hinc2, pinc2, "all R = 0.2 truth jets, |#eta| < 1.1", txt);

  // ---- cross-section check: each sample alone, no window
  const auto xs = read_xsec(xsecfile);
  std::map<int, TH1D *> raw;
  const bool use_hists = rawhistdir && rawhistdir[0];
  for (int s : kSamples)
  {
    if (use_hists)
    {
      // per-block histograms from raw_lead_hist.C (1 GeV, 0-100 GeV): sum them, then rebin onto kEdges
      raw[s] = book(Form("raw_%d", s), "");
      double nev = 0;
      TSystemDirectory dir("raw", rawhistdir);
      TList *files = dir.GetListOfFiles();
      for (TObject *o : *files)
      {
        const std::string name = o->GetName();
        if (name.rfind(Form("raw_jet%d_", s), 0) != 0 || name.size() < 5 || name.substr(name.size() - 5) != ".root")
        {
          continue;
        }
        TFile f((std::string(rawhistdir) + "/" + name).c_str());
        auto *h = dynamic_cast<TH1D *>(f.Get(Form("raw_jet%d", s)));
        auto *p = dynamic_cast<TParameter<double> *>(f.Get("nevents"));
        if (!h || !p)
        {
          continue;
        }
        nev += p->GetVal();
        for (int b = 1; b <= h->GetNbinsX(); ++b)
        {
          const int tb = raw[s]->FindBin(h->GetBinCenter(b));
          if (tb < 1 || tb > raw[s]->GetNbinsX())
          {
            continue;
          }
          raw[s]->SetBinContent(tb, raw[s]->GetBinContent(tb) + h->GetBinContent(b));
          raw[s]->SetBinError(tb, std::hypot(raw[s]->GetBinError(tb), h->GetBinError(b)));
        }
      }
      raw[s]->Scale(xs.count(s) && nev > 0 ? xs.at(s) / nev : 0);
      per_gev(raw[s]);
      fprintf(txt, "jet%d alone: %.0f events (per-block histograms), weight %.6g pb\n", s, nev, xs.count(s) && nev > 0 ? xs.at(s) / nev : 0);
      continue;
    }
    TChain ch("T");
    for (int i = first; i < first + nseg; ++i)
    {
      const TString f = Form("%s/jet%d/TREE_UECOMP_jet%d-%05d.root", treedir, s, s, i);
      if (FILE *fp = fopen(f.Data(), "r"))
      {
        fclose(fp);
        ch.Add(f);
      }
    }
    const double nev = ch.GetEntries();
    raw[s] = book(Form("raw_%d", s), "");
    ch.SetBranchStatus("*", false);
    ch.SetBranchStatus("tjet04_pt", true);
    ch.SetBranchStatus("tjet04_eta", true);
    ch.Draw(Form("Max$(tjet04_pt*(abs(tjet04_eta)<1.1))>>raw_%d", s), "", "goff");
    raw[s]->Scale(xs.count(s) ? xs.at(s) / nev : 0);
    per_gev(raw[s]);
    fprintf(txt, "jet%d alone: %.0f events, weight %.6g pb\n", s, nev, xs.count(s) ? xs.at(s) / nev : 0);
  }
  c.Clear();
  c.Divide(1, 2);
  c.cd(1);
  gPad->SetLogy();
  auto *l = leg(0.55, 0.62, 0.88, 0.88);
  double ymin = 1e30, ymax = 0;
  for (int s : kSamples)
  {
    for (int b = 1; b <= raw[s]->GetNbinsX(); ++b)
    {
      const double v = raw[s]->GetBinContent(b);
      if (v > 0)
      {
        ymin = std::min(ymin, v);
        ymax = std::max(ymax, v);
      }
    }
  }
  bool firstdraw = true;
  for (int s : kSamples)
  {
    style(raw[s], kCol.at(s), 20);
    raw[s]->SetMinimum(ymin / 3);
    raw[s]->SetMaximum(ymax * 3);
    raw[s]->SetTitle("each sample alone (no window): leading R = 0.4 truth jet, |#eta| < 1.1;p_{T} (GeV);d#sigma/dp_{T} (pb/GeV)");
    raw[s]->Draw(firstdraw ? "E1" : "E1 same");
    firstdraw = false;
    l->AddEntry(raw[s], Form("Jet%d (filter %d GeV)", s, s), "p");
  }
  l->Draw();
  for (double x : {20.0, 30.0})
  {
    TLine v(x, ymin / 3, x, ymax * 3);
    v.SetLineStyle(3);
    v.DrawClone();
  }
  c.cd(2);
  auto *r21 = static_cast<TH1D *>(raw[20]->Clone("r21"));
  r21->Divide(raw[10]);
  auto *r32 = static_cast<TH1D *>(raw[30]->Clone("r32"));
  r32->Divide(raw[20]);
  style(r21, kGreen + 2, 20);
  style(r32, kRed + 1, 21);
  r21->SetTitle("ratio where both samples are fully efficient (above the higher filter);p_{T} (GeV);ratio");
  r21->SetMinimum(0.5);
  r21->SetMaximum(1.5);
  r21->GetXaxis()->SetRangeUser(20, 80);
  r21->Draw("E1");
  r32->Draw("E1 same");
  TLine one(20, 1, 80, 1);
  one.SetLineStyle(2);
  one.DrawClone();
  auto *l2 = leg(0.15, 0.7, 0.5, 0.88);
  l2->AddEntry(r21, "Jet20 / Jet10 (valid above 20 GeV)", "p");
  l2->AddEntry(r32, "Jet30 / Jet20 (valid above 30 GeV)", "p");
  l2->Draw();
  c.Print(pdf.c_str());
  // weighted mean ratios over the valid ranges
  auto mean_ratio = [](TH1D *r, double lo, double hi)
  {
    double sw = 0, s = 0;
    for (int b = 1; b <= r->GetNbinsX(); ++b)
    {
      const double c0 = r->GetBinCenter(b), e = r->GetBinError(b);
      if (c0 < lo || c0 > hi || e <= 0)
      {
        continue;
      }
      sw += 1 / (e * e);
      s += r->GetBinContent(b) / (e * e);
    }
    return std::make_pair(sw > 0 ? s / sw : NAN, sw > 0 ? 1 / std::sqrt(sw) : NAN);
  };
  const auto [a21, e21] = mean_ratio(r21, 20, 80);
  const auto [a32, e32] = mean_ratio(r32, 30, 80);
  fprintf(txt, "cross-section check: Jet20/Jet10 above 20 GeV = %.3f +- %.3f, Jet30/Jet20 above 30 GeV = %.3f +- %.3f\n", a21, e21, a32, e32);

  c.Print((pdf + "]").c_str());
  fclose(txt);
  std::cout << "plot_truth_spectra: wrote " << pdf << " and " << txtname << std::endl;
  std::ifstream in(txtname);
  std::cout << in.rdbuf();
}
