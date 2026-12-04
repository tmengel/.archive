// Embedding QA pages (EmbedQA histograms, hadd-ed per trigger), sPHENIX style, one plot per page.
//
//   root -l -b -q 'embed_qa_plot.C+("<qa.root>", "<out.pdf>", "<sample label>")'
//
// Pages: event counts; z_vtx, centrality, event sequence; <E_emb - E_HIJ> and <E_HIJ> tower maps and the bad-tower
// map per layer; dE per tower and the towers with |dE| > 0.5 GeV per event; sum dE vs the leading truth pT; sum E
// vs centrality; PYTHIA cone energy / truth pT (response) and the dE centroid offsets of the leading jet; dE around
// the leading-jet axis; truth-jet spectra; sEPD Psi_2 flatness and resolution vs the reaction plane. Key numbers in
// <out>.txt.
#include <TCanvas.h>
#include <TFile.h>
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

namespace eqplot
{
  const char *kDets[3] = {"CEMC", "HCALIN", "HCALOUT"};
  const char *kDetLab[3] = {"EMCal", "IHCal", "OHCal"};
  const int kCols[3] = {kRed + 1, kAzure + 2, kGreen + 2};
  const int kMks[3] = {20, 21, 22};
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
    s->SetLegendTextSize(0.03);
    s->SetNumberContours(60);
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
    t.SetTextSize(0.034);
    t.DrawLatex(x, y - 0.048, "Au+Au #sqrt{s_{NN}} = 200 GeV");
    t.DrawLatex(x, y - 0.090, l2.c_str());
    if (!l3.empty()) t.DrawLatex(x, y - 0.132, l3.c_str());
    if (!l4.empty()) t.DrawLatex(x, y - 0.174, l4.c_str());
  }
  TH1D *frame(const char *name, const char *xt, const char *yt, double x0, double x1, double y0, double y1)
  {
    auto *f = new TH1D(name, Form(";%s;%s", xt, yt), 100, x0, x1);
    f->SetMinimum(y0);
    f->SetMaximum(y1);
    f->Draw("axis");
    return f;
  }
  // mean and RMS of a TH2 column range as a TH1 vs x (like ProfileX, with the RMS as the error of the "rms" version)
  TH1D *column_stat(TH2 *h, const char *name, bool rms)
  {
    auto *out = new TH1D(name, Form(";%s;%s", h->GetXaxis()->GetTitle(), h->GetYaxis()->GetTitle()), h->GetNbinsX(), h->GetXaxis()->GetXmin(), h->GetXaxis()->GetXmax());
    for (int x = 1; x <= h->GetNbinsX(); ++x)
    {
      auto *p = h->ProjectionY("_py", x, x);
      if (p->GetEntries() > 20)
      {
        out->SetBinContent(x, rms ? p->GetRMS() : p->GetMean());
        out->SetBinError(x, rms ? p->GetRMSError() : p->GetMeanError());
      }
      delete p;
    }
    return out;
  }
}  // namespace eqplot

void embed_qa_plot(const char *qafile, const char *outpdf, const char *samplelab = "PYTHIA8 dijets embedded in HIJING")
{
  using namespace eqplot;
  set_sphenix_style();
  TFile f(qafile);
  std::string txt = outpdf;
  txt = txt.substr(0, txt.rfind('.')) + ".txt";
  FILE *out = fopen(txt.c_str(), "w");
  auto *c = new TCanvas("c", "c", 1000, 714);
  c->Print((std::string(outpdf) + "[").c_str());
  auto get1 = [&](const char *n) { return dynamic_cast<TH1 *>(f.Get(n)); };
  auto get2 = [&](const char *n) { return dynamic_cast<TH2 *>(f.Get(n)); };
  auto page = [&]() { c->Print(outpdf); c->Clear(); c->SetLogy(0); c->SetLogz(0); c->SetRightMargin(0.05); };

  // ---- event counts
  auto *hn = get1("h_nevt");
  if (hn)
  {
    const double all = hn->GetBinContent(1);
    fprintf(out, "==== events, %s\n", samplelab);
    for (int i = 1; i <= 6; ++i)
    {
      fprintf(out, "%-16s %12.0f  (%.4f of all)\n", hn->GetXaxis()->GetBinLabel(i), hn->GetBinContent(i), all > 0 ? hn->GetBinContent(i) / all : 0);
    }
    hn->SetFillColor(kAzure - 9);
    hn->SetLineColor(kAzure + 2);
    hn->GetYaxis()->SetTitle("events");
    hn->SetMinimum(0);
    hn->SetMaximum(1.9 * all);  // room for the header above the bars
    hn->Draw("hist");
    TLatex t;
    t.SetTextFont(42);
    t.SetTextSize(0.03);
    t.SetTextAlign(21);
    for (int i = 1; i <= 6; ++i)
    {
      t.DrawLatex(hn->GetBinCenter(i), hn->GetBinContent(i) + 0.03 * all, Form("%.0f (%.1f %%)", hn->GetBinContent(i), all > 0 ? 100 * hn->GetBinContent(i) / all : 0));
    }
    header(0.19, 0.88, samplelab, "event selection counts");
    page();
  }

  // ---- vertex, centrality, event sequence
  struct Simple
  {
    const char *name, *label;
    bool logy;
  };
  for (const auto &s : std::vector<Simple>{{"h_zvtx", "MBD vertex of the HIJING event (reused by PYTHIA)", false}, {"h_centile", "MBD centrality (sim scales)", false}, {"h_evt", "event sequence number within the HIJING segment", false}, {"h_njet", "truth jets p_{T} > 10 GeV, |#eta| < 1.1 per event", true}})
  {
    auto *h = get1(s.name);
    if (!h) continue;
    h->SetLineColor(kAzure + 2);
    h->SetLineWidth(2);
    h->SetMinimum(s.logy ? 0.5 : 0);
    if (!s.logy) h->SetMaximum(1.4 * h->GetMaximum());
    c->SetLogy(s.logy);
    h->Draw("hist");
    header(0.19, 0.88, samplelab, s.label);
    fprintf(out, "%s: mean %.3f rms %.3f entries %.0f\n", s.name, h->GetMean(), h->GetRMS(), h->GetEntries());
    page();
  }

  // ---- tower maps per layer
  for (int l = 0; l < 3; ++l)
  {
    struct Map
    {
      const char *pre, *zt, *label;
    };
    for (const auto &m : std::vector<Map>{{"p2_dE_map_", "<E_{emb} - E_{HIJ}> (GeV)", "PYTHIA energy per tower, %s"}, {"p2_hij_map_", "<E_{HIJ}> (GeV)", "HIJING-only energy per tower, %s"}, {"h2_bad_map_", "events with a bad tower", "towers not good (status), %s"}})
    {
      auto *h = get2(Form("%s%s", m.pre, kDets[l]));
      if (!h) continue;
      c->SetRightMargin(0.17);
      h->GetZaxis()->SetTitle(m.zt);
      h->GetZaxis()->SetTitleOffset(1.3);
      if (std::string(m.pre) == "h2_bad_map_")
      {
        double nbad = 0;
        for (int b = 1; b <= h->GetNbinsX() * h->GetNbinsY(); ++b)
        {
          nbad += h->GetBinContent(b) > 0;
        }
        fprintf(out, "%s: %.0f towers ever flagged bad of %d\n", kDets[l], nbad, h->GetNbinsX() * h->GetNbinsY());
      }
      h->Draw("colz");
      header(0.19, 0.88, samplelab, Form(m.label, kDetLab[l]));
      page();
    }
  }

  // ---- dE per tower (log), towers with |dE| > 0.5 per event
  {
    c->SetLogy(1);
    TH1 *h[3];
    double ymax = 0;
    for (int l = 0; l < 3; ++l)
    {
      h[l] = get1(Form("h_dE_tower_%s", kDets[l]));
      if (h[l]) ymax = std::max(ymax, h[l]->GetMaximum());
    }
    auto *fr = frame("fr_dE", "E_{emb} - E_{HIJ} per tower (GeV)", "towers", -5, 35, 0.5, 50 * ymax);
    auto *leg = new TLegend(0.62, 0.62, 0.92, 0.76);
    for (int l = 0; l < 3; ++l)
    {
      if (!h[l]) continue;
      h[l]->SetLineColor(kCols[l]);
      h[l]->SetLineWidth(2);
      h[l]->Draw("hist same");
      leg->AddEntry(h[l], kDetLab[l], "l");
      fprintf(out, "dE per tower %s: mean %.4f, fraction > 0.5 GeV %.5f, < -0.5 GeV %.5f\n", kDets[l], h[l]->GetMean(), h[l]->Integral(h[l]->FindBin(0.5), h[l]->GetNbinsX() + 1) / h[l]->GetEntries(), h[l]->Integral(0, h[l]->FindBin(-0.5)) / h[l]->GetEntries());
    }
    leg->Draw();
    header(0.19, 0.88, samplelab, "embedded minus HIJING-only tower energy");
    page();
    delete fr;
    ymax = 0;
    for (int l = 0; l < 3; ++l)
    {
      h[l] = get1(Form("h_ndiff_%s", kDets[l]));
      if (h[l]) ymax = std::max(ymax, h[l]->GetMaximum());
    }
    c->SetLogy(1);
    fr = frame("fr_nd", "towers with |E_{emb} - E_{HIJ}| > 0.5 GeV per event", "events", -0.5, 199.5, 0.5, 50 * ymax);
    leg = new TLegend(0.62, 0.62, 0.92, 0.76);
    for (int l = 0; l < 3; ++l)
    {
      if (!h[l]) continue;
      h[l]->SetLineColor(kCols[l]);
      h[l]->SetLineWidth(2);
      h[l]->Draw("hist same");
      leg->AddEntry(h[l], Form("%s, mean %.1f", kDetLab[l], h[l]->GetMean()), "l");
    }
    leg->Draw();
    header(0.19, 0.88, samplelab, "towers changed by the PYTHIA event");
    page();
    delete fr;
  }

  // ---- sum dE vs leading pT; sum E vs centrality
  {
    auto *fr = frame("fr_sdE", "leading truth jet p_{T} (GeV)", "<#Sigma (E_{emb} - E_{HIJ})> (GeV)", 0, 60, -5, 120);
    auto *leg = new TLegend(0.19, 0.60, 0.50, 0.72);
    for (int l = 0; l < 3; ++l)
    {
      auto *h = get2(Form("h2_sumdE_lead_%s", kDets[l]));
      if (!h) continue;
      auto *p = h->ProfileX(Form("px_sdE_%d", l));
      p->SetLineColor(kCols[l]);
      p->SetMarkerColor(kCols[l]);
      p->SetMarkerStyle(kMks[l]);
      p->Draw("same");
      leg->AddEntry(p, kDetLab[l], "pl");
      fprintf(out, "sum dE %s: all events %.2f GeV, no truth jet %.2f GeV, lead 30-40 GeV %.2f GeV\n", kDets[l], h->GetMean(2), h->ProjectionY("_a", 1, 1)->GetMean(), h->ProjectionY("_b", h->GetXaxis()->FindBin(30.1), h->GetXaxis()->FindBin(39.9))->GetMean());
    }
    leg->Draw();
    header(0.19, 0.88, samplelab, "PYTHIA energy per layer vs the leading truth jet");
    page();
    delete fr;
    fr = frame("fr_sE", "centrality (%)", "<#Sigma E> (GeV)", 0, 100, 0.5, 50000);
    c->SetLogy(1);
    leg = new TLegend(0.55, 0.20, 0.92, 0.44);
    for (int l = 0; l < 3; ++l)
    {
      auto *hh = get2(Form("h2_sumE_hij_cent_%s", kDets[l]));
      auto *he = get2(Form("h2_sumE_emb_cent_%s", kDets[l]));
      if (!hh || !he) continue;
      auto *ph = hh->ProfileX(Form("px_sEh_%d", l));
      auto *pe = he->ProfileX(Form("px_sEe_%d", l));
      ph->SetLineColor(kCols[l]);
      ph->SetMarkerColor(kCols[l]);
      ph->SetMarkerStyle(kMks[l]);
      pe->SetLineColor(kCols[l]);
      pe->SetMarkerColor(kCols[l]);
      pe->SetMarkerStyle(kMks[l] + 4);
      ph->Draw("same");
      pe->Draw("same");
      leg->AddEntry(ph, Form("%s HIJING only", kDetLab[l]), "pl");
      leg->AddEntry(pe, Form("%s embedded", kDetLab[l]), "pl");
      fprintf(out, "sum E %s 0-10 %%: HIJING %.1f, embedded %.1f GeV\n", kDets[l], ph->GetBinContent(1) + ph->GetBinContent(2), pe->GetBinContent(1) + pe->GetBinContent(2));
    }
    leg->Draw();
    header(0.19, 0.88, samplelab, "total tower energy vs centrality");
    page();
    delete fr;
  }

  // ---- response and centroid of the leading jet
  {
    auto *ha = get2("h2_resp_all");
    auto *he = get2("h2_resp_emc");
    if (ha && he)
    {
      auto *fr = frame("fr_resp", "leading truth jet p_{T} (GeV), |#eta| < 0.7", "<#Sigma_{R<0.4} (E_{T,emb} - E_{T,HIJ})> / p_{T}", 10, 60, 0, 1.4);
      auto *pa = column_stat(ha, "m_resp_all", false);
      auto *pe = column_stat(he, "m_resp_emc", false);
      pa->SetMarkerStyle(20);
      pa->SetLineColor(kBlack);
      pe->SetMarkerStyle(24);
      pe->SetMarkerColor(kRed + 1);
      pe->SetLineColor(kRed + 1);
      pa->Draw("same");
      pe->Draw("same");
      TLine one(10, 1, 60, 1);
      one.SetLineStyle(2);
      one.Draw();
      auto *leg = new TLegend(0.55, 0.22, 0.92, 0.34);
      leg->AddEntry(pa, "three layers", "pl");
      leg->AddEntry(pe, "EMCal only", "pl");
      leg->Draw();
      header(0.19, 0.88, samplelab, "calorimeter response to the embedded jet (tower difference, no UE)");
      page();
      delete fr;
      for (int x : {ha->GetXaxis()->FindBin(20.1), ha->GetXaxis()->FindBin(30.1), ha->GetXaxis()->FindBin(40.1)})
      {
        auto *pya = ha->ProjectionY("_ra", x, x + 9);
        auto *pye = he->ProjectionY("_re", x, x + 9);
        fprintf(out, "response, lead pT %.0f-%.0f: all %.3f +- %.3f (rms %.3f), EMCal %.3f (rms %.3f), events %.0f\n", ha->GetXaxis()->GetBinLowEdge(x), ha->GetXaxis()->GetBinUpEdge(x + 9), pya->GetMean(), pya->GetMeanError(), pya->GetRMS(), pye->GetMean(), pye->GetRMS(), pya->GetEntries());
      }
      // response distribution 30-40 GeV
      auto *pya = ha->ProjectionY("py_resp_all", ha->GetXaxis()->FindBin(30.1), ha->GetXaxis()->FindBin(39.9));
      auto *pye = he->ProjectionY("py_resp_emc", he->GetXaxis()->FindBin(30.1), he->GetXaxis()->FindBin(39.9));
      pya->SetLineColor(kBlack);
      pye->SetLineColor(kRed + 1);
      pya->SetLineWidth(2);
      pye->SetLineWidth(2);
      pya->SetMinimum(0);
      pya->SetMaximum(1.4 * std::max(pya->GetMaximum(), pye->GetMaximum()));
      pya->GetYaxis()->SetTitle("events");
      pya->Draw("hist");
      pye->Draw("hist same");
      leg = new TLegend(0.60, 0.62, 0.92, 0.74);
      leg->AddEntry(pya, Form("three layers, mean %.2f", pya->GetMean()), "l");
      leg->AddEntry(pye, Form("EMCal only, mean %.2f", pye->GetMean()), "l");
      leg->Draw();
      header(0.19, 0.88, samplelab, "response, leading truth jet 30-40 GeV");
      page();
    }
    auto *hde = get2("h2_deta");
    auto *hdp = get2("h2_dphi");
    if (hde && hdp)
    {
      auto *fr = frame("fr_cen", "leading truth jet p_{T} (GeV), |#eta| < 0.7", "#DeltaE-weighted centroid - truth axis", 10, 60, -0.15, 0.15);
      auto *me = column_stat(hde, "m_deta", false);
      auto *mp = column_stat(hdp, "m_dphi", false);
      auto *re = column_stat(hde, "r_deta", true);
      auto *rp = column_stat(hdp, "r_dphi", true);
      me->SetMarkerStyle(20);
      me->SetLineColor(kBlack);
      mp->SetMarkerStyle(21);
      mp->SetMarkerColor(kAzure + 2);
      mp->SetLineColor(kAzure + 2);
      re->SetMarkerStyle(24);
      re->SetLineColor(kBlack);
      rp->SetMarkerStyle(25);
      rp->SetMarkerColor(kAzure + 2);
      rp->SetLineColor(kAzure + 2);
      for (auto *h : {me, mp, re, rp}) h->Draw("same");
      TLine zero(10, 0, 60, 0);
      zero.SetLineStyle(2);
      zero.Draw();
      auto *leg = new TLegend(0.55, 0.20, 0.92, 0.38);
      leg->AddEntry(me, "<#Delta#eta>", "pl");
      leg->AddEntry(mp, "<#Delta#phi>", "pl");
      leg->AddEntry(re, "RMS #Delta#eta", "pl");
      leg->AddEntry(rp, "RMS #Delta#phi", "pl");
      leg->Draw();
      header(0.19, 0.88, samplelab, "position of the embedded jet energy (vertex / geometry check)");
      page();
      delete fr;
      fprintf(out, "centroid offsets, lead 30-40: <deta> %.4f (rms %.3f), <dphi> %.4f (rms %.3f)\n", hde->ProjectionY("_c1", hde->GetXaxis()->FindBin(30.1), hde->GetXaxis()->FindBin(39.9))->GetMean(), hde->ProjectionY("_c2", hde->GetXaxis()->FindBin(30.1), hde->GetXaxis()->FindBin(39.9))->GetRMS(), hdp->ProjectionY("_c3", hdp->GetXaxis()->FindBin(30.1), hdp->GetXaxis()->FindBin(39.9))->GetMean(), hdp->ProjectionY("_c4", hdp->GetXaxis()->FindBin(30.1), hdp->GetXaxis()->FindBin(39.9))->GetRMS());
    }
    if (auto *h = get2("h2_dE_eta_phi"))
    {
      c->SetRightMargin(0.17);
      c->SetLogz(1);
      h->GetZaxis()->SetTitle("#Sigma (E_{emb} - E_{HIJ}) (GeV)");
      h->GetZaxis()->SetTitleOffset(1.3);
      h->SetMinimum(1);
      h->Draw("colz");
      header(0.19, 0.88, samplelab, "PYTHIA energy around the leading truth jet (p_{T} > 20 GeV, |#eta| < 0.7)");
      page();
    }
  }

  // ---- truth jets
  {
    auto *hj = get1("h_jetpt");
    auto *hl = get1("h_leadpt");
    if (hj && hl)
    {
      c->SetLogy(1);
      hj->SetLineColor(kBlack);
      hl->SetLineColor(kRed + 1);
      hj->SetLineWidth(2);
      hl->SetLineWidth(2);
      hj->SetMinimum(0.5);
      hj->SetMaximum(50 * hj->GetMaximum());
      hj->GetXaxis()->SetTitle("truth jet p_{T} (GeV), R = 0.4, |#eta| < 1.1");
      hj->Draw("hist");
      hl->Draw("hist same");
      auto *leg = new TLegend(0.60, 0.64, 0.92, 0.76);
      leg->AddEntry(hj, "all jets > 10 GeV", "l");
      leg->AddEntry(hl, "leading jet", "l");
      leg->Draw();
      header(0.19, 0.88, samplelab, "PYTHIA truth jets");
      page();
      fprintf(out, "truth jets: %.3f per event > 10 GeV; leading pT mean %.2f; events with lead > 20 / 30 / 40: %.0f / %.0f / %.0f\n", hj->GetEntries() / std::max(1.0, hn ? hn->GetBinContent(1) : 1.0), hl->GetMean(), hl->Integral(hl->FindBin(20.1), hl->GetNbinsX() + 1), hl->Integral(hl->FindBin(30.1), hl->GetNbinsX() + 1), hl->Integral(hl->FindBin(40.1), hl->GetNbinsX() + 1));
    }
    if (auto *h = get2("h2_jet_eta_phi"))
    {
      c->SetRightMargin(0.17);
      h->GetZaxis()->SetTitle("jets");
      h->GetZaxis()->SetTitleOffset(1.3);
      h->Draw("colz");
      header(0.19, 0.88, samplelab, "truth jets > 10 GeV, #eta-#phi");
      page();
    }
  }

  // ---- sEPD
  {
    const char *side[3] = {"S", "N", "NS"};
    const char *sidelab[3] = {"sEPD south", "sEPD north", "sEPD both"};
    TH1 *h[3];
    double ymax = 0;
    for (int i = 0; i < 3; ++i)
    {
      h[i] = get1(Form("h_sepd_psi2_%s", side[i]));
      if (h[i]) ymax = std::max(ymax, h[i]->GetMaximum());
    }
    if (ymax > 0)
    {
      auto *fr = frame("fr_psi", "#Psi_{2} (sEPD, shifted)", "events", -M_PI / 2, M_PI / 2, 0, 1.5 * ymax);
      auto *leg = new TLegend(0.62, 0.62, 0.92, 0.76);
      for (int i = 0; i < 3; ++i)
      {
        if (!h[i]) continue;
        h[i]->SetLineColor(kCols[i]);
        h[i]->SetLineWidth(2);
        h[i]->Draw("hist same");
        leg->AddEntry(h[i], sidelab[i], "l");
        fprintf(out, "sEPD psi2 %s: max/min bin %.3f\n", side[i], h[i]->GetMinimum() > 0 ? h[i]->GetMaximum() / h[i]->GetMinimum() : NAN);
      }
      leg->Draw();
      header(0.19, 0.88, samplelab, "sEPD event-plane flatness");
      page();
      delete fr;
    }
    if (auto *p = dynamic_cast<TProfile *>(f.Get("p_cos_sepd_rp")))
    {
      auto *fr = frame("fr_cos", "centrality (%)", "<cos 2(#Psi_{2}^{sEPD} - #Psi_{RP})>", 0, 100, 0, 1);
      p->SetMarkerStyle(20);
      p->Draw("same");
      header(0.19, 0.88, samplelab, "sEPD (both sides) vs the HIJING reaction plane");
      page();
      delete fr;
    }
  }
  c->Print((std::string(outpdf) + "]").c_str());
  fclose(out);
  std::printf("embed_qa_plot: wrote %s and %s\n", outpdf, txt.c_str());
}
