// plot_v006_eta_weights.C -- compare the rho eta-weight modes of the v006 campaign.
//
// One PDF with, per calorimeter layer where relevant:
//   1  UE per tower vs eta ring: truth proxy and what each mode removed
//   2  removed / truth-proxy UE vs eta ring          <- the key figure
//   3  event-by-event RMS(removed - truth) / truth   <- noise of each mode
//   4  the event-by-event weight stored with rho (mean and spread)
//   5  seed |eta| density in data, with and without seed flattening
//   6  seed |eta| density in simulation, same
//   7  truth-jet finding and purity per seed method, with and without flattening
//   8  jet energy scale and resolution vs truth pT per mode
//
//   root -b -q 'macros/hijing/plot_v006_eta_weights.C("v006_eta_weights.pdf")'
#include <TCanvas.h>
#include <TFile.h>
#include <TGraph.h>
#include <TH1.h>
#include <TH2.h>
#include <TLatex.h>
#include <TLegend.h>
#include <TLine.h>
#include <TProfile.h>
#include <TStyle.h>
#include <iostream>
#include <string>
#include <vector>

namespace
{
  const std::string kBase = "/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/";
  const char *kLay[3] = {"emcal", "ihcal", "ohcal"};
  const char *kLayName[3] = {"EMCal (retowered)", "IHCal", "OHCal"};

  struct Mode
  {
    std::string tag, label;
    int color, marker, style;
    bool path_b;  // read path B (the iterative side of the iter file)
    std::string file_kind;
  };

  // the modes drawn on the UE pages; iterative comes from the iter file's path B
  std::vector<Mode> ue_modes()
  {
    return {
        {"wfile", "file weights", kBlack, 20, 1, false, "sim_jet30"},
        {"wflat", "flat (w = 1)", kGray + 1, 25, 1, false, "sim_jet30"},
        {"wregional", "regional", kAzure + 2, 21, 1, false, "sim_jet30"},
        {"wstrip", "strip", kRed + 1, 22, 1, false, "sim_jet30"},
        {"wregional_sf", "regional, flat. seeds", kAzure + 2, 24, 2, false, "sim_jet30"},
        {"wstrip_sf", "strip, flat. seeds", kRed + 1, 26, 2, false, "sim_jet30"},
        {"wfile", "iterative", kGreen + 2, 29, 1, true, "sim_jet30_iter"},
    };
  }

  TFile *open_file(const Mode &m)
  {
    const std::string p = kBase + "rhosub_v006_" + m.tag + "/HISTS_RHOSUB_" + m.file_kind +
                          "_rhosub_v006_" + m.tag + ".root";
    auto *f = TFile::Open(p.c_str());
    if (!f || f->IsZombie())
    {
      std::cout << "  cannot open " << p << std::endl;
      return nullptr;
    }
    return f;
  }

  TFile *open_data(const std::string &tag)
  {
    const std::string p = kBase + "rhosub_v006_" + tag + "/HISTS_RHOSUB_data_54912_rhosub_v006_" + tag + ".root";
    auto *f = TFile::Open(p.c_str());
    if (!f || f->IsZombie()) { return nullptr; }
    return f;
  }

  void style_h(TH1 *h, const Mode &m)
  {
    h->SetLineColor(m.color);
    h->SetMarkerColor(m.color);
    h->SetMarkerStyle(m.marker);
    h->SetMarkerSize(0.9);
    h->SetLineStyle(m.style);
    h->SetLineWidth(2);
    h->SetStats(0);
    h->SetTitle("");
  }

  void note(const char *t, double x, double y, double size = 0.045)
  {
    TLatex l;
    l.SetNDC();
    l.SetTextSize(size);
    l.DrawLatex(x, y, t);
  }

  // mean per ring of a TProfile, as a plain histogram
  TH1 *means(TProfile *p, const char *name)
  {
    auto *h = static_cast<TH1 *>(p->ProjectionX(name));
    h->SetDirectory(nullptr);
    return h;
  }

  // per-ring spread stored in a TProfile booked with option "s"
  TH1 *spreads(TProfile *p, TProfile *ref, const char *name)
  {
    auto *h = static_cast<TH1 *>(p->ProjectionX(name));
    h->SetDirectory(nullptr);
    for (int b = 1; b <= h->GetNbinsX(); ++b)
    {
      const double t = ref->GetBinContent(b);
      h->SetBinContent(b, (t != 0 && p->GetBinEntries(b) > 0) ? p->GetBinError(b) / std::abs(t) : 0.0);
      h->SetBinError(b, 0.0);
    }
    return h;
  }
}  // namespace

void plot_v006_eta_weights(const char *outpdf = "v006_eta_weights.pdf")
{
  gStyle->SetOptStat(0);
  gStyle->SetPadTickX(1);
  gStyle->SetPadTickY(1);
  // ROOT prints to an A4 page, so use an A4-shaped canvas (portrait) and stack the
  // panels; anything wider is drawn small in a corner and clipped
  gStyle->SetLabelSize(0.05, "xyz");
  gStyle->SetTitleSize(0.055, "xyz");
  gStyle->SetTitleOffset(1.0, "x");
  gStyle->SetTitleOffset(0.85, "y");
  gStyle->SetPadLeftMargin(0.10);
  gStyle->SetPadRightMargin(0.03);
  gStyle->SetPadBottomMargin(0.14);
  gStyle->SetPadTopMargin(0.07);
  const std::string pdf = outpdf;
  auto *c = new TCanvas("c", "c", 1000, 1400);
  c->Print((pdf + "[").c_str());

  auto modes = ue_modes();
  std::vector<TFile *> files;
  for (auto &m : modes) { files.push_back(open_file(m)); }

  // ---------------- page 1: UE per ring, absolute ----------------
  for (int page = 0; page < 3; ++page)
  {
    // page 0 = absolute UE, 1 = ratio to truth, 2 = event-by-event spread
    c->Clear();
    c->Divide(1, 3);
    for (int l = 0; l < 3; ++l)
    {
      c->cd(l + 1);
      if (page == 2) { gPad->SetLogy(); }
      auto *leg = new TLegend(0.13, 0.63, 0.70, 0.92);
      leg->SetNColumns(2);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextSize(0.042);
      bool first = true;
      // the truth proxy itself, from the file-weight run
      TProfile *tref = nullptr;
      if (files[0]) { tref = static_cast<TProfile *>(files[0]->Get(Form("p_truthue_vs_ieta_%s", kLay[l]))); }
      if (page == 0 && tref)
      {
        auto *h = means(tref, Form("truth_%d_%d", l, page));
        h->SetLineColor(kOrange + 7);
        h->SetFillColorAlpha(kOrange + 7, 0.25);
        h->SetLineWidth(3);
        h->SetStats(0);
        h->SetTitle("");
        h->GetXaxis()->SetTitle("tower #eta ring");
        h->GetYaxis()->SetTitle("#LTUE per tower#GT [GeV]");
        h->GetYaxis()->SetRangeUser(0, 1.75 * h->GetMaximum());
        h->Draw("hist");
        leg->AddEntry(h, "truth proxy (towers away from PYTHIA jets)", "lf");
        first = false;
      }
      for (size_t k = 0; k < modes.size(); ++k)
      {
        if (!files[k]) { continue; }
        auto *rm = static_cast<TProfile *>(files[k]->Get(
            Form(modes[k].path_b ? "p_rmSUB1_vs_ieta_%s" : "p_rmMULT_vs_ieta_%s", kLay[l])));
        auto *tr = static_cast<TProfile *>(files[k]->Get(Form("p_truthue_vs_ieta_%s", kLay[l])));
        auto *dv = static_cast<TProfile *>(files[k]->Get(
            Form(modes[k].path_b ? "p_dSUB1_vs_ieta_%s" : "p_dMULT_vs_ieta_%s", kLay[l])));
        if (!rm || !tr || !dv) { continue; }
        TH1 *h = nullptr;
        if (page == 0)
        {
          h = means(rm, Form("rm_%zu_%d", k, l));
          for (int b = 1; b <= h->GetNbinsX(); ++b) { h->SetBinError(b, 0.0); }
        }
        else if (page == 1)
        {
          h = means(rm, Form("ra_%zu_%d", k, l));
          auto *d = means(tr, Form("tr_%zu_%d", k, l));
          h->Divide(d);
          // the statistical error on the mean is huge for strip (heavy tails); its
          // instability is page 3, so do not let it swamp this panel
          for (int b = 1; b <= h->GetNbinsX(); ++b) { h->SetBinError(b, 0.0); }
        }
        else
        {
          h = spreads(dv, tr, Form("sp_%zu_%d", k, l));
        }
        style_h(h, modes[k]);
        h->GetXaxis()->SetTitle("tower #eta ring");
        h->GetYaxis()->SetTitle(page == 0 ? "#LTUE per tower#GT [GeV]"
                                          : (page == 1 ? "removed / truth-proxy UE"
                                                       : "RMS(removed - truth) / truth"));
        if (page == 1) { h->GetYaxis()->SetRangeUser(0.2, 1.8); }
        if (page == 2) { h->GetYaxis()->SetRangeUser(0.1, 400); }
        h->Draw(first ? "p" : "p same");
        first = false;
        leg->AddEntry(h, modes[k].label.c_str(), "p");
      }
      if (page == 1)
      {
        TLine ln;
        ln.SetLineStyle(2);
        ln.DrawLine(-0.5, 1.0, 23.5, 1.0);
      }
      if (l == 0) { leg->Draw(); }
      note(kLayName[l], 0.76, 0.86, 0.055);
    }
    c->cd(0);
    note(page == 0 ? "UE removed per tower vs #eta ring, sim jet30 (189 673 events per mode)"
                   : (page == 1 ? "removed / truth-proxy UE per #eta ring -- 1.0 = correct on average"
                                : "event-by-event RMS of (removed - truth) / truth UE -- the noise each mode adds"),
         0.03, 0.985, 0.019);
    c->Print(pdf.c_str());
  }

  // ---------------- page 4: the stored event-by-event weights ----------------
  c->Clear();
  c->Divide(1, 3);
  for (int l = 0; l < 3; ++l)
  {
    c->cd(l + 1);
    auto *leg = new TLegend(0.13, 0.66, 0.52, 0.92);
    leg->SetBorderSize(0);
    leg->SetFillStyle(0);
    leg->SetTextSize(0.033);
    bool first = true;
    for (size_t k = 0; k < modes.size(); ++k)
    {
      if (!files[k] || modes[k].path_b) { continue; }
      if (modes[k].tag == "wfile" || modes[k].tag == "wflat") { continue; }
      auto *p = static_cast<TProfile *>(files[k]->Get(Form("p_wevt_vs_ieta_%s", kLay[l])));
      if (!p || p->GetEntries() == 0) { continue; }
      auto *h = means(p, Form("w_%zu_%d", k, l));
      style_h(h, modes[k]);
      h->GetXaxis()->SetTitle("tower #eta ring");
      h->GetYaxis()->SetTitle("stored weight w (mean, bars = event spread)");
      h->GetYaxis()->SetRangeUser(-1.0, 4.0);
      for (int b = 1; b <= h->GetNbinsX(); ++b) { h->SetBinError(b, p->GetBinError(b)); }
      h->Draw(first ? "e1" : "e1 same");
      first = false;
      leg->AddEntry(h, modes[k].label.c_str(), "lp");
    }
    TLine ln;
    ln.SetLineStyle(2);
    ln.DrawLine(-0.5, 1.0, 23.5, 1.0);
    if (l == 0) { leg->Draw(); }
    note(kLayName[l], 0.76, 0.86, 0.055);
  }
  c->cd(0);
  note("event-by-event weight stored with #rho; bars = spread over events (strip explodes where the layer mean #approx 0)",
       0.03, 0.985, 0.019);
  c->Print(pdf.c_str());

  // ---------------- pages 5-6: seed |eta| density, data then sim ----------------
  for (int isdata = 1; isdata >= 0; --isdata)
  {
    c->Clear();
    c->Divide(1, 3);
    const char *meth[3] = {"rho_emcal", "rho_ihcal", "rho_ohcal"};
    const char *mname[3] = {"EMCal seeds", "IHCal seeds", "OHCal seeds"};
    for (int m = 0; m < 3; ++m)
    {
      c->cd(m + 1);
      auto *leg = new TLegend(0.13, 0.74, 0.62, 0.92);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextSize(0.042);
      bool first = true;
      for (int sf = 0; sf < 2; ++sf)
      {
        const std::string tag = sf ? "wregional_sf" : "wregional";
        TFile *f = isdata ? open_data(tag) : nullptr;
        if (!isdata)
        {
          Mode mm{tag, "", 0, 0, 1, false, "sim_jet30"};
          f = open_file(mm);
        }
        if (!f) { continue; }
        auto *h = static_cast<TH1 *>(f->Get(Form("h_seed_eta_%s", meth[m])));
        if (!h) { continue; }
        auto *hh = static_cast<TH1 *>(h->Clone(Form("se_%d_%d_%d", isdata, m, sf)));
        hh->SetDirectory(nullptr);
        if (hh->Integral() > 0) { hh->Scale(1.0 / hh->Integral() / hh->GetBinWidth(1)); }
        hh->SetLineColor(sf ? kRed + 1 : kBlack);
        hh->SetLineWidth(2);
        hh->SetLineStyle(sf ? 2 : 1);
        hh->SetStats(0);
        hh->SetTitle("");
        hh->GetXaxis()->SetTitle("seed #eta");
        hh->GetYaxis()->SetTitle("seeds / unit #eta (normalized)");
        hh->GetYaxis()->SetRangeUser(0, 1.15);
        hh->Draw(first ? "hist" : "hist same");
        first = false;
        leg->AddEntry(hh, sf ? "seeds ranked by flattened p_{T}" : "seeds ranked by p_{T}", "l");
      }
      if (m == 0) { leg->Draw(); }
      note(mname[m], 0.76, 0.86, 0.055);
    }
    c->cd(0);
    note(isdata ? "seed #eta density, run 54912 data (113 302 events): the 0.7 < |#eta| < 0.9 pile-up and what flattening does to it"
                : "seed #eta density, sim jet30 (189 673 events)",
         0.03, 0.985, 0.019);
    c->Print(pdf.c_str());
  }

  // ---------------- page 7: truth finding and purity ----------------
  c->Clear();
  c->Divide(1, 2);
  {
    const char *meth[5] = {"dtb", "rho_all", "rho_emcal", "rho_ihcal", "rho_ohcal"};
    const char *mlab[5] = {"DTBv1 (all-layer)", "replica all-layer", "EMCal", "IHCal", "OHCal"};
    for (int which = 0; which < 2; ++which)  // 0 = both found, 1 = purity
    {
      c->cd(which + 1);
      auto *hs = new TH1F(Form("eff_%d", which), "", 5, 0, 5);
      auto *hf = new TH1F(Form("efff_%d", which), "", 5, 0, 5);
      for (int m = 0; m < 5; ++m)
      {
        for (int sf = 0; sf < 2; ++sf)
        {
          Mode mm{sf ? "wregional_sf" : "wregional", "", 0, 0, 1, false, "sim_jet30"};
          auto *f = open_file(mm);
          if (!f) { continue; }
          auto *nf = static_cast<TH1 *>(f->Get(Form("h_st_nfound_%s", meth[m])));
          auto *all = static_cast<TH1 *>(f->Get(Form("h_st_seed_pt_all_%s", meth[m])));
          auto *mat = static_cast<TH1 *>(f->Get(Form("h_st_seed_pt_matched_%s", meth[m])));
          if (!nf || !all || !mat || all->GetEntries() == 0) { continue; }
          const double v = which == 0
                               ? 100.0 * nf->GetBinContent(nf->FindBin(2)) / nf->Integral(0, nf->GetNbinsX() + 1)
                               : 100.0 * mat->GetEntries() / all->GetEntries();
          (sf ? hf : hs)->SetBinContent(m + 1, v);
          (sf ? hf : hs)->GetXaxis()->SetBinLabel(m + 1, mlab[m]);
          f->Close();
        }
      }
      for (auto *h : {hs, hf})
      {
        h->SetStats(0);
        h->SetTitle("");
        h->GetYaxis()->SetTitle(which == 0 ? "both leading truth jets found [%]" : "seed purity [%]");
        h->GetYaxis()->SetRangeUser(0, 105);
        h->GetXaxis()->SetLabelSize(0.045);
      }
      hs->SetFillColorAlpha(kAzure + 1, 0.55);
      hf->SetFillColorAlpha(kRed + 1, 0.45);
      hs->SetBarWidth(0.42);
      hs->SetBarOffset(0.06);
      hf->SetBarWidth(0.42);
      hf->SetBarOffset(0.52);
      hs->Draw("bar");
      hf->Draw("bar same");
      auto *leg = new TLegend(0.40, 0.78, 0.88, 0.89);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->AddEntry(hs, "seeds ranked by p_{T}", "f");
      leg->AddEntry(hf, "ranked by flattened p_{T}", "f");
      leg->Draw();
    }
  }
  c->cd(0);
  note("seed quality vs the two leading truth jets, sim jet30: flattening costs 4-5 points per layer", 0.03, 0.985, 0.019);
  c->Print(pdf.c_str());

  // ---------------- page 8: JES / JER ----------------
  c->Clear();
  c->Divide(1, 2);
  {
    for (int which = 0; which < 2; ++which)  // 0 = JES, 1 = JER
    {
      c->cd(which + 1);
      auto *leg = new TLegend(0.55, 0.62, 0.96, 0.93);
      leg->SetNColumns(2);
      leg->SetBorderSize(0);
      leg->SetFillStyle(0);
      leg->SetTextSize(0.040);
      bool first = true;
      for (size_t k = 0; k < modes.size(); ++k)
      {
        if (!files[k]) { continue; }
        if (modes[k].style == 2) { continue; }  // skip the flattened duplicates here
        auto *h2 = static_cast<TH2 *>(files[k]->Get(modes[k].path_b ? "h_jes_sub1" : "h_jes_rho"));
        if (!h2) { continue; }
        auto *h = h2->ProjectionX(Form("jes_%zu_%d", k, which));
        h->Reset();
        h->SetDirectory(nullptr);
        for (int b = 1; b <= h2->GetNbinsX(); ++b)
        {
          auto *py = h2->ProjectionY("py", b, b);
          if (py->GetEntries() > 50)
          {
            const double mean = py->GetMean();
            h->SetBinContent(b, which == 0 ? mean : (mean > 0 ? py->GetRMS() / mean : 0.0));
            h->SetBinError(b, 0.0);
          }
          delete py;
        }
        style_h(h, modes[k]);
        h->GetXaxis()->SetTitle("p_{T}^{truth} [GeV]");
        h->GetYaxis()->SetTitle(which == 0 ? "#LTp_{T}^{reco} / p_{T}^{truth}#GT" : "RMS / mean");
        h->GetYaxis()->SetRangeUser(which == 0 ? 0.6 : 0.0, which == 0 ? 1.1 : 0.65);
        h->Draw(first ? "p" : "p same");
        first = false;
        leg->AddEntry(h, modes[k].label.c_str(), "p");
      }
      leg->Draw();
    }
  }
  c->cd(0);
  note("truth-matched jets (anti-k_{T} R = 0.3 from subtracted towers, truth R = 0.3, |#eta| < 0.8); no JES correction applied",
       0.03, 0.985, 0.019);
  c->Print(pdf.c_str());

  c->Print((pdf + "]").c_str());
  std::cout << "wrote " << pdf << std::endl;
}
