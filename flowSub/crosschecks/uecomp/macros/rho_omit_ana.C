// Robustness of the per-layer rho (jstgtf03 MULT median) against the number of omitted hardest kT jets,
// k = 0 ... 5 (nominal 2), per sample and block of segments.
//
//   root -l -b -q 'rho_omit_ana.C+("<UECompTree dir>", "<UEConeTree dir>", "<RhoOmitTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// Selection, stitching windows and weights as ue_ana.C (is_minbias, |zvtx| < 60; leading R = 0.4 truth jet in
// |eta| < 1.1 in [10, 20) / [20, 32) / [32, inf) GeV for Jet10 / 20 / 30, weight sigma_eff / N).
//
// Pedestal per tower of setting k: ped_k = rho_bkg_ue * rho_k / rho_2 (TowerRhoToBackground is linear in rho;
// rho_2 is checked against UECompTree rho_rho). True pedestal as ue_ana.C: MB the ring mean, jets the embedded
// ring energy minus its PYTHIA share, / N_good.
//
// Layer index l = 0 EMCal, 1 IHCal, 2 OHCal, 3 = sum of the three.
//   h3_pederr_L<l>     TH3D (pederr, centrality, k): R = 0.4 random-cone pedestal error
//                      pederr = sum_cone (ped_true - ped_k) / cosh  (GeV; > 0 = under-subtraction)
//   h3_bias_L<l>       TH3D (sum_i ped_k N_i / sum_i E_i^true - 1, centrality, k), l < 3
//   p3_pederr_nj       TProfile3D (centrality, number of R = 0.4 truth jets with pT > 10 GeV, |eta| < 1.1, k):
//                      mean pederr, all layers [jets]
//   p3_pederr_lead     TProfile3D (centrality, leading truth jet pT, k): the same [jets]
//   h2_rhocheck        TH2D (rho_2 - rho_rho, layer): must be a spike at 0
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile3D.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace rhoomit
{
  constexpr int kL = 3;
  constexpr int kE = 24;
  constexpr int kK = 6;      // settings k = 0 ... 5
  constexpr int kMaxOmit = 8;  // RhoOmitTree array stride
  constexpr int kNom = 2;    // nominal setting
  constexpr int kIR = 2;     // cone index of R = 0.4 in UEConeTree
}  // namespace rhoomit

void rho_omit_ana(const char *compdir, const char *conedir, const char *omitdir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using namespace rhoomit;
  const std::string smp = sample;
  const bool is_mb = (smp == "mb");
  const int jet = is_mb ? 0 : std::stoi(smp.substr(3));
  const std::map<int, std::pair<float, float>> window = {{10, {10, 20}}, {20, {20, 32}}, {30, {32, 1e9}}};

  double weight = 1;
  if (!is_mb)
  {
    std::ifstream in(xsecfile);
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
      double n, lumi, sig, rms;
      long long ntree = 0;
      ss >> name >> nf >> n >> lumi >> sig >> rms >> ntree;
      if (name == smp && ntree > 0)
      {
        weight = sig / static_cast<double>(ntree);
      }
    }
    if (weight == 1)
    {
      std::cout << "rho_omit_ana: no cross section for " << smp << " in " << xsecfile << std::endl;
      return;
    }
  }

  TFile fout(outfile, "RECREATE");
  const int nc = 20;
  TH3D *hPedErr[kL + 1], *hBias[kL];
  for (int l = 0; l <= kL; ++l)
  {
    hPedErr[l] = new TH3D(Form("h3_pederr_L%d", l), Form("layer %d: R = 0.4 pedestal error;#Sigma_{cone}(ped_{true} - ped_{k}) / cosh #eta (GeV);centrality (%%);omitted jets k", l),
                          800, -20, 20, nc, 0, 100, kK, -0.5, kK - 0.5);
    if (l < kL)
    {
      hBias[l] = new TH3D(Form("h3_bias_L%d", l), Form("layer %d;#Sigma ped_{k} N / #Sigma E^{true} - 1;centrality (%%);omitted jets k", l), 400, -1, 1, nc, 0, 100, kK, -0.5, kK - 0.5);
    }
  }
  auto *pNj = new TProfile3D("p3_pederr_nj", "R = 0.4 pedestal error, all layers;centrality (%);truth jets p_{T} > 10 GeV;omitted jets k", nc, 0, 100, 6, -0.5, 5.5, kK, -0.5, kK - 0.5);
  auto *pLead = new TProfile3D("p3_pederr_lead", "R = 0.4 pedestal error, all layers;centrality (%);leading truth jet p_{T} (GeV);omitted jets k", nc, 0, 100, 16, 0, 80, kK, -0.5, kK - 0.5);
  auto *hCheck = new TH2D("h2_rhocheck", "#rho_{2} - #rho (UECompTree);#Delta#rho;layer", 200, -1e-3, 1e-3, kL, -0.5, kL - 0.5);
  auto *h_events = new TH1D("h_events", "events;;", 5, 0, 5);
  for (int b = 1; b <= 5; ++b)
  {
    h_events->GetXaxis()->SetBinLabel(b, std::vector<const char *>{"read", "selected", "in window", "with friends", "segments"}[b - 1]);
  }

  int evt = 0, is_minbias = 0;
  float zvtx = 0, centile = 0, rho_rho[kL]{};
  float ue_rho[kL * kE]{};
  std::vector<float> *tpt = nullptr, *teta = nullptr;
  std::vector<int> *et_layer = nullptr, *et_ieta = nullptr;
  std::vector<float> *et_emb = nullptr;
  int cevt = 0, oevt = 0;
  float ring_sumE[kL * kE]{}, rc_eta[5]{}, rc_invcosh[5 * kL * kE]{};
  int ring_ngood[kL * kE]{};
  float orho[kL * kMaxOmit]{};
  int nomit[kMaxOmit]{};
  float flast[kL * kE];
  std::fill(std::begin(flast), std::end(flast), 1.f);

  for (int s = first; s < first + nseg; ++s)
  {
    TFile fc(Form("%s/%s/TREE_UECOMP_%s-%05d.root", compdir, sample, sample, s));
    auto *t = dynamic_cast<TTree *>(fc.Get("T"));
    TFile *fk = t ? TFile::Open(Form("%s/%s/TREE_UECONE_%s-%05d.root", conedir, sample, sample, s)) : nullptr;
    TTree *k = fk && !fk->IsZombie() ? dynamic_cast<TTree *>(fk->Get("T")) : nullptr;
    TFile *fo = k ? TFile::Open(Form("%s/%s/TREE_RHOOMIT_%s-%05d.root", omitdir, sample, sample, s)) : nullptr;
    TTree *o = fo && !fo->IsZombie() ? dynamic_cast<TTree *>(fo->Get("T")) : nullptr;
    if (!t || !k || !o || k->GetEntries() != t->GetEntries() || o->GetEntries() != t->GetEntries())
    {
      delete fo;
      delete fk;
      continue;
    }
    h_events->Fill(4);
    t->SetBranchStatus("*", false);
    for (const char *b : {"evt", "is_minbias", "zvtx", "centile", "rho_rho", "rho_bkg_ue"})
    {
      t->SetBranchStatus(b, true);
    }
    t->SetBranchAddress("evt", &evt);
    t->SetBranchAddress("is_minbias", &is_minbias);
    t->SetBranchAddress("zvtx", &zvtx);
    t->SetBranchAddress("centile", &centile);
    t->SetBranchAddress("rho_rho", rho_rho);
    t->SetBranchAddress("rho_bkg_ue", ue_rho);
    if (!is_mb)
    {
      for (const char *b : {"tjet04_pt", "tjet04_eta", "emb_tower_layer", "emb_tower_ieta", "emb_tower_e_emb"})
      {
        t->SetBranchStatus(b, true);
      }
      t->SetBranchAddress("tjet04_pt", &tpt);
      t->SetBranchAddress("tjet04_eta", &teta);
      t->SetBranchAddress("emb_tower_layer", &et_layer);
      t->SetBranchAddress("emb_tower_ieta", &et_ieta);
      t->SetBranchAddress("emb_tower_e_emb", &et_emb);
    }
    k->SetBranchStatus("*", false);
    for (const char *b : {"evt", "ring_sumE", "ring_ngood", "rc_eta", "rc_invcosh"})
    {
      k->SetBranchStatus(b, true);
    }
    k->SetBranchAddress("evt", &cevt);
    k->SetBranchAddress("ring_sumE", ring_sumE);
    k->SetBranchAddress("ring_ngood", ring_ngood);
    k->SetBranchAddress("rc_eta", rc_eta);
    k->SetBranchAddress("rc_invcosh", rc_invcosh);
    o->SetBranchAddress("evt", &oevt);
    o->SetBranchAddress("rho", orho);
    o->SetBranchAddress("nomit", nomit);

    for (Long64_t i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      h_events->Fill(0);
      if (is_minbias != 1 || !(std::abs(zvtx) < 60))
      {
        continue;
      }
      h_events->Fill(1);
      float lead = 0;
      int njet = 0;
      if (!is_mb)
      {
        for (size_t j = 0; j < tpt->size(); ++j)
        {
          if (std::abs((*teta)[j]) < 1.1)
          {
            lead = std::max(lead, (*tpt)[j]);
            njet += ((*tpt)[j] > 10) ? 1 : 0;
          }
        }
        const auto [lo, hi] = window.at(jet);
        if (lead < lo || lead >= hi)
        {
          continue;
        }
      }
      h_events->Fill(2, weight);
      k->GetEntry(i);
      o->GetEntry(i);
      if (cevt != evt || oevt != evt || nomit[kNom] != kNom)
      {
        continue;
      }
      h_events->Fill(3, weight);
      const float cent = 100 * centile;

      // true pedestal
      float tsum[kL * kE];
      for (int x = 0; x < kL * kE; ++x)
      {
        tsum[x] = ring_sumE[x];
      }
      if (!is_mb)
      {
        for (size_t q = 0; q < et_emb->size(); ++q)
        {
          const int l = (*et_layer)[q], ie = (*et_ieta)[q];
          if (l >= 0 && l < kL && ie >= 0 && ie < kE && std::isfinite((*et_emb)[q]))
          {
            tsum[(l * kE) + ie] -= (*et_emb)[q];
          }
        }
      }

      // rho -> pedestal factor per ring (cosh eta_corr), from the nominal
      float f[kL * kE];
      for (int l = 0; l < kL; ++l)
      {
        const float r2 = orho[(l * kMaxOmit) + kNom];
        hCheck->Fill(r2 - rho_rho[l], l);
        for (int ie = 0; ie < kE; ++ie)
        {
          const int x = (l * kE) + ie;
          if (std::abs(r2) > 1e-5 && std::isfinite(ue_rho[x]))
          {
            f[x] = ue_rho[x] / r2;
            flast[x] = f[x];
          }
          else
          {
            f[x] = flast[x];
          }
        }
      }

      const bool cone_ok = std::isfinite(rc_eta[kIR]);
      for (int kk = 0; kk < kK; ++kk)
      {
        double pe_all = 0;
        for (int l = 0; l < kL; ++l)
        {
          const float rk = orho[(l * kMaxOmit) + kk];
          double pe = 0, sumN = 0, sumE = 0;
          for (int ie = 0; ie < kE; ++ie)
          {
            const int x = (l * kE) + ie;
            const double ped = rk * f[x];
            if (ring_ngood[x] > 0)
            {
              const double pt = tsum[x] / ring_ngood[x];
              pe += (pt - ped) * rc_invcosh[(kIR * kL * kE) + x];
              sumN += ped * ring_ngood[x];
              sumE += tsum[x];
            }
          }
          if (cone_ok)
          {
            hPedErr[l]->Fill(pe, cent, kk, weight);
            pe_all += pe;
          }
          if (sumE > 0)
          {
            hBias[l]->Fill(sumN / sumE - 1, cent, kk, weight);
          }
        }
        if (cone_ok)
        {
          hPedErr[kL]->Fill(pe_all, cent, kk, weight);
          if (!is_mb)
          {
            pNj->Fill(cent, std::min(njet, 5), kk, pe_all, weight);
            pLead->Fill(cent, lead, kk, pe_all, weight);
          }
        }
      }
    }
    delete fo;
    delete fk;
  }
  fout.Write();
  std::cout << "rho_omit_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ", " << h_events->GetBinContent(4) << " (weighted) events with friends" << std::endl;
}
