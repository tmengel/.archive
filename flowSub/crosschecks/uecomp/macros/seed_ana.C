// Seeds of the background methods, per sample and block of segments.
//
//   root -l -b -q 'seed_ana.C+("<UECompTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// Methods (index m):
//   0 iter2  iterative method, 2nd-iteration seeds (iter2_*: subtracted R = 0.2 jets, prop_SeedItr == 2)
//   1 rho    per-layer rho seeds, union of the three layers (rho_*: the 2 hardest kT R = 0.4 jets per layer)
//   2 rhoE   rho seeds of the EMCal layer (rho_src == 0)
//   3 rhoI   rho seeds of the IHCal layer (rho_src == 1)
//   4 rhoO   rho seeds of the OHCal layer (rho_src == 2)
//   5 cf     CaloFlow internal regions (cf_reg_*, src == 0)
// Selection and weights as ue_ana.C (is_minbias, |zvtx| < 60; jets stitched: leading R = 0.4 truth jet |eta| < 1.1 in
// [10,20) / [20,32) / [32,inf) GeV, weight sigma_eff / N; MB weight 1).
//
// Output
//   h2_map_<m>_c<k>        TH2D (eta, phi) of the seeds, centrality class k = 0..3 (0-10, 10-30, 30-50, 50-80 %), 4 = all
//   h2_nseed_<m>           TH2D (seeds per event, centrality)
//   h2_iter1D_promoted     TH2D (D, centrality): 1st-iteration seeds whose raw jet became a 2nd-iteration seed
//                          (matched by identical constituent towers)
//   h2_iter1D_other        TH2D (D, centrality): the other 1st-iteration seeds
//   h2_iter2_from          TH2D (0 = raw jet was a 1st-iteration seed, 1 = was not, centrality)
//   h2_iter2_pt            TH2D (subtracted pT of the 2nd-iteration seeds, centrality)
//   h3_tj_all              TH3D (truth pT, centrality, |phi_jet - Psi2^RP|): R = 0.4 truth jets, pT > 10, |eta| < 0.7
//   h3_tj_found_<m>        same, with a seed of method m within dR < kMatchR (0.3)
// Per-layer rho diagnostics (layer l = 0 EMCal, 1 IHCal, 2 OHCal):
//   h3_jetET_L<l>          TH3D (PYTHIA E_T of the truth jet within dR < 0.4 in layer l, truth pT, centrality) [jets]
//   p2_share_L<l>          TProfile2D (truth pT, centrality): layer l's share of the jet's E_T          [jets]
//   h3_ratio_L<l>          TH3D (jet E_T in layer l / E_T of the layer's 2nd-hardest rho seed, centrality,
//                          found by a rho seed of that layer within kMatchR: 0 / 1)                  [jets]
//   h3_dr_L<l>             TH3D (dR to the nearest rho seed of layer l, truth pT, centrality)          [jets]
//   h2_seed1_L<l>, h2_seed2_L<l>  TH2D (E_T of the hardest / 2nd-hardest rho seed of layer l, centrality)
//   h2_rcsig_L<l>          TH2D (random-cone delta pT in layer l, R = 0.4, exact ring-mean pedestal, centrality) [MB,
//                          needs the UEConeTree friends]: the per-layer UE fluctuation
//   h3_lj<k>_all, h3_lj<k>_found_<m>   the same for the leading (k = 0) and subleading (k = 1) truth jet among the
//                          jets with |eta| < 0.7 (fully inside the calorimeter), pT > 10 GeV
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile2D.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <set>
#include <sstream>
#include <string>
#include <vector>

namespace seedana
{
  constexpr int kNM = 6;
  constexpr float kMatchR = 0.3;  // seed - truth jet matching radius
  const char *kSM[kNM] = {"iter2", "rho", "rhoE", "rhoI", "rhoO", "cf"};
  const std::vector<std::pair<int, int>> kCls = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  float dphi_wrap(float a, float b) { return std::remainder(a - b, 2 * static_cast<float>(M_PI)); }
  float fold2(float phi, float psi)
  {
    float d = std::fmod(phi - psi, static_cast<float>(M_PI));
    if (d < 0)
    {
      d += M_PI;
    }
    return d > M_PI / 2 ? static_cast<float>(M_PI) - d : d;
  }
}  // namespace seedana

void seed_ana(const char *compdir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using namespace seedana;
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
      std::cout << "seed_ana: no cross section for " << smp << std::endl;
      return;
    }
  }

  TFile fout(outfile, "RECREATE");
  const int nc = 20;
  TH2D *hMap[kNM][5], *hN[kNM];
  TH3D *hFound[kNM];
  for (int m = 0; m < kNM; ++m)
  {
    for (int k = 0; k < 5; ++k)
    {
      hMap[m][k] = new TH2D(Form("h2_map_%s_c%d", kSM[m], k), Form("%s seeds;#eta;#phi", kSM[m]), 48, -1.2, 1.2, 64, -M_PI, M_PI);
    }
    hN[m] = new TH2D(Form("h2_nseed_%s", kSM[m]), Form("%s seeds per event;seeds;centrality (%%)", kSM[m]), 41, -0.5, 40.5, nc, 0, 100);
  }
  auto *hD1 = new TH2D("h2_iter1D_promoted", "1st-iteration seeds that became 2nd-iteration seeds;D;centrality (%)", 100, 0, 50, nc, 0, 100);
  auto *hD0 = new TH2D("h2_iter1D_other", "other 1st-iteration seeds;D;centrality (%)", 100, 0, 50, nc, 0, 100);
  auto *hFrom = new TH2D("h2_iter2_from", "2nd-iteration seed: raw jet was (0) / was not (1) a 1st-iteration seed;;centrality (%)", 2, 0, 2, nc, 0, 100);
  auto *hPt2 = new TH2D("h2_iter2_pt", "2nd-iteration seeds;subtracted p_{T} (GeV);centrality (%)", 120, 0, 120, nc, 0, 100);
  const int npt = 20;
  auto *hAll = new TH3D("h3_tj_all", "truth jets R=0.4 p_{T}>10 |#eta|<0.7;p_{T}^{truth} (GeV);centrality (%);|#phi - #Psi_{2}^{RP}|", npt, 10, 60, nc, 0, 100, 8, 0, M_PI / 2);
  for (int m = 0; m < kNM; ++m)
  {
    hFound[m] = static_cast<TH3D *>(hAll->Clone(Form("h3_tj_found_%s", kSM[m])));
  }
  TH3D *hLAll[2], *hLFound[2][kNM];
  for (int k = 0; k < 2; ++k)
  {
    hLAll[k] = static_cast<TH3D *>(hAll->Clone(Form("h3_lj%d_all", k)));
    hLAll[k]->SetTitle(k == 0 ? "leading truth jet |#eta|<0.7" : "subleading truth jet |#eta|<0.7");
    for (int m = 0; m < kNM; ++m)
    {
      hLFound[k][m] = static_cast<TH3D *>(hAll->Clone(Form("h3_lj%d_found_%s", k, kSM[m])));
    }
  }
  for (TH1 *h : std::vector<TH1 *>{hD1, hD0, hFrom, hPt2, hAll})
  {
    h->Sumw2();
  }
  for (int m = 0; m < kNM; ++m)
  {
    hFound[m]->Sumw2();
  }
  // per-layer rho diagnostics
  TH3D *hJetET[3], *hRatio[3], *hDr[3];
  TProfile2D *pShare[3];
  TH2D *hSeed1[3], *hSeed2[3], *hRcSig[3];
  for (int l = 0; l < 3; ++l)
  {
    hJetET[l] = new TH3D(Form("h3_jetET_L%d", l), "jet E_T in the layer;E_{T}^{jet, layer} (GeV);p_{T}^{truth} (GeV);centrality (%)", 120, 0, 60, npt, 10, 60, nc, 0, 100);
    pShare[l] = new TProfile2D(Form("p2_share_L%d", l), "layer share of the jet E_T;p_{T}^{truth} (GeV);centrality (%)", npt, 10, 60, nc, 0, 100);
    hRatio[l] = new TH3D(Form("h3_ratio_L%d", l), "jet E_T in the layer / 2nd-hardest seed E_T;ratio;centrality (%);found", 60, 0, 3, nc, 0, 100, 2, 0, 2);
    hDr[l] = new TH3D(Form("h3_dr_L%d", l), "dR to the nearest rho seed of the layer;#DeltaR;p_{T}^{truth} (GeV);centrality (%)", 60, 0, 3, npt, 10, 60, nc, 0, 100);
    hSeed1[l] = new TH2D(Form("h2_seed1_L%d", l), "hardest rho seed E_T;E_{T} (GeV);centrality (%)", 200, 0, 100, nc, 0, 100);
    hSeed2[l] = new TH2D(Form("h2_seed2_L%d", l), "2nd-hardest rho seed E_T;E_{T} (GeV);centrality (%)", 200, 0, 100, nc, 0, 100);
    hRcSig[l] = new TH2D(Form("h2_rcsig_L%d", l), "random cone R=0.4, layer delta pT (ring-mean pedestal);#delta p_{T} (GeV);centrality (%)", 400, -20, 20, nc, 0, 100);
  }
  float tphi_tab[3][64];
  {
    std::ifstream in("/sphenix/user/tmengel/flowSub/crosschecks/uecomp/output/tower_phi.txt");
    std::string line;
    while (std::getline(in, line))
    {
      if (line.empty() || line[0] == '#')
      {
        continue;
      }
      std::istringstream ss(line);
      int ll;
      ss >> ll;
      for (int j = 0; j < 64; ++j)
      {
        ss >> tphi_tab[ll][j];
      }
    }
  }
  std::string conedir = compdir;
  conedir.replace(conedir.find("/uecomp/"), 8, "/uecone/");
  auto *h_events = new TH1D("h_events", "events;;", 3, 0, 3);

  int evt = 0, is_minbias = 0;
  float zvtx = 0, centile = 0, psi_rp[6]{};
  std::vector<float> *i2pt = nullptr, *i2eta = nullptr, *i2phi = nullptr, *i1prop = nullptr, *i1eta = nullptr, *i1phi = nullptr;
  std::vector<int> *i2cs = nullptr, *i2cl = nullptr, *i2cc = nullptr, *i1cs = nullptr, *i1cl = nullptr, *i1cc = nullptr;
  std::vector<float> *reta = nullptr, *rphi = nullptr, *ceta = nullptr, *cphi = nullptr, *tpt = nullptr, *teta = nullptr, *tphi = nullptr;
  std::vector<int> *rsrc = nullptr, *csrc = nullptr;
  std::vector<float> *rprop = nullptr, *ringeta = nullptr, *etemb = nullptr;
  std::vector<int> *ringl = nullptr, *ringi = nullptr, *etl = nullptr, *eti = nullptr, *etp = nullptr;
  float k_rc_sumET[360], k_rc_invcosh[360], k_ring_sumE[72];
  int k_ring_ngood[72], k_evt = 0;

  for (int s = first; s < first + nseg; ++s)
  {
    TFile fc(Form("%s/%s/TREE_UECOMP_%s-%05d.root", compdir, sample, sample, s));
    auto *t = dynamic_cast<TTree *>(fc.Get("T"));
    if (!t)
    {
      continue;
    }
    t->SetBranchStatus("*", false);
    const std::vector<std::pair<const char *, void *>> b = {
        {"evt", &evt}, {"is_minbias", &is_minbias}, {"zvtx", &zvtx}, {"centile", &centile}, {"psi_rp", psi_rp},
        {"iter2_pt", &i2pt}, {"iter2_eta", &i2eta}, {"iter2_phi", &i2phi}, {"iter2_con_seed", &i2cs}, {"iter2_con_layer", &i2cl}, {"iter2_con_ch", &i2cc},
        {"iter1_prop", &i1prop}, {"iter1_eta", &i1eta}, {"iter1_phi", &i1phi}, {"iter1_con_seed", &i1cs}, {"iter1_con_layer", &i1cl}, {"iter1_con_ch", &i1cc},
        {"rho_eta", &reta}, {"rho_phi", &rphi}, {"rho_src", &rsrc}, {"rho_prop", &rprop}, {"cf_reg_eta", &ceta}, {"cf_reg_phi", &cphi}, {"cf_reg_src", &csrc},
        {"cf_ring_layer", &ringl}, {"cf_ring_ieta", &ringi}, {"cf_ring_eta", &ringeta}};
    for (const auto &[n, p] : b)
    {
      t->SetBranchStatus(n, true);
      t->SetBranchAddress(n, p);
    }
    if (!is_mb)
    {
      for (const auto &[n, p] : std::vector<std::pair<const char *, std::vector<float> **>>{{"tjet04_pt", &tpt}, {"tjet04_eta", &teta}, {"tjet04_phi", &tphi}})
      {
        t->SetBranchStatus(n, true);
        t->SetBranchAddress(n, p);
      }
      for (const auto &[n, p] : std::vector<std::pair<const char *, std::vector<int> **>>{{"emb_tower_layer", &etl}, {"emb_tower_ieta", &eti}, {"emb_tower_iphi", &etp}})
      {
        t->SetBranchStatus(n, true);
        t->SetBranchAddress(n, p);
      }
      t->SetBranchStatus("emb_tower_e_emb", true);
      t->SetBranchAddress("emb_tower_e_emb", &etemb);
    }
    // MB: the cone friend, for the per-layer fluctuation
    TFile *fk = nullptr;
    TTree *k = nullptr;
    if (is_mb)
    {
      fk = TFile::Open(Form("%s/mb/TREE_UECONE_mb-%05d.root", conedir.c_str(), s));
      k = fk && !fk->IsZombie() ? dynamic_cast<TTree *>(fk->Get("T")) : nullptr;
      if (k && k->GetEntries() == t->GetEntries())
      {
        k->SetBranchAddress("evt", &k_evt);
        k->SetBranchAddress("rc_sumET", k_rc_sumET);
        k->SetBranchAddress("rc_invcosh", k_rc_invcosh);
        k->SetBranchAddress("ring_sumE", k_ring_sumE);
        k->SetBranchAddress("ring_ngood", k_ring_ngood);
      }
      else
      {
        k = nullptr;
      }
    }
    for (Long64_t i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      h_events->Fill(0);
      if (is_minbias != 1 || !(std::abs(zvtx) < 60))
      {
        continue;
      }
      double w = weight;
      if (!is_mb)
      {
        float lead = 0;
        for (size_t j = 0; j < tpt->size(); ++j)
        {
          if (std::abs((*teta)[j]) < 1.1 && (*tpt)[j] > lead)
          {
            lead = (*tpt)[j];
          }
        }
        const auto [lo, hi] = window.at(jet);
        if (lead < lo || lead >= hi)
        {
          continue;
        }
      }
      h_events->Fill(1, w);
      const float cent = 100 * centile;
      int kc = -1;
      for (size_t k = 0; k < kCls.size(); ++k)
      {
        if (cent >= kCls[k].first && cent < kCls[k].second)
        {
          kc = static_cast<int>(k);
        }
      }

      // seed lists per method
      std::vector<std::pair<float, float>> seeds[kNM];
      for (size_t j = 0; j < i2eta->size(); ++j)
      {
        seeds[0].emplace_back((*i2eta)[j], (*i2phi)[j]);
        hPt2->Fill((*i2pt)[j], cent, w);
      }
      for (size_t j = 0; j < reta->size(); ++j)
      {
        seeds[1].emplace_back((*reta)[j], (*rphi)[j]);
        const int l = (*rsrc)[j];
        if (l >= 0 && l < 3)
        {
          seeds[2 + l].emplace_back((*reta)[j], (*rphi)[j]);
        }
      }
      for (size_t j = 0; j < ceta->size(); ++j)
      {
        if ((*csrc)[j] == 0)
        {
          seeds[5].emplace_back((*ceta)[j], (*cphi)[j]);
        }
      }
      for (int m = 0; m < kNM; ++m)
      {
        hN[m]->Fill(seeds[m].size(), cent, w);
        for (const auto &[e, p] : seeds[m])
        {
          hMap[m][4]->Fill(e, p, w);
          if (kc >= 0)
          {
            hMap[m][kc]->Fill(e, p, w);
          }
        }
      }

      // D of the 1st-iteration seeds that became 2nd-iteration seeds: identical constituent towers
      std::map<std::set<long>, int> i1sets;  // constituent set -> iter1 seed index
      {
        std::vector<std::set<long>> sets(i1prop->size());
        for (size_t q = 0; q < i1cs->size(); ++q)
        {
          sets[(*i1cs)[q]].insert((static_cast<long>((*i1cl)[q]) << 20) + (*i1cc)[q]);
        }
        for (size_t j = 0; j < sets.size(); ++j)
        {
          i1sets[sets[j]] = static_cast<int>(j);
        }
      }
      std::vector<char> promoted(i1prop->size(), 0);
      {
        std::vector<std::set<long>> sets(i2eta->size());
        for (size_t q = 0; q < i2cs->size(); ++q)
        {
          sets[(*i2cs)[q]].insert((static_cast<long>((*i2cl)[q]) << 20) + (*i2cc)[q]);
        }
        for (const auto &st : sets)
        {
          auto it = i1sets.find(st);
          hFrom->Fill(it != i1sets.end() ? 0.5 : 1.5, cent, w);
          if (it != i1sets.end())
          {
            promoted[it->second] = 1;
          }
        }
      }
      for (size_t j = 0; j < i1prop->size(); ++j)
      {
        (promoted[j] ? hD1 : hD0)->Fill((*i1prop)[j], cent, w);
      }

      // ---- per-layer rho diagnostics
      float seedET[3][2] = {{-1, -1}, {-1, -1}, {-1, -1}};  // hardest, 2nd hardest per layer
      for (size_t j = 0; j < reta->size(); ++j)
      {
        const int l = (*rsrc)[j];
        if (l < 0 || l >= 3)
        {
          continue;
        }
        const float e = (*rprop)[j];
        if (e > seedET[l][0])
        {
          seedET[l][1] = seedET[l][0];
          seedET[l][0] = e;
        }
        else if (e > seedET[l][1])
        {
          seedET[l][1] = e;
        }
      }
      for (int l = 0; l < 3; ++l)
      {
        if (seedET[l][0] > -1)
        {
          hSeed1[l]->Fill(seedET[l][0], cent, w);
        }
        if (seedET[l][1] > -1)
        {
          hSeed2[l]->Fill(seedET[l][1], cent, w);
        }
      }
      if (k && k->GetEntry(i) > 0 && k_evt == evt)
      {
        for (int l = 0; l < 3; ++l)
        {
          double d = 0;
          for (int ie = 0; ie < 24; ++ie)
          {
            const int x = (l * 24) + ie;
            if (k_ring_ngood[x] > 0)
            {
              d += k_rc_sumET[(2 * 72) + x] - (k_ring_sumE[x] / k_ring_ngood[x] * k_rc_invcosh[(2 * 72) + x]);
            }
          }
          hRcSig[l]->Fill(d, cent, w);
        }
      }
      float etac[72];
      std::fill(std::begin(etac), std::end(etac), NAN);
      for (size_t r = 0; r < ringl->size(); ++r)
      {
        if ((*ringl)[r] >= 0 && (*ringl)[r] < 3 && (*ringi)[r] >= 0 && (*ringi)[r] < 24)
        {
          etac[((*ringl)[r] * 24) + (*ringi)[r]] = (*ringeta)[r];
        }
      }

      // efficiency for R = 0.4 truth jets
      if (!is_mb)
      {
        // the two leading truth jets inside the calorimeter (|eta| < 0.7)
        int lj[2] = {-1, -1};
        for (size_t j = 0; j < tpt->size(); ++j)
        {
          if (std::abs((*teta)[j]) >= 0.7)
          {
            continue;
          }
          if (lj[0] < 0 || (*tpt)[j] > (*tpt)[lj[0]])
          {
            lj[1] = lj[0];
            lj[0] = static_cast<int>(j);
          }
          else if (lj[1] < 0 || (*tpt)[j] > (*tpt)[lj[1]])
          {
            lj[1] = static_cast<int>(j);
          }
        }
        for (size_t j = 0; j < tpt->size(); ++j)
        {
          if ((*tpt)[j] < 10 || std::abs((*teta)[j]) >= 0.7)
          {
            continue;
          }
          const int rank = static_cast<int>(j) == lj[0] ? 0 : (static_cast<int>(j) == lj[1] ? 1 : -1);
          const float dp2 = fold2((*tphi)[j], psi_rp[1]);
          hAll->Fill((*tpt)[j], cent, dp2, w);
          // jet E_T per layer from the PYTHIA towers within 0.4 of the truth axis
          double jl[3] = {0, 0, 0};
          for (size_t q = 0; q < etemb->size(); ++q)
          {
            const int l = (*etl)[q], ie = (*eti)[q], ip = (*etp)[q];
            if (l < 0 || l >= 3 || ie < 0 || ie >= 24 || ip < 0 || ip >= 64 || !std::isfinite(etac[(l * 24) + ie]))
            {
              continue;
            }
            const float te = etac[(l * 24) + ie];
            const float de = te - (*teta)[j];
            const float dp = dphi_wrap(tphi_tab[l][ip], (*tphi)[j]);
            if ((de * de) + (dp * dp) < 0.16F && std::isfinite((*etemb)[q]))
            {
              jl[l] += (*etemb)[q] / std::cosh(te);
            }
          }
          const double jtot = jl[0] + jl[1] + jl[2];
          for (int l = 0; l < 3; ++l)
          {
            hJetET[l]->Fill(jl[l], (*tpt)[j], cent, w);
            if (jtot > 0)
            {
              pShare[l]->Fill((*tpt)[j], cent, jl[l] / jtot, w);
            }
            float drmin = 2.99;
            for (size_t q = 0; q < reta->size(); ++q)
            {
              if ((*rsrc)[q] != l)
              {
                continue;
              }
              const float de = (*reta)[q] - (*teta)[j];
              const float dp = dphi_wrap((*rphi)[q], (*tphi)[j]);
              drmin = std::min(drmin, std::sqrt((de * de) + (dp * dp)));
            }
            hDr[l]->Fill(drmin, (*tpt)[j], cent, w);
            if (seedET[l][1] > 0)
            {
              hRatio[l]->Fill(std::min(2.99, jl[l] / seedET[l][1]), cent, drmin < kMatchR ? 1.5 : 0.5, w);
            }
          }
          if (rank >= 0)
          {
            hLAll[rank]->Fill((*tpt)[j], cent, dp2, w);
          }
          for (int m = 0; m < kNM; ++m)
          {
            bool found = false;
            for (const auto &[e, p] : seeds[m])
            {
              const float de = e - (*teta)[j];
              const float dp = dphi_wrap(p, (*tphi)[j]);
              if ((de * de) + (dp * dp) < kMatchR * kMatchR)
              {
                found = true;
                break;
              }
            }
            if (found)
            {
              hFound[m]->Fill((*tpt)[j], cent, dp2, w);
              if (rank >= 0)
              {
                hLFound[rank][m]->Fill((*tpt)[j], cent, dp2, w);
              }
            }
          }
        }
      }
    }
    if (fk)
    {
      fk->Close();
      delete fk;
    }
  }
  fout.cd();
  fout.Write();
  fout.Close();
  std::cout << "seed_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << " -> " << outfile << std::endl;
}
