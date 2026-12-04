// Seed checks (README section 3) with the jstg03 rho method: seed trees of Fun4All_SeedTree_Sim.C (iterative 1st / 2nd
// iteration seeds, rho seeds per layer of the embedded and of the HIJING-only towers, truth jets, centrality, Psi_RP).
//
//   root -l -b -q 'seedcmp_fill.C+("<sample>", <first DST index>, <n DSTs>, "<out.root>", <weight>, <lead lo>, <lead hi>)'
//
// Events: the trees hold the minimum-bias events (MinBiasFilter); |z| < 60 cm. Seed sets k: it1, it2, rho (any layer),
// rhoE / rhoI / rhoO (one layer), rhohij (any layer, HIJING-only towers: the PYTHIA jet is not in them, so a match is
// a chance coincidence). Truth jets: R = 0.4, pT > 10 GeV; found if a seed of the set is within dR < 0.4.
// w_* (stitched: weight sigma_eff / N, leading truth jet pT in [lead lo, lead hi)):
//   w_eff_pt_<k>_c<cl>   efficiency vs truth pT, |eta| < 0.7, class 0-10 / 10-30 / 30-50 / 50-80 / 0-80 %
//   w_eff_cent_<k>_p<b>  efficiency vs centrality, truth pT 10-20 / 20-30 / 30-60 GeV
//   w_eff_dphi_<k>_p<b>_g<g>  vs |phi_jet - Psi_RP| folded to [0, pi/2], pT 10-20 / 20-30, 0-10 / 10-30 / 30-50 %
//   w_eff_eta_<k>        vs truth eta (|eta| < 1.1), pT 20-40 GeV, 0-80 %
// u_* (this sample, unweighted, all events):
//   u_nseed_<k>          seeds per event vs centrality
//   u_fake_<k>           fraction of seeds farther than 0.4 from every truth jet with pT > 5 GeV, vs centrality
//   u_map_<k>            seed eta-phi map; u_seedpt_<k>_c0 seed pT at 0-10 %; u_seedeta_<k> seed eta
//   u_eff_pt_<k>_c<cl>   efficiency vs truth pT of this sample (no window)
//   h_nevt, h_cent
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace seedcmp
{
  float dphi(float a, float b)
  {
    float d = a - b;
    while (d > M_PI) d -= 2 * M_PI;
    while (d <= -M_PI) d += 2 * M_PI;
    return d;
  }
}  // namespace seedcmp

void seedcmp_fill(const char *sample, const int first, const int ndst, const char *outfile, const double weight = 1, const double lead_lo = -1, const double lead_hi = 1e9)
{
  using namespace seedcmp;
  const std::string base = "/sphenix/tg/tg01/jets/tmengel/hijing_emb";
  std::vector<std::string> trees;
  {
    void *dir = gSystem->OpenDirectory((base + "/seeds/" + sample).c_str());
    const char *e;
    while ((e = gSystem->GetDirEntry(dir)))
    {
      const std::string n = e;
      if (n.rfind("TREE_SEEDS_", 0) == 0) trees.push_back(n);
    }
    gSystem->FreeDirectory(dir);
    std::sort(trees.begin(), trees.end());
  }

  TFile fout(outfile, "RECREATE");
  TH1::SetDefaultSumw2(true);  // weighted profiles: errors and effective entries from the sum of squared weights
  const int NK = 7;
  const char *kset[NK] = {"it1", "it2", "rho", "rhoE", "rhoI", "rhoO", "rhohij"};
  const double cl0[5] = {0, 10, 30, 50, 0}, cl1[5] = {10, 30, 50, 80, 80};
  const double pb0[3] = {10, 20, 30}, pb1[3] = {20, 30, 60};
  TProfile *wPt[NK][5], *wCent[NK][3], *wDphi[NK][2][3], *wEta[NK], *uPt[NK][5], *uN[NK], *uFake[NK];
  TH2D *uMap[NK];
  TH1D *uSeedPt[NK], *uSeedEta[NK];
  for (int k = 0; k < NK; ++k)
  {
    for (int c = 0; c < 5; ++c)
    {
      wPt[k][c] = new TProfile(Form("w_eff_pt_%s_c%d", kset[k], c), ";truth p_{T} (GeV);efficiency", 30, 10, 70);
      uPt[k][c] = new TProfile(Form("u_eff_pt_%s_c%d", kset[k], c), ";truth p_{T} (GeV);efficiency", 30, 10, 70);
    }
    for (int b = 0; b < 3; ++b)
    {
      wCent[k][b] = new TProfile(Form("w_eff_cent_%s_p%d", kset[k], b), ";centrality (%);efficiency", 20, 0, 100);
    }
    for (int b = 0; b < 2; ++b)
    {
      for (int g = 0; g < 3; ++g)
      {
        wDphi[k][b][g] = new TProfile(Form("w_eff_dphi_%s_p%d_g%d", kset[k], b, g), ";|#phi_{jet} - #Psi_{RP}|;efficiency", 6, 0, M_PI / 2);
      }
    }
    wEta[k] = new TProfile(Form("w_eff_eta_%s", kset[k]), ";truth #eta;efficiency", 22, -1.1, 1.1);
    uN[k] = new TProfile(Form("u_nseed_%s", kset[k]), ";centrality (%);seeds per event", 20, 0, 100);
    uFake[k] = new TProfile(Form("u_fake_%s", kset[k]), ";centrality (%);fraction of seeds not on a truth jet", 20, 0, 100);
    uMap[k] = new TH2D(Form("u_map_%s", kset[k]), ";#eta;#phi", 44, -1.1, 1.1, 64, -M_PI, M_PI);
    uSeedPt[k] = new TH1D(Form("u_seedpt_%s_c0", kset[k]), ";seed p_{T} (GeV);seeds", 120, -10, 50);
    uSeedEta[k] = new TH1D(Form("u_seedeta_%s", kset[k]), ";seed #eta;seeds", 44, -1.1, 1.1);
  }
  auto *hNevt = new TH1D("h_nevt", ";;events", 2, 0.5, 2.5);  // 1 read, 2 selected
  auto *hCent = new TH1D("h_cent", ";centrality (%);events", 20, 0, 100);

  long nfiles = 0;
  for (int i = first; i < std::min<int>(first + ndst, trees.size()); ++i)
  {
    TFile f((base + "/seeds/" + sample + "/" + trees[i]).c_str());
    auto *t = dynamic_cast<TTree *>(f.Get("T"));
    if (!t) continue;
    ++nfiles;
    float cent, zvtx, psi;
    std::vector<float> *tp = nullptr, *te = nullptr, *tf = nullptr;
    std::vector<float> *sp[4] = {nullptr, nullptr, nullptr, nullptr}, *se[4] = {nullptr, nullptr, nullptr, nullptr}, *sf[4] = {nullptr, nullptr, nullptr, nullptr};
    std::vector<int> *sl[4] = {nullptr, nullptr, nullptr, nullptr};
    t->SetBranchAddress("cent", &cent);
    t->SetBranchAddress("zvtx", &zvtx);
    t->SetBranchAddress("psi_rp", &psi);
    t->SetBranchAddress("truth_pt", &tp);
    t->SetBranchAddress("truth_eta", &te);
    t->SetBranchAddress("truth_phi", &tf);
    const char *src[4] = {"it1", "it2", "rho", "rhohij"};
    for (int s = 0; s < 4; ++s)
    {
      t->SetBranchAddress(Form("%s_pt", src[s]), &sp[s]);
      t->SetBranchAddress(Form("%s_eta", src[s]), &se[s]);
      t->SetBranchAddress(Form("%s_phi", src[s]), &sf[s]);
      if (s >= 2) t->SetBranchAddress(Form("%s_layer", src[s]), &sl[s]);
    }
    for (Long64_t j = 0; j < t->GetEntries(); ++j)
    {
      t->GetEntry(j);
      hNevt->Fill(1);
      if (!(std::abs(zvtx) < 60) || !(cent >= 0)) continue;
      hNevt->Fill(2);
      const double c = 100 * cent;
      hCent->Fill(c);
      float lead = 0;
      for (size_t m = 0; m < tp->size(); ++m)
      {
        if (std::abs(te->at(m)) < 1.1 && tp->at(m) > 10) lead = std::max(lead, tp->at(m));
      }
      const bool inwin = lead >= lead_lo && lead < lead_hi;
      // seeds of set k: source and layer selection
      auto seeds = [&](int k, std::vector<std::array<float, 3>> &out)
      {
        out.clear();
        const int s = k <= 1 ? k : (k == 6 ? 3 : 2);
        const int lay = (k >= 3 && k <= 5) ? k - 3 : -1;
        for (size_t m = 0; m < sp[s]->size(); ++m)
        {
          if (lay >= 0 && sl[s]->at(m) != lay) continue;
          out.push_back({sp[s]->at(m), se[s]->at(m), sf[s]->at(m)});
        }
      };
      std::vector<std::array<float, 3>> sd;
      for (int k = 0; k < NK; ++k)
      {
        seeds(k, sd);
        uN[k]->Fill(c, sd.size());
        for (const auto &s : sd)
        {
          bool onjet = false;
          for (size_t m = 0; m < tp->size(); ++m)
          {
            if (tp->at(m) > 5 && std::hypot(te->at(m) - s[1], dphi(tf->at(m), s[2])) < 0.4) onjet = true;
          }
          uFake[k]->Fill(c, onjet ? 0. : 1.);
          uMap[k]->Fill(s[1], s[2]);
          uSeedEta[k]->Fill(s[1]);
          if (c < 10) uSeedPt[k]->Fill(s[0]);
        }
        for (size_t m = 0; m < tp->size(); ++m)
        {
          const float pt = tp->at(m), eta = te->at(m), phi = tf->at(m);
          if (!(pt > 10) || !(std::abs(eta) < 1.1)) continue;
          bool found = false;
          for (const auto &s : sd)
          {
            if (std::hypot(eta - s[1], dphi(phi, s[2])) < 0.4) found = true;
          }
          const double v = found ? 1 : 0;
          if (inwin && pt > 20 && pt < 40) wEta[k]->Fill(eta, v, weight);
          if (!(std::abs(eta) < 0.7)) continue;
          for (int cc = 0; cc < 5; ++cc)
          {
            if (c >= cl0[cc] && c < cl1[cc])
            {
              uPt[k][cc]->Fill(pt, v);
              if (inwin) wPt[k][cc]->Fill(pt, v, weight);
            }
          }
          if (!inwin) continue;
          for (int b = 0; b < 3; ++b)
          {
            if (pt >= pb0[b] && pt < pb1[b]) wCent[k][b]->Fill(c, v, weight);
          }
          if (std::isfinite(psi))
          {
            double d = std::abs(dphi(phi, psi));
            if (d > M_PI / 2) d = M_PI - d;
            for (int b = 0; b < 2; ++b)
            {
              if (!(pt >= pb0[b] && pt < pb1[b])) continue;
              for (int g = 0; g < 3; ++g)
              {
                if (c >= cl0[g] && c < cl1[g]) wDphi[k][b][g]->Fill(d, v, weight);
              }
            }
          }
        }
      }
    }
  }
  fout.Write();
  std::printf("seedcmp_fill %s: trees %d-%d, %ld files, events read / selected %.0f / %.0f\n", sample, first, first + ndst - 1, nfiles, hNevt->GetBinContent(1), hNevt->GetBinContent(2));
}
