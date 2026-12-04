// Flow estimation of the background methods vs the truth v2 at the calorimeter faces, per sample and block of segments.
//
//   root -l -b -q 'flow_ana.C+("<UECompTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// Selection, stitching windows and weights as ue_ana.C. Truth: HIJING particles (hij_surf_*, the UE flow), E_T- and
// count-weighted v2 wrt Psi2^RP at the inner face of each calorimeter (surface 1 EMCal, 2 IHCal, 3 OHCal). For the
// all-layer estimators the face values are combined with the reconstructed E_T of each layer (calo_sumET) as weights.
//
// Part 1, v2 wrt the truth plane Psi2^RP (m):
//   0 iter      iter_v2_rp: |q2| cos 2(Psi_RP - Psi_c) of the iterative strips (2nd iteration)       truth: all layers
//   1 cf        cf_v2_rp[3] (CaloFlow ALL)                                                            truth: all layers
//   2-4 cfL<l>  cf_v2_rp[l], l = 0 EMCal, 1 IHCal, 2 OHCal                                            truth: face l + 1
//   5 cfnorej   cfnorej_v2_rp[3] (CaloFlow, no jet rejection)                                         truth: all layers
//   6 iternom   iter2_bkg_v2: the v2 the nominal iterative subtraction applies (wrt Psi2 of the sEPD)  truth: all layers
//   p1_reco_<m>, p1_tET_<m>, p1_tN_<m>   TProfile (centrality): mean reco v2, truth E_T- and count-weighted
//   h2_res_<m>        TH2D (v2_reco - v2_truth^ET, centrality); flow failures (method flag) left out
//   p2_resp_<m>       TProfile2D (v2_truth^ET, centrality): mean v2_reco -> response
//   p2_reslead_<m>    TProfile2D (leading truth-jet pT, centrality): mean v2_reco - v2_truth^ET [jets]
// Part 2, failures and impossible values:
//   p1_fail_<f>       TProfile (centrality) of the failure flag, f = iter (calo-plane twin), iter2 (nominal),
//                     iter1 (1st iteration), cf, cfnorej
//   h2_v2_<q>         TH2D (v2, centrality), wide range, q = iter1, iter2, iter2c, iterrp, cf, cfL0-2, cfnorej, truthEMC
//   p1_big_<q>        TProfile (centrality): |v2| > 0.5 (1 + 2 v2 cos < 0 somewhere), failures excluded
//   p1_nan_<q>        TProfile (centrality): non-finite v2 without the failure flag
//   h2_v2_truthET, h2_v2_truthN   TH2D (all-layer truth v2 wrt Psi2^RP, E_T- / count-weighted, centrality)
//   h3_corr_<m>       TH3D (v2_reco, v2_truth^ET all layers, centrality), m = iter, cf, iternom: event-by-event correlation
//   h2_nstrips_<i>    TH2D (strips used for flow, centrality), i = iter1, iter2
//   p2_failseed       TProfile2D (2nd-iteration seeds, centrality): nominal failure flag
// Part 3, event planes vs Psi2^RP (p):
//   p = iter (iter_psi2_calo), cf (cf_psi2_calo), cfnorej, sepd (sepd_psi2[2], N+S), part (HIJING particle plane,
//   E_T-weighted, EMCal face: the finite-multiplicity limit)
//   h2_dpsi_<p>       TH2D (Psi - Psi2^RP folded to [-pi/2, pi/2], centrality)
//   p1_cos_<p>        TProfile (centrality): cos 2(Psi - Psi2^RP), the resolution wrt the reaction plane
//   p2_coslead_<p>    TProfile2D (leading truth pT, centrality) [jets]
//   p1_v2calo_<c>, p1_v2sepd_<c>   TProfile (centrality): v2 wrt the calo plane (|q2|) and wrt the sEPD plane,
//                     c = iter, cf
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile.h>
#include <TProfile2D.h>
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

namespace flowana
{
  float fold(float d)  // to [-pi/2, pi/2)
  {
    d = std::fmod(d + static_cast<float>(M_PI / 2), static_cast<float>(M_PI));
    if (d < 0)
    {
      d += M_PI;
    }
    return d - static_cast<float>(M_PI / 2);
  }
}  // namespace flowana

void flow_ana(const char *compdir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using namespace flowana;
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
      std::cout << "flow_ana: no cross section for " << smp << " in " << xsecfile << std::endl;
      return;
    }
  }

  TFile fout(outfile, "RECREATE");
  const int nc = 20;
  const int kM = 7;
  const char *kMN[kM] = {"iter", "cf", "cfL0", "cfL1", "cfL2", "cfnorej", "iternom"};
  TProfile *pReco[kM], *pTET[kM], *pTN[kM];
  TH2D *hRes[kM];
  TProfile2D *pResp[kM], *pResLead[kM];
  for (int m = 0; m < kM; ++m)
  {
    pReco[m] = new TProfile(Form("p1_reco_%s", kMN[m]), Form("%s;centrality (%%);#LTv_{2}^{reco}#GT", kMN[m]), nc, 0, 100);
    pTET[m] = new TProfile(Form("p1_tET_%s", kMN[m]), Form("%s truth E_{T};centrality (%%);#LTv_{2}^{truth}#GT", kMN[m]), nc, 0, 100);
    pTN[m] = new TProfile(Form("p1_tN_%s", kMN[m]), Form("%s truth N;centrality (%%);#LTv_{2}^{truth}#GT", kMN[m]), nc, 0, 100);
    hRes[m] = new TH2D(Form("h2_res_%s", kMN[m]), Form("%s;v_{2}^{reco} - v_{2}^{truth};centrality (%%)", kMN[m]), 800, -1, 1, nc, 0, 100);
    pResp[m] = new TProfile2D(Form("p2_resp_%s", kMN[m]), Form("%s;v_{2}^{truth};centrality (%%)", kMN[m]), 30, -0.05, 0.25, nc, 0, 100);
    pResLead[m] = new TProfile2D(Form("p2_reslead_%s", kMN[m]), Form("%s;leading truth p_{T} (GeV);centrality (%%)", kMN[m]), 12, 0, 60, nc, 0, 100);
  }
  const int kF = 5;
  const char *kFN[kF] = {"iter", "iter2", "iter1", "cf", "cfnorej"};
  TProfile *pFail[kF];
  for (int f = 0; f < kF; ++f)
  {
    pFail[f] = new TProfile(Form("p1_fail_%s", kFN[f]), Form("%s failure;centrality (%%);fraction", kFN[f]), nc, 0, 100);
  }
  const int kQ = 10;
  const char *kQN[kQ] = {"iter1", "iter2", "iter2c", "iterrp", "cf", "cfL0", "cfL1", "cfL2", "cfnorej", "truthEMC"};
  TH2D *hV2[kQ];
  TProfile *pBig[kQ], *pNan[kQ];
  for (int q = 0; q < kQ; ++q)
  {
    hV2[q] = new TH2D(Form("h2_v2_%s", kQN[q]), Form("%s;v_{2};centrality (%%)", kQN[q]), 600, -1.5, 1.5, nc, 0, 100);
    pBig[q] = new TProfile(Form("p1_big_%s", kQN[q]), Form("%s: |v_{2}| > 0.5;centrality (%%);fraction", kQN[q]), nc, 0, 100);
    pNan[q] = new TProfile(Form("p1_nan_%s", kQN[q]), Form("%s: non-finite v_{2};centrality (%%);fraction", kQN[q]), nc, 0, 100);
  }
  auto *hTruthET = new TH2D("h2_v2_truthET", "truth E_{T}, all layers;v_{2};centrality (%)", 600, -1.5, 1.5, nc, 0, 100);
  auto *hTruthN = new TH2D("h2_v2_truthN", "truth N, all layers;v_{2};centrality (%)", 600, -1.5, 1.5, nc, 0, 100);
  const char *kCN[3] = {"iter", "cf", "iternom"};
  TH3D *hCorr[3];
  for (int k = 0; k < 3; ++k)
  {
    hCorr[k] = new TH3D(Form("h3_corr_%s", kCN[k]), Form("%s;v_{2}^{reco};v_{2}^{truth, E_{T}};centrality (%%)", kCN[k]), 160, -0.3, 0.5, 160, -0.3, 0.5, nc, 0, 100);
  }
  TH2D *hStrips[2] = {new TH2D("h2_nstrips_iter1", "iteration 1;strips used for flow;centrality (%)", 25, -0.5, 24.5, nc, 0, 100),
                      new TH2D("h2_nstrips_iter2", "iteration 2;strips used for flow;centrality (%)", 25, -0.5, 24.5, nc, 0, 100)};
  auto *pFailSeed = new TProfile2D("p2_failseed", "nominal flow failure;2nd-iteration seeds;centrality (%)", 11, -0.5, 10.5, nc, 0, 100);
  const int kP = 5;
  const char *kPN[kP] = {"iter", "cf", "cfnorej", "sepd", "part"};
  TH2D *hDpsi[kP];
  TProfile *pCos[kP];
  TProfile2D *pCosLead[kP];
  for (int p = 0; p < kP; ++p)
  {
    hDpsi[p] = new TH2D(Form("h2_dpsi_%s", kPN[p]), Form("%s;#Psi_{2} - #Psi_{2}^{RP};centrality (%%)", kPN[p]), 90, -M_PI / 2, M_PI / 2, nc, 0, 100);
    pCos[p] = new TProfile(Form("p1_cos_%s", kPN[p]), Form("%s;centrality (%%);#LTcos 2(#Psi_{2} - #Psi_{2}^{RP})#GT", kPN[p]), nc, 0, 100);
    pCosLead[p] = new TProfile2D(Form("p2_coslead_%s", kPN[p]), Form("%s;leading truth p_{T} (GeV);centrality (%%)", kPN[p]), 12, 0, 60, nc, 0, 100);
  }
  TProfile *pV2Calo[2], *pV2Sepd[2];
  for (int c = 0; c < 2; ++c)
  {
    pV2Calo[c] = new TProfile(Form("p1_v2calo_%s", c ? "cf" : "iter"), ";centrality (%);#LTv_{2}(#Psi_{calo})#GT", nc, 0, 100);
    pV2Sepd[c] = new TProfile(Form("p1_v2sepd_%s", c ? "cf" : "iter"), ";centrality (%);#LTv_{2}(#Psi_{sEPD})#GT", nc, 0, 100);
  }
  auto *h_events = new TH1D("h_events", "events;;", 4, 0, 4);

  int evt = 0, is_minbias = 0;
  float zvtx = 0, centile = 0, psi_rp[6]{}, sepd_psi2[3]{}, calo_sumET[3]{};
  float tv2ET[4]{}, tv2N[4]{}, tpsiET[4]{};
  float iter_v2_rp = 0, iter_v2_calo = 0, iter_v2_sepd = 0, iter_psi2_calo = 0;
  int iter_failure = 0;
  float b1v2 = 0, b2v2 = 0, b2cv2 = 0;
  int b1fail = 0, b2fail = 0, b1ns = 0, b2ns = 0;
  float cfv2rp[4]{}, cfv2calo[4]{}, cfv2sepd[4]{}, cfpsi = 0, nrv2rp[4]{}, nrpsi = 0;
  int cffail = 0, nrfail = 0;
  std::vector<float> *tpt = nullptr, *teta = nullptr, *i2pt = nullptr;

  for (int s = first; s < first + nseg; ++s)
  {
    TFile fc(Form("%s/%s/TREE_UECOMP_%s-%05d.root", compdir, sample, sample, s));
    auto *t = dynamic_cast<TTree *>(fc.Get("T"));
    if (!t)
    {
      continue;
    }
    h_events->Fill(3);
    t->SetBranchStatus("*", false);
    auto conn = [&](const char *b, void *a)
    {
      t->SetBranchStatus(b, true);
      t->SetBranchAddress(b, a);
    };
    conn("evt", &evt);
    conn("is_minbias", &is_minbias);
    conn("zvtx", &zvtx);
    conn("centile", &centile);
    conn("psi_rp", psi_rp);
    conn("sepd_psi2", sepd_psi2);
    conn("calo_sumET", calo_sumET);
    conn("hij_surf_v2_ET", tv2ET);
    conn("hij_surf_v2_N", tv2N);
    conn("hij_surf_psi2_ET", tpsiET);
    conn("iter_v2_rp", &iter_v2_rp);
    conn("iter_v2_calo", &iter_v2_calo);
    conn("iter_v2_sepd", &iter_v2_sepd);
    conn("iter_psi2_calo", &iter_psi2_calo);
    conn("iter_failure", &iter_failure);
    conn("iter1_bkg_v2", &b1v2);
    conn("iter1_bkg_failure", &b1fail);
    conn("iter1_bkg_nstrips", &b1ns);
    conn("iter2_bkg_v2", &b2v2);
    conn("iter2_bkg_failure", &b2fail);
    conn("iter2_bkg_nstrips", &b2ns);
    conn("iter2c_bkg_v2", &b2cv2);
    conn("cf_v2_rp", cfv2rp);
    conn("cf_v2_calo", cfv2calo);
    conn("cf_v2_sepd", cfv2sepd);
    conn("cf_psi2_calo", &cfpsi);
    conn("cf_failure", &cffail);
    conn("cfnorej_v2_rp", nrv2rp);
    conn("cfnorej_psi2_calo", &nrpsi);
    conn("cfnorej_failure", &nrfail);
    conn("iter2_pt", &i2pt);
    if (!is_mb)
    {
      conn("tjet04_pt", &tpt);
      conn("tjet04_eta", &teta);
    }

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
      if (!is_mb)
      {
        for (size_t j = 0; j < tpt->size(); ++j)
        {
          if (std::abs((*teta)[j]) < 1.1)
          {
            lead = std::max(lead, (*tpt)[j]);
          }
        }
        const auto [lo, hi] = window.at(jet);
        if (lead < lo || lead >= hi)
        {
          continue;
        }
      }
      const double w = weight;
      h_events->Fill(2, w);
      const float cent = 100 * centile;
      const float psi = psi_rp[1];

      // truth: per face and all-layer combination (reco layer E_T as weights)
      double sw = 0, sET = 0, sN = 0;
      for (int l = 0; l < 3; ++l)
      {
        if (std::isfinite(tv2ET[l + 1]) && std::isfinite(tv2N[l + 1]) && calo_sumET[l] > 0)
        {
          sw += calo_sumET[l];
          sET += calo_sumET[l] * tv2ET[l + 1];
          sN += calo_sumET[l] * tv2N[l + 1];
        }
      }
      const float tAllET = sw > 0 ? static_cast<float>(sET / sw) : NAN;
      const float tAllN = sw > 0 ? static_cast<float>(sN / sw) : NAN;

      // ---- part 1
      const float reco[kM] = {iter_failure ? NAN : iter_v2_rp, cffail ? NAN : cfv2rp[3], cffail ? NAN : cfv2rp[0], cffail ? NAN : cfv2rp[1], cffail ? NAN : cfv2rp[2],
                              nrfail ? NAN : nrv2rp[3], b2fail ? NAN : b2v2};
      const float truET[kM] = {tAllET, tAllET, tv2ET[1], tv2ET[2], tv2ET[3], tAllET, tAllET};
      const float truN[kM] = {tAllN, tAllN, tv2N[1], tv2N[2], tv2N[3], tAllN, tAllN};
      for (int m = 0; m < kM; ++m)
      {
        if (!std::isfinite(reco[m]) || !std::isfinite(truET[m]))
        {
          continue;
        }
        pReco[m]->Fill(cent, reco[m], w);
        pTET[m]->Fill(cent, truET[m], w);
        pTN[m]->Fill(cent, truN[m], w);
        hRes[m]->Fill(reco[m] - truET[m], cent, w);
        pResp[m]->Fill(truET[m], cent, reco[m], w);
        if (!is_mb)
        {
          pResLead[m]->Fill(lead, cent, reco[m] - truET[m], w);
        }
      }

      if (std::isfinite(tAllET))
      {
        hTruthET->Fill(tAllET, cent, w);
        hTruthN->Fill(tAllN, cent, w);
        const int ci[3] = {0, 1, 6};
        for (int k = 0; k < 3; ++k)
        {
          if (std::isfinite(reco[ci[k]]))
          {
            hCorr[k]->Fill(reco[ci[k]], tAllET, cent, w);
          }
        }
      }

      // ---- part 2
      const int fl[kF] = {iter_failure, b2fail, b1fail, cffail, nrfail};
      for (int f = 0; f < kF; ++f)
      {
        pFail[f]->Fill(cent, fl[f] ? 1 : 0, w);
      }
      const float qv[kQ] = {b1v2, b2v2, b2cv2, iter_v2_rp, cfv2rp[3], cfv2rp[0], cfv2rp[1], cfv2rp[2], nrv2rp[3], tv2ET[1]};
      const int qf[kQ] = {b1fail, b2fail, iter_failure, iter_failure, cffail, cffail, cffail, cffail, nrfail, 0};
      for (int q = 0; q < kQ; ++q)
      {
        if (qf[q])
        {
          continue;
        }
        const bool fin = std::isfinite(qv[q]);
        pNan[q]->Fill(cent, fin ? 0 : 1, w);
        if (fin)
        {
          hV2[q]->Fill(qv[q], cent, w);
          pBig[q]->Fill(cent, std::abs(qv[q]) > 0.5 ? 1 : 0, w);
        }
      }
      hStrips[0]->Fill(b1ns, cent, w);
      hStrips[1]->Fill(b2ns, cent, w);
      pFailSeed->Fill(std::min<int>(i2pt->size(), 10), cent, b2fail ? 1 : 0, w);

      // ---- part 3
      const float ps[kP] = {iter_failure ? NAN : iter_psi2_calo, cffail ? NAN : cfpsi, nrfail ? NAN : nrpsi, sepd_psi2[2], tpsiET[1]};
      for (int p = 0; p < kP; ++p)
      {
        if (!std::isfinite(ps[p]))
        {
          continue;
        }
        const float d = fold(ps[p] - psi);
        hDpsi[p]->Fill(d, cent, w);
        pCos[p]->Fill(cent, std::cos(2 * d), w);
        if (!is_mb)
        {
          pCosLead[p]->Fill(lead, cent, std::cos(2 * d), w);
        }
      }
      if (!iter_failure && std::isfinite(iter_v2_calo))
      {
        pV2Calo[0]->Fill(cent, iter_v2_calo, w);
        pV2Sepd[0]->Fill(cent, iter_v2_sepd, w);
      }
      if (!cffail && std::isfinite(cfv2calo[3]))
      {
        pV2Calo[1]->Fill(cent, cfv2calo[3], w);
        pV2Sepd[1]->Fill(cent, cfv2sepd[3], w);
      }
    }
  }
  fout.Write();
  std::cout << "flow_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ", " << h_events->GetBinContent(3) << " (weighted) events" << std::endl;
}
