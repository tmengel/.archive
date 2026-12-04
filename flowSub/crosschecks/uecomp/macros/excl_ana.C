// Seed-exclusion areas of the background methods: how much of each layer they exclude from the UE and the flow
// fits, how much of the truth jets they cover, how much of it is wasted, and how pure (PYTHIA) the excluded E_T is.
//
//   root -l -b -q 'excl_ana.C+("<UECompTree dir>", "<TowerDumpTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// Selection, stitching windows and weights as ue_ana.C. Tower energies from the TowerDumpTree friend, PYTHIA share per
// tower from UECompTree emb_tower_e_emb (towers with >= 1 % share), E_T with the vertex-corrected eta of each layer.
//
// Masks (as the methods apply them):
//   0 iterUE   towers within dR < 0.4 of a 2nd-iteration seed (uncorrected IHCal-grid eta / phi of the tower vs the
//              seed axis, all three layers; DetermineTowerBackground::process_event)
//   1 iterFlow every tower of the eta strips within +-4 strips of a seed's strip (all phi, all layers): the strips
//              DetermineTowerBackground leaves out of the v2 fit
//   2 rhoUE    the constituent towers of the 2 omitted (hardest) kT jets of each layer, in that layer only
//              (DetermineTowerRhoJstg; rho has no flow fit)
//   3 cf       towers within dR < 0.4 of a CaloFlow internal region (vertex-corrected eta), all layers; the same mask
//              is used for the ring constants (UE) and the flow fit
// Layer index l = 0 EMCal (retowered), 1 IHCal, 2 OHCal, 3 = all.
//
// Truth jets: R = 0.4, pT > 10 GeV. Footprint of a jet = towers within dR < 0.4 of its axis (corrected eta).
//   containment = PYTHIA E_T of the footprint inside the mask / PYTHIA E_T of the footprint (all layers)
//   excluded    = containment >= 0.5
// Output (weights applied; centrality 20 bins; dphi = |phi - Psi2^RP| folded to [0, pi/2], 8 bins):
//   h2_area_<m>_L<l>        TH2D (excluded fraction of the layer's good towers, centrality)
//   p2_areaphi_<m>_L<l>     TProfile2D (centrality, |phi_tower - Psi2|): excluded fraction of the good towers
//   h3_jall                 TH3D (pT, centrality, dphi) truth jets |eta| < 0.7
//   h3_jexcl_<m>            same, excluded by mask m
//   p3_cont_<m>             TProfile3D (pT, centrality, dphi): mean containment
//   h3_lall_<j>, h3_lexcl_<m>_<j>   leading (j = 0) / subleading (1) truth jet among |eta| < 0.7
//   h2_wasted_<m>_L<l>      TH2D (wasted fraction of the excluded area: towers outside every truth-jet footprint, centrality)
//   p2_wasted_<m>           TProfile2D (leading truth pT, centrality): wasted fraction, all layers
//   s2_<q>_<m>_L<l>         TH2D sums (centrality, dphi of the tower) of q = pyth (PYTHIA E_T excluded), tot (total E_T
//                           excluded), hij (HIJING E_T excluded), hexp (ring-mean HIJING E_T of the excluded towers),
//                           pall (all PYTHIA E_T in the layer, the denominator of the PYTHIA capture)
//   s3_<q>_<m>              TH3D sums (leading truth pT, centrality, 1) of the same, all layers
//   purity = pyth / tot;  PYTHIA capture = pyth / pall;  HIJING selection bias = hij / hexp
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile2D.h>
#include <TProfile3D.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace exclana
{
  constexpr int kL = 3;
  constexpr int kE = 24;
  constexpr int kP = 64;
  constexpr int kNT = kL * kE * kP;
  constexpr int kM = 4;
  const char *kMN[kM] = {"iterUE", "iterFlow", "rhoUE", "cf"};
  constexpr float kR = 0.4;
  float dphi(float a, float b)
  {
    float d = a - b;
    while (d > M_PI)
    {
      d -= 2 * M_PI;
    }
    while (d <= -M_PI)
    {
      d += 2 * M_PI;
    }
    return d;
  }
  float fold2(float phi, float psi)
  {
    float d = std::fmod(phi - psi, static_cast<float>(M_PI));
    if (d < 0)
    {
      d += M_PI;
    }
    return d > M_PI / 2 ? static_cast<float>(M_PI) - d : d;
  }
}  // namespace exclana

void excl_ana(const char *compdir, const char *dumpdir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using namespace exclana;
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
      std::cout << "excl_ana: no cross section for " << smp << " in " << xsecfile << std::endl;
      return;
    }
  }

  TFile fout(outfile, "RECREATE");
  const int nc = 20, npt = 10, nd = 8;
  const double ptmax = 60;
  TH2D *hArea[kM][kL + 1], *hWasted[kM][kL + 1];
  TProfile2D *pAreaPhi[kM][kL + 1], *pWasted[kM];
  TH3D *hJExcl[kM], *hLExcl[kM][2];
  TProfile3D *pCont[kM];
  const char *kQ[5] = {"pyth", "tot", "hij", "hexp", "pall"};
  TH2D *s2[5][kM][kL + 1];
  TH3D *s3[5][kM];
  for (int m = 0; m < kM; ++m)
  {
    for (int l = 0; l <= kL; ++l)
    {
      hArea[m][l] = new TH2D(Form("h2_area_%s_L%d", kMN[m], l), Form("%s, layer %d;excluded fraction of the layer;centrality (%%)", kMN[m], l), 400, 0, 1, nc, 0, 100);
      hWasted[m][l] = new TH2D(Form("h2_wasted_%s_L%d", kMN[m], l), Form("%s, layer %d;wasted fraction of the excluded area;centrality (%%)", kMN[m], l), 101, 0, 1.01, nc, 0, 100);
      pAreaPhi[m][l] = new TProfile2D(Form("p2_areaphi_%s_L%d", kMN[m], l), Form("%s, layer %d: excluded fraction;centrality (%%);|#phi - #Psi_{2}|", kMN[m], l), nc, 0, 100, nd, 0, M_PI / 2);
      for (int q = 0; q < 5; ++q)
      {
        s2[q][m][l] = new TH2D(Form("s2_%s_%s_L%d", kQ[q], kMN[m], l), Form("%s %s, layer %d;centrality (%%);|#phi - #Psi_{2}|", kQ[q], kMN[m], l), nc, 0, 100, nd, 0, M_PI / 2);
      }
    }
    pWasted[m] = new TProfile2D(Form("p2_wasted_%s", kMN[m]), Form("%s: wasted fraction;leading truth p_{T} (GeV);centrality (%%)", kMN[m]), npt, 0, ptmax, nc, 0, 100);
    hJExcl[m] = new TH3D(Form("h3_jexcl_%s", kMN[m]), Form("truth jets excluded by %s;p_{T} (GeV);centrality (%%);|#phi - #Psi_{2}|", kMN[m]), npt, 10, ptmax, nc, 0, 100, nd, 0, M_PI / 2);
    pCont[m] = new TProfile3D(Form("p3_cont_%s", kMN[m]), Form("containment, %s;p_{T} (GeV);centrality (%%);|#phi - #Psi_{2}|", kMN[m]), npt, 10, ptmax, nc, 0, 100, nd, 0, M_PI / 2);
    for (int j = 0; j < 2; ++j)
    {
      hLExcl[m][j] = new TH3D(Form("h3_lexcl_%s_%d", kMN[m], j), Form("%s truth jet excluded by %s;p_{T} (GeV);centrality (%%);|#phi - #Psi_{2}|", j ? "subleading" : "leading", kMN[m]), npt, 10, ptmax, nc, 0, 100, nd, 0, M_PI / 2);
    }
    for (int q = 0; q < 5; ++q)
    {
      s3[q][m] = new TH3D(Form("s3_%s_%s", kQ[q], kMN[m]), Form("%s %s;leading truth p_{T} (GeV);centrality (%%);", kQ[q], kMN[m]), npt, 0, ptmax, nc, 0, 100, 1, 0, 1);
    }
  }
  auto *hJAll = new TH3D("h3_jall", "truth jets R = 0.4, |#eta| < 0.7;p_{T} (GeV);centrality (%);|#phi - #Psi_{2}|", npt, 10, ptmax, nc, 0, 100, nd, 0, M_PI / 2);
  TH3D *hLAll[2];
  for (int j = 0; j < 2; ++j)
  {
    hLAll[j] = new TH3D(Form("h3_lall_%d", j), Form("%s truth jet |#eta| < 0.7;p_{T} (GeV);centrality (%%);|#phi - #Psi_{2}|", j ? "subleading" : "leading"), npt, 10, ptmax, nc, 0, 100, nd, 0, M_PI / 2);
  }
  auto *hReg = new TH3D("h3_region", "seed regions: matched to a truth jet p_{T} > 10 within 0.4;method;centrality (%);matched", kM, -0.5, kM - 0.5, nc, 0, 100, 2, -0.5, 1.5);
  auto *h_events = new TH1D("h_events", "events;;", 5, 0, 5);
  for (int b = 1; b <= 5; ++b)
  {
    h_events->GetXaxis()->SetBinLabel(b, std::vector<const char *>{"read", "selected", "in window", "with friend", "segments"}[b - 1]);
  }

  // inputs
  int evt = 0, is_minbias = 0, devt = 0;
  float zvtx = 0, dzvtx = 0, centile = 0, psi_rp[6]{};
  float te[kNT];
  std::vector<float> *tpt = nullptr, *teta = nullptr, *tphi = nullptr;
  std::vector<float> *i2eta = nullptr, *i2phi = nullptr, *reta = nullptr, *rphi = nullptr, *ceta = nullptr, *cphi = nullptr;
  std::vector<int> *rsrc = nullptr, *csrc = nullptr, *rcl = nullptr, *rci = nullptr, *rcp = nullptr;
  std::vector<int> *et_layer = nullptr, *et_ieta = nullptr, *et_iphi = nullptr;
  std::vector<float> *et_emb = nullptr;
  float geta[kL * kE], gphi[kL * kP], grad[kL];
  bool have_geo = false;

  for (int s = first; s < first + nseg; ++s)
  {
    TFile fc(Form("%s/%s/TREE_UECOMP_%s-%05d.root", compdir, sample, sample, s));
    auto *t = dynamic_cast<TTree *>(fc.Get("T"));
    TFile *fd = t ? TFile::Open(Form("%s/%s/TREE_TOWERDUMP_%s-%05d.root", dumpdir, sample, sample, s)) : nullptr;
    TTree *d = fd && !fd->IsZombie() ? dynamic_cast<TTree *>(fd->Get("T")) : nullptr;
    if (!t || !d || d->GetEntries() != t->GetEntries())
    {
      delete fd;
      continue;
    }
    if (!have_geo)
    {
      auto *g = dynamic_cast<TTree *>(fd->Get("G"));
      g->SetBranchAddress("eta", geta);
      g->SetBranchAddress("phi", gphi);
      g->SetBranchAddress("radius", grad);
      g->GetEntry(0);
      have_geo = true;
    }
    h_events->Fill(4);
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
    conn("iter2_eta", &i2eta);
    conn("iter2_phi", &i2phi);
    conn("rho_eta", &reta);
    conn("rho_phi", &rphi);
    conn("rho_src", &rsrc);
    conn("rho_con_layer", &rcl);
    conn("rho_con_ieta", &rci);
    conn("rho_con_iphi", &rcp);
    conn("cf_reg_eta", &ceta);
    conn("cf_reg_phi", &cphi);
    conn("cf_reg_src", &csrc);
    static std::vector<float> empty_pt, empty_eta, empty_phi;  // MB: no truth-jet branches
    tpt = &empty_pt;
    teta = &empty_eta;
    tphi = &empty_phi;
    if (!is_mb)
    {
      tpt = teta = tphi = nullptr;  // ROOT allocates one vector per branch
      conn("tjet04_pt", &tpt);
      conn("tjet04_eta", &teta);
      conn("tjet04_phi", &tphi);
      conn("emb_tower_layer", &et_layer);
      conn("emb_tower_ieta", &et_ieta);
      conn("emb_tower_iphi", &et_iphi);
      conn("emb_tower_e_emb", &et_emb);
    }
    d->SetBranchAddress("evt", &devt);
    d->SetBranchAddress("zvtx", &dzvtx);
    d->SetBranchAddress("e", te);

    for (Long64_t i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      h_events->Fill(0);
      if (is_minbias != 1 || !(std::abs(zvtx) < 60))
      {
        continue;
      }
      h_events->Fill(1);
      // truth jets
      float lead = 0;
      std::vector<int> tj;  // pT > 10, |eta| < 1.1 (footprints for the wasted area and the region matching)
      for (size_t j = 0; j < tpt->size(); ++j)
      {
        if (std::abs((*teta)[j]) < 1.1)
        {
          lead = std::max(lead, (*tpt)[j]);
          if ((*tpt)[j] > 10)
          {
            tj.push_back(static_cast<int>(j));
          }
        }
      }
      if (!is_mb)
      {
        const auto [lo, hi] = window.at(jet);
        if (lead < lo || lead >= hi)
        {
          continue;
        }
      }
      const double w = weight;
      h_events->Fill(2, w);
      d->GetEntry(i);
      if (devt != evt)
      {
        continue;
      }
      h_events->Fill(3, w);
      const float cent = 100 * centile;
      const float psi2 = psi_rp[1];

      // per tower: corrected eta, E_T, PYTHIA E_T, good flag
      static float etac[kL * kE], icosh[kL * kE];
      for (int l = 0; l < kL; ++l)
      {
        for (int ie = 0; ie < kE; ++ie)
        {
          const float r = grad[l];
          etac[(l * kE) + ie] = std::asinh(((std::sinh(geta[(l * kE) + ie]) * r) - dzvtx) / r);
          icosh[(l * kE) + ie] = 1.F / std::cosh(etac[(l * kE) + ie]);
        }
      }
      static float pyth[kNT];
      std::fill(std::begin(pyth), std::end(pyth), 0.F);
      if (!is_mb)
      {
        for (size_t q = 0; q < et_emb->size(); ++q)
        {
          const int l = (*et_layer)[q], ie = (*et_ieta)[q], ip = (*et_iphi)[q];
          if (l >= 0 && l < kL && ie >= 0 && ie < kE && ip >= 0 && ip < kP && std::isfinite((*et_emb)[q]))
          {
            pyth[(l * kE * kP) + (ie * kP) + ip] = (*et_emb)[q];
          }
        }
      }
      // HIJING ring means (energy) per ring
      double ringH[kL * kE]{};
      int ringN[kL * kE]{};
      for (int x = 0; x < kNT; ++x)
      {
        if (std::isfinite(te[x]))
        {
          const int r = x / kP;
          ringH[r] += te[x] - pyth[x];
          ringN[r] += 1;
        }
      }

      // masks
      static unsigned char mask[kM][kNT];
      for (auto &mm : mask)
      {
        std::fill(std::begin(mm), std::end(mm), 0);
      }
      // iterative: UE cones (uncorrected IHCal-grid tower eta/phi, all layers) and flow strips
      for (size_t q = 0; q < i2eta->size(); ++q)
      {
        const float se = (*i2eta)[q], sp = (*i2phi)[q];
        int sbin = 0;
        float best = 1e9;
        for (int ie = 0; ie < kE; ++ie)
        {
          const float dd = std::abs(geta[kE + ie] - se);  // IHCal grid
          if (dd < best)
          {
            best = dd;
            sbin = ie;
          }
        }
        for (int ie = 0; ie < kE; ++ie)
        {
          const float de = geta[kE + ie] - se;
          const bool strip = std::abs(ie - sbin) <= 4;
          for (int ip = 0; ip < kP; ++ip)
          {
            const float dp = dphi(gphi[kP + ip], sp);
            const bool cone = (de * de) + (dp * dp) < kR * kR;
            for (int l = 0; l < kL; ++l)
            {
              const int x = (l * kE * kP) + (ie * kP) + ip;
              if (cone)
              {
                mask[0][x] = 1;
              }
              if (strip)
              {
                mask[1][x] = 1;
              }
            }
          }
        }
      }
      // rho: constituents of the omitted kT jets, per layer
      for (size_t q = 0; q < rcl->size(); ++q)
      {
        const int l = (*rcl)[q], ie = (*rci)[q], ip = (*rcp)[q];
        if (l >= 0 && l < kL && ie >= 0 && ie < kE && ip >= 0 && ip < kP)
        {
          mask[2][(l * kE * kP) + (ie * kP) + ip] = 1;
        }
      }
      // CaloFlow: cones around the internal regions, corrected eta of each layer
      for (size_t q = 0; q < ceta->size(); ++q)
      {
        if ((*csrc)[q] != 0)
        {
          continue;
        }
        for (int l = 0; l < kL; ++l)
        {
          for (int ie = 0; ie < kE; ++ie)
          {
            const float de = etac[(l * kE) + ie] - (*ceta)[q];
            if (std::abs(de) >= kR)
            {
              continue;
            }
            for (int ip = 0; ip < kP; ++ip)
            {
              const float dp = dphi(gphi[(l * kP) + ip], (*cphi)[q]);
              if ((de * de) + (dp * dp) < kR * kR)
              {
                mask[3][(l * kE * kP) + (ie * kP) + ip] = 1;
              }
            }
          }
        }
      }

      // truth-jet footprints (pT > 10, |eta| < 1.1): union, for the wasted area
      static unsigned char foot[kNT];
      std::fill(std::begin(foot), std::end(foot), 0);
      auto in_jet = [&](int l, int ie, int ip, int j)
      {
        const float de = etac[(l * kE) + ie] - (*teta)[j];
        const float dp = dphi(gphi[(l * kP) + ip], (*tphi)[j]);
        return (de * de) + (dp * dp) < kR * kR;
      };
      for (const int j : tj)
      {
        for (int l = 0; l < kL; ++l)
        {
          for (int ie = 0; ie < kE; ++ie)
          {
            if (std::abs(etac[(l * kE) + ie] - (*teta)[j]) >= kR)
            {
              continue;
            }
            for (int ip = 0; ip < kP; ++ip)
            {
              if (in_jet(l, ie, ip, j))
              {
                foot[(l * kE * kP) + (ie * kP) + ip] = 1;
              }
            }
          }
        }
      }

      // ---- per mask: area, wasted, E_T sums
      for (int m = 0; m < kM; ++m)
      {
        double ngood[kL + 1]{}, nexcl[kL + 1]{}, nwaste[kL + 1]{};
        double sp[kL + 1]{}, st[kL + 1]{}, sh[kL + 1]{}, sx[kL + 1]{}, sa[kL + 1]{};
        for (int l = 0; l < kL; ++l)
        {
          for (int ie = 0; ie < kE; ++ie)
          {
            const int r = (l * kE) + ie;
            const double hmean = ringN[r] > 0 ? ringH[r] / ringN[r] : 0;
            for (int ip = 0; ip < kP; ++ip)
            {
              const int x = (r * kP) + ip;
              if (!std::isfinite(te[x]))
              {
                continue;
              }
              const float dp2 = fold2(gphi[(l * kP) + ip], psi2);
              const bool ex = mask[m][x] != 0;
              const double ic = icosh[r];
              const double pET = pyth[x] * ic, tET = te[x] * ic, hET = (te[x] - pyth[x]) * ic, xET = hmean * ic;
              ngood[l] += 1;
              pAreaPhi[m][l]->Fill(cent, dp2, ex ? 1 : 0, w);
              pAreaPhi[m][kL]->Fill(cent, dp2, ex ? 1 : 0, w);
              s2[4][m][l]->Fill(cent, dp2, w * pET);
              s2[4][m][kL]->Fill(cent, dp2, w * pET);
              sa[l] += pET;
              if (!ex)
              {
                continue;
              }
              nexcl[l] += 1;
              nwaste[l] += foot[x] ? 0 : 1;
              const double v[4] = {pET, tET, hET, xET};
              for (int q = 0; q < 4; ++q)
              {
                s2[q][m][l]->Fill(cent, dp2, w * v[q]);
                s2[q][m][kL]->Fill(cent, dp2, w * v[q]);
              }
              sp[l] += pET;
              st[l] += tET;
              sh[l] += hET;
              sx[l] += xET;
            }
          }
          ngood[kL] += ngood[l];
          nexcl[kL] += nexcl[l];
          nwaste[kL] += nwaste[l];
          sp[kL] += sp[l];
          st[kL] += st[l];
          sh[kL] += sh[l];
          sx[kL] += sx[l];
          sa[kL] += sa[l];
        }
        for (int l = 0; l <= kL; ++l)
        {
          if (ngood[l] > 0)
          {
            hArea[m][l]->Fill(nexcl[l] / ngood[l], cent, w);
          }
          if (nexcl[l] > 0)
          {
            hWasted[m][l]->Fill(nwaste[l] / nexcl[l], cent, w);
          }
        }
        if (nexcl[kL] > 0)
        {
          pWasted[m]->Fill(lead, cent, nwaste[kL] / nexcl[kL], w);
        }
        const double v[5] = {sp[kL], st[kL], sh[kL], sx[kL], sa[kL]};
        for (int q = 0; q < 5; ++q)
        {
          s3[q][m]->Fill(lead, cent, 0.5, w * v[q]);
        }
      }

      // ---- seed regions matched to a truth jet (pT > 10) within 0.4 of the region axis
      {
        auto matched = [&](float e, float p)
        {
          for (const int j : tj)
          {
            const float de = e - (*teta)[j], dp = dphi(p, (*tphi)[j]);
            if ((de * de) + (dp * dp) < kR * kR)
            {
              return true;
            }
          }
          return false;
        };
        for (size_t q = 0; q < i2eta->size(); ++q)
        {
          const int mt = matched((*i2eta)[q], (*i2phi)[q]) ? 1 : 0;
          hReg->Fill(0., cent, mt, w);
          hReg->Fill(1., cent, mt, w);
        }
        for (size_t q = 0; q < reta->size(); ++q)
        {
          hReg->Fill(2., cent, matched((*reta)[q], (*rphi)[q]) ? 1 : 0, w);
        }
        for (size_t q = 0; q < ceta->size(); ++q)
        {
          if ((*csrc)[q] == 0)
          {
            hReg->Fill(3., cent, matched((*ceta)[q], (*cphi)[q]) ? 1 : 0, w);
          }
        }
      }

      // ---- truth jets |eta| < 0.7: containment of their PYTHIA E_T
      if (!is_mb)
      {
        std::vector<std::pair<float, int>> inacc;
        for (size_t j = 0; j < tpt->size(); ++j)
        {
          if (std::abs((*teta)[j]) < 0.7 && (*tpt)[j] > 10)
          {
            inacc.emplace_back((*tpt)[j], static_cast<int>(j));
          }
        }
        std::sort(inacc.rbegin(), inacc.rend());
        for (size_t r = 0; r < inacc.size(); ++r)
        {
          const int j = inacc[r].second;
          const float pt = std::min((*tpt)[j], static_cast<float>(ptmax - 0.01));
          const float dp2 = fold2((*tphi)[j], psi2);
          double tot = 0, in[kM]{};
          for (int l = 0; l < kL; ++l)
          {
            for (int ie = 0; ie < kE; ++ie)
            {
              if (std::abs(etac[(l * kE) + ie] - (*teta)[j]) >= kR)
              {
                continue;
              }
              for (int ip = 0; ip < kP; ++ip)
              {
                const int x = (l * kE * kP) + (ie * kP) + ip;
                if (!std::isfinite(te[x]) || pyth[x] <= 0 || !in_jet(l, ie, ip, j))
                {
                  continue;
                }
                const double e = pyth[x] * icosh[(l * kE) + ie];
                tot += e;
                for (int m = 0; m < kM; ++m)
                {
                  in[m] += mask[m][x] ? e : 0;
                }
              }
            }
          }
          if (tot <= 0)
          {
            continue;
          }
          hJAll->Fill(pt, cent, dp2, w);
          if (r < 2)
          {
            hLAll[r]->Fill(pt, cent, dp2, w);
          }
          for (int m = 0; m < kM; ++m)
          {
            const double c = in[m] / tot;
            pCont[m]->Fill(pt, cent, dp2, c, w);
            if (c >= 0.5)
            {
              hJExcl[m]->Fill(pt, cent, dp2, w);
              if (r < 2)
              {
                hLExcl[m][r]->Fill(pt, cent, dp2, w);
              }
            }
          }
        }
      }
    }
    delete fd;
  }
  fout.Write();
  std::cout << "excl_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ", " << h_events->GetBinContent(4) << " (weighted) events with friend" << std::endl;
}
