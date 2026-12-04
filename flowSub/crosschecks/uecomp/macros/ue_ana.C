// Pedestal (flow-unmodulated UE) of the three background methods, per sample and block of segments.
//
//   root -l -b -q 'ue_ana.C+("<UECompTree dir>", "<UEConeTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// sample = mb, jet10, jet20, jet30. Jet samples are stitched on the fly: leading R = 0.4 truth jet |eta| < 1.1 in
// [10, 20) / [20, 32) / [32, inf) GeV for Jet10 / Jet20 / Jet30, weight sigma_eff / N from <xsec.txt> (the nominal
// file has Jet10 scaled by 0.765). MB events have weight 1. Selection: is_minbias == 1, |zvtx| < 60 cm.
//
// Pedestal per tower (energy, layer l = 0 EMCal retowered, 1 IHCal, 2 OHCal, eta strip i):
//   iter: iter2_bkg_ue[l*24+i]   (DetermineTowerBackground divides each tower by its flow modulation before
//                                  averaging, so this is already the unmodulated pedestal)
//   rho : rho_bkg_ue[l*24+i]     (rho * cosh(eta_corr), no flow)
//   cf  : CaloFlow ring constant a (cf_ring_*), the phi-independent term of each ring's fit
//   true: known HIJING pedestal per ring. MB: the event's own ring mean (sum E / N_good). Jets: the embedded
//         event's ring energy minus its PYTHIA share (emb_tower_e_emb, from the G4 hits), / N_good. The MB event
//         with the same HIJING event (MB segment N = JetN segment N) is NOT used as the truth: its tower energies
//         are ~3 % lower than embedded - PYTHIA (energy scale of the two productions); h2_scale_L<l> records
//         sum(E_embedded - E_PYTHIA) / sum(E_MB) per layer. Needs the UEConeTree friends.
//
// Part 1 (UECompTree only):
//   p2_ue_<m>_L<l>          TProfile2D (centrality, eta strip): pedestal per tower
//   h2_ratio_<m>_L<l>       TH2D (sum_i ped_m / sum_i ped_iter, centrality), m = rho, cf; per event
// Part 2 (friends present):
//   p2_ue_true_L<l>         as above for the true pedestal
//   h2_bias_<m>_L<l>        TH2D (sum_i ped_m N_i / sum_i E_i - 1, centrality): layer pedestal vs known energy
//   p2_bias_<m>_L<l>        TProfile2D (centrality, eta strip): ped_m / true - 1 per ring
// Part 3 (friends present): random cones, R = 0.2 ... 0.6, delta pT = sum (E_T - ped * 1/cosh) over the cone
//   h2_dpt_<m>_R<r>         TH2D (delta pT, centrality)
//   p2_dpt_<m>_R<r>         TProfile2D (centrality, |phi_cone - Psi2^RP| folded to [0, pi/2]), mean and spread
// Part 3b, tower by tower (jets: PYTHIA E_T in the cone from emb_tower_e_emb, tower positions from cf_ring_eta and
// output/tower_phi.txt; MB: 0):
//   h2_pyth_R<r>            TH2D (PYTHIA E_T in the cone, centrality): the residual of a perfect HIJING subtraction
//   h2_err_<m>_R<r>         TH2D (delta pT_m - PYTHIA E_T, centrality) = sum_cone (E_T^HIJING - ped_m / cosh):
//                           the method's error relative to subtracting the actual HIJING energy tower by tower;
//                           m = iter, rho, cf, and true (the exact ring-mean pedestal: the phi-averaged floor)
//   p2_err_<m>_R<r>         TProfile2D (centrality, |phi_cone - Psi2^RP|) of the same
//   h2_pederr_<m>_R<r>      TH2D (delta pT_m - delta pT_true, centrality) = sum_cone (ped_true - ped_m) / cosh: the
//                           pedestal-estimate error alone, m = iter, rho, cf (shared fluctuations and PYTHIA cancel)
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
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

namespace ueana
{
  constexpr int kL = 3;
  constexpr int kE = 24;
  constexpr int kR = 5;
  const char *kM[4] = {"iter", "rho", "cf", "true"};
  const float kRvals[kR] = {0.2, 0.3, 0.4, 0.5, 0.6};

  float fold_dphi2(float phi, float psi)
  {
    float d = std::fmod(phi - psi, static_cast<float>(M_PI));
    if (d < 0)
    {
      d += M_PI;
    }
    return d > M_PI / 2 ? static_cast<float>(M_PI) - d : d;  // |Delta phi| in [0, pi/2] for a 2nd-order plane
  }
}  // namespace ueana

void ue_ana(const char *compdir, const char *conedir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using namespace ueana;
  const std::string smp = sample;
  const bool is_mb = (smp == "mb");
  const int jet = is_mb ? 0 : std::stoi(smp.substr(3));
  const std::map<int, std::pair<float, float>> window = {{10, {10, 20}}, {20, {20, 32}}, {30, {32, 1e9}}};

  // ---- weight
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
      std::cout << "ue_ana: no cross section for " << smp << " in " << xsecfile << std::endl;
      return;
    }
  }

  TFile fout(outfile, "RECREATE");
  const int nc = 20;
  std::map<std::string, TProfile2D *> p2;
  std::map<std::string, TH2D *> h2;
  for (int l = 0; l < kL; ++l)
  {
    for (int m = 0; m < 4; ++m)
    {
      const std::string k = Form("p2_ue_%s_L%d", kM[m], l);
      p2[k] = new TProfile2D(k.c_str(), Form("%s pedestal per tower, layer %d;centrality (%%);#eta strip", kM[m], l), nc, 0, 100, kE, 0, kE);
    }
    for (int m : {1, 2})
    {
      std::string k = Form("h2_ratio_%s_L%d", kM[m], l);
      h2[k] = new TH2D(k.c_str(), Form("%s / iter, layer %d;#Sigma ped_{%s} / #Sigma ped_{iter};centrality (%%)", kM[m], l, kM[m]), 300, 0, 3, nc, 0, 100);
    }
    for (int m = 0; m < 3; ++m)
    {
      std::string k = Form("h2_bias_%s_L%d", kM[m], l);
      h2[k] = new TH2D(k.c_str(), Form("%s, layer %d: #Sigma_{i} ped N_{i} / #Sigma_{i} E_{i}^{HIJING} - 1;bias;centrality (%%)", kM[m], l), 400, -1, 1, nc, 0, 100);
      k = Form("p2_bias_%s_L%d", kM[m], l);
      p2[k] = new TProfile2D(k.c_str(), Form("%s / true - 1 per ring, layer %d;centrality (%%);#eta strip", kM[m], l), nc, 0, 100, kE, 0, kE);
    }
  }
  for (int r = 0; r < kR; ++r)
  {
    for (int m = 0; m < 4; ++m)
    {
      std::string k = Form("h2_dpt_%s_R%d", kM[m], r);
      h2[k] = new TH2D(k.c_str(), Form("%s, R = %.1f;#delta p_{T} (GeV);centrality (%%)", kM[m], kRvals[r]), 600, -60, 90, nc, 0, 100);
      k = Form("p2_dpt_%s_R%d", kM[m], r);
      p2[k] = new TProfile2D(k.c_str(), Form("%s, R = %.1f: #delta p_{T};centrality (%%);|#phi_{cone} - #Psi_{2}^{RP}|", kM[m], kRvals[r]), nc, 0, 100, 8, 0, M_PI / 2, "s");
    }
  }
  // pointer caches (map lookups by name are too slow inside the event loop)
  TProfile2D *pUE[4][kL], *pBias[3][kL], *pDpt[4][kR];
  TH2D *hRatio[3][kL]{}, *hBias[3][kL], *hDpt[4][kR];
  for (int l = 0; l < kL; ++l)
  {
    for (int m = 0; m < 4; ++m)
    {
      pUE[m][l] = p2[Form("p2_ue_%s_L%d", kM[m], l)];
    }
    for (int m : {1, 2})
    {
      hRatio[m][l] = h2[Form("h2_ratio_%s_L%d", kM[m], l)];
    }
    for (int m = 0; m < 3; ++m)
    {
      hBias[m][l] = h2[Form("h2_bias_%s_L%d", kM[m], l)];
      pBias[m][l] = p2[Form("p2_bias_%s_L%d", kM[m], l)];
    }
  }
  for (int r = 0; r < kR; ++r)
  {
    for (int m = 0; m < 4; ++m)
    {
      hDpt[m][r] = h2[Form("h2_dpt_%s_R%d", kM[m], r)];
      pDpt[m][r] = p2[Form("p2_dpt_%s_R%d", kM[m], r)];
    }
  }
  TH2D *hScale[kL];
  for (int l = 0; l < kL; ++l)
  {
    hScale[l] = new TH2D(Form("h2_scale_L%d", l), Form("layer %d: #Sigma(E_{embedded} - E_{PYTHIA}) / #Sigma E_{MB};ratio;centrality (%%)", l), 400, 0.8, 1.2, nc, 0, 100);
  }
  // tower-centre phi per layer and iphi (same geometry as UEConeTree)
  float tphi[kL][64];
  {
    std::ifstream in("/sphenix/user/tmengel/flowSub/crosschecks/uecomp/output/tower_phi.txt");
    std::string line;
    int l = 0;
    while (std::getline(in, line) && l < kL)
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
        ss >> tphi[ll][j];
      }
      ++l;
    }
    if (l != kL)
    {
      std::cout << "ue_ana: tower_phi.txt incomplete" << std::endl;
      return;
    }
  }
  TH2D *hPyth[kR], *hErr[4][kR], *hPedErr[3][kR];
  TProfile2D *pErr[4][kR];
  for (int r = 0; r < kR; ++r)
  {
    hPyth[r] = new TH2D(Form("h2_pyth_R%d", r), Form("PYTHIA E_{T} in the cone, R = %.1f;E_{T}^{PYTHIA} (GeV);centrality (%%)", kRvals[r]), 600, -10, 50, nc, 0, 100);
    for (int m = 0; m < 4; ++m)
    {
      hErr[m][r] = new TH2D(Form("h2_err_%s_R%d", kM[m], r), Form("%s, R = %.1f: #delta p_{T} - E_{T}^{PYTHIA};#delta p_{T}^{HIJING} (GeV);centrality (%%)", kM[m], kRvals[r]), 600, -60, 90, nc, 0, 100);
      pErr[m][r] = new TProfile2D(Form("p2_err_%s_R%d", kM[m], r), Form("%s, R = %.1f: #delta p_{T} - E_{T}^{PYTHIA};centrality (%%);|#phi_{cone} - #Psi_{2}^{RP}|", kM[m], kRvals[r]), nc, 0, 100, 8, 0, M_PI / 2, "s");
    }
    for (int m = 0; m < 3; ++m)
    {
      hPedErr[m][r] = new TH2D(Form("h2_pederr_%s_R%d", kM[m], r), Form("%s, R = %.1f: #delta p_{T} - #delta p_{T}^{ring};pedestal error (GeV);centrality (%%)", kM[m], kRvals[r]), 800, -20, 20, nc, 0, 100);
    }
  }
  auto *h_events = new TH1D("h_events", "events;;", 6, 0, 6);
  for (int b = 1; b <= 6; ++b)
  {
    h_events->GetXaxis()->SetBinLabel(b, std::vector<const char *>{"read", "selected", "in window", "with cone friend", "with MB friend", "segments"}[b - 1]);
  }

  // ---- inputs
  int evt = 0, is_minbias = 0;
  float zvtx = 0, centile = 0, psi_rp[6]{};
  float ue_iter[kL * kE]{}, ue_rho[kL * kE]{};
  std::vector<int> *ring_layer = nullptr, *ring_ieta = nullptr;
  std::vector<float> *ring_a = nullptr, *tpt = nullptr, *teta = nullptr;
  std::vector<float> *ring_eta = nullptr;
  std::vector<int> *et_layer = nullptr, *et_ieta = nullptr, *et_iphi = nullptr;
  std::vector<float> *et_emb = nullptr;
  // friend
  int cevt = 0;
  float ring_sumE[kL * kE]{}, rc_eta[kR]{}, rc_phi[kR]{}, rc_sumET[kR * kL * kE]{}, rc_invcosh[kR * kL * kE]{};
  int ring_ngood[kL * kE]{};
  int mevt = 0;
  float mb_ring_sumE[kL * kE]{};
  int mb_ring_ngood[kL * kE]{};

  for (int s = first; s < first + nseg; ++s)
  {
    TFile fc(Form("%s/%s/TREE_UECOMP_%s-%05d.root", compdir, sample, sample, s));
    auto *t = dynamic_cast<TTree *>(fc.Get("T"));
    if (!t)
    {
      continue;
    }
    h_events->Fill(5);
    t->SetBranchStatus("*", false);
    for (const char *b : {"evt", "is_minbias", "zvtx", "centile", "psi_rp", "iter2_bkg_ue", "rho_bkg_ue", "cf_ring_layer", "cf_ring_ieta", "cf_ring_a", "cf_ring_eta"})
    {
      t->SetBranchStatus(b, true);
    }
    t->SetBranchAddress("evt", &evt);
    t->SetBranchAddress("is_minbias", &is_minbias);
    t->SetBranchAddress("zvtx", &zvtx);
    t->SetBranchAddress("centile", &centile);
    t->SetBranchAddress("psi_rp", psi_rp);
    t->SetBranchAddress("iter2_bkg_ue", ue_iter);
    t->SetBranchAddress("rho_bkg_ue", ue_rho);
    t->SetBranchAddress("cf_ring_layer", &ring_layer);
    t->SetBranchAddress("cf_ring_ieta", &ring_ieta);
    t->SetBranchAddress("cf_ring_a", &ring_a);
    t->SetBranchAddress("cf_ring_eta", &ring_eta);
    if (!is_mb)
    {
      t->SetBranchStatus("tjet04_pt", true);
      t->SetBranchStatus("tjet04_eta", true);
      t->SetBranchAddress("tjet04_pt", &tpt);
      t->SetBranchAddress("tjet04_eta", &teta);
      for (const char *b : {"emb_tower_layer", "emb_tower_ieta", "emb_tower_e_emb"})
      {
        t->SetBranchStatus(b, true);
      }
      t->SetBranchAddress("emb_tower_layer", &et_layer);
      t->SetBranchAddress("emb_tower_ieta", &et_ieta);
      t->SetBranchAddress("emb_tower_e_emb", &et_emb);
      t->SetBranchStatus("emb_tower_iphi", true);
      t->SetBranchAddress("emb_tower_iphi", &et_iphi);
    }

    // friends (optional)
    TFile *fk = TFile::Open(Form("%s/%s/TREE_UECONE_%s-%05d.root", conedir, sample, sample, s));
    TTree *k = fk && !fk->IsZombie() ? dynamic_cast<TTree *>(fk->Get("T")) : nullptr;
    if (k && k->GetEntries() != t->GetEntries())
    {
      k = nullptr;
    }
    if (k)
    {
      k->SetBranchAddress("evt", &cevt);
      k->SetBranchAddress("ring_sumE", ring_sumE);
      k->SetBranchAddress("ring_ngood", ring_ngood);
      k->SetBranchAddress("rc_eta", rc_eta);
      k->SetBranchAddress("rc_phi", rc_phi);
      k->SetBranchAddress("rc_sumET", rc_sumET);
      k->SetBranchAddress("rc_invcosh", rc_invcosh);
    }
    TFile *fm = nullptr;
    TTree *mk = nullptr;
    if (!is_mb && k)
    {
      fm = TFile::Open(Form("%s/mb/TREE_UECONE_mb-%05d.root", conedir, s));
      mk = fm && !fm->IsZombie() ? dynamic_cast<TTree *>(fm->Get("T")) : nullptr;
      if (mk && mk->GetEntries() != t->GetEntries())
      {
        mk = nullptr;
      }
      if (mk)
      {
        mk->SetBranchAddress("evt", &mevt);
        mk->SetBranchAddress("ring_sumE", mb_ring_sumE);
        mk->SetBranchAddress("ring_ngood", mb_ring_ngood);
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
      h_events->Fill(1);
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
      h_events->Fill(2, w);
      const float cent = 100 * centile;

      // pedestals per layer and strip
      float ped[4][kL * kE];
      for (int x = 0; x < kL * kE; ++x)
      {
        ped[0][x] = ue_iter[x];
        ped[1][x] = ue_rho[x];
        ped[2][x] = NAN;
        ped[3][x] = NAN;
      }
      float etac[kL * kE];
      std::fill(std::begin(etac), std::end(etac), NAN);
      for (size_t r = 0; r < ring_layer->size(); ++r)
      {
        const int l = (*ring_layer)[r], ie = (*ring_ieta)[r];
        if (l >= 0 && l < kL && ie >= 0 && ie < kE)
        {
          ped[2][(l * kE) + ie] = (*ring_a)[r];
          etac[(l * kE) + ie] = (*ring_eta)[r];
        }
      }

      // true pedestal from the friends
      bool have_true = false;
      const float *tsum = nullptr;
      const int *tn = nullptr;
      float hij_sum[kL * kE];
      if (k)
      {
        k->GetEntry(i);
        if (cevt == evt)
        {
          h_events->Fill(3, w);
          if (is_mb)
          {
            tsum = ring_sumE;
            tn = ring_ngood;
            have_true = true;
          }
          else
          {
            // HIJING energy of the embedded event: its ring energy minus the PYTHIA share
            for (int x = 0; x < kL * kE; ++x)
            {
              hij_sum[x] = ring_sumE[x];
            }
            for (size_t q = 0; q < et_emb->size(); ++q)
            {
              const int l = (*et_layer)[q], ie = (*et_ieta)[q];
              if (l >= 0 && l < kL && ie >= 0 && ie < kE && std::isfinite((*et_emb)[q]))
              {
                hij_sum[(l * kE) + ie] -= (*et_emb)[q];
              }
            }
            tsum = hij_sum;
            tn = ring_ngood;
            have_true = true;
            if (mk && mk->GetEntry(i) > 0 && mevt == evt)
            {
              h_events->Fill(4, w);
              for (int l = 0; l < kL; ++l)
              {
                double a = 0, b = 0;
                for (int ie = 0; ie < kE; ++ie)
                {
                  a += hij_sum[(l * kE) + ie];
                  b += mb_ring_sumE[(l * kE) + ie];
                }
                if (b > 0)
                {
                  hScale[l]->Fill(a / b, cent, w);
                }
              }
            }
          }
        }
      }
      if (have_true)
      {
        for (int x = 0; x < kL * kE; ++x)
        {
          ped[3][x] = tn[x] > 0 ? tsum[x] / tn[x] : NAN;
        }
      }

      // ---- part 1 / 2
      for (int l = 0; l < kL; ++l)
      {
        double sum[4] = {0, 0, 0, 0};
        double sumN[3] = {0, 0, 0};
        double sumE = 0;
        for (int ie = 0; ie < kE; ++ie)
        {
          const int x = (l * kE) + ie;
          for (int m = 0; m < 4; ++m)
          {
            if (std::isfinite(ped[m][x]))
            {
              pUE[m][l]->Fill(cent, ie + 0.5, ped[m][x], w);
              sum[m] += ped[m][x];
            }
          }
          if (have_true && tn[x] > 0)
          {
            sumE += tsum[x];
            for (int m = 0; m < 3; ++m)
            {
              if (std::isfinite(ped[m][x]))
              {
                sumN[m] += ped[m][x] * tn[x];
                if (ped[3][x] > 0)
                {
                  pBias[m][l]->Fill(cent, ie + 0.5, ped[m][x] / ped[3][x] - 1, w);
                }
              }
            }
          }
        }
        if (sum[0] > 0)
        {
          hRatio[1][l]->Fill(sum[1] / sum[0], cent, w);
          hRatio[2][l]->Fill(sum[2] / sum[0], cent, w);
        }
        if (have_true && sumE > 0)
        {
          for (int m = 0; m < 3; ++m)
          {
            hBias[m][l]->Fill(sumN[m] / sumE - 1, cent, w);
          }
        }
      }

      // ---- part 3: random cones
      if (k && cevt == evt)
      {
        for (int r = 0; r < kR; ++r)
        {
          if (!std::isfinite(rc_eta[r]))
          {
            continue;
          }
          const float dphi = fold_dphi2(rc_phi[r], psi_rp[1]);
          // PYTHIA E_T in the cone, tower by tower (MB: 0)
          double pyth = 0;
          bool pyth_ok = true;
          if (!is_mb)
          {
            const float R2 = kRvals[r] * kRvals[r];
            for (size_t q = 0; q < et_emb->size(); ++q)
            {
              const int l = (*et_layer)[q], ie = (*et_ieta)[q], ip = (*et_iphi)[q];
              if (l < 0 || l >= kL || ie < 0 || ie >= kE || ip < 0 || ip >= 64)
              {
                continue;
              }
              const float te = etac[(l * kE) + ie];
              if (!std::isfinite(te))
              {
                pyth_ok = false;
                break;
              }
              const float de = te - rc_eta[r];
              float dp = std::remainder(tphi[l][ip] - rc_phi[r], 2 * static_cast<float>(M_PI));
              if ((de * de) + (dp * dp) < R2 && std::isfinite((*et_emb)[q]))
              {
                pyth += (*et_emb)[q] / std::cosh(te);
              }
            }
          }
          if (pyth_ok)
          {
            hPyth[r]->Fill(pyth, cent, w);
          }
          double dpt_m[4];
          bool ok_m[4] = {false, false, false, false};
          for (int m = 0; m < 4; ++m)
          {
            if (m == 3 && !have_true)
            {
              continue;
            }
            double dpt = 0;
            bool ok = true;
            for (int x = 0; x < kL * kE; ++x)
            {
              const int idx = (r * kL * kE) + x;
              if (rc_invcosh[idx] <= 0)
              {
                continue;
              }
              if (!std::isfinite(ped[m][x]))
              {
                ok = false;
                break;
              }
              dpt += rc_sumET[idx] - (ped[m][x] * rc_invcosh[idx]);
            }
            if (!ok)
            {
              continue;
            }
            hDpt[m][r]->Fill(dpt, cent, w);
            pDpt[m][r]->Fill(cent, dphi, dpt, w);
            dpt_m[m] = dpt;
            ok_m[m] = true;
            if (pyth_ok)
            {
              hErr[m][r]->Fill(dpt - pyth, cent, w);
              pErr[m][r]->Fill(cent, dphi, dpt - pyth, w);
            }
          }
          if (ok_m[3])
          {
            for (int m = 0; m < 3; ++m)
            {
              if (ok_m[m])
              {
                hPedErr[m][r]->Fill(dpt_m[m] - dpt_m[3], cent, w);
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
    if (fm)
    {
      fm->Close();
      delete fm;
    }
  }
  fout.cd();
  fout.Write();
  fout.Close();
  std::cout << "ue_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << " -> " << outfile << std::endl;
}
