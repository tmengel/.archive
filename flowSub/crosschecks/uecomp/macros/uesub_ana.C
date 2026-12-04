// Flow-modulated UE subtraction: scan of pedestal x flow configurations per exclusion method, scored in R = 0.4 cones
// against the actual HIJING energy, per sample and block of segments.
//
//   root -l -b -q 'uesub_ana.C+("<UECompTree dir>", "<TowerDumpTree dir>", "<UEConeTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// Selection, stitching windows and weights as ue_ana.C. Tower energies from TowerDumpTree; HIJING energy h = E (MB) or
// E - PYTHIA share (jets). Subtracted UE per tower: ped_ring (1 + 2 Re(q e^{-2 i phi})); cone error
//   err = sum_cone (h - UE) / cosh(eta_corr)    (GeV; > 0 = under-subtraction)
// Cones (R = 0.4): rc = the UEConeTree random cone (> 0.8 from the two leading truth jets in the jet samples);
// jc = cones on the truth jets with pT > 10 GeV, |eta| < 0.7 [jets].
//
// Methods m and their seeds: iter (2nd-iteration seeds), rho (per-layer rho seeds), cf (CaloFlow internal regions).
// Pedestals: own (iter2_bkg_ue / rho_bkg_ue / CaloFlow ring constant a), true (ring mean of h: oracle).
// Flows (q = |q2| e^{2 i Psi}); calo-plane vectors with |q| > 0.5 are set to 0 (as CaloFlow does):
//   none      q = 0
//   nominal   as the method applies it: iter2_bkg_v2 e^{2 i Psi_sEPD} (0 if flagged); cf_q2 (0 if flagged); rho: 0
//   own       calo plane from the method's own flow mask: iter = eta strips +-4 (plain sums, as DetermineTowerBackground);
//             cf = cones 0.4 around the regions; rho = the rho-seed constituents of each layer (CaloFlow ring fits)
//   cone4     calo plane, cones 0.4 around the method's seed axes (ring fits)
//   cone2     calo plane, cones 0.2 around the seed axes (ring fits)
//   all       calo plane, no exclusion (plain sums of all towers)
//   sepd      sEPD plane with the raw projection of the "own" calo vector: Re(q_own e^{-2 i Psi_E}) e^{2 i Psi_E}
//   sepd2     the same with the "cone2" vector
//   oracle    the HIJING tower-energy vector q_tower
//   own4, cone24, all4, oracle4   the same with harmonics n = 1-4 (UE = ped (1 + 2 sum_n Re(q_n e^{-i n phi})))
//   cfmodel   CaloFlow's stored UE-model harmonics q_1 ... q_4 of ALL (cf_qnx/y), for every pedestal
//   emc_all, emc_all4, emc_cone2, emc_cone24   the same calo-plane options from the EMCal towers alone (applied to all
//             three layers): no exclusion (plain sums), 0.2 cones on the method's seeds (ring fits); v2 / n = 1-4
// Output per method, pedestal p and flow f (name <m>_<p>_<f>):
//   h2_rc_<cfg>, h2_jc_<cfg>      TH2D (err, centrality)
//   p2_rcphi_<cfg>, p2_jcphi_<cfg> TProfile2D (|phi_cone - Psi2^RP| folded to [0, pi/2], centrality): mean err
//   p2_rcarea_<cfg>                TProfile2D (own flow-excluded area, centrality): mean err^2 (for the hybrid choice)
//   h2_area_<m>                    TH2D (own flow-excluded area, centrality)
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile2D.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace uesub
{
  using cplx = std::complex<double>;
  constexpr int kL = 3;
  constexpr int kE = 24;
  constexpr int kP = 64;
  constexpr int kNT = kL * kE * kP;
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
  bool solve(std::vector<double> &m, std::vector<double> &v, int n)
  {
    for (int c = 0; c < n; ++c)
    {
      int p = c;
      for (int r = c + 1; r < n; ++r)
      {
        if (std::abs(m[(r * n) + c]) > std::abs(m[(p * n) + c]))
        {
          p = r;
        }
      }
      if (std::abs(m[(p * n) + c]) < 1e-12)
      {
        return false;
      }
      if (p != c)
      {
        for (int k = 0; k < n; ++k)
        {
          std::swap(m[(c * n) + k], m[(p * n) + k]);
        }
        std::swap(v[c], v[p]);
      }
      const double d = m[(c * n) + c];
      for (int k = 0; k < n; ++k)
      {
        m[(c * n) + k] /= d;
      }
      v[c] /= d;
      for (int r = 0; r < n; ++r)
      {
        if (r == c)
        {
          continue;
        }
        const double f = m[(r * n) + c];
        if (f == 0)
        {
          continue;
        }
        for (int k = 0; k < n; ++k)
        {
          m[(r * n) + k] -= f * m[(c * n) + k];
        }
        v[r] -= f * v[c];
      }
    }
    return true;
  }
  using QN = std::array<cplx, 5>;  // q_1 ... q_4 at index 1 ... 4
  // CaloFlow-style q_n, n = 1-4 (ring fits, harmonics 1-4, ring used if >= 50 % remain)
  QN fit_qn(const float *e, const unsigned char *mask, const float *gphi, int only_layer = -1)
  {
    const int nh = 4, np = (2 * nh) + 1;
    double d = 0;
    QN x{};
    std::vector<double> m(np * np), v(np), f(np);
    for (int l = 0; l < kL; ++l)
    {
      if (only_layer >= 0 && l != only_layer)
      {
        continue;
      }
      for (int ie = 0; ie < kE; ++ie)
      {
        std::fill(m.begin(), m.end(), 0);
        std::fill(v.begin(), v.end(), 0);
        int nused = 0;
        for (int ip = 0; ip < kP; ++ip)
        {
          const int t = (l * kE * kP) + (ie * kP) + ip;
          if (!std::isfinite(e[t]) || mask[t])
          {
            continue;
          }
          ++nused;
          const double ph = gphi[(l * kP) + ip];
          f[0] = 1;
          for (int n = 1; n <= nh; ++n)
          {
            f[(2 * n) - 1] = std::cos(n * ph);
            f[2 * n] = std::sin(n * ph);
          }
          for (int a = 0; a < np; ++a)
          {
            v[a] += f[a] * e[t];
            for (int b = 0; b < np; ++b)
            {
              m[(a * np) + b] += f[a] * f[b];
            }
          }
        }
        if (nused < kP / 2 || !solve(m, v, np))
        {
          continue;
        }
        d += kP * v[0];
        for (int n = 1; n <= nh; ++n)
        {
          x[n] += cplx(kP * v[(2 * n) - 1] / 2, kP * v[2 * n] / 2);
        }
      }
    }
    QN q{};
    if (d != 0)
    {
      for (int n = 1; n <= 4; ++n)
      {
        q[n] = x[n] / d;
      }
    }
    return q;
  }
  cplx cap(cplx q) { return (std::isfinite(q.real()) && std::isfinite(q.imag()) && std::abs(q) <= 0.5) ? q : cplx(0, 0); }
  QN capn(const QN &q)
  {
    QN r{};
    for (int n = 1; n <= 4; ++n)
    {
      r[n] = cap(q[n]);
    }
    return r;
  }
  QN only2(cplx q2)
  {
    QN r{};
    r[2] = q2;
    return r;
  }
}  // namespace uesub

void uesub_ana(const char *compdir, const char *dumpdir, const char *conedir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using namespace uesub;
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
      std::cout << "uesub_ana: no cross section for " << smp << " in " << xsecfile << std::endl;
      return;
    }
  }

  const std::vector<std::string> kMeth = {"iter", "rho", "cf"};
  const std::vector<std::string> kPed = {"own", "true"};
  const std::vector<std::string> kFlow = {"none", "nominal", "own", "own4", "cone4", "cone2", "cone24", "all", "all4", "sepd", "sepd2", "oracle", "oracle4", "cfmodel", "emc_all", "emc_all4", "emc_cone2", "emc_cone24"};
  TFile fout(outfile, "RECREATE");
  const int nc = 20;
  std::map<std::string, TH2D *> hRc, hJc;
  std::map<std::string, TProfile2D *> pRcPhi, pJcPhi, pRcArea;
  for (const auto &m : kMeth)
  {
    for (const auto &p : kPed)
    {
      for (const auto &f : kFlow)
      {
        const std::string k = m + "_" + p + "_" + f;
        hRc[k] = new TH2D(("h2_rc_" + k).c_str(), (k + ";random-cone error (GeV);centrality (%)").c_str(), 800, -40, 40, nc, 0, 100);
        hJc[k] = new TH2D(("h2_jc_" + k).c_str(), (k + ";jet-cone error (GeV);centrality (%)").c_str(), 800, -40, 40, nc, 0, 100);
        pRcPhi[k] = new TProfile2D(("p2_rcphi_" + k).c_str(), (k + ";|#phi_{cone} - #Psi_{2}^{RP}|;centrality (%)").c_str(), 8, 0, M_PI / 2, nc, 0, 100);
        pJcPhi[k] = new TProfile2D(("p2_jcphi_" + k).c_str(), (k + ";|#phi_{cone} - #Psi_{2}^{RP}|;centrality (%)").c_str(), 8, 0, M_PI / 2, nc, 0, 100);
        pRcArea[k] = new TProfile2D(("p2_rcarea_" + k).c_str(), (k + ";own flow-excluded area;centrality (%)").c_str(), 20, 0, 1, nc, 0, 100);
      }
    }
  }
  std::map<std::string, TH2D *> hArea;
  for (const auto &m : kMeth)
  {
    hArea[m] = new TH2D(("h2_area_" + m).c_str(), (m + ";own flow-excluded area;centrality (%)").c_str(), 100, 0, 1, nc, 0, 100);
  }
  auto *h_events = new TH1D("h_events", "events;;", 5, 0, 5);

  int evt = 0, is_minbias = 0, devt = 0, cevt = 0;
  float zvtx = 0, dzvtx = 0, centile = 0, psi_rp[6]{}, sepd_psi2[3]{};
  float te[kNT];
  float ue_iter[72]{}, ue_rho[72]{}, b2v2 = 0, cfqx[4]{}, cfqy[4]{}, cfqnx[24]{}, cfqny[24]{}, rc_eta[5]{}, rc_phi[5]{};
  int b2fail = 0, cffail = 0;
  std::vector<float> *tpt = nullptr, *teta = nullptr, *tphi = nullptr;
  std::vector<float> *i2eta = nullptr, *i2phi = nullptr, *reta = nullptr, *rphi = nullptr, *ceta = nullptr, *cphi = nullptr, *ring_a = nullptr;
  std::vector<int> *csrc = nullptr, *rcl = nullptr, *rci = nullptr, *rcp = nullptr, *ring_layer = nullptr, *ring_ieta = nullptr;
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
    TFile *fk = d ? TFile::Open(Form("%s/%s/TREE_UECONE_%s-%05d.root", conedir, sample, sample, s)) : nullptr;
    TTree *k = fk && !fk->IsZombie() ? dynamic_cast<TTree *>(fk->Get("T")) : nullptr;
    if (!t || !d || !k || d->GetEntries() != t->GetEntries() || k->GetEntries() != t->GetEntries())
    {
      delete fk;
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
    conn("sepd_psi2", sepd_psi2);
    conn("iter2_bkg_ue", ue_iter);
    conn("rho_bkg_ue", ue_rho);
    conn("cf_ring_layer", &ring_layer);
    conn("cf_ring_ieta", &ring_ieta);
    conn("cf_ring_a", &ring_a);
    conn("iter2_bkg_v2", &b2v2);
    conn("iter2_bkg_failure", &b2fail);
    conn("cf_q2x", cfqx);
    conn("cf_q2y", cfqy);
    conn("cf_failure", &cffail);
    conn("cf_qnx", cfqnx);
    conn("cf_qny", cfqny);
    conn("iter2_eta", &i2eta);
    conn("iter2_phi", &i2phi);
    conn("rho_eta", &reta);
    conn("rho_phi", &rphi);
    conn("rho_con_layer", &rcl);
    conn("rho_con_ieta", &rci);
    conn("rho_con_iphi", &rcp);
    conn("cf_reg_eta", &ceta);
    conn("cf_reg_phi", &cphi);
    conn("cf_reg_src", &csrc);
    static std::vector<float> empty_pt, empty_eta, empty_phi;
    tpt = &empty_pt;
    teta = &empty_eta;
    tphi = &empty_phi;
    if (!is_mb)
    {
      tpt = teta = tphi = nullptr;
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
    k->SetBranchStatus("*", false);
    for (const char *b : {"evt", "rc_eta", "rc_phi"})
    {
      k->SetBranchStatus(b, true);
    }
    k->SetBranchAddress("evt", &cevt);
    k->SetBranchAddress("rc_eta", rc_eta);
    k->SetBranchAddress("rc_phi", rc_phi);

    for (Long64_t i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      h_events->Fill(0);
      if (is_minbias != 1 || !(std::abs(zvtx) < 60))
      {
        continue;
      }
      h_events->Fill(1);
      if (!is_mb)
      {
        float lead = 0;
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
      d->GetEntry(i);
      k->GetEntry(i);
      if (devt != evt || cevt != evt || !std::isfinite(centile))
      {
        continue;
      }
      h_events->Fill(3, w);
      const float cent = 100 * centile;
      const float psi = psi_rp[1];

      // geometry of this event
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
      // HIJING energy
      static float hij[kNT];
      std::copy(std::begin(te), std::end(te), std::begin(hij));
      if (!is_mb)
      {
        for (size_t q = 0; q < et_emb->size(); ++q)
        {
          const int l = (*et_layer)[q], ie = (*et_ieta)[q], ip = (*et_iphi)[q];
          const int x = (l * kE * kP) + (ie * kP) + ip;
          if (l >= 0 && l < kL && ie >= 0 && ie < kE && ip >= 0 && ip < kP && std::isfinite(hij[x]) && std::isfinite((*et_emb)[q]))
          {
            hij[x] -= (*et_emb)[q];
          }
        }
      }

      // pedestals per ring (energy per tower)
      std::map<std::string, std::vector<double>> ped;  // key: "<m>_<p>"
      std::vector<double> ptrue(kL * kE, 0), cfa(kL * kE, NAN);
      {
        std::vector<int> n(kL * kE, 0);
        for (int x = 0; x < kNT; ++x)
        {
          if (std::isfinite(hij[x]))
          {
            ptrue[x / kP] += hij[x];
            n[x / kP] += 1;
          }
        }
        for (int r = 0; r < kL * kE; ++r)
        {
          ptrue[r] = n[r] > 0 ? ptrue[r] / n[r] : 0;
        }
        for (size_t q = 0; q < ring_layer->size(); ++q)
        {
          const int l = (*ring_layer)[q], ie = (*ring_ieta)[q];
          if (l >= 0 && l < kL && ie >= 0 && ie < kE)
          {
            cfa[(l * kE) + ie] = (*ring_a)[q];
          }
        }
        for (int r = 0; r < kL * kE; ++r)
        {
          if (!std::isfinite(cfa[r]))
          {
            cfa[r] = ptrue[r] * 0 + (std::isfinite(ue_iter[r]) ? ue_iter[r] : 0);  // ring not fitted: fall back to the iterative pedestal
          }
        }
      }
      ped["iter_own"] = std::vector<double>(ue_iter, ue_iter + (kL * kE));
      ped["rho_own"] = std::vector<double>(ue_rho, ue_rho + (kL * kE));
      ped["cf_own"] = cfa;
      for (const auto &m : kMeth)
      {
        ped[m + "_true"] = ptrue;
      }

      // masks per method: own, cone4, cone2
      static unsigned char mOwn[3][kNT], mC4[3][kNT], mC2[3][kNT];
      for (int a = 0; a < 3; ++a)
      {
        std::fill(std::begin(mOwn[a]), std::end(mOwn[a]), 0);
        std::fill(std::begin(mC4[a]), std::end(mC4[a]), 0);
        std::fill(std::begin(mC2[a]), std::end(mC2[a]), 0);
      }
      auto cones = [&](unsigned char *m4, unsigned char *m2, float ae, float ap)
      {
        for (int l = 0; l < kL; ++l)
        {
          for (int ie = 0; ie < kE; ++ie)
          {
            const float de = etac[(l * kE) + ie] - ae;
            if (std::abs(de) >= 0.4F)
            {
              continue;
            }
            for (int ip = 0; ip < kP; ++ip)
            {
              const float dp = dphi(gphi[(l * kP) + ip], ap);
              const float r2 = (de * de) + (dp * dp);
              const int x = (l * kE * kP) + (ie * kP) + ip;
              if (r2 < 0.16F)
              {
                m4[x] = 1;
              }
              if (r2 < 0.04F)
              {
                m2[x] = 1;
              }
            }
          }
        }
      };
      // iterative: own = eta strips +-4 around the seed strip (uncorrected IHCal-grid eta)
      for (size_t q = 0; q < i2eta->size(); ++q)
      {
        int sbin = 0;
        float best = 1e9;
        for (int ie = 0; ie < kE; ++ie)
        {
          const float dd = std::abs(geta[kE + ie] - (*i2eta)[q]);
          if (dd < best)
          {
            best = dd;
            sbin = ie;
          }
        }
        for (int ie = std::max(0, sbin - 4); ie <= std::min(kE - 1, sbin + 4); ++ie)
        {
          for (int l = 0; l < kL; ++l)
          {
            std::fill(mOwn[0] + (l * kE * kP) + (ie * kP), mOwn[0] + (l * kE * kP) + ((ie + 1) * kP), 1);
          }
        }
        cones(mC4[0], mC2[0], (*i2eta)[q], (*i2phi)[q]);
      }
      // rho: own = the seed constituents of each layer; cones around the seed axes
      for (size_t q = 0; q < rcl->size(); ++q)
      {
        const int l = (*rcl)[q], ie = (*rci)[q], ip = (*rcp)[q];
        if (l >= 0 && l < kL && ie >= 0 && ie < kE && ip >= 0 && ip < kP)
        {
          mOwn[1][(l * kE * kP) + (ie * kP) + ip] = 1;
        }
      }
      for (size_t q = 0; q < reta->size(); ++q)
      {
        cones(mC4[1], mC2[1], (*reta)[q], (*rphi)[q]);
      }
      // CaloFlow: own = cones 0.4 around the internal regions
      for (size_t q = 0; q < ceta->size(); ++q)
      {
        if ((*csrc)[q] == 0)
        {
          cones(mC4[2], mC2[2], (*ceta)[q], (*cphi)[q]);
        }
      }
      std::copy(std::begin(mC4[2]), std::end(mC4[2]), std::begin(mOwn[2]));

      // flow vectors (harmonics 1-4; index n)
      QN qAll{}, qTow{}, qStrip{}, qEmc{};
      double sAll = 0, sTow = 0, sStrip = 0, sEmc = 0;
      double ngood = 0, nOwn[3] = {0, 0, 0};
      for (int x = 0; x < kNT; ++x)
      {
        if (!std::isfinite(te[x]))
        {
          continue;
        }
        const int l = x / (kE * kP), ip = x % kP;
        const double ph = gphi[(l * kP) + ip], phI = gphi[kP + ip];
        for (int n = 1; n <= 4; ++n)
        {
          const cplx e1 = std::polar(1.0, n * ph);
          qAll[n] += static_cast<double>(te[x]) * e1;
          if (l == 0)
          {
            qEmc[n] += static_cast<double>(te[x]) * e1;
          }
          qTow[n] += static_cast<double>(hij[x]) * e1;
          if (!mOwn[0][x])
          {
            qStrip[n] += static_cast<double>(te[x]) * std::polar(1.0, n * phI);
          }
        }
        sAll += te[x];
        if (l == 0)
        {
          sEmc += te[x];
        }
        sTow += hij[x];
        if (!mOwn[0][x])
        {
          sStrip += te[x];
        }
        ngood += 1;
        for (int a = 0; a < 3; ++a)
        {
          nOwn[a] += mOwn[a][x];
        }
      }
      if (sAll == 0 || sTow == 0)
      {
        continue;
      }
      for (int n = 1; n <= 4; ++n)
      {
        qAll[n] /= sAll;
        qTow[n] /= sTow;
        qStrip[n] = sStrip != 0 ? qStrip[n] / sStrip : cplx(0, 0);
        qEmc[n] = sEmc != 0 ? qEmc[n] / sEmc : cplx(0, 0);
      }
      const cplx eE = std::isfinite(sepd_psi2[2]) ? std::polar(1.0, 2.0 * sepd_psi2[2]) : cplx(0, 0);
      auto proj = [&](cplx q) { return (q * std::conj(eE)).real() * eE; };
      std::map<std::string, QN> flow;  // key "<m>_<f>"
      const QN qa = capn(qAll);
      const QN qe = capn(qEmc);
      const QN qown[3] = {capn(qStrip), capn(fit_qn(te, mOwn[1], gphi)), capn(fit_qn(te, mOwn[2], gphi))};
      QN qcfm{};
      if (!cffail)
      {
        for (int n = 1; n <= 4; ++n)
        {
          qcfm[n] = cap(cplx(cfqnx[(3 * 6) + n - 1], cfqny[(3 * 6) + n - 1]));
        }
      }
      for (int a = 0; a < 3; ++a)
      {
        const std::string m = kMeth[a];
        const QN q4 = (a == 2) ? qown[2] : capn(fit_qn(te, mC4[a], gphi));
        const QN q2 = capn(fit_qn(te, mC2[a], gphi));
        flow[m + "_none"] = QN{};
        flow[m + "_own"] = only2(qown[a][2]);
        flow[m + "_own4"] = qown[a];
        flow[m + "_cone4"] = only2(q4[2]);
        flow[m + "_cone2"] = only2(q2[2]);
        flow[m + "_cone24"] = q2;
        flow[m + "_all"] = only2(qa[2]);
        flow[m + "_all4"] = qa;
        flow[m + "_sepd"] = only2(proj(qown[a][2]));
        flow[m + "_sepd2"] = only2(proj(q2[2]));
        flow[m + "_oracle"] = only2(qTow[2]);
        flow[m + "_oracle4"] = qTow;
        const QN qe2 = capn(fit_qn(te, mC2[a], gphi, 0));
        flow[m + "_emc_all"] = only2(qe[2]);
        flow[m + "_emc_all4"] = qe;
        flow[m + "_emc_cone2"] = only2(qe2[2]);
        flow[m + "_emc_cone24"] = qe2;
        flow[m + "_cfmodel"] = qcfm;
        hArea[m]->Fill(ngood > 0 ? nOwn[a] / ngood : 0, cent, w);
      }
      flow["iter_nominal"] = only2((b2fail || !std::isfinite(sepd_psi2[2])) ? cplx(0, 0) : static_cast<double>(b2v2) * eE);
      flow["rho_nominal"] = QN{};
      flow["cf_nominal"] = qcfm;
      const double area[3] = {ngood > 0 ? nOwn[0] / ngood : 0, ngood > 0 ? nOwn[1] / ngood : 0, ngood > 0 ? nOwn[2] / ngood : 0};

      // cones: random cone (R = 0.4) and truth-jet cones
      struct Cone
      {
        float eta, phi;
        bool jet;
      };
      std::vector<Cone> cl;
      if (std::isfinite(rc_eta[2]))
      {
        cl.push_back({rc_eta[2], rc_phi[2], false});
      }
      for (size_t j = 0; j < tpt->size(); ++j)
      {
        if ((*tpt)[j] > 10 && std::abs((*teta)[j]) < 0.7)
        {
          cl.push_back({(*teta)[j], (*tphi)[j], true});
        }
      }
      for (const auto &cn : cl)
      {
        // per cone: S_h, and per pedestal A = sum ped ic, C = sum ped ic e^{-2 i phi}
        double Sh = 0;
        std::vector<int> towers;
        for (int l = 0; l < kL; ++l)
        {
          for (int ie = 0; ie < kE; ++ie)
          {
            const float de = etac[(l * kE) + ie] - cn.eta;
            if (std::abs(de) >= 0.4F)
            {
              continue;
            }
            for (int ip = 0; ip < kP; ++ip)
            {
              const float dp = dphi(gphi[(l * kP) + ip], cn.phi);
              const int x = (l * kE * kP) + (ie * kP) + ip;
              if ((de * de) + (dp * dp) < 0.16F && std::isfinite(hij[x]))
              {
                towers.push_back(x);
                Sh += hij[x] * icosh[(l * kE) + ie];
              }
            }
          }
        }
        const float dp2 = fold2(cn.phi, psi);
        for (int a = 0; a < 3; ++a)
        {
          const std::string m = kMeth[a];
          for (const auto &p : kPed)
          {
            const auto &pv = ped[m + "_" + p];
            double A = 0;
            QN C{};
            for (const int x : towers)
            {
              const int r = x / kP, l = x / (kE * kP), ip = x % kP;
              const double v = (std::isfinite(pv[r]) ? pv[r] : 0) * icosh[r];
              A += v;
              for (int n = 1; n <= 4; ++n)
              {
                C[n] += v * std::polar(1.0, -n * static_cast<double>(gphi[(l * kP) + ip]));
              }
            }
            for (const auto &f : kFlow)
            {
              const std::string key = m + "_" + p + "_" + f;
              const QN &q = flow[m + "_" + f];
              double mod = 0;
              for (int n = 1; n <= 4; ++n)
              {
                mod += 2 * (q[n] * C[n]).real();
              }
              const double err = Sh - A - mod;
              if (cn.jet)
              {
                hJc[key]->Fill(err, cent, w);
                pJcPhi[key]->Fill(dp2, cent, err, w);
              }
              else
              {
                hRc[key]->Fill(err, cent, w);
                pRcPhi[key]->Fill(dp2, cent, err, w);
                pRcArea[key]->Fill(area[a], cent, err * err, w);
              }
            }
          }
        }
      }
    }
    delete fk;
    delete fd;
  }
  fout.Write();
  std::cout << "uesub_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ", " << h_events->GetBinContent(4) << " (weighted) events" << std::endl;
}
