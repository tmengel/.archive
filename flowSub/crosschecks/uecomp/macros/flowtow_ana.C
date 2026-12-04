// Flow estimation vs the tower-energy benchmark, and the effect of the flow masks (excluded area) on the calorimeter
// plane, per sample and block of segments.
//
//   root -l -b -q 'flowtow_ana.C+("<UECompTree dir>", "<TowerDumpTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// Selection, stitching windows and weights as ue_ana.C. Tower energies from the TowerDumpTree friend; HIJING energy of a
// tower = E (MB) or E - PYTHIA share (jets, emb_tower_e_emb).
//
// q-vectors (complex, q = |q2| e^{2 i Psi}), energy-weighted, all three layers unless stated:
//   tower      benchmark: HIJING energy of all good towers, plain sums  q = sum h e^{2 i phi} / sum h
//   towerL<l>  the same per layer
//   iter       the method: iter_v2_calo e^{2 i iter_psi2_calo} (2nd-iteration strips, calo plane)
//   cf         the method: cf_q2x[3] + i cf_q2y[3] (CaloFlow ALL, internal rejection)
//   cfnorej    CaloFlow without rejection
//   iternom    the applied nominal modulation: iter2_bkg_v2 e^{2 i Psi_sEPD}
//   iter_rec   validation: plain sums of the full tower E over the iterative flow strips (no seed strip +-4)
//   iter_hij   the same strips, HIJING energy only           -> the exclusion effect alone (iterative)
//   cf_rec     validation: CaloFlow ring fits (harmonics 1-4, ring used if >= 50 % of its towers remain) of the full
//              tower E with the CaloFlow mask (dR < 0.4 of the internal regions, corrected eta)
//   cf_hij     the same fits of the HIJING energy only      -> the exclusion effect alone (CaloFlow)
// Excluded area A = masked fraction of the good towers (iterative flow strips; CaloFlow cones).
//
// Output (centrality 20 bins, area 20 bins in [0, 1]):
//   h2_tv2_<b>          TH2D (v2 wrt Psi2^RP, centrality), b = tower, towerL0-2 (the benchmark distributions)
//   h2_tres_<m>         TH2D (v2_m(Psi2^RP) - v2_tower(Psi2^RP), centrality), m = iter, cf, cfnorej, iternom, cfL0-2
//                       (cfL<l> vs towerL<l>), iter_hij, cf_hij
//   h2_dq_<m>           TH2D (|q_m - q_tower|, centrality): the error of the full modulation vector
//   p2_dq_<m>           TProfile2D (A, centrality): <|q_m - q_tower|>          m = iter, cf, iter_hij, cf_hij, iternom
//   p2_dmag_<m>         TProfile2D (A, centrality): <|q_m| - |q_tower|>        (autocorrelation / exclusion bias)
//   p2_cos_<m>          TProfile2D (A, centrality): <cos 2(Psi_m - Psi_tower)>
//   p2_cosrp_<m>        TProfile2D (A, centrality): <cos 2(Psi_m - Psi2^RP)>   (m also = tower)
//   h2_area_<f>         TH2D (A, centrality), f = iter, cf
//   h2_valid_<f>        TH2D (|q_rec - q_method|, centrality): validation of the recomputed masks/fits
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile2D.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

namespace flowtow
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
  // solve the n x n system m x = v in place (Gauss-Jordan with partial pivoting); false if singular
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
  // CaloFlow-style q2 of the energies e (NaN = bad) with a mask: per ring a least-squares fit of a + sum_{n=1..4}
  // (c_n cos n phi + s_n sin n phi) over the good unmasked towers (ring used if >= 50 % of its 64 towers remain),
  // combined as q2 = sum N c2 / 2 / sum N a, N = 64. Rings of all three layers.
  cplx cf_q2(const float *e, const unsigned char *mask, const float *gphi)
  {
    const int nh = 4, np = (2 * nh) + 1;
    double d = 0;
    cplx x = 0;
    std::vector<double> m(np * np), v(np), f(np);
    for (int l = 0; l < kL; ++l)
    {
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
        x += cplx(kP * v[3] / 2, kP * v[4] / 2);  // c2, s2
      }
    }
    return d != 0 ? x / d : cplx(NAN, NAN);
  }
}  // namespace flowtow

void flowtow_ana(const char *compdir, const char *dumpdir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using namespace flowtow;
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
      std::cout << "flowtow_ana: no cross section for " << smp << " in " << xsecfile << std::endl;
      return;
    }
  }

  TFile fout(outfile, "RECREATE");
  const int nc = 20;
  std::map<std::string, TH2D *> h2;
  std::map<std::string, TProfile2D *> p2;
  auto mk2 = [&](const std::string &n, const char *t, int nx, double x0, double x1) { h2[n] = new TH2D(n.c_str(), t, nx, x0, x1, nc, 0, 100); };
  auto mkp = [&](const std::string &n, const char *t) { p2[n] = new TProfile2D(n.c_str(), t, 20, 0, 1, nc, 0, 100); };
  for (const char *b : {"tower", "towerL0", "towerL1", "towerL2"})
  {
    mk2(Form("h2_tv2_%s", b), Form("%s;v_{2} wrt #Psi_{2}^{RP};centrality (%%)", b), 600, -1.5, 1.5);
  }
  const std::vector<std::string> resm = {"iter", "cf", "cfnorej", "iternom", "cfL0", "cfL1", "cfL2", "iter_hij", "cf_hij"};
  for (const auto &m : resm)
  {
    mk2("h2_tres_" + m, Form("%s;v_{2}(#Psi_{2}^{RP}) - v_{2}^{tower}(#Psi_{2}^{RP});centrality (%%)", m.c_str()), 800, -1, 1);
  }
  const std::vector<std::string> qm = {"iter", "cf", "cfnorej", "iternom", "iter_hij", "cf_hij"};
  for (const auto &m : qm)
  {
    mk2("h2_dq_" + m, Form("%s;|q_{2} - q_{2}^{tower}|;centrality (%%)", m.c_str()), 500, 0, 1);
    mk2("h2_dmag_" + m, Form("%s;|q_{2}| - |q_{2}^{tower}|;centrality (%%)", m.c_str()), 800, -1, 1);
    mkp("p2_dq_" + m, Form("%s: <|q_{2} - q_{2}^{tower}|>;excluded area;centrality (%%)", m.c_str()));
    mkp("p2_dmag_" + m, Form("%s: <|q_{2}| - |q_{2}^{tower}|>;excluded area;centrality (%%)", m.c_str()));
    mkp("p2_cos_" + m, Form("%s: <cos 2(#Psi - #Psi^{tower})>;excluded area;centrality (%%)", m.c_str()));
    mkp("p2_cosrp_" + m, Form("%s: <cos 2(#Psi - #Psi_{2}^{RP})>;excluded area;centrality (%%)", m.c_str()));
  }
  mkp("p2_cosrp_tower", "tower: <cos 2(#Psi^{tower} - #Psi_{2}^{RP})>;excluded area;centrality (%)");
  for (const char *f : {"iter", "cf"})
  {
    mk2(Form("h2_area_%s", f), Form("%s flow mask;excluded area;centrality (%%)", f), 100, 0, 1);
    mk2(Form("h2_valid_%s", f), Form("%s;|q_{2}^{recomputed} - q_{2}^{method}|;centrality (%%)", f), 500, 0, 0.5);
  }
  auto *h_events = new TH1D("h_events", "events;;", 5, 0, 5);

  int evt = 0, is_minbias = 0, devt = 0;
  float zvtx = 0, dzvtx = 0, centile = 0, psi_rp[6]{}, sepd_psi2[3]{};
  float te[kNT];
  float iter_v2_calo = 0, iter_psi2_calo = 0, b2v2 = 0;
  int iter_failure = 0, b2fail = 0, cffail = 0, nrfail = 0;
  float cfqx[4]{}, cfqy[4]{}, nrqx[4]{}, nrqy[4]{};
  std::vector<float> *tpt = nullptr, *teta = nullptr, *i2eta = nullptr, *ceta = nullptr, *cphi = nullptr;
  std::vector<int> *csrc = nullptr, *et_layer = nullptr, *et_ieta = nullptr, *et_iphi = nullptr;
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
    conn("sepd_psi2", sepd_psi2);
    conn("iter_v2_calo", &iter_v2_calo);
    conn("iter_psi2_calo", &iter_psi2_calo);
    conn("iter_failure", &iter_failure);
    conn("iter2_bkg_v2", &b2v2);
    conn("iter2_bkg_failure", &b2fail);
    conn("cf_q2x", cfqx);
    conn("cf_q2y", cfqy);
    conn("cf_failure", &cffail);
    conn("cfnorej_q2x", nrqx);
    conn("cfnorej_q2y", nrqy);
    conn("cfnorej_failure", &nrfail);
    conn("iter2_eta", &i2eta);
    conn("cf_reg_eta", &ceta);
    conn("cf_reg_phi", &cphi);
    conn("cf_reg_src", &csrc);
    static std::vector<float> empty_pt, empty_eta;
    tpt = &empty_pt;
    teta = &empty_eta;
    if (!is_mb)
    {
      tpt = teta = nullptr;
      conn("tjet04_pt", &tpt);
      conn("tjet04_eta", &teta);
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
      h_events->Fill(2, w);
      d->GetEntry(i);
      if (devt != evt || !std::isfinite(centile))
      {
        continue;
      }
      h_events->Fill(3, w);
      const float cent = 100 * centile;
      const cplx rp = std::polar(1.0, 2.0 * psi_rp[1]);

      // HIJING energy per tower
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
      // benchmark q, all layers and per layer
      cplx qs[kL + 1]{};
      double ss[kL + 1]{};
      for (int x = 0; x < kNT; ++x)
      {
        if (!std::isfinite(hij[x]))
        {
          continue;
        }
        const int l = x / (kE * kP), ip = x % kP;
        const cplx ph = std::polar(1.0, 2.0 * gphi[(l * kP) + ip]);
        qs[l] += static_cast<double>(hij[x]) * ph;
        ss[l] += hij[x];
        qs[kL] += static_cast<double>(hij[x]) * ph;
        ss[kL] += hij[x];
      }
      cplx qt[kL + 1];
      for (int l = 0; l <= kL; ++l)
      {
        qt[l] = ss[l] != 0 ? qs[l] / ss[l] : cplx(NAN, NAN);
      }
      if (!std::isfinite(qt[kL].real()))
      {
        continue;
      }
      auto v2rp = [&](cplx q) { return (q * std::conj(rp)).real(); };  // |q| cos 2(Psi - Psi_RP)
      h2["h2_tv2_tower"]->Fill(v2rp(qt[kL]), cent, w);
      for (int l = 0; l < kL; ++l)
      {
        if (std::isfinite(qt[l].real()))
        {
          h2[Form("h2_tv2_towerL%d", l)]->Fill(v2rp(qt[l]), cent, w);
        }
      }

      // masks: iterative flow strips, CaloFlow cones
      static unsigned char mIter[kNT], mCf[kNT];
      std::fill(std::begin(mIter), std::end(mIter), 0);
      std::fill(std::begin(mCf), std::end(mCf), 0);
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
            std::fill(mIter + (l * kE * kP) + (ie * kP), mIter + (l * kE * kP) + ((ie + 1) * kP), 1);
          }
        }
      }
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
            const float r = grad[l];
            const float etac = std::asinh(((std::sinh(geta[(l * kE) + ie]) * r) - dzvtx) / r);
            const float de = etac - (*ceta)[q];
            if (std::abs(de) >= 0.4F)
            {
              continue;
            }
            for (int ip = 0; ip < kP; ++ip)
            {
              const float dp = dphi(gphi[(l * kP) + ip], (*cphi)[q]);
              if ((de * de) + (dp * dp) < 0.16F)
              {
                mCf[(l * kE * kP) + (ie * kP) + ip] = 1;
              }
            }
          }
        }
      }
      // areas and plain-sum q over the iterative strips
      double ngood = 0, nIter = 0, nCf = 0;
      cplx qRecI = 0, qHijI = 0;
      double sRecI = 0, sHijI = 0;
      for (int x = 0; x < kNT; ++x)
      {
        if (!std::isfinite(te[x]))
        {
          continue;
        }
        ngood += 1;
        nIter += mIter[x];
        nCf += mCf[x];
        if (mIter[x])
        {
          continue;
        }
        const int l = x / (kE * kP), ip = x % kP;
        const cplx ph = std::polar(1.0, 2.0 * gphi[kP + ip]);  // DetermineTowerBackground uses the IHCal-grid phi
        (void) l;
        qRecI += static_cast<double>(te[x]) * ph;
        sRecI += te[x];
        qHijI += static_cast<double>(hij[x]) * ph;
        sHijI += hij[x];
      }
      const double aIter = ngood > 0 ? nIter / ngood : 0, aCf = ngood > 0 ? nCf / ngood : 0;
      h2["h2_area_iter"]->Fill(aIter, cent, w);
      h2["h2_area_cf"]->Fill(aCf, cent, w);
      const cplx nanq(NAN, NAN);
      const cplx qIterRec = sRecI != 0 ? qRecI / sRecI : nanq, qIterHij = sHijI != 0 ? qHijI / sHijI : nanq;
      const cplx qCfRec = cf_q2(te, mCf, gphi), qCfHij = cf_q2(hij, mCf, gphi);

      // method q-vectors
      const cplx qIter = iter_failure ? nanq : std::polar(static_cast<double>(iter_v2_calo), 2.0 * iter_psi2_calo);
      const cplx qCf = cffail ? nanq : cplx(cfqx[3], cfqy[3]);
      const cplx qNr = nrfail ? nanq : cplx(nrqx[3], nrqy[3]);
      const cplx qNom = (b2fail || !std::isfinite(sepd_psi2[2])) ? nanq : std::polar(static_cast<double>(b2v2), 2.0 * sepd_psi2[2]);
      if (std::isfinite(qIter.real()) && std::isfinite(qIterRec.real()))
      {
        h2["h2_valid_iter"]->Fill(std::abs(qIterRec - qIter), cent, w);
      }
      if (std::isfinite(qCf.real()) && std::isfinite(qCfRec.real()))
      {
        h2["h2_valid_cf"]->Fill(std::abs(qCfRec - qCf), cent, w);
      }

      // residuals and vector comparisons
      struct Q
      {
        const char *name;
        cplx q;
        double area;
      };
      const std::vector<Q> qv = {{"iter", qIter, aIter}, {"cf", qCf, aCf}, {"cfnorej", qNr, 0}, {"iternom", qNom, aIter}, {"iter_hij", qIterHij, aIter}, {"cf_hij", qCfHij, aCf}};
      const double tpsi = std::arg(qt[kL]);  // 2 Psi_tower
      for (const auto &q : qv)
      {
        if (!std::isfinite(q.q.real()) || !std::isfinite(q.q.imag()))
        {
          continue;
        }
        const std::string n = q.name;
        h2["h2_tres_" + n]->Fill(v2rp(q.q) - v2rp(qt[kL]), cent, w);
        h2["h2_dq_" + n]->Fill(std::abs(q.q - qt[kL]), cent, w);
        h2["h2_dmag_" + n]->Fill(std::abs(q.q) - std::abs(qt[kL]), cent, w);
        p2["p2_dq_" + n]->Fill(q.area, cent, std::abs(q.q - qt[kL]), w);
        p2["p2_dmag_" + n]->Fill(q.area, cent, std::abs(q.q) - std::abs(qt[kL]), w);
        if (std::abs(q.q) > 0)
        {
          p2["p2_cos_" + n]->Fill(q.area, cent, std::cos(std::arg(q.q) - tpsi), w);
          p2["p2_cosrp_" + n]->Fill(q.area, cent, std::cos(std::arg(q.q) - (2.0 * psi_rp[1])), w);
        }
      }
      p2["p2_cosrp_tower"]->Fill(aCf, cent, std::cos(tpsi - (2.0 * psi_rp[1])), w);
      // CaloFlow per layer vs the layer benchmark (only v2 wrt RP is stored per slot: q from cf_q2x/y[l])
      for (int l = 0; l < kL; ++l)
      {
        if (!cffail && std::isfinite(cfqx[l]) && std::isfinite(qt[l].real()))
        {
          h2[Form("h2_tres_cfL%d", l)]->Fill(v2rp(cplx(cfqx[l], cfqy[l])) - v2rp(qt[l]), cent, w);
        }
      }
    }
    delete fd;
  }
  fout.Write();
  std::cout << "flowtow_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ", " << h_events->GetBinContent(4) << " (weighted) events" << std::endl;
}
