// EMCal-only flow vectors from the native EMCal towers (96 x 256, DST_CALO_CLUSTER TOWERINFO_CALIB_CEMC) vs the retowered
// EMCal (24 x 64, TowerDumpTree layer 0), scored like uesub_ana.C with the TRUE pedestal.
//
//   root -l -b -q 'emcnat_ana.C+("<sample>", first, nseg, "<out.root>")'      sample = mb or jet20 (no stitching weights)
//
// Native tower phi: the retowered tower j covers native iphi 4 j + o ... 4 j + o + 3; the offset o is found per job from
// the event-by-event phi projections (sum over eta) of native vs retowered energies; native phi = phi_ret(j) +
// (iphi - o - 4 j - 1.5) 2 pi / 256. Native eta (for the cone masks only): uniform 96 bins in |eta| < 1.1, corrected
// for the vertex at the EMCal radius.
// Flows (q_n, n = 1-4, applied to all three layers, true pedestal): none, oracle4 (HIJING tower q of all layers),
//   ret_all / ret_all4     retowered EMCal, plain sums, v2 / n = 1-4
//   nat_all / nat_all4     native EMCal, plain sums over the good native towers
//   ret_cone2 / ret_cone24 retowered EMCal ring fits (24 rings), 0.2 cones on the 2nd-iteration seeds masked
//   nat_cone2 / nat_cone24 native EMCal ring fits (96 rings), native towers within 0.2 of the seeds masked
// Output: h2_rc_<f>, h2_jc_<f> (err, centrality) as in uesub_ana.C; p1_dq<n> TProfile (centrality) of
// |q_n^nat - q_n^ret| (plain sums) and p1_q<n>ret (|q_n^ret|); h_offset (chosen offsets); h_match (relative mismatch of
// the phi projections at the chosen offset).
R__LOAD_LIBRARY(libcalo_io.so)
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TString.h>
#include <TTree.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdio>
#include <iostream>
#include <map>
#include <string>
#include <vector>

namespace emcnat
{
  using cplx = std::complex<double>;
  using QN = std::array<cplx, 5>;
  constexpr int kL = 3, kE = 24, kP = 64, kNT = kL * kE * kP;
  constexpr int kNE = 96, kNP = 256;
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
  // ring fits (harmonics 1-4) over rings of nphi towers: e[ring * nphi + iphi], phi[iphi]; ring used if >= 50 % remain
  QN fit_rings(const std::vector<float> &e, const std::vector<unsigned char> &mask, const std::vector<double> &phi, int nring, int nphi)
  {
    const int nh = 4, np = (2 * nh) + 1;
    double d = 0;
    QN x{};
    std::vector<double> m(np * np), v(np), f(np);
    std::vector<std::array<double, 9>> basis(nphi);
    for (int ip = 0; ip < nphi; ++ip)
    {
      basis[ip][0] = 1;
      for (int n = 1; n <= nh; ++n)
      {
        basis[ip][(2 * n) - 1] = std::cos(n * phi[ip]);
        basis[ip][2 * n] = std::sin(n * phi[ip]);
      }
    }
    for (int r = 0; r < nring; ++r)
    {
      std::fill(m.begin(), m.end(), 0);
      std::fill(v.begin(), v.end(), 0);
      int nused = 0;
      for (int ip = 0; ip < nphi; ++ip)
      {
        const int t = (r * nphi) + ip;
        if (!std::isfinite(e[t]) || mask[t])
        {
          continue;
        }
        ++nused;
        const auto &bb = basis[ip];
        for (int a = 0; a < np; ++a)
        {
          v[a] += bb[a] * e[t];
          for (int b = a; b < np; ++b)
          {
            m[(a * np) + b] += bb[a] * bb[b];
          }
        }
      }
      if (nused < nphi / 2)
      {
        continue;
      }
      for (int a = 0; a < np; ++a)
      {
        for (int b = 0; b < a; ++b)
        {
          m[(a * np) + b] = m[(b * np) + a];
        }
      }
      if (!solve(m, v, np))
      {
        continue;
      }
      d += nphi * v[0];
      for (int n = 1; n <= nh; ++n)
      {
        x[n] += cplx(nphi * v[(2 * n) - 1] / 2, nphi * v[2 * n] / 2);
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
}  // namespace emcnat

void emcnat_ana(const char *sample, int first, int nseg, const char *outfile)
{
  using namespace emcnat;
  const std::string smp = sample;
  const bool is_mb = (smp == "mb");
  const std::string T = "/sphenix/tg/tg01/jets/tmengel/ppg14";
  const std::string dstdir = is_mb ? "/sphenix/lustre01/sphnxpro/mdc2/shijing_hepmc/fm_0_20/nopileup/calocluster/run0031"
                                   : "/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal/embed_auau_nopileup/calocluster/0_20fm/run0031/jet20";
  const std::string dstfmt = is_mb ? "DST_CALO_CLUSTER_sHijing_0_20fm-0000000031-%06d.root" : "DST_CALO_CLUSTER_pythia8_Jet20_sHijing_0_20fm-0000000031-%06d.root";

  const std::vector<std::string> kFlow = {"none", "oracle4", "ret_all", "ret_all4", "nat_all", "nat_all4", "ret_cone2", "ret_cone24", "nat_cone2", "nat_cone24"};
  TFile fout(outfile, "RECREATE");
  std::map<std::string, TH2D *> hRc, hJc;
  for (const auto &f : kFlow)
  {
    hRc[f] = new TH2D(("h2_rc_" + f).c_str(), (f + ";random-cone error (GeV);centrality (%)").c_str(), 800, -40, 40, 20, 0, 100);
    hJc[f] = new TH2D(("h2_jc_" + f).c_str(), (f + ";jet-cone error (GeV);centrality (%)").c_str(), 800, -40, 40, 20, 0, 100);
  }
  TProfile *pDq[5], *pQ[5];
  for (int n = 1; n <= 4; ++n)
  {
    pDq[n] = new TProfile(Form("p1_dq%d", n), Form("|q_{%d}^{native} - q_{%d}^{retowered}|;centrality (%%)", n, n), 20, 0, 100);
    pQ[n] = new TProfile(Form("p1_q%dret", n), Form("|q_{%d}^{retowered}|;centrality (%%)", n), 20, 0, 100);
  }
  auto *hOff = new TH1D("h_offset", "native phi offset;offset;segments", 9, -4.5, 4.5);
  auto *hMatch = new TH1D("h_match", "phi-projection mismatch at the chosen offset;rms / mean;events", 200, 0, 0.2);
  auto *h_events = new TH1D("h_events", "events;;", 4, 0, 4);

  float geta[kL * kE], gphi[kL * kP], grad[kL];
  bool have_geo = false;
  for (int s = first; s < first + nseg; ++s)
  {
    TFile fc(Form("%s/uecomp/v001_10092026/%s/TREE_UECOMP_%s-%05d.root", T.c_str(), sample, sample, s));
    auto *t = dynamic_cast<TTree *>(fc.Get("T"));
    TFile *fd = t ? TFile::Open(Form("%s/towerdump/v001_10092026/%s/TREE_TOWERDUMP_%s-%05d.root", T.c_str(), sample, sample, s)) : nullptr;
    TTree *d = fd && !fd->IsZombie() ? dynamic_cast<TTree *>(fd->Get("T")) : nullptr;
    TFile *fk = d ? TFile::Open(Form("%s/uecone/v001_10092026/%s/TREE_UECONE_%s-%05d.root", T.c_str(), sample, sample, s)) : nullptr;
    TTree *k = fk && !fk->IsZombie() ? dynamic_cast<TTree *>(fk->Get("T")) : nullptr;
    TFile *fn = k ? TFile::Open((dstdir + "/" + Form(dstfmt.c_str(), s)).c_str()) : nullptr;
    TTree *nt = fn && !fn->IsZombie() ? dynamic_cast<TTree *>(fn->Get("T")) : nullptr;
    if (!t || !d || !k || !nt || d->GetEntries() != t->GetEntries() || k->GetEntries() != t->GetEntries() || nt->GetEntries() != t->GetEntries())
    {
      std::cout << "segment " << s << ": inputs missing or entry counts differ, skipped" << std::endl;
      delete fn;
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
    int evt = 0, devt = 0, cevt = 0, is_minbias = 0;
    float zvtx = 0, dzvtx = 0, centile = 0, rc_eta[5]{}, rc_phi[5]{}, te[kNT];
    std::vector<float> *i2eta = nullptr, *i2phi = nullptr, *tpt = nullptr, *teta = nullptr, *tphi = nullptr, *et_emb = nullptr;
    std::vector<int> *et_layer = nullptr, *et_ieta = nullptr, *et_iphi = nullptr;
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
    conn("iter2_eta", &i2eta);
    conn("iter2_phi", &i2phi);
    static std::vector<float> e0, e1, e2;
    tpt = &e0;
    teta = &e1;
    tphi = &e2;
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
    TowerInfoContainer *cemc = nullptr;
    nt->SetBranchStatus("*", false);
    nt->SetBranchStatus("DST#CEMC#TOWERINFO_CALIB_CEMC*", true);
    nt->SetBranchAddress("DST#CEMC#TOWERINFO_CALIB_CEMC", &cemc);

    // native energies of an event into a 96 x 256 array (NaN = bad)
    std::vector<float> nat(kNE * kNP);
    auto read_native = [&](Long64_t i)
    {
      nt->GetEntry(i);
      std::fill(nat.begin(), nat.end(), NAN);
      for (unsigned int ch = 0; ch < cemc->size(); ++ch)
      {
        const unsigned int key = cemc->encode_key(ch);
        const int ie = cemc->getTowerEtaBin(key), ip = cemc->getTowerPhiBin(key);
        auto *tw = cemc->get_tower_at_channel(ch);
        if (ie < 0 || ie >= kNE || ip < 0 || ip >= kNP || !tw || !tw->get_isGood() || !std::isfinite(tw->get_energy()))
        {
          continue;
        }
        nat[(ie * kNP) + ip] = tw->get_energy();
      }
    };
    // native phi offset from the first selected events of the segment: phi projections, native vs retowered
    int offset = 0;
    {
      double best = 1e30;
      for (int o = -4; o <= 4; ++o)
      {
        double chi = 0;
        for (Long64_t i = 0; i < std::min<Long64_t>(20, t->GetEntries()); ++i)
        {
          read_native(i);
          d->GetEntry(i);
          std::vector<double> pn(kP, 0), pr(kP, 0);
          for (int ie = 0; ie < kNE; ++ie)
          {
            for (int ip = 0; ip < kNP; ++ip)
            {
              const float v = nat[(ie * kNP) + ip];
              if (std::isfinite(v))
              {
                pn[(((ip - o) % kNP + kNP) % kNP) / 4] += v;
              }
            }
          }
          for (int ie = 0; ie < kE; ++ie)
          {
            for (int ip = 0; ip < kP; ++ip)
            {
              const float v = te[(ie * kP) + ip];
              if (std::isfinite(v))
              {
                pr[ip] += v;
              }
            }
          }
          for (int j = 0; j < kP; ++j)
          {
            chi += (pn[j] - pr[j]) * (pn[j] - pr[j]);
          }
        }
        if (chi < best)
        {
          best = chi;
          offset = o;
        }
      }
      hOff->Fill(offset);
    }
    std::vector<double> natphi(kNP);
    for (int ip = 0; ip < kNP; ++ip)
    {
      const int u = ((ip - offset) % kNP + kNP) % kNP;
      const int j = u / 4;
      natphi[ip] = gphi[j] + ((u - (4 * j)) - 1.5) * (2 * M_PI / kNP);
    }
    std::vector<double> retphi(gphi, gphi + kP);

    for (Long64_t i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      h_events->Fill(0);
      if (is_minbias != 1 || !(std::abs(zvtx) < 60) || !std::isfinite(centile))
      {
        continue;
      }
      d->GetEntry(i);
      k->GetEntry(i);
      if (devt != evt || cevt != evt)
      {
        continue;
      }
      read_native(i);
      h_events->Fill(1);
      const float cent = 100 * centile;
      // phi-projection check
      {
        std::vector<double> pn(kP, 0), pr(kP, 0);
        double sum = 0;
        for (int ie = 0; ie < kNE; ++ie)
        {
          for (int ip = 0; ip < kNP; ++ip)
          {
            const float v = nat[(ie * kNP) + ip];
            if (std::isfinite(v))
            {
              pn[(((ip - offset) % kNP + kNP) % kNP) / 4] += v;
            }
          }
        }
        for (int x = 0; x < kE * kP; ++x)
        {
          if (std::isfinite(te[x]))
          {
            pr[x % kP] += te[x];
            sum += te[x];
          }
        }
        double r2 = 0;
        for (int j = 0; j < kP; ++j)
        {
          r2 += (pn[j] - pr[j]) * (pn[j] - pr[j]);
        }
        if (sum > 0)
        {
          hMatch->Fill(std::sqrt(r2 / kP) / (sum / kP));
        }
      }
      // event geometry and HIJING energy (all layers, retowered grid)
      float etac[kL * kE], icosh[kL * kE];
      for (int l = 0; l < kL; ++l)
      {
        for (int ie = 0; ie < kE; ++ie)
        {
          const float r = grad[l];
          etac[(l * kE) + ie] = std::asinh(((std::sinh(geta[(l * kE) + ie]) * r) - dzvtx) / r);
          icosh[(l * kE) + ie] = 1.F / std::cosh(etac[(l * kE) + ie]);
        }
      }
      std::vector<float> hij(te, te + kNT);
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
      std::vector<double> ptrue(kL * kE, 0);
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
      }
      // flow vectors
      QN qTow{}, qRet{}, qNat{};
      double sTow = 0, sRet = 0, sNat = 0;
      for (int x = 0; x < kNT; ++x)
      {
        if (!std::isfinite(hij[x]))
        {
          continue;
        }
        const int l = x / (kE * kP), ip = x % kP;
        for (int n = 1; n <= 4; ++n)
        {
          qTow[n] += static_cast<double>(hij[x]) * std::polar(1.0, n * static_cast<double>(gphi[(l * kP) + ip]));
          if (l == 0)
          {
            qRet[n] += static_cast<double>(te[x]) * std::polar(1.0, n * retphi[ip]);
          }
        }
        sTow += hij[x];
        if (l == 0)
        {
          sRet += te[x];
        }
      }
      for (int ie = 0; ie < kNE; ++ie)
      {
        for (int ip = 0; ip < kNP; ++ip)
        {
          const float v = nat[(ie * kNP) + ip];
          if (!std::isfinite(v))
          {
            continue;
          }
          for (int n = 1; n <= 4; ++n)
          {
            qNat[n] += static_cast<double>(v) * std::polar(1.0, n * natphi[ip]);
          }
          sNat += v;
        }
      }
      if (sTow == 0 || sRet == 0 || sNat == 0)
      {
        continue;
      }
      for (int n = 1; n <= 4; ++n)
      {
        qTow[n] /= sTow;
        qRet[n] /= sRet;
        qNat[n] /= sNat;
        pDq[n]->Fill(cent, std::abs(qNat[n] - qRet[n]));
        pQ[n]->Fill(cent, std::abs(qRet[n]));
      }
      // masks: 0.2 cones on the 2nd-iteration seeds (retowered EMCal layer; native)
      std::vector<unsigned char> mRet(kE * kP, 0), mNat(kNE * kNP, 0);
      std::vector<float> natEta(kNE);
      for (int ie = 0; ie < kNE; ++ie)
      {
        const double eta = -1.1 + ((ie + 0.5) * 2.2 / kNE);
        natEta[ie] = static_cast<float>(std::asinh(((std::sinh(eta) * grad[0]) - dzvtx) / grad[0]));
      }
      for (size_t q = 0; q < i2eta->size(); ++q)
      {
        const float se = (*i2eta)[q], sp = (*i2phi)[q];
        for (int ie = 0; ie < kE; ++ie)
        {
          const float de = etac[ie] - se;
          for (int ip = 0; ip < kP; ++ip)
          {
            const float dp = dphi(gphi[ip], sp);
            if ((de * de) + (dp * dp) < 0.04F)
            {
              mRet[(ie * kP) + ip] = 1;
            }
          }
        }
        for (int ie = 0; ie < kNE; ++ie)
        {
          const float de = natEta[ie] - se;
          if (std::abs(de) >= 0.2F)
          {
            continue;
          }
          for (int ip = 0; ip < kNP; ++ip)
          {
            const float dp = dphi(static_cast<float>(natphi[ip]), sp);
            if ((de * de) + (dp * dp) < 0.04F)
            {
              mNat[(ie * kNP) + ip] = 1;
            }
          }
        }
      }
      std::vector<float> eRet(te, te + (kE * kP));
      const QN qRetC = capn(fit_rings(eRet, mRet, retphi, kE, kP));
      const QN qNatC = capn(fit_rings(nat, mNat, natphi, kNE, kNP));
      std::map<std::string, QN> flow = {{"none", QN{}},
                                        {"oracle4", qTow},
                                        {"ret_all", only2(cap(qRet[2]))},
                                        {"ret_all4", capn(qRet)},
                                        {"nat_all", only2(cap(qNat[2]))},
                                        {"nat_all4", capn(qNat)},
                                        {"ret_cone2", only2(qRetC[2])},
                                        {"ret_cone24", qRetC},
                                        {"nat_cone2", only2(qNatC[2])},
                                        {"nat_cone24", qNatC}};
      // cones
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
        double Sh = 0, A = 0;
        QN C{};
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
              const int x = (l * kE * kP) + (ie * kP) + ip;
              const float dp = dphi(gphi[(l * kP) + ip], cn.phi);
              if ((de * de) + (dp * dp) >= 0.16F || !std::isfinite(hij[x]))
              {
                continue;
              }
              const double ic = icosh[(l * kE) + ie];
              Sh += hij[x] * ic;
              const double v = ptrue[(l * kE) + ie] * ic;
              A += v;
              for (int n = 1; n <= 4; ++n)
              {
                C[n] += v * std::polar(1.0, -n * static_cast<double>(gphi[(l * kP) + ip]));
              }
            }
          }
        }
        for (const auto &f : kFlow)
        {
          double mod = 0;
          for (int n = 1; n <= 4; ++n)
          {
            mod += 2 * (flow[f][n] * C[n]).real();
          }
          (cn.jet ? hJc : hRc)[f]->Fill(Sh - A - mod, cent);
        }
      }
    }
    delete fn;
    delete fk;
    delete fd;
  }
  fout.Write();
  std::cout << "emcnat_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ", " << h_events->GetBinContent(2) << " events" << std::endl;
}
