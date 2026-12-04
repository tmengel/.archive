// Flow modulation with the sEPD plane vs the calorimeter planes, against the HIJING tower-energy benchmark.
//
//   root -l -b -q 'sepd_ana.C+("<UECompTree dir>", "<TowerDumpTree dir>", "<sample>", first, nseg, "<xsec.txt>", "<out.root>")'
//
// Selection, stitching windows, weights and the benchmark q_t = sum h e^{2 i phi} / sum h (HIJING tower energy) as
// flowtow_ana.C. A method applies the modulation 1 + 2 Re(q_app e^{-2 i phi}); its error vs the benchmark, RMS over phi,
// is sqrt(2) |q_app - q_t|.
//
// sEPD plane (Psi_E = sepd_psi2[2], N+S), e = e^{2 i Psi_E}, proj = Re(q_t e*) (the benchmark along the sEPD plane):
// with an amplitude a per event, |a e - q_t|^2 = a^2 - 2 a proj + |q_t|^2, so the moments below give the error of
// any amplitude choice in the plotting step:
//   o = observed v2 wrt Psi_E: o0 = iter2_bkg_v2 (nominal, as applied), o1 = iter_v2_sepd (2nd-iteration strips),
//       o2 = cf_v2_sepd[3] (CaloFlow ALL)
//   a = c * o (c = 1: raw, c = 1/R: resolution corrected) or a = const (best constant: <proj>)
// Calorimeter planes: |q_m - q_t|^2 directly, m = iter (iter_v2_calo, iter_psi2_calo), cf (cf_q2x/y[3]).
//
// Output, TProfile (centrality, 20 bins) and TProfile2D (excluded area A, centrality) of:
//   proj, qt2 (|q_t|^2), o<k>, o<k>sq, o<k>proj (o_k * proj), dq2_iter, dq2_cf (|q_m - q_t|^2),
//   cosE (cos 2(Psi_E - Psi2^RP), the sEPD resolution), cosEt (cos 2(Psi_E - Psi_tower)), v2rp_t (benchmark v2 wrt Psi2^RP)
//   p1_<q> vs centrality; p2_<q>_iter / p2_<q>_cf vs the iterative / CaloFlow flow-excluded area
#include <TFile.h>
#include <TH1D.h>
#include <TProfile.h>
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

void sepd_ana(const char *compdir, const char *dumpdir, const char *sample, int first, int nseg, const char *xsecfile, const char *outfile)
{
  using cplx = std::complex<double>;
  constexpr int kL = 3, kE = 24, kP = 64, kNT = kL * kE * kP;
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
      std::cout << "sepd_ana: no cross section for " << smp << " in " << xsecfile << std::endl;
      return;
    }
  }

  TFile fout(outfile, "RECREATE");
  const std::vector<std::string> qn = {"proj", "qt2", "o0", "o0sq", "o0proj", "o1", "o1sq", "o1proj", "o2", "o2sq", "o2proj", "dq2_iter", "dq2_cf", "cosE", "cosEt", "v2rp_t"};
  std::map<std::string, TProfile *> p1;
  std::map<std::string, TProfile2D *> p2i, p2c;
  for (const auto &q : qn)
  {
    p1[q] = new TProfile(("p1_" + q).c_str(), (q + ";centrality (%)").c_str(), 20, 0, 100);
    p2i[q] = new TProfile2D(("p2_" + q + "_iter").c_str(), (q + ";iterative flow-excluded area;centrality (%)").c_str(), 20, 0, 1, 20, 0, 100);
    p2c[q] = new TProfile2D(("p2_" + q + "_cf").c_str(), (q + ";CaloFlow flow-excluded area;centrality (%)").c_str(), 20, 0, 1, 20, 0, 100);
  }
  auto *h_events = new TH1D("h_events", "events;;", 5, 0, 5);

  int evt = 0, is_minbias = 0, devt = 0;
  float zvtx = 0, dzvtx = 0, centile = 0, psi_rp[6]{}, sepd_psi2[3]{};
  float te[kNT];
  float iter_v2_calo = 0, iter_psi2_calo = 0, iter_v2_sepd = 0, b2v2 = 0;
  int iter_failure = 0, b2fail = 0, cffail = 0;
  float cfqx[4]{}, cfqy[4]{}, cfv2sepd[4]{};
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
    conn("iter_v2_sepd", &iter_v2_sepd);
    conn("iter_failure", &iter_failure);
    conn("iter2_bkg_v2", &b2v2);
    conn("iter2_bkg_failure", &b2fail);
    conn("cf_q2x", cfqx);
    conn("cf_q2y", cfqy);
    conn("cf_v2_sepd", cfv2sepd);
    conn("cf_failure", &cffail);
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
      d->GetEntry(i);
      // events where every estimator exists, so all are compared on the same sample
      if (devt != evt || !std::isfinite(centile) || !std::isfinite(sepd_psi2[2]) || iter_failure || b2fail || cffail)
      {
        continue;
      }
      h_events->Fill(3, w);
      const float cent = 100 * centile;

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
      cplx qs = 0;
      double ss = 0;
      for (int x = 0; x < kNT; ++x)
      {
        if (std::isfinite(hij[x]))
        {
          const int l = x / (kE * kP), ip = x % kP;
          qs += static_cast<double>(hij[x]) * std::polar(1.0, 2.0 * gphi[(l * kP) + ip]);
          ss += hij[x];
        }
      }
      if (ss == 0)
      {
        continue;
      }
      const cplx qt = qs / ss;

      // flow-excluded areas (as flowtow_ana.C)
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
            const float de = std::asinh(((std::sinh(geta[(l * kE) + ie]) * r) - dzvtx) / r) - (*ceta)[q];
            if (std::abs(de) >= 0.4F)
            {
              continue;
            }
            for (int ip = 0; ip < kP; ++ip)
            {
              float dp = gphi[(l * kP) + ip] - (*cphi)[q];
              while (dp > M_PI)
              {
                dp -= 2 * M_PI;
              }
              while (dp <= -M_PI)
              {
                dp += 2 * M_PI;
              }
              if ((de * de) + (dp * dp) < 0.16F)
              {
                mCf[(l * kE * kP) + (ie * kP) + ip] = 1;
              }
            }
          }
        }
      }
      double ng = 0, ni = 0, nc = 0;
      for (int x = 0; x < kNT; ++x)
      {
        if (std::isfinite(te[x]))
        {
          ng += 1;
          ni += mIter[x];
          nc += mCf[x];
        }
      }
      const double aI = ng > 0 ? ni / ng : 0, aC = ng > 0 ? nc / ng : 0;

      const cplx e = std::polar(1.0, 2.0 * sepd_psi2[2]);
      const double proj = (qt * std::conj(e)).real();
      const double o[3] = {b2v2, iter_v2_sepd, cfv2sepd[3]};
      const cplx qIter = std::polar(static_cast<double>(iter_v2_calo), 2.0 * iter_psi2_calo);
      const cplx qCf(cfqx[3], cfqy[3]);
      std::map<std::string, double> v = {{"proj", proj},
                                         {"qt2", std::norm(qt)},
                                         {"dq2_iter", std::norm(qIter - qt)},
                                         {"dq2_cf", std::norm(qCf - qt)},
                                         {"cosE", std::cos(2.0 * (sepd_psi2[2] - psi_rp[1]))},
                                         {"cosEt", std::cos((2.0 * sepd_psi2[2]) - std::arg(qt))},
                                         {"v2rp_t", (qt * std::conj(std::polar(1.0, 2.0 * psi_rp[1]))).real()}};
      for (int k = 0; k < 3; ++k)
      {
        v[Form("o%d", k)] = o[k];
        v[Form("o%dsq", k)] = o[k] * o[k];
        v[Form("o%dproj", k)] = o[k] * proj;
      }
      for (const auto &[name, val] : v)
      {
        if (!std::isfinite(val))
        {
          continue;
        }
        p1[name]->Fill(cent, val, w);
        p2i[name]->Fill(aI, cent, val, w);
        p2c[name]->Fill(aC, cent, val, w);
      }
    }
    delete fd;
  }
  fout.Write();
  std::cout << "sepd_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ", " << h_events->GetBinContent(4) << " (weighted) events" << std::endl;
}
