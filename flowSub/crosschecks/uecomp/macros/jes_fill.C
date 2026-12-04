// Jet energy scale / resolution with the embedding production: truth jets matched to their PYTHIA-only reco partner
// (TREE_PYRECO of Fun4All_PyReco.C: jets on the embedded - HIJING-only towers) and to their embedded reco partners
// (raw, iterative Sub1 without flow, rho subtraction; the jstg03 JetPerf trees, rho_calib/perf/v002/emb_<sample>).
// source "rhoflow": the trees of Fun4All_RhoFlow_Sim.C (hijing_emb/rhoflow/<sample>/RHOFLOW_*.root), with the sets raw,
// sub1, sub1flow (iterative with calo flow), rhosub, rhoflow2 (rho x EMCal n = 2 modulation), rhoflow (n = 1-4).
//
//   root -l -b -q 'jes_fill.C+("<sample>", <first DST index>, <n DSTs>, "<out.root>", <weight>, <lead lo>, <lead hi>, <reco min pT>, "<source>")'
//
// DSTs are taken in the order of the sample's DST list (ls of hijing_emb/<sample>/). The two trees of a DST are joined
// on the event (MBD z_vtx, bit-identical, and the MBD N + S charge within 1e-3 as a check). Events: min. bias, |z| < 60
// cm, leading truth jet (R = 0.4, |eta| < 1.1, pT > 10, 0 if none) in [lead lo, lead hi) (the stitching window), weight
// sigma_eff / N of the sample. Truth jets: R = 0.4 (0.2), |eta| < 0.7 (0.9), pT > 10 GeV; partner = closest reco jet
// of the set with pT > reco min pT (default 5 GeV, all sets) within dR < 0.3 (0.15).
//
// Histograms (per R tag r04 / r02, centrality class c0..c4 = 0-10 / 10-30 / 30-50 / 50-80 / 0-80 %):
//   h2_resp_<set>_<R>_<c>     truth pT vs pT_reco / pT_truth, set = pyo, raw, sub1, rhosub (+ sub1flow, rhoflow2, rhoflow)
//   h_truth_<R>_<c>           truth jets; h_match_<set>_<R>_<c> truth jets with a partner (matching efficiency)
//   h2_dsub_<set>_<R>_<c>     truth pT vs (pT_set - pT_pyo) / pT_truth for sub1, rhosub, raw (both partners found):
//                             the UE residual and its fluctuation, detector response removed
//   h_lead, h_nevt            leading truth pT and event counts (bin 1 read, 2 joined, 3 selected), weighted
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <map>
#include <string>
#include <vector>

namespace jesfill
{
  float dphi(float a, float b)
  {
    float d = a - b;
    while (d > M_PI) d -= 2 * M_PI;
    while (d <= -M_PI) d += 2 * M_PI;
    return d;
  }
  unsigned int bits(float x)
  {
    unsigned int u;
    std::memcpy(&u, &x, sizeof u);
    return u;
  }
}  // namespace jesfill

void jes_fill(const char *sample, const int first, const int ndst, const char *outfile, const double weight = 1, const double lead_lo = -1, const double lead_hi = 1e9, const double reco_minpt = 5, const char *source = "perf")
{
  using namespace jesfill;
  const std::string base = "/sphenix/tg/tg01/jets/tmengel/hijing_emb";
  std::string lower = sample;
  std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
  const std::string perfdir = "/sphenix/tg/tg01/jets/tmengel/jstg03/rho_calib/perf/v002/emb_" + lower;

  // DST list of the sample, sorted
  std::vector<std::string> dsts;
  {
    void *dir = gSystem->OpenDirectory((base + "/" + sample).c_str());
    const char *e;
    while ((e = gSystem->GetDirEntry(dir)))
    {
      const std::string n = e;
      if (n.rfind("DST_EMBEDCALO_", 0) == 0 && n.size() > 5 && n.substr(n.size() - 5) == ".root") dsts.push_back(n);
    }
    gSystem->FreeDirectory(dir);
    std::sort(dsts.begin(), dsts.end());
  }

  const bool rf = std::string(source) == "rhoflow";
  TFile fout(outfile, "RECREATE");
  const std::vector<std::string> setv = rf ? std::vector<std::string>{"pyo", "raw", "sub1", "sub1flow", "rhosub", "rhoflow2", "rhoflow"} : std::vector<std::string>{"pyo", "raw", "sub1", "rhosub"};
  const int NS = static_cast<int>(setv.size());
  const int kMaxS = 7;
  const char *sets[kMaxS];
  for (int s = 0; s < NS; ++s) sets[s] = setv[s].c_str();
  const char *rtag[2] = {"r04", "r02"};
  const double rval[2] = {0.4, 0.2};
  const int ncl = 5;
  const double cl0[ncl] = {0, 10, 30, 50, 0}, cl1[ncl] = {10, 30, 50, 80, 80};
  TH2D *hResp[kMaxS][2][ncl], *hDsub[kMaxS][2][ncl];
  TH1D *hTruth[2][ncl], *hMatch[kMaxS][2][ncl];
  for (int r = 0; r < 2; ++r)
  {
    for (int c = 0; c < ncl; ++c)
    {
      hTruth[r][c] = new TH1D(Form("h_truth_%s_c%d", rtag[r], c), ";truth p_{T} (GeV);truth jets", 35, 10, 80);
      for (int s = 0; s < NS; ++s)
      {
        hResp[s][r][c] = new TH2D(Form("h2_resp_%s_%s_c%d", sets[s], rtag[r], c), ";truth p_{T} (GeV);p_{T}^{reco} / p_{T}^{truth}", 35, 10, 80, 400, -1, 3);
        hMatch[s][r][c] = new TH1D(Form("h_match_%s_%s_c%d", sets[s], rtag[r], c), ";truth p_{T} (GeV);matched truth jets", 35, 10, 80);
        hDsub[s][r][c] = new TH2D(Form("h2_dsub_%s_%s_c%d", sets[s], rtag[r], c), ";truth p_{T} (GeV);(p_{T}^{emb} - p_{T}^{PYTHIA only}) / p_{T}^{truth}", 35, 10, 80, 300, -1.5, 1.5);
      }
    }
  }
  auto *hLead = new TH1D("h_lead", ";leading truth p_{T} (GeV);events", 100, 0, 100);
  auto *hNevt = new TH1D("h_nevt", ";;events", 3, 0.5, 3.5);
  for (TH1 *h : std::vector<TH1 *>{hLead, hNevt}) h->Sumw2();
  for (int r = 0; r < 2; ++r)
  {
    for (int c = 0; c < ncl; ++c)
    {
      hTruth[r][c]->Sumw2();
      for (int s = 0; s < NS; ++s)
      {
        hResp[s][r][c]->Sumw2();
        hMatch[s][r][c]->Sumw2();
        hDsub[s][r][c]->Sumw2();
      }
    }
  }

  long nfiles = 0, nmiss = 0, nqbad = 0;
  for (int i = first; i < std::min<int>(first + ndst, dsts.size()); ++i)
  {
    const std::string tail = dsts[i].substr(std::string("DST_EMBEDCALO_").size() + std::strlen(sample) + 1);  // sHijing_...-<seg>-<half>.root
    const std::string segpart = tail.substr(tail.rfind("-0000000031-") + 12);                                  // <seg>-<half>.root
    const std::string pyfile = base + "/pyreco/" + sample + "/TREE_PYRECO_" + sample + "-" + segpart;
    const std::string pffile = rf ? base + "/rhoflow/" + sample + "/RHOFLOW_" + sample + "-" + segpart : perfdir + "/perf_" + dsts[i];
    TFile fp(pyfile.c_str()), ff(pffile.c_str());
    auto *tp = dynamic_cast<TTree *>(fp.Get("T"));
    auto *tf = dynamic_cast<TTree *>(ff.Get("T"));
    if (!tp || !tf)
    {
      ++nmiss;
      continue;
    }
    ++nfiles;
    // jstg03 tree: z_vtx bits -> entry
    float fz, fq[2];
    std::vector<float> *rpt[kMaxS][2], *reta[kMaxS][2], *rphi[kMaxS][2];
    tf->SetBranchStatus("*", false);
    tf->SetBranchStatus("zvtx", true);
    tf->SetBranchStatus("mbd_q", true);
    tf->SetBranchAddress("zvtx", &fz);
    tf->SetBranchAddress("mbd_q", fq);
    for (int s = 0; s < NS - 1; ++s)
    {
      for (int r = 0; r < 2; ++r)
      {
        rpt[s][r] = reta[s][r] = rphi[s][r] = nullptr;
        for (const char *v : {"pt", "eta", "phi"})
        {
          const TString b = Form("reco_%s_%s_%s", sets[s + 1], rtag[r], v);
          tf->SetBranchStatus(b, true);
          tf->SetBranchAddress(b, std::string(v) == "pt" ? &rpt[s][r] : (std::string(v) == "eta" ? &reta[s][r] : &rphi[s][r]));
        }
      }
    }
    std::map<unsigned int, Long64_t> idx;
    for (Long64_t j = 0; j < tf->GetEntries(); ++j)
    {
      tf->GetEntry(j);
      idx[bits(fz)] = j;
    }
    // my tree
    int is_mb;
    float cent, zvtx, mbdq;
    std::vector<float> *tpt[2] = {nullptr, nullptr}, *teta[2] = {nullptr, nullptr}, *tphi[2] = {nullptr, nullptr};
    std::vector<float> *ppt[2] = {nullptr, nullptr}, *peta[2] = {nullptr, nullptr}, *pphi[2] = {nullptr, nullptr};
    tp->SetBranchAddress("is_minbias", &is_mb);
    tp->SetBranchAddress("cent", &cent);
    tp->SetBranchAddress("zvtx", &zvtx);
    tp->SetBranchAddress("mbd_q", &mbdq);
    const char *tname[2] = {"truth", "truth_r02"}, *pname[2] = {"pyo_r04", "pyo_r02"};
    for (int r = 0; r < 2; ++r)
    {
      tp->SetBranchAddress(Form("%s_pt", tname[r]), &tpt[r]);
      tp->SetBranchAddress(Form("%s_eta", tname[r]), &teta[r]);
      tp->SetBranchAddress(Form("%s_phi", tname[r]), &tphi[r]);
      tp->SetBranchAddress(Form("%s_pt", pname[r]), &ppt[r]);
      tp->SetBranchAddress(Form("%s_eta", pname[r]), &peta[r]);
      tp->SetBranchAddress(Form("%s_phi", pname[r]), &pphi[r]);
    }
    for (Long64_t j = 0; j < tp->GetEntries(); ++j)
    {
      tp->GetEntry(j);
      hNevt->Fill(1);
      if (is_mb != 1 || !(std::abs(zvtx) < 60) || !(cent >= 0)) continue;
      auto it = idx.find(bits(zvtx));
      if (it == idx.end()) continue;
      tf->GetEntry(it->second);
      if (std::abs(fq[0] + fq[1] - mbdq) > 1e-3 * std::max(1.f, mbdq))
      {
        ++nqbad;
        continue;
      }
      hNevt->Fill(2);
      float lead = 0;
      for (size_t k = 0; k < tpt[0]->size(); ++k)
      {
        if (std::abs(teta[0]->at(k)) < 1.1 && tpt[0]->at(k) > 10) lead = std::max(lead, tpt[0]->at(k));
      }
      if (!(lead >= lead_lo && lead < lead_hi)) continue;
      hNevt->Fill(3, weight);
      hLead->Fill(lead, weight);
      const double c = 100 * cent;
      for (int r = 0; r < 2; ++r)
      {
        const double etamax = 1.1 - rval[r], drmax = 0.75 * rval[r];
        for (size_t k = 0; k < tpt[r]->size(); ++k)
        {
          const float pt = tpt[r]->at(k), eta = teta[r]->at(k), phi = tphi[r]->at(k);
          if (!(pt > 10) || !(std::abs(eta) < etamax)) continue;
          // partners: 0 pyo (my tree), 1.. raw / sub1 / ... (jstg03 or rhoflow tree)
          float mpt[kMaxS];
          bool found[kMaxS];
          for (int s = 0; s < NS; ++s)
          {
            const std::vector<float> *vp = s == 0 ? ppt[r] : rpt[s - 1][r], *ve = s == 0 ? peta[r] : reta[s - 1][r], *vf = s == 0 ? pphi[r] : rphi[s - 1][r];
            float best = drmax;
            found[s] = false;
            mpt[s] = 0;
            if (!vp) continue;
            for (size_t m = 0; m < vp->size(); ++m)
            {
              if (!(vp->at(m) > reco_minpt)) continue;
              const float dr = std::hypot(ve->at(m) - eta, dphi(vf->at(m), phi));
              if (dr < best)
              {
                best = dr;
                mpt[s] = vp->at(m);
                found[s] = true;
              }
            }
          }
          for (int cc = 0; cc < ncl; ++cc)
          {
            if (!(c >= cl0[cc] && c < cl1[cc])) continue;
            hTruth[r][cc]->Fill(pt, weight);
            for (int s = 0; s < NS; ++s)
            {
              if (!found[s]) continue;
              hMatch[s][r][cc]->Fill(pt, weight);
              hResp[s][r][cc]->Fill(pt, mpt[s] / pt, weight);
              if (s > 0 && found[0]) hDsub[s][r][cc]->Fill(pt, (mpt[s] - mpt[0]) / pt, weight);
            }
          }
        }
      }
    }
  }
  fout.Write();
  std::printf("reco min pT %.1f GeV\n", reco_minpt);
  std::printf("jes_fill %s: DSTs %d-%d, %ld file pairs, %ld missing, %ld events with a charge mismatch; events read / joined / selected %.0f / %.0f / %.0f\n", sample, first, first + ndst - 1, nfiles, nmiss, nqbad, hNevt->GetBinContent(1), hNevt->GetBinContent(2), hNevt->GetEntries() > 0 ? hNevt->GetBinContent(3) / std::max(1e-30, weight) : 0.);
}
