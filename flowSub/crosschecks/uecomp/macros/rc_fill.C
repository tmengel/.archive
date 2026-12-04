// Random-cone delta pT of the UE subtractions with the embedding production, from the 8 random R = 0.4 cones per event
// of the jstg03 JetPerf trees (rho_calib/perf/v002/emb_<sample>: E_T sums per layer of the good towers in each cone for
// the raw, iterative Sub1 (no flow), rho-subtracted and HIJING-only towers, same cone positions). Centrality, minimum
// bias and the MBD vertex from the TREE_PYRECO trees of the same DST (joined on the MBD z_vtx, as in jes_fill.C).
//
//   root -l -b -q 'rc_fill.C+("<sample>", <first DST index>, <n DSTs>, "<out.root>", "<source>")'
//
// source "rhoflow": the trees of Fun4All_RhoFlow_Sim.C (same cones), methods sub1, sub1flow, rhosub, rhoflow2, rhoflow,
// and from their _qn trees (HIJING Psi_RP, the EMCal estimator q_n, the iterative calo-flow v2 / Psi2), all layers:
//   h3_dphi_<m>       centrality x |phi_cone - Psi_RP| (folded to [0, pi/2]) x corrected dpT
//   p_res_<e>         <cos 2(Psi2_est - Psi_RP)> vs centrality, e = emc (rho+flow EMCal estimator), it (iterative)
//   p_v2_<e>          <v2_est> vs centrality; h_qn_valid (EMCal estimate valid / iterative flow failure)
//
// Per cone and layer set L (all = sum of the three layers, CEMC retowered, HCALIN, HCALOUT):
//   dpt   = rc_<sub>_L - (rc_raw_L - rc_hij_L)  : subtracted E_T minus the PYTHIA E_T in the cone = true UE - estimated UE,
//                                                 every cone
//   dptx  = rc_<sub>_L, cones > 0.8 from every truth jet (R = 0.4, pT > 5 GeV): the standard delta pT
//   hij   = rc_hij_L                          : true UE E_T in the cone (its RMS at fixed centrality is the fluctuation
//                                                 left by a subtraction of the centrality-average UE)
// Histograms TH2D (centrality 0-100 % in 5 % bins, value): h2_dpt_<m>_<L>, h2_dptx_<m>_<L> (m = sub1, rhosub, ...),
// h2_hij_<L>; h_cent (events), h_ncone.
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TH3D.h>
#include <TProfile.h>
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

namespace rcfill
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
}  // namespace rcfill

void rc_fill(const char *sample, const int first, const int ndst, const char *outfile, const char *source = "perf")
{
  using namespace rcfill;
  const std::string base = "/sphenix/tg/tg01/jets/tmengel/hijing_emb";
  std::string lower = sample;
  std::transform(lower.begin(), lower.end(), lower.begin(), ::tolower);
  const std::string perfdir = "/sphenix/tg/tg01/jets/tmengel/jstg03/rho_calib/perf/v002/emb_" + lower;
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
  const int kMaxM = 5;
  const std::vector<std::string> methv = rf ? std::vector<std::string>{"sub1", "sub1flow", "rhosub", "rhoflow2", "rhoflow"} : std::vector<std::string>{"sub1", "rhosub"};
  const int NM = static_cast<int>(methv.size());
  const char *meth[kMaxM];
  for (int m = 0; m < NM; ++m) meth[m] = methv[m].c_str();
  const char *lay[4] = {"all", "CEMC", "HCALIN", "HCALOUT"};
  TH2D *hDpt[kMaxM][4], *hDptx[kMaxM][4], *hHij[4];
  TH3D *hDphi[kMaxM] = {};
  TProfile *pRes[2] = {}, *pV2[2] = {};
  TH1D *hValid = nullptr;
  if (rf)
  {
    for (int m = 0; m < NM; ++m)
    {
      hDphi[m] = new TH3D(Form("h3_dphi_%s", meth[m]), ";centrality (%);|#phi_{cone} - #Psi_{RP}|;#deltap_{T} (GeV)", 20, 0, 100, 8, 0, M_PI / 2, 400, -40, 40);
    }
    const char *est[2] = {"emc", "it"};
    for (int e = 0; e < 2; ++e)
    {
      pRes[e] = new TProfile(Form("p_res_%s", est[e]), ";centrality (%);#LTcos 2(#Psi_{2} - #Psi_{RP})#GT", 20, 0, 100);
      pV2[e] = new TProfile(Form("p_v2_%s", est[e]), ";centrality (%);#LTv_{2}^{est}#GT", 20, 0, 100);
    }
    hValid = new TH1D("h_qn_valid", ";;events", 4, 0.5, 4.5);  // 1 events, 2 EMCal estimate valid, 3 iterative flow ok, 4 joined to _qn
  }
  for (int l = 0; l < 4; ++l)
  {
    for (int m = 0; m < NM; ++m)
    {
      hDpt[m][l] = new TH2D(Form("h2_dpt_%s_%s", meth[m], lay[l]), ";centrality (%);#deltap_{T} (GeV)", 20, 0, 100, 1000, -50, 50);
      hDptx[m][l] = new TH2D(Form("h2_dptx_%s_%s", meth[m], lay[l]), ";centrality (%);#deltap_{T} (GeV)", 20, 0, 100, 1000, -50, 50);
    }
    hHij[l] = new TH2D(Form("h2_hij_%s", lay[l]), ";centrality (%);#SigmaE_{T}^{HIJING only} (GeV)", 20, 0, 100, 1000, -5, 95);
  }
  auto *hCent = new TH1D("h_cent", ";centrality (%);events", 20, 0, 100);
  auto *hNcone = new TH1D("h_ncone", ";;cones", 2, 0.5, 2.5);  // 1 all, 2 away from truth jets

  long nfiles = 0, nmiss = 0, nqbad = 0;
  const char *L3[3] = {"CEMC", "HCALIN", "HCALOUT"};
  // tree sets: raw, the methods, hij (index 0, 1 .. NM, NM + 1)
  std::vector<std::string> setv = {"raw"};
  for (int m = 0; m < NM; ++m) setv.push_back(meth[m]);
  setv.push_back("hij");
  const int NT = static_cast<int>(setv.size());
  const int kMaxT = kMaxM + 2;
  for (int i = first; i < std::min<int>(first + ndst, dsts.size()); ++i)
  {
    const std::string tail = dsts[i].substr(std::string("DST_EMBEDCALO_").size() + std::strlen(sample) + 1);
    const std::string segpart = tail.substr(tail.rfind("-0000000031-") + 12);
    TFile fp((base + "/pyreco/" + sample + "/TREE_PYRECO_" + sample + "-" + segpart).c_str());
    const std::string rffile = base + "/rhoflow/" + sample + "/RHOFLOW_" + sample + "-" + segpart;
    TFile ff((rf ? rffile : perfdir + "/perf_" + dsts[i]).c_str());
    auto *tp = dynamic_cast<TTree *>(fp.Get("T"));
    auto *tf = dynamic_cast<TTree *>(ff.Get("T"));
    // rhoflow: the _qn tree of the same job (zvtx bits -> Psi_RP, the EMCal q_2, the iterative v2 / Psi2)
    struct Qn
    {
      float psi, qx2, qy2, itv2, itpsi;
      int valid, itfail;
    };
    std::map<unsigned int, Qn> qidx;
    if (rf)
    {
      TFile fq((rffile.substr(0, rffile.size() - 5) + "_qn.root").c_str());
      if (auto *tq = dynamic_cast<TTree *>(fq.Get("Q")))
      {
        float qz, psi, qx[4], qy[4], itv2, itpsi;
        int valid, itfail;
        tq->SetBranchAddress("zvtx", &qz);
        tq->SetBranchAddress("psi_rp", &psi);
        tq->SetBranchAddress("qx", qx);
        tq->SetBranchAddress("qy", qy);
        tq->SetBranchAddress("valid", &valid);
        tq->SetBranchAddress("it_v2", &itv2);
        tq->SetBranchAddress("it_psi2", &itpsi);
        tq->SetBranchAddress("it_fail", &itfail);
        for (Long64_t j = 0; j < tq->GetEntries(); ++j)
        {
          tq->GetEntry(j);
          qidx[bits(qz)] = {psi, qx[1], qy[1], itv2, itpsi, valid, itfail};
        }
      }
    }
    if (!tp || !tf)
    {
      ++nmiss;
      continue;
    }
    ++nfiles;
    // my tree: z_vtx bits -> (cent, is_minbias, mbd_q)
    int is_mb;
    float cent, zvtx, mbdq;
    tp->SetBranchStatus("*", false);
    for (const char *b : {"is_minbias", "cent", "zvtx", "mbd_q"}) tp->SetBranchStatus(b, true);
    tp->SetBranchAddress("is_minbias", &is_mb);
    tp->SetBranchAddress("cent", &cent);
    tp->SetBranchAddress("zvtx", &zvtx);
    tp->SetBranchAddress("mbd_q", &mbdq);
    struct Ev
    {
      int mb;
      float cent, q;
    };
    std::map<unsigned int, Ev> idx;
    for (Long64_t j = 0; j < tp->GetEntries(); ++j)
    {
      tp->GetEntry(j);
      if (std::abs(zvtx) < 60) idx[bits(zvtx)] = {is_mb, cent, mbdq};
    }
    // jstg03 tree
    float fz, fq[2];
    std::vector<float> *ceta = nullptr, *cphi = nullptr, *tpt = nullptr, *teta = nullptr, *tphi = nullptr;
    std::vector<float> *rc[kMaxT][3];
    tf->SetBranchStatus("*", false);
    for (const char *b : {"zvtx", "mbd_q", "cone_eta", "cone_phi", "truth_pt", "truth_eta", "truth_phi"}) tf->SetBranchStatus(b, true);
    tf->SetBranchAddress("zvtx", &fz);
    tf->SetBranchAddress("mbd_q", fq);
    tf->SetBranchAddress("cone_eta", &ceta);
    tf->SetBranchAddress("cone_phi", &cphi);
    tf->SetBranchAddress("truth_pt", &tpt);
    tf->SetBranchAddress("truth_eta", &teta);
    tf->SetBranchAddress("truth_phi", &tphi);
    for (int s = 0; s < NT; ++s)
    {
      for (int l = 0; l < 3; ++l)
      {
        rc[s][l] = nullptr;
        const TString b = Form("rc_%s_%s", setv[s].c_str(), L3[l]);
        tf->SetBranchStatus(b, true);
        tf->SetBranchAddress(b, &rc[s][l]);
      }
    }
    for (Long64_t j = 0; j < tf->GetEntries(); ++j)
    {
      tf->GetEntry(j);
      auto it = idx.find(bits(fz));
      if (it == idx.end() || it->second.mb != 1 || !(it->second.cent >= 0)) continue;
      if (std::abs(fq[0] + fq[1] - it->second.q) > 1e-3 * std::max(1.f, it->second.q))
      {
        ++nqbad;
        continue;
      }
      const double c = 100 * it->second.cent;
      hCent->Fill(c);
      // rhoflow: reaction plane and the flow estimators of this event
      float psirp = NAN;
      if (rf)
      {
        hValid->Fill(1);
        auto iq = qidx.find(bits(fz));
        if (iq != qidx.end())
        {
          const Qn &q = iq->second;
          hValid->Fill(4);
          psirp = q.psi;
          if (q.valid)
          {
            hValid->Fill(2);
            pRes[0]->Fill(c, std::cos(std::atan2(q.qy2, q.qx2) - 2 * q.psi));
            pV2[0]->Fill(c, std::hypot(q.qx2, q.qy2));
          }
          if (q.itfail == 0)
          {
            hValid->Fill(3);
            pRes[1]->Fill(c, std::cos(2 * (q.itpsi - q.psi)));
            pV2[1]->Fill(c, q.itv2);
          }
        }
      }
      for (size_t k = 0; k < ceta->size(); ++k)
      {
        bool away = true;
        for (size_t t = 0; t < tpt->size(); ++t)
        {
          if (tpt->at(t) > 5 && std::hypot(teta->at(t) - ceta->at(k), dphi(tphi->at(t), cphi->at(k))) < 0.8) away = false;
        }
        hNcone->Fill(1);
        if (away) hNcone->Fill(2);
        double sum[kMaxT][4] = {};  // set, layer (0 = all)
        for (int s = 0; s < NT; ++s)
        {
          for (int l = 0; l < 3; ++l)
          {
            const double v = rc[s][l]->at(k);
            sum[s][l + 1] = v;
            sum[s][0] += v;
          }
        }
        const int ih = NT - 1;
        for (int l = 0; l < 4; ++l)
        {
          hHij[l]->Fill(c, sum[ih][l]);
          for (int m = 0; m < NM; ++m)
          {
            hDpt[m][l]->Fill(c, sum[m + 1][l] - (sum[0][l] - sum[ih][l]));
            if (away) hDptx[m][l]->Fill(c, sum[m + 1][l]);
          }
        }
        if (rf && std::isfinite(psirp))
        {
          double d = std::abs(dphi(cphi->at(k), psirp));
          if (d > M_PI / 2) d = M_PI - d;
          for (int m = 0; m < NM; ++m) hDphi[m]->Fill(c, d, sum[m + 1][0] - (sum[0][0] - sum[ih][0]));
        }
      }
    }
  }
  fout.Write();
  std::printf("rc_fill %s: DSTs %d-%d, %ld file pairs, %ld missing, %ld charge mismatches, %.0f events, %.0f cones (%.0f away from truth jets)\n", sample, first, first + ndst - 1, nfiles, nmiss, nqbad, hCent->GetEntries(), hNcone->GetBinContent(1), hNcone->GetBinContent(2));
}
