// Scores of the EMCal-only flow estimators of EmcFlowTree (embedding DSTs), MB (HIJING-only EMCal, qm_*) and
// embedded (qe_*), against the HIJING-only tower modulation.
//
//   root -l -b -q 'emcflow_ana.C+("<file list or glob>", "<out.root>", weight, lead_lo, lead_hi)'
//
// weight: event weight (default 1); lead_lo / lead_hi: keep only events whose leading truth jet pT (R = 0.4,
// |eta| < 1.1, 0 if none > 10 GeV) is in [lead_lo, lead_hi) -- the stitching of the triggers by leading pT, the
// per-trigger outputs are hadd-ed (weights sigma_eff / N from output/xsec_embed.txt).
//
// Per estimator config c (see EmcFlowTree.h), sample s (0 = MB: estimator on the HIJING-only EMCal, 1 = embedded) and
// cone set (0 = random cone, all layers; 1 = random cone, EMCal only; 2 = truth-jet cones, all layers; 3 = truth-jet
// cones, EMCal only; the jet cones exist only in the embedded sample):
//   p2_mse_<set>      TProfile2D (config, centrality) of err^2, err = S - A - 2 sum_n Re(q_n C_n) with q = the config's
//                     vector; config kNCfg = no modulation (q = 0), kNCfg + 1 = oracle (q = HIJING tower vector of the
//                     cone set's layers, n = 1-4), kNCfg + 2 = oracle v2 only; the sample is the profile's name suffix
//   p2_err_<set>      TProfile2D (config, centrality) of err (bias)
//   p2_dq2_<s>        TProfile2D (config, centrality): |q_2 - q_2^HIJ,emc|^2  (EMCal benchmark)
//   p2_dqall_<s>      TProfile2D (config, centrality): sum_n |q_n - q_n^HIJ,all|^2 (all-layer benchmark)
//   p2_cos_<s>        TProfile2D (config, centrality): cos 2(Psi_c - Psi^HIJ,emc)
//   p2_area_<s>       TProfile2D (config, centrality): masked fraction
//   p2_mselead_<set>_<class>  TProfile2D (config, leading truth pT), embedded, err^2; class c0 / c1 / c2 = 0-10 /
//                     10-30 / 30-50 % (p2_mselead_<set> = class c0, kept for the older plots)
//   h2_cent, h2_lead  event counts (weighted); h_lead_raw unweighted leading pT
#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile2D.h>
#include <TString.h>

#include <cmath>
#include <complex>
#include <cstdio>
#include <string>

void emcflow_ana(const char *files, const char *outfile, const double weight = 1, const double lead_lo = -1, const double lead_hi = 1e9)
{
  using cplx = std::complex<double>;
  const int kNH = 4, kNCfg = 30, kMaxJet = 4;
  const int NC = kNCfg + 3;  // + none, oracle n=1-4, oracle v2
  TChain t("T");
  t.Add(files);
  int cent, is_minbias, njet, jc_n;
  float centile, zvtx, lead_pt;
  float qh_emc_x[kNH], qh_emc_y[kNH], qh_all_x[kNH], qh_all_y[kNH];
  float qe_x[kNCfg * kNH], qe_y[kNCfg * kNH], area[kNCfg], qm_x[kNCfg * kNH], qm_y[kNCfg * kNH], area_m[kNCfg];
  float rc_eta, rc_S[2], rc_A[2], rc_C_x[2 * kNH], rc_C_y[2 * kNH];
  float jc_pt[kMaxJet], jc_eta[kMaxJet], jc_S[kMaxJet * 2], jc_A[kMaxJet * 2], jc_C_x[kMaxJet * 2 * kNH], jc_C_y[kMaxJet * 2 * kNH];
  t.SetBranchAddress("cent", &cent);
  t.SetBranchAddress("centile", &centile);
  t.SetBranchAddress("is_minbias", &is_minbias);
  t.SetBranchAddress("zvtx", &zvtx);
  t.SetBranchAddress("njet", &njet);
  t.SetBranchAddress("lead_pt", &lead_pt);
  t.SetBranchAddress("qh_emc_x", qh_emc_x);
  t.SetBranchAddress("qh_emc_y", qh_emc_y);
  t.SetBranchAddress("qh_all_x", qh_all_x);
  t.SetBranchAddress("qh_all_y", qh_all_y);
  t.SetBranchAddress("qe_x", qe_x);
  t.SetBranchAddress("qe_y", qe_y);
  t.SetBranchAddress("area", area);
  t.SetBranchAddress("qm_x", qm_x);
  t.SetBranchAddress("qm_y", qm_y);
  t.SetBranchAddress("area_m", area_m);
  t.SetBranchAddress("rc_eta", &rc_eta);
  t.SetBranchAddress("rc_S", rc_S);
  t.SetBranchAddress("rc_A", rc_A);
  t.SetBranchAddress("rc_C_x", rc_C_x);
  t.SetBranchAddress("rc_C_y", rc_C_y);
  t.SetBranchAddress("jc_n", &jc_n);
  t.SetBranchAddress("jc_pt", jc_pt);
  t.SetBranchAddress("jc_eta", jc_eta);
  t.SetBranchAddress("jc_S", jc_S);
  t.SetBranchAddress("jc_A", jc_A);
  t.SetBranchAddress("jc_C_x", jc_C_x);
  t.SetBranchAddress("jc_C_y", jc_C_y);

  TFile fout(outfile, "RECREATE");
  const int nc = 20;
  TProfile2D *pMse[4][2], *pErr[4][2], *pMseLead[4][3];
  TProfile2D *pDq2[2], *pDqAll[2], *pCos[2], *pArea[2];
  const char *setname[4] = {"rc_all", "rc_emc", "jc_all", "jc_emc"};
  for (int set = 0; set < 4; ++set)
  {
    for (int s = 0; s < 2; ++s)
    {
      pMse[set][s] = new TProfile2D(Form("p2_mse_%s_%s", setname[set], s ? "emb" : "mb"), ";config;centrality (%)", NC, -0.5, NC - 0.5, nc, 0, 100);
      pErr[set][s] = new TProfile2D(Form("p2_err_%s_%s", setname[set], s ? "emb" : "mb"), ";config;centrality (%)", NC, -0.5, NC - 0.5, nc, 0, 100);
    }
    for (int cl = 0; cl < 3; ++cl)
    {
      pMseLead[set][cl] = new TProfile2D(cl == 0 ? Form("p2_mselead_%s", setname[set]) : Form("p2_mselead_%s_c%d", setname[set], cl), ";config;leading truth p_{T} (GeV)", NC, -0.5, NC - 0.5, 12, 0, 60);
    }
  }
  for (int s = 0; s < 2; ++s)
  {
    pDq2[s] = new TProfile2D(Form("p2_dq2_%s", s ? "emb" : "mb"), ";config;centrality (%)", NC, -0.5, NC - 0.5, nc, 0, 100);
    pDqAll[s] = new TProfile2D(Form("p2_dqall_%s", s ? "emb" : "mb"), ";config;centrality (%)", NC, -0.5, NC - 0.5, nc, 0, 100);
    pCos[s] = new TProfile2D(Form("p2_cos_%s", s ? "emb" : "mb"), ";config;centrality (%)", NC, -0.5, NC - 0.5, nc, 0, 100);
    pArea[s] = new TProfile2D(Form("p2_area_%s", s ? "emb" : "mb"), ";config;centrality (%)", NC, -0.5, NC - 0.5, nc, 0, 100);
  }
  auto *hCent = new TH2D("h2_cent", ";centrality (%);is_minbias", 100, 0, 100, 2, -0.5, 1.5);
  auto *hLead = new TH2D("h2_lead", ";leading truth p_{T} (GeV);centrality (%)", 60, 0, 60, nc, 0, 100);
  auto *hLeadRaw = new TH1D("h_lead_raw", ";leading truth p_{T} (GeV);events", 60, 0, 60);
  for (auto *h : std::vector<TH1 *>{hCent, hLead, hLeadRaw})
  {
    h->Sumw2();
  }

  const Long64_t n = t.GetEntries();
  for (Long64_t i = 0; i < n; ++i)
  {
    t.GetEntry(i);
    if (is_minbias != 1 || !(std::abs(zvtx) < 60) || !std::isfinite(centile))
    {
      continue;
    }
    if (!(lead_pt >= lead_lo && lead_pt < lead_hi))
    {
      continue;
    }
    const float c = 100 * centile;
    const int cl = c < 10 ? 0 : c < 30 ? 1 : c < 50 ? 2 : -1;
    hCent->Fill(c, is_minbias, weight);
    hLead->Fill(lead_pt, c, weight);
    hLeadRaw->Fill(lead_pt);
    // q-vectors per config (+ none, oracle all n, oracle v2) for the two samples; the oracle is the benchmark of the
    // cone set's layers (all layers for *_all, EMCal for *_emc) -> handled per set
    cplx q[2][NC][kNH + 1];
    cplx bemc[kNH + 1], ball[kNH + 1];
    for (int nh = 1; nh <= kNH; ++nh)
    {
      bemc[nh] = cplx(qh_emc_x[nh - 1], qh_emc_y[nh - 1]);
      ball[nh] = cplx(qh_all_x[nh - 1], qh_all_y[nh - 1]);
    }
    for (int s = 0; s < 2; ++s)
    {
      for (int cf = 0; cf < kNCfg; ++cf)
      {
        for (int nh = 1; nh <= kNH; ++nh)
        {
          q[s][cf][nh] = s ? cplx(qe_x[(cf * kNH) + nh - 1], qe_y[(cf * kNH) + nh - 1]) : cplx(qm_x[(cf * kNH) + nh - 1], qm_y[(cf * kNH) + nh - 1]);
        }
        const float a = s ? area[cf] : area_m[cf];
        pArea[s]->Fill(cf, c, a, weight);
        pDq2[s]->Fill(cf, c, std::norm(q[s][cf][2] - bemc[2]), weight);
        double d = 0;
        for (int nh = 1; nh <= kNH; ++nh)
        {
          d += std::norm(q[s][cf][nh] - ball[nh]);
        }
        pDqAll[s]->Fill(cf, c, d, weight);
        if (std::abs(q[s][cf][2]) > 0 && std::abs(bemc[2]) > 0)
        {
          pCos[s]->Fill(cf, c, std::cos(std::arg(q[s][cf][2]) - std::arg(bemc[2])), weight);
        }
      }
      for (int nh = 1; nh <= kNH; ++nh)
      {
        q[s][kNCfg][nh] = 0;
      }
    }
    auto score = [&](int set, int s, const float *S, const float *A, const float *Cx, const float *Cy, float xvar, TProfile2D *pm, TProfile2D *pe, TProfile2D *pl)
    {
      const int layerset = set % 2;  // 0 all layers, 1 EMCal only
      const cplx *bench = layerset ? bemc : ball;
      cplx C[kNH + 1];
      for (int nh = 1; nh <= kNH; ++nh)
      {
        C[nh] = cplx(Cx[(layerset * kNH) + nh - 1], Cy[(layerset * kNH) + nh - 1]);
      }
      for (int cf = 0; cf < NC; ++cf)
      {
        double mod = 0;
        for (int nh = 1; nh <= kNH; ++nh)
        {
          cplx qq;
          if (cf < kNCfg)
          {
            qq = q[s][cf][nh];
          }
          else if (cf == kNCfg)
          {
            qq = 0;
          }
          else if (cf == kNCfg + 1)
          {
            qq = bench[nh];
          }
          else
          {
            qq = nh == 2 ? bench[2] : cplx(0, 0);
          }
          mod += 2 * (qq * C[nh]).real();
        }
        const double err = S[layerset] - A[layerset] - mod;
        pm->Fill(cf, xvar, err * err, weight);
        pe->Fill(cf, xvar, err, weight);
        if (pl)
        {
          pl->Fill(cf, lead_pt, err * err, weight);
        }
      }
    };
    if (std::isfinite(rc_eta))
    {
      for (int s = 0; s < 2; ++s)
      {
        for (int set = 0; set < 2; ++set)
        {
          score(set, s, rc_S, rc_A, rc_C_x, rc_C_y, c, pMse[set][s], pErr[set][s], (s == 1 && cl >= 0) ? pMseLead[set][cl] : nullptr);
        }
      }
    }
    for (int j = 0; j < jc_n; ++j)
    {
      for (int set = 2; set < 4; ++set)
      {
        score(set, 1, &jc_S[j * 2], &jc_A[j * 2], &jc_C_x[j * 2 * kNH], &jc_C_y[j * 2 * kNH], c, pMse[set][1], pErr[set][1], cl >= 0 ? pMseLead[set][cl] : nullptr);
      }
    }
  }
  fout.Write();
  std::printf("emcflow_ana: %lld entries, %.0f selected events (weight %g, lead window [%g, %g))\n", n, hCent->GetEntries(), weight, lead_lo, lead_hi);
}
