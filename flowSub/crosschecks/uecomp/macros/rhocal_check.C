// Is the rho UE payload of jstg03 (rho_ue_calib_prod_v1/mb_hijing31_{std,scaled}_v1) the right one for the hijing_emb
// DSTs? Two checks on the same HIJING events:
//  1. tower energy scale: sum E per layer of the hijing_emb HIJING-only towers (EmcFlowTree sumE_hij, native EMCal)
//     against the jstg03 pass-1 trees of the standard and the scaled HIJING towers (ring_sumE, retowered EMCal),
//     event by event on (segment, evt), vs centrality;
//  2. closure of the subtraction in the jstg03 JetPerf trees of the Detroit sample (PYTHIA min. bias, the jet adds
//     ~0): per random R = 0.4 cone and layer, subtracted UE (raw - sub) minus the true HIJING-only cone E_T (rc_hij),
//     vs MBD charge, for the rho and the iterative subtraction.
//
//   root -l -b -q 'rhocal_check.C+(<n segments>, "<out.txt>")'
#include <TChain.h>
#include <TFile.h>
#include <TProfile.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <map>
#include <string>
#include <utility>
#include <vector>

void rhocal_check(const int nseg = 30, const char *outtxt = "rhocal_check.txt")
{
  FILE *out = fopen(outtxt, "w");
  const char *lay[3] = {"EMCal", "IHCal", "OHCal"};
  // ---- 1. tower scale
  std::map<std::pair<int, int>, std::array<double, 3>> ref[2];  // std, scaled: (segment, evt) -> sum E per layer
  const char *pass1[2] = {"/sphenix/tg/tg01/jets/tmengel/jstg03/rho_calib/pass1/v001/sim/merged/rho_calib_pass1_mb_hijing_std.root",
                          "/sphenix/tg/tg01/jets/tmengel/jstg03/rho_calib/pass1/v001/sim/merged/rho_calib_pass1_mb_hijing_scaled.root"};
  for (int s = 0; s < 2; ++s)
  {
    TFile f(pass1[s]);
    auto *t = dynamic_cast<TTree *>(f.Get("T"));
    int seg, evt;
    float ring[3][24];
    t->SetBranchStatus("*", false);
    for (const char *b : {"segment", "evt", "ring_sumE"}) t->SetBranchStatus(b, true);
    t->SetBranchAddress("segment", &seg);
    t->SetBranchAddress("evt", &evt);
    t->SetBranchAddress("ring_sumE", ring);
    for (Long64_t i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      if (seg >= nseg)
      {
        if (seg > nseg + 50) break;  // the merged tree is ordered by segment in blocks
        continue;
      }
      std::array<double, 3> e{0, 0, 0};
      for (int l = 0; l < 3; ++l)
      {
        for (int r = 0; r < 24; ++r) e[l] += ring[l][r];
      }
      ref[s][{seg, evt}] = e;
    }
  }
  fprintf(out, "==== 1. sum E per layer, same events: hijing_emb HIJING-only (native EMCal) / std, scaled / std (retowered EMCal)\n");
  fprintf(out, "reference events: std %zu, scaled %zu (segments 0-%d)\n", ref[0].size(), ref[1].size(), nseg - 1);
  TChain ch("T");
  for (int s = 0; s < nseg; ++s)
  {
    for (int h = 0; h < 2; ++h) ch.Add(Form("/sphenix/tg/tg01/jets/tmengel/hijing_emb/emcflow/Detroit/TREE_EMCFLOW_Detroit-%06d-%d.root", s, h));
  }
  int segment, evt;
  float centile, sumE_hij[3];
  ch.SetBranchStatus("*", false);
  for (const char *b : {"segment", "evt", "centile", "sumE_hij"}) ch.SetBranchStatus(b, true);
  ch.SetBranchAddress("segment", &segment);
  ch.SetBranchAddress("evt", &evt);
  ch.SetBranchAddress("centile", &centile);
  ch.SetBranchAddress("sumE_hij", sumE_hij);
  const double cb[6] = {0, 10, 30, 50, 70, 100};
  double num[2][3][5] = {}, den[3][5] = {};
  int nmatch = 0;
  for (Long64_t i = 0; i < ch.GetEntries(); ++i)
  {
    ch.GetEntry(i);
    const int seg = segment / 2;  // EmcFlowTree: 2 * segment + half; evt is the sequence in the segment
    auto it0 = ref[0].find({seg, evt});
    auto it1 = ref[1].find({seg, evt});
    if (it0 == ref[0].end() || it1 == ref[1].end() || !std::isfinite(centile)) continue;
    const double c = 100 * centile;
    int k = 0;
    while (k < 4 && c >= cb[k + 1]) ++k;
    ++nmatch;
    for (int l = 0; l < 3; ++l)
    {
      num[0][l][k] += sumE_hij[l];
      num[1][l][k] += it1->second[l];
      den[l][k] += it0->second[l];
    }
  }
  fprintf(out, "matched events %d\n", nmatch);
  fprintf(out, "%-6s %-22s %8s %8s %8s %8s %8s\n", "layer", "ratio", "0-10", "10-30", "30-50", "50-70", "70-100");
  for (int l = 0; l < 3; ++l)
  {
    for (int s = 0; s < 2; ++s)
    {
      fprintf(out, "%-6s %-22s", lay[l], s ? "scaled / std" : "hijing_emb / std");
      for (int k = 0; k < 5; ++k) fprintf(out, " %8.4f", den[l][k] > 0 ? num[s][l][k] / den[l][k] : NAN);
      fprintf(out, "\n");
    }
  }

  // ---- 2. closure in the jstg03 JetPerf trees, Detroit (std payload)
  TChain pt("T");
  for (int s = 0; s < nseg; ++s)
  {
    for (int h = 0; h < 2; ++h) pt.Add(Form("/sphenix/tg/tg01/jets/tmengel/jstg03/rho_calib/perf/v002/emb_detroit/perf_DST_EMBEDCALO_Detroit_sHijing_0_20fm-0000000031-%06d-%d.root", s, h));
  }
  const char *L[3] = {"CEMC", "HCALIN", "HCALOUT"};
  std::vector<float> *v[5][3];
  const char *pre[5] = {"rc_raw", "rc_sub1", "rc_rhosub", "rc_hij", "rc_sub1flow"};
  float mbdq[2];
  pt.SetBranchStatus("*", false);
  pt.SetBranchStatus("mbd_q", true);
  pt.SetBranchAddress("mbd_q", mbdq);
  for (int p = 0; p < 4; ++p)
  {
    for (int l = 0; l < 3; ++l)
    {
      v[p][l] = nullptr;
      pt.SetBranchStatus(Form("%s_%s", pre[p], L[l]), true);
      pt.SetBranchAddress(Form("%s_%s", pre[p], L[l]), &v[p][l]);
    }
  }
  // Q' = (q_S + q_N) / knee, sim knee 1222.9 (jstg03 README)
  const double qb[6] = {0, 0.1, 0.3, 0.5, 0.7, 1.3};
  double sb[2][3][5] = {}, st[3][5] = {}, n[3][5] = {};
  long ncone = 0;
  for (Long64_t i = 0; i < pt.GetEntries(); ++i)
  {
    pt.GetEntry(i);
    const double q = (mbdq[0] + mbdq[1]) / 1222.9;
    int k = 0;
    while (k < 4 && q >= qb[k + 1]) ++k;
    for (int l = 0; l < 3; ++l)
    {
      for (size_t c = 0; c < v[0][l]->size(); ++c)
      {
        const double raw = v[0][l]->at(c), sub1 = v[1][l]->at(c), rho = v[2][l]->at(c), hij = v[3][l]->at(c);
        sb[0][l][k] += (raw - sub1) - hij;
        sb[1][l][k] += (raw - rho) - hij;
        st[l][k] += hij;
        n[l][k] += 1;
        if (l == 0) ++ncone;
      }
    }
  }
  fprintf(out, "\n==== 2. closure, Detroit JetPerf trees (std payload): <subtracted UE - true HIJING-only cone E_T> per R = 0.4 cone [GeV]\n");
  fprintf(out, "cones %ld\n%-6s %-10s %8s %8s %8s %8s %8s   (Q' bins)\n", ncone, "layer", "method", "0-0.1", "0.1-0.3", "0.3-0.5", "0.5-0.7", ">0.7");
  for (int l = 0; l < 3; ++l)
  {
    for (int m = 0; m < 2; ++m)
    {
      fprintf(out, "%-6s %-10s", lay[l], m ? "rho" : "iterative");
      for (int k = 0; k < 5; ++k) fprintf(out, " %+8.3f", n[l][k] > 0 ? sb[m][l][k] / n[l][k] : NAN);
      fprintf(out, "\n");
    }
    fprintf(out, "%-6s %-10s", lay[l], "true UE");
    for (int k = 0; k < 5; ++k) fprintf(out, " %8.3f", n[l][k] > 0 ? st[l][k] / n[l][k] : NAN);
    fprintf(out, "\n");
  }
  fclose(out);
  printf("rhocal_check: wrote %s\n", outtxt);
}
