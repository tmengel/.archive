// Quick numerical check of CaloFlowTree output (no plots).
//
//   root -l -b -q 'tools/caloflow_check.C("<mb trees>", "<jet trees>")'
//
// Both arguments take wildcards (TChain). Prints, in impact-parameter classes:
//  - truth HIJING v2 (E_T weighted, wrt Psi_2 from the EventHeader) and the afterburner input;
//  - calorimeter v2 (ALL and per layer) for each CaloFlow instance, and its ratio to truth;
//  - the event-by-event correlation of calorimeter and truth v2;
//  - jet rejection bookkeeping (regions, masked towers, truth E_T inside the masks);
//  - sEPD resolution <cos 2(Psi_sEPD - Psi_2)>;
// and, matching MB and embedded events (same segment and event number = same HIJING event),
// the shift of v2 caused by the embedded jet for each instance: the non-flow left after
// each rejection.
#include <TChain.h>
#include <TMath.h>

#include <cmath>
#include <iostream>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace
{
  const std::vector<std::string> kFlows = {"CaloFlow", "CaloFlow_NoRej", "CaloFlow_Iter", "CaloFlow_Truth"};
  const std::vector<std::pair<float, float>> kBClass = {{0, 6}, {6, 10}, {10, 14}, {0, 14}};

  struct Stat
  {
    double n = 0, sx = 0, sy = 0, sxx = 0, syy = 0, sxy = 0;
    void add(double x, double y)
    {
      if (!std::isfinite(x) || !std::isfinite(y)) return;
      n++; sx += x; sy += y; sxx += x * x; syy += y * y; sxy += x * y;
    }
    double mx() const { return n > 0 ? sx / n : NAN; }
    double my() const { return n > 0 ? sy / n : NAN; }
    double ex() const { return n > 1 ? std::sqrt((sxx / n - mx() * mx()) / (n - 1)) : NAN; }
    double ey() const { return n > 1 ? std::sqrt((syy / n - my() * my()) / (n - 1)) : NAN; }
    double corr() const
    {
      const double vx = sxx / n - mx() * mx(), vy = syy / n - my() * my();
      return (n > 2 && vx > 0 && vy > 0) ? (sxy / n - mx() * my()) / std::sqrt(vx * vy) : NAN;
    }
  };

  struct Event
  {
    float b = NAN;
    std::map<std::string, float> v2all;
  };
}  // namespace

void read_chain(const char *files, const std::string &label, std::map<std::pair<int, int>, Event> *store)
{
  TChain t("T");
  t.Add(files);
  const Long64_t nent = t.GetEntries();
  std::cout << "\n==================== " << label << ": " << nent << " events (" << files << ")" << std::endl;
  if (nent == 0) return;

  int segment = 0, evt = 0, is_mb = 0;
  float b = 0, psi_rp[6] = {}, sepd = NAN, hv2 = 0, hmodel = 0, hch = NAN, hneu = NAN, hcal = NAN;
  t.SetBranchAddress("segment", &segment);
  t.SetBranchAddress("evt", &evt);
  t.SetBranchAddress("is_minbias", &is_mb);
  t.SetBranchAddress("b", &b);
  t.SetBranchAddress("psi_rp", psi_rp);
  t.SetBranchAddress("sepd_psi2_NS", &sepd);
  t.SetBranchAddress("hij_v2_ET", &hv2);
  t.SetBranchAddress("hij_v2_model_ET", &hmodel);
  if (t.GetBranch("hij_v2_ET_ch"))
  {
    t.SetBranchAddress("hij_v2_ET_ch", &hch);
    t.SetBranchAddress("hij_v2_ET_neu", &hneu);
  }
  if (t.GetBranch("hij_v2_ET_emcal"))
  {
    t.SetBranchAddress("hij_v2_ET_emcal", &hcal);
  }

  struct FB
  {
    float v2[4] = {}, hijm = 0, embm = 0;
    int nexcl = 0, nmask[4] = {}, failure = 1, conv = 0;
    bool present = false;
  };
  std::map<std::string, FB> fb;
  for (const auto &f : kFlows)
  {
    if (!t.GetBranch((f + "_v2").c_str())) continue;
    fb[f].present = true;
    t.SetBranchAddress((f + "_v2").c_str(), fb[f].v2);
    t.SetBranchAddress((f + "_hij_et_masked").c_str(), &fb[f].hijm);
    t.SetBranchAddress((f + "_emb_et_masked").c_str(), &fb[f].embm);
    t.SetBranchAddress((f + "_nexcl").c_str(), &fb[f].nexcl);
    t.SetBranchAddress((f + "_nmask").c_str(), fb[f].nmask);
    t.SetBranchAddress((f + "_failure").c_str(), &fb[f].failure);
    t.SetBranchAddress((f + "_converged").c_str(), &fb[f].conv);
  }

  const size_t nc = kBClass.size();
  std::vector<Stat> truth(nc), model(nc), res(nc), tch(nc), tneu(nc), tcal(nc);
  std::map<std::string, std::vector<std::vector<Stat>>> calo;  // [flow][class][layer] (x = truth, y = calo)
  std::map<std::string, std::vector<Stat>> book;               // [flow][quantity] x only
  for (auto &[f, x] : fb) { calo[f].assign(nc, std::vector<Stat>(4)); book[f].assign(6, Stat()); }

  for (Long64_t i = 0; i < nent; ++i)
  {
    t.GetEntry(i);
    if (!is_mb) continue;
    for (size_t c = 0; c < nc; ++c)
    {
      if (b < kBClass[c].first || b >= kBClass[c].second) continue;
      truth[c].add(hv2, 0);
      model[c].add(hmodel, 0);
      tch[c].add(hch, 0);
      tneu[c].add(hneu, 0);
      tcal[c].add(hcal, 0);
      res[c].add(std::cos(2 * (sepd - psi_rp[1])), 0);
      for (auto &[f, x] : fb)
      {
        if (x.failure) continue;
        for (int l = 0; l < 4; ++l) calo[f][c][l].add(hv2, x.v2[l]);
      }
    }
    for (auto &[f, x] : fb)
    {
      book[f][0].add(x.nexcl, 0);
      book[f][1].add(x.nmask[3], 0);
      book[f][2].add(x.hijm, 0);
      book[f][3].add(x.embm, 0);
      book[f][4].add(x.conv, 0);
      book[f][5].add(x.failure, 0);
    }
    if (store)
    {
      Event &e = (*store)[{segment, evt}];
      e.b = b;
      for (auto &[f, x] : fb) e.v2all[f] = x.failure ? NAN : x.v2[3];
    }
  }

  std::cout << "MB-flagged events only. v2 wrt Psi_2 (EventHeader). mean +- error of the mean." << std::endl;
  for (size_t c = 0; c < nc; ++c)
  {
    printf("\n b in [%4.1f, %4.1f) fm: %4.0f events | truth HIJING v2(E_T) %.4f +- %.4f (charged %.4f, neutral %.4f, phi at EMCal %.4f) | afterburner input %.4f | sEPD <cos2dPsi> %.3f\n",
           kBClass[c].first, kBClass[c].second, truth[c].n, truth[c].mx(), truth[c].ex(), tch[c].mx(), tneu[c].mx(), tcal[c].mx(), model[c].mx(), res[c].mx());
    printf("   %-16s %9s %9s %9s %9s | %7s %7s\n", "instance", "CEMC", "HCALIN", "HCALOUT", "ALL", "ALL/tr", "corr");
    for (auto &[f, s] : calo)
    {
      printf("   %-16s", f.c_str());
      for (int l = 0; l < 4; ++l) printf(" %9.4f", s[c][l].my());
      printf(" | %7.3f %7.3f   (ALL +- %.4f)\n", s[c][3].my() / truth[c].mx(), s[c][3].corr(), s[c][3].ey());
    }
  }
  printf("\n rejection bookkeeping (means over MB events):\n   %-16s %8s %9s %10s %10s %9s %8s\n", "instance", "regions", "masked", "HIJ E_T in", "emb E_T in", "converged", "failure");
  for (auto &[f, s] : book)
  {
    printf("   %-16s %8.2f %9.1f %10.3f %10.3f %9.3f %8.3f\n", f.c_str(), s[0].mx(), s[1].mx(), s[2].mx(), s[3].mx(), s[4].mx(), s[5].mx());
  }
}

void caloflow_check(const char *mb_files, const char *jet_files = "")
{
  std::map<std::pair<int, int>, Event> mb, jet;
  read_chain(mb_files, "MB HIJING", &mb);
  if (std::string(jet_files).empty()) return;
  read_chain(jet_files, "embedded", &jet);

  // same HIJING event with and without the embedded jet
  std::map<std::string, std::vector<Stat>> delta;
  for (const auto &f : kFlows) delta[f].assign(kBClass.size(), Stat());
  int nmatch = 0;
  for (const auto &[key, ej] : jet)
  {
    auto it = mb.find(key);
    if (it == mb.end()) continue;
    ++nmatch;
    for (size_t c = 0; c < kBClass.size(); ++c)
    {
      if (ej.b < kBClass[c].first || ej.b >= kBClass[c].second) continue;
      for (const auto &f : kFlows)
      {
        // every instance against the MB value of the same instance, and against MB CaloFlow
        auto a = ej.v2all.find(f);
        auto m = it->second.v2all.find(f == "CaloFlow_Truth" ? "CaloFlow" : f);
        if (a == ej.v2all.end() || m == it->second.v2all.end()) continue;
        const double d = a->second - m->second;
        delta[f][c].add(d, std::abs(d));
      }
    }
  }
  printf("\n==================== matched MB <-> embedded: %d events\n", nmatch);
  printf(" v2(ALL, embedded) - v2(ALL, MB) for the same HIJING event: mean (bias) and mean |.| (scatter)\n");
  printf(" (CaloFlow_Truth is compared with MB CaloFlow; MB has no truth jets)\n");
  for (size_t c = 0; c < kBClass.size(); ++c)
  {
    printf(" b in [%4.1f, %4.1f):", kBClass[c].first, kBClass[c].second);
    for (const auto &f : kFlows)
    {
      if (delta[f][c].n == 0) continue;
      printf("  %s %+.4f / %.4f", f.c_str(), delta[f][c].mx(), delta[f][c].my());
    }
    printf("  (%.0f events)\n", delta[kFlows[0]][c].n);
  }
}
