// Summary of emcnat_ana.C: fraction of the achievable modulation gain, (MSE_none - MSE_f) / (MSE_none - MSE_oracle4), for
// the native vs retowered EMCal-only flow vectors, per 10 % class, random cones (rc) and truth-jet cones (jc).
//
//   root -l -b -q 'emcnat_sum.C("<mb.root>", "<jet20.root>")'
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>

#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

void emcnat_sum(const char *mbfile, const char *jetfile)
{
  const std::vector<std::string> flows = {"ret_all", "nat_all", "ret_all4", "nat_all4", "ret_cone2", "nat_cone2", "ret_cone24", "nat_cone24"};
  TFile fm(mbfile), fj(jetfile);
  TFile *F[2] = {&fm, &fj};
  auto mse = [](TH2D *h, int k)
  {
    TH1D *p = h->ProjectionX(Form("%s_%d", h->GetName(), k), (2 * k) + 1, (2 * k) + 2);
    const double m = p->GetMean(), r = p->GetRMS(), n = p->GetEffectiveEntries();
    delete p;
    return n > 20 ? (r * r) + (m * m) : NAN;
  };
  for (int s = 0; s < 2; ++s)
  {
    for (const char *cone : {"rc", "jc"})
    {
      if (s == 0 && std::string(cone) == "jc")
      {
        continue;
      }
      printf("==== %s, %s: gain per class 0-10 ... 60-70 %%  (none / oracle4 RMSE in the first line)\n", s ? "Jet20 (unweighted)" : "MB", std::string(cone) == "rc" ? "random cones" : "truth-jet cones");
      auto *hn = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_%s_none", cone)));
      auto *ho = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_%s_oracle4", cone)));
      printf("%-11s", "RMSE");
      for (int k = 0; k < 7; ++k)
      {
        printf("  %5.2f/%5.2f", std::sqrt(mse(hn, k)), std::sqrt(mse(ho, k)));
      }
      printf("\n");
      for (const auto &f : flows)
      {
        auto *h = dynamic_cast<TH2D *>(F[s]->Get(Form("h2_%s_%s", cone, f.c_str())));
        printf("%-11s", f.c_str());
        for (int k = 0; k < 7; ++k)
        {
          const double n = mse(hn, k), o = mse(ho, k), v = mse(h, k);
          printf("  %+11.2f", (n - o) > 0 ? (n - v) / (n - o) : NAN);
        }
        printf("\n");
      }
    }
    printf("==== %s: <|q_n^native - q_n^retowered|> / <|q_n^retowered|>, plain sums, classes 0-10 ... 60-70 %%\n", s ? "Jet20" : "MB");
    for (int n = 1; n <= 4; ++n)
    {
      auto *d = dynamic_cast<TProfile *>(F[s]->Get(Form("p1_dq%d", n)));
      auto *q = dynamic_cast<TProfile *>(F[s]->Get(Form("p1_q%dret", n)));
      printf("n = %d     ", n);
      for (int k = 0; k < 7; ++k)
      {
        const double dd = (d->GetBinContent((2 * k) + 1) + d->GetBinContent((2 * k) + 2)) / 2, qq = (q->GetBinContent((2 * k) + 1) + q->GetBinContent((2 * k) + 2)) / 2;
        printf("  %.4f/%.4f", dd, qq);
      }
      printf("\n");
    }
  }
}
