// Effective cross sections of the own embedding production (docs/EMBED_PRODUCTION.md) from the PHGenIntegral run
// node that PHPythia8 writes into every DST_EMBEDCALO file (run tree T1): sigma_eff = sum N_processed / sum L over
// the files read, i.e. the generator cross section times the efficiency of the jet trigger.
//
//   root -l -b -q 'embed_xsec.C+("<out.txt>", <files per trigger>)'
//
// One line per trigger: trigger n_files N_processed lumi_pb^-1 sigma_eff_pb rms_over_files_pb
#include <phhepmc/PHGenIntegral.h>

#include <TFile.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>

R__LOAD_LIBRARY(libphhepmc_io.so)

void embed_xsec(const char *outfile = "xsec_embed.txt", const int nfiles = 300)
{
  const char *base = "/sphenix/tg/tg01/jets/tmengel/hijing_emb";
  const char *triggers[7] = {"Jet10", "Jet15", "Jet20", "Jet30", "Jet40", "Jet50", "Detroit"};
  FILE *out = fopen(outfile, "w");
  fprintf(out, "# trigger n_files N_processed lumi_pb^-1 sigma_eff_pb rms_over_files_pb\n");
  for (const char *t : triggers)
  {
    double N = 0, L = 0, s1 = 0, s2 = 0;
    int nf = 0;
    // segments spread over the production: every 9500 / nfiles-th segment, half 0
    for (int k = 0; k < nfiles; ++k)
    {
      const int seg = (k * 9500) / nfiles;
      const TString f = Form("%s/%s/DST_EMBEDCALO_%s_sHijing_0_20fm-0000000031-%06d-0.root", base, t, t, seg);
      if (gSystem->AccessPathName(f)) continue;
      TFile *F = TFile::Open(f);
      if (!F || F->IsZombie()) continue;
      auto *tr = dynamic_cast<TTree *>(F->Get("T1"));
      PHGenIntegral *g = nullptr;
      if (tr)
      {
        tr->SetBranchStatus("*", false);
        tr->SetBranchStatus("RUN#PHGenIntegral*", true);
        tr->SetBranchAddress("RUN#PHGenIntegral", &g);
        tr->GetEntry(0);
      }
      if (g && g->get_Integrated_Lumi() > 0)
      {
        N += g->get_N_Processed_Event();
        L += g->get_Integrated_Lumi();
        const double xs = g->get_N_Processed_Event() / g->get_Integrated_Lumi();
        s1 += xs;
        s2 += xs * xs;
        ++nf;
      }
      F->Close();
      delete F;
    }
    const double mean = nf > 0 ? s1 / nf : 0, rms = nf > 1 ? std::sqrt(std::max(0.0, (s2 / nf) - (mean * mean))) : 0;
    fprintf(out, "%s %d %.0f %.10g %.10g %.6g\n", t, nf, N, L, L > 0 ? N / L : 0, rms);
    printf("%s: %d files, N %.0f, L %.6g pb^-1, sigma_eff %.6g pb (file rms %.3g)\n", t, nf, N, L, L > 0 ? N / L : 0, rms);
  }
  fclose(out);
}
