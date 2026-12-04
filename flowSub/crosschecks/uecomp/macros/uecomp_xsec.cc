// Effective cross sections of the MDC2 run-31 PYTHIA8 JetN-embedded samples, from the PHGenIntegral run node
// that PHPythia8 writes: sigma_eff = sum N_processed / sum integrated luminosity over the segments used, i.e.
// the generator cross section times the efficiency of the sample's truth-jet filter (PHPy8JetTrigger,
// R = 0.4, |eta| < 1.5 particles, pT > 10 / 20 / 30 GeV).
//
//   uecomp_xsec <first segment> <n segments> <out.txt> [sample: 10|20|30, default all] [UECompTree dir]
//
// One line per sample:
//   jetN  n_files  N_processed  lumi_pb^-1  sum_xs  sum_xs2  n_tree_events
// sum_xs, sum_xs2: sums over files of the per-file cross section and its square (for the file-to-file rms);
// n_tree_events: events in the UECompTree files of the same segments (if a tree dir is given, else 0).
// Blocks are added with combine_xsec.py, which writes sigma_eff = sum N / sum L.
#include <phhepmc/PHGenIntegral.h>

#include <TChain.h>
#include <TFile.h>
#include <TString.h>
#include <TTree.h>

#include <cstdio>
#include <cstdlib>
#include <vector>

int main(int argc, char **argv)
{
  if (argc < 4)
  {
    printf("usage: %s <first segment> <n segments> <out.txt> [sample] [UECompTree dir]\n", argv[0]);
    return 1;
  }
  const int first = atoi(argv[1]);
  const int nseg = atoi(argv[2]);
  std::vector<int> samples = {10, 20, 30};
  if (argc > 4 && atoi(argv[4]) > 0)
  {
    samples = {atoi(argv[4])};
  }
  const char *treedir = argc > 5 ? argv[5] : nullptr;

  FILE *out = fopen(argv[3], "w");
  fprintf(out, "# sample n_files N_processed lumi_pb^-1 sum_xs sum_xs2 n_tree_events   (segments %d-%d)\n", first, first + nseg - 1);
  for (int j : samples)
  {
    double N = 0, L = 0, s1 = 0, s2 = 0;
    int nf = 0;
    long long ntree = 0;
    for (int s = first; s < first + nseg; ++s)
    {
      const TString f = Form("/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal/embed_auau_nopileup/g4hits/0_20fm/run0031/jet%d/"
                             "DST_TRUTH_G4HIT_pythia8_Jet%d_sHijing_0_20fm-0000000031-%06d.root", j, j, s);
      TFile *F = TFile::Open(f);
      if (!F || F->IsZombie())
      {
        printf("Jet%d segment %d: cannot open\n", j, s);
        continue;
      }
      auto *t = dynamic_cast<TTree *>(F->Get("T1"));
      PHGenIntegral *g = nullptr;
      if (t)
      {
        t->SetBranchStatus("*", false);
        t->SetBranchStatus("RUN#PHGenIntegral*", true);
        t->SetBranchAddress("RUN#PHGenIntegral", &g);
        t->GetEntry(0);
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
      else
      {
        printf("Jet%d segment %d: no PHGenIntegral\n", j, s);
      }
      F->Close();
      delete F;
    }
    if (treedir)
    {
      TChain ch("T");
      for (int s = first; s < first + nseg; ++s)
      {
        const TString f = Form("%s/jet%d/TREE_UECOMP_jet%d-%05d.root", treedir, j, j, s);
        if (FILE *fp = fopen(f.Data(), "r"))
        {
          fclose(fp);
          ch.Add(f);
        }
      }
      ntree = ch.GetEntries();
    }
    fprintf(out, "jet%d %d %.0f %.10g %.10g %.10g %lld\n", j, nf, N, L, s1, s2, ntree);
    printf("jet%d: %d files, N %.0f, L %.6g pb^-1, sigma_eff %.6g pb, %lld tree events\n", j, nf, N, L, N / L, ntree);
  }
  fclose(out);
  return 0;
}
