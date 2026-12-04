// Leading R = 0.4 truth jet (|eta| < 1.1) pT of one Jet sample over one block of segments, no window and no
// weight: the input of page 4 of plot_truth_spectra.C, made in parallel (stitch_part.sh rawhist).
//
//   root -l -b -q 'raw_lead_hist.C+("<tree dir>", sample, first, nseg, "<out.root>")'
//
// Writes TH1D "raw_jet<sample>" (1 GeV bins, 0-100 GeV; events without a jet in the overflow-free bin 0-1)
// and TParameter<double> "nevents" (all events read, the N of the sample's weight sigma_eff / N).
#include <TChain.h>
#include <TFile.h>
#include <TH1D.h>
#include <TParameter.h>
#include <TString.h>

#include <cmath>
#include <cstdio>
#include <iostream>
#include <vector>

void raw_lead_hist(const char *treedir, int sample, int first, int nseg, const char *outfile)
{
  TChain ch("T");
  for (int i = first; i < first + nseg; ++i)
  {
    const TString f = Form("%s/jet%d/TREE_UECOMP_jet%d-%05d.root", treedir, sample, sample, i);
    if (FILE *fp = fopen(f.Data(), "r"))
    {
      fclose(fp);
      ch.Add(f);
    }
  }
  ch.SetBranchStatus("*", false);
  ch.SetBranchStatus("tjet04_pt", true);
  ch.SetBranchStatus("tjet04_eta", true);
  std::vector<float> *pt = nullptr;
  std::vector<float> *eta = nullptr;
  ch.SetBranchAddress("tjet04_pt", &pt);
  ch.SetBranchAddress("tjet04_eta", &eta);

  TH1D h(Form("raw_jet%d", sample), Form("Jet%d, leading R=0.4 truth jet |#eta|<1.1, unweighted;p_{T} (GeV);events", sample), 100, 0, 100);
  h.Sumw2();
  const Long64_t n = ch.GetEntries();
  for (Long64_t i = 0; i < n; ++i)
  {
    ch.GetEntry(i);
    float lead = 0;
    for (size_t j = 0; j < pt->size(); ++j)
    {
      if (std::abs((*eta)[j]) < 1.1 && (*pt)[j] > lead)
      {
        lead = (*pt)[j];
      }
    }
    h.Fill(lead + 1e-4);
  }
  TFile out(outfile, "RECREATE");
  h.Write();
  TParameter<double> nev("nevents", static_cast<double>(n));
  nev.Write();
  out.Close();
  std::cout << "raw_lead_hist: jet" << sample << " segments " << first << "-" << first + nseg - 1 << ": " << n << " events -> " << outfile << std::endl;
}
