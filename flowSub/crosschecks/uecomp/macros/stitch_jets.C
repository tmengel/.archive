// Stitch the PYTHIA8 Jet10 / Jet20 / Jet30 embedded UECompTree samples into one weighted tree.
//
//   root -l -b -q 'stitch_jets.C+("<tree dir>", "<xsec.txt>", "<out.root>", firstSegment, nSegments)'
//   root -l -b -q 'stitch_jets.C+("<tree dir>", "<xsec.txt>", "<part.root>", firstSegment, nSegments, 1.1, sample)'
//
// The second form processes one sample over one block of segments (a part of the distributed stitching,
// run_stitch_chain.sh). N_events of the weight is then the sample's total over all blocks, which
// combine_xsec.py writes into <xsec.txt> (n_tree_events), so the parts carry the same weights as one job.
//
// <tree dir> holds jet10/ jet20/ jet30/ with TREE_UECOMP_<sample>-NNNNN.root; <xsec.txt> is written by
// uecomp_xsec (sigma_eff per sample from PHGenIntegral).
//
// Each sample is used only where its generator filter (an R = 0.4 particle jet, |eta| < 1.5 particles,
// pT > 10 / 20 / 30 GeV) is fully efficient and the samples do not overlap. The event is classified by
// its leading R = 0.4 truth jet with |eta| < 1.1 (all its constituents are inside the filter's |eta| < 1.5):
//     Jet10: 10 <= pT_lead < 20,   Jet20: 20 <= pT_lead < 30,   Jet30: pT_lead >= 30 GeV
// by default; the edges are the last three arguments (edge10, edge20, edge30).
// Events outside their sample's window are dropped. Every kept event gets
//     weight = sigma_eff(sample) / N_events(sample)      [pb]
// with N_events = all events of that sample in the input (before the window), so sum(weight) over a
// window is the cross section of that phase space and histograms filled with the weight are in pb.
//
// The output tree "T" has every UECompTree branch plus
//     stitch_sample (10, 20, 30), weight (pb), lead_pt, lead_eta (the classifying truth jet)
// and a TNamed "stitch_info" with the cross sections, event counts and windows.
#include <TChain.h>
#include <TFile.h>
#include <TNamed.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

void stitch_jets(const char *treedir = "/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/v001_10092026",
                 const char *xsecfile = "xsec.txt",
                 const char *outfile = "TREE_UECOMP_jets_stitched.root",
                 int first = 0, int nseg = 1000, float lead_eta_max = 1.1, int only_sample = 0,
                 float edge10 = 10, float edge20 = 20, float edge30 = 30)
{
  const std::vector<int> samples = only_sample > 0 ? std::vector<int>{only_sample} : std::vector<int>{10, 20, 30};
  // window edges: Jet10 [edge10, edge20), Jet20 [edge20, edge30), Jet30 [edge30, inf)
  const std::map<int, std::pair<float, float>> window = {{10, {edge10, edge20}}, {20, {edge20, edge30}}, {30, {edge30, 1e9}}};

  // ---- cross sections
  std::map<int, double> xsec;
  std::map<int, long long> ntree_total;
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
      double n, lumi, sig;
      ss >> name >> nf >> n >> lumi >> sig;
      xsec[std::stoi(name.substr(3))] = sig;
      double rms = 0;
      long long nt = 0;
      if (ss >> rms >> nt)
      {
        ntree_total[std::stoi(name.substr(3))] = nt;
      }
    }
  }
  for (int s : samples)
  {
    if (!xsec.count(s))
    {
      std::cout << "stitch_jets: no cross section for jet" << s << " in " << xsecfile << std::endl;
      return;
    }
  }

  // ---- inputs: one chain over all samples, in sample order
  TChain chain("T");
  std::map<int, Long64_t> nevt;
  for (int s : samples)
  {
    TChain one("T");
    for (int i = first; i < first + nseg; ++i)
    {
      const TString f = Form("%s/jet%d/TREE_UECOMP_jet%d-%05d.root", treedir, s, s, i);
      if (FILE *fp = fopen(f.Data(), "r"))
      {
        fclose(fp);
        one.Add(f);
        chain.Add(f);
      }
    }
    nevt[s] = one.GetEntries();
    if (only_sample > 0)
    {
      if (ntree_total[s] <= 0)
      {
        std::cout << "stitch_jets: per-sample mode needs n_tree_events for jet" << s << " in " << xsecfile << std::endl;
        return;
      }
      nevt[s] = ntree_total[s];  // the whole sample, not just this block
    }
    printf("jet%d: %d files, %lld events, sigma_eff %.6g pb -> weight %.6g pb\n", s, one.GetNtrees(), nevt[s], xsec[s], xsec[s] / nevt[s]);
  }

  std::vector<float> *tpt = nullptr;
  std::vector<float> *teta = nullptr;
  chain.SetBranchAddress("tjet04_pt", &tpt);
  chain.SetBranchAddress("tjet04_eta", &teta);

  // the full sample is > 100 GB, ROOT's default maximum tree size, past which it would switch to a new file
  TTree::SetMaxTreeSize(2000000000000LL);
  TFile fout(outfile, "RECREATE");
  TTree *out = chain.CloneTree(0);
  int stitch_sample = 0;
  float weight = 0;
  float lead_pt = 0;
  float lead_eta = 0;
  out->Branch("stitch_sample", &stitch_sample, "stitch_sample/I");
  out->Branch("weight", &weight, "weight/F");
  out->Branch("lead_pt", &lead_pt, "lead_pt/F");
  out->Branch("lead_eta", &lead_eta, "lead_eta/F");

  std::map<int, Long64_t> nkept, nbelow, nabove;
  std::map<int, double> sumw;
  int cur_tree = -1;
  int cur_sample = 0;
  const Long64_t ntot = chain.GetEntries();
  for (Long64_t i = 0; i < ntot; ++i)
  {
    if (chain.LoadTree(i) < 0)
    {
      break;
    }
    if (chain.GetTreeNumber() != cur_tree)
    {
      cur_tree = chain.GetTreeNumber();
      const std::string fname = chain.GetFile()->GetName();
      cur_sample = 0;
      for (int s : samples)
      {
        if (fname.find(Form("/TREE_UECOMP_jet%d-", s)) != std::string::npos)
        {
          cur_sample = s;
        }
      }
    }
    chain.GetEntry(i);
    lead_pt = 0;
    lead_eta = NAN;
    for (size_t j = 0; j < tpt->size(); ++j)
    {
      if (std::abs((*teta)[j]) < lead_eta_max && (*tpt)[j] > lead_pt)
      {
        lead_pt = (*tpt)[j];
        lead_eta = (*teta)[j];
      }
    }
    const auto [lo, hi] = window.at(cur_sample);
    if (lead_pt < lo)
    {
      ++nbelow[cur_sample];
      continue;
    }
    if (lead_pt >= hi)
    {
      ++nabove[cur_sample];
      continue;
    }
    stitch_sample = cur_sample;
    weight = static_cast<float>(xsec[cur_sample] / nevt[cur_sample]);
    out->Fill();
    ++nkept[cur_sample];
    sumw[cur_sample] += weight;
    if (i % 100000 == 0)
    {
      printf("  %lld / %lld\n", i, ntot);
    }
  }

  std::ostringstream info;
  info << "leading R=0.4 truth jet |eta| < " << lead_eta_max << "; segments " << first << "-" << first + nseg - 1 << "\n";
  for (int s : samples)
  {
    const auto [lo, hi] = window.at(s);
    info << "jet" << s << ": sigma_eff " << xsec[s] << " pb, N " << nevt[s] << ", weight " << xsec[s] / nevt[s] << " pb, window ["
         << lo << ", " << (hi > 1e8 ? std::string("inf") : std::string(Form("%g", hi))) << ") GeV, kept " << nkept[s] << ", below " << nbelow[s]
         << ", above " << nabove[s] << ", sum of weights " << sumw[s] << " pb\n";
  }
  std::cout << info.str();
  TNamed meta("stitch_info", info.str().c_str());
  fout.cd();
  meta.Write();
  out->Write();
  fout.Close();
  std::cout << "stitch_jets: wrote " << outfile << std::endl;
}
