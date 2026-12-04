// PYTHIA pT-hat (HepMC event_scale) and process code of the embedded PYTHIA event versus the leading R = 0.4
// truth jet (|eta| < 1.1), for one Jet sample and one block of segments: the input of the Jet10 / Jet20
// normalisation check (pthat_diag_plot.C).
//
//   pthat_diag <tree dir> <sample> <first segment> <n segments> <out.root>
//
// pT-hat and process come from DST_TRUTH_G4HIT (PHHepMCGenEventMap, the event with embedding id != 0); the
// leading jet from TREE_UECOMP_<sample>-NNNNN.root (tjet04). Events are paired by EventHeader sequence number.
// Output (unweighted, plus TParameter "nevents" = events read):
//   h2_lead_pthat   leading jet pT vs pT-hat (1 GeV x 1 GeV, 0-100)
//   h2_lead_proc    leading jet pT vs PYTHIA process code (0-200)
//   h_unmatched     events that could not be paired
#include <ffaobjects/EventHeader.h>
#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"
#include <HepMC/GenEvent.h>
#pragma GCC diagnostic pop

#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TParameter.h>
#include <TString.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>

int main(int argc, char **argv)
{
  if (argc < 6)
  {
    printf("usage: %s <tree dir> <sample> <first> <n> <out.root>\n", argv[0]);
    return 1;
  }
  const char *treedir = argv[1];
  const int sample = atoi(argv[2]);
  const int first = atoi(argv[3]);
  const int nseg = atoi(argv[4]);

  TH2D h2_lead_pthat("h2_lead_pthat", Form("Jet%d;p_{T,lead} (GeV);#hat{p}_{T} (GeV)", sample), 100, 0, 100, 100, 0, 100);
  TH2D h2_lead_proc("h2_lead_proc", Form("Jet%d;p_{T,lead} (GeV);PYTHIA process code", sample), 100, 0, 100, 200, 0, 200);
  TH1D h_unmatched("h_unmatched", "events not paired;segment;events", nseg, first, first + nseg);
  double nevents = 0;

  for (int s = first; s < first + nseg; ++s)
  {
    // leading jet per event sequence number from the tree
    std::map<int, float> lead_by_evt;
    {
      TFile ft(Form("%s/jet%d/TREE_UECOMP_jet%d-%05d.root", treedir, sample, sample, s));
      auto *t = dynamic_cast<TTree *>(ft.Get("T"));
      if (!t)
      {
        printf("jet%d segment %d: no tree\n", sample, s);
        continue;
      }
      int evt = 0;
      std::vector<float> *pt = nullptr, *eta = nullptr;
      t->SetBranchStatus("*", false);
      for (const char *b : {"evt", "tjet04_pt", "tjet04_eta"})
      {
        t->SetBranchStatus(b, true);
      }
      t->SetBranchAddress("evt", &evt);
      t->SetBranchAddress("tjet04_pt", &pt);
      t->SetBranchAddress("tjet04_eta", &eta);
      for (Long64_t i = 0; i < t->GetEntries(); ++i)
      {
        t->GetEntry(i);
        float lead = 0;
        for (size_t j = 0; j < pt->size(); ++j)
        {
          if (std::abs((*eta)[j]) < 1.1 && (*pt)[j] > lead)
          {
            lead = (*pt)[j];
          }
        }
        lead_by_evt[evt] = lead;
      }
    }

    TFile *F = TFile::Open(Form("/sphenix/lustre01/sphnxpro/mdc2/js_pp200_signal/embed_auau_nopileup/g4hits/0_20fm/run0031/jet%d/"
                                "DST_TRUTH_G4HIT_pythia8_Jet%d_sHijing_0_20fm-0000000031-%06d.root", sample, sample, s));
    if (!F || F->IsZombie())
    {
      printf("jet%d segment %d: no DST\n", sample, s);
      continue;
    }
    auto *T = dynamic_cast<TTree *>(F->Get("T"));
    if (!T)
    {
      F->Close();
      continue;
    }
    T->SetBranchStatus("*", false);
    T->SetBranchStatus("DST#PHHepMCGenEventMap*", true);
    T->SetBranchStatus("DST#EventHeader*", true);
    PHHepMCGenEventMap *m = nullptr;
    EventHeader *hdr = nullptr;
    T->SetBranchAddress("DST#PHHepMCGenEventMap", &m);
    T->SetBranchAddress("DST#EventHeader", &hdr);
    for (Long64_t i = 0; i < T->GetEntries(); ++i)
    {
      T->GetEntry(i);
      ++nevents;
      const int evt = hdr ? hdr->get_EvtSequence() : -1;
      auto it = lead_by_evt.find(evt);
      if (it == lead_by_evt.end())
      {
        h_unmatched.Fill(s);
        continue;
      }
      double pthat = -1;
      int proc = -1;
      for (auto &e : *m)
      {
        if (e.second->get_embedding_id() == 0 || !e.second->getEvent())
        {
          continue;
        }
        pthat = e.second->getEvent()->event_scale();
        proc = e.second->getEvent()->signal_process_id();
      }
      h2_lead_pthat.Fill(it->second + 1e-4, pthat);
      h2_lead_proc.Fill(it->second + 1e-4, proc + 0.5);
    }
    F->Close();
    delete F;
  }

  TFile out(argv[5], "RECREATE");
  h2_lead_pthat.Write();
  h2_lead_proc.Write();
  h_unmatched.Write();
  TParameter<double>("nevents", nevents).Write();
  out.Close();
  printf("pthat_diag: jet%d segments %d-%d: %.0f events, %.0f unpaired -> %s\n", sample, first, first + nseg - 1, nevents, h_unmatched.GetEntries(), argv[5]);
  return 0;
}
