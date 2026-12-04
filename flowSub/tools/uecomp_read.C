// Minimal reader for the UECompTree trees (TREE_UECOMP_<sample>-NNNNN.root, tree "T").
// Connects every branch to a variable and loops over the events; it does nothing else, so it is
// a template to copy and add an analysis to. Branches missing from a file (MB has no truth jets and
// no embedded-tower branches) are skipped and keep their defaults.
//
//   root -l -b -q 'tools/uecomp_read.C("<file or wildcard>", nEvents)'
//   root -l -b -q 'tools/uecomp_read.C+("/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/v001_10092026/jet30/TREE_UECOMP_jet30-0000*.root")'
//
// Conventions (see docs/REFERENCE.md, "Background-method comparison tree"):
//   layers 0 = EMCal (retowered onto the IHCal grid), 1 = IHCal, 2 = OHCal; 24 eta x 64 phi towers
//   flat UE arrays [layer * 24 + ieta]; CaloFlow slots [4] = CEMC, HCALIN, HCALOUT, ALL;
//   CaloFlow harmonics [slot * 6 + n - 1], n = 1..6; truth surfaces [4] = vertex, EMCal, IHCal, OHCal faces;
//   sEPD [3] = S, N, NS; centile is a fraction (0.1 = 10 %).
#include <TChain.h>
#include <TROOT.h>

#include <iostream>
#include <string>
#include <vector>

namespace uecomp
{
  constexpr int kNLayer = 3;
  constexpr int kNEta = 24;
  constexpr int kNSlot = 4;
  constexpr int kMaxQn = 6;
  constexpr int kNSurf = 4;

  // seeds of one method and their constituent towers (con_seed = index of the seed)
  struct Seeds
  {
    std::vector<float> *pt{nullptr}, *eta{nullptr}, *phi{nullptr}, *e{nullptr}, *prop{nullptr};
    std::vector<int> *src{nullptr}, *ncon{nullptr};
    std::vector<int> *con_seed{nullptr}, *con_layer{nullptr}, *con_ch{nullptr}, *con_ieta{nullptr}, *con_iphi{nullptr};
    std::vector<float> *con_e{nullptr}, *con_eta{nullptr}, *con_phi{nullptr};
  };

  // one CaloFlowReco instance
  struct Flow
  {
    int failure{1}, niter{0}, converged{0};
    float psi2_calo{0};
    float q2x[kNSlot]{}, q2y[kNSlot]{}, q2err[kNSlot]{}, sumE[kNSlot]{};
    int nmask[kNSlot]{};
    float v2_rp[kNSlot]{}, v2_sepd[kNSlot]{}, v2_calo[kNSlot]{};
    float qnx[kNSlot * kMaxQn]{}, qny[kNSlot * kMaxQn]{};
    // excluded regions
    std::vector<float> *reg_eta{nullptr}, *reg_phi{nullptr}, *reg_et{nullptr}, *reg_sig{nullptr};
    std::vector<int> *reg_src{nullptr};
    // seed-window towers of the internal regions (rt_reg = index of the region)
    std::vector<int> *rt_reg{nullptr}, *rt_layer{nullptr}, *rt_ch{nullptr}, *rt_ieta{nullptr}, *rt_iphi{nullptr};
    std::vector<float> *rt_e{nullptr}, *rt_ue{nullptr}, *rt_eta{nullptr}, *rt_phi{nullptr};
    // UE model: ring constant a (mean UE energy per tower, unmodulated) per layer and eta ring
    std::vector<int> *ring_layer{nullptr}, *ring_ieta{nullptr}, *ring_nused{nullptr}, *ring_fitted{nullptr};
    std::vector<float> *ring_eta{nullptr}, *ring_a{nullptr};
  };

  // one TowerBackground (UE per layer and eta strip)
  struct Bkg
  {
    float ue[kNLayer * kNEta]{};
    float v2{0}, psi2{0};
    int nstrips{0}, failure{1};
  };

  // truth flow at the vertex and the calorimeter faces
  struct Surf
  {
    float n[kNSurf]{}, sumET[kNSurf]{};
    float q2x_N[kNSurf]{}, q2y_N[kNSurf]{}, v2_N[kNSurf]{}, psi2_N[kNSurf]{};
    float q2x_ET[kNSurf]{}, q2y_ET[kNSurf]{}, v2_ET[kNSurf]{}, psi2_ET[kNSurf]{};
  };

  // truth jets and their constituent particles (con_jet = index of the jet)
  struct TruthJets
  {
    std::vector<float> *pt{nullptr}, *eta{nullptr}, *phi{nullptr}, *e{nullptr}, *m{nullptr};
    std::vector<int> *ncon{nullptr};
    std::vector<int> *con_jet{nullptr}, *con_pid{nullptr}, *con_embed{nullptr};
    std::vector<float> *con_pt{nullptr}, *con_eta{nullptr}, *con_phi{nullptr}, *con_e{nullptr};
  };

  struct Event
  {
    // event
    int segment{0}, run{0}, evt{0}, cent{0}, is_minbias{0};
    float zvtx{0}, centile{0}, mbd_q_N{0}, mbd_q_S{0};
    float calo_sumET[kNLayer]{};
    // truth event (EventHeader)
    float b{0}, ecc{0};
    int npart{0}, ncoll{0};
    float psi_rp[6]{};  // psi_rp[1] = Psi_2^RP
    // sEPD
    float sepd_psi2[3]{}, sepd_q2x[3]{}, sepd_q2y[3]{};

    // seeds: iterative 1st iteration (prop = D), 2nd iteration (subtracted pT; constituents of the raw jet),
    // per-layer rho (src = layer, prop = signed sum E_T)
    Seeds iter1, iter2, rho;
    // CaloFlow internal rejection and no rejection
    Flow cf, cfnorej;
    // UE: iterative 1st, 2nd, 2nd with the calorimeter plane, per-layer rho
    Bkg iter1_bkg, iter2_bkg, iter2c_bkg, rho_bkg;
    // iterative v2: nominal (its own plane) and projected on the RP, sEPD and calorimeter planes
    float iter_psi2_nominal{0}, iter_v2_nominal{0}, iter_psi2_calo{0};
    float iter_v2_rp{0}, iter_v2_sepd{0}, iter_v2_calo{0};
    int iter_failure{1};
    // per-layer rho
    float rho_rho[kNLayer]{}, rho_sigma[kNLayer]{};
    // truth flow, HIJING and embedded
    int has_truth{0};
    Surf hij, emb;
    // truth jets (embedded samples)
    TruthJets tjet04, tjet02;
    // embedded (PYTHIA) energy per tower (embedded samples)
    int g4_nhits{0}, g4_nhits_noparticle{0};
    std::vector<int> *emb_tower_layer{nullptr}, *emb_tower_ieta{nullptr}, *emb_tower_iphi{nullptr};
    std::vector<float> *emb_tower_g4_all{nullptr}, *emb_tower_g4_emb{nullptr}, *emb_tower_e_reco{nullptr}, *emb_tower_e_emb{nullptr};
  };

  int g_nbound = 0;
  std::vector<std::string> g_missing;

  // connect one branch if it exists (not "bind": that clashes with std::bind in the interpreter)
  template <class T>
  void connect(TChain &t, const std::string &name, T *addr)
  {
    if (!t.GetBranch(name.c_str()))
    {
      g_missing.push_back(name);
      return;
    }
    t.SetBranchStatus(name.c_str(), true);
    t.SetBranchAddress(name.c_str(), addr);
    ++g_nbound;
  }

  void bind_seeds(TChain &t, const std::string &p, Seeds &s)
  {
    connect(t, p + "_pt", &s.pt);
    connect(t, p + "_eta", &s.eta);
    connect(t, p + "_phi", &s.phi);
    connect(t, p + "_e", &s.e);
    connect(t, p + "_prop", &s.prop);
    connect(t, p + "_src", &s.src);
    connect(t, p + "_ncon", &s.ncon);
    connect(t, p + "_con_seed", &s.con_seed);
    connect(t, p + "_con_layer", &s.con_layer);
    connect(t, p + "_con_ch", &s.con_ch);
    connect(t, p + "_con_ieta", &s.con_ieta);
    connect(t, p + "_con_iphi", &s.con_iphi);
    connect(t, p + "_con_e", &s.con_e);
    connect(t, p + "_con_eta", &s.con_eta);
    connect(t, p + "_con_phi", &s.con_phi);
  }

  void bind_flow(TChain &t, const std::string &p, Flow &f)
  {
    connect(t, p + "_failure", &f.failure);
    connect(t, p + "_niter", &f.niter);
    connect(t, p + "_converged", &f.converged);
    connect(t, p + "_psi2_calo", &f.psi2_calo);
    connect(t, p + "_q2x", f.q2x);
    connect(t, p + "_q2y", f.q2y);
    connect(t, p + "_q2err", f.q2err);
    connect(t, p + "_sumE", f.sumE);
    connect(t, p + "_nmask", f.nmask);
    connect(t, p + "_v2_rp", f.v2_rp);
    connect(t, p + "_v2_sepd", f.v2_sepd);
    connect(t, p + "_v2_calo", f.v2_calo);
    connect(t, p + "_qnx", f.qnx);
    connect(t, p + "_qny", f.qny);
    connect(t, p + "_reg_eta", &f.reg_eta);
    connect(t, p + "_reg_phi", &f.reg_phi);
    connect(t, p + "_reg_et", &f.reg_et);
    connect(t, p + "_reg_sig", &f.reg_sig);
    connect(t, p + "_reg_src", &f.reg_src);
    connect(t, p + "_rt_reg", &f.rt_reg);
    connect(t, p + "_rt_layer", &f.rt_layer);
    connect(t, p + "_rt_ch", &f.rt_ch);
    connect(t, p + "_rt_ieta", &f.rt_ieta);
    connect(t, p + "_rt_iphi", &f.rt_iphi);
    connect(t, p + "_rt_e", &f.rt_e);
    connect(t, p + "_rt_ue", &f.rt_ue);
    connect(t, p + "_rt_eta", &f.rt_eta);
    connect(t, p + "_rt_phi", &f.rt_phi);
    connect(t, p + "_ring_layer", &f.ring_layer);
    connect(t, p + "_ring_ieta", &f.ring_ieta);
    connect(t, p + "_ring_eta", &f.ring_eta);
    connect(t, p + "_ring_a", &f.ring_a);
    connect(t, p + "_ring_nused", &f.ring_nused);
    connect(t, p + "_ring_fitted", &f.ring_fitted);
  }

  void bind_bkg(TChain &t, const std::string &p, Bkg &b)
  {
    connect(t, p + "_ue", b.ue);
    connect(t, p + "_v2", &b.v2);
    connect(t, p + "_psi2", &b.psi2);
    connect(t, p + "_nstrips", &b.nstrips);
    connect(t, p + "_failure", &b.failure);
  }

  void bind_surf(TChain &t, const std::string &p, Surf &s)
  {
    connect(t, p + "_surf_n", s.n);
    connect(t, p + "_surf_sumET", s.sumET);
    connect(t, p + "_surf_q2x_N", s.q2x_N);
    connect(t, p + "_surf_q2y_N", s.q2y_N);
    connect(t, p + "_surf_v2_N", s.v2_N);
    connect(t, p + "_surf_psi2_N", s.psi2_N);
    connect(t, p + "_surf_q2x_ET", s.q2x_ET);
    connect(t, p + "_surf_q2y_ET", s.q2y_ET);
    connect(t, p + "_surf_v2_ET", s.v2_ET);
    connect(t, p + "_surf_psi2_ET", s.psi2_ET);
  }

  void bind_tjets(TChain &t, const std::string &p, TruthJets &j)
  {
    connect(t, p + "_pt", &j.pt);
    connect(t, p + "_eta", &j.eta);
    connect(t, p + "_phi", &j.phi);
    connect(t, p + "_e", &j.e);
    connect(t, p + "_m", &j.m);
    connect(t, p + "_ncon", &j.ncon);
    connect(t, p + "_con_jet", &j.con_jet);
    connect(t, p + "_con_pid", &j.con_pid);
    connect(t, p + "_con_embed", &j.con_embed);
    connect(t, p + "_con_pt", &j.con_pt);
    connect(t, p + "_con_eta", &j.con_eta);
    connect(t, p + "_con_phi", &j.con_phi);
    connect(t, p + "_con_e", &j.con_e);
  }

  void bind_all(TChain &t, Event &ev)
  {
    t.SetBranchStatus("*", false);
    connect(t, "segment", &ev.segment);
    connect(t, "run", &ev.run);
    connect(t, "evt", &ev.evt);
    connect(t, "zvtx", &ev.zvtx);
    connect(t, "cent", &ev.cent);
    connect(t, "centile", &ev.centile);
    connect(t, "is_minbias", &ev.is_minbias);
    connect(t, "mbd_q_N", &ev.mbd_q_N);
    connect(t, "mbd_q_S", &ev.mbd_q_S);
    connect(t, "calo_sumET", ev.calo_sumET);
    connect(t, "b", &ev.b);
    connect(t, "npart", &ev.npart);
    connect(t, "ncoll", &ev.ncoll);
    connect(t, "ecc", &ev.ecc);
    connect(t, "psi_rp", ev.psi_rp);
    connect(t, "sepd_psi2", ev.sepd_psi2);
    connect(t, "sepd_q2x", ev.sepd_q2x);
    connect(t, "sepd_q2y", ev.sepd_q2y);

    bind_seeds(t, "iter1", ev.iter1);
    bind_seeds(t, "iter2", ev.iter2);
    bind_seeds(t, "rho", ev.rho);

    bind_flow(t, "cf", ev.cf);
    bind_flow(t, "cfnorej", ev.cfnorej);

    bind_bkg(t, "iter1_bkg", ev.iter1_bkg);
    bind_bkg(t, "iter2_bkg", ev.iter2_bkg);
    bind_bkg(t, "iter2c_bkg", ev.iter2c_bkg);
    bind_bkg(t, "rho_bkg", ev.rho_bkg);

    connect(t, "iter_psi2_nominal", &ev.iter_psi2_nominal);
    connect(t, "iter_v2_nominal", &ev.iter_v2_nominal);
    connect(t, "iter_psi2_calo", &ev.iter_psi2_calo);
    connect(t, "iter_v2_rp", &ev.iter_v2_rp);
    connect(t, "iter_v2_sepd", &ev.iter_v2_sepd);
    connect(t, "iter_v2_calo", &ev.iter_v2_calo);
    connect(t, "iter_failure", &ev.iter_failure);

    connect(t, "rho_rho", ev.rho_rho);
    connect(t, "rho_sigma", ev.rho_sigma);

    connect(t, "has_truth", &ev.has_truth);
    bind_surf(t, "hij", ev.hij);
    bind_surf(t, "emb", ev.emb);

    bind_tjets(t, "tjet04", ev.tjet04);
    bind_tjets(t, "tjet02", ev.tjet02);

    connect(t, "g4_nhits", &ev.g4_nhits);
    connect(t, "g4_nhits_noparticle", &ev.g4_nhits_noparticle);
    connect(t, "emb_tower_layer", &ev.emb_tower_layer);
    connect(t, "emb_tower_ieta", &ev.emb_tower_ieta);
    connect(t, "emb_tower_iphi", &ev.emb_tower_iphi);
    connect(t, "emb_tower_g4_all", &ev.emb_tower_g4_all);
    connect(t, "emb_tower_g4_emb", &ev.emb_tower_g4_emb);
    connect(t, "emb_tower_e_reco", &ev.emb_tower_e_reco);
    connect(t, "emb_tower_e_emb", &ev.emb_tower_e_emb);
  }

  size_t len(const std::vector<float> *v) { return v ? v->size() : 0; }
}  // namespace uecomp

void uecomp_read(const char *input = "/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/v001_10092026/jet30/TREE_UECOMP_jet30-00000.root",
                 Long64_t nEvents = -1)
{
  using namespace uecomp;
  TChain t("T");
  const int nfiles = t.Add(input);
  if (nfiles == 0)
  {
    std::cout << "uecomp_read: no files match " << input << std::endl;
    return;
  }

  Event ev;
  bind_all(t, ev);
  const int nbranches = t.GetListOfBranches() ? t.GetListOfBranches()->GetEntries() : 0;
  std::cout << "uecomp_read: " << nfiles << " file(s), " << t.GetEntries() << " events; " << g_nbound << " of "
            << nbranches << " branches connected";
  if (!g_missing.empty())
  {
    std::cout << ", " << g_missing.size() << " not in this sample (e.g. " << g_missing.front() << ")";
  }
  std::cout << std::endl;

  const Long64_t n = (nEvents < 0) ? t.GetEntries() : std::min(nEvents, t.GetEntries());
  for (Long64_t i = 0; i < n; ++i)
  {
    t.GetEntry(i);

    // ---- your analysis here ----

    if (i < 3)
    {
      std::cout << "  seg " << ev.segment << " evt " << ev.evt << ": centile " << ev.centile << ", z " << ev.zvtx
                << " | seeds iter1/iter2/rho " << len(ev.iter1.pt) << "/" << len(ev.iter2.pt) << "/" << len(ev.rho.pt)
                << ", CaloFlow regions " << len(ev.cf.reg_eta)
                << " | v2(RP): iterative " << ev.iter_v2_rp << ", CaloFlow ALL " << ev.cf.v2_rp[3]
                << ", HIJING truth at the EMCal face " << ev.hij.v2_N[1]
                << " | truth jets R=0.4 " << len(ev.tjet04.pt) << ", embedded towers " << len(ev.emb_tower_e_emb) << std::endl;
    }
  }
  std::cout << "uecomp_read: read " << n << " events" << std::endl;
}
