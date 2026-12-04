// Performance of the jet masking and of the flow determination in the CaloFlowTree output
// (Fun4All_CaloFlow_Sim.C campaign). One process handles a block of segments of one sample and
// writes histograms; condor/caloflow_ana.* runs it, hadd merges, caloflow_ana_summary.C plots.
//
//   caloflow_ana <tree dir> <sample> <first segment> <n segments> <output file> [base mode]
//
// <tree dir> is the campaign directory, <tree dir>/<sample>/psi2<mode>/TREE_CALOFLOW_<sample>_psi2<mode>-NNNNN.root.
// The <base mode> trees are analysed (default truth; data, which has no truth, is produced in sepd mode).
// Samples: mb, jetN (embedded, matched to mb), anything else (e.g. data54912) = no MB partner; truth
// quantities are simply absent (NaN) in data and leave their histograms empty. The three Psi2 modes differ only in <node>_psi2, _psi2_src and _v2,
// so v2 for every plane is recomputed from q2 here; the sepd- and calo-mode trees are only opened to
// check that their stored v2 is that same projection (h_modecheck). For jet samples the MB tree of the
// same segment is opened too: same HIJING events, so v2(embedded) - v2(MB) per event is the effect
// of the embedded jet that the masking left in.
//
// Event selection: is_minbias and |zvtx| < 60 cm. Centrality = `cent` (MBD, %).
// Planes: RP = truth Psi_2 (EventHeader), SEPD = sEPD north+south, SELF = the slot's own calo plane (|q2|).
// Slots: 0 CEMC, 1 HCALIN, 2 HCALOUT, 3 ALL.
//
// Added 2026-10-02: per-event v2 distributions and the fraction of events with v2 < 0 / |q2| > 0.5;
// residuals v2(calo) - v2(truth) and Psi2(calo) - Psi2(truth plane | particles' own plane | sEPD);
// masking: subleading jet, distance of each truth jet to the nearest region, region pointing and E_T vs
// jet pT, purity vs significance, unmatched regions per event, |dv2| with the leading jet found / missed.
#include <TFile.h>
#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TString.h>
#include <TSystem.h>
#include <TTree.h>

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <iostream>
#include <map>
#include <memory>
#include <string>
#include <vector>

namespace
{
  constexpr int kNSlot = 4;
  constexpr int kMaxPt = 32;
  constexpr int kNCentBins = 10;  // 10 % classes
  const char *kSlot[kNSlot] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
  const char *kPlane[3] = {"rp", "sepd", "self"};
  // classes for the event-by-event 2D histograms
  const std::vector<std::pair<int, int>> kCentClass = {{0, 10}, {10, 30}, {30, 50}, {50, 80}};
  const std::vector<std::string> kInstances = {"CaloFlow", "CaloFlow_NoRej", "CaloFlow_Iter", "CaloFlow_Truth"};
  const float kTruthJetMatchR = 0.4;
  const float kTruthJetPtMin = 5.0;

  // difference of two second-order planes, folded into (-pi/2, pi/2]
  float dpsi2(float a, float b)
  {
    const float d = a - b;
    return 0.5F * std::atan2(std::sin(2 * d), std::cos(2 * d));
  }

  float dphi(float a, float b)
  {
    float d = a - b;
    while (d > M_PI) d -= 2 * M_PI;
    while (d <= -M_PI) d += 2 * M_PI;
    return d;
  }

  struct Inst
  {
    std::string name;
    int failure = 1, niter = 0, converged = 0, mask_shape = 0, nexcl = 0;
    float mask_R = 0, hijm = NAN, embm = NAN;
    float v2[kNSlot]{}, q2x[kNSlot]{}, q2y[kNSlot]{}, q2xS[kNSlot]{}, q2yS[kNSlot]{}, q2xN[kNSlot]{}, q2yN[kNSlot]{};
    float q2err[kNSlot]{}, sumE[kNSlot]{};
    int ntow[kNSlot]{}, nmask[kNSlot]{}, nring[kNSlot]{};
    std::vector<float> *eeta = nullptr, *ephi = nullptr, *eet = nullptr, *esig = nullptr;
    std::vector<int> *esrc = nullptr;

    bool bind(TTree *t)
    {
      if (!t->GetBranch((name + "_q2x").c_str())) return false;
      auto b = [&](const char *s, void *p) { t->SetBranchAddress((name + s).c_str(), p); };
      b("_failure", &failure); b("_niter", &niter); b("_converged", &converged);
      b("_mask_shape", &mask_shape); b("_mask_R", &mask_R); b("_nexcl", &nexcl);
      b("_hij_et_masked", &hijm); b("_emb_et_masked", &embm);
      b("_v2", v2); b("_q2x", q2x); b("_q2y", q2y); b("_q2x_S", q2xS); b("_q2y_S", q2yS);
      b("_q2x_N", q2xN); b("_q2y_N", q2yN); b("_q2err", q2err); b("_sumE", sumE);
      b("_ntow", ntow); b("_nmask", nmask); b("_nring", nring);
      b("_excl_eta", &eeta); b("_excl_phi", &ephi); b("_excl_et", &eet); b("_excl_sig", &esig); b("_excl_src", &esrc);
      return true;
    }
    bool covers(float eta, float phi) const
    {
      for (size_t i = 0; i < eeta->size(); ++i)
      {
        const float de = eta - (*eeta)[i];
        if (mask_shape == 1)
        {
          if (std::abs(de) < mask_R) return true;
          continue;
        }
        const float dp = dphi(phi, (*ephi)[i]);
        if (de * de + dp * dp < mask_R * mask_R) return true;
      }
      return false;
    }
    float proj(int slot, float psi) const { return q2x[slot] * std::cos(2 * psi) + q2y[slot] * std::sin(2 * psi); }
  };

  struct Event
  {
    int segment = 0, evt = 0, cent = -1, is_mb = 0, npt = 0;
    float zvtx = NAN, b = NAN, psi_rp[6]{}, sepdNS = NAN, sepdS = NAN, sepdN = NAN;
    float hv2 = NAN, hv2_emcal = NAN, hv2_ch = NAN, hv2_neu = NAN, hv2_model = NAN, hsumET = NAN;
    float esumET = NAN, eq2x = NAN, eq2y = NAN, hq2x = NAN, hq2y = NAN;
    int pt_n[kMaxPt]{};
    float pt_v2[kMaxPt]{};
    std::vector<float> *tpt = nullptr, *teta = nullptr, *tphi = nullptr;
    void bind(TTree *t)
    {
      t->SetBranchAddress("segment", &segment); t->SetBranchAddress("evt", &evt);
      t->SetBranchAddress("cent", &cent); t->SetBranchAddress("is_minbias", &is_mb);
      t->SetBranchAddress("zvtx", &zvtx); t->SetBranchAddress("b", &b); t->SetBranchAddress("psi_rp", psi_rp);
      t->SetBranchAddress("sepd_psi2_NS", &sepdNS); t->SetBranchAddress("sepd_psi2_S", &sepdS); t->SetBranchAddress("sepd_psi2_N", &sepdN);
      t->SetBranchAddress("hij_v2_ET", &hv2); t->SetBranchAddress("hij_v2_ET_emcal", &hv2_emcal);
      t->SetBranchAddress("hij_v2_ET_ch", &hv2_ch); t->SetBranchAddress("hij_v2_ET_neu", &hv2_neu);
      t->SetBranchAddress("hij_v2_model_ET", &hv2_model); t->SetBranchAddress("hij_sumET", &hsumET);
      t->SetBranchAddress("hij_q2x_ET", &hq2x); t->SetBranchAddress("hij_q2y_ET", &hq2y);
      t->SetBranchAddress("emb_sumET", &esumET); t->SetBranchAddress("emb_q2x_ET", &eq2x); t->SetBranchAddress("emb_q2y_ET", &eq2y);
      t->SetBranchAddress("npt", &npt); t->SetBranchAddress("hij_pt_n", pt_n); t->SetBranchAddress("hij_pt_v2", pt_v2);
      t->SetBranchAddress("tjet_pt", &tpt); t->SetBranchAddress("tjet_eta", &teta); t->SetBranchAddress("tjet_phi", &tphi);
    }
    bool selected() const { return is_mb == 1 && std::isfinite(zvtx) && std::abs(zvtx) < 60 && cent >= 0 && cent < 100; }
    int cent_class() const
    {
      for (size_t i = 0; i < kCentClass.size(); ++i)
        if (cent >= kCentClass[i].first && cent < kCentClass[i].second) return static_cast<int>(i);
      return -1;
    }
  };

  // ---- histograms
  // fill a profile / histogram only with finite values: a single NaN poisons a whole TProfile bin
  // (it happens: a few MB-flagged peripheral events have no HIJING particle in |eta| < 1.1)
  template <class H>
  void fillf(H *h, double x, double y)
  {
    if (h && std::isfinite(x) && std::isfinite(y)) h->Fill(x, y);
  }
  template <class H>
  void fillf(H *h, double x, double y, double w)
  {
    if (h && std::isfinite(x) && std::isfinite(y) && std::isfinite(w)) h->Fill(x, y, w);
  }
  template <class H>
  void fillf1(H *h, double x)
  {
    if (h && std::isfinite(x)) h->Fill(x);
  }

  struct InstHists
  {
    TProfile *v2[3][kNSlot]{};       // plane, slot vs cent
    TProfile *v2_b = nullptr;        // ALL, RP vs b
    TProfile *res_self[kNSlot]{};    // <cos 2(Psi_self - Psi_RP)>
    TProfile *res_selfSN = nullptr;  // <cos 2(Psi_S - Psi_N)>, ALL
    TProfile *q2err = nullptr, *fail = nullptr, *conv = nullptr, *niter = nullptr;
    TProfile *nreg_int = nullptr, *nreg_ext = nullptr, *maskfrac = nullptr, *hijm = nullptr, *embm = nullptr;
    TH2D *v2_vs_truth[4]{};          // ALL, RP, per centrality class
    TH2D *tjet_all = nullptr, *tjet_cov = nullptr, *lead_all = nullptr, *lead_cov = nullptr;  // (pT, cent), |eta| < 0.7
    TH2D *tjet_eta_all = nullptr, *tjet_eta_cov = nullptr;  // (eta, pT)
    TH2D *reg_all = nullptr, *reg_match = nullptr;          // internal regions (E_T, cent)
    TH1D *reg_sig = nullptr, *reg_eta = nullptr;
    TProfile *dv2_match = nullptr, *adv2_match = nullptr;   // embedded - MB, ALL, RP, vs cent
    TProfile *dv2_match_lead = nullptr;                     // |embedded - MB| vs leading truth jet pT
    TH2D *dv2_match_2d = nullptr;                           // (dv2, cent)
    TProfile *dv2_mask_mb = nullptr;                        // MB: v2(this) - v2(NoRej)
    // per-event physicality
    TH2D *v2evt[3]{};                                       // (v2 ALL, cent) per plane
    TProfile *fneg[3][kNSlot]{};                            // fraction v2 < 0, per plane and slot
    TProfile *fbig[kNSlot]{};                               // fraction |q2| > 0.5 per slot
    // residuals
    TH2D *dv2_rp[kNSlot]{};                                 // (v2 calo wrt Psi_2 - truth v2, cent)
    TH2D *dv2_emcal = nullptr;                              // ALL vs truth with phi at the EMCal radius
    TH2D *dpsi_rp[kNSlot]{}, *dpsi_part[kNSlot]{}, *dpsi_sepd[kNSlot]{};  // (dPsi2, cent)
    // masking
    TH2D *sub_all = nullptr, *sub_cov = nullptr;            // subleading truth jet (pT, cent), |eta| < 0.7
    TH2D *tjet_drmin = nullptr;                             // (dR truth jet - nearest region, jet pT)
    TH2D *reg_dr_pt = nullptr, *reg_et_pt = nullptr;        // matched internal regions: (dR, jet pT), (jet pT, region E_T)
    TH2D *reg_sig_all = nullptr, *reg_sig_match = nullptr;  // internal regions (significance, cent)
    TProfile *nreg_fake = nullptr;                          // internal regions not on a truth jet, per event
    TProfile *adv2_found = nullptr, *adv2_missed = nullptr; // |dv2| (embedded - MB) vs cent, leading jet > 10 GeV masked / not
    TProfile *embm_lead = nullptr;                          // embedded E_T masked vs leading truth jet pT
    // exclusion diagnostics (2026-10-03), filled in data too
    TH2D *reg_etaphi = nullptr;                             // every excluded region (eta, phi), all centralities
    TH2D *nreg_dist = nullptr, *niter_dist = nullptr;       // (N regions, cent), (iterations, cent)
    TH2D *reg_dphi[3]{};                                    // (|phi_region - Psi2| folded to [0, pi/2], cent): RP, sEPD, calo (no-rejection plane)
    TH2D *reg_dphi_fake = nullptr;                          // same wrt RP, internal regions not on a truth jet (embedded)
    TProfile *maskfrac_s[kNSlot]{};                         // masked fraction of good towers per layer
    TProfile *dv2mask_nreg = nullptr;                       // v2 - v2(no rejection) vs regions in the event
    TH2D *dv2mask = nullptr;                                // (v2 - v2(no rejection), cent)
    TProfile *ovl_int = nullptr, *ovl_iter = nullptr;       // CaloFlow: internal regions within 0.4 of an iterative seed / seeds within 0.4 of a region
  };
}  // namespace

int main(int argc, char **argv)
{
  if (argc < 6)
  {
    std::cerr << "usage: caloflow_ana <tree dir> <sample> <first segment> <n segments> <output file> [base mode]" << std::endl;
    return 1;
  }
  const std::string dir = argv[1];
  const std::string sample = argv[2];
  const int first = std::atoi(argv[3]);
  const int nseg = std::atoi(argv[4]);
  const std::string outname = argv[5];
  const std::string base = argc > 6 ? argv[6] : "truth";
  const bool is_jet = sample.rfind("jet", 0) == 0;

  auto tree_file = [&](const std::string &smp, const std::string &mode, int seg)
  {
    char buf[64];
    snprintf(buf, sizeof(buf), "-%05d.root", seg);
    return dir + "/" + smp + "/psi2" + mode + "/TREE_CALOFLOW_" + smp + "_psi2" + mode + buf;
  };

  TFile out(outname.c_str(), "RECREATE");
  auto *h_events = new TH1D("h_events", "events;;", 6, 0, 6);
  for (int i = 1; i <= 6; ++i)
    h_events->GetXaxis()->SetBinLabel(i, std::vector<const char *>{"read", "MB flag", "|z| < 60", "selected", "matched to MB", "segments read"}[i - 1]);
  auto *h_segments = new TH1D("h_segments", "segments;;", 3, 0, 3);
  h_segments->GetXaxis()->SetBinLabel(1, "truth tree read");
  h_segments->GetXaxis()->SetBinLabel(2, "truth tree missing");
  h_segments->GetXaxis()->SetBinLabel(3, "MB partner missing");
  auto *h_modecheck = new TH1D("h_modecheck", "stored v2 of the sepd / calo trees vs recomputed;;events", 6, 0, 6);
  for (int i = 1; i <= 6; ++i)
    h_modecheck->GetXaxis()->SetBinLabel(i, std::vector<const char *>{"sepd agree", "sepd differ", "sepd missing", "calo agree", "calo differ", "calo missing"}[i - 1]);

  const int nc = kNCentBins;
  auto *p_truth = new TProfile("p_truth_v2", "HIJING truth v2 (E_T, wrt #Psi_{2});centrality (%);v2", nc, 0, 100);
  auto *p_truth_emcal = new TProfile("p_truth_v2_emcal", "HIJING truth v2, charged #phi at EMCal radius;centrality (%);v2", nc, 0, 100);
  auto *p_truth_ch = new TProfile("p_truth_v2_ch", "HIJING truth v2, charged;centrality (%);v2", nc, 0, 100);
  auto *p_truth_neu = new TProfile("p_truth_v2_neu", "HIJING truth v2, neutral;centrality (%);v2", nc, 0, 100);
  auto *p_truth_model = new TProfile("p_truth_v2_model", "afterburner input v2;centrality (%);v2", nc, 0, 100);
  auto *p_truth_b = new TProfile("p_truth_v2_b", "HIJING truth v2 vs b;b (fm);v2", 16, 0, 16);
  auto *p_res_sepd = new TProfile("p_res_sepd", "<cos 2(#Psi_{sEPD} - #Psi_{2})>;centrality (%);", nc, 0, 100);
  auto *p_res_sepdS = new TProfile("p_res_sepdS", "<cos 2(#Psi_{sEPD,S} - #Psi_{2})>;centrality (%);", nc, 0, 100);
  auto *p_res_sepdN = new TProfile("p_res_sepdN", "<cos 2(#Psi_{sEPD,N} - #Psi_{2})>;centrality (%);", nc, 0, 100);
  auto *p_res_sepdSN = new TProfile("p_res_sepdSN", "<cos 2(#Psi_{sEPD,S} - #Psi_{sEPD,N})>;centrality (%);", nc, 0, 100);
  auto *p_embfrac = new TProfile("p_embfrac", "embedded truth E_T / (HIJING + embedded), |#eta| < 1.1;centrality (%);", nc, 0, 100);
  auto *p_dv2_truth_emb = new TProfile("p_dv2_truth_emb", "truth v2(HIJING + embedded) - v2(HIJING);centrality (%);#Delta v2", nc, 0, 100);
  auto *h_truth_pt_v2 = new TH2D("h_truth_pt_v2", "HIJING truth v2 per pT bin;pT bin;centrality (%)", kMaxPt, 0, kMaxPt, nc, 0, 100);
  auto *h_truth_v2evt = new TH2D("h2_truth_v2evt", "HIJING truth v2 per event;v2;centrality (%)", 200, -0.5, 0.5, nc, 0, 100);
  auto *p_truth_fneg = new TProfile("p_truth_fneg", "fraction of events with truth v2 < 0;centrality (%);", nc, 0, 100);
  auto *h_dpsi_part_rp = new TH2D("h2_dpsi_part_rp", "#Psi_{2}(HIJING particles) - #Psi_{2};#Delta#Psi_{2};centrality (%)", 90, -M_PI / 2, M_PI / 2, nc, 0, 100);
  auto *h_dpsi_sepd_rp = new TH2D("h2_dpsi_sepd_rp", "#Psi_{2}(sEPD) - #Psi_{2};#Delta#Psi_{2};centrality (%)", 90, -M_PI / 2, M_PI / 2, nc, 0, 100);
  auto *h_dpsi_sepd_SN = new TH2D("h2_dpsi_sepd_SN", "#Psi_{2}(sEPD S) - #Psi_{2}(sEPD N);#Delta#Psi_{2};centrality (%)", 90, -M_PI / 2, M_PI / 2, nc, 0, 100);
  auto *h_truth_pt_n = new TH2D("h_truth_pt_n", "events per pT bin;pT bin;centrality (%)", kMaxPt, 0, kMaxPt, nc, 0, 100);

  std::map<std::string, InstHists> H;
  auto book = [&](const std::string &n)
  {
    out.cd();  // a tree file may be the current directory
    InstHists &h = H[n];
    const char *c = n.c_str();
    for (int p = 0; p < 3; ++p)
      for (int s = 0; s < kNSlot; ++s)
        h.v2[p][s] = new TProfile(Form("%s_p_v2_%s_%s", c, kPlane[p], kSlot[s]), Form("%s v2 %s, %s plane;centrality (%%);v2", c, kSlot[s], kPlane[p]), nc, 0, 100);
    h.v2_b = new TProfile(Form("%s_p_v2_rp_ALL_b", c), Form("%s v2 ALL wrt #Psi_{2} vs b;b (fm);v2", c), 16, 0, 16);
    for (int s = 0; s < kNSlot; ++s)
      h.res_self[s] = new TProfile(Form("%s_p_res_self_%s", c, kSlot[s]), Form("%s <cos 2(#Psi_{%s} - #Psi_{2})>;centrality (%%);", c, kSlot[s]), nc, 0, 100);
    h.res_selfSN = new TProfile(Form("%s_p_res_selfSN", c), Form("%s <cos 2(#Psi_{S} - #Psi_{N})> ALL;centrality (%%);", c), nc, 0, 100);
    h.q2err = new TProfile(Form("%s_p_q2err", c), Form("%s q2 error ALL;centrality (%%);", c), nc, 0, 100);
    h.fail = new TProfile(Form("%s_p_fail", c), Form("%s failure fraction;centrality (%%);", c), nc, 0, 100);
    h.conv = new TProfile(Form("%s_p_conv", c), Form("%s converged fraction;centrality (%%);", c), nc, 0, 100);
    h.niter = new TProfile(Form("%s_p_niter", c), Form("%s iterations;centrality (%%);", c), nc, 0, 100);
    h.nreg_int = new TProfile(Form("%s_p_nreg_int", c), Form("%s internal regions per event;centrality (%%);", c), nc, 0, 100);
    h.nreg_ext = new TProfile(Form("%s_p_nreg_ext", c), Form("%s external regions per event;centrality (%%);", c), nc, 0, 100);
    h.maskfrac = new TProfile(Form("%s_p_maskfrac", c), Form("%s masked fraction of good towers (ALL);centrality (%%);", c), nc, 0, 100);
    h.hijm = new TProfile(Form("%s_p_hij_et_masked", c), Form("%s HIJING truth E_T masked;centrality (%%);fraction", c), nc, 0, 100);
    h.embm = new TProfile(Form("%s_p_emb_et_masked", c), Form("%s embedded truth E_T masked;centrality (%%);fraction", c), nc, 0, 100);
    for (size_t k = 0; k < kCentClass.size(); ++k)
      h.v2_vs_truth[k] = new TH2D(Form("%s_h2_v2_vs_truth_c%zu", c, k), Form("%s %d-%d%%;truth v2;calo v2 ALL", c, kCentClass[k].first, kCentClass[k].second), 120, -0.3, 0.3, 120, -0.3, 0.3);
    h.tjet_all = new TH2D(Form("%s_h2_tjet_all", c), Form("%s truth jets |#eta| < 0.7;p_{T} (GeV);centrality (%%)", c), 40, 0, 80, nc, 0, 100);
    h.tjet_cov = new TH2D(Form("%s_h2_tjet_cov", c), Form("%s truth jets |#eta| < 0.7 inside a mask;p_{T} (GeV);centrality (%%)", c), 40, 0, 80, nc, 0, 100);
    h.lead_all = new TH2D(Form("%s_h2_lead_all", c), Form("%s leading truth jet |#eta| < 0.7;p_{T} (GeV);centrality (%%)", c), 40, 0, 80, nc, 0, 100);
    h.lead_cov = new TH2D(Form("%s_h2_lead_cov", c), Form("%s leading truth jet |#eta| < 0.7 inside a mask;p_{T} (GeV);centrality (%%)", c), 40, 0, 80, nc, 0, 100);
    h.tjet_eta_all = new TH2D(Form("%s_h2_tjet_eta_all", c), Form("%s truth jets;#eta;p_{T} (GeV)", c), 30, -1.5, 1.5, 40, 0, 80);
    h.tjet_eta_cov = new TH2D(Form("%s_h2_tjet_eta_cov", c), Form("%s truth jets inside a mask;#eta;p_{T} (GeV)", c), 30, -1.5, 1.5, 40, 0, 80);
    h.reg_all = new TH2D(Form("%s_h2_reg_all", c), Form("%s internal regions;window E_{T} (GeV);centrality (%%)", c), 60, 0, 60, nc, 0, 100);
    h.reg_match = new TH2D(Form("%s_h2_reg_match", c), Form("%s internal regions within 0.4 of a truth jet > 5 GeV;window E_{T} (GeV);centrality (%%)", c), 60, 0, 60, nc, 0, 100);
    h.reg_sig = new TH1D(Form("%s_h_reg_sig", c), Form("%s internal region significance;E_{T} / #sigma;", c), 100, 0, 50);
    h.reg_eta = new TH1D(Form("%s_h_reg_eta", c), Form("%s internal region #eta;#eta;", c), 48, -1.2, 1.2);
    h.dv2_match = new TProfile(Form("%s_p_dv2_match", c), Form("%s v2(embedded) - v2(MB), same event, ALL, #Psi_{2};centrality (%%);<#Delta v2>", c), nc, 0, 100);
    h.adv2_match = new TProfile(Form("%s_p_absdv2_match", c), Form("%s |v2(embedded) - v2(MB)|;centrality (%%);<|#Delta v2|>", c), nc, 0, 100);
    h.dv2_match_lead = new TProfile(Form("%s_p_absdv2_match_lead", c), Form("%s |#Delta v2| vs leading truth jet;leading truth jet p_{T} (GeV);<|#Delta v2|>", c), 40, 0, 80);
    h.dv2_match_2d = new TH2D(Form("%s_h2_dv2_match", c), Form("%s v2(embedded) - v2(MB);#Delta v2;centrality (%%)", c), 200, -0.5, 0.5, nc, 0, 100);
    h.dv2_mask_mb = new TProfile(Form("%s_p_dv2_mask_mb", c), Form("%s MB: v2 - v2(no rejection), same event;centrality (%%);<#Delta v2>", c), nc, 0, 100);
    for (int p = 0; p < 3; ++p)
    {
      h.v2evt[p] = new TH2D(Form("%s_h2_v2evt_%s", c, kPlane[p]), Form("%s v2 ALL per event, %s plane;v2;centrality (%%)", c, kPlane[p]), 200, -0.5, 0.5, nc, 0, 100);
      for (int s = 0; s < kNSlot; ++s)
        h.fneg[p][s] = new TProfile(Form("%s_p_fneg_%s_%s", c, kPlane[p], kSlot[s]), Form("%s fraction v2 < 0, %s, %s plane;centrality (%%);", c, kSlot[s], kPlane[p]), nc, 0, 100);
    }
    for (int s = 0; s < kNSlot; ++s)
    {
      h.fbig[s] = new TProfile(Form("%s_p_fbig_%s", c, kSlot[s]), Form("%s fraction |q2| > 0.5, %s;centrality (%%);", c, kSlot[s]), nc, 0, 100);
      h.dv2_rp[s] = new TH2D(Form("%s_h2_dv2_rp_%s", c, kSlot[s]), Form("%s v2 %s - truth v2 (wrt #Psi_{2});#Delta v2;centrality (%%)", c, kSlot[s]), 200, -0.5, 0.5, nc, 0, 100);
      h.dpsi_rp[s] = new TH2D(Form("%s_h2_dpsi_rp_%s", c, kSlot[s]), Form("%s #Psi_{2}(%s) - #Psi_{2};#Delta#Psi_{2};centrality (%%)", c, kSlot[s]), 90, -M_PI / 2, M_PI / 2, nc, 0, 100);
      h.dpsi_part[s] = new TH2D(Form("%s_h2_dpsi_part_%s", c, kSlot[s]), Form("%s #Psi_{2}(%s) - #Psi_{2}(HIJING particles);#Delta#Psi_{2};centrality (%%)", c, kSlot[s]), 90, -M_PI / 2, M_PI / 2, nc, 0, 100);
      h.dpsi_sepd[s] = new TH2D(Form("%s_h2_dpsi_sepd_%s", c, kSlot[s]), Form("%s #Psi_{2}(%s) - #Psi_{2}(sEPD);#Delta#Psi_{2};centrality (%%)", c, kSlot[s]), 90, -M_PI / 2, M_PI / 2, nc, 0, 100);
    }
    h.dv2_emcal = new TH2D(Form("%s_h2_dv2_emcal_ALL", c), Form("%s v2 ALL - truth v2 at EMCal radius;#Delta v2;centrality (%%)", c), 200, -0.5, 0.5, nc, 0, 100);
    h.sub_all = new TH2D(Form("%s_h2_sub_all", c), Form("%s subleading truth jet |#eta| < 0.7;p_{T} (GeV);centrality (%%)", c), 40, 0, 80, nc, 0, 100);
    h.sub_cov = new TH2D(Form("%s_h2_sub_cov", c), Form("%s subleading truth jet |#eta| < 0.7 inside a mask;p_{T} (GeV);centrality (%%)", c), 40, 0, 80, nc, 0, 100);
    h.tjet_drmin = new TH2D(Form("%s_h2_tjet_drmin", c), Form("%s truth jet |#eta| < 0.7 to nearest region;#DeltaR;p_{T} (GeV)", c), 60, 0, 3, 40, 0, 80);
    h.reg_dr_pt = new TH2D(Form("%s_h2_reg_dr_pt", c), Form("%s internal region - matched truth jet;#DeltaR;truth jet p_{T} (GeV)", c), 40, 0, 0.4, 40, 0, 80);
    h.reg_et_pt = new TH2D(Form("%s_h2_reg_et_pt", c), Form("%s internal region vs matched truth jet;truth jet p_{T} (GeV);window E_{T} (GeV)", c), 40, 0, 80, 60, 0, 60);
    h.reg_sig_all = new TH2D(Form("%s_h2_reg_sig_all", c), Form("%s internal regions;E_{T} / #sigma;centrality (%%)", c), 50, 0, 50, nc, 0, 100);
    h.reg_sig_match = new TH2D(Form("%s_h2_reg_sig_match", c), Form("%s internal regions on a truth jet > 5 GeV;E_{T} / #sigma;centrality (%%)", c), 50, 0, 50, nc, 0, 100);
    h.nreg_fake = new TProfile(Form("%s_p_nreg_fake", c), Form("%s internal regions not on a truth jet > 5 GeV, per event;centrality (%%);", c), nc, 0, 100);
    h.adv2_found = new TProfile(Form("%s_p_absdv2_lead_found", c), Form("%s |#Delta v2|, leading truth jet > 10 GeV masked;centrality (%%);<|#Delta v2|>", c), nc, 0, 100);
    h.adv2_missed = new TProfile(Form("%s_p_absdv2_lead_missed", c), Form("%s |#Delta v2|, leading truth jet > 10 GeV missed;centrality (%%);<|#Delta v2|>", c), nc, 0, 100);
    h.embm_lead = new TProfile(Form("%s_p_emb_et_masked_lead", c), Form("%s embedded truth E_T masked vs leading truth jet;leading truth jet p_{T} (GeV);fraction", c), 40, 0, 80);
    h.reg_etaphi = new TH2D(Form("%s_h2_reg_etaphi", c), Form("%s excluded regions;#eta;#phi", c), 48, -1.2, 1.2, 64, -M_PI, M_PI);
    h.nreg_dist = new TH2D(Form("%s_h2_nreg", c), Form("%s excluded regions per event;regions;centrality (%%)", c), 25, -0.5, 24.5, nc, 0, 100);
    h.niter_dist = new TH2D(Form("%s_h2_niter", c), Form("%s iterations;iterations;centrality (%%)", c), 7, -0.5, 6.5, nc, 0, 100);
    for (int p = 0; p < 3; ++p)
      h.reg_dphi[p] = new TH2D(Form("%s_h2_reg_dphi_%s", c, std::vector<const char *>{"rp", "sepd", "calo"}[p]),
                               Form("%s |#phi_{region} - #Psi_{2}^{%s}|;|#Delta#phi| (rad);centrality (%%)", c, std::vector<const char *>{"RP", "sEPD", "calo"}[p]), 18, 0, M_PI / 2, nc, 0, 100);
    h.reg_dphi_fake = new TH2D(Form("%s_h2_reg_dphi_rp_fake", c), Form("%s |#phi_{region} - #Psi_{2}|, regions not on a truth jet;|#Delta#phi| (rad);centrality (%%)", c), 18, 0, M_PI / 2, nc, 0, 100);
    for (int s2 = 0; s2 < kNSlot; ++s2)
      h.maskfrac_s[s2] = new TProfile(Form("%s_p_maskfrac_%s", c, kSlot[s2]), Form("%s masked fraction of good towers, %s;centrality (%%);fraction", c, kSlot[s2]), nc, 0, 100);
    h.dv2mask_nreg = new TProfile(Form("%s_p_dv2mask_nreg", c), Form("%s v2 - v2(no rejection), ALL wrt #Psi_{sEPD};regions in the event;<#Delta v2>", c), 25, -0.5, 24.5);
    h.dv2mask = new TH2D(Form("%s_h2_dv2mask", c), Form("%s v2 - v2(no rejection), ALL wrt #Psi_{sEPD};#Delta v2;centrality (%%)", c), 200, -0.2, 0.2, nc, 0, 100);
    h.ovl_int = new TProfile(Form("%s_p_ovl_int", c), Form("%s internal regions within 0.4 of an iterative seed;centrality (%%);fraction", c), nc, 0, 100);
    h.ovl_iter = new TProfile(Form("%s_p_ovl_iter", c), Form("%s iterative seeds within 0.4 of an internal region;centrality (%%);fraction", c), nc, 0, 100);
  };

  // per-mode stored-v2 readers
  struct ModeTree
  {
    std::unique_ptr<TFile> f;
    TTree *t = nullptr;
    int evt = 0;
    std::map<std::string, std::pair<std::vector<float>, int>> v2fail;  // instance -> (v2[4], failure)
  };

  long nread = 0;
  for (int seg = first; seg < first + nseg; ++seg)
  {
    const std::string ftruth = tree_file(sample, base, seg);
    if (gSystem->AccessPathName(ftruth.c_str()))
    {
      h_segments->Fill(1);
      continue;
    }
    std::unique_ptr<TFile> f(TFile::Open(ftruth.c_str()));
    TTree *t = f ? static_cast<TTree *>(f->Get("T")) : nullptr;
    if (!t)
    {
      h_segments->Fill(1);
      continue;
    }
    h_segments->Fill(0);
    h_events->Fill(5);

    Event ev;
    ev.bind(t);
    // instances present in this sample (CaloFlow_Truth only in the embedded ones); bind after the
    // vector is complete, the tree keeps the addresses
    std::vector<Inst> active;
    for (const auto &n : kInstances)
    {
      if (!t->GetBranch((n + "_q2x").c_str())) continue;
      if (!H.count(n)) book(n);
      Inst in;
      in.name = n;
      active.push_back(in);
    }
    for (auto &in : active) in.bind(t);

    // the sepd / calo trees of the same segment
    std::map<std::string, ModeTree> modes;
    for (const std::string m : {"sepd", "calo"})
    {
      if (m == base) continue;
      const std::string fm = tree_file(sample, m, seg);
      if (gSystem->AccessPathName(fm.c_str())) continue;
      ModeTree &mt = modes[m];
      mt.f.reset(TFile::Open(fm.c_str()));
      mt.t = mt.f ? static_cast<TTree *>(mt.f->Get("T")) : nullptr;
      if (!mt.t || mt.t->GetEntries() != t->GetEntries())
      {
        modes.erase(m);
        continue;
      }
      mt.t->SetBranchStatus("*", 0);
      mt.t->SetBranchStatus("evt", 1);
      mt.t->SetBranchAddress("evt", &mt.evt);
      for (auto &in : active)
      {
        auto &vf = mt.v2fail[in.name];
        vf.first.assign(kNSlot, 0);
        mt.t->SetBranchStatus((in.name + "_v2").c_str(), 1);
        mt.t->SetBranchStatus((in.name + "_failure").c_str(), 1);
        mt.t->SetBranchAddress((in.name + "_v2").c_str(), vf.first.data());
        mt.t->SetBranchAddress((in.name + "_failure").c_str(), &vf.second);
      }
    }

    // MB partner of an embedded segment: v2(ALL, RP) per instance, by event number
    std::map<int, std::map<std::string, float>> mbv2;
    if (is_jet)
    {
      const std::string fmb = tree_file("mb", "truth", seg);
      std::unique_ptr<TFile> fm(gSystem->AccessPathName(fmb.c_str()) ? nullptr : TFile::Open(fmb.c_str()));
      TTree *tm = fm ? static_cast<TTree *>(fm->Get("T")) : nullptr;
      if (!tm)
      {
        h_segments->Fill(2);
      }
      else
      {
        int evt = 0, ismb = 0;
        float zv = NAN, psi[6]{};
        tm->SetBranchAddress("evt", &evt);
        tm->SetBranchAddress("is_minbias", &ismb);
        tm->SetBranchAddress("zvtx", &zv);
        tm->SetBranchAddress("psi_rp", psi);
        std::vector<Inst> mbact;
        for (const std::string n : {"CaloFlow", "CaloFlow_NoRej", "CaloFlow_Iter"})
        {
          if (!tm->GetBranch((n + "_q2x").c_str())) continue;
          Inst in;
          in.name = n;
          mbact.push_back(in);
        }
        for (auto &in : mbact) in.bind(tm);
        for (Long64_t i = 0; i < tm->GetEntries(); ++i)
        {
          tm->GetEntry(i);
          if (ismb != 1 || !std::isfinite(zv) || std::abs(zv) >= 60) continue;
          for (auto &in : mbact)
            mbv2[evt][in.name] = in.failure ? NAN : in.proj(3, psi[1]);
        }
      }
    }

    for (Long64_t i = 0; i < t->GetEntries(); ++i)
    {
      t->GetEntry(i);
      ++nread;
      h_events->Fill(0);
      for (auto &[m, mt] : modes) mt.t->GetEntry(i);
      if (ev.is_mb != 1) continue;
      h_events->Fill(1);
      if (!std::isfinite(ev.zvtx) || std::abs(ev.zvtx) >= 60) continue;
      h_events->Fill(2);
      if (!ev.selected()) continue;
      h_events->Fill(3);
      const float cent = ev.cent + 0.5F;
      const int cc = ev.cent_class();
      const float psi = ev.psi_rp[1];
      const bool have_sepd = std::isfinite(ev.sepdNS);

      // ---- truth
      fillf(p_truth, cent, ev.hv2);
      fillf(p_truth_emcal, cent, ev.hv2_emcal);
      fillf(p_truth_ch, cent, ev.hv2_ch);
      fillf(p_truth_neu, cent, ev.hv2_neu);
      fillf(p_truth_model, cent, ev.hv2_model);
      fillf(p_truth_b, ev.b, ev.hv2);
      for (int k = 0; k < ev.npt && k < kMaxPt; ++k)
      {
        if (ev.pt_n[k] > 0 && std::isfinite(ev.pt_v2[k]))
        {
          fillf(h_truth_pt_v2, k + 0.5, cent, ev.pt_v2[k] * ev.pt_n[k]);
          fillf(h_truth_pt_n, k + 0.5, cent, ev.pt_n[k]);
        }
      }
      fillf(h_truth_v2evt, ev.hv2, cent);
      if (std::isfinite(ev.hv2)) fillf(p_truth_fneg, cent, ev.hv2 < 0 ? 1 : 0);
      const float psi_part = 0.5F * std::atan2(ev.hq2y, ev.hq2x);  // the HIJING particles' own plane (NaN in data)
      fillf(h_dpsi_part_rp, dpsi2(psi_part, psi), cent);
      if (have_sepd) fillf(h_dpsi_sepd_rp, dpsi2(ev.sepdNS, psi), cent);
      if (std::isfinite(ev.sepdS) && std::isfinite(ev.sepdN)) fillf(h_dpsi_sepd_SN, dpsi2(ev.sepdS, ev.sepdN), cent);
      if (have_sepd)
      {
        fillf(p_res_sepd, cent, std::cos(2 * (ev.sepdNS - psi)));
        if (std::isfinite(ev.sepdS)) fillf(p_res_sepdS, cent, std::cos(2 * (ev.sepdS - psi)));
        if (std::isfinite(ev.sepdN)) fillf(p_res_sepdN, cent, std::cos(2 * (ev.sepdN - psi)));
        if (std::isfinite(ev.sepdS) && std::isfinite(ev.sepdN)) fillf(p_res_sepdSN, cent, std::cos(2 * (ev.sepdS - ev.sepdN)));
      }
      if (is_jet && std::isfinite(ev.esumET) && ev.esumET > 0 && std::isfinite(ev.hsumET))
      {
        const float tot = ev.hsumET + ev.esumET;
        fillf(p_embfrac, cent, ev.esumET / tot);
        const float v2emb = ev.eq2x * std::cos(2 * psi) + ev.eq2y * std::sin(2 * psi);
        fillf(p_dv2_truth_emb, cent, (ev.hsumET * ev.hv2 + ev.esumET * v2emb) / tot - ev.hv2);
      }

      // leading truth jet in |eta| < 0.7
      int lead = -1, sub = -1;
      for (size_t j = 0; j < ev.tpt->size(); ++j)
      {
        if (std::abs((*ev.teta)[j]) >= 0.7) continue;
        if (lead < 0 || (*ev.tpt)[j] > (*ev.tpt)[lead])
        {
          sub = lead;
          lead = static_cast<int>(j);
        }
        else if (sub < 0 || (*ev.tpt)[j] > (*ev.tpt)[sub])
        {
          sub = static_cast<int>(j);
        }
      }

      auto mbit = mbv2.find(ev.evt);
      const bool matched = is_jet && mbit != mbv2.end();
      if (matched) h_events->Fill(4);

      // NoRej v2 of this event, for the masking bias in MB; also its plane (independent of any mask) and its
      // v2 wrt the sEPD plane, the masking effect usable in data
      float v2_norej = NAN, v2_norej_sepd = NAN, psi_norej = NAN;
      const Inst *iter_inst = nullptr, *int_inst = nullptr;
      for (auto &in : active)
      {
        if (in.name == "CaloFlow_NoRej" && !in.failure)
        {
          v2_norej = in.proj(3, psi);
          v2_norej_sepd = have_sepd ? in.proj(3, ev.sepdNS) : NAN;
          psi_norej = 0.5F * std::atan2(in.q2y[3], in.q2x[3]);
        }
        if (in.name == "CaloFlow_Iter") iter_inst = &in;
        if (in.name == "CaloFlow") int_inst = &in;
      }
      // overlap of the internal regions and the iterative seeds (same event)
      if (int_inst && iter_inst)
      {
        auto near = [](const Inst *a, size_t i, const Inst *b, bool b_internal_only)
        {
          for (size_t j = 0; j < b->eeta->size(); ++j)
          {
            if (b_internal_only && (*b->esrc)[j] != 0) continue;
            const float de = (*a->eeta)[i] - (*b->eeta)[j];
            const float dp = dphi((*a->ephi)[i], (*b->ephi)[j]);
            if (de * de + dp * dp < 0.16F) return true;
          }
          return false;
        };
        InstHists &hi = H[int_inst->name];
        for (size_t i = 0; i < int_inst->eeta->size(); ++i)
          if ((*int_inst->esrc)[i] == 0) fillf(hi.ovl_int, cent, near(int_inst, i, iter_inst, false) ? 1 : 0);
        for (size_t i = 0; i < iter_inst->eeta->size(); ++i)
          fillf(hi.ovl_iter, cent, near(iter_inst, i, int_inst, true) ? 1 : 0);
      }

      for (auto &in : active)
      {
        InstHists &h = H[in.name];
        fillf(h.fail, cent, in.failure);
        fillf(h.conv, cent, in.converged);
        fillf(h.niter, cent, in.niter);
        fillf(h.niter_dist, in.niter, cent);
        fillf(h.nreg_dist, static_cast<double>(in.esrc->size()), cent);
        for (int s2 = 0; s2 < kNSlot; ++s2)
        {
          const int g = in.ntow[s2] + in.nmask[s2];
          if (g > 0) fillf(h.maskfrac_s[s2], cent, static_cast<float>(in.nmask[s2]) / g);
        }
        int nint = 0, next = 0, nfake = 0;
        for (size_t r = 0; r < in.esrc->size(); ++r)
        {
          // every excluded region: where it is, and how it sits relative to the event planes
          fillf(h.reg_etaphi, (*in.eeta)[r], (*in.ephi)[r]);
          fillf(h.reg_dphi[0], std::abs(dpsi2((*in.ephi)[r], psi)), cent);
          if (have_sepd) fillf(h.reg_dphi[1], std::abs(dpsi2((*in.ephi)[r], ev.sepdNS)), cent);
          fillf(h.reg_dphi[2], std::abs(dpsi2((*in.ephi)[r], psi_norej)), cent);
          if ((*in.esrc)[r] == 0)
          {
            ++nint;
            const float et = (*in.eet)[r];
            fillf(h.reg_all, et, cent);
            fillf1(h.reg_sig,(*in.esig)[r]);
            fillf1(h.reg_eta,(*in.eeta)[r]);
            // nearest truth jet above 5 GeV within 0.4
            int best = -1;
            float bestdr = kTruthJetMatchR;
            for (size_t j = 0; j < ev.tpt->size(); ++j)
            {
              if ((*ev.tpt)[j] < kTruthJetPtMin) continue;
              const float de = (*in.eeta)[r] - (*ev.teta)[j];
              const float dp = dphi((*in.ephi)[r], (*ev.tphi)[j]);
              const float dr = std::sqrt(de * de + dp * dp);
              if (dr < bestdr)
              {
                bestdr = dr;
                best = static_cast<int>(j);
              }
            }
            fillf(h.reg_sig_all, (*in.esig)[r], cent);
            if (best >= 0)
            {
              fillf(h.reg_match, et, cent);
              fillf(h.reg_sig_match, (*in.esig)[r], cent);
              fillf(h.reg_dr_pt, bestdr, (*ev.tpt)[best]);
              fillf(h.reg_et_pt, (*ev.tpt)[best], et);
            }
            else if (is_jet)
            {
              ++nfake;
              fillf(h.reg_dphi_fake, std::abs(dpsi2((*in.ephi)[r], psi)), cent);
            }
          }
          else
          {
            ++next;
          }
        }
        fillf(h.nreg_int, cent, nint);
        fillf(h.nreg_ext, cent, next);
        if (is_jet) fillf(h.nreg_fake, cent, nfake);
        const int good = in.ntow[3] + in.nmask[3];
        if (good > 0) fillf(h.maskfrac, cent, static_cast<float>(in.nmask[3]) / good);
        if (std::isfinite(in.hijm)) fillf(h.hijm, cent, in.hijm);
        if (is_jet && std::isfinite(in.embm))
        {
          fillf(h.embm, cent, in.embm);
          if (lead >= 0) fillf(h.embm_lead, (*ev.tpt)[lead], in.embm);
        }

        // truth jets inside the masks
        for (size_t j = 0; j < ev.tpt->size(); ++j)
        {
          const float pt = (*ev.tpt)[j], eta = (*ev.teta)[j], ph = (*ev.tphi)[j];
          const bool cov = in.covers(eta, ph);
          if (std::abs(eta) < 0.7)
          {
            float drmin = 2.99;
            for (size_t r = 0; r < in.eeta->size(); ++r)
            {
              const float de = eta - (*in.eeta)[r];
              const float dp = dphi(ph, (*in.ephi)[r]);
              drmin = std::min(drmin, std::sqrt(de * de + dp * dp));
            }
            fillf(h.tjet_drmin, drmin, pt);
          }
          fillf(h.tjet_eta_all, eta, pt);
          if (cov) fillf(h.tjet_eta_cov, eta, pt);
          if (std::abs(eta) >= 0.7) continue;
          fillf(h.tjet_all, pt, cent);
          if (cov) fillf(h.tjet_cov, pt, cent);
          if (static_cast<int>(j) == lead)
          {
            fillf(h.lead_all, pt, cent);
            if (cov) fillf(h.lead_cov, pt, cent);
          }
          if (static_cast<int>(j) == sub)
          {
            fillf(h.sub_all, pt, cent);
            if (cov) fillf(h.sub_cov, pt, cent);
          }
        }

        // stored v2 of the other Psi2 modes = projection of the same q2
        for (auto &[m, mt] : modes)
        {
          const auto &vf = mt.v2fail[in.name];
          const int off = (m == "sepd") ? 0 : 3;
          if (mt.evt != ev.evt)
          {
            h_modecheck->Fill(off + 1);
            continue;
          }
          float expect = 0;
          bool fail_expected = in.failure;
          if (m == "sepd")
          {
            fail_expected = in.failure || !have_sepd;
            if (!fail_expected) expect = in.proj(3, ev.sepdNS);
          }
          else
          {
            fail_expected = !(in.nring[3] > 0 && in.sumE[3] > 0 && std::hypot(in.q2x[3], in.q2y[3]) <= 0.5);
            if (!fail_expected) expect = std::hypot(in.q2x[3], in.q2y[3]);
          }
          const bool agree = (vf.second != 0) == fail_expected && std::abs(vf.first[3] - expect) < 1e-5;
          h_modecheck->Fill(off + (agree ? 0 : 1));
        }

        for (int s = 0; s < kNSlot; ++s)
        {
          if (in.nring[s] > 0 && in.sumE[s] > 0) fillf(h.fbig[s], cent, std::hypot(in.q2x[s], in.q2y[s]) > 0.5 ? 1 : 0);
        }
        if (in.failure) continue;
        // ---- flow
        for (int s = 0; s < kNSlot; ++s)
        {
          if (!(in.nring[s] > 0 && in.sumE[s] > 0)) continue;
          const float v2rp = in.proj(s, psi);
          const float v2sepd = have_sepd ? in.proj(s, ev.sepdNS) : NAN;
          const float psi_calo = 0.5F * std::atan2(in.q2y[s], in.q2x[s]);
          fillf(h.v2[0][s], cent, v2rp);
          fillf(h.v2[1][s], cent, v2sepd);
          fillf(h.v2[2][s], cent, std::hypot(in.q2x[s], in.q2y[s]));
          fillf(h.res_self[s], cent, std::cos(2 * (psi_calo - psi)));
          if (std::isfinite(v2rp)) fillf(h.fneg[0][s], cent, v2rp < 0 ? 1 : 0);
          if (std::isfinite(v2sepd)) fillf(h.fneg[1][s], cent, v2sepd < 0 ? 1 : 0);
          fillf(h.dv2_rp[s], v2rp - ev.hv2, cent);
          fillf(h.dpsi_rp[s], dpsi2(psi_calo, psi), cent);
          fillf(h.dpsi_part[s], dpsi2(psi_calo, psi_part), cent);
          if (have_sepd) fillf(h.dpsi_sepd[s], dpsi2(psi_calo, ev.sepdNS), cent);
          if (s == 3)
          {
            fillf(h.v2evt[0], v2rp, cent);
            fillf(h.v2evt[1], v2sepd, cent);
            fillf(h.v2evt[2], std::hypot(in.q2x[s], in.q2y[s]), cent);
            fillf(h.dv2_emcal, v2rp - ev.hv2_emcal, cent);
          }
        }
        fillf(h.v2_b, ev.b, in.proj(3, psi));
        const float psiS = 0.5F * std::atan2(in.q2yS[3], in.q2xS[3]);
        const float psiN = 0.5F * std::atan2(in.q2yN[3], in.q2xN[3]);
        if (std::isfinite(psiS) && std::isfinite(psiN)) fillf(h.res_selfSN, cent, std::cos(2 * (psiS - psiN)));
        fillf(h.q2err, cent, in.q2err[3]);
        if (cc >= 0) fillf(h.v2_vs_truth[cc], ev.hv2, in.proj(3, psi));
        if (!is_jet && std::isfinite(v2_norej)) fillf(h.dv2_mask_mb, cent, in.proj(3, psi) - v2_norej);
        if (have_sepd && std::isfinite(v2_norej_sepd))
        {
          const float d = in.proj(3, ev.sepdNS) - v2_norej_sepd;
          fillf(h.dv2mask_nreg, static_cast<double>(in.esrc->size()), d);
          fillf(h.dv2mask, d, cent);
        }

        // ---- non-flow left by the masking: same HIJING event with and without the embedded jet
        if (matched)
        {
          // the oracle has no MB counterpart; compare it with MB CaloFlow
          const std::string mbname = in.name == "CaloFlow_Truth" ? "CaloFlow" : in.name;
          auto it = mbit->second.find(mbname);
          if (it != mbit->second.end() && std::isfinite(it->second))
          {
            const float d = in.proj(3, psi) - it->second;
            fillf(h.dv2_match, cent, d);
            fillf(h.adv2_match, cent, std::abs(d));
            fillf(h.dv2_match_2d, d, cent);
            if (lead >= 0) fillf(h.dv2_match_lead, (*ev.tpt)[lead], std::abs(d));
            if (lead >= 0 && (*ev.tpt)[lead] > 10)
            {
              fillf(in.covers((*ev.teta)[lead], (*ev.tphi)[lead]) ? h.adv2_found : h.adv2_missed, cent, std::abs(d));
            }
          }
        }
      }
    }
  }

  out.cd();
  out.Write();
  std::cout << "caloflow_ana: " << sample << " segments " << first << "-" << first + nseg - 1 << ": "
            << h_segments->GetBinContent(1) << " read, " << h_segments->GetBinContent(2) << " missing, "
            << nread << " events, " << h_events->GetBinContent(4) << " selected; mode check sepd "
            << h_modecheck->GetBinContent(1) << " agree / " << h_modecheck->GetBinContent(2) << " differ, calo "
            << h_modecheck->GetBinContent(4) << " / " << h_modecheck->GetBinContent(5) << std::endl;
  out.Close();
  return 0;
}
