#ifndef MYANA_EMCFLOWTREE_H
#define MYANA_EMCFLOWTREE_H

//===========================================================
/// \file EmcFlowTree.h
/// \brief EMCal-only flow-modulation estimators with a grid of jet-exclusion strategies, against the HIJING-only
///        tower modulation, from the embedding DSTs of Fun4All_EmbedCalo.C
//===========================================================

#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertex.h>

#include <array>
#include <complex>
#include <string>
#include <vector>

class PHCompositeNode;
class TowerInfoContainer;
class TRandom3;
class TTree;

/// One entry per event, tree "T". q-vectors q_n = sum E e^{i n phi} / sum E (energy weighted, n = 1..4, stored as
/// _x / _y at index n - 1). Layers: 0 = EMCal (native 96 x 256), 1 = IHCal, 2 = OHCal (24 x 64); tower eta is
/// corrected for the vertex at the layer's radius.
///
/// Benchmark (HIJING-only towers, *_HIJ nodes): qh_emc (EMCal), qh_all (three layers), qh_hcal (IHCal + OHCal).
/// Estimators (embedded EMCal towers: qe_*, area, nseed; the same grid on the HIJING-only EMCal, i.e. the MB
/// run-31 event with the same noise and no jets: qm_*, area_m, nseed_m), config c of kNCfg (q_x[c * 4 + n - 1]):
///   0  plain sums over all good towers (no exclusion)
///   1  ring fits (harmonics 1-4, ring used if >= 50 % of its towers remain), no mask
///   2 .. 2 + 4 * 3 * 2 - 1   masked ring fits: seed threshold T in {3, 5, 8, 12} GeV (outer loop), mask radius R in
///      {0.2, 0.3, 0.4} (middle), iteration it in {1, 2} (inner): c = 2 + ((iT * 3 + iR) * 2 + it - 1).
///      Seeds: local maxima of the UE-subtracted E_T summed within dR < 0.2 of each tower that exceed T. Iteration 1
///      subtracts the ring mean; iteration 2 subtracts the ring constant times (1 + 2 sum_n Re(q_n e^{-i n phi}))
///      of the iteration-1 masked fit of the same (T, R), then masks and refits.
///   26 strips: all rings within |eta - eta_seed| < 0.4 of the T = 5 GeV, iteration-2 seeds are excluded
///   27 oracle: cones R = 0.4 around the R = 0.4 truth jets with pT > 10 GeV (|eta| < 1.1)
///   28 oracle: cones R = 0.4 around the truth jets with pT > 20 GeV
///   29 oracle: cones R = 0.2 around the truth jets with pT > 10 GeV
/// Cones (R = 0.4, over the HIJING-only towers, true pedestal = ring mean of the HIJING-only towers):
///   S = sum E/cosh(eta), A = sum ped/cosh(eta), C_n = sum ped/cosh(eta) e^{-i n phi}; set s = 0: three layers, 1:
///   EMCal only. Random cone rc_* (|eta| < 0.7, > 0.8 from the truth jets with pT > 10 GeV, reproducible per event);
///   truth-jet cones jc_* (pT > 10 GeV, |eta| < 0.7, up to kMaxJet, hardest first). For an estimator q:
///   err = S - A - 2 sum_n Re(q_n C_n).
class EmcFlowTree : public SubsysReco
{
 public:
  static constexpr int kNH = 4;
  static constexpr int kNT = 4;
  static constexpr int kNR = 3;
  static constexpr int kNCfg = 2 + (kNT * kNR * 2) + 1 + 3;
  static constexpr int kMaxJet = 4;

  explicit EmcFlowTree(const std::string &outputfile = "EMCFLOW_TREE.root");
  ~EmcFlowTree() override;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_segment(int segment) { m_segment = segment; }
  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }
  void set_truth_jet_node(const std::string &node) { m_truth_jet_node = node; }
  void set_seed_window(float r) { m_seed_window = r; }

 private:
  using cplx = std::complex<double>;
  using QN = std::array<cplx, kNH + 1>;  // index 1 .. kNH

  struct Layer
  {
    std::string node_emb, node_hij;
    int neta{0}, nphi{0};
    float radius{0};
    std::vector<float> eta;   // per channel, uncorrected
    std::vector<float> phi;
    std::vector<int> ieta, iphi;
    std::vector<float> etac;  // per ring, corrected for the vertex (filled per event)
    std::vector<float> icosh;
  };
  int cache_geometry(PHCompositeNode *topNode);
  void fill_event_geometry(float zvtx);
  /// ring fits of e (NaN = bad) with mask: q_n of the layer, and the fitted ring constants a (per ring; NaN if not fitted)
  QN ring_fit(const Layer &L, const std::vector<float> &e, const std::vector<unsigned char> &mask, std::vector<double> *ring_a = nullptr) const;
  /// seeds of the EMCal: local maxima of the window sums of the UE-subtracted E_T above threshold
  std::vector<int> find_seeds(const std::vector<float> &e, const std::vector<double> &ring_a, const QN &q, float threshold) const;
  void mask_cones(const Layer &L, const std::vector<std::pair<float, float>> &axes, float R, std::vector<unsigned char> &mask) const;
  static QN plain_sums(const Layer &L, const std::vector<float> &e);

  std::string m_outputfile;
  TTree *m_tree{nullptr};
  TRandom3 *m_rng{nullptr};
  bool m_geom_cached{false};
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::MBD};
  std::string m_truth_jet_node{"AntiKt_Truth_r04"};
  float m_seed_window{0.2};
  std::array<Layer, 3> m_layers{};
  std::vector<std::pair<int, int>> m_window_offsets;  // (dieta, diphi) within the seed window on the EMCal grid
  std::vector<std::vector<int>> m_window_nb;           // per EMCal channel: neighbour channels within the seed window

  // branches
  int m_segment{-1}, m_evt{-1}, m_cent{-999}, m_is_minbias{0}, m_njet{0}, m_jc_n{0};
  float m_centile{0}, m_zvtx{0}, m_psi_rp2{0}, m_sepd_psi2[3]{}, m_sumE_emb[3]{}, m_sumE_hij[3]{};
  float m_lead_pt{0}, m_lead_eta{0}, m_lead_phi{0};
  float m_qh_emc_x[kNH]{}, m_qh_emc_y[kNH]{}, m_qh_all_x[kNH]{}, m_qh_all_y[kNH]{}, m_qh_hcal_x[kNH]{}, m_qh_hcal_y[kNH]{};
  float m_qe_x[kNCfg * kNH]{}, m_qe_y[kNCfg * kNH]{}, m_area[kNCfg]{};
  int m_nseed[kNCfg]{};
  float m_qm_x[kNCfg * kNH]{}, m_qm_y[kNCfg * kNH]{}, m_area_m[kNCfg]{};
  int m_nseed_m[kNCfg]{};
  /// the estimator grid on the EMCal energies e (NaN = bad); jets: truth jets (pt, eta, phi) for the oracle masks
  void estimators(const std::vector<float> &e, const std::vector<std::array<float, 3>> &jets, float *qx, float *qy, float *area, int *nseed);
  float m_rc_eta{0}, m_rc_phi{0}, m_rc_S[2]{}, m_rc_A[2]{}, m_rc_C_x[2 * kNH]{}, m_rc_C_y[2 * kNH]{};
  float m_jc_pt[kMaxJet]{}, m_jc_eta[kMaxJet]{}, m_jc_phi[kMaxJet]{}, m_jc_S[kMaxJet * 2]{}, m_jc_A[kMaxJet * 2]{};
  float m_jc_C_x[kMaxJet * 2 * kNH]{}, m_jc_C_y[kMaxJet * 2 * kNH]{};
};

#endif
