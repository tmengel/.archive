#ifndef JETBACKGROUND_DETERMINETOWERFLOW_H
#define JETBACKGROUND_DETERMINETOWERFLOW_H

//===========================================================
/// \file DetermineTowerFlow.h
/// \brief Stand-alone flow modulation of the calorimeter UE: q_n / Psi_n / v_n into a TowerFlowQn node
//===========================================================

#include <fun4all/SubsysReco.h>

#include <calobase/RawTowerDefs.h>

#include <globalvertex/GlobalVertex.h>

#include <complex>
#include <cstdint>
#include <string>
#include <vector>

class PHCompositeNode;

/// Measures the azimuthal modulation of the UE from one calorimeter layer (by default the native EMCal towers,
/// TOWERINFO_CALIB_CEMC, 96 x 256) with hard jets excluded, and writes q_n, Psi_n and v_n (n = 1 .. max_harmonic)
/// to a TowerFlowQn node. SubtractTowers reads that node (set_flow_source(SubtractTowers::FLOW_QN)) and modulates
/// any TowerBackground (iterative or rho) with it, so no UE module needs to know about flow.
///
/// Algorithm (the EMCal-only estimator of the flowSub study, unchanged):
///   1. fit every eta ring of the good towers with E(phi) = a + sum_{n=1..N} [c_n cos(n phi) + s_n sin(n phi)]
///      (least squares; a ring is used if at least min_ring_fraction of its towers are good and unmasked);
///   2. exclude hard regions (see "exclusion" below) by masking every tower within mask_radius of a seed axis
///      (vertex-corrected ring eta), refit; optionally iterate with seeds against the modulated UE;
///   3. q_n = sum_k N_k (c_n - i s_n)_k / (2 sum_k N_k a_k) over the fitted rings (N_k = towers in ring k);
///      q_n = 0 if not finite or |q_n| > max_q.
///
/// Exclusion (set_exclusion):
///   EXCL_NONE      no exclusion
///   EXCL_INTERNAL  internal seeds (default): local maxima above seed_et_min of the UE-subtracted E_T
///                  (E - a) / cosh(eta) summed within dR < seed_window of each tower, a = the ring constants
///                  of the current fit; iterations > 1 repeats the seed search against a (1 + 2 sum q_n ...)
///   EXCL_JETS      the jets of add_exclusion_jets(): every jet of the node with pT > pt_min, or only those whose
///                  prop_SeedItr property equals seed_itr (DetermineTowerRho tags its omitted seed jets with 1,
///                  DetermineTowerBackground its 1st / 2nd iteration seeds with 1 / 2)
///   EXCL_BOTH      the union of the two
///
/// Event plane (set_psi_source):
///   PSI_CALO       Psi_n = arg(q_n) / n of the fitted towers, v_n = |q_n| (default)
///   PSI_SEPD       Psi_n = sEPD north + south shifted event plane of order n (EventplaneinfoMap, sEPDNS),
///                  v_n = qx_n cos(n Psi_n) + qy_n sin(n Psi_n), the projection of the calorimeter q_n
///   PSI_SEEDS      Psi_n from the jets of the seed-jet node (add_psi_jets): q_n^jets = sum pT e^{i n phi} / sum pT
///                  over the jets that are NOT flagged as seeds (prop_SeedItr != seed value), i.e. the background
///                  patches of the rho determination; v_n = the projection of the calorimeter q_n as for the sEPD
/// With PSI_SEPD and PSI_SEEDS an order n without an event plane gets v_n = 0 (no modulation for that n).
///
/// Optionally (set_background_node) v_2 and Psi_2 are also written into a TowerBackground node, so the existing
/// SubtractTowers flow path (FLOW_BACKGROUND) and CopyAndSubtractJets work unchanged with the new estimate.
class DetermineTowerFlow : public SubsysReco
{
 public:
  enum Exclusion
  {
    EXCL_NONE = 0,
    EXCL_INTERNAL = 1,
    EXCL_JETS = 2,
    EXCL_BOTH = 3
  };

  explicit DetermineTowerFlow(const std::string &name = "DetermineTowerFlow");
  ~DetermineTowerFlow() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  // ---- output
  void set_output_node(const std::string &name) { m_output_node = name; }
  /// also fill v2 / Psi2 / flow failure of this TowerBackground (default: none)
  void set_background_node(const std::string &name) { m_background_node = name; }

  // ---- input towers (the layer the fit runs on) and their geometry
  void set_tower_node(const std::string &name) { m_tower_node = name; }
  void set_geom_node(const std::string &name) { m_geom_node = name; }
  void set_calo_id(RawTowerDefs::CalorimeterId id) { m_caloid = id; }
  void set_vertex_type(GlobalVertex::VTXTYPE type)
  {
    m_vertex_type = type;
    m_use_vertex_type = true;
  }

  // ---- fit
  void set_max_harmonic(int n) { m_nh = n; }  // 1 .. TowerFlowQn::kMaxHarmonic, default 4
  void set_min_ring_fraction(float f) { m_min_ring_fraction = f; }
  void set_max_q(float q) { m_max_q = q; }

  // ---- exclusion
  void set_exclusion(int mode) { m_exclusion = mode; }
  void set_seed_et_min(float et) { m_seed_et = et; }
  void set_seed_window(float r) { m_seed_window = r; }
  void set_mask_radius(float r) { m_mask_r = r; }
  void set_iterations(int n) { m_iterations = n; }
  /// jets of \p node excluded: pT > pt_min, |eta| < abs_eta_max, and (seed_itr >= 0) prop_SeedItr == seed_itr
  void add_exclusion_jets(const std::string &node, float pt_min = 0, float abs_eta_max = 10, int seed_itr = -1);

  // ---- event plane
  void set_psi_source(int source) { m_psi_source = source; }
  void set_eventplane_node(const std::string &name) { m_eventplane_node = name; }
  /// PSI_SEEDS: the seed-jet node (e.g. TowerRho_CEMC_MULT_SeedJets) and the prop_SeedItr value of its seeds
  void add_psi_jets(const std::string &node, int seed_itr = 1, float pt_min = 0);

  // counters
  uint64_t get_n_events() const { return m_n_events; }
  uint64_t get_n_failed() const { return m_n_failed; }

 private:
  using cplx = std::complex<double>;
  using QN = std::vector<cplx>;  // index 1 .. m_nh

  struct JetSel
  {
    std::string node;
    float pt_min{0};
    float abs_eta_max{10};
    int seed_itr{-1};
  };

  int cache_geometry(PHCompositeNode *topNode);
  void fill_event_geometry(float zvtx);
  QN ring_fit(const std::vector<float> &e, const std::vector<unsigned char> &mask, std::vector<double> *ring_a, int *nrings, double *sumE) const;
  std::vector<std::pair<float, float>> find_seeds(const std::vector<float> &e, const std::vector<double> &ring_a, const QN &q) const;
  void mask_cones(const std::vector<std::pair<float, float>> &axes, std::vector<unsigned char> &mask) const;
  std::vector<std::pair<float, float>> exclusion_jet_axes(PHCompositeNode *topNode) const;
  bool psi_from_sepd(PHCompositeNode *topNode, std::vector<double> &psi) const;
  bool psi_from_jets(PHCompositeNode *topNode, std::vector<double> &psi) const;

  std::string m_output_node{"TowerFlowQn"};
  std::string m_background_node;
  std::string m_tower_node{"TOWERINFO_CALIB_CEMC"};
  std::string m_geom_node{"TOWERGEOM_CEMC"};
  RawTowerDefs::CalorimeterId m_caloid{RawTowerDefs::CalorimeterId::CEMC};
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::UNDEFINED};
  bool m_use_vertex_type{false};

  int m_nh{4};
  float m_min_ring_fraction{0.5};
  float m_max_q{0.5};

  int m_exclusion{EXCL_INTERNAL};
  float m_seed_et{8};
  float m_seed_window{0.2};
  float m_mask_r{0.2};
  int m_iterations{1};
  std::vector<JetSel> m_excl_jets;

  int m_psi_source{1};  // TowerFlowQn::PSI_CALO
  std::string m_eventplane_node{"EventplaneinfoMap"};
  JetSel m_psi_jets;

  // geometry of the fitted layer, cached on the first event
  bool m_geom_cached{false};
  int m_neta{0};
  int m_nphi{0};
  float m_radius{0};
  std::vector<int> m_ieta;
  std::vector<int> m_iphi;
  std::vector<float> m_phi;
  std::vector<float> m_eta0;   // per ring, uncorrected
  std::vector<float> m_etac;   // per ring, corrected for the event vertex
  std::vector<float> m_icosh;  // per ring, 1 / cosh(etac)
  std::vector<std::vector<int>> m_rings;      // channels per ring
  std::vector<std::vector<int>> m_window_nb;  // per channel: channels within the seed window

  uint64_t m_n_events{0};
  uint64_t m_n_failed{0};
  uint64_t m_n_no_psi{0};
  double m_sum_nseed{0};
  double m_sum_masked{0};
};

#endif
