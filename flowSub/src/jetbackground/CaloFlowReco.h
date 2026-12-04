#ifndef JETBACKGROUND_CALOFLOWRECO_H
#define JETBACKGROUND_CALOFLOWRECO_H

//===========================================================
/// \file CaloFlowReco.h
/// \brief Event-by-event v2 of the calorimeter underlying event, with jet rejection
//===========================================================

#include "CaloFlow.h"

#include <fun4all/SubsysReco.h>

#include <calobase/RawTowerDefs.h>

#include <globalvertex/GlobalVertex.h>

#include <array>
#include <string>
#include <vector>

class PHCompositeNode;
class RawTowerGeomContainer;

/// Measures, event by event, the second-harmonic azimuthal modulation of the energy in
/// the calorimeter layers and stores it in a CaloFlow node (default name "CaloFlow").
///
/// Estimator. Towers are grouped in eta rings. In each ring the good, unmasked towers are
/// fitted (linear least squares) with
///     E(phi) = a + sum_{n=1..N} [ c_n cos(n phi) + s_n sin(n phi) ].
/// With every tower present this is exactly the usual Fourier sum (a = <E>,
/// c_2 = 2 <E cos 2phi>), so q2 = sum E cos 2phi / sum E. With holes (bad towers, excluded
/// jets) the fit still returns the ring's own modulation, whereas the plain sum would add
/// the second harmonic of the hole. A slot (a layer, or ALL = the configured layers
/// together) combines its rings by their acceptance-corrected energy,
///     q2x = sum_k N_k c_2k / (2 sum_k N_k a_k),   q2y likewise with s_2k.
///
/// Jet rejection (hard-scatter non-flow):
///  - internal (default), iterated until no new region is found (at most max_iterations):
///      1. fit the rings with the current mask;
///      2. model the UE of every tower as a_k (1 + 2 sum_n [q_nx cos n phi + q_ny sin n phi]),
///         with the q_n of ALL;
///      3. add up the UE-subtracted E_T of all layers on an (eta, phi) grid (IHCal binning,
///         vertex-corrected eta) and sum it in a window dR < seed radius around each cell;
///      4. a local maximum of that window sum becomes an excluded region if it exceeds
///         max(seed_et_min, seed_nsigma * sigma_ring), where sigma_ring = 1.4826 * MAD of the
///         window sums in its eta ring;
///      5. mask every tower within the mask radius of the excluded regions. Regions only
///         accumulate: a candidate within the seed radius of an existing region is the same
///         object (otherwise borderline UE fluctuations flip in and out between iterations).
///    Candidates are judged against the flow-modulated UE, not the raw energy: ranking raw
///    energy prefers in-plane upward UE fluctuations, and masking those biases v2 low.
///  - external: every jet in the given containers above a pT threshold (optionally only
///    those with a given prop_SeedItr, e.g. the iterative method's seeds) excludes the
///    region around its axis. Useful to compare with other methods, or with truth jets as
///    an oracle.
/// Both can be combined. The excluded regions are stored in the CaloFlow node.
///
/// Psi2: PSI2_TRUTH (EventHeader, HIJING flow afterburner), PSI2_SEPD (EventplaneinfoMap,
/// sEPD north + south) or PSI2_CALO (the configured slot's own plane; v2 is then |q2| of
/// that slot and is autocorrelated with it). q2 is stored for every slot and eta half, so
/// v2 with respect to any other plane can be computed later (CaloFlow::get_v2_wrt).
class CaloFlowReco : public SubsysReco
{
 public:
  enum Rejection
  {
    REJECT_NONE = 0,
    REJECT_INTERNAL = 1,
    REJECT_EXTERNAL = 2,
    REJECT_BOTH = 3
  };

  explicit CaloFlowReco(const std::string &name = "CaloFlowReco");
  ~CaloFlowReco() override = default;

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

  // ---- output
  void set_output_node(const std::string &name) { m_output_node = name; }

  // ---- input towers
  /// towers are read from <prefix>_CEMC_RETOWER (or <prefix>_CEMC), <prefix>_HCALIN, <prefix>_HCALOUT
  void set_tower_prefix(const std::string &prefix) { m_tower_prefix = prefix; }
  /// layers that are measured and make up ALL (default: all three)
  void set_use_layer(int layer, bool use);
  /// true (default): EMCal retowered onto the HCal grid (needs RetowerCEMC upstream);
  /// false: native EMCal towers, so bad EMCal towers are exact holes
  void set_cemc_retowered(bool b) { m_cemc_retowered = b; }
  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }

  // ---- event plane
  void set_psi2_source(int source) { m_psi2_source = source; }
  /// slot whose own plane is used with PSI2_CALO (default ALL)
  void set_calo_psi2_layer(int layer) { m_calo_psi2_layer = layer; }
  void set_eventplane_node(const std::string &name) { m_eventplane_node = name; }
  void set_eventheader_node(const std::string &name) { m_eventheader_node = name; }

  // ---- fit
  /// harmonics 1..n are fitted in each ring (2 <= n <= 6, default 4). They are orthogonal
  /// with full acceptance; with holes they stop v1, v3, v4 leaking into v2.
  void set_max_harmonic(int n) { m_max_harmonic = n; }
  /// a ring is fitted only if at least this fraction of its towers is good and unmasked
  void set_min_ring_fraction(float f) { m_min_ring_fraction = f; }
  /// combine rings with weight 1/cosh(eta) (E_T) instead of E
  void set_et_weighting(bool b) { m_et_weighting = b; }

  // ---- jet rejection
  void set_rejection(int mode) { m_rejection = mode; }
  void set_mask_shape(int shape) { m_mask_shape = shape; }
  void set_mask_radius(float r) { m_mask_radius = r; }
  void set_seed_radius(float r) { m_seed_radius = r; }
  void set_seed_et_min(float et) { m_seed_et_min = et; }
  void set_seed_nsigma(float n) { m_seed_nsigma = n; }
  void set_max_iterations(int n) { m_max_iterations = n; }
  /// exclude the region around every jet of \p node with pT > pt_min and |eta| < abs_eta_max;
  /// if seed_itr >= 0, only jets whose prop_SeedItr equals it (DetermineTowerBackground tags
  /// its 1st / 2nd iteration seeds 1 / 2)
  void add_exclusion_jets(const std::string &node, float pt_min, float abs_eta_max = 10, int seed_itr = -1);

  // ---- output detail
  /// also store the UE model (ring constants, harmonics 1..max of every slot) and the seed-window
  /// towers of every internal region in the CaloFlow node (default off)
  void set_store_detail(bool b) { m_store_detail = b; }

 private:
  static constexpr int kMaxHarmonic = 6;
  static constexpr int kMaxPar = (2 * kMaxHarmonic) + 1;
  static constexpr int kNLayer = 3;

  struct RingFit
  {
    bool ok{false};
    int nused{0};
    double a{0};
    std::array<double, kMaxHarmonic + 1> c{};
    std::array<double, kMaxHarmonic + 1> s{};
    double var_c2{0};
    double var_s2{0};
  };

  struct LayerData
  {
    bool use{true};
    std::string tower_node;
    std::string geom_node;
    RawTowerDefs::CalorimeterId caloid{RawTowerDefs::CalorimeterId::NONE};
    float radius{0};
    int nring{0};
    // per channel, cached on the first event
    std::vector<int> ring;
    std::vector<float> phi;
    std::vector<int> grid_phi;
    // per ring, cached
    std::vector<float> ring_eta;
    std::vector<std::vector<int>> ring_channels;
    // per event
    std::vector<float> ring_eta_corr;
    std::vector<int> ring_grid_eta;
    std::vector<float> energy;
    std::vector<char> good;
    std::vector<char> masked;
    std::vector<RingFit> fits;
    std::vector<float> ue_model;  // per channel: the flow-modulated UE of the last internal search
  };

  struct RegionTower
  {
    int layer{0};
    int channel{0};
    float e{0};
    float ue{0};
  };

  struct ExclRegion
  {
    float eta{0};
    float phi{0};
    float et{0};
    float sig{0};
    int source{CaloFlow::EXCL_INTERNAL};
    int cell{-1};  // seeding-grid cell of an internal region
    std::vector<RegionTower> towers;  // seed-window towers (internal, with set_store_detail)
  };

  struct ExternalJets
  {
    std::string node;
    float pt_min{0};
    float abs_eta_max{10};
    int seed_itr{-1};
  };

  /// acceptance-corrected harmonic sums of one slot and region
  struct SlotSums
  {
    double d{0};
    std::array<double, kMaxHarmonic + 1> x{};
    std::array<double, kMaxHarmonic + 1> y{};
    double var_x2{0};
    double var_y2{0};
    int ntowers{0};
    int nrings{0};
    bool valid() const { return nrings > 0 && d > 0; }
  };
  using AllSums = std::array<std::array<SlotSums, CaloFlow::NREGION>, CaloFlow::NLAYER>;

  int create_node(PHCompositeNode *topNode);
  int cache_geometry(PHCompositeNode *topNode);
  int load_event(PHCompositeNode *topNode);
  float get_vertex_z(PHCompositeNode *topNode) const;
  std::vector<ExclRegion> get_external_regions(PHCompositeNode *topNode);
  void apply_masks(const std::vector<ExclRegion> &regions);
  void fit_layers();
  bool fit_ring(const LayerData &layer, int iring, RingFit &fit) const;
  void sum_slots(AllSums &sums) const;
  std::vector<ExclRegion> find_internal_regions(const SlotSums &all);
  bool get_psi2(PHCompositeNode *topNode, const AllSums &sums, float &psi2) const;
  static bool invert(std::array<std::array<double, kMaxPar>, kMaxPar> &m, int n);
  static float delta_phi(float a, float b);

  std::string m_output_node{"CaloFlow"};
  std::string m_tower_prefix{"TOWERINFO_CALIB"};
  bool m_cemc_retowered{true};
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::MBD};

  int m_psi2_source{CaloFlow::PSI2_TRUTH};
  int m_calo_psi2_layer{CaloFlow::ALL};
  std::string m_eventplane_node{"EventplaneinfoMap"};
  std::string m_eventheader_node{"EventHeader"};

  int m_max_harmonic{4};
  float m_min_ring_fraction{0.5};
  bool m_et_weighting{false};

  int m_rejection{REJECT_INTERNAL};
  int m_mask_shape{CaloFlow::MASK_CONE};
  float m_mask_radius{0.4};
  float m_seed_radius{0.2};
  float m_seed_et_min{5.0};
  float m_seed_nsigma{3.0};
  int m_max_iterations{5};
  bool m_store_detail{false};
  std::vector<ExternalJets> m_external_jets;

  std::array<LayerData, kNLayer> m_layers{};
  bool m_geometry_cached{false};
  float m_vtxz{0};

  // seeding grid (IHCal binning in vertex-corrected eta)
  int m_grid_neta{0};
  int m_grid_nphi{0};
  std::vector<float> m_grid_eta;
  std::vector<float> m_grid_phi;
  std::vector<std::vector<int>> m_grid_window;  // per cell: cells with dR < seed radius
  std::vector<double> m_grid_excess;
  std::vector<double> m_grid_wsum;
};

#endif
