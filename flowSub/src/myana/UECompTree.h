#ifndef MYANA_UECOMPTREE_H
#define MYANA_UECOMPTREE_H

//===========================================================
/// \file UECompTree.h
/// \brief Seeds, UE estimates and v2 of the iterative, per-layer rho and CaloFlow methods, with truth
//===========================================================

#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertex.h>

#include <jetbase/Jet.h>

#include <array>
#include <cmath>
#include <map>
#include <string>
#include <vector>

class PHCompositeNode;
class RawTowerGeomContainer;
class TowerInfoContainer;
class TTree;

/// One entry per event, tree "T". Layers are 0 = EMCal (retowered onto the IHCal grid), 1 = IHCal,
/// 2 = OHCal; tower eta bins are the 24 HCal bins, flat arrays are indexed [layer * 24 + ieta].
///
///  - event: run, evt, segment, zvtx, centrality, MB flag, MBD charge, calo sum E_T per layer
///    (calibrated towers, vertex-corrected eta), sEPD planes and q-vectors (n = 2);
///  - truth plane (EventHeader): b, npart, ncoll, ecc, psi_rp[n-1] = Psi_n;
///  - seed sets (add_seed_set): every accepted seed (jet with prop_SeedItr == the requested value)
///    with pT, eta, phi, E and one extra property, and its constituent towers (layer, channel, ieta,
///    iphi, calibrated E, vertex-corrected eta, phi). Subtracted jets carry no constituents; for them
///    the constituents of the unsubtracted jet with the same index (jet id) are written;
///  - CaloFlow sets (add_caloflow): the internal regions (eta, phi, UE-subtracted window E_T,
///    significance) with their seed-window towers (E and the UE they were judged against), the UE
///    model (ring constant a per layer and eta ring, harmonics q_n, n = 1..6, per slot), and v2 per
///    slot with respect to Psi2^RP, Psi2^sEPD and the calorimeter's own ALL plane;
///  - TowerBackground sets (add_background): UE per layer and eta strip, v2, Psi2, strips used for
///    flow, flow failure;
///  - iterative v2 wrt every plane (set_iterative_v2_nodes): DetermineTowerBackground's v2 is
///    sum_phi E_phi cos 2(phi - Psi2) / sum E over the strips it keeps. A second, otherwise identical,
///    instance with SetFlow(1) gives the calorimeter's own plane Psi_c and |q2| = v2(Psi_c); then
///    v2(Psi) = |q2| cos 2(Psi - Psi_c) exactly, for Psi = RP, sEPD, calo;
///  - TowerRho sets (add_rho): rho and sigma of each per-layer TowerRho node;
///  - truth flow (HepMC, |eta| < truth_eta_max, status 1, no neutrinos), HIJING and embedded events
///    separately, at the vertex and at each calorimeter's inner face: count- and E_T-weighted q2 and
///    v2 wrt Psi2^RP and the particle plane. A charged particle is followed on a helix in a uniform
///    field Bz out to the coil radius and on a straight line beyond it; a particle whose helix does not
///    reach a face is not counted there. Index 0 = vertex, 1 = EMCal, 2 = IHCal, 3 = OHCal;
///  - truth jets (add_truth_jets) above a pT threshold, with their constituent particles;
///  - PYTHIA tower energy (set_pythia_towers): calorimeter G4 hits are assigned to the reconstructed
///    tower grids by their position, and split by the embedding flag of their particle's primary
///    (PHG4TruthInfoContainer::isEmbeded > 0 -> embedded; the HIJING background is 0 or negative). For every tower with embedded deposits:
///    (embedded share >= pythia_min_share) the embedded and total G4 energy (light yield where the hit
///    has one, else edep), the calibrated
///    tower energy, and the embedded share of it, E_reco * G4_emb / G4_all.
class UECompTree : public SubsysReco
{
 public:
  explicit UECompTree(const std::string &outputfile = "UECOMP_TREE.root");
  ~UECompTree() override = default;

  int Init(PHCompositeNode *topNode) override;
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_segment(int segment) { m_segment = segment; }
  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }
  void set_tower_prefix(const std::string &prefix) { m_tower_prefix = prefix; }
  void set_eventheader_node(const std::string &name) { m_eventheader_node = name; }
  void set_centrality_node(const std::string &name) { m_cent_node = name; }
  void set_minbias_node(const std::string &name) { m_minbias_node = name; }
  void set_mbd_node(const std::string &name) { m_mbd_node = name; }
  /// "" disables the sEPD branches
  void set_eventplane_node(const std::string &name) { m_eventplane_node = name; }

  /// seeds: jets of \p nodes with prop_SeedItr == seed_itr (all jets if seed_itr < 0); seed_src is the
  /// index of the node in \p nodes. If \p comp_node is set, constituents come from the jet with the same
  /// id in that container. \p extra is stored as <prefix>_prop.
  void add_seed_set(const std::string &prefix, const std::vector<std::string> &nodes, int seed_itr,
                    const std::string &comp_node = "", Jet::PROPERTY extra = Jet::PROPERTY::no_property);
  void add_caloflow(const std::string &prefix, const std::string &node);
  void add_background(const std::string &prefix, const std::string &node);
  /// nominal TowerBackground and the SetFlow(1) twin (see above); branches iter_v2_*
  void set_iterative_v2_nodes(const std::string &nominal, const std::string &calo_plane)
  {
    m_iter_bkg_nominal = nominal;
    m_iter_bkg_calo = calo_plane;
  }
  void add_rho(const std::string &prefix, const std::vector<std::string> &nodes);

  /// "" disables the truth particles
  void set_hepmc_node(const std::string &name) { m_hepmc_node = name; }
  void set_hijing_embedding_id(int id) { m_hijing_id = id; }
  void set_truth_eta_max(float eta) { m_truth_eta_max = eta; }
  void set_field(float bz, float coil_radius_cm)
  {
    m_field_bz = bz;
    m_coil_radius = coil_radius_cm;
  }
  /// truth jets of \p node with pT > pt_min, branches <prefix>_*; constituents need G4TruthInfo
  void add_truth_jets(const std::string &prefix, const std::string &node, float pt_min = 3.0);
  void set_pythia_towers(bool b) { m_do_pythia_towers = b; }
  /// towers whose embedded share of the G4 energy is below this are not written (default 0.01)
  void set_pythia_min_share(float f) { m_pythia_min_share = f; }

 private:
  static constexpr int kNLayer = 3;
  static constexpr int kNEta = 24;
  static constexpr int kNSurf = 4;
  static constexpr int kNSlot = 4;
  static constexpr int kMaxQn = 6;

  struct LayerGeom
  {
    std::string tower_node;
    std::string geom_node;
    TowerInfoContainer *towers{nullptr};
    RawTowerGeomContainer *geom{nullptr};
    int caloid{0};
    float radius{0};       // tower center radius (vertex correction, as TowerJetInput)
    float face_radius{0};  // inner face (truth at the surface)
    std::vector<float> ch_eta;  // per channel, uncorrected eta of the tower center
    std::vector<float> ch_phi;
    std::vector<int> ch_ieta;
    std::vector<int> ch_iphi;
  };

  struct SeedSet
  {
    std::string prefix;
    std::vector<std::string> nodes;
    int seed_itr{-1};
    std::string comp_node;
    Jet::PROPERTY extra{Jet::PROPERTY::no_property};
    std::vector<float> pt, eta, phi, e, prop;
    std::vector<int> src, ncon;
    std::vector<int> con_seed, con_layer, con_ch, con_ieta, con_iphi;
    std::vector<float> con_e, con_eta, con_phi;
    void clear();
  };

  struct FlowSet
  {
    std::string prefix;
    std::string node;
    int failure{1};
    int niter{0};
    int converged{0};
    float psi2_calo{NAN};
    float q2x[kNSlot]{}, q2y[kNSlot]{}, q2err[kNSlot]{}, sumE[kNSlot]{};
    float v2_rp[kNSlot]{}, v2_sepd[kNSlot]{}, v2_calo[kNSlot]{};
    int nmask[kNSlot]{};
    float qnx[kNSlot * kMaxQn]{}, qny[kNSlot * kMaxQn]{};
    std::vector<float> reg_eta, reg_phi, reg_et, reg_sig;
    std::vector<int> reg_src;
    std::vector<int> rt_reg, rt_layer, rt_ch, rt_ieta, rt_iphi;
    std::vector<float> rt_e, rt_ue, rt_eta, rt_phi;
    std::vector<int> ring_layer, ring_ieta, ring_nused, ring_fitted;
    std::vector<float> ring_eta, ring_a;
  };

  struct BkgSet
  {
    std::string prefix;
    std::string node;
    float ue[kNLayer * kNEta]{};
    float v2{NAN};
    float psi2{NAN};
    int nstrips{0};
    int failure{1};
  };

  struct RhoSet
  {
    std::string prefix;
    std::vector<std::string> nodes;
    float rho[kNLayer]{};
    float sigma[kNLayer]{};
  };

  struct TruthJetSet
  {
    std::string prefix;
    std::string node;
    float pt_min{3};
    std::vector<float> pt, eta, phi, e, m;
    std::vector<int> ncon;
    std::vector<int> con_jet, con_pid, con_embed;
    std::vector<float> con_pt, con_eta, con_phi, con_e;
  };

  /// count- and E_T-weighted cos/sin 2phi sums at one surface
  struct SurfSums
  {
    double n{0}, ncos{0}, nsin{0};
    double et{0}, etcos{0}, etsin{0};
  };
  struct TruthBranches
  {
    float n[kNSurf]{}, sumET[kNSurf]{};
    float q2x_N[kNSurf]{}, q2y_N[kNSurf]{}, v2_N[kNSurf]{}, psi2_N[kNSurf]{};
    float q2x_ET[kNSurf]{}, q2y_ET[kNSurf]{}, v2_ET[kNSurf]{}, psi2_ET[kNSurf]{};
  };

  int cache_geometry(PHCompositeNode *topNode);
  void reset_event();
  void fill_event(PHCompositeNode *topNode);
  void fill_seeds(PHCompositeNode *topNode, SeedSet &ss);
  void fill_flow(PHCompositeNode *topNode, FlowSet &fs);
  void fill_background(PHCompositeNode *topNode, BkgSet &bs);
  void fill_iter_v2(PHCompositeNode *topNode);
  void fill_rho(PHCompositeNode *topNode, RhoSet &rs);
  void fill_truth(PHCompositeNode *topNode);
  void fill_truth_jets(PHCompositeNode *topNode, TruthJetSet &ts);
  void fill_pythia_towers(PHCompositeNode *topNode);
  /// layer of a jet constituent source, -1 if not a tower
  static int comp_layer(Jet::SRC src);
  float corr_eta(int layer, float eta) const;
  /// phi where a particle with charge q and (pt, phi0) crosses radius r (cm); false if it does not
  bool phi_at_radius(int q, float pt, float phi0, float r, float &phi) const;
  void warn_once(const std::string &what);
  int charge(int pdg);

  std::string m_outputfile;
  TTree *m_tree{nullptr};
  std::vector<std::string> m_warned;
  std::map<int, int> m_charge_cache;
  bool m_geom_cached{false};
  std::array<LayerGeom, kNLayer> m_layers{};

  std::string m_tower_prefix{"TOWERINFO_CALIB"};
  std::string m_eventheader_node{"EventHeader"};
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::MBD};
  std::string m_cent_node{"CentralityInfo"};
  std::string m_minbias_node{"MinimumBiasInfo"};
  std::string m_mbd_node{"MbdOut"};
  std::string m_eventplane_node{"EventplaneinfoMap"};
  std::string m_hepmc_node{"PHHepMCGenEventMap"};
  int m_hijing_id{0};
  float m_truth_eta_max{1.1};
  float m_field_bz{1.4};
  float m_coil_radius{150.0};
  bool m_do_pythia_towers{false};
  float m_pythia_min_share{0.01};
  std::string m_iter_bkg_nominal;
  std::string m_iter_bkg_calo;

  std::vector<SeedSet> m_seeds;
  std::vector<FlowSet> m_flows;
  std::vector<BkgSet> m_bkgs;
  std::vector<RhoSet> m_rhos;
  std::vector<TruthJetSet> m_tjets;

  // ---- event
  int m_segment{-1};
  int m_run{-999};
  int m_evt{-999};
  float m_zvtx{NAN};
  int m_cent{-999};
  float m_centile{NAN};
  int m_is_minbias{-1};
  float m_mbd_q_N{NAN};
  float m_mbd_q_S{NAN};
  float m_calo_sumET[kNLayer]{};
  float m_b{NAN};
  int m_npart{-999};
  int m_ncoll{-999};
  float m_ecc{NAN};
  float m_psi_rp[6]{};
  float m_sepd_psi2[3]{};  // S, N, NS (shifted)
  float m_sepd_q2x[3]{};
  float m_sepd_q2y[3]{};

  // ---- iterative v2
  float m_iter_psi2_nominal{NAN};
  float m_iter_v2_nominal{NAN};
  float m_iter_psi2_calo{NAN};
  float m_iter_v2_rp{NAN};
  float m_iter_v2_sepd{NAN};
  float m_iter_v2_calo{NAN};
  int m_iter_failure{1};

  // ---- truth
  int m_has_truth{0};
  TruthBranches m_th;  // HIJING
  TruthBranches m_te;  // embedded

  // ---- PYTHIA towers
  int m_g4_nhits{0};
  int m_g4_nhits_noparticle{0};
  std::vector<int> m_pt_layer, m_pt_ieta, m_pt_iphi;
  std::vector<float> m_pt_g4_all, m_pt_g4_emb, m_pt_e_reco, m_pt_e_emb;
};

#endif
