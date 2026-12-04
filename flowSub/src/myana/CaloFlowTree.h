#ifndef MYANA_CALOFLOWTREE_H
#define MYANA_CALOFLOWTREE_H

//===========================================================
/// \file CaloFlowTree.h
/// \brief Tree of the calorimeter v2 (CaloFlow nodes), the event planes and the truth flow
//===========================================================

#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertex.h>

#include <cmath>
#include <map>
#include <string>
#include <vector>

class CaloFlow;
class PHCompositeNode;
class TTree;

/// One entry per event, tree "T":
///  - event: run, evt, segment, zvtx, centrality, MB flag, MBD charge;
///  - truth plane (EventHeader, HIJING flow afterburner): b, npart, ncoll, ecc, psi_rp[n-1] = Psi_n;
///  - sEPD planes (EventplaneinfoMap), if present;
///  - truth flow of the HIJING particles (HepMC event with the configured embedding id,
///    status 1, no neutrinos, |eta| < truth_eta_max): E- and E_T-weighted q2 = <cos 2phi>,
///    <sin 2phi> and v2 with respect to Psi_2, the same E_T-weighted for charged and for
///    neutral particles only, and E_T-weighted with every charged particle's phi taken where
///    it reaches the EMCal radius in the solenoid field (particles that curl up before it are
///    dropped) -- the truth v2 as the calorimeter can see it;
///    count-weighted q2 and v2 in pT bins, and the E_T-weighted v2 the afterburner put in
///    (its v2(b, eta, pT), see below);
///  - the same sums for all other HepMC events (the embedded hard scattering, PYTHIA);
///  - truth jets above a pT threshold (optional);
///  - for every CaloFlow node, prefixed: Psi2 used, v2 and q2 per slot (CEMC, HCALIN,
///    HCALOUT, ALL) and eta half, their errors and normalizations, the excluded regions,
///    and, when truth particles exist, the fraction of HIJING and of embedded truth E_T that
///    fell inside the excluded regions and each truth jet's distance to the nearest region.
/// A missing optional node leaves its branches at NaN / -999 (a warning is printed once).
class CaloFlowTree : public SubsysReco
{
 public:
  explicit CaloFlowTree(const std::string &outputfile = "CALOFLOW_TREE.root");
  ~CaloFlowTree() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  /// store a CaloFlow node; branches are named <prefix>_... (default prefix: the node name)
  void add_caloflow_node(const std::string &node, const std::string &prefix = "");

  void set_segment(int segment) { m_segment = segment; }
  void set_eventheader_node(const std::string &name) { m_eventheader_node = name; }
  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }
  void set_centrality_node(const std::string &name) { m_cent_node = name; }
  void set_minbias_node(const std::string &name) { m_minbias_node = name; }
  void set_mbd_node(const std::string &name) { m_mbd_node = name; }
  void set_eventplane_node(const std::string &name) { m_eventplane_node = name; }
  /// "" disables the truth particles
  void set_hepmc_node(const std::string &name) { m_hepmc_node = name; }
  /// embedding id of the HIJING event (the one carrying the flow); every other event is "embedded"
  void set_hijing_embedding_id(int id) { m_hijing_id = id; }
  void set_truth_eta_max(float eta) { m_truth_eta_max = eta; }
  /// pT bin edges (GeV) for the count-weighted truth v2
  void set_truth_pt_bins(const std::vector<float> &edges) { m_pt_edges = edges; }
  /// "" (default) disables the truth jets
  /// uniform solenoid field (T) and radius (cm) for the "_emcal" truth v2 (phi at the EMCal)
  void set_field(float bz, float radius)
  {
    m_field_bz = bz;
    m_field_radius = radius;
  }
  void set_truth_jet_node(const std::string &name, float pt_min = 5.0)
  {
    m_truth_jet_node = name;
    m_truth_jet_ptmin = pt_min;
  }

 private:
  static constexpr int kNLayer = 4;
  static constexpr int kMaxPtBins = 32;

  struct FlowBranches
  {
    std::string node;
    std::string prefix;
    float psi2{0};
    int psi2_src{0};
    int failure{1};
    int niter{0};
    int converged{0};
    int mask_shape{0};
    float mask_radius{0};
    float v2[kNLayer]{};
    float q2x[kNLayer]{};
    float q2y[kNLayer]{};
    float q2x_S[kNLayer]{};
    float q2y_S[kNLayer]{};
    float q2x_N[kNLayer]{};
    float q2y_N[kNLayer]{};
    float q2err[kNLayer]{};
    float sumE[kNLayer]{};
    int ntow[kNLayer]{};
    int nmask[kNLayer]{};
    int nring[kNLayer]{};
    int nexcl{0};
    std::vector<float> excl_eta;
    std::vector<float> excl_phi;
    std::vector<float> excl_et;
    std::vector<float> excl_sig;
    std::vector<int> excl_src;
    // truth diagnostics of the rejection
    float hij_et_masked{0};
    float emb_et_masked{0};
    std::vector<float> tjet_dr;
    // per event
    double hij_et_in{0};
    double emb_et_in{0};
  };

  /// E-, E_T- and count-weighted sums of cos 2phi, sin 2phi over a set of particles
  struct TruthSums
  {
    int n{0};
    double e{0};
    double et{0};
    double ecos{0};
    double esin{0};
    double etcos{0};
    double etsin{0};
    double et_v2model{0};
    double et_ch{0};
    double etcos_ch{0};
    double etsin_ch{0};
    double et_calo{0};
    double etcos_calo{0};
    double etsin_calo{0};
    std::vector<int> pt_n;
    std::vector<double> pt_cos;
    std::vector<double> pt_sin;
    void reset(size_t nbins);
  };

  void reset_event();
  void fill_event_info(PHCompositeNode *topNode);
  void fill_caloflow(PHCompositeNode *topNode, FlowBranches &fb);
  void fill_truth(PHCompositeNode *topNode);
  void warn_once(const std::string &what);
  bool in_exclusion(const FlowBranches &fb, float eta, float phi) const;
  /// the v2(b, eta, pT) of the HIJING flow afterburner, MINBIAS algorithm, no fluctuations
  /// and no scale factors (generators/flowAfterburner/AfterburnerAlgo.cc, calc_v2)
  static float afterburner_v2(float b, float eta, float pt);
  /// electric charge of a PDG id (TDatabasePDG, cached); 0 if unknown
  int charge(int pdg);

  std::string m_outputfile;
  TTree *m_tree{nullptr};
  std::vector<std::string> m_warned;
  std::map<int, int> m_charge_cache;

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
  float m_field_radius{93.5};
  std::vector<float> m_pt_edges{0.0, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0, 10.0, 1000.0};
  std::string m_truth_jet_node;
  float m_truth_jet_ptmin{5.0};

  std::vector<FlowBranches> m_flows;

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

  // ---- truth plane
  float m_b{NAN};
  int m_npart{-999};
  int m_ncoll{-999};
  float m_ecc{NAN};
  float m_rplane{NAN};
  float m_psi_rp[6]{};

  // ---- sEPD
  float m_sepd_psi2_S{NAN};
  float m_sepd_psi2_N{NAN};
  float m_sepd_psi2_NS{NAN};

  // ---- truth particles
  TruthSums m_hij;
  TruthSums m_emb;
  int m_npt{0};
  int m_has_truth{0};
  float m_hij_sumE{NAN};
  float m_hij_sumET{NAN};
  float m_hij_q2x_E{NAN};
  float m_hij_q2y_E{NAN};
  float m_hij_q2x_ET{NAN};
  float m_hij_q2y_ET{NAN};
  float m_hij_v2_E{NAN};
  float m_hij_v2_ET{NAN};
  float m_hij_v2_model_ET{NAN};
  float m_hij_sumET_ch{NAN};
  float m_hij_q2x_ET_ch{NAN};
  float m_hij_q2y_ET_ch{NAN};
  float m_hij_v2_ET_ch{NAN};
  float m_hij_sumET_neu{NAN};
  float m_hij_q2x_ET_neu{NAN};
  float m_hij_q2y_ET_neu{NAN};
  float m_hij_v2_ET_neu{NAN};
  float m_hij_sumET_emcal{NAN};
  float m_hij_q2x_ET_emcal{NAN};
  float m_hij_q2y_ET_emcal{NAN};
  float m_hij_v2_ET_emcal{NAN};
  int m_hij_n{0};
  int m_hij_pt_n[kMaxPtBins]{};
  float m_hij_pt_q2x[kMaxPtBins]{};
  float m_hij_pt_q2y[kMaxPtBins]{};
  float m_hij_pt_v2[kMaxPtBins]{};
  int m_emb_n{0};
  float m_emb_sumE{NAN};
  float m_emb_sumET{NAN};
  float m_emb_q2x_E{NAN};
  float m_emb_q2y_E{NAN};
  float m_emb_q2x_ET{NAN};
  float m_emb_q2y_ET{NAN};

  // ---- truth jets
  std::vector<float> m_tjet_pt;
  std::vector<float> m_tjet_eta;
  std::vector<float> m_tjet_phi;
  std::vector<float> m_tjet_e;
};

#endif
