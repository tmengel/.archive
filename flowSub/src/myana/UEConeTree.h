#ifndef MYANA_UECONETREE_H
#define MYANA_UECONETREE_H

//===========================================================
/// \file UEConeTree.h
/// \brief Per-ring tower sums and random cones, a friend of UECompTree for the pedestal checks
//===========================================================

#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertex.h>

#include <array>
#include <string>
#include <vector>

class PHCompositeNode;
class RawTowerGeomContainer;
class TowerInfoContainer;
class TRandom3;
class TTree;

/// One entry per event, tree "T", in the same event order as UECompTree for the same input files (check
/// segment / evt). Layers 0 = EMCal (retowered, IHCal grid), 1 = IHCal, 2 = OHCal; flat arrays are indexed
/// [layer * 24 + ieta] (towers' own eta bin) and, for cones, [ir * 72 + layer * 24 + ieta].
///   segment, evt, zvtx
///   ring_sumE[72], ring_ngood[72]        sum of the energy of the good towers of each eta ring, and their number
///   rc_R[5]                              cone radii (default 0.2 ... 0.6)
///   rc_eta[5], rc_phi[5], rc_ntry[5]     one random cone per radius: axis (vertex-corrected eta), tries needed
///   rc_sumET[360]                        sum over the cone's good towers of E / cosh(eta_corr), per layer and eta bin
///   rc_invcosh[360]                      sum over the same towers of 1 / cosh(eta_corr)
///   rc_ngood[360]                        their number
/// A tower is in a cone if its centre (eta corrected for the vertex at the layer radius, as TowerJetInput)
/// is within R of the axis. The axis is uniform in phi and in |eta| < eta_max - R. With a truth-jet node set,
/// cones within dR_excl of the leading or subleading truth jet are thrown again (up to 1000 tries;
/// rc_eta = NaN if none fits). Random numbers are seeded per event (segment, evt), so the cones are
/// reproducible. The pedestal-subtracted cone pT for a UE estimate ue[layer * 24 + ieta] (energy per tower) is
///   delta pT = sum_layer,ieta ( rc_sumET - ue * rc_invcosh ).
class UEConeTree : public SubsysReco
{
 public:
  explicit UEConeTree(const std::string &outputfile = "UECONE_TREE.root");
  ~UEConeTree() override;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_segment(int segment) { m_segment = segment; }
  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }
  void set_tower_prefix(const std::string &prefix) { m_tower_prefix = prefix; }
  /// "" (default): no exclusion
  void set_truth_jet_node(const std::string &node, float dr_excl = 0.8)
  {
    m_truth_jet_node = node;
    m_dr_excl = dr_excl;
  }
  void set_eta_max(float eta) { m_eta_max = eta; }

 private:
  static constexpr int kNLayer = 3;
  static constexpr int kNEta = 24;
  static constexpr int kNR = 5;

  int cache_geometry(PHCompositeNode *topNode);

  std::string m_outputfile;
  TTree *m_tree{nullptr};
  TRandom3 *m_rng{nullptr};
  bool m_geom_cached{false};

  std::string m_tower_prefix{"TOWERINFO_CALIB"};
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::MBD};
  std::string m_truth_jet_node;
  float m_dr_excl{0.8};
  float m_eta_max{1.1};

  struct Layer
  {
    std::string node;
    TowerInfoContainer *towers{nullptr};
    float radius{0};
    std::vector<float> eta;  // per channel, uncorrected tower-centre eta
    std::vector<float> phi;
    std::vector<int> ieta;
  };
  std::array<Layer, kNLayer> m_layers{};

  int m_segment{-1};
  int m_evt{-1};
  float m_zvtx{0};
  float m_ring_sumE[kNLayer * kNEta]{};
  int m_ring_ngood[kNLayer * kNEta]{};
  float m_rc_R[kNR]{0.2, 0.3, 0.4, 0.5, 0.6};
  float m_rc_eta[kNR]{};
  float m_rc_phi[kNR]{};
  int m_rc_ntry[kNR]{};
  float m_rc_sumET[kNR * kNLayer * kNEta]{};
  float m_rc_invcosh[kNR * kNLayer * kNEta]{};
  int m_rc_ngood[kNR * kNLayer * kNEta]{};
};

#endif
