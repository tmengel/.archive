#ifndef MYANA_TOWERDUMPTREE_H
#define MYANA_TOWERDUMPTREE_H

//===========================================================
/// \file TowerDumpTree.h
/// \brief Every tower's energy on the HCal grid, a friend of UECompTree for the seed-exclusion checks
//===========================================================

#include <fun4all/SubsysReco.h>

#include <globalvertex/GlobalVertex.h>

#include <array>
#include <string>
#include <vector>

class PHCompositeNode;
class TowerInfoContainer;
class TTree;

/// Tree "T", one entry per event, same event order as UECompTree for the same input files:
///   segment, evt, zvtx
///   e[4608]       tower energy at [layer * 1536 + ieta * 64 + iphi] (layer 0 = EMCal retowered, 1 = IHCal,
///                 2 = OHCal); NaN for bad (not isGood) or missing towers
/// Tree "G", one entry: the grid geometry
///   eta[72]       tower-centre eta per [layer * 24 + ieta], uncorrected (RawTowerGeom::get_eta, IHCal grid for
///                 layers 0 and 1 as DetermineTowerBackground)
///   radius[3]     layer radius (EMCal for layer 0), for the vertex correction asinh((sinh(eta) r - z) / r)
///   phi[192]      tower-centre phi per [layer * 64 + iphi]
class TowerDumpTree : public SubsysReco
{
 public:
  static constexpr int kNLayer = 3;
  static constexpr int kNEta = 24;
  static constexpr int kNPhi = 64;

  explicit TowerDumpTree(const std::string &outputfile = "TOWERDUMP_TREE.root");
  ~TowerDumpTree() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_segment(int segment) { m_segment = segment; }
  void set_vertex_type(GlobalVertex::VTXTYPE type) { m_vertex_type = type; }
  void set_tower_prefix(const std::string &prefix) { m_tower_prefix = prefix; }

 private:
  int cache_geometry(PHCompositeNode *topNode);

  std::string m_outputfile;
  TTree *m_tree{nullptr};
  TTree *m_geo{nullptr};
  bool m_geom_cached{false};
  std::string m_tower_prefix{"TOWERINFO_CALIB"};
  GlobalVertex::VTXTYPE m_vertex_type{GlobalVertex::MBD};

  std::array<TowerInfoContainer *, kNLayer> m_towers{};
  std::array<std::vector<int>, kNLayer> m_index{};  // per channel: ieta * 64 + iphi, -1 if off grid

  int m_segment{-1};
  int m_evt{-1};
  float m_zvtx{0};
  float m_e[kNLayer * kNEta * kNPhi]{};
  float m_geta[kNLayer * kNEta]{};
  float m_gradius[kNLayer]{};
  float m_gphi[kNLayer * kNPhi]{};
};

#endif
