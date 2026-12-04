#ifndef MYANA_RHOOMITTREE_H
#define MYANA_RHOOMITTREE_H

//===========================================================
/// \file RhoOmitTree.h
/// \brief Per-layer rho and sigma for several numbers of omitted hardest jets, a friend of UECompTree
//===========================================================

#include <fun4all/SubsysReco.h>

#include <string>
#include <vector>

class PHCompositeNode;
class TTree;

/// One entry per event, tree "T", in the same event order as UECompTree for the same input files.
///   segment, evt
///   nomit[kMaxOmit]                   the numbers of omitted hardest jets, in the order the nodes were added per layer
///   rho[3 * kMaxOmit], sigma[...]     TowerRho of layer l (0 = EMCal retowered, 1 = IHCal, 2 = OHCal) and setting k
///                                     at [l * kMaxOmit + k]; NaN if the node is missing
/// The pedestal of setting k follows from the nominal one (UECompTree rho_bkg_ue, nomit = 2) as
///   ue_k = rho_bkg_ue * rho_k / rho_nominal, since TowerRhoToBackground's UE is linear in rho.
class RhoOmitTree : public SubsysReco
{
 public:
  static constexpr int kNLayer = 3;
  static constexpr int kMaxOmit = 8;

  explicit RhoOmitTree(const std::string &outputfile = "RHOOMIT_TREE.root");
  ~RhoOmitTree() override = default;

  int Init(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_segment(int segment) { m_segment = segment; }
  /// the TowerRho nodes of one omit setting, one per layer (EMCal, IHCal, OHCal)
  void add_setting(int nomit, const std::vector<std::string> &layer_nodes);

 private:
  std::string m_outputfile;
  TTree *m_tree{nullptr};
  std::vector<std::vector<std::string>> m_nodes;

  int m_segment{-1};
  int m_evt{-1};
  int m_nset{0};
  int m_nomit[kMaxOmit]{};
  float m_rho[kNLayer * kMaxOmit]{};
  float m_sigma[kNLayer * kMaxOmit]{};
};

#endif
