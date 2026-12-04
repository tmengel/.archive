#ifndef RHOFLOW_SUBTRACTTOWERSFLOWN_H
#define RHOFLOW_SUBTRACTTOWERSFLOWN_H

//===========================================================
/// \file SubtractTowersFlowN.h
/// \brief SubtractTowers with the UE modulated by any set of flow harmonics from a TowerFlowQn node
//===========================================================

#include <fun4all/SubsysReco.h>

#include <cstdint>
#include <string>
#include <vector>

class PHCompositeNode;

/// As SubtractTowers (jstg03 jetbackground): subtracted E = E - UE(layer, eta strip) x modulation (0 for bad towers;
/// status and time copied), retowered EMCal + IHCal + OHCal, output nodes cloned from the IHCal towers. The modulation
/// is max(0, 1 + 2 sum_n [qx_n cos(n phi) + qy_n sin(n phi)]) over the configured harmonics, from the TowerFlowQn node
/// (no modulation if it is not valid); with harmonics {2} it is SubtractTowers' 1 + 2 v2 cos 2(phi - Psi2).
class SubtractTowersFlowN : public SubsysReco
{
 public:
  explicit SubtractTowersFlowN(const std::string &name = "SubtractTowersFlowN")
    : SubsysReco(name)
  {
  }

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  void set_towerNodePrefix(const std::string &prefix) { m_prefix = prefix; }
  void set_output_prefix(const std::string &prefix) { m_out_prefix = prefix; }
  void set_inputTowerBackgroundNode(const std::string &name) { m_bkg_node = name; }
  void set_flow_node(const std::string &name) { m_flow_node = name; }
  /// harmonics of the modulation (1 .. TowerFlowQn::kMaxHarmonic); empty: no modulation
  void set_harmonics(const std::vector<int> &h) { m_harmonics = h; }

 private:
  std::string m_prefix{"TOWERINFO_CALIB"};
  std::string m_out_prefix{"TOWERINFO_RHOFLOW"};
  std::string m_bkg_node{"TowerInfoBackground_Rho"};
  std::string m_flow_node{"TowerFlowQn_Rho"};
  std::vector<int> m_harmonics{1, 2, 3, 4};
  unsigned int m_mask{0};
  uint64_t m_n_events{0};
  uint64_t m_n_modulated{0};
  uint64_t m_n_clamped{0};
};

#endif
