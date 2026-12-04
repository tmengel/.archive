#include "SubtractTowersFlowN.h"

#include "TowerFlowQn.h"

#include <jetbackground/TowerBackground.h>

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>

namespace
{
  const std::array<std::string, 3> kIn = {"_CEMC_RETOWER", "_HCALIN", "_HCALOUT"};
  const std::array<std::string, 3> kNode = {"CEMC", "HCALIN", "HCALOUT"};
}  // namespace

int SubtractTowersFlowN::InitRun(PHCompositeNode *topNode)
{
  m_mask = 0;
  for (const int n : m_harmonics)
  {
    if (n >= 1 && n <= TowerFlowQn::kMaxHarmonic)
    {
      m_mask |= 1U << (n - 1);
    }
  }
  PHNodeIterator iter(topNode);
  auto *hcal_towers = findNode::getClass<TowerInfoContainer>(topNode, m_prefix + "_HCALIN");
  if (!hcal_towers)
  {
    std::cout << PHWHERE << " " << m_prefix << "_HCALIN missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  for (int l = 0; l < 3; ++l)
  {
    const std::string out = m_out_prefix + kIn[l] + "_SUB1";
    if (findNode::getClass<TowerInfoContainer>(topNode, out))
    {
      continue;
    }
    auto *det = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", kNode[l]));
    if (!det)
    {
      std::cout << PHWHERE << " " << kNode[l] << " node missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    det->addNode(new PHIODataNode<PHObject>(dynamic_cast<TowerInfoContainer *>(hcal_towers->CloneMe()), out, "PHObject"));
  }
  std::cout << Name() << ": " << m_prefix << " - " << m_bkg_node << " x modulation(" << m_flow_node << ", harmonics";
  for (const int n : m_harmonics)
  {
    std::cout << " " << n;
  }
  std::cout << ") -> " << m_out_prefix << "_*_SUB1" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int SubtractTowersFlowN::process_event(PHCompositeNode *topNode)
{
  auto *background = findNode::getClass<TowerBackground>(topNode, m_bkg_node);
  auto *flow = findNode::getClass<TowerFlowQn>(topNode, m_flow_node);
  auto *geomIH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  auto *geomOH = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!background || !flow || !geomIH || !geomOH)
  {
    std::cout << PHWHERE << " " << m_bkg_node << ", " << m_flow_node << " or the HCal geometry missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  ++m_n_events;
  const bool modulate = flow->is_valid() && m_mask != 0;
  m_n_modulated += modulate ? 1 : 0;
  bool clamped = false;
  for (int l = 0; l < 3; ++l)
  {
    auto *in = findNode::getClass<TowerInfoContainer>(topNode, m_prefix + kIn[l]);
    auto *out = findNode::getClass<TowerInfoContainer>(topNode, m_out_prefix + kIn[l] + "_SUB1");
    if (!in || !out)
    {
      std::cout << PHWHERE << " " << m_prefix + kIn[l] << " or its output missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    // the retowered EMCal is on the IHCal grid
    auto *geom = l == 2 ? geomOH : geomIH;
    const auto caloid = l == 2 ? RawTowerDefs::CalorimeterId::HCALOUT : RawTowerDefs::CalorimeterId::HCALIN;
    const std::vector<float> ue = background->get_UE(l);
    for (unsigned int ch = 0; ch < in->size(); ++ch)
    {
      TowerInfo *tower = in->get_tower_at_channel(ch);
      const unsigned int key = in->encode_key(ch);
      const int ieta = in->getTowerEtaBin(key);
      const int iphi = in->getTowerPhiBin(key);
      float UE = ue.at(ieta);
      if (modulate)
      {
        const float phi = static_cast<float>(geom->get_tower_geometry(RawTowerDefs::encode_towerid(caloid, ieta, iphi))->get_phi());
        float mod = flow->modulation(phi, m_mask);
        if (mod < 0)
        {
          mod = 0;
          clamped = true;
        }
        UE *= mod;
      }
      const float new_energy = tower->get_isGood() ? tower->get_energy() - UE : 0;
      TowerInfo *t = out->get_tower_at_channel(ch);
      t->set_status(tower->get_status());
      t->set_time(tower->get_time());
      t->set_energy(new_energy);
    }
  }
  m_n_clamped += clamped ? 1 : 0;
  return Fun4AllReturnCodes::EVENT_OK;
}

int SubtractTowersFlowN::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << "::End - " << m_n_events << " events, " << m_n_modulated << " modulated, " << m_n_clamped
            << " with a negative modulation clamped to 0" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
