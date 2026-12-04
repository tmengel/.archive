#include "PyoTowerMaker.h"

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoContainerv1.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <cmath>
#include <iostream>

namespace
{
  const char *kDets[3] = {"CEMC", "HCALIN", "HCALOUT"};
}

PyoTowerMaker::PyoTowerMaker(const std::string &name)
  : SubsysReco(name)
{
}

int PyoTowerMaker::InitRun(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);
  auto *dst = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dst)
  {
    std::cout << PHWHERE << Name() << ": no DST node" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  for (int l = 0; l < 3; ++l)
  {
    const std::string out = m_out_prefix + "_" + kDets[l];
    if (findNode::getClass<TowerInfoContainer>(topNode, out))
    {
      continue;
    }
    if (!findNode::getClass<TowerInfoContainer>(topNode, m_emb_prefix + "_" + kDets[l]) || !findNode::getClass<TowerInfoContainer>(topNode, m_hij_prefix + "_" + kDets[l]))
    {
      std::cout << PHWHERE << Name() << ": input towers of " << kDets[l] << " missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    auto *c = new TowerInfoContainerv1(l == 0 ? TowerInfoContainer::DETECTOR::EMCAL : TowerInfoContainer::DETECTOR::HCAL);
    dst->addNode(new PHIODataNode<PHObject>(c, out, "PHObject"));
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int PyoTowerMaker::process_event(PHCompositeNode *topNode)
{
  ++m_nevt;
  for (int l = 0; l < 3; ++l)
  {
    auto *emb = findNode::getClass<TowerInfoContainer>(topNode, m_emb_prefix + "_" + kDets[l]);
    auto *hij = findNode::getClass<TowerInfoContainer>(topNode, m_hij_prefix + "_" + kDets[l]);
    auto *out = findNode::getClass<TowerInfoContainer>(topNode, m_out_prefix + "_" + kDets[l]);
    if (!emb || !hij || !out || emb->size() != hij->size() || emb->size() != out->size())
    {
      std::cout << PHWHERE << Name() << ": towers of " << kDets[l] << " missing or sized differently" << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
    for (unsigned int ch = 0; ch < emb->size(); ++ch)
    {
      auto *a = emb->get_tower_at_channel(ch);
      auto *b = hij->get_tower_at_channel(ch);
      auto *o = out->get_tower_at_channel(ch);
      o->copy_tower(a);
      float de = 0;
      if (a->get_isGood() && b->get_isGood() && std::isfinite(a->get_energy()) && std::isfinite(b->get_energy()))
      {
        de = a->get_energy() - b->get_energy();
        if (std::abs(de) < m_threshold)
        {
          de = 0;
        }
      }
      if (de != 0)
      {
        ++m_nkept[l];
      }
      o->set_energy(de);
    }
  }
  if (Verbosity() > 0 && m_nevt % 100 == 1)
  {
    std::cout << Name() << ": event " << m_nevt << ", towers kept per event so far " << m_nkept[0] / m_nevt << " / " << m_nkept[1] / m_nevt << " / " << m_nkept[2] / m_nevt << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
