#include "NodeSizePrint.h"

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <g4main/PHG4HitContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>

#include <iostream>

NodeSizePrint::NodeSizePrint(const std::string &name)
  : SubsysReco(name)
{
}

void NodeSizePrint::add_node(const std::string &node)
{
  m_nodes.push_back(node);
}

int NodeSizePrint::process_event(PHCompositeNode *topNode)
{
  if (m_count++ >= m_max_events)
  {
    return Fun4AllReturnCodes::EVENT_OK;
  }
  std::cout << Name() << ":";
  for (const auto &n : m_nodes)
  {
    if (auto *h = findNode::getClass<PHG4HitContainer>(topNode, n))
    {
      std::cout << " " << n << " " << h->size() << " hits;";
    }
    else if (auto *t = findNode::getClass<TowerInfoContainer>(topNode, n))
    {
      double e = 0;
      for (unsigned int ch = 0; ch < t->size(); ++ch)
      {
        e += t->get_tower_at_channel(ch)->get_energy();
      }
      std::cout << " " << n << " sum E " << e << ";";
    }
    else
    {
      std::cout << " " << n << " missing;";
    }
  }
  std::cout << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
