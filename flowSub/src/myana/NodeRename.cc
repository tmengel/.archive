#include "NodeRename.h"

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/phool.h>

#include <iostream>

NodeRename::NodeRename(const std::string &name)
  : SubsysReco(name)
{
}

void NodeRename::add_rename(const std::string &from, const std::string &to)
{
  m_pairs.push_back(std::make_pair(from, to));
}

int NodeRename::InitRun(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);
  for (const auto &[from, to] : m_pairs)
  {
    PHNode *node = iter.findFirst("PHIODataNode", from);
    if (!node)
    {
      std::cout << PHWHERE << Name() << ": node " << from << " not found" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    if (iter.findFirst("PHIODataNode", to))
    {
      std::cout << PHWHERE << Name() << ": node " << to << " exists already" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    node->setName(to);
    std::cout << Name() << ": renamed " << from << " -> " << to << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
