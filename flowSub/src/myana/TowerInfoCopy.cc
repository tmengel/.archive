#include "TowerInfoCopy.h"

#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>
#include <calobase/TowerInfoContainerSimv1.h>
#include <calobase/TowerInfoContainerv1.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <iostream>

TowerInfoCopy::TowerInfoCopy(const std::string &name)
  : SubsysReco(name)
{
}

void TowerInfoCopy::add_copy(const std::string &source, const std::string &destination)
{
  m_pairs.push_back(std::make_pair(source, destination));
}

int TowerInfoCopy::InitRun(PHCompositeNode * /*topNode*/)
{
  m_created = false;  // the source containers exist only after the first event's modules ran
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerInfoCopy::process_event(PHCompositeNode *topNode)
{
  if (!m_created)
  {
    PHNodeIterator iter(topNode);
    auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
    if (!dstNode)
    {
      std::cout << PHWHERE << Name() << ": DST node missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    for (const auto &[src, dst] : m_pairs)
    {
      auto *source = findNode::getClass<TowerInfoContainer>(topNode, src);
      if (!source)
      {
        std::cout << PHWHERE << Name() << ": source node " << src << " missing" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
      if (findNode::getClass<TowerInfoContainer>(topNode, dst))
      {
        continue;
      }
      // a fresh container of the source's type and detector (CloneMe of the Sim container shares its TClonesArray)
      TowerInfoContainer *clone = nullptr;
      if (dynamic_cast<TowerInfoContainerSimv1 *>(source))
      {
        clone = new TowerInfoContainerSimv1(source->get_detectorid());
      }
      else if (dynamic_cast<TowerInfoContainerv1 *>(source))
      {
        clone = new TowerInfoContainerv1(source->get_detectorid());
      }
      else
      {
        clone = dynamic_cast<TowerInfoContainer *>(source->CloneMe());
      }
      if (!clone || clone->size() != source->size())
      {
        std::cout << PHWHERE << Name() << ": " << src << " cannot be copied (type " << source->ClassName() << ")" << std::endl;
        return Fun4AllReturnCodes::ABORTRUN;
      }
      dstNode->addNode(new PHIODataNode<PHObject>(clone, dst, "PHObject"));
      std::cout << Name() << ": created " << dst << " as a copy of " << src << std::endl;
    }
    m_created = true;
  }
  for (const auto &[src, dst] : m_pairs)
  {
    auto *source = findNode::getClass<TowerInfoContainer>(topNode, src);
    auto *target = findNode::getClass<TowerInfoContainer>(topNode, dst);
    if (!source || !target || source->size() != target->size())
    {
      std::cout << PHWHERE << Name() << ": " << src << " / " << dst << " missing or sizes differ" << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
    for (unsigned int ch = 0; ch < source->size(); ++ch)
    {
      target->get_tower_at_channel(ch)->copy_tower(source->get_tower_at_channel(ch));
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
