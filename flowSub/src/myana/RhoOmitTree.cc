#include "RhoOmitTree.h"

#include <jetbackground/TowerRho.h>

#include <ffaobjects/EventHeader.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TTree.h>

#include <cmath>
#include <iostream>

RhoOmitTree::RhoOmitTree(const std::string &outputfile)
  : SubsysReco("RhoOmitTree")
  , m_outputfile(outputfile)
{
}

void RhoOmitTree::add_setting(int nomit, const std::vector<std::string> &layer_nodes)
{
  if (m_nset >= kMaxOmit || layer_nodes.size() != kNLayer)
  {
    std::cout << PHWHERE << Name() << ": setting " << nomit << " ignored (max " << kMaxOmit << " settings, " << kNLayer << " nodes each)" << std::endl;
    return;
  }
  m_nomit[m_nset++] = nomit;
  m_nodes.push_back(layer_nodes);
}

int RhoOmitTree::Init(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_tree = new TTree("T", "per-layer rho vs number of omitted hardest jets");
  const std::string K = "[" + std::to_string(kMaxOmit) + "]";
  const std::string LK = "[" + std::to_string(kNLayer * kMaxOmit) + "]";
  m_tree->Branch("segment", &m_segment, "segment/I");
  m_tree->Branch("evt", &m_evt, "evt/I");
  m_tree->Branch("nset", &m_nset, "nset/I");
  m_tree->Branch("nomit", m_nomit, ("nomit" + K + "/I").c_str());
  m_tree->Branch("rho", m_rho, ("rho" + LK + "/F").c_str());
  m_tree->Branch("sigma", m_sigma, ("sigma" + LK + "/F").c_str());
  std::cout << Name() << ": writing " << m_outputfile << ", " << m_nset << " omit settings" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int RhoOmitTree::process_event(PHCompositeNode *topNode)
{
  auto *evthead = findNode::getClass<EventHeader>(topNode, "EventHeader");
  m_evt = evthead ? evthead->get_EvtSequence() : -1;
  for (int k = 0; k < kMaxOmit; ++k)
  {
    for (int l = 0; l < kNLayer; ++l)
    {
      float rho = NAN;
      float sigma = NAN;
      if (k < m_nset)
      {
        auto *tr = findNode::getClass<TowerRho>(topNode, m_nodes[k][l]);
        if (tr)
        {
          rho = tr->get_rho();
          sigma = tr->get_sigma();
        }
      }
      m_rho[(l * kMaxOmit) + k] = rho;
      m_sigma[(l * kMaxOmit) + k] = sigma;
    }
  }
  m_tree->Fill();
  return Fun4AllReturnCodes::EVENT_OK;
}

int RhoOmitTree::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  m_tree->Write();
  PHTFileServer::get().close();
  return Fun4AllReturnCodes::EVENT_OK;
}
