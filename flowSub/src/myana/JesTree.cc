#include "JesTree.h"

#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityInfo.h>

#include <ffaobjects/EventHeader.h>

#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <mbd/MbdOut.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TTree.h>

#include <cmath>
#include <iostream>

JesTree::JesTree(const std::string &outputfile)
  : SubsysReco("JesTree")
  , m_outputfile(outputfile)
{
}

int JesTree::Init(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_tree = new TTree("T", "event info, truth and reco jets");
  m_tree->Branch("evt", &m_evt, "evt/I");
  m_tree->Branch("cent", &m_cent, "cent/F");
  m_tree->Branch("is_minbias", &m_is_minbias, "is_minbias/I");
  m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
  m_tree->Branch("mbd_q", &m_mbd_q, "mbd_q/F");
  for (auto &s : m_sets)
  {
    m_tree->Branch((s.label + "_pt").c_str(), &s.pt);
    m_tree->Branch((s.label + "_eta").c_str(), &s.eta);
    m_tree->Branch((s.label + "_phi").c_str(), &s.phi);
    m_tree->Branch((s.label + "_e").c_str(), &s.e);
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int JesTree::process_event(PHCompositeNode *topNode)
{
  m_evt = -1;
  if (auto *hdr = findNode::getClass<EventHeader>(topNode, "EventHeader"))
  {
    m_evt = hdr->get_EvtSequence();
  }
  m_cent = -1;
  if (auto *cent = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo"))
  {
    m_cent = cent->get_centile(CentralityInfo::PROP::mbd_NS);
  }
  m_is_minbias = 0;
  if (auto *mb = findNode::getClass<MinimumBiasInfo>(topNode, "MinimumBiasInfo"))
  {
    m_is_minbias = mb->isAuAuMinimumBias() ? 1 : 0;
  }
  m_zvtx = NAN;
  if (auto *vmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap"))
  {
    auto v = vmap->get_gvtxs_with_type({m_vertex_type});
    if (!v.empty() && v.front())
    {
      m_zvtx = v.front()->get_z();
    }
  }
  m_mbd_q = NAN;
  if (auto *mbd = findNode::getClass<MbdOut>(topNode, "MbdOut"))
  {
    m_mbd_q = mbd->get_q(0) + mbd->get_q(1);
  }
  for (auto &s : m_sets)
  {
    s.pt.clear();
    s.eta.clear();
    s.phi.clear();
    s.e.clear();
    auto *jc = findNode::getClass<JetContainer>(topNode, s.node);
    if (!jc)
    {
      if (Verbosity() > 0)
      {
        std::cout << PHWHERE << Name() << ": no " << s.node << std::endl;
      }
      continue;
    }
    for (auto *j : *jc)
    {
      if (!j || !(j->get_pt() >= s.minpt) || !(std::abs(j->get_eta()) < 1.5))
      {
        continue;
      }
      s.pt.push_back(j->get_pt());
      s.eta.push_back(j->get_eta());
      s.phi.push_back(j->get_phi());
      s.e.push_back(j->get_e());
    }
  }
  m_tree->Fill();
  return Fun4AllReturnCodes::EVENT_OK;
}

int JesTree::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  m_tree->Write();
  PHTFileServer::get().close();
  return Fun4AllReturnCodes::EVENT_OK;
}
