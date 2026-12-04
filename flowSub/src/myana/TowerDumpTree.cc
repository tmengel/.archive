#include "TowerDumpTree.h"

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <ffaobjects/EventHeader.h>

#include <globalvertex/GlobalVertexMap.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>

TowerDumpTree::TowerDumpTree(const std::string &outputfile)
  : SubsysReco("TowerDumpTree")
  , m_outputfile(outputfile)
{
}

int TowerDumpTree::Init(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_tree = new TTree("T", "tower energies on the HCal grid");
  m_tree->Branch("segment", &m_segment, "segment/I");
  m_tree->Branch("evt", &m_evt, "evt/I");
  m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
  m_tree->Branch("e", m_e, ("e[" + std::to_string(kNLayer * kNEta * kNPhi) + "]/F").c_str());
  m_geo = new TTree("G", "grid geometry");
  m_geo->Branch("eta", m_geta, ("eta[" + std::to_string(kNLayer * kNEta) + "]/F").c_str());
  m_geo->Branch("radius", m_gradius, ("radius[" + std::to_string(kNLayer) + "]/F").c_str());
  m_geo->Branch("phi", m_gphi, ("phi[" + std::to_string(kNLayer * kNPhi) + "]/F").c_str());
  std::cout << Name() << ": writing " << m_outputfile << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerDumpTree::cache_geometry(PHCompositeNode *topNode)
{
  auto *geom_cemc = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");
  auto *geom_ihcal = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  auto *geom_ohcal = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!geom_cemc || !geom_ihcal || !geom_ohcal)
  {
    std::cout << PHWHERE << Name() << ": tower geometry missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  const std::array<std::string, kNLayer> nodes = {m_tower_prefix + "_CEMC_RETOWER", m_tower_prefix + "_HCALIN", m_tower_prefix + "_HCALOUT"};
  const std::array<RawTowerGeomContainer *, kNLayer> grid = {geom_ihcal, geom_ihcal, geom_ohcal};
  const std::array<RawTowerDefs::CalorimeterId, kNLayer> gridid = {RawTowerDefs::CalorimeterId::HCALIN, RawTowerDefs::CalorimeterId::HCALIN,
                                                                   RawTowerDefs::CalorimeterId::HCALOUT};
  const std::array<std::pair<RawTowerGeomContainer *, RawTowerDefs::CalorimeterId>, kNLayer> radius_src = {{
      {geom_cemc, RawTowerDefs::CalorimeterId::CEMC},
      {geom_ihcal, RawTowerDefs::CalorimeterId::HCALIN},
      {geom_ohcal, RawTowerDefs::CalorimeterId::HCALOUT},
  }};
  std::fill(std::begin(m_geta), std::end(m_geta), NAN);
  std::fill(std::begin(m_gphi), std::end(m_gphi), NAN);
  for (int l = 0; l < kNLayer; ++l)
  {
    m_towers[l] = findNode::getClass<TowerInfoContainer>(topNode, nodes[l]);
    if (!m_towers[l])
    {
      std::cout << PHWHERE << Name() << ": " << nodes[l] << " missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    auto *tg0 = radius_src[l].first->get_tower_geometry(RawTowerDefs::encode_towerid(radius_src[l].second, 0, 0));
    m_gradius[l] = tg0 ? static_cast<float>(tg0->get_center_radius()) : 0;
    const unsigned int nch = m_towers[l]->size();
    m_index[l].assign(nch, -1);
    for (unsigned int ch = 0; ch < nch; ++ch)
    {
      const unsigned int key = m_towers[l]->encode_key(ch);
      const int ieta = m_towers[l]->getTowerEtaBin(key);
      const int iphi = m_towers[l]->getTowerPhiBin(key);
      if (ieta < 0 || ieta >= kNEta || iphi < 0 || iphi >= kNPhi)
      {
        continue;
      }
      auto *tg = grid[l]->get_tower_geometry(RawTowerDefs::encode_towerid(gridid[l], ieta, iphi));
      if (!tg)
      {
        continue;
      }
      m_index[l][ch] = (ieta * kNPhi) + iphi;
      m_geta[(l * kNEta) + ieta] = static_cast<float>(tg->get_eta());
      m_gphi[(l * kNPhi) + iphi] = static_cast<float>(tg->get_phi());
    }
  }
  m_geo->Fill();
  m_geom_cached = true;
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerDumpTree::process_event(PHCompositeNode *topNode)
{
  if (!m_geom_cached)
  {
    const int ret = cache_geometry(topNode);
    if (ret != Fun4AllReturnCodes::EVENT_OK)
    {
      return ret;
    }
  }
  m_evt = -1;
  if (auto *hdr = findNode::getClass<EventHeader>(topNode, "EventHeader"))
  {
    m_evt = hdr->get_EvtSequence();
  }
  m_zvtx = 0;
  if (auto *vmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap"))
  {
    auto v = vmap->get_gvtxs_with_type({m_vertex_type});
    if (!v.empty() && v.front() && std::isfinite(v.front()->get_z()))
    {
      m_zvtx = v.front()->get_z();
    }
  }
  std::fill(std::begin(m_e), std::end(m_e), NAN);
  for (int l = 0; l < kNLayer; ++l)
  {
    for (unsigned int ch = 0; ch < m_towers[l]->size(); ++ch)
    {
      const int idx = m_index[l][ch];
      auto *ti = m_towers[l]->get_tower_at_channel(ch);
      if (idx < 0 || !ti || !ti->get_isGood() || !std::isfinite(ti->get_energy()))
      {
        continue;
      }
      m_e[(l * kNEta * kNPhi) + idx] = ti->get_energy();
    }
  }
  m_tree->Fill();
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerDumpTree::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  m_tree->Write();
  m_geo->Write();
  PHTFileServer::get().close();
  return Fun4AllReturnCodes::EVENT_OK;
}
