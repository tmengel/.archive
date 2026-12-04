#include "UEConeTree.h"

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <ffaobjects/EventHeader.h>

#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TRandom3.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>

namespace
{
  float dphi_wrap(float a, float b)
  {
    float d = a - b;
    while (d > M_PI)
    {
      d -= 2 * M_PI;
    }
    while (d <= -M_PI)
    {
      d += 2 * M_PI;
    }
    return d;
  }
}  // namespace

UEConeTree::UEConeTree(const std::string &outputfile)
  : SubsysReco("UEConeTree")
  , m_outputfile(outputfile)
{
}

UEConeTree::~UEConeTree()
{
  delete m_rng;
}

int UEConeTree::Init(PHCompositeNode * /*topNode*/)
{
  m_rng = new TRandom3(0);
  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_tree = new TTree("T", "per-ring tower sums and random cones");
  const std::string LE = "[" + std::to_string(kNLayer * kNEta) + "]";
  const std::string R = "[" + std::to_string(kNR) + "]";
  const std::string RLE = "[" + std::to_string(kNR * kNLayer * kNEta) + "]";
  m_tree->Branch("segment", &m_segment, "segment/I");
  m_tree->Branch("evt", &m_evt, "evt/I");
  m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
  m_tree->Branch("ring_sumE", m_ring_sumE, ("ring_sumE" + LE + "/F").c_str());
  m_tree->Branch("ring_ngood", m_ring_ngood, ("ring_ngood" + LE + "/I").c_str());
  m_tree->Branch("rc_R", m_rc_R, ("rc_R" + R + "/F").c_str());
  m_tree->Branch("rc_eta", m_rc_eta, ("rc_eta" + R + "/F").c_str());
  m_tree->Branch("rc_phi", m_rc_phi, ("rc_phi" + R + "/F").c_str());
  m_tree->Branch("rc_ntry", m_rc_ntry, ("rc_ntry" + R + "/I").c_str());
  m_tree->Branch("rc_sumET", m_rc_sumET, ("rc_sumET" + RLE + "/F").c_str());
  m_tree->Branch("rc_invcosh", m_rc_invcosh, ("rc_invcosh" + RLE + "/F").c_str());
  m_tree->Branch("rc_ngood", m_rc_ngood, ("rc_ngood" + RLE + "/I").c_str());
  std::cout << Name() << ": writing " << m_outputfile << ", cones R = 0.2-0.6"
            << (m_truth_jet_node.empty() ? "" : ", excluded within " + std::to_string(m_dr_excl) + " of the two leading " + m_truth_jet_node + " jets")
            << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int UEConeTree::cache_geometry(PHCompositeNode *topNode)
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
  for (int l = 0; l < kNLayer; ++l)
  {
    auto &L = m_layers[l];
    L.node = nodes[l];
    L.towers = findNode::getClass<TowerInfoContainer>(topNode, L.node);
    if (!L.towers)
    {
      std::cout << PHWHERE << Name() << ": " << L.node << " missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    auto *tg0 = radius_src[l].first->get_tower_geometry(RawTowerDefs::encode_towerid(radius_src[l].second, 0, 0));
    L.radius = tg0 ? static_cast<float>(tg0->get_center_radius()) : 0;
    const unsigned int nch = L.towers->size();
    L.eta.assign(nch, NAN);
    L.phi.assign(nch, NAN);
    L.ieta.assign(nch, -1);
    for (unsigned int ch = 0; ch < nch; ++ch)
    {
      const unsigned int key = L.towers->encode_key(ch);
      const int ieta = L.towers->getTowerEtaBin(key);
      const int iphi = L.towers->getTowerPhiBin(key);
      auto *tg = grid[l]->get_tower_geometry(RawTowerDefs::encode_towerid(gridid[l], ieta, iphi));
      if (!tg || ieta < 0 || ieta >= kNEta)
      {
        continue;
      }
      L.eta[ch] = static_cast<float>(tg->get_eta());
      L.phi[ch] = static_cast<float>(tg->get_phi());
      L.ieta[ch] = ieta;
    }
  }
  m_geom_cached = true;
  return Fun4AllReturnCodes::EVENT_OK;
}

int UEConeTree::process_event(PHCompositeNode *topNode)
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

  // ---- ring sums and per-tower (eta_corr, ET) of the good towers
  std::fill(std::begin(m_ring_sumE), std::end(m_ring_sumE), 0.F);
  std::fill(std::begin(m_ring_ngood), std::end(m_ring_ngood), 0);
  struct Tw
  {
    int layer, ieta;
    float eta, phi, et, invcosh;
  };
  std::vector<Tw> good;
  good.reserve(4608);
  for (int l = 0; l < kNLayer; ++l)
  {
    const auto &L = m_layers[l];
    for (unsigned int ch = 0; ch < L.towers->size(); ++ch)
    {
      auto *ti = L.towers->get_tower_at_channel(ch);
      if (!ti || !ti->get_isGood() || L.ieta[ch] < 0 || !std::isfinite(ti->get_energy()))
      {
        continue;
      }
      const float e = ti->get_energy();
      m_ring_sumE[(l * kNEta) + L.ieta[ch]] += e;
      m_ring_ngood[(l * kNEta) + L.ieta[ch]] += 1;
      const float etac = static_cast<float>(std::asinh(((std::sinh(L.eta[ch]) * L.radius) - m_zvtx) / L.radius));
      const float ic = 1.F / std::cosh(etac);
      good.push_back({l, L.ieta[ch], etac, L.phi[ch], e * ic, ic});
    }
  }

  // ---- exclusion axes: leading and subleading truth jets
  std::vector<std::pair<float, float>> excl;
  if (!m_truth_jet_node.empty())
  {
    if (auto *jets = findNode::getClass<JetContainer>(topNode, m_truth_jet_node))
    {
      std::vector<Jet *> js;
      for (auto *j : *jets)
      {
        if (j)
        {
          js.push_back(j);
        }
      }
      std::sort(js.begin(), js.end(), [](Jet *a, Jet *b) { return a->get_pt() > b->get_pt(); });
      for (size_t i = 0; i < js.size() && i < 2; ++i)
      {
        excl.emplace_back(js[i]->get_eta(), js[i]->get_phi());
      }
    }
  }

  // ---- random cones, one per radius, reproducible per event
  m_rng->SetSeed(static_cast<UInt_t>((1000003U * static_cast<unsigned>(m_segment + 1)) + static_cast<unsigned>(m_evt + 1)));
  std::fill(std::begin(m_rc_sumET), std::end(m_rc_sumET), 0.F);
  std::fill(std::begin(m_rc_invcosh), std::end(m_rc_invcosh), 0.F);
  std::fill(std::begin(m_rc_ngood), std::end(m_rc_ngood), 0);
  for (int ir = 0; ir < kNR; ++ir)
  {
    const float R = m_rc_R[ir];
    const float etamax = m_eta_max - R;
    float ceta = NAN;
    float cphi = NAN;
    int ntry = 0;
    for (; ntry < 1000; ++ntry)
    {
      const float e = static_cast<float>(m_rng->Uniform(-etamax, etamax));
      const float p = static_cast<float>(m_rng->Uniform(-M_PI, M_PI));
      bool ok = true;
      for (const auto &[je, jp] : excl)
      {
        const float de = e - je;
        const float dp = dphi_wrap(p, jp);
        if ((de * de) + (dp * dp) < m_dr_excl * m_dr_excl)
        {
          ok = false;
          break;
        }
      }
      if (ok)
      {
        ceta = e;
        cphi = p;
        break;
      }
    }
    m_rc_eta[ir] = ceta;
    m_rc_phi[ir] = cphi;
    m_rc_ntry[ir] = ntry + 1;
    if (!std::isfinite(ceta))
    {
      continue;
    }
    for (const auto &t : good)
    {
      const float de = t.eta - ceta;
      const float dp = dphi_wrap(t.phi, cphi);
      if ((de * de) + (dp * dp) >= R * R)
      {
        continue;
      }
      const int idx = (ir * kNLayer * kNEta) + (t.layer * kNEta) + t.ieta;
      m_rc_sumET[idx] += t.et;
      m_rc_invcosh[idx] += t.invcosh;
      m_rc_ngood[idx] += 1;
    }
  }
  m_tree->Fill();
  return Fun4AllReturnCodes::EVENT_OK;
}

int UEConeTree::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  m_tree->Write();
  PHTFileServer::get().close();
  return Fun4AllReturnCodes::EVENT_OK;
}
