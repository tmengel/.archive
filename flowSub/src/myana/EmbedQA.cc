#include "EmbedQA.h"

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <calotrigger/MinimumBiasInfo.h>
#include <centrality/CentralityInfo.h>
#include <eventplaneinfo/Eventplaneinfo.h>
#include <eventplaneinfo/EventplaneinfoMap.h>

#include <ffaobjects/EventHeader.h>

#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TH1D.h>
#include <TH2D.h>
#include <TProfile.h>
#include <TProfile2D.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <iostream>
#include <vector>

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
  const char *kDets[3] = {"CEMC", "HCALIN", "HCALOUT"};
  const char *kGeo[3] = {"TOWERGEOM_CEMC", "TOWERGEOM_HCALIN", "TOWERGEOM_HCALOUT"};
  const RawTowerDefs::CalorimeterId kIds[3] = {RawTowerDefs::CalorimeterId::CEMC, RawTowerDefs::CalorimeterId::HCALIN, RawTowerDefs::CalorimeterId::HCALOUT};
  const int kNEta[3] = {96, 24, 24}, kNPhi[3] = {256, 64, 64};
}  // namespace

EmbedQA::EmbedQA(const std::string &outputfile)
  : SubsysReco("EmbedQA")
  , m_outputfile(outputfile)
{
}

int EmbedQA::Init(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_h_nevt = new TH1D("h_nevt", ";;events", 6, 0.5, 6.5);
  const char *lab[6] = {"all", "towers ok", "min. bias", "|z| < 60", "MB & |z| < 60", "truth jet > 10"};
  for (int i = 0; i < 6; ++i)
  {
    m_h_nevt->GetXaxis()->SetBinLabel(i + 1, lab[i]);
  }
  m_h_evt = new TH1D("h_evt", ";event sequence;events", 200, 0.5, 200.5);
  m_h_zvtx = new TH1D("h_zvtx", ";z_{vtx} (cm);events", 100, -100, 100);
  m_h_centile = new TH1D("h_centile", ";centrality (%);events", 100, 0, 100);
  m_h2_cent_zvtx = new TH2D("h2_cent_zvtx", ";centrality (%);z_{vtx} (cm)", 20, 0, 100, 40, -100, 100);
  const char *side[3] = {"S", "N", "NS"};
  for (int i = 0; i < 3; ++i)
  {
    m_h_sepd_psi2[i] = new TH1D(Form("h_sepd_psi2_%s", side[i]), ";#Psi_{2} (sEPD);events", 64, -M_PI / 2, M_PI / 2);
  }
  m_p_cos_sepd_rp = new TProfile("p_cos_sepd_rp", ";centrality (%);<cos 2(#Psi_{2}^{sEPD} - #Psi_{RP})>", 20, 0, 100);
  for (int l = 0; l < 3; ++l)
  {
    m_p2_dE_map[l] = new TProfile2D(Form("p2_dE_map_%s", kDets[l]), ";i#eta;i#phi", kNEta[l], -0.5, kNEta[l] - 0.5, kNPhi[l], -0.5, kNPhi[l] - 0.5);
    m_p2_hij_map[l] = new TProfile2D(Form("p2_hij_map_%s", kDets[l]), ";i#eta;i#phi", kNEta[l], -0.5, kNEta[l] - 0.5, kNPhi[l], -0.5, kNPhi[l] - 0.5);
    m_h2_bad_map[l] = new TH2D(Form("h2_bad_map_%s", kDets[l]), ";i#eta;i#phi", kNEta[l], -0.5, kNEta[l] - 0.5, kNPhi[l], -0.5, kNPhi[l] - 0.5);
    m_h_dE_tower[l] = new TH1D(Form("h_dE_tower_%s", kDets[l]), ";E_{emb} - E_{HIJ} (GeV);towers", 400, -5, 35);
    m_h_ndiff[l] = new TH1D(Form("h_ndiff_%s", kDets[l]), ";towers with |#DeltaE| > 0.5 GeV;events", 200, -0.5, 199.5);
    m_h2_sumdE_lead[l] = new TH2D(Form("h2_sumdE_lead_%s", kDets[l]), ";leading truth p_{T} (GeV);#Sigma (E_{emb} - E_{HIJ}) (GeV)", 60, 0, 60, 120, -40, 200);
    m_h2_sumE_hij_cent[l] = new TH2D(Form("h2_sumE_hij_cent_%s", kDets[l]), ";centrality (%);#Sigma E_{HIJ} (GeV)", 20, 0, 100, 200, 0, 2000);
    m_h2_sumE_emb_cent[l] = new TH2D(Form("h2_sumE_emb_cent_%s", kDets[l]), ";centrality (%);#Sigma E_{emb} (GeV)", 20, 0, 100, 200, 0, 2000);
  }
  m_h2_resp_all = new TH2D("h2_resp_all", ";truth p_{T} (GeV);#Sigma_{R<0.4} #DeltaE_{T} / p_{T}", 60, 0, 60, 100, -0.5, 2.5);
  m_h2_resp_emc = new TH2D("h2_resp_emc", ";truth p_{T} (GeV);#Sigma_{R<0.4} #DeltaE_{T} / p_{T} (EMCal)", 60, 0, 60, 100, -0.5, 2.5);
  m_h2_deta = new TH2D("h2_deta", ";truth p_{T} (GeV);#eta_{#DeltaE} - #eta_{jet}", 60, 0, 60, 80, -0.4, 0.4);
  m_h2_dphi = new TH2D("h2_dphi", ";truth p_{T} (GeV);#phi_{#DeltaE} - #phi_{jet}", 60, 0, 60, 80, -0.4, 0.4);
  m_h2_dE_eta_phi = new TH2D("h2_dE_eta_phi", ";#eta - #eta_{jet};#phi - #phi_{jet}", 60, -1.5, 1.5, 64, -M_PI, M_PI);
  m_h_jetpt = new TH1D("h_jetpt", ";truth jet p_{T} (GeV);jets", 100, 0, 100);
  m_h_leadpt = new TH1D("h_leadpt", ";leading truth jet p_{T} (GeV);events", 100, 0, 100);
  m_h2_jet_eta_phi = new TH2D("h2_jet_eta_phi", ";#eta;#phi", 30, -1.5, 1.5, 32, -M_PI, M_PI);
  m_h_njet = new TH1D("h_njet", ";truth jets > 10 GeV, |#eta| < 1.1;events", 10, -0.5, 9.5);
  return Fun4AllReturnCodes::EVENT_OK;
}

int EmbedQA::process_event(PHCompositeNode *topNode)
{
  m_h_nevt->Fill(1);
  float psi_rp = NAN;
  if (auto *hdr = findNode::getClass<EventHeader>(topNode, "EventHeader"))
  {
    m_h_evt->Fill(hdr->get_EvtSequence());
    psi_rp = hdr->get_FlowPsiN(2);
  }
  float zvtx = NAN;
  if (auto *vmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap"))
  {
    auto v = vmap->get_gvtxs_with_type({m_vertex_type});
    if (!v.empty() && v.front())
    {
      zvtx = v.front()->get_z();
    }
  }
  float c = NAN;
  if (auto *cent = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo"))
  {
    c = 100 * cent->get_centile(CentralityInfo::PROP::mbd_NS);
  }
  bool mb = false;
  if (auto *mbi = findNode::getClass<MinimumBiasInfo>(topNode, "MinimumBiasInfo"))
  {
    mb = mbi->isAuAuMinimumBias();
  }
  const bool zok = std::isfinite(zvtx) && std::abs(zvtx) < 60;
  if (mb)
  {
    m_h_nevt->Fill(3);
  }
  if (zok)
  {
    m_h_nevt->Fill(4);
  }
  if (mb && zok)
  {
    m_h_nevt->Fill(5);
  }
  if (std::isfinite(zvtx))
  {
    m_h_zvtx->Fill(zvtx);
  }
  if (std::isfinite(c))
  {
    m_h_centile->Fill(c);
    if (std::isfinite(zvtx))
    {
      m_h2_cent_zvtx->Fill(c, zvtx);
    }
  }
  if (auto *epmap = findNode::getClass<EventplaneinfoMap>(topNode, "EventplaneinfoMap"))
  {
    const unsigned int keys[3] = {EventplaneinfoMap::sEPDS, EventplaneinfoMap::sEPDN, EventplaneinfoMap::sEPDNS};
    for (int i = 0; i < 3; ++i)
    {
      auto *ep = epmap->get(keys[i]);
      if (!ep)
      {
        continue;
      }
      const double psi = ep->get_shifted_psi(2);
      if (!std::isfinite(psi))
      {
        continue;
      }
      m_h_sepd_psi2[i]->Fill(psi);
      if (i == 2 && std::isfinite(psi_rp) && std::isfinite(c))
      {
        m_p_cos_sepd_rp->Fill(c, std::cos(2 * (psi - psi_rp)));
      }
    }
  }

  // ---- truth jets
  std::vector<std::array<float, 3>> jets;
  if (auto *jc = findNode::getClass<JetContainer>(topNode, m_truth_jet_node))
  {
    for (auto *j : *jc)
    {
      if (!j || !(std::abs(j->get_eta()) < 1.1) || !(j->get_pt() > 10))
      {
        continue;
      }
      jets.push_back({j->get_pt(), j->get_eta(), j->get_phi()});
      m_h_jetpt->Fill(j->get_pt());
      m_h2_jet_eta_phi->Fill(j->get_eta(), j->get_phi());
    }
  }
  std::sort(jets.begin(), jets.end(), [](const auto &a, const auto &b) { return a[0] > b[0]; });
  m_h_njet->Fill(jets.size());
  float lead_pt = 0, lead_eta = 0, lead_phi = 0;
  if (!jets.empty())
  {
    m_h_nevt->Fill(6);
    lead_pt = jets[0][0];
    lead_eta = jets[0][1];
    lead_phi = jets[0][2];
    m_h_leadpt->Fill(lead_pt);
  }
  const bool lead_mid = lead_pt > 0 && std::abs(lead_eta) < 0.7;

  // ---- towers
  double cone_all = 0, cone_emc = 0, cone_eta = 0, cone_phi = 0, cone_w = 0;
  bool towers_ok = true;
  for (int l = 0; l < 3; ++l)
  {
    auto *geom = findNode::getClass<RawTowerGeomContainer>(topNode, kGeo[l]);
    auto *te = findNode::getClass<TowerInfoContainer>(topNode, std::string("TOWERINFO_CALIB_") + kDets[l]);
    auto *th = findNode::getClass<TowerInfoContainer>(topNode, std::string("TOWERINFO_CALIB_HIJ_") + kDets[l]);
    if (!geom || !te || !th || te->size() != th->size())
    {
      if (Verbosity() > 0)
      {
        std::cout << PHWHERE << Name() << ": nodes of " << kDets[l] << " missing or sized differently" << std::endl;
      }
      towers_ok = false;
      continue;
    }
    double sum_e = 0, sum_h = 0;
    int ndiff = 0;
    for (unsigned int ch = 0; ch < te->size(); ++ch)
    {
      const unsigned int key = te->encode_key(ch);
      const int ie = te->getTowerEtaBin(key), ip = te->getTowerPhiBin(key);
      auto *a = te->get_tower_at_channel(ch);
      auto *b = th->get_tower_at_channel(ch);
      if (!a || !b)
      {
        continue;
      }
      if (!a->get_isGood() || !b->get_isGood())
      {
        m_h2_bad_map[l]->Fill(ie, ip);
        continue;
      }
      const float ee = a->get_energy(), eh = b->get_energy();
      if (!std::isfinite(ee) || !std::isfinite(eh))
      {
        continue;
      }
      const float dE = ee - eh;
      sum_e += ee;
      sum_h += eh;
      m_p2_dE_map[l]->Fill(ie, ip, dE);
      m_p2_hij_map[l]->Fill(ie, ip, eh);
      m_h_dE_tower[l]->Fill(dE);
      if (std::abs(dE) > 0.5)
      {
        ++ndiff;
      }
      if (!lead_mid)
      {
        continue;
      }
      auto *tg = geom->get_tower_geometry(RawTowerDefs::encode_towerid(kIds[l], ie, ip));
      if (!tg)
      {
        continue;
      }
      // tower eta at this layer for the event vertex
      float eta = static_cast<float>(tg->get_eta());
      if (std::isfinite(zvtx))
      {
        const double r = tg->get_center_radius(), z = tg->get_center_z() - zvtx;
        eta = static_cast<float>(std::asinh(z / r));
      }
      const float deta = eta - lead_eta, dphi = dphi_wrap(static_cast<float>(tg->get_phi()), lead_phi);
      if (lead_pt > 20)
      {
        m_h2_dE_eta_phi->Fill(deta, dphi, dE);
      }
      if ((deta * deta) + (dphi * dphi) < 0.16)
      {
        const double det = dE / std::cosh(eta);
        cone_all += det;
        if (l == 0)
        {
          cone_emc += det;
        }
        if (dE > 0)
        {
          cone_eta += dE * deta;
          cone_phi += dE * dphi;
          cone_w += dE;
        }
      }
    }
    m_h_ndiff[l]->Fill(ndiff);
    m_h2_sumdE_lead[l]->Fill(lead_pt, sum_e - sum_h);
    if (std::isfinite(c))
    {
      m_h2_sumE_hij_cent[l]->Fill(c, sum_h);
      m_h2_sumE_emb_cent[l]->Fill(c, sum_e);
    }
  }
  if (towers_ok)
  {
    m_h_nevt->Fill(2);
  }
  if (lead_mid && towers_ok)
  {
    m_h2_resp_all->Fill(lead_pt, cone_all / lead_pt);
    m_h2_resp_emc->Fill(lead_pt, cone_emc / lead_pt);
    if (cone_w > 0)
    {
      m_h2_deta->Fill(lead_pt, cone_eta / cone_w);
      m_h2_dphi->Fill(lead_pt, cone_phi / cone_w);
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int EmbedQA::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  PHTFileServer::get().write(m_outputfile);
  return Fun4AllReturnCodes::EVENT_OK;
}
