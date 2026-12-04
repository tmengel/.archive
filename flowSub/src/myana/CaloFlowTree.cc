#include "CaloFlowTree.h"

#include <jetbackground/CaloFlow.h>

#include <fun4all/Fun4AllReturnCodes.h>
#include <fun4all/PHTFileServer.h>

#include <ffaobjects/EventHeader.h>

#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wdeprecated-declarations"

#include <HepMC/GenEvent.h>
#include <HepMC/GenParticle.h>
#include <HepMC/GenVertex.h>

#pragma GCC diagnostic pop

#include <phhepmc/PHHepMCGenEvent.h>
#include <phhepmc/PHHepMCGenEventMap.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <centrality/CentralityInfo.h>

#include <calotrigger/MinimumBiasInfo.h>

#include <mbd/MbdOut.h>

#include <eventplaneinfo/Eventplaneinfo.h>
#include <eventplaneinfo/EventplaneinfoMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <cstdlib>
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

  float ratio(double num, double den)
  {
    return den != 0 ? static_cast<float>(num / den) : NAN;
  }
}  // namespace

void CaloFlowTree::TruthSums::reset(size_t nbins)
{
  n = 0;
  e = 0;
  et = 0;
  ecos = 0;
  esin = 0;
  etcos = 0;
  etsin = 0;
  et_v2model = 0;
  et_ch = 0;
  etcos_ch = 0;
  etsin_ch = 0;
  et_calo = 0;
  etcos_calo = 0;
  etsin_calo = 0;
  pt_n.assign(nbins, 0);
  pt_cos.assign(nbins, 0);
  pt_sin.assign(nbins, 0);
}

CaloFlowTree::CaloFlowTree(const std::string &outputfile)
  : SubsysReco("CaloFlowTree")
  , m_outputfile(outputfile)
{
}

void CaloFlowTree::add_caloflow_node(const std::string &node, const std::string &prefix)
{
  FlowBranches fb;
  fb.node = node;
  fb.prefix = prefix.empty() ? node : prefix;
  m_flows.push_back(fb);
}

void CaloFlowTree::warn_once(const std::string &what)
{
  if (std::find(m_warned.begin(), m_warned.end(), what) == m_warned.end())
  {
    m_warned.push_back(what);
    std::cout << Name() << ": " << what << " -- its branches stay at their defaults (printed once)" << std::endl;
  }
}

int CaloFlowTree::Init(PHCompositeNode * /*topNode*/)
{
  m_npt = std::clamp(static_cast<int>(m_pt_edges.size()) - 1, 0, static_cast<int>(kMaxPtBins));
  if (static_cast<int>(m_pt_edges.size()) - 1 > kMaxPtBins)
  {
    std::cout << PHWHERE << Name() << ": only the first " << kMaxPtBins << " pT bins are stored" << std::endl;
  }

  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_tree = new TTree("T", "calorimeter v2 and truth flow");

  m_tree->Branch("segment", &m_segment, "segment/I");
  m_tree->Branch("run", &m_run, "run/I");
  m_tree->Branch("evt", &m_evt, "evt/I");
  m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
  m_tree->Branch("cent", &m_cent, "cent/I");
  m_tree->Branch("centile", &m_centile, "centile/F");
  m_tree->Branch("is_minbias", &m_is_minbias, "is_minbias/I");
  m_tree->Branch("mbd_q_N", &m_mbd_q_N, "mbd_q_N/F");
  m_tree->Branch("mbd_q_S", &m_mbd_q_S, "mbd_q_S/F");

  m_tree->Branch("b", &m_b, "b/F");
  m_tree->Branch("npart", &m_npart, "npart/I");
  m_tree->Branch("ncoll", &m_ncoll, "ncoll/I");
  m_tree->Branch("ecc", &m_ecc, "ecc/F");
  m_tree->Branch("rplane", &m_rplane, "rplane/F");
  m_tree->Branch("psi_rp", m_psi_rp, "psi_rp[6]/F");

  m_tree->Branch("sepd_psi2_S", &m_sepd_psi2_S, "sepd_psi2_S/F");
  m_tree->Branch("sepd_psi2_N", &m_sepd_psi2_N, "sepd_psi2_N/F");
  m_tree->Branch("sepd_psi2_NS", &m_sepd_psi2_NS, "sepd_psi2_NS/F");

  m_tree->Branch("has_truth", &m_has_truth, "has_truth/I");
  m_tree->Branch("hij_n", &m_hij_n, "hij_n/I");
  m_tree->Branch("hij_sumE", &m_hij_sumE, "hij_sumE/F");
  m_tree->Branch("hij_sumET", &m_hij_sumET, "hij_sumET/F");
  m_tree->Branch("hij_q2x_E", &m_hij_q2x_E, "hij_q2x_E/F");
  m_tree->Branch("hij_q2y_E", &m_hij_q2y_E, "hij_q2y_E/F");
  m_tree->Branch("hij_q2x_ET", &m_hij_q2x_ET, "hij_q2x_ET/F");
  m_tree->Branch("hij_q2y_ET", &m_hij_q2y_ET, "hij_q2y_ET/F");
  m_tree->Branch("hij_v2_E", &m_hij_v2_E, "hij_v2_E/F");
  m_tree->Branch("hij_v2_ET", &m_hij_v2_ET, "hij_v2_ET/F");
  m_tree->Branch("hij_v2_model_ET", &m_hij_v2_model_ET, "hij_v2_model_ET/F");
  m_tree->Branch("hij_sumET_ch", &m_hij_sumET_ch, "hij_sumET_ch/F");
  m_tree->Branch("hij_q2x_ET_ch", &m_hij_q2x_ET_ch, "hij_q2x_ET_ch/F");
  m_tree->Branch("hij_q2y_ET_ch", &m_hij_q2y_ET_ch, "hij_q2y_ET_ch/F");
  m_tree->Branch("hij_v2_ET_ch", &m_hij_v2_ET_ch, "hij_v2_ET_ch/F");
  m_tree->Branch("hij_sumET_neu", &m_hij_sumET_neu, "hij_sumET_neu/F");
  m_tree->Branch("hij_q2x_ET_neu", &m_hij_q2x_ET_neu, "hij_q2x_ET_neu/F");
  m_tree->Branch("hij_q2y_ET_neu", &m_hij_q2y_ET_neu, "hij_q2y_ET_neu/F");
  m_tree->Branch("hij_v2_ET_neu", &m_hij_v2_ET_neu, "hij_v2_ET_neu/F");
  m_tree->Branch("hij_sumET_emcal", &m_hij_sumET_emcal, "hij_sumET_emcal/F");
  m_tree->Branch("hij_q2x_ET_emcal", &m_hij_q2x_ET_emcal, "hij_q2x_ET_emcal/F");
  m_tree->Branch("hij_q2y_ET_emcal", &m_hij_q2y_ET_emcal, "hij_q2y_ET_emcal/F");
  m_tree->Branch("hij_v2_ET_emcal", &m_hij_v2_ET_emcal, "hij_v2_ET_emcal/F");
  m_tree->Branch("npt", &m_npt, "npt/I");
  m_tree->Branch("hij_pt_n", m_hij_pt_n, "hij_pt_n[npt]/I");
  m_tree->Branch("hij_pt_q2x", m_hij_pt_q2x, "hij_pt_q2x[npt]/F");
  m_tree->Branch("hij_pt_q2y", m_hij_pt_q2y, "hij_pt_q2y[npt]/F");
  m_tree->Branch("hij_pt_v2", m_hij_pt_v2, "hij_pt_v2[npt]/F");
  m_tree->Branch("emb_n", &m_emb_n, "emb_n/I");
  m_tree->Branch("emb_sumE", &m_emb_sumE, "emb_sumE/F");
  m_tree->Branch("emb_sumET", &m_emb_sumET, "emb_sumET/F");
  m_tree->Branch("emb_q2x_E", &m_emb_q2x_E, "emb_q2x_E/F");
  m_tree->Branch("emb_q2y_E", &m_emb_q2y_E, "emb_q2y_E/F");
  m_tree->Branch("emb_q2x_ET", &m_emb_q2x_ET, "emb_q2x_ET/F");
  m_tree->Branch("emb_q2y_ET", &m_emb_q2y_ET, "emb_q2y_ET/F");

  m_tree->Branch("tjet_pt", &m_tjet_pt);
  m_tree->Branch("tjet_eta", &m_tjet_eta);
  m_tree->Branch("tjet_phi", &m_tjet_phi);
  m_tree->Branch("tjet_e", &m_tjet_e);

  for (auto &fb : m_flows)
  {
    const std::string &p = fb.prefix;
    const std::string arr = "[" + std::to_string(kNLayer) + "]";
    m_tree->Branch((p + "_psi2").c_str(), &fb.psi2, (p + "_psi2/F").c_str());
    m_tree->Branch((p + "_psi2_src").c_str(), &fb.psi2_src, (p + "_psi2_src/I").c_str());
    m_tree->Branch((p + "_failure").c_str(), &fb.failure, (p + "_failure/I").c_str());
    m_tree->Branch((p + "_niter").c_str(), &fb.niter, (p + "_niter/I").c_str());
    m_tree->Branch((p + "_converged").c_str(), &fb.converged, (p + "_converged/I").c_str());
    m_tree->Branch((p + "_mask_shape").c_str(), &fb.mask_shape, (p + "_mask_shape/I").c_str());
    m_tree->Branch((p + "_mask_R").c_str(), &fb.mask_radius, (p + "_mask_R/F").c_str());
    m_tree->Branch((p + "_v2").c_str(), fb.v2, (p + "_v2" + arr + "/F").c_str());
    m_tree->Branch((p + "_q2x").c_str(), fb.q2x, (p + "_q2x" + arr + "/F").c_str());
    m_tree->Branch((p + "_q2y").c_str(), fb.q2y, (p + "_q2y" + arr + "/F").c_str());
    m_tree->Branch((p + "_q2x_S").c_str(), fb.q2x_S, (p + "_q2x_S" + arr + "/F").c_str());
    m_tree->Branch((p + "_q2y_S").c_str(), fb.q2y_S, (p + "_q2y_S" + arr + "/F").c_str());
    m_tree->Branch((p + "_q2x_N").c_str(), fb.q2x_N, (p + "_q2x_N" + arr + "/F").c_str());
    m_tree->Branch((p + "_q2y_N").c_str(), fb.q2y_N, (p + "_q2y_N" + arr + "/F").c_str());
    m_tree->Branch((p + "_q2err").c_str(), fb.q2err, (p + "_q2err" + arr + "/F").c_str());
    m_tree->Branch((p + "_sumE").c_str(), fb.sumE, (p + "_sumE" + arr + "/F").c_str());
    m_tree->Branch((p + "_ntow").c_str(), fb.ntow, (p + "_ntow" + arr + "/I").c_str());
    m_tree->Branch((p + "_nmask").c_str(), fb.nmask, (p + "_nmask" + arr + "/I").c_str());
    m_tree->Branch((p + "_nring").c_str(), fb.nring, (p + "_nring" + arr + "/I").c_str());
    m_tree->Branch((p + "_nexcl").c_str(), &fb.nexcl, (p + "_nexcl/I").c_str());
    m_tree->Branch((p + "_excl_eta").c_str(), &fb.excl_eta);
    m_tree->Branch((p + "_excl_phi").c_str(), &fb.excl_phi);
    m_tree->Branch((p + "_excl_et").c_str(), &fb.excl_et);
    m_tree->Branch((p + "_excl_sig").c_str(), &fb.excl_sig);
    m_tree->Branch((p + "_excl_src").c_str(), &fb.excl_src);
    m_tree->Branch((p + "_hij_et_masked").c_str(), &fb.hij_et_masked, (p + "_hij_et_masked/F").c_str());
    m_tree->Branch((p + "_emb_et_masked").c_str(), &fb.emb_et_masked, (p + "_emb_et_masked/F").c_str());
    m_tree->Branch((p + "_tjet_dr").c_str(), &fb.tjet_dr);
  }

  std::cout << Name() << ": writing " << m_outputfile << " with " << m_flows.size() << " CaloFlow node(s)";
  for (const auto &fb : m_flows)
  {
    std::cout << " " << fb.node << " (" << fb.prefix << "_*)";
  }
  std::cout << ", truth particles from " << (m_hepmc_node.empty() ? "(disabled)" : m_hepmc_node)
            << " (HIJING embedding id " << m_hijing_id << ", |eta| < " << m_truth_eta_max << ")"
            << ", truth jets " << (m_truth_jet_node.empty() ? "(disabled)" : m_truth_jet_node) << std::endl;

  return Fun4AllReturnCodes::EVENT_OK;
}

void CaloFlowTree::reset_event()
{
  m_run = -999;
  m_evt = -999;
  m_zvtx = NAN;
  m_cent = -999;
  m_centile = NAN;
  m_is_minbias = -1;
  m_mbd_q_N = NAN;
  m_mbd_q_S = NAN;

  m_b = NAN;
  m_npart = -999;
  m_ncoll = -999;
  m_ecc = NAN;
  m_rplane = NAN;
  std::fill(std::begin(m_psi_rp), std::end(m_psi_rp), NAN);

  m_sepd_psi2_S = NAN;
  m_sepd_psi2_N = NAN;
  m_sepd_psi2_NS = NAN;

  m_has_truth = 0;
  m_hij_n = 0;
  m_hij_sumE = NAN;
  m_hij_sumET = NAN;
  m_hij_q2x_E = NAN;
  m_hij_q2y_E = NAN;
  m_hij_q2x_ET = NAN;
  m_hij_q2y_ET = NAN;
  m_hij_v2_E = NAN;
  m_hij_v2_ET = NAN;
  m_hij_v2_model_ET = NAN;
  m_hij_sumET_ch = NAN;
  m_hij_q2x_ET_ch = NAN;
  m_hij_q2y_ET_ch = NAN;
  m_hij_v2_ET_ch = NAN;
  m_hij_sumET_neu = NAN;
  m_hij_q2x_ET_neu = NAN;
  m_hij_q2y_ET_neu = NAN;
  m_hij_v2_ET_neu = NAN;
  m_hij_sumET_emcal = NAN;
  m_hij_q2x_ET_emcal = NAN;
  m_hij_q2y_ET_emcal = NAN;
  m_hij_v2_ET_emcal = NAN;
  for (int i = 0; i < kMaxPtBins; ++i)
  {
    m_hij_pt_n[i] = 0;
    m_hij_pt_q2x[i] = NAN;
    m_hij_pt_q2y[i] = NAN;
    m_hij_pt_v2[i] = NAN;
  }
  m_emb_n = 0;
  m_emb_sumE = NAN;
  m_emb_sumET = NAN;
  m_emb_q2x_E = NAN;
  m_emb_q2y_E = NAN;
  m_emb_q2x_ET = NAN;
  m_emb_q2y_ET = NAN;

  m_tjet_pt.clear();
  m_tjet_eta.clear();
  m_tjet_phi.clear();
  m_tjet_e.clear();

  for (auto &fb : m_flows)
  {
    fb.psi2 = NAN;
    fb.psi2_src = -1;
    fb.failure = 1;
    fb.niter = 0;
    fb.converged = 0;
    fb.mask_shape = 0;
    fb.mask_radius = 0;
    for (int l = 0; l < kNLayer; ++l)
    {
      fb.v2[l] = NAN;
      fb.q2x[l] = NAN;
      fb.q2y[l] = NAN;
      fb.q2x_S[l] = NAN;
      fb.q2y_S[l] = NAN;
      fb.q2x_N[l] = NAN;
      fb.q2y_N[l] = NAN;
      fb.q2err[l] = NAN;
      fb.sumE[l] = NAN;
      fb.ntow[l] = 0;
      fb.nmask[l] = 0;
      fb.nring[l] = 0;
    }
    fb.nexcl = 0;
    fb.excl_eta.clear();
    fb.excl_phi.clear();
    fb.excl_et.clear();
    fb.excl_sig.clear();
    fb.excl_src.clear();
    fb.hij_et_masked = NAN;
    fb.emb_et_masked = NAN;
    fb.tjet_dr.clear();
    fb.hij_et_in = 0;
    fb.emb_et_in = 0;
  }
}

void CaloFlowTree::fill_event_info(PHCompositeNode *topNode)
{
  auto *header = findNode::getClass<EventHeader>(topNode, m_eventheader_node);
  if (header)
  {
    m_run = header->get_RunNumber();
    m_evt = header->get_EvtSequence();
    m_b = header->get_ImpactParameter();
    m_npart = header->get_npart();
    m_ncoll = header->get_ncoll();
    m_ecc = header->get_eccentricity();
    m_rplane = header->get_EventPlaneAngle();
    for (unsigned int n = 1; n <= 6; ++n)
    {
      m_psi_rp[n - 1] = header->get_FlowPsiN(n);
    }
  }
  else
  {
    warn_once(m_eventheader_node + " missing");
  }

  auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (vertexmap && !vertexmap->empty())
  {
    auto vertices = vertexmap->get_gvtxs_with_type({m_vertex_type});
    if (!vertices.empty() && vertices.front())
    {
      m_zvtx = vertices.front()->get_z();
    }
  }

  auto *cent = findNode::getClass<CentralityInfo>(topNode, m_cent_node);
  if (cent)
  {
    m_cent = cent->get_centrality_bin(CentralityInfo::PROP::mbd_NS);
    m_centile = cent->get_centile(CentralityInfo::PROP::mbd_NS);
  }
  else if (!m_cent_node.empty())
  {
    warn_once(m_cent_node + " missing");
  }

  auto *minbias = findNode::getClass<MinimumBiasInfo>(topNode, m_minbias_node);
  if (minbias)
  {
    m_is_minbias = minbias->isAuAuMinimumBias() ? 1 : 0;
  }
  else if (!m_minbias_node.empty())
  {
    warn_once(m_minbias_node + " missing");
  }

  auto *mbd = findNode::getClass<MbdOut>(topNode, m_mbd_node);
  if (mbd)
  {
    m_mbd_q_N = mbd->get_q(1);
    m_mbd_q_S = mbd->get_q(0);
  }
  else if (!m_mbd_node.empty())
  {
    warn_once(m_mbd_node + " missing");
  }

  auto *epmap = findNode::getClass<EventplaneinfoMap>(topNode, m_eventplane_node);
  if (epmap)
  {
    if (!epmap->empty())
    {
      auto get = [epmap](unsigned int key) -> float
      {
        auto *ep = epmap->get(key);
        return ep ? static_cast<float>(ep->get_shifted_psi(2)) : NAN;
      };
      m_sepd_psi2_S = get(EventplaneinfoMap::sEPDS);
      m_sepd_psi2_N = get(EventplaneinfoMap::sEPDN);
      m_sepd_psi2_NS = get(EventplaneinfoMap::sEPDNS);
    }
  }
  else if (!m_eventplane_node.empty())
  {
    warn_once(m_eventplane_node + " missing");
  }
}

void CaloFlowTree::fill_caloflow(PHCompositeNode *topNode, FlowBranches &fb)
{
  auto *flow = findNode::getClass<CaloFlow>(topNode, fb.node);
  if (!flow)
  {
    warn_once(fb.node + " missing");
    return;
  }
  fb.psi2 = flow->get_psi2();
  fb.psi2_src = flow->get_psi2_source();
  fb.failure = flow->get_flow_failure_flag() ? 1 : 0;
  fb.niter = flow->get_nIterations();
  fb.converged = flow->get_converged() ? 1 : 0;
  fb.mask_shape = flow->get_mask_shape();
  fb.mask_radius = flow->get_mask_radius();
  for (int l = 0; l < kNLayer; ++l)
  {
    fb.v2[l] = flow->get_v2(l);
    fb.q2x[l] = flow->get_q2x(l, CaloFlow::FULL);
    fb.q2y[l] = flow->get_q2y(l, CaloFlow::FULL);
    fb.q2x_S[l] = flow->get_q2x(l, CaloFlow::SOUTH);
    fb.q2y_S[l] = flow->get_q2y(l, CaloFlow::SOUTH);
    fb.q2x_N[l] = flow->get_q2x(l, CaloFlow::NORTH);
    fb.q2y_N[l] = flow->get_q2y(l, CaloFlow::NORTH);
    fb.q2err[l] = flow->get_q2_error(l);
    fb.sumE[l] = flow->get_sumE(l);
    fb.ntow[l] = flow->get_nTowers(l);
    fb.nmask[l] = flow->get_nTowersMasked(l);
    fb.nring[l] = flow->get_nRings(l);
  }
  fb.nexcl = static_cast<int>(flow->get_nExclusions());
  for (size_t i = 0; i < flow->get_nExclusions(); ++i)
  {
    fb.excl_eta.push_back(flow->get_exclusion_eta(i));
    fb.excl_phi.push_back(flow->get_exclusion_phi(i));
    fb.excl_et.push_back(flow->get_exclusion_et(i));
    fb.excl_sig.push_back(flow->get_exclusion_significance(i));
    fb.excl_src.push_back(flow->get_exclusion_source(i));
  }
}

bool CaloFlowTree::in_exclusion(const FlowBranches &fb, float eta, float phi) const
{
  const float r2 = fb.mask_radius * fb.mask_radius;
  for (size_t i = 0; i < fb.excl_eta.size(); ++i)
  {
    const float deta = eta - fb.excl_eta[i];
    if (fb.mask_shape == CaloFlow::MASK_ETASTRIP)
    {
      if (std::abs(deta) < fb.mask_radius)
      {
        return true;
      }
      continue;
    }
    const float dphi = dphi_wrap(phi, fb.excl_phi[i]);
    if ((deta * deta) + (dphi * dphi) < r2)
    {
      return true;
    }
  }
  return false;
}

float CaloFlowTree::afterburner_v2(float b, float eta, float pt)
{
  // copied from AfterburnerAlgo::calc_v2 (private there); keep in step with
  // coresoftware/generators/flowAfterburner/AfterburnerAlgo.cc
  const float a1 = (0.4397 * std::exp(-(b - 4.526) * (b - 4.526) / 72.0)) + 0.636;
  const float a2 = (1.916 / (b + 2)) + 0.1;
  const float a3 = (4.79 * 0.0001 * (b - 0.621) * (b - 10.172) * (b - 23)) + 1.2;
  const float a4 = (0.135 * std::exp(-0.5 * (b - 10.855) * (b - 10.855) / 4.607 / 4.607)) + 0.0120;

  const float temp1 = std::pow(pt, a1) / (1 + std::exp((pt - 3.0) / a3));
  const float temp2 = std::pow(pt + 0.1, -a2) / (1 + std::exp(-(pt - 4.5) / a3));
  const float temp3 = 0.01 / (1 + std::exp(-(pt - 4.5) / a3));

  return ((a4 * (temp1 + temp2)) + temp3) * std::exp(-0.5 * eta * eta / 3.43 / 3.43);
}

int CaloFlowTree::charge(int pdg)
{
  auto it = m_charge_cache.find(pdg);
  if (it != m_charge_cache.end())
  {
    return it->second;
  }
  const TParticlePDG *p = TDatabasePDG::Instance()->GetParticle(pdg);
  // TParticlePDG::Charge() is in units of |e|/3
  const int q = p ? static_cast<int>(std::lround(p->Charge() / 3.0)) : 0;
  m_charge_cache[pdg] = q;
  return q;
}

void CaloFlowTree::fill_truth(PHCompositeNode *topNode)
{
  if (m_hepmc_node.empty())
  {
    return;
  }
  auto *genevents = findNode::getClass<PHHepMCGenEventMap>(topNode, m_hepmc_node);
  if (!genevents)
  {
    warn_once(m_hepmc_node + " missing");
    return;
  }
  m_has_truth = 1;
  m_hij.reset(m_npt);
  m_emb.reset(m_npt);

  const bool have_b = std::isfinite(m_b);
  for (auto &iter : *genevents)
  {
    PHHepMCGenEvent *genevt = iter.second;
    HepMC::GenEvent *evt = genevt ? genevt->getEvent() : nullptr;
    if (!evt)
    {
      continue;
    }
    const bool is_hijing = genevt->get_embedding_id() == m_hijing_id;
    TruthSums &sums = is_hijing ? m_hij : m_emb;
    for (auto p = evt->particles_begin(); p != evt->particles_end(); ++p)
    {
      const HepMC::GenParticle *part = *p;
      if (!part || part->status() != 1 || part->end_vertex())
      {
        continue;
      }
      const int apid = std::abs(part->pdg_id());
      if (apid == 12 || apid == 14 || apid == 16)
      {
        continue;
      }
      const HepMC::FourVector mom = part->momentum();
      const double pt = mom.perp();
      const double ptot = mom.rho();
      if (pt <= 0 || ptot <= 0)
      {
        continue;
      }
      const double eta = mom.eta();
      if (std::abs(eta) > m_truth_eta_max)
      {
        continue;
      }
      const double phi = mom.phi();
      const double e = mom.e();
      const double et = e * pt / ptot;
      const double c2 = std::cos(2 * phi);
      const double s2 = std::sin(2 * phi);

      sums.n += 1;
      sums.e += e;
      sums.et += et;
      sums.ecos += e * c2;
      sums.esin += e * s2;
      sums.etcos += et * c2;
      sums.etsin += et * s2;
      const int q = charge(part->pdg_id());
      if (q != 0)
      {
        sums.et_ch += et;
        sums.etcos_ch += et * c2;
        sums.etsin_ch += et * s2;
      }
      // phi where the particle crosses the EMCal radius: a helix of radius
      // pT / (0.3 B) [m] turns by asin(0.3 B R / (2 pT)); charged particles with a smaller
      // helix diameter never get there. (The field direction only sets which charge turns
      // which way, which does not matter for v2.)
      double phi_calo = phi;
      bool reaches = true;
      if (q != 0 && m_field_bz > 0)
      {
        const double arg = 0.3 * m_field_bz * (m_field_radius / 100.0) / (2 * pt);
        reaches = arg < 1;
        if (reaches)
        {
          phi_calo = phi - (q * std::asin(arg));
        }
      }
      if (reaches)
      {
        sums.et_calo += et;
        sums.etcos_calo += et * std::cos(2 * phi_calo);
        sums.etsin_calo += et * std::sin(2 * phi_calo);
      }
      if (is_hijing && have_b)
      {
        sums.et_v2model += et * afterburner_v2(m_b, static_cast<float>(eta), static_cast<float>(pt));
      }
      const auto bin = std::upper_bound(m_pt_edges.begin(), m_pt_edges.end(), static_cast<float>(pt)) - m_pt_edges.begin() - 1;
      if (bin >= 0 && bin < m_npt)
      {
        sums.pt_n[bin] += 1;
        sums.pt_cos[bin] += c2;
        sums.pt_sin[bin] += s2;
      }
      for (auto &fb : m_flows)
      {
        if (in_exclusion(fb, static_cast<float>(eta), static_cast<float>(phi)))
        {
          (is_hijing ? fb.hij_et_in : fb.emb_et_in) += et;
        }
      }
    }
  }

  const float psi2 = m_psi_rp[1];
  const float c2rp = std::cos(2 * psi2);
  const float s2rp = std::sin(2 * psi2);

  m_hij_n = m_hij.n;
  m_hij_sumE = static_cast<float>(m_hij.e);
  m_hij_sumET = static_cast<float>(m_hij.et);
  m_hij_q2x_E = ratio(m_hij.ecos, m_hij.e);
  m_hij_q2y_E = ratio(m_hij.esin, m_hij.e);
  m_hij_q2x_ET = ratio(m_hij.etcos, m_hij.et);
  m_hij_q2y_ET = ratio(m_hij.etsin, m_hij.et);
  m_hij_v2_E = (m_hij_q2x_E * c2rp) + (m_hij_q2y_E * s2rp);
  m_hij_v2_ET = (m_hij_q2x_ET * c2rp) + (m_hij_q2y_ET * s2rp);
  m_hij_v2_model_ET = have_b ? ratio(m_hij.et_v2model, m_hij.et) : NAN;
  m_hij_sumET_ch = static_cast<float>(m_hij.et_ch);
  m_hij_q2x_ET_ch = ratio(m_hij.etcos_ch, m_hij.et_ch);
  m_hij_q2y_ET_ch = ratio(m_hij.etsin_ch, m_hij.et_ch);
  m_hij_v2_ET_ch = (m_hij_q2x_ET_ch * c2rp) + (m_hij_q2y_ET_ch * s2rp);
  m_hij_sumET_neu = static_cast<float>(m_hij.et - m_hij.et_ch);
  m_hij_q2x_ET_neu = ratio(m_hij.etcos - m_hij.etcos_ch, m_hij.et - m_hij.et_ch);
  m_hij_q2y_ET_neu = ratio(m_hij.etsin - m_hij.etsin_ch, m_hij.et - m_hij.et_ch);
  m_hij_v2_ET_neu = (m_hij_q2x_ET_neu * c2rp) + (m_hij_q2y_ET_neu * s2rp);
  m_hij_sumET_emcal = static_cast<float>(m_hij.et_calo);
  m_hij_q2x_ET_emcal = ratio(m_hij.etcos_calo, m_hij.et_calo);
  m_hij_q2y_ET_emcal = ratio(m_hij.etsin_calo, m_hij.et_calo);
  m_hij_v2_ET_emcal = (m_hij_q2x_ET_emcal * c2rp) + (m_hij_q2y_ET_emcal * s2rp);
  for (int i = 0; i < m_npt; ++i)
  {
    m_hij_pt_n[i] = m_hij.pt_n[i];
    m_hij_pt_q2x[i] = ratio(m_hij.pt_cos[i], m_hij.pt_n[i]);
    m_hij_pt_q2y[i] = ratio(m_hij.pt_sin[i], m_hij.pt_n[i]);
    m_hij_pt_v2[i] = (m_hij_pt_q2x[i] * c2rp) + (m_hij_pt_q2y[i] * s2rp);
  }

  m_emb_n = m_emb.n;
  m_emb_sumE = static_cast<float>(m_emb.e);
  m_emb_sumET = static_cast<float>(m_emb.et);
  m_emb_q2x_E = ratio(m_emb.ecos, m_emb.e);
  m_emb_q2y_E = ratio(m_emb.esin, m_emb.e);
  m_emb_q2x_ET = ratio(m_emb.etcos, m_emb.et);
  m_emb_q2y_ET = ratio(m_emb.etsin, m_emb.et);

  for (auto &fb : m_flows)
  {
    fb.hij_et_masked = ratio(fb.hij_et_in, m_hij.et);
    fb.emb_et_masked = ratio(fb.emb_et_in, m_emb.et);
  }
}

int CaloFlowTree::process_event(PHCompositeNode *topNode)
{
  reset_event();
  fill_event_info(topNode);
  for (auto &fb : m_flows)
  {
    fill_caloflow(topNode, fb);
  }
  fill_truth(topNode);

  if (!m_truth_jet_node.empty())
  {
    auto *jets = findNode::getClass<JetContainer>(topNode, m_truth_jet_node);
    if (jets)
    {
      for (auto *jet : *jets)
      {
        if (!jet || jet->get_pt() < m_truth_jet_ptmin)
        {
          continue;
        }
        m_tjet_pt.push_back(jet->get_pt());
        m_tjet_eta.push_back(jet->get_eta());
        m_tjet_phi.push_back(jet->get_phi());
        m_tjet_e.push_back(jet->get_e());
        for (auto &fb : m_flows)
        {
          // distance to the nearest excluded region (999 if none)
          float drmin = 999;
          for (size_t i = 0; i < fb.excl_eta.size(); ++i)
          {
            const float deta = jet->get_eta() - fb.excl_eta[i];
            const float dphi = dphi_wrap(jet->get_phi(), fb.excl_phi[i]);
            drmin = std::min(drmin, std::sqrt((deta * deta) + (dphi * dphi)));
          }
          fb.tjet_dr.push_back(drmin);
        }
      }
    }
    else
    {
      warn_once(m_truth_jet_node + " missing");
    }
  }

  m_tree->Fill();
  return Fun4AllReturnCodes::EVENT_OK;
}

int CaloFlowTree::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  m_tree->Write();
  PHTFileServer::get().close();
  return Fun4AllReturnCodes::EVENT_OK;
}
