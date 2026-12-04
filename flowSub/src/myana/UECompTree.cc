#include "UECompTree.h"

#include <jetbackground/CaloFlow.h>
#include <jetbackground/TowerBackground.h>
#include <jetbackground/TowerRho.h>

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <g4main/PHG4Hit.h>
#include <g4main/PHG4HitContainer.h>
#include <g4main/PHG4Particle.h>
#include <g4main/PHG4TruthInfoContainer.h>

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

#include <phool/PHCompositeNode.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <TDatabasePDG.h>
#include <TParticlePDG.h>
#include <TTree.h>

#include <algorithm>
#include <cmath>
#include <iostream>

namespace
{
  float ratio(double num, double den)
  {
    return den != 0 ? static_cast<float>(num / den) : NAN;
  }

  float v2_wrt(float qx, float qy, float psi)
  {
    if (!std::isfinite(qx) || !std::isfinite(qy) || !std::isfinite(psi))
    {
      return NAN;
    }
    return (qx * std::cos(2 * psi)) + (qy * std::sin(2 * psi));
  }
}  // namespace

void UECompTree::SeedSet::clear()
{
  for (auto *v : {&pt, &eta, &phi, &e, &prop, &con_e, &con_eta, &con_phi})
  {
    v->clear();
  }
  for (auto *v : {&src, &ncon, &con_seed, &con_layer, &con_ch, &con_ieta, &con_iphi})
  {
    v->clear();
  }
}

UECompTree::UECompTree(const std::string &outputfile)
  : SubsysReco("UECompTree")
  , m_outputfile(outputfile)
{
}

void UECompTree::add_seed_set(const std::string &prefix, const std::vector<std::string> &nodes, int seed_itr,
                              const std::string &comp_node, Jet::PROPERTY extra)
{
  SeedSet ss;
  ss.prefix = prefix;
  ss.nodes = nodes;
  ss.seed_itr = seed_itr;
  ss.comp_node = comp_node;
  ss.extra = extra;
  m_seeds.push_back(ss);
}

void UECompTree::add_caloflow(const std::string &prefix, const std::string &node)
{
  FlowSet fs;
  fs.prefix = prefix;
  fs.node = node;
  m_flows.push_back(fs);
}

void UECompTree::add_background(const std::string &prefix, const std::string &node)
{
  BkgSet bs;
  bs.prefix = prefix;
  bs.node = node;
  m_bkgs.push_back(bs);
}

void UECompTree::add_rho(const std::string &prefix, const std::vector<std::string> &nodes)
{
  RhoSet rs;
  rs.prefix = prefix;
  rs.nodes = nodes;
  m_rhos.push_back(rs);
}

void UECompTree::add_truth_jets(const std::string &prefix, const std::string &node, float pt_min)
{
  TruthJetSet ts;
  ts.prefix = prefix;
  ts.node = node;
  ts.pt_min = pt_min;
  m_tjets.push_back(ts);
}

void UECompTree::warn_once(const std::string &what)
{
  if (std::find(m_warned.begin(), m_warned.end(), what) == m_warned.end())
  {
    m_warned.push_back(what);
    std::cout << Name() << ": " << what << " -- its branches stay at their defaults (printed once)" << std::endl;
  }
}

int UECompTree::charge(int pdg)
{
  auto it = m_charge_cache.find(pdg);
  if (it != m_charge_cache.end())
  {
    return it->second;
  }
  const TParticlePDG *p = TDatabasePDG::Instance()->GetParticle(pdg);
  const int q = p ? static_cast<int>(std::lround(p->Charge() / 3.0)) : 0;
  m_charge_cache[pdg] = q;
  return q;
}

int UECompTree::comp_layer(Jet::SRC src)
{
  switch (src)
  {
  case Jet::SRC::CEMC_TOWERINFO_RETOWER:
    return 0;
  case Jet::SRC::HCALIN_TOWERINFO:
    return 1;
  case Jet::SRC::HCALOUT_TOWERINFO:
    return 2;
  default:
    return -1;
  }
}

float UECompTree::corr_eta(int layer, float eta) const
{
  const double r = m_layers[layer].radius;
  const double z = std::isfinite(m_zvtx) ? m_zvtx : 0;
  return static_cast<float>(std::asinh(((std::sinh(eta) * r) - z) / r));
}

bool UECompTree::phi_at_radius(int q, float pt, float phi0, float r, float &phi) const
{
  phi = phi0;
  if (q == 0 || m_field_bz <= 0)
  {
    return true;
  }
  // helix radius in cm: pT [GeV] / (0.3 |q| B [T]) m
  const double rho = 100.0 * pt / (0.3 * std::abs(q) * m_field_bz);
  const double sgn = q > 0 ? 1.0 : -1.0;
  const double rin = std::min<double>(r, m_coil_radius);
  if (2 * rho < rin)
  {
    return false;  // curls up before rin
  }
  const double a_in = std::asin(rin / (2 * rho));
  if (r <= m_coil_radius)
  {
    phi = static_cast<float>(phi0 - (sgn * a_in));
    return true;
  }
  // straight line from the coil: position angle phi0 - q a, direction phi0 - 2 q a
  const double pe = phi0 - (sgn * a_in);
  const double dir = phi0 - (2 * sgn * a_in);
  const double px = m_coil_radius * std::cos(pe);
  const double py = m_coil_radius * std::sin(pe);
  const double ux = std::cos(dir);
  const double uy = std::sin(dir);
  const double pu = (px * ux) + (py * uy);
  const double s = -pu + std::sqrt(std::max(0.0, (pu * pu) - (m_coil_radius * m_coil_radius) + (static_cast<double>(r) * r)));
  phi = static_cast<float>(std::atan2(py + (s * uy), px + (s * ux)));
  return true;
}

int UECompTree::Init(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_tree = new TTree("T", "seeds, UE and v2 of the iterative, per-layer rho and CaloFlow methods");

  const std::string L = "[" + std::to_string(kNLayer) + "]";
  const std::string LE = "[" + std::to_string(kNLayer * kNEta) + "]";
  const std::string S = "[" + std::to_string(kNSlot) + "]";
  const std::string SQ = "[" + std::to_string(kNSlot * kMaxQn) + "]";
  const std::string F = "[" + std::to_string(kNSurf) + "]";

  m_tree->Branch("segment", &m_segment, "segment/I");
  m_tree->Branch("run", &m_run, "run/I");
  m_tree->Branch("evt", &m_evt, "evt/I");
  m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
  m_tree->Branch("cent", &m_cent, "cent/I");
  m_tree->Branch("centile", &m_centile, "centile/F");
  m_tree->Branch("is_minbias", &m_is_minbias, "is_minbias/I");
  m_tree->Branch("mbd_q_N", &m_mbd_q_N, "mbd_q_N/F");
  m_tree->Branch("mbd_q_S", &m_mbd_q_S, "mbd_q_S/F");
  m_tree->Branch("calo_sumET", m_calo_sumET, ("calo_sumET" + L + "/F").c_str());
  m_tree->Branch("b", &m_b, "b/F");
  m_tree->Branch("npart", &m_npart, "npart/I");
  m_tree->Branch("ncoll", &m_ncoll, "ncoll/I");
  m_tree->Branch("ecc", &m_ecc, "ecc/F");
  m_tree->Branch("psi_rp", m_psi_rp, "psi_rp[6]/F");
  m_tree->Branch("sepd_psi2", m_sepd_psi2, "sepd_psi2[3]/F");
  m_tree->Branch("sepd_q2x", m_sepd_q2x, "sepd_q2x[3]/F");
  m_tree->Branch("sepd_q2y", m_sepd_q2y, "sepd_q2y[3]/F");

  for (auto &ss : m_seeds)
  {
    const std::string &p = ss.prefix;
    m_tree->Branch((p + "_pt").c_str(), &ss.pt);
    m_tree->Branch((p + "_eta").c_str(), &ss.eta);
    m_tree->Branch((p + "_phi").c_str(), &ss.phi);
    m_tree->Branch((p + "_e").c_str(), &ss.e);
    m_tree->Branch((p + "_prop").c_str(), &ss.prop);
    m_tree->Branch((p + "_src").c_str(), &ss.src);
    m_tree->Branch((p + "_ncon").c_str(), &ss.ncon);
    m_tree->Branch((p + "_con_seed").c_str(), &ss.con_seed);
    m_tree->Branch((p + "_con_layer").c_str(), &ss.con_layer);
    m_tree->Branch((p + "_con_ch").c_str(), &ss.con_ch);
    m_tree->Branch((p + "_con_ieta").c_str(), &ss.con_ieta);
    m_tree->Branch((p + "_con_iphi").c_str(), &ss.con_iphi);
    m_tree->Branch((p + "_con_e").c_str(), &ss.con_e);
    m_tree->Branch((p + "_con_eta").c_str(), &ss.con_eta);
    m_tree->Branch((p + "_con_phi").c_str(), &ss.con_phi);
  }

  for (auto &fs : m_flows)
  {
    const std::string &p = fs.prefix;
    m_tree->Branch((p + "_failure").c_str(), &fs.failure, (p + "_failure/I").c_str());
    m_tree->Branch((p + "_niter").c_str(), &fs.niter, (p + "_niter/I").c_str());
    m_tree->Branch((p + "_converged").c_str(), &fs.converged, (p + "_converged/I").c_str());
    m_tree->Branch((p + "_psi2_calo").c_str(), &fs.psi2_calo, (p + "_psi2_calo/F").c_str());
    m_tree->Branch((p + "_q2x").c_str(), fs.q2x, (p + "_q2x" + S + "/F").c_str());
    m_tree->Branch((p + "_q2y").c_str(), fs.q2y, (p + "_q2y" + S + "/F").c_str());
    m_tree->Branch((p + "_q2err").c_str(), fs.q2err, (p + "_q2err" + S + "/F").c_str());
    m_tree->Branch((p + "_sumE").c_str(), fs.sumE, (p + "_sumE" + S + "/F").c_str());
    m_tree->Branch((p + "_nmask").c_str(), fs.nmask, (p + "_nmask" + S + "/I").c_str());
    m_tree->Branch((p + "_v2_rp").c_str(), fs.v2_rp, (p + "_v2_rp" + S + "/F").c_str());
    m_tree->Branch((p + "_v2_sepd").c_str(), fs.v2_sepd, (p + "_v2_sepd" + S + "/F").c_str());
    m_tree->Branch((p + "_v2_calo").c_str(), fs.v2_calo, (p + "_v2_calo" + S + "/F").c_str());
    m_tree->Branch((p + "_qnx").c_str(), fs.qnx, (p + "_qnx" + SQ + "/F").c_str());
    m_tree->Branch((p + "_qny").c_str(), fs.qny, (p + "_qny" + SQ + "/F").c_str());
    m_tree->Branch((p + "_reg_eta").c_str(), &fs.reg_eta);
    m_tree->Branch((p + "_reg_phi").c_str(), &fs.reg_phi);
    m_tree->Branch((p + "_reg_et").c_str(), &fs.reg_et);
    m_tree->Branch((p + "_reg_sig").c_str(), &fs.reg_sig);
    m_tree->Branch((p + "_reg_src").c_str(), &fs.reg_src);
    m_tree->Branch((p + "_rt_reg").c_str(), &fs.rt_reg);
    m_tree->Branch((p + "_rt_layer").c_str(), &fs.rt_layer);
    m_tree->Branch((p + "_rt_ch").c_str(), &fs.rt_ch);
    m_tree->Branch((p + "_rt_ieta").c_str(), &fs.rt_ieta);
    m_tree->Branch((p + "_rt_iphi").c_str(), &fs.rt_iphi);
    m_tree->Branch((p + "_rt_e").c_str(), &fs.rt_e);
    m_tree->Branch((p + "_rt_ue").c_str(), &fs.rt_ue);
    m_tree->Branch((p + "_rt_eta").c_str(), &fs.rt_eta);
    m_tree->Branch((p + "_rt_phi").c_str(), &fs.rt_phi);
    m_tree->Branch((p + "_ring_layer").c_str(), &fs.ring_layer);
    m_tree->Branch((p + "_ring_ieta").c_str(), &fs.ring_ieta);
    m_tree->Branch((p + "_ring_eta").c_str(), &fs.ring_eta);
    m_tree->Branch((p + "_ring_a").c_str(), &fs.ring_a);
    m_tree->Branch((p + "_ring_nused").c_str(), &fs.ring_nused);
    m_tree->Branch((p + "_ring_fitted").c_str(), &fs.ring_fitted);
  }

  for (auto &bs : m_bkgs)
  {
    const std::string &p = bs.prefix;
    m_tree->Branch((p + "_ue").c_str(), bs.ue, (p + "_ue" + LE + "/F").c_str());
    m_tree->Branch((p + "_v2").c_str(), &bs.v2, (p + "_v2/F").c_str());
    m_tree->Branch((p + "_psi2").c_str(), &bs.psi2, (p + "_psi2/F").c_str());
    m_tree->Branch((p + "_nstrips").c_str(), &bs.nstrips, (p + "_nstrips/I").c_str());
    m_tree->Branch((p + "_failure").c_str(), &bs.failure, (p + "_failure/I").c_str());
  }

  if (!m_iter_bkg_nominal.empty())
  {
    m_tree->Branch("iter_psi2_nominal", &m_iter_psi2_nominal, "iter_psi2_nominal/F");
    m_tree->Branch("iter_v2_nominal", &m_iter_v2_nominal, "iter_v2_nominal/F");
    m_tree->Branch("iter_psi2_calo", &m_iter_psi2_calo, "iter_psi2_calo/F");
    m_tree->Branch("iter_v2_rp", &m_iter_v2_rp, "iter_v2_rp/F");
    m_tree->Branch("iter_v2_sepd", &m_iter_v2_sepd, "iter_v2_sepd/F");
    m_tree->Branch("iter_v2_calo", &m_iter_v2_calo, "iter_v2_calo/F");
    m_tree->Branch("iter_failure", &m_iter_failure, "iter_failure/I");
  }

  for (auto &rs : m_rhos)
  {
    const std::string &p = rs.prefix;
    m_tree->Branch((p + "_rho").c_str(), rs.rho, (p + "_rho" + L + "/F").c_str());
    m_tree->Branch((p + "_sigma").c_str(), rs.sigma, (p + "_sigma" + L + "/F").c_str());
  }

  if (!m_hepmc_node.empty())
  {
    m_tree->Branch("has_truth", &m_has_truth, "has_truth/I");
    auto book = [this, &F](const std::string &p, TruthBranches *tb)
    {
      m_tree->Branch((p + "_surf_n").c_str(), tb->n, (p + "_surf_n" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_sumET").c_str(), tb->sumET, (p + "_surf_sumET" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_q2x_N").c_str(), tb->q2x_N, (p + "_surf_q2x_N" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_q2y_N").c_str(), tb->q2y_N, (p + "_surf_q2y_N" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_v2_N").c_str(), tb->v2_N, (p + "_surf_v2_N" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_psi2_N").c_str(), tb->psi2_N, (p + "_surf_psi2_N" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_q2x_ET").c_str(), tb->q2x_ET, (p + "_surf_q2x_ET" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_q2y_ET").c_str(), tb->q2y_ET, (p + "_surf_q2y_ET" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_v2_ET").c_str(), tb->v2_ET, (p + "_surf_v2_ET" + F + "/F").c_str());
      m_tree->Branch((p + "_surf_psi2_ET").c_str(), tb->psi2_ET, (p + "_surf_psi2_ET" + F + "/F").c_str());
    };
    book("hij", &m_th);
    book("emb", &m_te);
  }

  for (auto &ts : m_tjets)
  {
    const std::string &p = ts.prefix;
    m_tree->Branch((p + "_pt").c_str(), &ts.pt);
    m_tree->Branch((p + "_eta").c_str(), &ts.eta);
    m_tree->Branch((p + "_phi").c_str(), &ts.phi);
    m_tree->Branch((p + "_e").c_str(), &ts.e);
    m_tree->Branch((p + "_m").c_str(), &ts.m);
    m_tree->Branch((p + "_ncon").c_str(), &ts.ncon);
    m_tree->Branch((p + "_con_jet").c_str(), &ts.con_jet);
    m_tree->Branch((p + "_con_pid").c_str(), &ts.con_pid);
    m_tree->Branch((p + "_con_embed").c_str(), &ts.con_embed);
    m_tree->Branch((p + "_con_pt").c_str(), &ts.con_pt);
    m_tree->Branch((p + "_con_eta").c_str(), &ts.con_eta);
    m_tree->Branch((p + "_con_phi").c_str(), &ts.con_phi);
    m_tree->Branch((p + "_con_e").c_str(), &ts.con_e);
  }

  if (m_do_pythia_towers)
  {
    m_tree->Branch("g4_nhits", &m_g4_nhits, "g4_nhits/I");
    m_tree->Branch("g4_nhits_noparticle", &m_g4_nhits_noparticle, "g4_nhits_noparticle/I");
    m_tree->Branch("emb_tower_layer", &m_pt_layer);
    m_tree->Branch("emb_tower_ieta", &m_pt_ieta);
    m_tree->Branch("emb_tower_iphi", &m_pt_iphi);
    m_tree->Branch("emb_tower_g4_all", &m_pt_g4_all);
    m_tree->Branch("emb_tower_g4_emb", &m_pt_g4_emb);
    m_tree->Branch("emb_tower_e_reco", &m_pt_e_reco);
    m_tree->Branch("emb_tower_e_emb", &m_pt_e_emb);
  }

  std::cout << Name() << ": writing " << m_outputfile << ": " << m_seeds.size() << " seed set(s), " << m_flows.size()
            << " CaloFlow set(s), " << m_bkgs.size() << " TowerBackground(s), " << m_rhos.size() << " rho set(s), "
            << m_tjets.size() << " truth jet set(s), truth particles " << (m_hepmc_node.empty() ? "off" : m_hepmc_node)
            << ", embedded tower energy " << (m_do_pythia_towers ? "on" : "off") << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int UECompTree::InitRun(PHCompositeNode * /*topNode*/)
{
  return Fun4AllReturnCodes::EVENT_OK;
}

int UECompTree::cache_geometry(PHCompositeNode *topNode)
{
  auto *geom_cemc = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");
  auto *geom_ihcal = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  auto *geom_ohcal = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!geom_cemc || !geom_ihcal || !geom_ohcal)
  {
    std::cout << PHWHERE << Name() << ": tower geometry missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  m_layers[0].tower_node = m_tower_prefix + "_CEMC_RETOWER";
  m_layers[1].tower_node = m_tower_prefix + "_HCALIN";
  m_layers[2].tower_node = m_tower_prefix + "_HCALOUT";
  m_layers[0].geom = geom_ihcal;  // retowered EMCal: IHCal grid
  m_layers[1].geom = geom_ihcal;
  m_layers[2].geom = geom_ohcal;
  m_layers[0].caloid = RawTowerDefs::CalorimeterId::HCALIN;
  m_layers[1].caloid = RawTowerDefs::CalorimeterId::HCALIN;
  m_layers[2].caloid = RawTowerDefs::CalorimeterId::HCALOUT;
  const std::array<std::pair<RawTowerGeomContainer *, RawTowerDefs::CalorimeterId>, kNLayer> radius_src = {{
      {geom_cemc, RawTowerDefs::CalorimeterId::CEMC},
      {geom_ihcal, RawTowerDefs::CalorimeterId::HCALIN},
      {geom_ohcal, RawTowerDefs::CalorimeterId::HCALOUT},
  }};
  for (int l = 0; l < kNLayer; ++l)
  {
    auto &lg = m_layers[l];
    auto *tg0 = radius_src[l].first->get_tower_geometry(RawTowerDefs::encode_towerid(radius_src[l].second, 0, 0));
    lg.radius = tg0 ? static_cast<float>(tg0->get_center_radius()) : NAN;
    lg.face_radius = static_cast<float>(radius_src[l].first->get_radius());
    lg.towers = findNode::getClass<TowerInfoContainer>(topNode, lg.tower_node);
    if (!lg.towers)
    {
      std::cout << PHWHERE << Name() << ": " << lg.tower_node << " missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    const unsigned int nch = lg.towers->size();
    lg.ch_eta.assign(nch, NAN);
    lg.ch_phi.assign(nch, NAN);
    lg.ch_ieta.assign(nch, -1);
    lg.ch_iphi.assign(nch, -1);
    for (unsigned int ch = 0; ch < nch; ++ch)
    {
      const unsigned int key = lg.towers->encode_key(ch);
      const int ieta = lg.towers->getTowerEtaBin(key);
      const int iphi = lg.towers->getTowerPhiBin(key);
      lg.ch_ieta[ch] = ieta;
      lg.ch_iphi[ch] = iphi;
      auto *tg = lg.geom->get_tower_geometry(RawTowerDefs::encode_towerid(static_cast<RawTowerDefs::CalorimeterId>(lg.caloid), ieta, iphi));
      if (tg)
      {
        lg.ch_eta[ch] = static_cast<float>(tg->get_eta());
        lg.ch_phi[ch] = static_cast<float>(tg->get_phi());
      }
    }
    std::cout << Name() << ": layer " << l << " " << lg.tower_node << ", " << nch << " channels, center radius "
              << lg.radius << " cm, inner face " << lg.face_radius << " cm" << std::endl;
  }
  m_geom_cached = true;
  return Fun4AllReturnCodes::EVENT_OK;
}

void UECompTree::reset_event()
{
  m_run = -999;
  m_evt = -999;
  m_zvtx = NAN;
  m_cent = -999;
  m_centile = NAN;
  m_is_minbias = -1;
  m_mbd_q_N = NAN;
  m_mbd_q_S = NAN;
  std::fill(std::begin(m_calo_sumET), std::end(m_calo_sumET), NAN);
  m_b = NAN;
  m_npart = -999;
  m_ncoll = -999;
  m_ecc = NAN;
  std::fill(std::begin(m_psi_rp), std::end(m_psi_rp), NAN);
  std::fill(std::begin(m_sepd_psi2), std::end(m_sepd_psi2), NAN);
  std::fill(std::begin(m_sepd_q2x), std::end(m_sepd_q2x), NAN);
  std::fill(std::begin(m_sepd_q2y), std::end(m_sepd_q2y), NAN);

  for (auto &ss : m_seeds)
  {
    ss.clear();
  }
  for (auto &fs : m_flows)
  {
    fs.failure = 1;
    fs.niter = 0;
    fs.converged = 0;
    fs.psi2_calo = NAN;
    for (int s = 0; s < kNSlot; ++s)
    {
      fs.q2x[s] = fs.q2y[s] = fs.q2err[s] = fs.sumE[s] = NAN;
      fs.v2_rp[s] = fs.v2_sepd[s] = fs.v2_calo[s] = NAN;
      fs.nmask[s] = 0;
    }
    std::fill(std::begin(fs.qnx), std::end(fs.qnx), NAN);
    std::fill(std::begin(fs.qny), std::end(fs.qny), NAN);
    for (auto *v : {&fs.reg_eta, &fs.reg_phi, &fs.reg_et, &fs.reg_sig, &fs.rt_e, &fs.rt_ue, &fs.rt_eta, &fs.rt_phi, &fs.ring_eta, &fs.ring_a})
    {
      v->clear();
    }
    for (auto *v : {&fs.reg_src, &fs.rt_reg, &fs.rt_layer, &fs.rt_ch, &fs.rt_ieta, &fs.rt_iphi, &fs.ring_layer, &fs.ring_ieta, &fs.ring_nused, &fs.ring_fitted})
    {
      v->clear();
    }
  }
  for (auto &bs : m_bkgs)
  {
    std::fill(std::begin(bs.ue), std::end(bs.ue), NAN);
    bs.v2 = NAN;
    bs.psi2 = NAN;
    bs.nstrips = 0;
    bs.failure = 1;
  }
  m_iter_psi2_nominal = NAN;
  m_iter_v2_nominal = NAN;
  m_iter_psi2_calo = NAN;
  m_iter_v2_rp = NAN;
  m_iter_v2_sepd = NAN;
  m_iter_v2_calo = NAN;
  m_iter_failure = 1;
  for (auto &rs : m_rhos)
  {
    std::fill(std::begin(rs.rho), std::end(rs.rho), NAN);
    std::fill(std::begin(rs.sigma), std::end(rs.sigma), NAN);
  }
  m_has_truth = 0;
  for (auto *tb : {&m_th, &m_te})
  {
    *tb = TruthBranches();
    for (int s = 0; s < kNSurf; ++s)
    {
      tb->q2x_N[s] = tb->q2y_N[s] = tb->v2_N[s] = tb->psi2_N[s] = NAN;
      tb->q2x_ET[s] = tb->q2y_ET[s] = tb->v2_ET[s] = tb->psi2_ET[s] = NAN;
    }
  }
  for (auto &ts : m_tjets)
  {
    for (auto *v : {&ts.pt, &ts.eta, &ts.phi, &ts.e, &ts.m, &ts.con_pt, &ts.con_eta, &ts.con_phi, &ts.con_e})
    {
      v->clear();
    }
    for (auto *v : {&ts.ncon, &ts.con_jet, &ts.con_pid, &ts.con_embed})
    {
      v->clear();
    }
  }
  m_g4_nhits = 0;
  m_g4_nhits_noparticle = 0;
  for (auto *v : {&m_pt_layer, &m_pt_ieta, &m_pt_iphi})
  {
    v->clear();
  }
  for (auto *v : {&m_pt_g4_all, &m_pt_g4_emb, &m_pt_e_reco, &m_pt_e_emb})
  {
    v->clear();
  }
}

void UECompTree::fill_event(PHCompositeNode *topNode)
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

  if (auto *cent = findNode::getClass<CentralityInfo>(topNode, m_cent_node))
  {
    m_cent = cent->get_centrality_bin(CentralityInfo::PROP::mbd_NS);
    m_centile = cent->get_centile(CentralityInfo::PROP::mbd_NS);
  }
  else
  {
    warn_once(m_cent_node + " missing");
  }
  if (auto *minbias = findNode::getClass<MinimumBiasInfo>(topNode, m_minbias_node))
  {
    m_is_minbias = minbias->isAuAuMinimumBias() ? 1 : 0;
  }
  else
  {
    warn_once(m_minbias_node + " missing");
  }
  if (auto *mbd = findNode::getClass<MbdOut>(topNode, m_mbd_node))
  {
    m_mbd_q_N = mbd->get_q(1);
    m_mbd_q_S = mbd->get_q(0);
  }
  else
  {
    warn_once(m_mbd_node + " missing");
  }

  if (!m_eventplane_node.empty())
  {
    auto *epmap = findNode::getClass<EventplaneinfoMap>(topNode, m_eventplane_node);
    if (epmap && !epmap->empty())
    {
      const unsigned int keys[3] = {EventplaneinfoMap::sEPDS, EventplaneinfoMap::sEPDN, EventplaneinfoMap::sEPDNS};
      for (int i = 0; i < 3; ++i)
      {
        auto *ep = epmap->get(keys[i]);
        if (!ep)
        {
          continue;
        }
        m_sepd_psi2[i] = static_cast<float>(ep->get_shifted_psi(2));
        const auto q = ep->get_qvector(2);
        m_sepd_q2x[i] = static_cast<float>(q.first);
        m_sepd_q2y[i] = static_cast<float>(q.second);
      }
    }
    else if (!epmap)
    {
      warn_once(m_eventplane_node + " missing");
    }
  }

  for (int l = 0; l < kNLayer; ++l)
  {
    const auto &lg = m_layers[l];
    double sum = 0;
    for (unsigned int ch = 0; ch < lg.towers->size(); ++ch)
    {
      auto *ti = lg.towers->get_tower_at_channel(ch);
      if (!ti || !ti->get_isGood() || !std::isfinite(ti->get_energy()) || !std::isfinite(lg.ch_eta[ch]))
      {
        continue;
      }
      sum += ti->get_energy() / std::cosh(corr_eta(l, lg.ch_eta[ch]));
    }
    m_calo_sumET[l] = static_cast<float>(sum);
  }
}

void UECompTree::fill_seeds(PHCompositeNode *topNode, SeedSet &ss)
{
  JetContainer *comp_jets = nullptr;
  if (!ss.comp_node.empty())
  {
    comp_jets = findNode::getClass<JetContainer>(topNode, ss.comp_node);
    if (!comp_jets)
    {
      warn_once(ss.comp_node + " missing (constituents of " + ss.prefix + ")");
    }
  }
  for (size_t inode = 0; inode < ss.nodes.size(); ++inode)
  {
    auto *jets = findNode::getClass<JetContainer>(topNode, ss.nodes[inode]);
    if (!jets)
    {
      warn_once(ss.nodes[inode] + " missing");
      continue;
    }
    Jet::PROPERTY itr_idx = Jet::PROPERTY::no_property;
    if (ss.seed_itr >= 0)
    {
      if (!jets->has_property(Jet::PROPERTY::prop_SeedItr))
      {
        warn_once(ss.nodes[inode] + " has no prop_SeedItr");
        continue;
      }
      itr_idx = jets->property_index(Jet::PROPERTY::prop_SeedItr);
    }
    const bool has_extra = ss.extra != Jet::PROPERTY::no_property && jets->has_property(ss.extra);
    const Jet::PROPERTY extra_idx = has_extra ? jets->property_index(ss.extra) : Jet::PROPERTY::no_property;
    for (auto *jet : *jets)
    {
      if (!jet)
      {
        continue;
      }
      if (ss.seed_itr >= 0 && std::lround(jet->get_property(itr_idx)) != ss.seed_itr)
      {
        continue;
      }
      const int iseed = static_cast<int>(ss.pt.size());
      ss.pt.push_back(jet->get_pt());
      ss.eta.push_back(jet->get_eta());
      ss.phi.push_back(jet->get_phi());
      ss.e.push_back(jet->get_e());
      ss.prop.push_back(has_extra ? jet->get_property(extra_idx) : NAN);
      ss.src.push_back(static_cast<int>(inode));
      Jet *cjet = jet;
      if (comp_jets)
      {
        cjet = jet->get_id() < comp_jets->size() ? comp_jets->get_jet(jet->get_id()) : nullptr;
      }
      int ncon = 0;
      if (cjet)
      {
        for (const auto &comp : cjet->get_comp_vec())
        {
          const int l = comp_layer(comp.first);
          if (l < 0)
          {
            continue;
          }
          const auto &lg = m_layers[l];
          const unsigned int ch = comp.second;
          if (ch >= lg.towers->size())
          {
            continue;
          }
          auto *ti = lg.towers->get_tower_at_channel(ch);
          ss.con_seed.push_back(iseed);
          ss.con_layer.push_back(l);
          ss.con_ch.push_back(static_cast<int>(ch));
          ss.con_ieta.push_back(lg.ch_ieta[ch]);
          ss.con_iphi.push_back(lg.ch_iphi[ch]);
          ss.con_e.push_back(ti ? ti->get_energy() : NAN);
          ss.con_eta.push_back(corr_eta(l, lg.ch_eta[ch]));
          ss.con_phi.push_back(lg.ch_phi[ch]);
          ++ncon;
        }
      }
      ss.ncon.push_back(ncon);
    }
  }
}

void UECompTree::fill_flow(PHCompositeNode *topNode, FlowSet &fs)
{
  auto *flow = findNode::getClass<CaloFlow>(topNode, fs.node);
  if (!flow)
  {
    warn_once(fs.node + " missing");
    return;
  }
  fs.failure = flow->get_flow_failure_flag() ? 1 : 0;
  fs.niter = flow->get_nIterations();
  fs.converged = flow->get_converged() ? 1 : 0;
  fs.psi2_calo = flow->get_psi2_calo(CaloFlow::ALL);
  for (int s = 0; s < kNSlot; ++s)
  {
    fs.q2x[s] = flow->get_q2x(s, CaloFlow::FULL);
    fs.q2y[s] = flow->get_q2y(s, CaloFlow::FULL);
    fs.q2err[s] = flow->get_q2_error(s);
    fs.sumE[s] = flow->get_sumE(s);
    fs.nmask[s] = flow->get_nTowersMasked(s);
    fs.v2_rp[s] = v2_wrt(fs.q2x[s], fs.q2y[s], m_psi_rp[1]);
    fs.v2_sepd[s] = v2_wrt(fs.q2x[s], fs.q2y[s], m_sepd_psi2[2]);
    fs.v2_calo[s] = v2_wrt(fs.q2x[s], fs.q2y[s], fs.psi2_calo);
    for (int n = 1; n <= kMaxQn; ++n)
    {
      fs.qnx[(s * kMaxQn) + n - 1] = flow->get_qnx(s, n);
      fs.qny[(s * kMaxQn) + n - 1] = flow->get_qny(s, n);
    }
  }
  for (size_t i = 0; i < flow->get_nExclusions(); ++i)
  {
    fs.reg_eta.push_back(flow->get_exclusion_eta(i));
    fs.reg_phi.push_back(flow->get_exclusion_phi(i));
    fs.reg_et.push_back(flow->get_exclusion_et(i));
    fs.reg_sig.push_back(flow->get_exclusion_significance(i));
    fs.reg_src.push_back(flow->get_exclusion_source(i));
  }
  for (size_t i = 0; i < flow->get_nRegionTowers(); ++i)
  {
    const int l = flow->get_region_tower_layer(i);
    const int ch = flow->get_region_tower_channel(i);
    if (l < 0 || l >= kNLayer || ch < 0 || ch >= static_cast<int>(m_layers[l].ch_eta.size()))
    {
      continue;
    }
    fs.rt_reg.push_back(flow->get_region_tower_region(i));
    fs.rt_layer.push_back(l);
    fs.rt_ch.push_back(ch);
    fs.rt_ieta.push_back(m_layers[l].ch_ieta[ch]);
    fs.rt_iphi.push_back(m_layers[l].ch_iphi[ch]);
    fs.rt_e.push_back(flow->get_region_tower_e(i));
    fs.rt_ue.push_back(flow->get_region_tower_ue(i));
    fs.rt_eta.push_back(corr_eta(l, m_layers[l].ch_eta[ch]));
    fs.rt_phi.push_back(m_layers[l].ch_phi[ch]);
  }
  for (size_t i = 0; i < flow->get_nRingRecords(); ++i)
  {
    fs.ring_layer.push_back(flow->get_ring_layer(i));
    fs.ring_ieta.push_back(flow->get_ring_ieta(i));
    fs.ring_eta.push_back(flow->get_ring_eta(i));
    fs.ring_a.push_back(flow->get_ring_a(i));
    fs.ring_nused.push_back(flow->get_ring_nused(i));
    fs.ring_fitted.push_back(flow->get_ring_fitted(i) ? 1 : 0);
  }
}

void UECompTree::fill_background(PHCompositeNode *topNode, BkgSet &bs)
{
  auto *bkg = findNode::getClass<TowerBackground>(topNode, bs.node);
  if (!bkg)
  {
    warn_once(bs.node + " missing");
    return;
  }
  for (int l = 0; l < kNLayer; ++l)
  {
    const std::vector<float> ue = bkg->get_UE(l);
    for (size_t i = 0; i < ue.size() && i < static_cast<size_t>(kNEta); ++i)
    {
      bs.ue[(l * kNEta) + i] = ue[i];
    }
  }
  bs.v2 = bkg->get_v2();
  bs.psi2 = bkg->get_Psi2();
  bs.nstrips = bkg->get_nStripsUsedForFlow();
  bs.failure = bkg->get_flow_failure_flag() ? 1 : 0;
}

void UECompTree::fill_iter_v2(PHCompositeNode *topNode)
{
  if (m_iter_bkg_nominal.empty())
  {
    return;
  }
  auto *nom = findNode::getClass<TowerBackground>(topNode, m_iter_bkg_nominal);
  auto *cal = findNode::getClass<TowerBackground>(topNode, m_iter_bkg_calo);
  if (nom)
  {
    m_iter_psi2_nominal = nom->get_Psi2();
    m_iter_v2_nominal = nom->get_v2();
  }
  else
  {
    warn_once(m_iter_bkg_nominal + " missing");
  }
  if (!cal)
  {
    warn_once(m_iter_bkg_calo + " missing");
    return;
  }
  m_iter_failure = cal->get_flow_failure_flag() ? 1 : 0;
  if (m_iter_failure)
  {
    return;
  }
  // |q2| and the calorimeter plane of the same strips: v2(Psi) = |q2| cos 2(Psi - Psi_c)
  m_iter_psi2_calo = cal->get_Psi2();
  const float q2 = cal->get_v2();
  const float qx = q2 * std::cos(2 * m_iter_psi2_calo);
  const float qy = q2 * std::sin(2 * m_iter_psi2_calo);
  m_iter_v2_calo = q2;
  m_iter_v2_rp = v2_wrt(qx, qy, m_psi_rp[1]);
  m_iter_v2_sepd = v2_wrt(qx, qy, m_sepd_psi2[2]);
}

void UECompTree::fill_rho(PHCompositeNode *topNode, RhoSet &rs)
{
  for (size_t l = 0; l < rs.nodes.size() && l < static_cast<size_t>(kNLayer); ++l)
  {
    auto *rho = findNode::getClass<TowerRho>(topNode, rs.nodes[l]);
    if (!rho)
    {
      warn_once(rs.nodes[l] + " missing");
      continue;
    }
    rs.rho[l] = rho->get_rho();
    rs.sigma[l] = rho->get_sigma();
  }
}

void UECompTree::fill_truth(PHCompositeNode *topNode)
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
  const float radii[kNSurf] = {0, m_layers[0].face_radius, m_layers[1].face_radius, m_layers[2].face_radius};
  std::array<SurfSums, kNSurf> hij{};
  std::array<SurfSums, kNSurf> emb{};
  for (auto &it : *genevents)
  {
    PHHepMCGenEvent *genevt = it.second;
    const HepMC::GenEvent *evt = genevt ? genevt->getEvent() : nullptr;
    if (!evt)
    {
      continue;
    }
    auto &sums = genevt->get_embedding_id() == m_hijing_id ? hij : emb;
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
      if (pt <= 0 || ptot <= 0 || std::abs(mom.eta()) > m_truth_eta_max)
      {
        continue;
      }
      const double et = mom.e() * pt / ptot;
      const int q = charge(part->pdg_id());
      for (int s = 0; s < kNSurf; ++s)
      {
        float phi = static_cast<float>(mom.phi());
        if (s > 0 && !phi_at_radius(q, static_cast<float>(pt), static_cast<float>(mom.phi()), radii[s], phi))
        {
          continue;
        }
        const double c2 = std::cos(2 * phi);
        const double s2 = std::sin(2 * phi);
        sums[s].n += 1;
        sums[s].ncos += c2;
        sums[s].nsin += s2;
        sums[s].et += et;
        sums[s].etcos += et * c2;
        sums[s].etsin += et * s2;
      }
    }
  }
  const float psi = m_psi_rp[1];
  auto store = [psi](TruthBranches *tb, const std::array<SurfSums, kNSurf> &sums)
  {
    for (int s = 0; s < kNSurf; ++s)
    {
      const auto &ss = sums[s];
      tb->n[s] = static_cast<float>(ss.n);
      tb->sumET[s] = static_cast<float>(ss.et);
      tb->q2x_N[s] = ratio(ss.ncos, ss.n);
      tb->q2y_N[s] = ratio(ss.nsin, ss.n);
      tb->v2_N[s] = v2_wrt(tb->q2x_N[s], tb->q2y_N[s], psi);
      tb->psi2_N[s] = ss.n > 0 ? static_cast<float>(0.5 * std::atan2(ss.nsin, ss.ncos)) : NAN;
      tb->q2x_ET[s] = ratio(ss.etcos, ss.et);
      tb->q2y_ET[s] = ratio(ss.etsin, ss.et);
      tb->v2_ET[s] = v2_wrt(tb->q2x_ET[s], tb->q2y_ET[s], psi);
      tb->psi2_ET[s] = ss.et > 0 ? static_cast<float>(0.5 * std::atan2(ss.etsin, ss.etcos)) : NAN;
    }
  };
  store(&m_th, hij);
  store(&m_te, emb);
}

void UECompTree::fill_truth_jets(PHCompositeNode *topNode, TruthJetSet &ts)
{
  auto *jets = findNode::getClass<JetContainer>(topNode, ts.node);
  if (!jets)
  {
    warn_once(ts.node + " missing");
    return;
  }
  auto *truth = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
  if (!truth)
  {
    warn_once("G4TruthInfo missing (truth jet constituents)");
  }
  for (auto *jet : *jets)
  {
    if (!jet || jet->get_pt() < ts.pt_min)
    {
      continue;
    }
    const int ijet = static_cast<int>(ts.pt.size());
    ts.pt.push_back(jet->get_pt());
    ts.eta.push_back(jet->get_eta());
    ts.phi.push_back(jet->get_phi());
    ts.e.push_back(jet->get_e());
    ts.m.push_back(jet->get_mass());
    int ncon = 0;
    for (const auto &comp : jet->get_comp_vec())
    {
      ++ncon;
      PHG4Particle *p = truth ? truth->GetParticle(static_cast<int>(comp.second)) : nullptr;
      if (!p)
      {
        continue;
      }
      const double px = p->get_px();
      const double py = p->get_py();
      const double pz = p->get_pz();
      const double ppt = std::hypot(px, py);
      ts.con_jet.push_back(ijet);
      ts.con_pid.push_back(p->get_pid());
      ts.con_embed.push_back(truth->isEmbeded(p->get_track_id()));
      ts.con_pt.push_back(static_cast<float>(ppt));
      ts.con_eta.push_back(ppt > 0 ? static_cast<float>(std::asinh(pz / ppt)) : NAN);
      ts.con_phi.push_back(static_cast<float>(std::atan2(py, px)));
      ts.con_e.push_back(static_cast<float>(p->get_e()));
    }
    ts.ncon.push_back(ncon);
  }
}

void UECompTree::fill_pythia_towers(PHCompositeNode *topNode)
{
  auto *truth = findNode::getClass<PHG4TruthInfoContainer>(topNode, "G4TruthInfo");
  if (!truth)
  {
    warn_once("G4TruthInfo missing (embedded tower energy)");
    return;
  }
  const char *hitnodes[kNLayer] = {"G4HIT_CEMC", "G4HIT_HCALIN", "G4HIT_HCALOUT"};
  for (int l = 0; l < kNLayer; ++l)
  {
    auto *hits = findNode::getClass<PHG4HitContainer>(topNode, hitnodes[l]);
    if (!hits)
    {
      warn_once(std::string(hitnodes[l]) + " missing (embedded tower energy)");
      continue;
    }
    const auto &lg = m_layers[l];
    const int neta = lg.geom->get_etabins();
    const int nphi = lg.geom->get_phibins();
    std::vector<double> all(static_cast<size_t>(neta) * nphi, 0);
    std::vector<double> emb(static_cast<size_t>(neta) * nphi, 0);
    auto range = hits->getHits();
    for (auto it = range.first; it != range.second; ++it)
    {
      const PHG4Hit *hit = it->second;
      ++m_g4_nhits;
      const double x = hit->get_avg_x();
      const double y = hit->get_avg_y();
      const double z = hit->get_avg_z();
      const double r = std::hypot(x, y);
      if (r <= 0)
      {
        continue;
      }
      // the tower grids are defined from the origin; the EMCal hits go onto the IHCal grid (retowered)
      const int ieta = lg.geom->get_etabin(std::asinh(z / r));
      const int iphi = lg.geom->get_phibin(std::atan2(y, x));
      if (ieta < 0 || ieta >= neta || iphi < 0 || iphi >= nphi)
      {
        continue;
      }
      const float ly = hit->get_light_yield();
      const double w = (std::isfinite(ly) && ly > 0) ? ly : hit->get_edep();
      if (!std::isfinite(w) || w <= 0)
      {
        continue;
      }
      const int trk = hit->get_trkid();
      if (!truth->GetParticle(trk))
      {
        ++m_g4_nhits_noparticle;
      }
      const size_t cell = (static_cast<size_t>(ieta) * nphi) + iphi;
      all[cell] += w;
      if (truth->isEmbeded(trk) > 0)  // > 0: embedded signal; HIJING background is 0 or negative
      {
        emb[cell] += w;
      }
    }
    // calibrated tower energy on the same grid
    std::vector<float> ereco(all.size(), NAN);
    for (unsigned int ch = 0; ch < lg.towers->size(); ++ch)
    {
      const int ieta = lg.ch_ieta[ch];
      const int iphi = lg.ch_iphi[ch];
      if (ieta < 0 || ieta >= neta || iphi < 0 || iphi >= nphi)
      {
        continue;
      }
      auto *ti = lg.towers->get_tower_at_channel(ch);
      ereco[(static_cast<size_t>(ieta) * nphi) + iphi] = ti ? ti->get_energy() : NAN;
    }
    for (size_t cell = 0; cell < all.size(); ++cell)
    {
      if (emb[cell] <= 0 || emb[cell] < m_pythia_min_share * all[cell])
      {
        continue;
      }
      m_pt_layer.push_back(l);
      m_pt_ieta.push_back(static_cast<int>(cell / nphi));
      m_pt_iphi.push_back(static_cast<int>(cell % nphi));
      m_pt_g4_all.push_back(static_cast<float>(all[cell]));
      m_pt_g4_emb.push_back(static_cast<float>(emb[cell]));
      m_pt_e_reco.push_back(ereco[cell]);
      m_pt_e_emb.push_back(static_cast<float>(ereco[cell] * emb[cell] / all[cell]));
    }
  }
}

int UECompTree::process_event(PHCompositeNode *topNode)
{
  if (!m_geom_cached)
  {
    const int ret = cache_geometry(topNode);
    if (ret != Fun4AllReturnCodes::EVENT_OK)
    {
      return ret;
    }
  }
  reset_event();
  fill_event(topNode);
  for (auto &ss : m_seeds)
  {
    fill_seeds(topNode, ss);
  }
  for (auto &fs : m_flows)
  {
    fill_flow(topNode, fs);
  }
  for (auto &bs : m_bkgs)
  {
    fill_background(topNode, bs);
  }
  fill_iter_v2(topNode);
  for (auto &rs : m_rhos)
  {
    fill_rho(topNode, rs);
  }
  fill_truth(topNode);
  for (auto &ts : m_tjets)
  {
    fill_truth_jets(topNode, ts);
  }
  if (m_do_pythia_towers)
  {
    fill_pythia_towers(topNode);
  }
  m_tree->Fill();
  return Fun4AllReturnCodes::EVENT_OK;
}

int UECompTree::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  m_tree->Write();
  PHTFileServer::get().close();
  std::cout << Name() << ": wrote " << m_outputfile << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
