#include "CaloFlowReco.h"

#include "CaloFlow.h"
#include "CaloFlowv1.h"
#include "RhoUEProfile.h"

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <eventplaneinfo/Eventplaneinfo.h>
#include <eventplaneinfo/EventplaneinfoMap.h>

#include <ffaobjects/EventHeader.h>

#include <globalvertex/GlobalVertex.h>
#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/PHObject.h>
#include <phool/getClass.h>
#include <phool/phool.h>

#include <algorithm>
#include <cmath>
#include <iostream>
#include <set>
#include <utility>

namespace
{
  const char *layer_name(int layer)
  {
    static const char *names[CaloFlow::NLAYER] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
    return (layer >= 0 && layer < CaloFlow::NLAYER) ? names[layer] : "?";
  }

  // robust width of a sample: 1.4826 * median absolute deviation (sigma for a gaussian)
  double robust_sigma(std::vector<double> v)
  {
    if (v.empty())
    {
      return 0;
    }
    const size_t mid = v.size() / 2;
    std::nth_element(v.begin(), v.begin() + static_cast<long>(mid), v.end());
    const double median = v[mid];
    for (auto &x : v)
    {
      x = std::abs(x - median);
    }
    std::nth_element(v.begin(), v.begin() + static_cast<long>(mid), v.end());
    return 1.4826 * v[mid];
  }
}  // namespace

CaloFlowReco::CaloFlowReco(const std::string &name)
  : SubsysReco(name)
{
}

void CaloFlowReco::set_use_layer(int layer, bool use)
{
  if (layer >= 0 && layer < kNLayer)
  {
    m_layers[layer].use = use;
  }
}

void CaloFlowReco::add_exclusion_jets(const std::string &node, float pt_min, float abs_eta_max, int seed_itr)
{
  ExternalJets ext;
  ext.node = node;
  ext.pt_min = pt_min;
  ext.abs_eta_max = abs_eta_max;
  ext.seed_itr = seed_itr;
  m_external_jets.push_back(ext);
}

int CaloFlowReco::InitRun(PHCompositeNode *topNode)
{
  if (m_max_harmonic < 2 || m_max_harmonic > kMaxHarmonic)
  {
    std::cout << PHWHERE << Name() << ": max harmonic " << m_max_harmonic << " outside [2, " << kMaxHarmonic << "], using "
              << std::clamp(m_max_harmonic, 2, kMaxHarmonic) << std::endl;
    m_max_harmonic = std::clamp(m_max_harmonic, 2, kMaxHarmonic);
  }
  if (m_psi2_source < CaloFlow::PSI2_NONE || m_psi2_source > CaloFlow::PSI2_TRUTH)
  {
    std::cout << PHWHERE << Name() << ": invalid Psi2 source " << m_psi2_source << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (m_calo_psi2_layer < 0 || m_calo_psi2_layer >= CaloFlow::NLAYER)
  {
    std::cout << PHWHERE << Name() << ": invalid calorimeter Psi2 layer " << m_calo_psi2_layer << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if ((m_rejection & REJECT_EXTERNAL) && m_external_jets.empty())
  {
    std::cout << PHWHERE << Name() << ": external jet rejection requested but no jet container given (add_exclusion_jets)" << std::endl;
  }
  if (std::none_of(m_layers.begin(), m_layers.end(), [](const LayerData &l) { return l.use; }))
  {
    std::cout << PHWHERE << Name() << ": no calorimeter layer selected" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  auto &cemc = m_layers[CaloFlow::CEMC];
  cemc.tower_node = m_tower_prefix + (m_cemc_retowered ? "_CEMC_RETOWER" : "_CEMC");
  cemc.geom_node = m_cemc_retowered ? "TOWERGEOM_HCALIN" : "TOWERGEOM_CEMC";
  cemc.caloid = m_cemc_retowered ? RawTowerDefs::CalorimeterId::HCALIN : RawTowerDefs::CalorimeterId::CEMC;
  auto &ihcal = m_layers[CaloFlow::HCALIN];
  ihcal.tower_node = m_tower_prefix + "_HCALIN";
  ihcal.geom_node = "TOWERGEOM_HCALIN";
  ihcal.caloid = RawTowerDefs::CalorimeterId::HCALIN;
  auto &ohcal = m_layers[CaloFlow::HCALOUT];
  ohcal.tower_node = m_tower_prefix + "_HCALOUT";
  ohcal.geom_node = "TOWERGEOM_HCALOUT";
  ohcal.caloid = RawTowerDefs::CalorimeterId::HCALOUT;

  std::cout << Name() << ": output " << m_output_node << ", layers";
  for (int l = 0; l < kNLayer; ++l)
  {
    if (m_layers[l].use)
    {
      std::cout << " " << m_layers[l].tower_node;
    }
  }
  std::cout << ", Psi2 source " << m_psi2_source << ", harmonics 1-" << m_max_harmonic
            << ", rejection " << m_rejection << " (mask " << (m_mask_shape == CaloFlow::MASK_ETASTRIP ? "eta strip" : "cone")
            << " R = " << m_mask_radius << ")";
  if (m_rejection & REJECT_INTERNAL)
  {
    std::cout << ", internal seeds: window R = " << m_seed_radius << ", E_T > max(" << m_seed_et_min << " GeV, "
              << m_seed_nsigma << " sigma), up to " << m_max_iterations << " iterations";
  }
  if (m_rejection & REJECT_EXTERNAL)
  {
    for (const auto &ext : m_external_jets)
    {
      std::cout << ", external " << ext.node << " (pT > " << ext.pt_min << ", |eta| < " << ext.abs_eta_max;
      if (ext.seed_itr >= 0)
      {
        std::cout << ", SeedItr = " << ext.seed_itr;
      }
      std::cout << ")";
    }
  }
  std::cout << std::endl;

  return create_node(topNode);
}

int CaloFlowReco::create_node(PHCompositeNode *topNode)
{
  PHNodeIterator iter(topNode);
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << "DST Node missing, doing nothing." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  auto *bkgNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "JETBACKGROUND"));
  if (!bkgNode)
  {
    bkgNode = new PHCompositeNode("JETBACKGROUND");
    dstNode->addNode(bkgNode);
  }

  auto *flow = findNode::getClass<CaloFlow>(topNode, m_output_node);
  if (!flow)
  {
    flow = new CaloFlowv1();
    auto *node = new PHIODataNode<PHObject>(flow, m_output_node, "PHObject");
    bkgNode->addNode(node);
  }
  else
  {
    std::cout << PHWHERE << "::ERROR - " << m_output_node << " pre-exists, but should not" << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

float CaloFlowReco::delta_phi(float a, float b)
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

int CaloFlowReco::cache_geometry(PHCompositeNode *topNode)
{
  auto *geom_cemc = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_CEMC");
  auto *geom_ihcal = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALIN");
  auto *geom_ohcal = findNode::getClass<RawTowerGeomContainer>(topNode, "TOWERGEOM_HCALOUT");
  if (!geom_cemc || !geom_ihcal || !geom_ohcal)
  {
    std::cout << PHWHERE << Name() << ": missing TOWERGEOM_CEMC / _HCALIN / _HCALOUT" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }

  // layer radii for the vertex correction, as in DetermineTowerBackgroundv1 and TowerJetInput
  // (the retowered EMCal keeps the EMCal radius)
  const std::array<std::pair<RawTowerGeomContainer *, RawTowerDefs::CalorimeterId>, kNLayer> radius_src = {{
      {geom_cemc, RawTowerDefs::CalorimeterId::CEMC},
      {geom_ihcal, RawTowerDefs::CalorimeterId::HCALIN},
      {geom_ohcal, RawTowerDefs::CalorimeterId::HCALOUT},
  }};
  for (int l = 0; l < kNLayer; ++l)
  {
    auto *tg = radius_src[l].first->get_tower_geometry(RawTowerDefs::encode_towerid(radius_src[l].second, 0, 0));
    if (!tg)
    {
      std::cout << PHWHERE << Name() << ": no tower (0,0) in the geometry of layer " << layer_name(l) << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    m_layers[l].radius = static_cast<float>(tg->get_center_radius());
  }

  // seeding grid: IHCal binning
  m_grid_neta = geom_ihcal->get_etabins();
  m_grid_nphi = geom_ihcal->get_phibins();
  m_grid_eta.resize(m_grid_neta);
  m_grid_phi.resize(m_grid_nphi);
  for (int i = 0; i < m_grid_neta; ++i)
  {
    m_grid_eta[i] = static_cast<float>(geom_ihcal->get_etacenter(i));
  }
  for (int j = 0; j < m_grid_nphi; ++j)
  {
    m_grid_phi[j] = static_cast<float>(geom_ihcal->get_phicenter(j));
  }
  const int ncell = m_grid_neta * m_grid_nphi;
  m_grid_window.assign(ncell, {});
  m_grid_excess.assign(ncell, 0);
  m_grid_wsum.assign(ncell, 0);
  const float r2 = m_seed_radius * m_seed_radius;
  for (int c = 0; c < ncell; ++c)
  {
    const int i = c / m_grid_nphi;
    const int j = c % m_grid_nphi;
    for (int c2 = 0; c2 < ncell; ++c2)
    {
      const float deta = m_grid_eta[c2 / m_grid_nphi] - m_grid_eta[i];
      const float dphi = delta_phi(m_grid_phi[c2 % m_grid_nphi], m_grid_phi[j]);
      if ((deta * deta) + (dphi * dphi) < r2)
      {
        m_grid_window[c].push_back(c2);
      }
    }
  }

  for (auto &layer : m_layers)
  {
    if (!layer.use)
    {
      continue;
    }
    auto *towers = findNode::getClass<TowerInfoContainer>(topNode, layer.tower_node);
    auto *geom = findNode::getClass<RawTowerGeomContainer>(topNode, layer.geom_node);
    if (!towers || !geom)
    {
      std::cout << PHWHERE << Name() << ": missing " << layer.tower_node << " or " << layer.geom_node << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    const unsigned int nch = towers->size();
    layer.nring = geom->get_etabins();
    layer.ring.assign(nch, -1);
    layer.phi.assign(nch, 0);
    layer.grid_phi.assign(nch, -1);
    layer.ring_eta.assign(layer.nring, NAN);
    layer.ring_channels.assign(layer.nring, {});
    for (unsigned int ch = 0; ch < nch; ++ch)
    {
      const unsigned int key = towers->encode_key(ch);
      const int ieta = towers->getTowerEtaBin(key);
      const int iphi = towers->getTowerPhiBin(key);
      auto *tg = geom->get_tower_geometry(RawTowerDefs::encode_towerid(layer.caloid, ieta, iphi));
      if (!tg || ieta < 0 || ieta >= layer.nring)
      {
        continue;
      }
      layer.ring[ch] = ieta;
      layer.phi[ch] = static_cast<float>(std::atan2(tg->get_center_y(), tg->get_center_x()));
      layer.grid_phi[ch] = geom_ihcal->get_phibin(layer.phi[ch]);
      layer.ring_eta[ieta] = static_cast<float>(tg->get_eta());
      layer.ring_channels[ieta].push_back(static_cast<int>(ch));
    }
    layer.energy.assign(nch, 0);
    layer.good.assign(nch, 0);
    layer.masked.assign(nch, 0);
    layer.ring_eta_corr.assign(layer.nring, 0);
    layer.ring_grid_eta.assign(layer.nring, -1);
    layer.fits.assign(layer.nring, RingFit());
    layer.ue_model.assign(nch, 0);
    if (Verbosity() > 0)
    {
      std::cout << Name() << ": " << layer.tower_node << " has " << nch << " channels in " << layer.nring
                << " eta rings, radius " << layer.radius << " cm" << std::endl;
    }
  }

  m_geometry_cached = true;
  return Fun4AllReturnCodes::EVENT_OK;
}

float CaloFlowReco::get_vertex_z(PHCompositeNode *topNode) const
{
  // no vertex of the requested type: z = 0, as TowerJetInput does
  auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap");
  if (!vertexmap || vertexmap->empty())
  {
    return 0;
  }
  auto vertices = vertexmap->get_gvtxs_with_type({m_vertex_type});
  if (vertices.empty() || !vertices.front())
  {
    return 0;
  }
  const float z = vertices.front()->get_z();
  if (!std::isfinite(z) || std::abs(z) > 1e3)
  {
    return 0;
  }
  return z;
}

int CaloFlowReco::load_event(PHCompositeNode *topNode)
{
  m_vtxz = get_vertex_z(topNode);
  for (auto &layer : m_layers)
  {
    if (!layer.use)
    {
      continue;
    }
    auto *towers = findNode::getClass<TowerInfoContainer>(topNode, layer.tower_node);
    if (!towers || towers->size() != layer.energy.size())
    {
      std::cout << PHWHERE << Name() << ": " << layer.tower_node << " missing or changed size" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    const unsigned int nch = towers->size();
    for (unsigned int ch = 0; ch < nch; ++ch)
    {
      auto *ti = towers->get_tower_at_channel(ch);
      const float e = ti ? ti->get_energy() : 0;
      layer.energy[ch] = e;
      layer.good[ch] = (ti && ti->get_isGood() && layer.ring[ch] >= 0 && std::isfinite(e)) ? 1 : 0;
      layer.masked[ch] = 0;
    }
    for (int k = 0; k < layer.nring; ++k)
    {
      layer.ring_eta_corr[k] = RhoUEProfile::corrected_eta(layer.ring_eta[k], layer.radius, m_vtxz);
      // nearest grid eta bin (the grid is in vertex-corrected eta, so all layers line up)
      int best = -1;
      float best_d = 1e9;
      for (int i = 0; i < m_grid_neta; ++i)
      {
        const float d = std::abs(m_grid_eta[i] - layer.ring_eta_corr[k]);
        if (d < best_d)
        {
          best_d = d;
          best = i;
        }
      }
      layer.ring_grid_eta[k] = best;
    }
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

std::vector<CaloFlowReco::ExclRegion> CaloFlowReco::get_external_regions(PHCompositeNode *topNode)
{
  std::vector<ExclRegion> regions;
  if (!(m_rejection & REJECT_EXTERNAL))
  {
    return regions;
  }
  for (size_t i = 0; i < m_external_jets.size(); ++i)
  {
    const auto &ext = m_external_jets[i];
    auto *jets = findNode::getClass<JetContainer>(topNode, ext.node);
    if (!jets)
    {
      static std::set<std::string> warned;
      if (warned.insert(ext.node).second)
      {
        std::cout << PHWHERE << Name() << ": jet container " << ext.node << " not found, no exclusion from it (warning printed once)" << std::endl;
      }
      continue;
    }
    Jet::PROPERTY idx = Jet::PROPERTY::no_property;
    if (ext.seed_itr >= 0)
    {
      if (!jets->has_property(Jet::PROPERTY::prop_SeedItr))
      {
        static std::set<std::string> warned_prop;
        if (warned_prop.insert(ext.node).second)
        {
          std::cout << PHWHERE << Name() << ": " << ext.node << " has no prop_SeedItr, no exclusion from it (warning printed once)" << std::endl;
        }
        continue;
      }
      idx = jets->property_index(Jet::PROPERTY::prop_SeedItr);
    }
    for (auto *jet : *jets)
    {
      if (!jet || jet->get_pt() < ext.pt_min || std::abs(jet->get_eta()) > ext.abs_eta_max)
      {
        continue;
      }
      if (ext.seed_itr >= 0 && std::lround(jet->get_property(idx)) != ext.seed_itr)
      {
        continue;
      }
      ExclRegion r;
      r.eta = jet->get_eta();
      r.phi = jet->get_phi();
      r.et = jet->get_pt();
      r.sig = 0;
      r.source = static_cast<int>(i) + 1;
      regions.push_back(r);
    }
  }
  return regions;
}

void CaloFlowReco::apply_masks(const std::vector<ExclRegion> &regions)
{
  const float r2 = m_mask_radius * m_mask_radius;
  for (auto &layer : m_layers)
  {
    if (!layer.use)
    {
      continue;
    }
    std::fill(layer.masked.begin(), layer.masked.end(), 0);
    if (regions.empty())
    {
      continue;
    }
    for (int k = 0; k < layer.nring; ++k)
    {
      const float eta = layer.ring_eta_corr[k];
      for (const int ch : layer.ring_channels[k])
      {
        for (const auto &r : regions)
        {
          const float deta = eta - r.eta;
          bool inside = false;
          if (m_mask_shape == CaloFlow::MASK_ETASTRIP)
          {
            inside = std::abs(deta) < m_mask_radius;
          }
          else
          {
            const float dphi = delta_phi(layer.phi[ch], r.phi);
            inside = (deta * deta) + (dphi * dphi) < r2;
          }
          if (inside)
          {
            layer.masked[ch] = 1;
            break;
          }
        }
      }
    }
  }
}

bool CaloFlowReco::invert(std::array<std::array<double, kMaxPar>, kMaxPar> &m, int n)
{
  // Gauss-Jordan with partial pivoting; m is replaced by its inverse
  std::array<std::array<double, kMaxPar>, kMaxPar> inv{};
  for (int i = 0; i < n; ++i)
  {
    inv[i][i] = 1;
  }
  for (int col = 0; col < n; ++col)
  {
    int piv = col;
    for (int r = col + 1; r < n; ++r)
    {
      if (std::abs(m[r][col]) > std::abs(m[piv][col]))
      {
        piv = r;
      }
    }
    if (std::abs(m[piv][col]) < 1e-9)
    {
      return false;
    }
    std::swap(m[piv], m[col]);
    std::swap(inv[piv], inv[col]);
    const double p = m[col][col];
    for (int k = 0; k < n; ++k)
    {
      m[col][k] /= p;
      inv[col][k] /= p;
    }
    for (int r = 0; r < n; ++r)
    {
      if (r == col || m[r][col] == 0)
      {
        continue;
      }
      const double f = m[r][col];
      for (int k = 0; k < n; ++k)
      {
        m[r][k] -= f * m[col][k];
        inv[r][k] -= f * inv[col][k];
      }
    }
  }
  m = inv;
  return true;
}

bool CaloFlowReco::fit_ring(const LayerData &layer, int iring, RingFit &fit) const
{
  fit = RingFit();
  const auto &channels = layer.ring_channels[iring];
  const int npar = (2 * m_max_harmonic) + 1;

  // fallback constant (used only by the seeding UE model when the fit is not possible):
  // mean of all good towers of the ring, masked or not
  double sum_all = 0;
  int n_all = 0;
  for (const int ch : channels)
  {
    if (layer.good[ch])
    {
      sum_all += layer.energy[ch];
      ++n_all;
    }
  }
  fit.a = n_all > 0 ? sum_all / n_all : 0;

  std::vector<int> used;
  used.reserve(channels.size());
  for (const int ch : channels)
  {
    if (layer.good[ch] && !layer.masked[ch])
    {
      used.push_back(ch);
    }
  }
  fit.nused = static_cast<int>(used.size());
  const double nmin = std::ceil(m_min_ring_fraction * static_cast<double>(channels.size()));
  if (channels.empty() || fit.nused < nmin || fit.nused <= npar)
  {
    return false;
  }

  // normal equations for E = a + sum_n (c_n cos n phi + s_n sin n phi)
  std::array<std::array<double, kMaxPar>, kMaxPar> ata{};
  std::array<double, kMaxPar> atb{};
  std::array<double, kMaxPar> f{};
  auto basis = [&](float phi)
  {
    f[0] = 1;
    for (int n = 1; n <= m_max_harmonic; ++n)
    {
      f[(2 * n) - 1] = std::cos(n * phi);
      f[2 * n] = std::sin(n * phi);
    }
  };
  for (const int ch : used)
  {
    basis(layer.phi[ch]);
    const double e = layer.energy[ch];
    for (int i = 0; i < npar; ++i)
    {
      atb[i] += f[i] * e;
      for (int j = i; j < npar; ++j)
      {
        ata[i][j] += f[i] * f[j];
      }
    }
  }
  for (int i = 0; i < npar; ++i)
  {
    for (int j = 0; j < i; ++j)
    {
      ata[i][j] = ata[j][i];
    }
  }
  if (!invert(ata, npar))
  {
    return false;
  }
  std::array<double, kMaxPar> x{};
  for (int i = 0; i < npar; ++i)
  {
    for (int j = 0; j < npar; ++j)
    {
      x[i] += ata[i][j] * atb[j];
    }
  }
  double rss = 0;
  for (const int ch : used)
  {
    basis(layer.phi[ch]);
    double model = 0;
    for (int i = 0; i < npar; ++i)
    {
      model += f[i] * x[i];
    }
    rss += (layer.energy[ch] - model) * (layer.energy[ch] - model);
  }
  const double s2 = rss / (fit.nused - npar);

  fit.ok = true;
  fit.a = x[0];
  for (int n = 1; n <= m_max_harmonic; ++n)
  {
    fit.c[n] = x[(2 * n) - 1];
    fit.s[n] = x[2 * n];
  }
  fit.var_c2 = s2 * ata[3][3];
  fit.var_s2 = s2 * ata[4][4];
  return true;
}

void CaloFlowReco::fit_layers()
{
  for (auto &layer : m_layers)
  {
    if (!layer.use)
    {
      continue;
    }
    for (int k = 0; k < layer.nring; ++k)
    {
      fit_ring(layer, k, layer.fits[k]);
    }
  }
}

void CaloFlowReco::sum_slots(AllSums &sums) const
{
  for (auto &slot : sums)
  {
    slot.fill(SlotSums());
  }
  for (int l = 0; l < kNLayer; ++l)
  {
    const auto &layer = m_layers[l];
    if (!layer.use)
    {
      continue;
    }
    for (int k = 0; k < layer.nring; ++k)
    {
      const auto &fit = layer.fits[k];
      if (!fit.ok)
      {
        continue;
      }
      // integrals of the fitted ring over its full azimuth: sum E = N a,
      // sum E cos n phi = N c_n / 2, sum E sin n phi = N s_n / 2
      const double nphi = static_cast<double>(layer.ring_channels[k].size());
      const double w = m_et_weighting ? 1.0 / std::cosh(layer.ring_eta_corr[k]) : 1.0;
      const int half = (k < layer.nring / 2) ? CaloFlow::SOUTH : CaloFlow::NORTH;
      for (const int slot : {l, static_cast<int>(CaloFlow::ALL)})
      {
        for (const int region : {static_cast<int>(CaloFlow::FULL), half})
        {
          auto &s = sums[slot][region];
          s.d += w * nphi * fit.a;
          for (int n = 1; n <= m_max_harmonic; ++n)
          {
            s.x[n] += w * nphi * fit.c[n] / 2;
            s.y[n] += w * nphi * fit.s[n] / 2;
          }
          s.var_x2 += w * w * (nphi / 2) * (nphi / 2) * fit.var_c2;
          s.var_y2 += w * w * (nphi / 2) * (nphi / 2) * fit.var_s2;
          s.ntowers += fit.nused;
          s.nrings += 1;
        }
      }
    }
  }
}

std::vector<CaloFlowReco::ExclRegion> CaloFlowReco::find_internal_regions(const SlotSums &all)
{
  // modulation of the UE model: harmonics of ALL, dropped if unphysical (e.g. an almost
  // empty event, where the normalization is tiny)
  std::array<double, kMaxHarmonic + 1> qx{};
  std::array<double, kMaxHarmonic + 1> qy{};
  if (all.valid())
  {
    for (int n = 1; n <= m_max_harmonic; ++n)
    {
      qx[n] = all.x[n] / all.d;
      qy[n] = all.y[n] / all.d;
      if (std::hypot(qx[n], qy[n]) > 0.5)
      {
        qx[n] = 0;
        qy[n] = 0;
      }
    }
  }

  // UE-subtracted E_T per grid cell, all layers
  std::fill(m_grid_excess.begin(), m_grid_excess.end(), 0);
  for (auto &layer : m_layers)
  {
    if (!layer.use)
    {
      continue;
    }
    for (int k = 0; k < layer.nring; ++k)
    {
      const int ieta = layer.ring_grid_eta[k];
      if (ieta < 0)
      {
        continue;
      }
      const double a = layer.fits[k].a;
      const double inv_cosh = 1.0 / std::cosh(layer.ring_eta_corr[k]);
      for (const int ch : layer.ring_channels[k])
      {
        if (!layer.good[ch] || layer.grid_phi[ch] < 0)
        {
          continue;
        }
        const float phi = layer.phi[ch];
        double mod = 1;
        for (int n = 1; n <= m_max_harmonic; ++n)
        {
          mod += 2 * ((qx[n] * std::cos(n * phi)) + (qy[n] * std::sin(n * phi)));
        }
        const double ue = a * std::max(mod, 0.0);
        layer.ue_model[ch] = static_cast<float>(ue);
        m_grid_excess[(ieta * m_grid_nphi) + layer.grid_phi[ch]] += (layer.energy[ch] - ue) * inv_cosh;
      }
    }
  }

  const int ncell = m_grid_neta * m_grid_nphi;
  for (int c = 0; c < ncell; ++c)
  {
    double w = 0;
    for (const int c2 : m_grid_window[c])
    {
      w += m_grid_excess[c2];
    }
    m_grid_wsum[c] = w;
  }

  // fluctuation width of the window sums, per eta ring of the grid
  std::vector<double> sigma(m_grid_neta, 0);
  for (int i = 0; i < m_grid_neta; ++i)
  {
    std::vector<double> v(m_grid_wsum.begin() + (static_cast<long>(i) * m_grid_nphi),
                          m_grid_wsum.begin() + (static_cast<long>(i + 1) * m_grid_nphi));
    sigma[i] = robust_sigma(v);
  }

  std::vector<ExclRegion> regions;
  for (int c = 0; c < ncell; ++c)
  {
    const int i = c / m_grid_nphi;
    const double w = m_grid_wsum[c];
    const double threshold = std::max(static_cast<double>(m_seed_et_min), m_seed_nsigma * sigma[i]);
    if (w <= threshold)
    {
      continue;
    }
    // local maximum within the window; ties go to the lower cell index
    bool is_max = true;
    for (const int c2 : m_grid_window[c])
    {
      if (c2 == c)
      {
        continue;
      }
      if (m_grid_wsum[c2] > w || (m_grid_wsum[c2] == w && c2 < c))
      {
        is_max = false;
        break;
      }
    }
    if (!is_max)
    {
      continue;
    }
    // position: excess-weighted centroid of the window's positive cells
    const float eta0 = m_grid_eta[i];
    const float phi0 = m_grid_phi[c % m_grid_nphi];
    double sw = 0;
    double seta = 0;
    double sphi = 0;
    for (const int c2 : m_grid_window[c])
    {
      const double e = m_grid_excess[c2];
      if (e <= 0)
      {
        continue;
      }
      sw += e;
      seta += e * (m_grid_eta[c2 / m_grid_nphi] - eta0);
      sphi += e * delta_phi(m_grid_phi[c2 % m_grid_nphi], phi0);
    }
    ExclRegion r;
    r.eta = eta0 + (sw > 0 ? static_cast<float>(seta / sw) : 0.F);
    r.phi = delta_phi(phi0 + (sw > 0 ? static_cast<float>(sphi / sw) : 0.F), 0);
    r.et = static_cast<float>(w);
    r.sig = sigma[i] > 0 ? static_cast<float>(w / sigma[i]) : 0.F;
    r.source = CaloFlow::EXCL_INTERNAL;
    r.cell = c;
    if (m_store_detail)
    {
      // the towers of every layer whose grid cell lies in this region's seed window
      std::vector<char> inwin(ncell, 0);
      for (const int c2 : m_grid_window[c])
      {
        inwin[c2] = 1;
      }
      for (int l = 0; l < kNLayer; ++l)
      {
        const auto &layer = m_layers[l];
        if (!layer.use)
        {
          continue;
        }
        for (int k = 0; k < layer.nring; ++k)
        {
          const int ieta = layer.ring_grid_eta[k];
          if (ieta < 0)
          {
            continue;
          }
          for (const int ch : layer.ring_channels[k])
          {
            if (!layer.good[ch] || layer.grid_phi[ch] < 0 || !inwin[(ieta * m_grid_nphi) + layer.grid_phi[ch]])
            {
              continue;
            }
            r.towers.push_back({l, ch, layer.energy[ch], layer.ue_model[ch]});
          }
        }
      }
    }
    regions.push_back(r);
  }
  return regions;
}

bool CaloFlowReco::get_psi2(PHCompositeNode *topNode, const AllSums &sums, float &psi2) const
{
  psi2 = NAN;
  if (m_psi2_source == CaloFlow::PSI2_TRUTH)
  {
    auto *header = findNode::getClass<EventHeader>(topNode, m_eventheader_node);
    if (!header)
    {
      static bool once = true;
      if (once)
      {
        once = false;
        std::cout << PHWHERE << Name() << ": " << m_eventheader_node << " missing, no truth Psi2 (printed once)" << std::endl;
      }
      return false;
    }
    psi2 = header->get_FlowPsiN(2);
  }
  else if (m_psi2_source == CaloFlow::PSI2_SEPD)
  {
    auto *epmap = findNode::getClass<EventplaneinfoMap>(topNode, m_eventplane_node);
    if (!epmap)
    {
      static bool once = true;
      if (once)
      {
        once = false;
        std::cout << PHWHERE << Name() << ": " << m_eventplane_node << " missing, no sEPD Psi2 (printed once)" << std::endl;
      }
      return false;
    }
    if (epmap->empty())
    {
      return false;
    }
    auto *ep = epmap->get(EventplaneinfoMap::sEPDNS);
    if (!ep)
    {
      return false;
    }
    psi2 = static_cast<float>(ep->get_shifted_psi(2));
  }
  else if (m_psi2_source == CaloFlow::PSI2_CALO)
  {
    const auto &s = sums[m_calo_psi2_layer][CaloFlow::FULL];
    if (!s.valid())
    {
      return false;
    }
    psi2 = static_cast<float>(0.5 * std::atan2(s.y[2], s.x[2]));
  }
  else
  {
    return false;
  }
  return std::isfinite(psi2);
}

int CaloFlowReco::process_event(PHCompositeNode *topNode)
{
  if (!m_geometry_cached)
  {
    const int ret = cache_geometry(topNode);
    if (ret != Fun4AllReturnCodes::EVENT_OK)
    {
      return ret;
    }
  }
  auto *flow = findNode::getClass<CaloFlow>(topNode, m_output_node);
  if (!flow)
  {
    std::cout << PHWHERE << Name() << ": output node " << m_output_node << " missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  flow->Reset();

  const int ret = load_event(topNode);
  if (ret != Fun4AllReturnCodes::EVENT_OK)
  {
    return ret;
  }

  const std::vector<ExclRegion> external = get_external_regions(topNode);
  std::vector<ExclRegion> internal;
  AllSums sums{};
  int niter = 0;
  bool converged = !(m_rejection & REJECT_INTERNAL);
  for (;;)
  {
    std::vector<ExclRegion> regions = external;
    regions.insert(regions.end(), internal.begin(), internal.end());
    apply_masks(regions);
    fit_layers();
    sum_slots(sums);
    if (converged || niter >= m_max_iterations)
    {
      break;
    }
    // regions only accumulate: a candidate is new if it is farther than the seed radius from
    // every region already excluded (the same object moves by up to a cell as the UE is
    // refitted). Letting regions drop out again made borderline UE fluctuations in central
    // events flip in and out forever.
    const std::vector<ExclRegion> found = find_internal_regions(sums[CaloFlow::ALL][CaloFlow::FULL]);
    ++niter;
    int nadded = 0;
    const size_t nold = internal.size();
    for (const auto &cand : found)
    {
      bool known = false;
      for (size_t i = 0; i < nold && !known; ++i)
      {
        const float deta = cand.eta - internal[i].eta;
        const float dphi = delta_phi(cand.phi, internal[i].phi);
        known = (deta * deta) + (dphi * dphi) < m_seed_radius * m_seed_radius;
      }
      if (!known)
      {
        internal.push_back(cand);
        ++nadded;
      }
    }
    converged = (nadded == 0);
    if (Verbosity() > 1)
    {
      std::cout << Name() << ": iteration " << niter << ", " << found.size() << " candidates, " << nadded
                << " new, " << internal.size() << " internal regions" << (converged ? " (converged)" : "") << std::endl;
    }
    if (converged)
    {
      break;  // the last fit used exactly the masks built from `internal`
    }
  }

  float psi2 = NAN;
  const bool have_plane = get_psi2(topNode, sums, psi2);
  // ALL must be measured, and physical: E(phi) = a (1 + 2 q2 cos 2(phi - Psi)) >= 0 needs |q2| <= 0.5.
  // Larger values happen in nearly empty events, where the normalization is not significant.
  const auto &all_full = sums[CaloFlow::ALL][CaloFlow::FULL];
  const bool have_all = all_full.valid() && std::hypot(all_full.x[2], all_full.y[2]) <= 0.5 * all_full.d;

  flow->set_psi2_source(m_psi2_source);
  flow->set_psi2(have_plane ? psi2 : NAN);
  flow->set_flow_failure_flag(!(have_plane && have_all));
  flow->set_mask(m_mask_shape, m_mask_radius);
  flow->set_nIterations(niter);
  flow->set_converged(converged);
  for (const std::vector<ExclRegion> *list : {&external, static_cast<const std::vector<ExclRegion> *>(&internal)})
  {
    for (const auto &r : *list)
    {
      const int iregion = static_cast<int>(flow->get_nExclusions());
      flow->add_exclusion(r.eta, r.phi, r.et, r.sig, r.source);
      if (m_store_detail)
      {
        for (const auto &t : r.towers)
        {
          flow->add_region_tower(iregion, t.layer, t.channel, t.e, t.ue);
        }
      }
    }
  }
  if (m_store_detail)
  {
    for (int l = 0; l < kNLayer; ++l)
    {
      const auto &layer = m_layers[l];
      if (!layer.use)
      {
        continue;
      }
      for (int k = 0; k < layer.nring; ++k)
      {
        const auto &fit = layer.fits[k];
        flow->add_ring(l, k, layer.ring_eta_corr[k], static_cast<float>(fit.a), fit.nused, fit.ok);
      }
    }
    for (int slot = 0; slot < CaloFlow::NLAYER; ++slot)
    {
      const auto &full = sums[slot][CaloFlow::FULL];
      if (!full.valid())
      {
        continue;
      }
      for (int n = 1; n <= std::min(m_max_harmonic, static_cast<int>(CaloFlow::kMaxQn)); ++n)
      {
        flow->set_qn(slot, n, static_cast<float>(full.x[n] / full.d), static_cast<float>(full.y[n] / full.d));
      }
    }
  }

  std::array<int, CaloFlow::NLAYER> nmasked{};
  for (int l = 0; l < kNLayer; ++l)
  {
    const auto &layer = m_layers[l];
    if (!layer.use)
    {
      continue;
    }
    for (size_t ch = 0; ch < layer.good.size(); ++ch)
    {
      if (layer.good[ch] && layer.masked[ch])
      {
        ++nmasked[l];
        ++nmasked[CaloFlow::ALL];
      }
    }
  }

  for (int slot = 0; slot < CaloFlow::NLAYER; ++slot)
  {
    const auto &full = sums[slot][CaloFlow::FULL];
    for (int region = 0; region < CaloFlow::NREGION; ++region)
    {
      const auto &s = sums[slot][region];
      if (s.valid())
      {
        flow->set_q2(slot, region, static_cast<float>(s.x[2] / s.d), static_cast<float>(s.y[2] / s.d));
      }
    }
    flow->set_sumE(slot, static_cast<float>(full.d));
    flow->set_nTowers(slot, full.ntowers);
    flow->set_nTowersMasked(slot, nmasked[slot]);
    flow->set_nRings(slot, full.nrings);
    if (full.valid())
    {
      flow->set_q2_error(slot, static_cast<float>(std::sqrt(0.5 * (full.var_x2 + full.var_y2)) / full.d));
    }
    float v2 = 0;
    if (have_plane && have_all && full.valid())
    {
      v2 = static_cast<float>(((full.x[2] * std::cos(2.0 * psi2)) + (full.y[2] * std::sin(2.0 * psi2))) / full.d);
    }
    flow->set_v2(slot, v2);
  }

  if (Verbosity() > 0)
  {
    std::cout << Name() << ": zvtx = " << m_vtxz << std::endl;
    flow->identify();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}
