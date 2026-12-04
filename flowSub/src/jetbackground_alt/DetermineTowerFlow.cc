#include "DetermineTowerFlow.h"

#include "TowerBackground.h"
#include "TowerFlowQn.h"
#include "TowerFlowQnv1.h"

#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <eventplaneinfo/Eventplaneinfo.h>
#include <eventplaneinfo/EventplaneinfoMap.h>

#include <globalvertex/GlobalVertexMap.h>

#include <jetbase/Jet.h>
#include <jetbase/JetContainer.h>

#include <fun4all/Fun4AllReturnCodes.h>

#include <phool/PHCompositeNode.h>
#include <phool/PHIODataNode.h>
#include <phool/PHNodeIterator.h>
#include <phool/getClass.h>
#include <phool/phool.h>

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
  // Gauss-Jordan solve of m x = v (n x n), false if singular
  bool solve(std::vector<double> &m, std::vector<double> &v, int n)
  {
    for (int c = 0; c < n; ++c)
    {
      int p = c;
      for (int r = c + 1; r < n; ++r)
      {
        if (std::abs(m[(r * n) + c]) > std::abs(m[(p * n) + c]))
        {
          p = r;
        }
      }
      if (std::abs(m[(p * n) + c]) < 1e-12)
      {
        return false;
      }
      if (p != c)
      {
        for (int k = 0; k < n; ++k)
        {
          std::swap(m[(c * n) + k], m[(p * n) + k]);
        }
        std::swap(v[c], v[p]);
      }
      const double d = m[(c * n) + c];
      for (int k = 0; k < n; ++k)
      {
        m[(c * n) + k] /= d;
      }
      v[c] /= d;
      for (int r = 0; r < n; ++r)
      {
        if (r == c)
        {
          continue;
        }
        const double f = m[(r * n) + c];
        if (f == 0)
        {
          continue;
        }
        for (int k = 0; k < n; ++k)
        {
          m[(r * n) + k] -= f * m[(c * n) + k];
        }
        v[r] -= f * v[c];
      }
    }
    return true;
  }
}  // namespace

DetermineTowerFlow::DetermineTowerFlow(const std::string &name)
  : SubsysReco(name)
{
}

void DetermineTowerFlow::add_exclusion_jets(const std::string &node, const float pt_min, const float abs_eta_max, const int seed_itr)
{
  m_excl_jets.push_back({node, pt_min, abs_eta_max, seed_itr});
}

void DetermineTowerFlow::add_psi_jets(const std::string &node, const int seed_itr, const float pt_min)
{
  m_psi_jets = {node, pt_min, 10, seed_itr};
}

int DetermineTowerFlow::InitRun(PHCompositeNode *topNode)
{
  m_nh = std::clamp(m_nh, 1, TowerFlowQn::kMaxHarmonic);
  PHNodeIterator iter(topNode);
  auto *dstNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "DST"));
  if (!dstNode)
  {
    std::cout << PHWHERE << " DST node missing, doing nothing." << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  auto *bkgNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "JETBACKGROUND"));
  if (!bkgNode)
  {
    bkgNode = new PHCompositeNode("JETBACKGROUND");
    dstNode->addNode(bkgNode);
  }
  if (!findNode::getClass<TowerFlowQn>(topNode, m_output_node))
  {
    bkgNode->addNode(new PHIODataNode<PHObject>(new TowerFlowQnv1(), m_output_node, "PHObject"));
  }
  if ((m_exclusion & EXCL_JETS) && m_excl_jets.empty())
  {
    std::cout << PHWHERE << " exclusion by jets requested but no jet node added (add_exclusion_jets)" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (m_psi_source == TowerFlowQn::PSI_SEEDS && m_psi_jets.node.empty())
  {
    std::cout << PHWHERE << " PSI_SEEDS requested but no seed-jet node set (add_psi_jets)" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (Verbosity() > 0)
  {
    std::cout << Name() << "::InitRun - towers " << m_tower_node << ", harmonics 1-" << m_nh << ", exclusion mode " << m_exclusion
              << " (seeds > " << m_seed_et << " GeV, window " << m_seed_window << ", mask R = " << m_mask_r << ", " << m_iterations
              << " iteration(s)";
    for (const auto &j : m_excl_jets)
    {
      std::cout << "; jets " << j.node << " pT > " << j.pt_min << (j.seed_itr >= 0 ? " SeedItr == " + std::to_string(j.seed_itr) : "");
    }
    std::cout << "), psi source " << m_psi_source << " -> " << m_output_node
              << (m_background_node.empty() ? "" : ", v2 / Psi2 -> " + m_background_node) << std::endl;
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerFlow::cache_geometry(PHCompositeNode *topNode)
{
  auto *geom = findNode::getClass<RawTowerGeomContainer>(topNode, m_geom_node);
  auto *towers = findNode::getClass<TowerInfoContainer>(topNode, m_tower_node);
  if (!geom || !towers)
  {
    std::cout << PHWHERE << " " << m_geom_node << " or " << m_tower_node << " missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  auto *tg0 = geom->get_tower_geometry(RawTowerDefs::encode_towerid(m_caloid, 0, 0));
  m_radius = tg0 ? static_cast<float>(tg0->get_center_radius()) : 0;
  m_neta = geom->get_etabins();
  m_nphi = geom->get_phibins();
  const unsigned int nch = towers->size();
  m_ieta.assign(nch, -1);
  m_iphi.assign(nch, -1);
  m_phi.assign(nch, NAN);
  m_rings.assign(m_neta, {});
  std::vector<double> ring_eta(m_neta, 0);
  std::vector<int> ring_n(m_neta, 0);
  for (unsigned int ch = 0; ch < nch; ++ch)
  {
    const unsigned int key = towers->encode_key(ch);
    const int ie = towers->getTowerEtaBin(key);
    const int ip = towers->getTowerPhiBin(key);
    auto *tg = geom->get_tower_geometry(RawTowerDefs::encode_towerid(m_caloid, ie, ip));
    if (!tg || ie < 0 || ie >= m_neta || ip < 0 || ip >= m_nphi)
    {
      continue;
    }
    m_ieta[ch] = ie;
    m_iphi[ch] = ip;
    m_phi[ch] = static_cast<float>(tg->get_phi());
    m_rings[ie].push_back(static_cast<int>(ch));
    ring_eta[ie] += tg->get_eta();
    ring_n[ie] += 1;
  }
  m_eta0.assign(m_neta, NAN);
  for (int ie = 0; ie < m_neta; ++ie)
  {
    m_eta0[ie] = ring_n[ie] > 0 ? static_cast<float>(ring_eta[ie] / ring_n[ie]) : NAN;
  }
  m_etac = m_eta0;
  m_icosh.assign(m_neta, NAN);

  // seed window: the channels within m_seed_window of each tower (grid spacing from the ring etas)
  const float deta = (m_eta0[m_neta - 1] - m_eta0[0]) / static_cast<float>(m_neta - 1);
  const float dphi = 2 * M_PI / m_nphi;
  std::vector<std::pair<int, int>> offsets;
  const int me = static_cast<int>(m_seed_window / deta) + 1;
  const int mp = static_cast<int>(m_seed_window / dphi) + 1;
  for (int de = -me; de <= me; ++de)
  {
    for (int dp = -mp; dp <= mp; ++dp)
    {
      if (((de * deta) * (de * deta)) + ((dp * dphi) * (dp * dphi)) < m_seed_window * m_seed_window)
      {
        offsets.emplace_back(de, dp);
      }
    }
  }
  std::vector<int> chan(static_cast<size_t>(m_neta) * m_nphi, -1);
  for (unsigned int ch = 0; ch < nch; ++ch)
  {
    if (m_ieta[ch] >= 0)
    {
      chan[(m_ieta[ch] * m_nphi) + m_iphi[ch]] = static_cast<int>(ch);
    }
  }
  m_window_nb.assign(nch, {});
  for (unsigned int ch = 0; ch < nch; ++ch)
  {
    if (m_ieta[ch] < 0)
    {
      continue;
    }
    for (const auto &[de, dp] : offsets)
    {
      const int ie = m_ieta[ch] + de;
      if (ie < 0 || ie >= m_neta)
      {
        continue;
      }
      const int ip = (((m_iphi[ch] + dp) % m_nphi) + m_nphi) % m_nphi;
      const int c2 = chan[(ie * m_nphi) + ip];
      if (c2 >= 0)
      {
        m_window_nb[ch].push_back(c2);
      }
    }
  }
  if (Verbosity() > 0)
  {
    std::cout << Name() << ": " << m_tower_node << " " << m_neta << " x " << m_nphi << ", radius " << m_radius << " cm, seed window "
              << offsets.size() << " towers" << std::endl;
  }
  m_geom_cached = true;
  return Fun4AllReturnCodes::EVENT_OK;
}

void DetermineTowerFlow::fill_event_geometry(const float zvtx)
{
  for (int ie = 0; ie < m_neta; ++ie)
  {
    const float e = m_eta0[ie];
    const float c = std::isfinite(e) ? static_cast<float>(std::asinh(((std::sinh(e) * m_radius) - zvtx) / m_radius)) : NAN;
    m_etac[ie] = c;
    m_icosh[ie] = std::isfinite(c) ? 1.F / std::cosh(c) : NAN;
  }
}

DetermineTowerFlow::QN DetermineTowerFlow::ring_fit(const std::vector<float> &e, const std::vector<unsigned char> &mask,
                                                    std::vector<double> *ring_a, int *nrings, double *sumE) const
{
  const int np = (2 * m_nh) + 1;
  if (ring_a)
  {
    ring_a->assign(m_neta, NAN);
  }
  int nfit = 0;
  double d = 0;
  QN x(m_nh + 1, cplx(0, 0));
  std::vector<double> m(static_cast<size_t>(np) * np);
  std::vector<double> v(np);
  std::vector<double> f(np);
  for (int ie = 0; ie < m_neta; ++ie)
  {
    const auto &ring = m_rings[ie];
    if (ring.empty())
    {
      continue;
    }
    std::fill(m.begin(), m.end(), 0);
    std::fill(v.begin(), v.end(), 0);
    int nused = 0;
    for (const int ch : ring)
    {
      if (!std::isfinite(e[ch]) || mask[ch])
      {
        continue;
      }
      ++nused;
      const double ph = m_phi[ch];
      f[0] = 1;
      for (int n = 1; n <= m_nh; ++n)
      {
        f[(2 * n) - 1] = std::cos(n * ph);
        f[2 * n] = std::sin(n * ph);
      }
      for (int a = 0; a < np; ++a)
      {
        v[a] += f[a] * e[ch];
        for (int b = a; b < np; ++b)
        {
          m[(a * np) + b] += f[a] * f[b];
        }
      }
    }
    if (nused < static_cast<int>(m_min_ring_fraction * static_cast<float>(ring.size())))
    {
      continue;
    }
    for (int a = 0; a < np; ++a)
    {
      for (int b = 0; b < a; ++b)
      {
        m[(a * np) + b] = m[(b * np) + a];
      }
    }
    if (!solve(m, v, np))
    {
      continue;
    }
    ++nfit;
    const double nphi = static_cast<double>(ring.size());
    d += nphi * v[0];
    for (int n = 1; n <= m_nh; ++n)
    {
      x[n] += cplx(nphi * v[(2 * n) - 1] / 2, nphi * v[2 * n] / 2);
    }
    if (ring_a)
    {
      (*ring_a)[ie] = v[0];
    }
  }
  QN q(m_nh + 1, cplx(0, 0));
  for (int n = 1; n <= m_nh; ++n)
  {
    q[n] = d != 0 ? x[n] / d : cplx(0, 0);
    if (!std::isfinite(q[n].real()) || !std::isfinite(q[n].imag()) || std::abs(q[n]) > m_max_q)
    {
      q[n] = cplx(0, 0);
    }
  }
  if (nrings)
  {
    *nrings = nfit;
  }
  if (sumE)
  {
    *sumE = d;  // sum over the fitted rings of N_k a_k = the acceptance-corrected energy
  }
  return q;
}

// GCC 14 reports a false free-nonheap-object on the local vectors when inlining their destructors here
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfree-nonheap-object"
std::vector<std::pair<float, float>> DetermineTowerFlow::find_seeds(const std::vector<float> &e, const std::vector<double> &ring_a, const QN &q) const
{
  std::vector<float> ex(e.size(), 0);  // UE-subtracted E_T per tower
  for (size_t ch = 0; ch < e.size(); ++ch)
  {
    const int ie = m_ieta[ch];
    if (ie < 0 || !std::isfinite(e[ch]) || !std::isfinite(ring_a[ie]))
    {
      continue;
    }
    double mod = 1;
    for (int n = 1; n <= m_nh; ++n)
    {
      mod += 2 * (q[n] * std::polar(1.0, -n * static_cast<double>(m_phi[ch]))).real();
    }
    ex[ch] = static_cast<float>((e[ch] - (ring_a[ie] * std::max(mod, 0.0))) * m_icosh[ie]);
  }
  std::vector<float> w(e.size(), 0);
  for (size_t ch = 0; ch < e.size(); ++ch)
  {
    double s = 0;
    for (const int c2 : m_window_nb[ch])
    {
      s += ex[c2];
    }
    w[ch] = static_cast<float>(s);
  }
  std::vector<std::pair<float, float>> seeds;
  for (size_t ch = 0; ch < e.size(); ++ch)
  {
    if (w[ch] <= m_seed_et || !std::isfinite(e[ch]))
    {
      continue;
    }
    bool ismax = true;
    for (const int c2 : m_window_nb[ch])
    {
      if (c2 != static_cast<int>(ch) && w[c2] >= w[ch])
      {
        ismax = false;
        break;
      }
    }
    if (ismax)
    {
      seeds.emplace_back(m_etac[m_ieta[ch]], m_phi[ch]);
    }
  }
  return seeds;
}
#pragma GCC diagnostic pop

void DetermineTowerFlow::mask_cones(const std::vector<std::pair<float, float>> &axes, std::vector<unsigned char> &mask) const
{
  mask.assign(m_ieta.size(), 0);
  for (const auto &[ae, ap] : axes)
  {
    for (size_t ch = 0; ch < m_ieta.size(); ++ch)
    {
      const int ie = m_ieta[ch];
      if (ie < 0)
      {
        continue;
      }
      const float de = m_etac[ie] - ae;
      if (std::abs(de) >= m_mask_r)
      {
        continue;
      }
      const float dp = dphi_wrap(m_phi[ch], ap);
      if ((de * de) + (dp * dp) < m_mask_r * m_mask_r)
      {
        mask[ch] = 1;
      }
    }
  }
}

std::vector<std::pair<float, float>> DetermineTowerFlow::exclusion_jet_axes(PHCompositeNode *topNode) const
{
  std::vector<std::pair<float, float>> axes;
  for (const auto &sel : m_excl_jets)
  {
    auto *jets = findNode::getClass<JetContainer>(topNode, sel.node);
    if (!jets)
    {
      std::cout << PHWHERE << " exclusion jet node " << sel.node << " missing, no exclusion from it" << std::endl;
      continue;
    }
    const bool by_flag = sel.seed_itr >= 0 && jets->has_property(Jet::PROPERTY::prop_SeedItr);
    const Jet::PROPERTY idx = by_flag ? jets->property_index(Jet::PROPERTY::prop_SeedItr) : Jet::PROPERTY::prop_SeedItr;
    for (auto *jet : *jets)
    {
      if (!jet)
      {
        continue;
      }
      if (by_flag && std::lround(jet->get_property(idx)) != sel.seed_itr)
      {
        continue;
      }
      if (!(jet->get_pt() > sel.pt_min) || !(std::abs(jet->get_eta()) < sel.abs_eta_max))
      {
        continue;
      }
      axes.emplace_back(static_cast<float>(jet->get_eta()), static_cast<float>(jet->get_phi()));
    }
  }
  return axes;
}

bool DetermineTowerFlow::psi_from_sepd(PHCompositeNode *topNode, std::vector<double> &psi) const
{
  auto *epmap = findNode::getClass<EventplaneinfoMap>(topNode, m_eventplane_node);
  if (!epmap)
  {
    std::cout << PHWHERE << " " << m_eventplane_node << " missing, cannot take Psi_n from the sEPD" << std::endl;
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
  bool any = false;
  for (int n = 1; n <= m_nh; ++n)
  {
    const double p = ep->get_shifted_psi(n);
    psi[n] = std::isfinite(p) ? p : NAN;
    any = any || std::isfinite(p);
  }
  return any;
}

bool DetermineTowerFlow::psi_from_jets(PHCompositeNode *topNode, std::vector<double> &psi) const
{
  auto *jets = findNode::getClass<JetContainer>(topNode, m_psi_jets.node);
  if (!jets)
  {
    std::cout << PHWHERE << " seed-jet node " << m_psi_jets.node << " missing, cannot take Psi_n from it" << std::endl;
    return false;
  }
  const bool by_flag = m_psi_jets.seed_itr >= 0 && jets->has_property(Jet::PROPERTY::prop_SeedItr);
  const Jet::PROPERTY idx = by_flag ? jets->property_index(Jet::PROPERTY::prop_SeedItr) : Jet::PROPERTY::prop_SeedItr;
  QN q(m_nh + 1, cplx(0, 0));
  double s = 0;
  for (auto *jet : *jets)
  {
    if (!jet || !(jet->get_pt() > m_psi_jets.pt_min))
    {
      continue;
    }
    // the background patches: every jet that is not flagged as a seed
    if (by_flag && std::lround(jet->get_property(idx)) == m_psi_jets.seed_itr)
    {
      continue;
    }
    const double pt = jet->get_pt();
    const double phi = jet->get_phi();
    for (int n = 1; n <= m_nh; ++n)
    {
      q[n] += pt * std::polar(1.0, n * phi);
    }
    s += pt;
  }
  if (!(s > 0))
  {
    return false;
  }
  for (int n = 1; n <= m_nh; ++n)
  {
    psi[n] = std::arg(q[n]) / n;
  }
  return true;
}

int DetermineTowerFlow::process_event(PHCompositeNode *topNode)
{
  if (!m_geom_cached)
  {
    const int ret = cache_geometry(topNode);
    if (ret != Fun4AllReturnCodes::EVENT_OK)
    {
      return ret;
    }
  }
  auto *flow = findNode::getClass<TowerFlowQn>(topNode, m_output_node);
  auto *towers = findNode::getClass<TowerInfoContainer>(topNode, m_tower_node);
  if (!flow || !towers || towers->size() != m_ieta.size())
  {
    std::cout << PHWHERE << " " << m_output_node << " or " << m_tower_node << " missing (or resized)" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  flow->Reset();
  ++m_n_events;

  // vertex z (0 without one), as TowerRhoToBackground / TowerJetInput
  float vtxz = 0;
  if (auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap"); vertexmap && !vertexmap->empty())
  {
    GlobalVertex *vtx = vertexmap->begin()->second;
    if (m_use_vertex_type)
    {
      const auto vertices = vertexmap->get_gvtxs_with_type({m_vertex_type});
      vtx = vertices.empty() ? nullptr : vertices.at(0);
    }
    if (vtx && std::isfinite(vtx->get_z()))
    {
      vtxz = vtx->get_z();
    }
  }
  fill_event_geometry(vtxz);

  // good towers (NaN = bad)
  std::vector<float> e(m_ieta.size(), NAN);
  for (unsigned int ch = 0; ch < m_ieta.size(); ++ch)
  {
    auto *t = towers->get_tower_at_channel(ch);
    if (m_ieta[ch] >= 0 && t && t->get_isGood() && std::isfinite(t->get_energy()))
    {
      e[ch] = t->get_energy();
    }
  }

  // unmasked fit for the ring means, then the exclusion and the masked fit (optionally iterated)
  const std::vector<unsigned char> nomask(e.size(), 0);
  std::vector<double> ring_a;
  int nrings = 0;
  double sumE = 0;
  QN q = ring_fit(e, nomask, &ring_a, &nrings, &sumE);
  std::vector<std::pair<float, float>> axes;
  std::vector<unsigned char> mask(e.size(), 0);
  if (m_exclusion != EXCL_NONE)
  {
    const std::vector<std::pair<float, float>> jet_axes = (m_exclusion & EXCL_JETS) ? exclusion_jet_axes(topNode) : std::vector<std::pair<float, float>>{};
    QN qit(m_nh + 1, cplx(0, 0));  // the internal seeds of iteration 1 are judged against the unmodulated ring means
    for (int it = 1; it <= std::max(1, m_iterations); ++it)
    {
      axes = jet_axes;
      if (m_exclusion & EXCL_INTERNAL)
      {
        const auto seeds = find_seeds(e, ring_a, qit);
        axes.insert(axes.end(), seeds.begin(), seeds.end());
      }
      mask_cones(axes, mask);
      std::vector<double> ring_it;
      q = ring_fit(e, mask, &ring_it, &nrings, &sumE);
      qit = q;
      for (int ie = 0; ie < m_neta; ++ie)
      {
        if (std::isfinite(ring_it[ie]))
        {
          ring_a[ie] = ring_it[ie];
        }
      }
      if (!(m_exclusion & EXCL_INTERNAL))
      {
        break;  // nothing changes between iterations without internal seeds
      }
    }
  }
  double ngood = 0;
  double nmask = 0;
  for (size_t ch = 0; ch < e.size(); ++ch)
  {
    if (std::isfinite(e[ch]))
    {
      ngood += 1;
      nmask += mask[ch];
    }
  }

  // event plane and amplitude per harmonic
  std::vector<double> psi(m_nh + 1, NAN);
  bool have_psi = true;
  if (m_psi_source == TowerFlowQn::PSI_CALO)
  {
    for (int n = 1; n <= m_nh; ++n)
    {
      psi[n] = std::arg(q[n]) / n;
    }
  }
  else if (m_psi_source == TowerFlowQn::PSI_SEPD)
  {
    have_psi = psi_from_sepd(topNode, psi);
  }
  else if (m_psi_source == TowerFlowQn::PSI_SEEDS)
  {
    have_psi = psi_from_jets(topNode, psi);
  }
  else
  {
    have_psi = false;
  }
  const bool ok = nrings > 0 && have_psi;
  m_n_failed += ok ? 0 : 1;
  m_n_no_psi += have_psi ? 0 : 1;
  m_sum_nseed += static_cast<double>(axes.size());
  m_sum_masked += ngood > 0 ? nmask / ngood : 0;

  unsigned int hmask = 0;
  flow->set_valid(ok);
  flow->set_psi_source(m_psi_source);
  flow->set_nseed(static_cast<int>(axes.size()));
  flow->set_nrings(nrings);
  flow->set_masked_fraction(ngood > 0 ? static_cast<float>(nmask / ngood) : 0);
  flow->set_sumE(static_cast<float>(sumE));
  for (int n = 1; n <= m_nh; ++n)
  {
    hmask |= 1U << (n - 1);
    flow->set_q(n, static_cast<float>(q[n].real()), static_cast<float>(q[n].imag()));
    if (!std::isfinite(psi[n]))
    {
      flow->set_psi(n, NAN);
      flow->set_v(n, 0);
      continue;
    }
    flow->set_psi(n, static_cast<float>(psi[n]));
    // |q_n| when the plane is q_n's own, else the projection of q_n on the external plane
    const double v = m_psi_source == TowerFlowQn::PSI_CALO ? std::abs(q[n]) : (q[n].real() * std::cos(n * psi[n])) + (q[n].imag() * std::sin(n * psi[n]));
    flow->set_v(n, static_cast<float>(v));
  }
  flow->set_harmonics(hmask);

  // optional: the existing v2 / Psi2 path of SubtractTowers and CopyAndSubtractJets
  if (!m_background_node.empty())
  {
    auto *background = findNode::getClass<TowerBackground>(topNode, m_background_node);
    if (!background)
    {
      std::cout << PHWHERE << " TowerBackground node " << m_background_node << " not found" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    const bool ok2 = ok && m_nh >= 2 && std::isfinite(psi[2]);
    background->set_flow_failure_flag(!ok2);
    background->set_nStripsUsedForFlow(nrings);
    background->set_v2(ok2 ? flow->get_v(2) : 0);
    background->set_Psi2(ok2 ? flow->get_psi(2) : 0);
  }
  if (Verbosity() > 1)
  {
    flow->identify();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int DetermineTowerFlow::End(PHCompositeNode * /*topNode*/)
{
  std::cout << Name() << "::End - " << m_n_events << " events, " << m_n_failed << " without a flow estimate (" << m_n_no_psi
            << " without an event plane from source " << m_psi_source << "), "
            << (m_n_events > 0 ? m_sum_nseed / static_cast<double>(m_n_events) : 0) << " excluded regions and "
            << (m_n_events > 0 ? 100 * m_sum_masked / static_cast<double>(m_n_events) : 0) << " % of the good towers masked per event" << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
