#include "TowerRhoFlowToBackground.h"

#include "TowerFlowQn.h"

#include <jetbackground/TowerBackground.h>

#include <calobase/RawTowerDefs.h>
#include <calobase/RawTowerGeom.h>
#include <calobase/RawTowerGeomContainer.h>
#include <calobase/TowerInfo.h>
#include <calobase/TowerInfoContainer.h>

#include <globalvertex/GlobalVertexMap.h>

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
  // Gauss-Jordan solve of m x = v (n x n), false if singular (as EmcFlowTree)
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

int TowerRhoFlowToBackground::InitRun(PHCompositeNode *topNode)
{
  const int ret = TowerRhoToBackground::InitRun(topNode);
  if (ret != Fun4AllReturnCodes::EVENT_OK)
  {
    return ret;
  }
  m_nh = std::clamp(m_nh, 2, TowerFlowQn::kMaxHarmonic);
  PHNodeIterator iter(topNode);
  auto *bkgNode = dynamic_cast<PHCompositeNode *>(iter.findFirst("PHCompositeNode", "JETBACKGROUND"));
  if (!bkgNode)
  {
    std::cout << PHWHERE << " JETBACKGROUND node missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  if (!findNode::getClass<TowerFlowQn>(topNode, m_flow_node))
  {
    bkgNode->addNode(new PHIODataNode<PHObject>(new TowerFlowQn(), m_flow_node, "PHObject"));
  }
  std::cout << Name() << ": EMCal flow estimator on " << m_emc_node << ": harmonics 1-" << m_nh << ", seeds > " << m_seed_et
            << " GeV (window " << m_seed_window << "), mask R = " << m_mask_r << ", " << m_iterations << " iteration(s); q_n -> "
            << m_flow_node << (m_fill_bkg_flow ? ", v2 / Psi2 -> " + m_bkg_node : std::string()) << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerRhoFlowToBackground::cache_geometry(PHCompositeNode *topNode)
{
  auto *geom = findNode::getClass<RawTowerGeomContainer>(topNode, m_emc_geom_node);
  auto *towers = findNode::getClass<TowerInfoContainer>(topNode, m_emc_node);
  if (!geom || !towers)
  {
    std::cout << PHWHERE << " " << m_emc_geom_node << " or " << m_emc_node << " missing" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  const auto id = RawTowerDefs::CalorimeterId::CEMC;
  auto *tg0 = geom->get_tower_geometry(RawTowerDefs::encode_towerid(id, 0, 0));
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
    auto *tg = geom->get_tower_geometry(RawTowerDefs::encode_towerid(id, ie, ip));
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

  // seed window: channels within m_seed_window of each tower (grid spacing from the ring etas)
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
  std::cout << Name() << ": EMCal " << m_neta << " x " << m_nphi << ", radius " << m_radius << " cm, seed window "
            << offsets.size() << " towers" << std::endl;
  m_geom_cached = true;
  return Fun4AllReturnCodes::EVENT_OK;
}

void TowerRhoFlowToBackground::fill_event_geometry(const float zvtx)
{
  for (int ie = 0; ie < m_neta; ++ie)
  {
    const float e = m_eta0[ie];
    const float c = std::isfinite(e) ? static_cast<float>(std::asinh(((std::sinh(e) * m_radius) - zvtx) / m_radius)) : NAN;
    m_etac[ie] = c;
    m_icosh[ie] = std::isfinite(c) ? 1.F / std::cosh(c) : NAN;
  }
}

TowerRhoFlowToBackground::QN TowerRhoFlowToBackground::ring_fit(const std::vector<float> &e, const std::vector<unsigned char> &mask,
                                                                std::vector<double> *ring_a, int *nrings) const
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
    if (nused < static_cast<int>(ring.size()) / 2)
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
    if (!std::isfinite(q[n].real()) || !std::isfinite(q[n].imag()) || std::abs(q[n]) > 0.5)
    {
      q[n] = cplx(0, 0);
    }
  }
  if (nrings)
  {
    *nrings = nfit;
  }
  return q;
}

// GCC 14 reports a false free-nonheap-object on the local vectors when inlining their destructors here (as EmcFlowTree)
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfree-nonheap-object"
std::vector<int> TowerRhoFlowToBackground::find_seeds(const std::vector<float> &e, const std::vector<double> &ring_a, const QN &q) const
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
  std::vector<int> seeds;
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
      seeds.push_back(static_cast<int>(ch));
    }
  }
  return seeds;
}
#pragma GCC diagnostic pop

void TowerRhoFlowToBackground::mask_cones(const std::vector<int> &seeds, std::vector<unsigned char> &mask) const
{
  mask.assign(m_ieta.size(), 0);
  for (const int s : seeds)
  {
    const float ae = m_etac[m_ieta[s]];
    const float ap = m_phi[s];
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

int TowerRhoFlowToBackground::process_event(PHCompositeNode *topNode)
{
  // rho UE per (layer, eta strip), as TowerRhoToBackground
  const int ret = TowerRhoToBackground::process_event(topNode);
  if (ret != Fun4AllReturnCodes::EVENT_OK)
  {
    return ret;
  }
  if (!m_geom_cached)
  {
    const int gret = cache_geometry(topNode);
    if (gret != Fun4AllReturnCodes::EVENT_OK)
    {
      return gret;
    }
  }
  auto *background = findNode::getClass<TowerBackground>(topNode, m_bkg_node);
  auto *flow = findNode::getClass<TowerFlowQn>(topNode, m_flow_node);
  auto *towers = findNode::getClass<TowerInfoContainer>(topNode, m_emc_node);
  if (!background || !flow || !towers || towers->size() != m_ieta.size())
  {
    std::cout << PHWHERE << " " << m_bkg_node << ", " << m_flow_node << " or " << m_emc_node << " missing (or resized)" << std::endl;
    return Fun4AllReturnCodes::ABORTRUN;
  }
  flow->Reset();

  // vertex z as TowerRhoToBackground (0 without one)
  float vtxz = 0;
  if (auto *vertexmap = findNode::getClass<GlobalVertexMap>(topNode, "GlobalVertexMap"); vertexmap && !vertexmap->empty())
  {
    GlobalVertex *vtx = vertexmap->begin()->second;
    if (m_use_vtx_type)
    {
      const auto vertices = vertexmap->get_gvtxs_with_type({m_vtx_type});
      vtx = vertices.empty() ? nullptr : vertices.at(0);
    }
    if (vtx && std::isfinite(vtx->get_z()))
    {
      vtxz = vtx->get_z();
    }
  }
  fill_event_geometry(vtxz);

  // good EMCal towers (NaN = bad)
  std::vector<float> e(m_ieta.size(), NAN);
  for (unsigned int ch = 0; ch < m_ieta.size(); ++ch)
  {
    auto *t = towers->get_tower_at_channel(ch);
    if (m_ieta[ch] >= 0 && t && t->get_isGood() && std::isfinite(t->get_energy()))
    {
      e[ch] = t->get_energy();
    }
  }

  // unmasked fit (ring means), seeds against the ring means, masked fit; optional further iterations
  const std::vector<unsigned char> nomask(e.size(), 0);
  std::vector<double> ring_a;
  int nrings = 0;
  ring_fit(e, nomask, &ring_a, &nrings);
  QN q(m_nh + 1, cplx(0, 0));
  std::vector<int> seeds;
  std::vector<unsigned char> mask;
  for (int it = 1; it <= std::max(1, m_iterations); ++it)
  {
    seeds = find_seeds(e, ring_a, q);
    mask_cones(seeds, mask);
    std::vector<double> ring_it;
    q = ring_fit(e, mask, &ring_it, &nrings);
    for (int ie = 0; ie < m_neta; ++ie)
    {
      if (std::isfinite(ring_it[ie]))
      {
        ring_a[ie] = ring_it[ie];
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

  const bool ok = nrings > 0;
  flow->set_valid(ok);
  flow->set_nseed(static_cast<int>(seeds.size()));
  flow->set_nrings(nrings);
  flow->set_masked_fraction(ngood > 0 ? static_cast<float>(nmask / ngood) : 0);
  for (int n = 1; n <= m_nh; ++n)
  {
    flow->set_q(n, static_cast<float>(q[n].real()), static_cast<float>(q[n].imag()));
  }
  ++m_n_flow;
  m_n_flow_failed += ok ? 0 : 1;
  m_sum_nseed += static_cast<double>(seeds.size());
  m_sum_masked += flow->get_masked_fraction();

  background->set_flow_failure_flag(!ok);
  background->set_nStripsUsedForFlow(nrings);
  if (m_fill_bkg_flow && ok)
  {
    background->set_v2(static_cast<float>(std::abs(q[2])));
    background->set_Psi2(static_cast<float>(std::arg(q[2]) / 2));
  }
  else
  {
    background->set_v2(0);
    background->set_Psi2(0);
  }
  if (Verbosity() > 1)
  {
    flow->identify();
  }
  return Fun4AllReturnCodes::EVENT_OK;
}

int TowerRhoFlowToBackground::End(PHCompositeNode *topNode)
{
  TowerRhoToBackground::End(topNode);
  std::cout << Name() << "::End - EMCal flow: " << m_n_flow << " events, " << m_n_flow_failed << " failed (no ring fitted), "
            << (m_n_flow > 0 ? m_sum_nseed / static_cast<double>(m_n_flow) : 0) << " seeds and "
            << (m_n_flow > 0 ? 100 * m_sum_masked / static_cast<double>(m_n_flow) : 0) << " % of the good towers masked per event"
            << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}
