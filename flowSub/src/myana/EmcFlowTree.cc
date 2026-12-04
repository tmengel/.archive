#include "EmcFlowTree.h"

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
  const float kThresholds[EmcFlowTree::kNT] = {3, 5, 8, 12};
  const float kRadii[EmcFlowTree::kNR] = {0.2, 0.3, 0.4};
}  // namespace

EmcFlowTree::EmcFlowTree(const std::string &outputfile)
  : SubsysReco("EmcFlowTree")
  , m_outputfile(outputfile)
{
}

EmcFlowTree::~EmcFlowTree()
{
  delete m_rng;
}

int EmcFlowTree::Init(PHCompositeNode * /*topNode*/)
{
  m_rng = new TRandom3(0);
  PHTFileServer::get().open(m_outputfile, "RECREATE");
  m_tree = new TTree("T", "EMCal-only flow estimators vs the HIJING-only tower modulation");
  const std::string H = "[" + std::to_string(kNH) + "]";
  const std::string CH = "[" + std::to_string(kNCfg * kNH) + "]";
  const std::string C = "[" + std::to_string(kNCfg) + "]";
  const std::string J = "[" + std::to_string(kMaxJet) + "]";
  const std::string J2 = "[" + std::to_string(kMaxJet * 2) + "]";
  const std::string J2H = "[" + std::to_string(kMaxJet * 2 * kNH) + "]";
  m_tree->Branch("segment", &m_segment, "segment/I");
  m_tree->Branch("evt", &m_evt, "evt/I");
  m_tree->Branch("cent", &m_cent, "cent/I");
  m_tree->Branch("centile", &m_centile, "centile/F");
  m_tree->Branch("is_minbias", &m_is_minbias, "is_minbias/I");
  m_tree->Branch("zvtx", &m_zvtx, "zvtx/F");
  m_tree->Branch("psi_rp2", &m_psi_rp2, "psi_rp2/F");
  m_tree->Branch("sepd_psi2", m_sepd_psi2, "sepd_psi2[3]/F");
  m_tree->Branch("sumE_emb", m_sumE_emb, "sumE_emb[3]/F");
  m_tree->Branch("sumE_hij", m_sumE_hij, "sumE_hij[3]/F");
  m_tree->Branch("njet", &m_njet, "njet/I");
  m_tree->Branch("lead_pt", &m_lead_pt, "lead_pt/F");
  m_tree->Branch("lead_eta", &m_lead_eta, "lead_eta/F");
  m_tree->Branch("lead_phi", &m_lead_phi, "lead_phi/F");
  m_tree->Branch("qh_emc_x", m_qh_emc_x, ("qh_emc_x" + H + "/F").c_str());
  m_tree->Branch("qh_emc_y", m_qh_emc_y, ("qh_emc_y" + H + "/F").c_str());
  m_tree->Branch("qh_all_x", m_qh_all_x, ("qh_all_x" + H + "/F").c_str());
  m_tree->Branch("qh_all_y", m_qh_all_y, ("qh_all_y" + H + "/F").c_str());
  m_tree->Branch("qh_hcal_x", m_qh_hcal_x, ("qh_hcal_x" + H + "/F").c_str());
  m_tree->Branch("qh_hcal_y", m_qh_hcal_y, ("qh_hcal_y" + H + "/F").c_str());
  m_tree->Branch("qe_x", m_qe_x, ("qe_x" + CH + "/F").c_str());
  m_tree->Branch("qe_y", m_qe_y, ("qe_y" + CH + "/F").c_str());
  m_tree->Branch("area", m_area, ("area" + C + "/F").c_str());
  m_tree->Branch("nseed", m_nseed, ("nseed" + C + "/I").c_str());
  m_tree->Branch("qm_x", m_qm_x, ("qm_x" + CH + "/F").c_str());
  m_tree->Branch("qm_y", m_qm_y, ("qm_y" + CH + "/F").c_str());
  m_tree->Branch("area_m", m_area_m, ("area_m" + C + "/F").c_str());
  m_tree->Branch("nseed_m", m_nseed_m, ("nseed_m" + C + "/I").c_str());
  m_tree->Branch("rc_eta", &m_rc_eta, "rc_eta/F");
  m_tree->Branch("rc_phi", &m_rc_phi, "rc_phi/F");
  m_tree->Branch("rc_S", m_rc_S, "rc_S[2]/F");
  m_tree->Branch("rc_A", m_rc_A, "rc_A[2]/F");
  m_tree->Branch("rc_C_x", m_rc_C_x, ("rc_C_x[" + std::to_string(2 * kNH) + "]/F").c_str());
  m_tree->Branch("rc_C_y", m_rc_C_y, ("rc_C_y[" + std::to_string(2 * kNH) + "]/F").c_str());
  m_tree->Branch("jc_n", &m_jc_n, "jc_n/I");
  m_tree->Branch("jc_pt", m_jc_pt, ("jc_pt" + J + "/F").c_str());
  m_tree->Branch("jc_eta", m_jc_eta, ("jc_eta" + J + "/F").c_str());
  m_tree->Branch("jc_phi", m_jc_phi, ("jc_phi" + J + "/F").c_str());
  m_tree->Branch("jc_S", m_jc_S, ("jc_S" + J2 + "/F").c_str());
  m_tree->Branch("jc_A", m_jc_A, ("jc_A" + J2 + "/F").c_str());
  m_tree->Branch("jc_C_x", m_jc_C_x, ("jc_C_x" + J2H + "/F").c_str());
  m_tree->Branch("jc_C_y", m_jc_C_y, ("jc_C_y" + J2H + "/F").c_str());
  std::cout << Name() << ": writing " << m_outputfile << ", " << kNCfg << " estimator configurations, seed window " << m_seed_window << std::endl;
  return Fun4AllReturnCodes::EVENT_OK;
}

int EmcFlowTree::cache_geometry(PHCompositeNode *topNode)
{
  const char *geonodes[3] = {"TOWERGEOM_CEMC", "TOWERGEOM_HCALIN", "TOWERGEOM_HCALOUT"};
  const RawTowerDefs::CalorimeterId ids[3] = {RawTowerDefs::CalorimeterId::CEMC, RawTowerDefs::CalorimeterId::HCALIN, RawTowerDefs::CalorimeterId::HCALOUT};
  const char *dets[3] = {"CEMC", "HCALIN", "HCALOUT"};
  for (int l = 0; l < 3; ++l)
  {
    auto &L = m_layers[l];
    L.node_emb = std::string("TOWERINFO_CALIB_") + dets[l];
    L.node_hij = std::string("TOWERINFO_CALIB_HIJ_") + dets[l];
    auto *geom = findNode::getClass<RawTowerGeomContainer>(topNode, geonodes[l]);
    auto *towers = findNode::getClass<TowerInfoContainer>(topNode, L.node_emb);
    if (!geom || !towers)
    {
      std::cout << PHWHERE << Name() << ": " << geonodes[l] << " or " << L.node_emb << " missing" << std::endl;
      return Fun4AllReturnCodes::ABORTRUN;
    }
    auto *tg0 = geom->get_tower_geometry(RawTowerDefs::encode_towerid(ids[l], 0, 0));
    L.radius = tg0 ? static_cast<float>(tg0->get_center_radius()) : 0;
    L.neta = geom->get_etabins();
    L.nphi = geom->get_phibins();
    const unsigned int nch = towers->size();
    L.eta.assign(nch, NAN);
    L.phi.assign(nch, NAN);
    L.ieta.assign(nch, -1);
    L.iphi.assign(nch, -1);
    std::vector<double> ring_eta(L.neta, 0);
    std::vector<int> ring_n(L.neta, 0);
    for (unsigned int ch = 0; ch < nch; ++ch)
    {
      const unsigned int key = towers->encode_key(ch);
      const int ie = towers->getTowerEtaBin(key), ip = towers->getTowerPhiBin(key);
      auto *tg = geom->get_tower_geometry(RawTowerDefs::encode_towerid(ids[l], ie, ip));
      if (!tg || ie < 0 || ie >= L.neta || ip < 0 || ip >= L.nphi)
      {
        continue;
      }
      L.eta[ch] = static_cast<float>(tg->get_eta());
      L.phi[ch] = static_cast<float>(tg->get_phi());
      L.ieta[ch] = ie;
      L.iphi[ch] = ip;
      ring_eta[ie] += tg->get_eta();
      ring_n[ie] += 1;
    }
    L.etac.assign(L.neta, NAN);
    L.icosh.assign(L.neta, NAN);
    for (int ie = 0; ie < L.neta; ++ie)
    {
      L.etac[ie] = ring_n[ie] > 0 ? static_cast<float>(ring_eta[ie] / ring_n[ie]) : NAN;  // uncorrected ring eta, corrected per event
    }
    std::cout << Name() << ": " << dets[l] << " " << L.neta << " x " << L.nphi << ", radius " << L.radius << " cm" << std::endl;
  }
  // EMCal seed window: neighbour channels within m_seed_window of each tower (grid spacing from the ring etas)
  const auto &E = m_layers[0];
  const float deta = (E.etac[E.neta - 1] - E.etac[0]) / (E.neta - 1);
  const float dphi = 2 * M_PI / E.nphi;
  m_window_offsets.clear();
  const int me = static_cast<int>(m_seed_window / deta) + 1, mp = static_cast<int>(m_seed_window / dphi) + 1;
  for (int de = -me; de <= me; ++de)
  {
    for (int dp = -mp; dp <= mp; ++dp)
    {
      if ((de * deta) * (de * deta) + (dp * dphi) * (dp * dphi) < m_seed_window * m_seed_window)
      {
        m_window_offsets.emplace_back(de, dp);
      }
    }
  }
  std::vector<int> chan(E.neta * E.nphi, -1);
  for (unsigned int ch = 0; ch < E.ieta.size(); ++ch)
  {
    if (E.ieta[ch] >= 0)
    {
      chan[(E.ieta[ch] * E.nphi) + E.iphi[ch]] = static_cast<int>(ch);
    }
  }
  m_window_nb.assign(E.ieta.size(), {});
  for (unsigned int ch = 0; ch < E.ieta.size(); ++ch)
  {
    if (E.ieta[ch] < 0)
    {
      continue;
    }
    for (const auto &[de, dp] : m_window_offsets)
    {
      const int ie = E.ieta[ch] + de;
      if (ie < 0 || ie >= E.neta)
      {
        continue;
      }
      const int ip = ((E.iphi[ch] + dp) % E.nphi + E.nphi) % E.nphi;
      const int c2 = chan[(ie * E.nphi) + ip];
      if (c2 >= 0)
      {
        m_window_nb[ch].push_back(c2);
      }
    }
  }
  std::cout << Name() << ": seed window " << m_window_offsets.size() << " towers" << std::endl;
  m_geom_cached = true;
  return Fun4AllReturnCodes::EVENT_OK;
}

void EmcFlowTree::fill_event_geometry(float zvtx)
{
  // the uncorrected ring etas (cache_geometry) are kept in a static copy on first use
  static std::array<std::vector<float>, 3> eta0;
  for (int l = 0; l < 3; ++l)
  {
    auto &L = m_layers[l];
    if (eta0[l].empty())
    {
      eta0[l] = L.etac;
    }
    for (int ie = 0; ie < L.neta; ++ie)
    {
      const float e = eta0[l][ie];
      const float c = std::isfinite(e) ? static_cast<float>(std::asinh(((std::sinh(e) * L.radius) - zvtx) / L.radius)) : NAN;
      L.etac[ie] = c;
      L.icosh[ie] = std::isfinite(c) ? 1.F / std::cosh(c) : NAN;
    }
  }
}

EmcFlowTree::QN EmcFlowTree::plain_sums(const Layer &L, const std::vector<float> &e)
{
  QN q{};
  double s = 0;
  for (size_t ch = 0; ch < e.size(); ++ch)
  {
    if (!std::isfinite(e[ch]) || L.ieta[ch] < 0)
    {
      continue;
    }
    for (int n = 1; n <= kNH; ++n)
    {
      q[n] += static_cast<double>(e[ch]) * std::polar(1.0, n * static_cast<double>(L.phi[ch]));
    }
    s += e[ch];
  }
  for (int n = 1; n <= kNH; ++n)
  {
    q[n] = s != 0 ? q[n] / s : cplx(0, 0);
  }
  return q;
}

EmcFlowTree::QN EmcFlowTree::ring_fit(const Layer &L, const std::vector<float> &e, const std::vector<unsigned char> &mask, std::vector<double> *ring_a) const
{
  const int np = (2 * kNH) + 1;
  std::vector<std::vector<int>> rings(L.neta);
  for (size_t ch = 0; ch < e.size(); ++ch)
  {
    if (L.ieta[ch] >= 0)
    {
      rings[L.ieta[ch]].push_back(static_cast<int>(ch));
    }
  }
  if (ring_a)
  {
    ring_a->assign(L.neta, NAN);
  }
  double d = 0;
  QN x{};
  std::vector<double> m(np * np), v(np), f(np);
  for (int ie = 0; ie < L.neta; ++ie)
  {
    const auto &ring = rings[ie];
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
      const double ph = L.phi[ch];
      f[0] = 1;
      for (int n = 1; n <= kNH; ++n)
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
    const double nphi = static_cast<double>(ring.size());
    d += nphi * v[0];
    for (int n = 1; n <= kNH; ++n)
    {
      x[n] += cplx(nphi * v[(2 * n) - 1] / 2, nphi * v[2 * n] / 2);
    }
    if (ring_a)
    {
      (*ring_a)[ie] = v[0];
    }
  }
  QN q{};
  for (int n = 1; n <= kNH; ++n)
  {
    q[n] = d != 0 ? x[n] / d : cplx(0, 0);
    if (!std::isfinite(q[n].real()) || !std::isfinite(q[n].imag()) || std::abs(q[n]) > 0.5)
    {
      q[n] = cplx(0, 0);
    }
  }
  return q;
}

// GCC 14 reports a false free-nonheap-object on the local vectors when inlining their destructors here
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wfree-nonheap-object"
std::vector<int> EmcFlowTree::find_seeds(const std::vector<float> &e, const std::vector<double> &ring_a, const QN &q, float threshold) const
{
  const auto &E = m_layers[0];
  // UE-subtracted E_T per tower
  std::vector<float> ex(e.size(), 0);
  for (size_t ch = 0; ch < e.size(); ++ch)
  {
    const int ie = E.ieta[ch];
    if (ie < 0 || !std::isfinite(e[ch]) || !std::isfinite(ring_a[ie]))
    {
      continue;
    }
    double mod = 1;
    for (int n = 1; n <= kNH; ++n)
    {
      mod += 2 * (q[n] * std::polar(1.0, -n * static_cast<double>(E.phi[ch]))).real();
    }
    ex[ch] = static_cast<float>((e[ch] - (ring_a[ie] * std::max(mod, 0.0))) * E.icosh[ie]);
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
    if (w[ch] <= threshold || !std::isfinite(e[ch]))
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

void EmcFlowTree::mask_cones(const Layer &L, const std::vector<std::pair<float, float>> &axes, float R, std::vector<unsigned char> &mask) const
{
  mask.assign(L.eta.size(), 0);
  for (const auto &[ae, ap] : axes)
  {
    for (size_t ch = 0; ch < L.eta.size(); ++ch)
    {
      const int ie = L.ieta[ch];
      if (ie < 0)
      {
        continue;
      }
      const float de = L.etac[ie] - ae;
      if (std::abs(de) >= R)
      {
        continue;
      }
      const float dp = dphi_wrap(L.phi[ch], ap);
      if ((de * de) + (dp * dp) < R * R)
      {
        mask[ch] = 1;
      }
    }
  }
}

void EmcFlowTree::estimators(const std::vector<float> &e, const std::vector<std::array<float, 3>> &jets, float *qx, float *qy, float *area, int *nseed)
{
  const auto &E = m_layers[0];
  std::vector<unsigned char> nomask(E.eta.size(), 0), mask;
  auto store = [&](int c, const QN &q, const std::vector<unsigned char> &mk, int ns)
  {
    for (int n = 1; n <= kNH; ++n)
    {
      qx[(c * kNH) + n - 1] = q[n].real();
      qy[(c * kNH) + n - 1] = q[n].imag();
    }
    double ngood = 0, nmask = 0;
    for (size_t ch = 0; ch < e.size(); ++ch)
    {
      if (std::isfinite(e[ch]))
      {
        ngood += 1;
        nmask += mk[ch];
      }
    }
    area[c] = ngood > 0 ? static_cast<float>(nmask / ngood) : 0;
    nseed[c] = ns;
  };
  std::vector<double> ring_mean;
  const QN q_fit0 = ring_fit(E, e, nomask, &ring_mean);
  store(0, plain_sums(E, e), nomask, 0);
  store(1, q_fit0, nomask, 0);
  const QN q0{};
  std::vector<int> seeds_ref;  // T = 5 GeV, iteration 2, R = 0.4: for the strips
  for (int iT = 0; iT < kNT; ++iT)
  {
    const std::vector<int> seeds1 = find_seeds(e, ring_mean, q0, kThresholds[iT]);
    for (int iR = 0; iR < kNR; ++iR)
    {
      std::vector<std::pair<float, float>> axes;
      for (const int ch : seeds1)
      {
        axes.emplace_back(E.etac[E.ieta[ch]], E.phi[ch]);
      }
      mask_cones(E, axes, kRadii[iR], mask);
      std::vector<double> ring_a1;
      const QN q1 = ring_fit(E, e, mask, &ring_a1);
      store(2 + (((iT * kNR) + iR) * 2), q1, mask, static_cast<int>(seeds1.size()));
      // iteration 2: seeds against the modulated UE of the iteration-1 fit
      for (int ie = 0; ie < E.neta; ++ie)
      {
        if (!std::isfinite(ring_a1[ie]))
        {
          ring_a1[ie] = ring_mean[ie];
        }
      }
      const std::vector<int> seeds2 = find_seeds(e, ring_a1, q1, kThresholds[iT]);
      axes.clear();
      for (const int ch : seeds2)
      {
        axes.emplace_back(E.etac[E.ieta[ch]], E.phi[ch]);
      }
      mask_cones(E, axes, kRadii[iR], mask);
      const QN q2 = ring_fit(E, e, mask, nullptr);
      store(2 + (((iT * kNR) + iR) * 2) + 1, q2, mask, static_cast<int>(seeds2.size()));
      if (iT == 1 && iR == 2)
      {
        seeds_ref = seeds2;
      }
    }
  }
  // strips around the reference seeds
  {
    mask.assign(E.eta.size(), 0);
    for (size_t ch = 0; ch < E.eta.size(); ++ch)
    {
      const int ie = E.ieta[ch];
      if (ie < 0)
      {
        continue;
      }
      for (const int s : seeds_ref)
      {
        if (std::abs(E.etac[ie] - E.etac[E.ieta[s]]) < 0.4F)
        {
          mask[ch] = 1;
          break;
        }
      }
    }
    store(2 + (kNT * kNR * 2), ring_fit(E, e, mask, nullptr), mask, static_cast<int>(seeds_ref.size()));
  }
  // oracle: truth-jet cones
  {
    const int base = 2 + (kNT * kNR * 2) + 1;
    const float ptmin[3] = {10, 20, 10};
    const float rad[3] = {0.4, 0.4, 0.2};
    for (int k = 0; k < 3; ++k)
    {
      std::vector<std::pair<float, float>> axes;
      for (const auto &j : jets)
      {
        if (j[0] > ptmin[k])
        {
          axes.emplace_back(j[1], j[2]);
        }
      }
      mask_cones(E, axes, rad[k], mask);
      store(base + k, ring_fit(E, e, mask, nullptr), mask, static_cast<int>(axes.size()));
    }
  }

}

int EmcFlowTree::process_event(PHCompositeNode *topNode)
{
  if (!m_geom_cached)
  {
    const int ret = cache_geometry(topNode);
    if (ret != Fun4AllReturnCodes::EVENT_OK)
    {
      return ret;
    }
  }
  // ---- event
  m_evt = -1;
  m_psi_rp2 = NAN;
  if (auto *hdr = findNode::getClass<EventHeader>(topNode, "EventHeader"))
  {
    m_evt = hdr->get_EvtSequence();
    m_psi_rp2 = hdr->get_FlowPsiN(2);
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
  m_cent = -999;
  m_centile = NAN;
  if (auto *cent = findNode::getClass<CentralityInfo>(topNode, "CentralityInfo"))
  {
    m_cent = cent->get_centrality_bin(CentralityInfo::PROP::mbd_NS);
    m_centile = cent->get_centile(CentralityInfo::PROP::mbd_NS);
  }
  m_is_minbias = 0;
  if (auto *mb = findNode::getClass<MinimumBiasInfo>(topNode, "MinimumBiasInfo"))
  {
    m_is_minbias = mb->isAuAuMinimumBias() ? 1 : 0;
  }
  std::fill(std::begin(m_sepd_psi2), std::end(m_sepd_psi2), NAN);
  if (auto *epmap = findNode::getClass<EventplaneinfoMap>(topNode, "EventplaneinfoMap"))
  {
    const unsigned int keys[3] = {EventplaneinfoMap::sEPDS, EventplaneinfoMap::sEPDN, EventplaneinfoMap::sEPDNS};
    for (int i = 0; i < 3; ++i)
    {
      if (auto *ep = epmap->get(keys[i]))
      {
        m_sepd_psi2[i] = static_cast<float>(ep->get_shifted_psi(2));
      }
    }
  }
  fill_event_geometry(m_zvtx);

  // ---- towers
  std::array<std::vector<float>, 3> emb, hij;
  for (int l = 0; l < 3; ++l)
  {
    auto &L = m_layers[l];
    auto *te = findNode::getClass<TowerInfoContainer>(topNode, L.node_emb);
    auto *th = findNode::getClass<TowerInfoContainer>(topNode, L.node_hij);
    if (!te || !th || te->size() != L.eta.size() || th->size() != L.eta.size())
    {
      std::cout << PHWHERE << Name() << ": tower nodes of layer " << l << " missing or sized differently" << std::endl;
      return Fun4AllReturnCodes::ABORTEVENT;
    }
    emb[l].assign(L.eta.size(), NAN);
    hij[l].assign(L.eta.size(), NAN);
    m_sumE_emb[l] = m_sumE_hij[l] = 0;
    for (unsigned int ch = 0; ch < L.eta.size(); ++ch)
    {
      auto *a = te->get_tower_at_channel(ch);
      auto *b = th->get_tower_at_channel(ch);
      if (L.ieta[ch] < 0 || !a || !b || !a->get_isGood() || !b->get_isGood() || !std::isfinite(a->get_energy()) || !std::isfinite(b->get_energy()))
      {
        continue;
      }
      emb[l][ch] = a->get_energy();
      hij[l][ch] = b->get_energy();
      m_sumE_emb[l] += a->get_energy();
      m_sumE_hij[l] += b->get_energy();
    }
  }

  // ---- benchmark q-vectors (HIJING-only)
  {
    const QN qe = plain_sums(m_layers[0], hij[0]);
    QN qa{}, qh{};
    double sa = 0, sh = 0;
    for (int l = 0; l < 3; ++l)
    {
      const auto &L = m_layers[l];
      for (size_t ch = 0; ch < hij[l].size(); ++ch)
      {
        if (!std::isfinite(hij[l][ch]))
        {
          continue;
        }
        for (int n = 1; n <= kNH; ++n)
        {
          const cplx t = static_cast<double>(hij[l][ch]) * std::polar(1.0, n * static_cast<double>(L.phi[ch]));
          qa[n] += t;
          if (l > 0)
          {
            qh[n] += t;
          }
        }
        sa += hij[l][ch];
        if (l > 0)
        {
          sh += hij[l][ch];
        }
      }
    }
    for (int n = 1; n <= kNH; ++n)
    {
      m_qh_emc_x[n - 1] = qe[n].real();
      m_qh_emc_y[n - 1] = qe[n].imag();
      m_qh_all_x[n - 1] = sa != 0 ? (qa[n] / sa).real() : 0;
      m_qh_all_y[n - 1] = sa != 0 ? (qa[n] / sa).imag() : 0;
      m_qh_hcal_x[n - 1] = sh != 0 ? (qh[n] / sh).real() : 0;
      m_qh_hcal_y[n - 1] = sh != 0 ? (qh[n] / sh).imag() : 0;
    }
  }

  // ---- truth jets
  std::vector<std::array<float, 3>> jets;  // pt, eta, phi; |eta| < 1.1, hardest first
  m_njet = 0;
  m_lead_pt = m_lead_eta = m_lead_phi = 0;
  if (auto *jc = findNode::getClass<JetContainer>(topNode, m_truth_jet_node))
  {
    for (auto *j : *jc)
    {
      if (j && std::abs(j->get_eta()) < 1.1 && j->get_pt() > 10)
      {
        jets.push_back({j->get_pt(), j->get_eta(), j->get_phi()});
      }
    }
    std::sort(jets.begin(), jets.end(), [](const auto &a, const auto &b) { return a[0] > b[0]; });
    m_njet = static_cast<int>(jets.size());
    if (!jets.empty())
    {
      m_lead_pt = jets[0][0];
      m_lead_eta = jets[0][1];
      m_lead_phi = jets[0][2];
    }
  }

  // ---- estimators on the embedded EMCal, and on the HIJING-only EMCal (the MB event with the same noise)
  estimators(emb[0], jets, m_qe_x, m_qe_y, m_area, m_nseed);
  estimators(hij[0], jets, m_qm_x, m_qm_y, m_area_m, m_nseed_m);

  // ---- cones over the HIJING-only towers with the true (ring-mean) pedestal
  std::array<std::vector<double>, 3> ped;
  for (int l = 0; l < 3; ++l)
  {
    const auto &L = m_layers[l];
    ped[l].assign(L.neta, 0);
    std::vector<int> n(L.neta, 0);
    for (size_t ch = 0; ch < hij[l].size(); ++ch)
    {
      if (std::isfinite(hij[l][ch]))
      {
        ped[l][L.ieta[ch]] += hij[l][ch];
        n[L.ieta[ch]] += 1;
      }
    }
    for (int ie = 0; ie < L.neta; ++ie)
    {
      ped[l][ie] = n[ie] > 0 ? ped[l][ie] / n[ie] : 0;
    }
  }
  auto cone = [&](float ce, float cp, float *S, float *A, float *Cx, float *Cy)
  {
    double s[2] = {0, 0}, a[2] = {0, 0};
    QN c[2]{};
    for (int l = 0; l < 3; ++l)
    {
      const auto &L = m_layers[l];
      for (size_t ch = 0; ch < hij[l].size(); ++ch)
      {
        const int ie = L.ieta[ch];
        if (ie < 0 || !std::isfinite(hij[l][ch]))
        {
          continue;
        }
        const float de = L.etac[ie] - ce;
        if (std::abs(de) >= 0.4F)
        {
          continue;
        }
        const float dp = dphi_wrap(L.phi[ch], cp);
        if ((de * de) + (dp * dp) >= 0.16F)
        {
          continue;
        }
        const double ic = L.icosh[ie];
        const double v = ped[l][ie] * ic;
        for (const int set : {0, l == 0 ? 1 : -1})
        {
          if (set < 0)
          {
            continue;
          }
          s[set] += hij[l][ch] * ic;
          a[set] += v;
          for (int n = 1; n <= kNH; ++n)
          {
            c[set][n] += v * std::polar(1.0, -n * static_cast<double>(L.phi[ch]));
          }
        }
      }
    }
    for (int set = 0; set < 2; ++set)
    {
      S[set] = static_cast<float>(s[set]);
      A[set] = static_cast<float>(a[set]);
      for (int n = 1; n <= kNH; ++n)
      {
        Cx[(set * kNH) + n - 1] = static_cast<float>(c[set][n].real());
        Cy[(set * kNH) + n - 1] = static_cast<float>(c[set][n].imag());
      }
    }
  };
  // random cone, reproducible, > 0.8 from the truth jets
  m_rng->SetSeed(static_cast<UInt_t>((1000003U * static_cast<unsigned>(m_segment + 1)) + static_cast<unsigned>(m_evt + 1)));
  m_rc_eta = m_rc_phi = NAN;
  for (int ntry = 0; ntry < 1000; ++ntry)
  {
    const float e = static_cast<float>(m_rng->Uniform(-0.7, 0.7)), p = static_cast<float>(m_rng->Uniform(-M_PI, M_PI));
    bool ok = true;
    for (const auto &j : jets)
    {
      const float de = e - j[1], dp = dphi_wrap(p, j[2]);
      if ((de * de) + (dp * dp) < 0.64F)
      {
        ok = false;
        break;
      }
    }
    if (ok)
    {
      m_rc_eta = e;
      m_rc_phi = p;
      break;
    }
  }
  std::fill(std::begin(m_rc_S), std::end(m_rc_S), 0.F);
  std::fill(std::begin(m_rc_A), std::end(m_rc_A), 0.F);
  std::fill(std::begin(m_rc_C_x), std::end(m_rc_C_x), 0.F);
  std::fill(std::begin(m_rc_C_y), std::end(m_rc_C_y), 0.F);
  if (std::isfinite(m_rc_eta))
  {
    cone(m_rc_eta, m_rc_phi, m_rc_S, m_rc_A, m_rc_C_x, m_rc_C_y);
  }
  m_jc_n = 0;
  for (const auto &j : jets)
  {
    if (m_jc_n >= kMaxJet)
    {
      break;
    }
    if (std::abs(j[1]) >= 0.7F)
    {
      continue;
    }
    const int k = m_jc_n;
    m_jc_pt[k] = j[0];
    m_jc_eta[k] = j[1];
    m_jc_phi[k] = j[2];
    cone(j[1], j[2], &m_jc_S[k * 2], &m_jc_A[k * 2], &m_jc_C_x[k * 2 * kNH], &m_jc_C_y[k * 2 * kNH]);
    ++m_jc_n;
  }
  m_tree->Fill();
  return Fun4AllReturnCodes::EVENT_OK;
}

int EmcFlowTree::End(PHCompositeNode * /*topNode*/)
{
  PHTFileServer::get().cd(m_outputfile);
  m_tree->Write();
  PHTFileServer::get().close();
  return Fun4AllReturnCodes::EVENT_OK;
}
