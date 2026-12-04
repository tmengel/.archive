#include "CaloFlowv1.h"

#include <cmath>
#include <iostream>

CaloFlowv1::CaloFlowv1()
{
  CaloFlowv1::Reset();
}

void CaloFlowv1::Reset()
{
  m_psi2 = NAN;
  m_psi2_source = PSI2_NONE;
  m_flow_failure = true;
  for (int l = 0; l < NLAYER; ++l)
  {
    m_v2[l] = NAN;
    for (int r = 0; r < NREGION; ++r)
    {
      m_q2x[l][r] = NAN;
      m_q2y[l][r] = NAN;
    }
    m_q2_error[l] = NAN;
    m_sumE[l] = NAN;
    m_ntowers[l] = 0;
    m_ntowers_masked[l] = 0;
    m_nrings[l] = 0;
  }
  m_mask_shape = MASK_CONE;
  m_mask_radius = 0;
  m_niterations = 0;
  m_converged = false;
  clear_exclusions();
  for (int l = 0; l < NLAYER; ++l)
  {
    for (int n = 0; n <= kMaxQn; ++n)
    {
      m_qnx[l][n] = NAN;
      m_qny[l][n] = NAN;
    }
  }
  m_ring_layer.clear();
  m_ring_ieta.clear();
  m_ring_eta.clear();
  m_ring_a.clear();
  m_ring_nused.clear();
  m_ring_fitted.clear();
  m_rt_region.clear();
  m_rt_layer.clear();
  m_rt_channel.clear();
  m_rt_e.clear();
  m_rt_ue.clear();
}

void CaloFlowv1::set_qn(int layer, int n, float qx, float qy)
{
  if (valid_layer(layer) && n >= 1 && n <= kMaxQn)
  {
    m_qnx[layer][n] = qx;
    m_qny[layer][n] = qy;
  }
}

float CaloFlowv1::get_qnx(int layer, int n) const
{
  return (valid_layer(layer) && n >= 1 && n <= kMaxQn) ? m_qnx[layer][n] : NAN;
}

float CaloFlowv1::get_qny(int layer, int n) const
{
  return (valid_layer(layer) && n >= 1 && n <= kMaxQn) ? m_qny[layer][n] : NAN;
}

void CaloFlowv1::add_ring(int layer, int ieta, float eta, float a, int nused, bool fitted)
{
  m_ring_layer.push_back(layer);
  m_ring_ieta.push_back(ieta);
  m_ring_eta.push_back(eta);
  m_ring_a.push_back(a);
  m_ring_nused.push_back(nused);
  m_ring_fitted.push_back(fitted ? 1 : 0);
}

void CaloFlowv1::add_region_tower(int region, int layer, int channel, float e, float ue)
{
  m_rt_region.push_back(region);
  m_rt_layer.push_back(layer);
  m_rt_channel.push_back(channel);
  m_rt_e.push_back(e);
  m_rt_ue.push_back(ue);
}

void CaloFlowv1::identify(std::ostream &os) const
{
  static const char *names[NLAYER] = {"CEMC", "HCALIN", "HCALOUT", "ALL"};
  os << "CaloFlowv1: Psi2 = " << m_psi2 << " (source " << m_psi2_source << "), flow failure = " << m_flow_failure << std::endl;
  for (int l = 0; l < NLAYER; ++l)
  {
    os << "  " << names[l] << ": v2 = " << m_v2[l]
       << ", q2 = (" << m_q2x[l][FULL] << ", " << m_q2y[l][FULL] << ") +- " << m_q2_error[l]
       << ", own Psi2 = " << get_psi2_calo(l)
       << ", sumE = " << m_sumE[l] << ", towers used / masked = " << m_ntowers[l] << " / " << m_ntowers_masked[l]
       << ", rings = " << m_nrings[l] << std::endl;
  }
  os << "  mask shape " << m_mask_shape << " radius " << m_mask_radius
     << ", iterations " << m_niterations << (m_converged ? " (converged)" : " (not converged)")
     << ", " << m_excl_eta.size() << " excluded regions" << std::endl;
  for (size_t i = 0; i < m_excl_eta.size(); ++i)
  {
    os << "    eta / phi = " << m_excl_eta[i] << " / " << m_excl_phi[i] << ", E_T = " << m_excl_et[i]
       << ", significance = " << m_excl_sig[i] << ", source = " << m_excl_src[i] << std::endl;
  }
}

void CaloFlowv1::set_v2(int layer, float v2)
{
  if (valid_layer(layer))
  {
    m_v2[layer] = v2;
  }
}

float CaloFlowv1::get_v2(int layer) const
{
  return valid_layer(layer) ? m_v2[layer] : NAN;
}

void CaloFlowv1::set_q2(int layer, int region, float q2x, float q2y)
{
  if (valid_layer(layer) && valid_region(region))
  {
    m_q2x[layer][region] = q2x;
    m_q2y[layer][region] = q2y;
  }
}

float CaloFlowv1::get_q2x(int layer, int region) const
{
  return (valid_layer(layer) && valid_region(region)) ? m_q2x[layer][region] : NAN;
}

float CaloFlowv1::get_q2y(int layer, int region) const
{
  return (valid_layer(layer) && valid_region(region)) ? m_q2y[layer][region] : NAN;
}

void CaloFlowv1::set_q2_error(int layer, float err)
{
  if (valid_layer(layer))
  {
    m_q2_error[layer] = err;
  }
}

float CaloFlowv1::get_q2_error(int layer) const
{
  return valid_layer(layer) ? m_q2_error[layer] : NAN;
}

void CaloFlowv1::set_sumE(int layer, float sumE)
{
  if (valid_layer(layer))
  {
    m_sumE[layer] = sumE;
  }
}

float CaloFlowv1::get_sumE(int layer) const
{
  return valid_layer(layer) ? m_sumE[layer] : NAN;
}

void CaloFlowv1::set_nTowers(int layer, int n)
{
  if (valid_layer(layer))
  {
    m_ntowers[layer] = n;
  }
}

int CaloFlowv1::get_nTowers(int layer) const
{
  return valid_layer(layer) ? m_ntowers[layer] : 0;
}

void CaloFlowv1::set_nTowersMasked(int layer, int n)
{
  if (valid_layer(layer))
  {
    m_ntowers_masked[layer] = n;
  }
}

int CaloFlowv1::get_nTowersMasked(int layer) const
{
  return valid_layer(layer) ? m_ntowers_masked[layer] : 0;
}

void CaloFlowv1::set_nRings(int layer, int n)
{
  if (valid_layer(layer))
  {
    m_nrings[layer] = n;
  }
}

int CaloFlowv1::get_nRings(int layer) const
{
  return valid_layer(layer) ? m_nrings[layer] : 0;
}

void CaloFlowv1::add_exclusion(float eta, float phi, float et, float significance, int source)
{
  m_excl_eta.push_back(eta);
  m_excl_phi.push_back(phi);
  m_excl_et.push_back(et);
  m_excl_sig.push_back(significance);
  m_excl_src.push_back(source);
}

void CaloFlowv1::clear_exclusions()
{
  m_excl_eta.clear();
  m_excl_phi.clear();
  m_excl_et.clear();
  m_excl_sig.clear();
  m_excl_src.clear();
}
