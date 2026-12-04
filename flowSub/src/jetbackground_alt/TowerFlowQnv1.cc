#include "TowerFlowQnv1.h"

#include <cmath>

void TowerFlowQnv1::identify(std::ostream &os) const
{
  os << "TowerFlowQnv1: valid " << m_valid << ", psi source " << m_psi_source << ", harmonics 0x" << std::hex << m_harmonics << std::dec
     << ", seeds " << m_nseed << ", rings " << m_nrings << ", masked " << m_masked << ", sumE " << m_sumE;
  for (int n = 1; n <= kMaxHarmonic; ++n)
  {
    if (m_harmonics & (1U << (n - 1)))
    {
      os << "; n = " << n << ": q = (" << m_qx[n - 1] << ", " << m_qy[n - 1] << "), psi = " << m_psi[n - 1] << ", v = " << m_v[n - 1];
    }
  }
  os << std::endl;
}

void TowerFlowQnv1::Reset()
{
  m_valid = false;
  m_qx.fill(0);
  m_qy.fill(0);
  m_psi.fill(NAN);
  m_v.fill(0);
  m_psi_source = PSI_NONE;
  m_harmonics = 0;
  m_nseed = 0;
  m_nrings = 0;
  m_masked = 0;
  m_sumE = 0;
}
