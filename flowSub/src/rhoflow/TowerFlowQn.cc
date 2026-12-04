#include "TowerFlowQn.h"

#include <cmath>

void TowerFlowQn::identify(std::ostream &os) const
{
  os << "TowerFlowQn: valid " << m_valid << ", seeds " << m_nseed << ", rings " << m_nrings << ", masked " << m_masked;
  for (int n = 1; n <= kMaxHarmonic; ++n)
  {
    os << ", q" << n << " = (" << m_qx[n - 1] << ", " << m_qy[n - 1] << ")";
  }
  os << std::endl;
}

void TowerFlowQn::Reset()
{
  m_valid = false;
  m_qx.fill(0);
  m_qy.fill(0);
  m_nseed = 0;
  m_nrings = 0;
  m_masked = 0;
}

float TowerFlowQn::modulation(const float phi, const unsigned int harmonics) const
{
  if (!m_valid)
  {
    return 1;
  }
  double mod = 1;
  for (int n = 1; n <= kMaxHarmonic; ++n)
  {
    if (harmonics & (1U << (n - 1)))
    {
      mod += 2 * ((m_qx[n - 1] * std::cos(n * phi)) + (m_qy[n - 1] * std::sin(n * phi)));
    }
  }
  return static_cast<float>(mod);
}
