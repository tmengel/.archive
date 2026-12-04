#include "TowerRhov1.h"

#include <cstdlib>

TowerRhov1::TowerRhov1()
  : m_tower_rho(0)
  , m_tower_sigma(0)
  , m_rho_method_type(TowerRho::Method::NONE)
{
}

void TowerRhov1::identify(std::ostream& os) const
{
  os << "TowerRhov1: " << std::endl;
  os << "\t method: " << get_method_string(m_rho_method_type) << std::endl;
  os << "\trho = " << m_tower_rho << ", sigma(rho) = " << m_tower_sigma << std::endl;
  os << "\teta profile = " << m_eta_profile << " with " << m_eta_weights.size() << " ring weights" << std::endl;
  os << "===============================";
  return;
}

float TowerRhov1::get_eta_weight(int ieta, bool *valid) const
{
  const bool ok = (m_eta_profile != TowerRho::EtaProfile::ETA_FLAT) && ieta >= 0 &&
                  ieta < static_cast<int>(m_eta_weights.size());
  if (valid)
  {
    *valid = ok;
  }
  return ok ? m_eta_weights[ieta] : 1.0F;
}

void TowerRhov1::set_method(TowerRho::Method method)
{
  get_method_string(method);
  m_rho_method_type = method;
  return;
}

std::string TowerRhov1::get_method_string(TowerRho::Method method)
{
  switch (method)
  {
  case TowerRho::Method::NONE:
    return "NONE";
    break;
  case TowerRho::Method::AREA:
    return "AREA";
    break;
  case TowerRho::Method::MULT:
    return "MULT";
    break;
  default:
    std::cout << "ERROR: rho method not recognized" << std::endl;
    std::cout << "rho method must be 1 (area) or 2 (mult)" << std::endl;
    exit(-1);
  }
  return "NONE";
}
