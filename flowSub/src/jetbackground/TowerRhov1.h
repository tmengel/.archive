#ifndef JETBACKGROUND_TOWERRHOV1_H
#define JETBACKGROUND_TOWERRHOV1_H

//===========================================================
/// \file TowerRhov1.h
/// \brief updated TowerRho class with method and sigma
/// \author Tanner Mengel
//===========================================================

#include "TowerRho.h"

#include <vector>

class TowerRhov1 : public TowerRho
{
 public:
  TowerRhov1();
  ~TowerRhov1() override = default;

  void identify(std::ostream &os = std::cout) const override;
  void Reset() override {}  // new in v1
  int isValid() const override { return 1; }

  // setters
  void set_rho(float rho) override { m_tower_rho = rho; }
  void set_sigma(float sigma) override { m_tower_sigma = sigma; }
  void set_method(TowerRho::Method method) override;

  // getters
  float get_rho() override { return m_tower_rho; }
  float get_sigma() override { return m_tower_sigma; }
  TowerRho::Method get_method() override { return m_rho_method_type; }

  // event-by-event eta weights (new in class version 2)
  void set_eta_weights(TowerRho::EtaProfile profile, const std::vector<float> &weights) override
  {
    m_eta_profile = profile;
    m_eta_weights = weights;
  }
  TowerRho::EtaProfile get_eta_profile() const override { return m_eta_profile; }
  unsigned int get_n_eta_weights() const override { return m_eta_weights.size(); }
  float get_eta_weight(int ieta, bool *valid = nullptr) const override;

  // static method to string conversion
  static std::string get_method_string(TowerRho::Method method);  // new in v1

 private:
  float m_tower_rho{0};                                        // momentum density
  float m_tower_sigma{0};                                      // sigma of momentum density
  TowerRho::Method m_rho_method_type{TowerRho::Method::NONE};  // method of rho calculation
  TowerRho::EtaProfile m_eta_profile{TowerRho::EtaProfile::ETA_FLAT};
  std::vector<float> m_eta_weights{};                          // one per tower eta ring

  ClassDefOverride(TowerRhov1, 2);
};

#endif  // JETBACKGROUND_TOWERRHOV1_H
