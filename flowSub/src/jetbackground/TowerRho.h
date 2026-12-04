#ifndef JETBACKGROUND_TOWERRHO_H
#define JETBACKGROUND_TOWERRHO_H

//===========================================================
/// \file TowerRho.h
/// \brief PHObject to store rho and sigma for calorimeter towers on an event-by-event basis
/// \author Tanner Mengel
//===========================================================

#include <jetbase/Jet.h>

#include <phool/PHObject.h>

#include <iostream>
#include <vector>

class TowerRho : public PHObject
{
 public:
  // enum for method of rho calculation
  enum Method
  {
    NONE = 0,
    AREA = 1,
    MULT = 2
  };

  // How the per-eta-ring weights stored with rho were obtained (see
  // DetermineTowerRho::set_eta_profile). UE per tower = rho * cosh(eta_corr) * w[ieta].
  enum EtaProfile
  {
    ETA_FLAT = 0,      // no weights stored: w = 1
    ETA_STRIP = 1,     // this event's unmasked ring-average E_T, normalized to the layer average
    ETA_REGIONAL = 2   // median of the rho quantity over jets near each ring, divided by rho
  };

  ~TowerRho() override {};

  void identify(std::ostream &os = std::cout) const override { os << "TowerRho base class" << std::endl; };
  int isValid() const override { return 0; }

  // setters
  virtual void set_rho(float /*rho*/) {}
  virtual void set_sigma(float /*sigma*/) {}
  virtual void set_method(TowerRho::Method /*rho_method*/) {}

  // getters
  virtual float get_rho() { return 0; }
  virtual float get_sigma() { return 0; }
  virtual TowerRho::Method get_method() { return Method::NONE; }

  // event-by-event eta weights (one per tower eta ring), filled by DetermineTowerRho
  virtual void set_eta_weights(TowerRho::EtaProfile /*profile*/, const std::vector<float> & /*weights*/) {}
  virtual TowerRho::EtaProfile get_eta_profile() const { return EtaProfile::ETA_FLAT; }
  virtual unsigned int get_n_eta_weights() const { return 0; }
  // returns 1 and sets *valid = false when no weight is stored for this ring
  virtual float get_eta_weight(int /*ieta*/, bool *valid = nullptr) const
  {
    if (valid)
    {
      *valid = false;
    }
    return 1.0;
  }

 protected:
  TowerRho() {}  // ctor

 private:
  ClassDefOverride(TowerRho, 1);
};

#endif  // JETBACKGROUND_TOWERRHO_H
