#ifndef JETBACKGROUND_TOWERFLOWQN_H
#define JETBACKGROUND_TOWERFLOWQN_H

//===========================================================
/// \file TowerFlowQn.h
/// \brief Event-by-event flow modulation of the calorimeter UE: q_n, Psi_n and v_n per harmonic
//===========================================================

#include <phool/PHObject.h>

#include <cmath>
#include <iostream>

/// Filled by DetermineTowerFlow; read by SubtractTowers (set_flow_source(FLOW_QN)).
///
/// For every harmonic n = 1 .. kMaxHarmonic:
///   q_n = (qx_n, qy_n)  the measured calorimeter flow vector, sum E e^{i n phi} / sum E over the fitted rings
///   psi_n               the event-plane angle used for the modulation (from q_n, the sEPD, or the seed jets)
///   v_n                 the modulation amplitude with respect to psi_n: |q_n| when psi_n comes from q_n itself,
///                       else the projection qx_n cos(n psi_n) + qy_n sin(n psi_n)
/// The UE of a tower at azimuth phi is UE_0 x (1 + 2 sum_n v_n cos n(phi - psi_n)) over the harmonics the
/// subtraction is configured to use. is_valid() is false when the estimate failed (no ring fitted, or no event plane
/// from the requested source): the subtraction then applies no modulation.
class TowerFlowQn : public PHObject
{
 public:
  static constexpr int kMaxHarmonic = 6;

  enum PsiSource
  {
    PSI_NONE = 0,
    PSI_CALO = 1,   // psi_n = arg(q_n) / n of the fitted towers
    PSI_SEPD = 2,   // psi_n = sEPD north + south shifted event plane of order n (EventplaneinfoMap)
    PSI_SEEDS = 3   // psi_n from the background jets of the seed-jet node (sum pT e^{i n phi} / sum pT)
  };

  ~TowerFlowQn() override = default;

  void identify(std::ostream &os = std::cout) const override { os << "TowerFlowQn base class" << std::endl; }
  int isValid() const override { return 0; }

  virtual void set_valid(bool /*b*/) {}
  virtual bool is_valid() const { return false; }

  virtual void set_q(int /*n*/, float /*qx*/, float /*qy*/) {}
  virtual float get_qx(int /*n*/) const { return 0; }
  virtual float get_qy(int /*n*/) const { return 0; }
  virtual float get_q_magnitude(int n) const { return std::hypot(get_qx(n), get_qy(n)); }

  virtual void set_psi(int /*n*/, float /*psi*/) {}
  virtual float get_psi(int /*n*/) const { return NAN; }
  virtual void set_v(int /*n*/, float /*v*/) {}
  virtual float get_v(int /*n*/) const { return 0; }

  virtual void set_psi_source(int /*source*/) {}
  virtual int get_psi_source() const { return PSI_NONE; }
  /// harmonics that were measured, bit n - 1 = harmonic n
  virtual void set_harmonics(unsigned int /*mask*/) {}
  virtual unsigned int get_harmonics() const { return 0; }

  // diagnostics
  virtual void set_nseed(int /*n*/) {}
  virtual int get_nseed() const { return 0; }
  virtual void set_nrings(int /*n*/) {}
  virtual int get_nrings() const { return 0; }
  virtual void set_masked_fraction(float /*f*/) {}
  virtual float get_masked_fraction() const { return 0; }
  virtual void set_sumE(float /*e*/) {}
  virtual float get_sumE() const { return 0; }

  /// 1 + 2 sum_{n in harmonics} v_n cos n(phi - psi_n); 1 if not valid. Not clamped: the caller decides.
  virtual float modulation(float phi, unsigned int harmonics) const
  {
    if (!is_valid())
    {
      return 1;
    }
    double mod = 1;
    for (int n = 1; n <= kMaxHarmonic; ++n)
    {
      if ((harmonics & (1U << (n - 1))) && std::isfinite(get_psi(n)))
      {
        mod += 2 * get_v(n) * std::cos(n * (phi - get_psi(n)));
      }
    }
    return static_cast<float>(mod);
  }

 protected:
  TowerFlowQn() = default;

 private:
  ClassDefOverride(TowerFlowQn, 1);
};

#endif
