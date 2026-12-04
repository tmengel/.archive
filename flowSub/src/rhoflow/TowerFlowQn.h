#ifndef RHOFLOW_TOWERFLOWQN_H
#define RHOFLOW_TOWERFLOWQN_H

//===========================================================
/// \file TowerFlowQn.h
/// \brief Event-by-event flow modulation of the calorimeter UE: q_n, n = 1 .. kMaxHarmonic
//===========================================================

#include <phool/PHObject.h>

#include <array>
#include <iostream>

/// UE(phi) = UE_0 (1 + 2 sum_n [qx_n cos(n phi) + qy_n sin(n phi)]), filled by TowerRhoFlowToBackground (the EMCal
/// ring-fit estimator). q_n = 0 for harmonics that were not fitted; is_valid() false if the estimate failed (no ring
/// fitted), in which case the UE is not modulated.
class TowerFlowQn : public PHObject
{
 public:
  static constexpr int kMaxHarmonic = 6;

  TowerFlowQn() = default;
  ~TowerFlowQn() override = default;

  void identify(std::ostream &os = std::cout) const override;
  void Reset() override;
  int isValid() const override { return m_valid ? 1 : 0; }

  void set_valid(bool b) { m_valid = b; }
  void set_q(int n, float qx, float qy)
  {
    if (n >= 1 && n <= kMaxHarmonic)
    {
      m_qx[n - 1] = qx;
      m_qy[n - 1] = qy;
    }
  }
  void set_nseed(int n) { m_nseed = n; }
  void set_nrings(int n) { m_nrings = n; }
  void set_masked_fraction(float f) { m_masked = f; }

  bool is_valid() const { return m_valid; }
  float get_qx(int n) const { return (n >= 1 && n <= kMaxHarmonic) ? m_qx[n - 1] : 0; }
  float get_qy(int n) const { return (n >= 1 && n <= kMaxHarmonic) ? m_qy[n - 1] : 0; }
  int get_nseed() const { return m_nseed; }
  int get_nrings() const { return m_nrings; }
  float get_masked_fraction() const { return m_masked; }
  /// 1 + 2 sum_{n in harmonics} [qx_n cos(n phi) + qy_n sin(n phi)], harmonics as a bit mask (bit n - 1 = harmonic n)
  float modulation(float phi, unsigned int harmonics) const;

 private:
  bool m_valid{false};
  std::array<float, kMaxHarmonic> m_qx{};
  std::array<float, kMaxHarmonic> m_qy{};
  int m_nseed{0};
  int m_nrings{0};
  float m_masked{0};

  ClassDefOverride(TowerFlowQn, 1);
};

#endif
