#ifndef JETBACKGROUND_TOWERFLOWQNV1_H
#define JETBACKGROUND_TOWERFLOWQNV1_H

#include "TowerFlowQn.h"

#include <array>
#include <iostream>

class TowerFlowQnv1 : public TowerFlowQn
{
 public:
  TowerFlowQnv1() = default;
  ~TowerFlowQnv1() override = default;

  void identify(std::ostream &os = std::cout) const override;
  void Reset() override;
  int isValid() const override { return 1; }

  void set_valid(bool b) override { m_valid = b; }
  bool is_valid() const override { return m_valid; }

  void set_q(int n, float qx, float qy) override
  {
    if (ok(n))
    {
      m_qx[n - 1] = qx;
      m_qy[n - 1] = qy;
    }
  }
  float get_qx(int n) const override { return ok(n) ? m_qx[n - 1] : 0; }
  float get_qy(int n) const override { return ok(n) ? m_qy[n - 1] : 0; }

  void set_psi(int n, float psi) override
  {
    if (ok(n))
    {
      m_psi[n - 1] = psi;
    }
  }
  float get_psi(int n) const override { return ok(n) ? m_psi[n - 1] : NAN; }
  void set_v(int n, float v) override
  {
    if (ok(n))
    {
      m_v[n - 1] = v;
    }
  }
  float get_v(int n) const override { return ok(n) ? m_v[n - 1] : 0; }

  void set_psi_source(int source) override { m_psi_source = source; }
  int get_psi_source() const override { return m_psi_source; }
  void set_harmonics(unsigned int mask) override { m_harmonics = mask; }
  unsigned int get_harmonics() const override { return m_harmonics; }

  void set_nseed(int n) override { m_nseed = n; }
  int get_nseed() const override { return m_nseed; }
  void set_nrings(int n) override { m_nrings = n; }
  int get_nrings() const override { return m_nrings; }
  void set_masked_fraction(float f) override { m_masked = f; }
  float get_masked_fraction() const override { return m_masked; }
  void set_sumE(float e) override { m_sumE = e; }
  float get_sumE() const override { return m_sumE; }

 private:
  static bool ok(int n) { return n >= 1 && n <= kMaxHarmonic; }

  bool m_valid{false};
  std::array<float, kMaxHarmonic> m_qx{};
  std::array<float, kMaxHarmonic> m_qy{};
  std::array<float, kMaxHarmonic> m_psi{};
  std::array<float, kMaxHarmonic> m_v{};
  int m_psi_source{PSI_NONE};
  unsigned int m_harmonics{0};
  int m_nseed{0};
  int m_nrings{0};
  float m_masked{0};
  float m_sumE{0};

  ClassDefOverride(TowerFlowQnv1, 1);
};

#endif
