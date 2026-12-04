#ifndef JETBACKGROUND_CALOFLOWV1_H
#define JETBACKGROUND_CALOFLOWV1_H

#include "CaloFlow.h"

#include <iostream>
#include <vector>

class CaloFlowv1 : public CaloFlow
{
 public:
  CaloFlowv1();
  ~CaloFlowv1() override = default;

  void identify(std::ostream &os = std::cout) const override;
  void Reset() override;
  int isValid() const override { return 1; }

  void set_psi2(float psi2) override { m_psi2 = psi2; }
  float get_psi2() const override { return m_psi2; }
  void set_psi2_source(int source) override { m_psi2_source = source; }
  int get_psi2_source() const override { return m_psi2_source; }
  void set_flow_failure_flag(bool b) override { m_flow_failure = b; }
  bool get_flow_failure_flag() const override { return m_flow_failure; }

  void set_v2(int layer, float v2) override;
  float get_v2(int layer) const override;
  void set_q2(int layer, int region, float q2x, float q2y) override;
  float get_q2x(int layer, int region = FULL) const override;
  float get_q2y(int layer, int region = FULL) const override;
  void set_q2_error(int layer, float err) override;
  float get_q2_error(int layer) const override;
  void set_sumE(int layer, float sumE) override;
  float get_sumE(int layer) const override;
  void set_nTowers(int layer, int n) override;
  int get_nTowers(int layer) const override;
  void set_nTowersMasked(int layer, int n) override;
  int get_nTowersMasked(int layer) const override;
  void set_nRings(int layer, int n) override;
  int get_nRings(int layer) const override;

  void set_mask(int shape, float radius) override
  {
    m_mask_shape = shape;
    m_mask_radius = radius;
  }
  int get_mask_shape() const override { return m_mask_shape; }
  float get_mask_radius() const override { return m_mask_radius; }
  void set_nIterations(int n) override { m_niterations = n; }
  int get_nIterations() const override { return m_niterations; }
  void set_converged(bool b) override { m_converged = b; }
  bool get_converged() const override { return m_converged; }

  void add_exclusion(float eta, float phi, float et, float significance, int source) override;
  void clear_exclusions() override;
  size_t get_nExclusions() const override { return m_excl_eta.size(); }
  float get_exclusion_eta(size_t i) const override { return i < m_excl_eta.size() ? m_excl_eta[i] : NAN; }
  float get_exclusion_phi(size_t i) const override { return i < m_excl_phi.size() ? m_excl_phi[i] : NAN; }
  float get_exclusion_et(size_t i) const override { return i < m_excl_et.size() ? m_excl_et[i] : NAN; }
  float get_exclusion_significance(size_t i) const override { return i < m_excl_sig.size() ? m_excl_sig[i] : NAN; }
  int get_exclusion_source(size_t i) const override { return i < m_excl_src.size() ? m_excl_src[i] : -1; }

  void set_qn(int layer, int n, float qx, float qy) override;
  float get_qnx(int layer, int n) const override;
  float get_qny(int layer, int n) const override;

  void add_ring(int layer, int ieta, float eta, float a, int nused, bool fitted) override;
  size_t get_nRingRecords() const override { return m_ring_layer.size(); }
  int get_ring_layer(size_t i) const override { return i < m_ring_layer.size() ? m_ring_layer[i] : -1; }
  int get_ring_ieta(size_t i) const override { return i < m_ring_ieta.size() ? m_ring_ieta[i] : -1; }
  float get_ring_eta(size_t i) const override { return i < m_ring_eta.size() ? m_ring_eta[i] : NAN; }
  float get_ring_a(size_t i) const override { return i < m_ring_a.size() ? m_ring_a[i] : NAN; }
  int get_ring_nused(size_t i) const override { return i < m_ring_nused.size() ? m_ring_nused[i] : 0; }
  bool get_ring_fitted(size_t i) const override { return i < m_ring_fitted.size() && m_ring_fitted[i]; }

  void add_region_tower(int region, int layer, int channel, float e, float ue) override;
  size_t get_nRegionTowers() const override { return m_rt_region.size(); }
  int get_region_tower_region(size_t i) const override { return i < m_rt_region.size() ? m_rt_region[i] : -1; }
  int get_region_tower_layer(size_t i) const override { return i < m_rt_layer.size() ? m_rt_layer[i] : -1; }
  int get_region_tower_channel(size_t i) const override { return i < m_rt_channel.size() ? m_rt_channel[i] : -1; }
  float get_region_tower_e(size_t i) const override { return i < m_rt_e.size() ? m_rt_e[i] : NAN; }
  float get_region_tower_ue(size_t i) const override { return i < m_rt_ue.size() ? m_rt_ue[i] : NAN; }

 private:
  static bool valid_layer(int layer) { return layer >= 0 && layer < NLAYER; }
  static bool valid_region(int region) { return region >= 0 && region < NREGION; }

  float m_psi2{NAN};
  int m_psi2_source{PSI2_NONE};
  bool m_flow_failure{true};

  float m_v2[NLAYER]{};
  float m_q2x[NLAYER][NREGION]{};
  float m_q2y[NLAYER][NREGION]{};
  float m_q2_error[NLAYER]{};
  float m_sumE[NLAYER]{};
  int m_ntowers[NLAYER]{};
  int m_ntowers_masked[NLAYER]{};
  int m_nrings[NLAYER]{};

  int m_mask_shape{MASK_CONE};
  float m_mask_radius{0};
  int m_niterations{0};
  bool m_converged{false};

  std::vector<float> m_excl_eta;
  std::vector<float> m_excl_phi;
  std::vector<float> m_excl_et;
  std::vector<float> m_excl_sig;
  std::vector<int> m_excl_src;

  float m_qnx[NLAYER][kMaxQn + 1]{};
  float m_qny[NLAYER][kMaxQn + 1]{};

  std::vector<int> m_ring_layer;
  std::vector<int> m_ring_ieta;
  std::vector<float> m_ring_eta;
  std::vector<float> m_ring_a;
  std::vector<int> m_ring_nused;
  std::vector<char> m_ring_fitted;

  std::vector<int> m_rt_region;
  std::vector<int> m_rt_layer;
  std::vector<int> m_rt_channel;
  std::vector<float> m_rt_e;
  std::vector<float> m_rt_ue;

  ClassDefOverride(CaloFlowv1, 2);
};

#endif
