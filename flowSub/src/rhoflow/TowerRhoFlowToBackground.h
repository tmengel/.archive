#ifndef RHOFLOW_TOWERRHOFLOWTOBACKGROUND_H
#define RHOFLOW_TOWERRHOFLOWTOBACKGROUND_H

//===========================================================
/// \file TowerRhoFlowToBackground.h
/// \brief TowerRhoToBackground (jstg03 rho UE, calibrated) plus the event-by-event EMCal flow modulation
//===========================================================

#include <jetbackground/TowerRhoToBackground.h>

#include <globalvertex/GlobalVertex.h>

#include <array>
#include <complex>
#include <cstdint>
#include <string>
#include <utility>
#include <vector>

class PHCompositeNode;

/// The rho UE per (layer, eta strip) of TowerRhoToBackground (unchanged: same rho nodes, same calibration), and the
/// flow modulation of the UE measured on the native EMCal towers with the estimator recommended by the EMCal-only
/// study (flowSub/crosschecks/uecomp README section 8, EmcFlowTree configuration 14):
///   1. ring fit of every EMCal eta ring (good towers; ring used if >= 50 % of its towers remain):
///      E(phi) = a + sum_{n=1..N} [c_n cos(n phi) + s_n sin(n phi)], N = 4; the ring constants a are the ring means;
///   2. seeds: local maxima above T = 8 GeV of the UE-subtracted E_T (E - a) / cosh(eta) summed within dR < 0.2 of each
///      tower (vertex-corrected ring eta);
///   3. mask the towers within R = 0.2 of the seeds and refit: q_n = sum_k N_k (c_n - i s_n)_k / (2 sum_k N_k a_k)
///      (q_n = 0 if |q_n| > 0.5 or not finite); optionally further iterations with seeds against the modulated UE.
/// Output: v2 = |q_2| and Psi2 = arg(q_2) / 2 in the TowerBackground (SubtractTowers with flow modulation then applies
/// the n = 2 term), and every q_n in a TowerFlowQn node for SubtractTowersFlowN (any set of harmonics). The flow
/// failure flag of the TowerBackground is set when no ring was fitted.
class TowerRhoFlowToBackground : public TowerRhoToBackground
{
 public:
  explicit TowerRhoFlowToBackground(const std::string &name = "TowerRhoFlowToBackground")
    : TowerRhoToBackground(name)
  {
  }

  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;
  int End(PHCompositeNode *topNode) override;

  // hide the base setters to keep a copy of the names this class needs as well
  void set_background_node(const std::string &name)
  {
    m_bkg_node = name;
    TowerRhoToBackground::set_background_node(name);
  }
  void set_vertex_type(const GlobalVertex::VTXTYPE type)
  {
    m_vtx_type = type;
    m_use_vtx_type = true;
    TowerRhoToBackground::set_vertex_type(type);
  }

  // ---- flow estimator
  void set_flow_node(const std::string &name) { m_flow_node = name; }
  /// native EMCal towers (TowerInfo) and their geometry
  void set_emcal_tower_node(const std::string &name) { m_emc_node = name; }
  void set_emcal_geom_node(const std::string &name) { m_emc_geom_node = name; }
  void set_max_harmonic(int n) { m_nh = n; }  // 2 .. TowerFlowQn::kMaxHarmonic
  void set_seed_threshold(float et) { m_seed_et = et; }
  void set_seed_window(float r) { m_seed_window = r; }
  void set_mask_radius(float r) { m_mask_r = r; }
  /// 1: seeds against the ring means (default); 2: also seeds against the modulated UE of iteration 1, then refit
  void set_iterations(int n) { m_iterations = n; }
  /// false: v2 = Psi2 = 0 in the TowerBackground (TowerFlowQn is still filled)
  void set_fill_background_flow(bool b) { m_fill_bkg_flow = b; }

 private:
  using cplx = std::complex<double>;
  using QN = std::vector<cplx>;  // index 1 .. m_nh

  int cache_geometry(PHCompositeNode *topNode);
  void fill_event_geometry(float zvtx);
  QN ring_fit(const std::vector<float> &e, const std::vector<unsigned char> &mask, std::vector<double> *ring_a, int *nrings) const;
  std::vector<int> find_seeds(const std::vector<float> &e, const std::vector<double> &ring_a, const QN &q) const;
  void mask_cones(const std::vector<int> &seeds, std::vector<unsigned char> &mask) const;

  std::string m_bkg_node{"TowerInfoBackground_Rho"};
  GlobalVertex::VTXTYPE m_vtx_type{GlobalVertex::UNDEFINED};
  bool m_use_vtx_type{false};
  std::string m_flow_node{"TowerFlowQn_Rho"};
  std::string m_emc_node{"TOWERINFO_CALIB_CEMC"};
  std::string m_emc_geom_node{"TOWERGEOM_CEMC"};
  int m_nh{4};
  float m_seed_et{8};
  float m_seed_window{0.2};
  float m_mask_r{0.2};
  int m_iterations{1};
  bool m_fill_bkg_flow{true};

  // native EMCal geometry: per channel ring / phi bins and phi; per ring the uncorrected and the vertex-corrected eta
  bool m_geom_cached{false};
  int m_neta{0};
  int m_nphi{0};
  float m_radius{0};
  std::vector<int> m_ieta;
  std::vector<int> m_iphi;
  std::vector<float> m_phi;
  std::vector<float> m_eta0;
  std::vector<float> m_etac;
  std::vector<float> m_icosh;
  std::vector<std::vector<int>> m_rings;      // channels per ring
  std::vector<std::vector<int>> m_window_nb;  // per channel: channels within the seed window

  // counters
  uint64_t m_n_flow{0};
  uint64_t m_n_flow_failed{0};
  double m_sum_nseed{0};
  double m_sum_masked{0};
};

#endif
