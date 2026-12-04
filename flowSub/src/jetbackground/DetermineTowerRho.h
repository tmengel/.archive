/*!
 * \file DetermineTowerRho.h
 * \brief UE background rho calculator.
 * \author Tanner Mengel <tmengel@bnl.gov>
 * \version $Verison: 2.0.1 $
 * \date $Date: 02/01/2024. Revised 09/19/2024$
 */

#ifndef JETBACKGROUND_DETERMINETOWERHO_H
#define JETBACKGROUND_DETERMINETOWERHO_H

#include "TowerRho.h"

#include <fun4all/SubsysReco.h>

#include <iostream>
#include <string>
#include <vector>

class PHCompositeNode;
class JetInput;
class Jet;

namespace fastjet
{
  class PseudoJet;
  class Selector;
}  // namespace fastjet

class DetermineTowerRho : public SubsysReco
{
 public:
  DetermineTowerRho(const std::string &name = "DetermineTowerRho");
  ~DetermineTowerRho() override;

  // standard Fun4All methods
  int InitRun(PHCompositeNode *topNode) override;
  int process_event(PHCompositeNode *topNode) override;

  // add rho method (Area or Multiplicity)
  //
  // If jet_node is non-empty, the background jets that this method actually used
  // -- i.e. the ones surviving get_jet_selector() and contributing to the median
  // -- are additionally written to the node tree as a JetContainer under that
  // name, so they can be analysed downstream. The container also carries the
  // resulting rho via JetContainer::get_rho_median().
  //
  // If seed_node is non-empty, the jets this method EXCLUDED as seeds (the N
  // hardest, or the N hardest in flattened pT with set_seed_flattening) are written
  // the same way, so the accepted seeds can be analysed without re-deriving them.
  void add_method(TowerRho::Method rho_method, std::string output_node = "",
                  std::string jet_node = "", std::string seed_node = "");

  // Choose which four-vector is stored for the saved background jets.
  //   false (default) : rebuilt by summing the ORIGINAL constituent momenta.
  //                     This matches what FastJetAlgoSub writes, so the saved
  //                     jets are directly comparable to seed containers built
  //                     by JetReco.
  //   true            : the raw fastjet axis, i.e. built from constituents after
  //                     negative-energy towers were flipped to +1 MeV for
  //                     clustering. Note this is the axis the jet eta acceptance
  //                     cut is applied to, so it is the one that determines which
  //                     jets entered rho -- useful for studying that acceptance.
  // The two differ appreciably only for soft jets; see get_jet_selector().
  void set_save_fastjet_axis(const bool b) { m_save_fastjet_axis = b; }
  bool get_save_fastjet_axis() const { return m_save_fastjet_axis; }

  // inputs for estimating background
  void add_input(JetInput *input) { m_inputs.push_back(input); }
  void add_tower_input(JetInput *input) { add_input(input); }  // for backwards compatibility

  // set the jet algorithm used to cluster background jets
  // default is KT
  void set_algo(const Jet::ALGO algo) { m_bkgd_jet_algo = algo; }
  Jet::ALGO get_algo() const { return m_bkgd_jet_algo; }

  // set the jet algorithm parameter for background jets
  // default is 0.4
  void set_par(const float val) { m_par = val; }
  float get_par() { return m_par; }

  // Tower acceptance: towers whose VERTEX-CORRECTED |eta| exceeds this are not
  // clustered. Default: no cut, so the inputs are exactly what JetReco/FastJetAlgoSub
  // clusters (the external Kt_TowerInfo_HIRecoSeedsRaw_r04). Up to 2026-09 the default
  // was 1.1, which dropped an edge ring for |z_vtx| >~ 10 cm; set_abs_eta(1.1)
  // reproduces that.
  void set_abs_eta(const float val) { m_abs_input_eta_range = val; }
  float get_abs_eta() const { return m_abs_input_eta_range; }

  void set_tower_abs_eta(const float val) { set_abs_eta(val); }  // for backwards compatibility
  float get_tower_abs_eta() const { return get_abs_eta(); }      // for backwards compatibility

  // Jet acceptance, applied to the (negative-flipped) fastjet axis BEFORE the N
  // hardest are dropped. Default: no cut. Up to 2026-09 the default was
  // tower_abs_eta - R = 0.7; set_jet_abs_eta(0.7) reproduces that.
  void set_jet_abs_eta(float abseta) { m_abs_jet_eta_range = abseta; }
  float get_jet_abs_eta() const { return m_abs_jet_eta_range; }

  // set the number of hardest towers to omit
  // default is 2
  void set_omit_nhardest(const unsigned int val) { m_omit_nhardest = val; }
  unsigned int get_omit_nhardest() const { return m_omit_nhardest; }

  // set the ghost area
  // default is 0.01
  void set_ghost_area(const float val) { m_ghost_area = val; }
  float get_ghost_area() const { return m_ghost_area; }

  // set the minimum pT for jets accepted in the background estimation
  // default is off (VOID_CUT)
  void set_jet_min_pT(const float val) { m_jet_min_pT = val; }
  float get_jet_min_pT() const { return m_jet_min_pT; }

  // Event-by-event eta weights, stored with rho in the TowerRho node so that
  // SubtractTowersRhov1 and DetermineTowerBackgroundv1 can use them instead of a
  // calibration file (UE per tower = rho * cosh(eta_corr) * w[ieta]):
  //   ETA_FLAT     (default) no weights are stored
  //   ETA_STRIP    w = <E_T> of the unmasked towers in the ring / <E_T> of all unmasked
  //                towers of this instance. Masked = constituents of the N hardest jets
  //                (the seeds rho already excludes). Keeps the overall level at rho.
  //   ETA_REGIONAL w = median of the rho quantity (pT/N or pT/A) over the jets used for
  //                rho whose axis is within +-half_width in eta of the ring, / rho.
  // Meant for one-layer instances; rings are the tower eta bins of the input
  // container (24 for HCal-type and retowered EMCal inputs).
  void set_eta_profile(const TowerRho::EtaProfile p) { m_eta_profile = p; }
  TowerRho::EtaProfile get_eta_profile() const { return m_eta_profile; }
  void set_regional_half_width(const float val) { m_regional_half_width = val; }
  void set_regional_min_jets(const unsigned int n) { m_regional_min_jets = n; }

  // Seed flattening. Off (default): the seeds are the N jets with the highest
  // fastjet (negative-flipped) pT. On: a regional profile s[ieta] is first built
  // from ALL jets in the jet acceptance (median of the rho quantity near each ring
  // over the global median, the same estimator as ETA_REGIONAL, but before any jet
  // is excluded), and the seeds are the N jets with the highest
  //   |sum_i p_i / s[ring_i]|   (flipped constituent momenta),
  // i.e. the pT they would have if the UE were flat in eta. This keeps regions with
  // a higher UE response from supplying the seeds by fluctuation alone. The jets
  // themselves (clustering) are unchanged.
  void set_seed_flattening(const bool b) { m_seed_flattening = b; }
  bool get_seed_flattening() const { return m_seed_flattening; }

  // print settings
  void print_settings(std::ostream &os = std::cout);

 private:
  // variables
  std::vector<JetInput *> m_inputs{};
  std::vector<std::string> m_output_nodes{};
  std::vector<std::string> m_jet_output_nodes{};  // empty string = do not save jets
  std::vector<std::string> m_seed_output_nodes{};  // empty string = do not save seeds
  std::vector<TowerRho::Method> m_rho_methods{};

  bool m_save_fastjet_axis{false};

  Jet::ALGO m_bkgd_jet_algo{Jet::ALGO::KT};  // default is KT
  float m_par{0.4};                          // default is 0.4

  float m_abs_input_eta_range{-999.0};  // default is off
  unsigned int m_omit_nhardest{2};   // default is 2
  float m_ghost_area{0.01};          // default is 0.01

  const float VOID_CUT{-999.0};
  float m_jet_min_pT{-999.0};         // default is off
  float m_abs_jet_eta_range{-999.0};  // default is off

  TowerRho::EtaProfile m_eta_profile{TowerRho::EtaProfile::ETA_FLAT};
  float m_regional_half_width{0.5};
  unsigned int m_regional_min_jets{3};
  bool m_seed_flattening{false};

  // internal methods
  int CreateNodes(PHCompositeNode *topNode);

  // Write the background jets used for one rho method into its JetContainer node.
  // has_ghosts must be true only when the jets came from a ClusterSequenceArea,
  // since PseudoJet::is_pure_ghost() requires area information to be present.
  void FillJetContainer(PHCompositeNode *topNode, const std::string &node_name,
                        const std::vector<fastjet::PseudoJet> &fastjets,
                        const std::vector<float> &areas,
                        const std::vector<Jet *> &particles,
                        bool has_ghosts, float rho);

  static float CalcPercentile(const std::vector<float> &sorted_vec,
                              const float percentile, const float nempty);

  static void CalcMedianStd(const std::vector<float> &vec,
                            float n_empty_jets, float &median, float &std_dev);

  fastjet::Selector get_jet_selector() const;
  // the N hardest jets inside the jet acceptance: what rho excludes
  fastjet::Selector get_seed_selector() const;
  bool has_tower_eta_cut() const { return m_abs_input_eta_range > 0; }
  bool has_jet_eta_cut() const { return m_abs_jet_eta_range > 0; }

  // tower eta ring of an input particle, and the number of rings in its container
  // (-1 / 0 for inputs that are not TowerInfo towers)
  static int get_ring(Jet *particle, int &nrings);

  // the quantity rho is the median of, for one jet: |sum pT| / N_const (MULT) or
  // |sum pT| / area (AREA), from the original (unflipped) constituents. false = no value
  static bool jet_value(const fastjet::PseudoJet &fj, const std::vector<Jet *> &particles,
                        TowerRho::Method method, bool has_ghosts, float &value);

  // split the clustered jets into the ones used for rho and the excluded seeds
  void select_jets(const std::vector<fastjet::PseudoJet> &all_jets, const std::vector<Jet *> &particles,
                   TowerRho::Method method, bool has_ghosts,
                   std::vector<fastjet::PseudoJet> &used, std::vector<fastjet::PseudoJet> &seeds) const;

  // per-ring weights for set_eta_profile; empty = could not be determined this event
  std::vector<float> CalcStripWeights(const std::vector<Jet *> &particles,
                                      const std::vector<fastjet::PseudoJet> &seeds,
                                      bool has_ghosts) const;
  std::vector<float> CalcRegionalWeights(const std::vector<Jet *> &particles,
                                         const std::vector<float> &jet_eta,
                                         const std::vector<float> &jet_val, float rho) const;
  // the weights for the configured m_eta_profile (empty for ETA_FLAT)
  std::vector<float> CalcEtaWeightsForMethod(const std::vector<Jet *> &particles,
                                             const std::vector<fastjet::PseudoJet> &used,
                                             const std::vector<fastjet::PseudoJet> &seeds,
                                             TowerRho::Method method, bool has_ghosts, float rho) const;
};

#endif  // JETBACKGROUND_DETERMINETOWERHO_H