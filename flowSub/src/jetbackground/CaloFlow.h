#ifndef JETBACKGROUND_CALOFLOW_H
#define JETBACKGROUND_CALOFLOW_H

//===========================================================
/// \file CaloFlow.h
/// \brief Event-by-event azimuthal anisotropy (v2, Psi2) of the calorimeter underlying event
//===========================================================

#include <phool/PHObject.h>

#include <cmath>
#include <cstddef>
#include <iostream>

/// Filled by CaloFlowReco.
///
/// For each calorimeter "slot" (the three layers, and ALL = their sum) it holds the
/// normalized second-harmonic Fourier coefficients of the tower energy after jet
/// rejection and acceptance correction,
///     q2x = <cos 2 phi>_E ,   q2y = <sin 2 phi>_E ,
/// for the full acceptance and for each eta half (SOUTH = eta rings in the lower half of
/// the detector, NORTH = upper half). The v2 with respect to any plane Psi is
///     v2(Psi) = q2x cos(2 Psi) + q2y sin(2 Psi)            (get_v2_wrt)
/// and the slot's own event-plane angle is atan2(q2y, q2x) / 2 (get_psi2_calo).
/// get_v2() is v2 with respect to the plane the module was configured to use
/// (get_psi2(), get_psi2_source()).
class CaloFlow : public PHObject
{
 public:
  enum Layer
  {
    CEMC = 0,
    HCALIN = 1,
    HCALOUT = 2,
    ALL = 3,  // sum of the layers the module was configured to use
    NLAYER = 4
  };

  enum Region
  {
    FULL = 0,
    SOUTH = 1,
    NORTH = 2,
    NREGION = 3
  };

  enum Psi2Source
  {
    PSI2_NONE = 0,
    PSI2_SEPD = 1,   // EventplaneinfoMap, sEPD north+south, shifted
    PSI2_CALO = 2,   // this object's own plane (get_psi2_calo of the configured slot)
    PSI2_TRUTH = 3   // EventHeader::get_FlowPsiN(2) (HIJING flow afterburner)
  };

  enum MaskShape
  {
    MASK_CONE = 0,     // towers with dR < radius of an excluded region
    MASK_ETASTRIP = 1  // towers with |deta| < radius of an excluded region (all phi)
  };

  /// Origin of an excluded region: EXCL_INTERNAL was found by CaloFlowReco's own
  /// search; n >= 1 is the (n-1)-th external jet list given to CaloFlowReco.
  enum ExclusionSource
  {
    EXCL_INTERNAL = 0
  };

  ~CaloFlow() override = default;

  void identify(std::ostream &os = std::cout) const override { os << "CaloFlow base class" << std::endl; }
  int isValid() const override { return 0; }

  // -- plane used for get_v2
  virtual void set_psi2(float /*psi2*/) {}
  virtual float get_psi2() const { return NAN; }
  virtual void set_psi2_source(int /*source*/) {}
  virtual int get_psi2_source() const { return PSI2_NONE; }
  /// true when no v2 could be determined: no plane, ALL not measured, or |q2(ALL)| > 0.5
  /// (unphysical; nearly empty events). get_v2 is then 0 for every slot; q2 keeps what was measured.
  virtual void set_flow_failure_flag(bool /*b*/) {}
  virtual bool get_flow_failure_flag() const { return true; }

  // -- per slot
  virtual void set_v2(int /*layer*/, float /*v2*/) {}
  virtual float get_v2(int /*layer*/) const { return NAN; }
  virtual void set_q2(int /*layer*/, int /*region*/, float /*q2x*/, float /*q2y*/) {}
  virtual float get_q2x(int /*layer*/, int /*region*/ = FULL) const { return NAN; }
  virtual float get_q2y(int /*layer*/, int /*region*/ = FULL) const { return NAN; }
  /// statistical uncertainty of each component of q2 (FULL region), from the fit residuals
  virtual void set_q2_error(int /*layer*/, float /*err*/) {}
  virtual float get_q2_error(int /*layer*/) const { return NAN; }
  /// acceptance-corrected energy (or E_T, see CaloFlowReco::set_et_weighting) that normalizes q2
  virtual void set_sumE(int /*layer*/, float /*sumE*/) {}
  virtual float get_sumE(int /*layer*/) const { return NAN; }
  /// good, unmasked towers that entered the fit
  virtual void set_nTowers(int /*layer*/, int /*n*/) {}
  virtual int get_nTowers(int /*layer*/) const { return 0; }
  /// good towers removed by the jet rejection
  virtual void set_nTowersMasked(int /*layer*/, int /*n*/) {}
  virtual int get_nTowersMasked(int /*layer*/) const { return 0; }
  /// eta rings with enough towers left to be fitted
  virtual void set_nRings(int /*layer*/, int /*n*/) {}
  virtual int get_nRings(int /*layer*/) const { return 0; }

  // -- jet rejection record
  virtual void set_mask(int /*shape*/, float /*radius*/) {}
  virtual int get_mask_shape() const { return MASK_CONE; }
  virtual float get_mask_radius() const { return 0; }
  virtual void set_nIterations(int /*n*/) {}
  virtual int get_nIterations() const { return 0; }
  virtual void set_converged(bool /*b*/) {}
  virtual bool get_converged() const { return false; }
  /// et: UE-subtracted E_T in the seed window (internal) or jet pT (external);
  /// significance: et / (fluctuation width of the window sum in that eta ring), 0 for external
  virtual void add_exclusion(float /*eta*/, float /*phi*/, float /*et*/, float /*significance*/, int /*source*/) {}
  virtual void clear_exclusions() {}
  virtual size_t get_nExclusions() const { return 0; }
  virtual float get_exclusion_eta(size_t /*i*/) const { return NAN; }
  virtual float get_exclusion_phi(size_t /*i*/) const { return NAN; }
  virtual float get_exclusion_et(size_t /*i*/) const { return NAN; }
  virtual float get_exclusion_significance(size_t /*i*/) const { return NAN; }
  virtual int get_exclusion_source(size_t /*i*/) const { return -1; }

  // -- underlying-event detail (stored when CaloFlowReco::set_store_detail(true))
  /// normalized harmonic n (1..kMaxQn) of a slot, FULL region: <cos n phi>_E, <sin n phi>_E
  static constexpr int kMaxQn = 6;
  virtual void set_qn(int /*layer*/, int /*n*/, float /*qx*/, float /*qy*/) {}
  virtual float get_qnx(int /*layer*/, int /*n*/) const { return NAN; }
  virtual float get_qny(int /*layer*/, int /*n*/) const { return NAN; }
  /// one record per eta ring of every measured layer (layer 0-2): tower eta bin, vertex-corrected
  /// eta, the fitted constant a (mean UE energy per tower, unmodulated; the mean of all good
  /// towers when the ring could not be fitted), towers used, and whether the fit succeeded
  virtual void add_ring(int /*layer*/, int /*ieta*/, float /*eta*/, float /*a*/, int /*nused*/, bool /*fitted*/) {}
  virtual size_t get_nRingRecords() const { return 0; }
  virtual int get_ring_layer(size_t /*i*/) const { return -1; }
  virtual int get_ring_ieta(size_t /*i*/) const { return -1; }
  virtual float get_ring_eta(size_t /*i*/) const { return NAN; }
  virtual float get_ring_a(size_t /*i*/) const { return NAN; }
  virtual int get_ring_nused(size_t /*i*/) const { return 0; }
  virtual bool get_ring_fitted(size_t /*i*/) const { return false; }
  /// the towers of every internal region's seed window (dR < seed radius on the seeding grid,
  /// all layers): index of the region in the exclusion list, layer (0-2), TowerInfo channel,
  /// tower energy, and the flow-modulated UE the region was judged against
  virtual void add_region_tower(int /*region*/, int /*layer*/, int /*channel*/, float /*e*/, float /*ue*/) {}
  virtual size_t get_nRegionTowers() const { return 0; }
  virtual int get_region_tower_region(size_t /*i*/) const { return -1; }
  virtual int get_region_tower_layer(size_t /*i*/) const { return -1; }
  virtual int get_region_tower_channel(size_t /*i*/) const { return -1; }
  virtual float get_region_tower_e(size_t /*i*/) const { return NAN; }
  virtual float get_region_tower_ue(size_t /*i*/) const { return NAN; }

  // -- derived
  float get_psi2_calo(int layer, int region = FULL) const
  {
    return 0.5F * std::atan2(get_q2y(layer, region), get_q2x(layer, region));
  }
  float get_v2_wrt(int layer, float psi2, int region = FULL) const
  {
    return (get_q2x(layer, region) * std::cos(2.0F * psi2)) + (get_q2y(layer, region) * std::sin(2.0F * psi2));
  }

 protected:
  CaloFlow() = default;

 private:
  ClassDefOverride(CaloFlow, 1);
};

#endif
