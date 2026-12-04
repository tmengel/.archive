# CaloFlow: methods

How `CaloFlowReco` (`src/jetbackground/CaloFlowReco.{h,cc}`) measures the event-by-event calorimeter v2.
It covers how each exclusion (jet-masking) method works and how the diagnostics in
`tools/caloflow_ana.cc` are defined.

The numbers quoted here are from tag `v001_09232026`:
- simulation: MDC2 run 31 HIJING MB and Jet10/20/30 embedded, 15,000 segments each;
- data: run 54912, 25 segments.

Results: `results/caloflow_v001_09232026/` (`caloflow_ana`, `caloflow_data54912` and `caloflow_exclusion`, each as `.pdf` and `.txt`).

## 1. Estimator

### Inputs

- Calibrated towers `TOWERINFO_CALIB_*`.
- CEMC is retowered to the HCal granularity by default (`set_cemc_retowered`). HCALIN and HCALOUT are used as is.
- A tower is *good* if `TowerInfo::get_isGood()`.
- Each η ring (one tower row) is assigned a vertex-corrected η, using the MBD z vertex and the layer radius (as in `TowerJetInput`).

### Ring fit

In every η ring k, the good and unmasked towers are fitted by linear least squares:

    E(φ) = a_k + Σ_{n=1..4} [ c_nk cos nφ + s_nk sin nφ ]

A ring is used only if:
- at least 50% of its towers are good and unmasked (`set_min_ring_fraction`); and
- it has more towers than the 9 fit parameters.

The fit is used instead of the plain sum Σ E cos 2φ for two reasons:
- **Full acceptance:** a = ⟨E⟩ and c_2 = 2⟨E cos 2φ⟩, so the fit is identical to the Fourier sum.
- **With holes** (dead towers or masked jets): the plain sum picks up the 2nd harmonic of the hole itself. The fit returns the modulation of what is still present, so masking a region does not create a fake v2.

### Slots and regions

| Slot | Layers |
|---|---|
| CEMC | EMCal only |
| HCALIN | inner HCal only |
| HCALOUT | outer HCal only |
| ALL | all three layers |

Each slot is evaluated in three regions: FULL, SOUTH (η < 0) and NORTH (η > 0). Rings are combined by their acceptance-corrected integrals:

    q2x = Σ_k N_k c_2k / (2 Σ_k N_k a_k),   q2y = Σ_k N_k s_2k / (2 Σ_k N_k a_k)

N_k is the number of towers in ring k. `q2_error` propagates the fit covariance of c_2 and s_2.

### v2 and Ψ2

    v2 = q2x cos 2Ψ2 + q2y sin 2Ψ2

The stored v2 is signed; it is not |q2|. Per-event fluctuations below 0 are therefore expected (section 5).

### Planes (`set_psi2_source`)

| Mode | Ψ2 | Notes |
|---|---|---|
| truth (0) | `EventHeader::get_FlowPsiN(2)` | Afterburner reaction plane (sim only) |
| sepd (1) | `EventplaneinfoMap` `sEPDNS`, `get_shifted_psi(2)` | 3.5 < \|η\| < 5. No autocorrelation with the calorimeter. |
| calo (2) | atan2(q2y, q2x)/2 of the configured slot | v2 = \|q2\|, positive and fully autocorrelated |

q2 is stored for every slot and region, so v2 with respect to any other plane is available offline (`CaloFlow::get_v2_wrt`). The three psi2 modes of the production differ only in `_psi2`, `_psi2_src` and `_v2`; all other branches are identical (checked on 42.6 M values).

### Failure flag

All v2 are set to 0 and `flow_failure_flag` is set when any of these holds:
- there is no plane;
- the ALL slot has no valid ring;
- |q2(ALL)| > 0.5.

The last condition exists because E(φ) = a(1 + 2 q2 cos 2(φ−Ψ)) ≥ 0 requires |q2| ≤ 0.5. Larger values come only from nearly empty, peripheral events, where Σ a is not significant.

## 2. Exclusion methods

There are four instances per event, all with the same estimator, the same towers and the same plane. They differ only in which towers are masked before the ring fits.

| Instance | `set_rejection` | Mask from | Shape | Available |
|---|---|---|---|---|
| `CaloFlow_NoRej` | NONE | nothing | n/a | sim and data |
| `CaloFlow` | INTERNAL | its own flow-aware search | cone R = 0.4 | sim and data |
| `CaloFlow_Iter` | EXTERNAL | iterative-method seeds (`AntiKt_TowerInfo_HIRecoSeedsSub_r02`, `prop_SeedItr == 2`) | η strip \|Δη\| < 0.4 | sim and data |
| `CaloFlow_Truth` | EXTERNAL | truth jets `AntiKt_Truth_r04`, pT > 5 GeV | cone R = 0.4 | embedded sim only (oracle) |

In every case the mask is one (η, φ) shape applied to all three layers, using each layer's vertex-corrected ring η. The masked fraction of good towers is therefore the same in every layer to better than 1%.

### 2.1 No rejection (`CaloFlow_NoRej`)

The plain ring fit. It contains the full hard-scatter non-flow and is the reference for "what masking changed": Δv2 = v2 − v2(NoRej).

### 2.2 Internal, flow-aware rejection (`CaloFlow`)

The method under study. It iterates; each iteration has five steps.

1. **Fit.** Fit the rings with the current mask. Start with no mask.
2. **UE model.** Every tower gets the expected underlying-event energy
       UE(tower) = a_k · max(0, 1 + 2 Σ_{n=1..4} [q_nx cos nφ + q_ny sin nφ]).
   The harmonics are the q_n of ALL from step 1. A harmonic with |q_n| > 0.5 is dropped as unphysical.
3. **Excess grid.** Add the UE-subtracted E_T, (E − UE)/cosh η, from all three layers onto one grid.
   - The grid has the IHCal binning (24 η × 64 φ) and uses vertex-corrected η.
   - Each cell's window sum is the sum over all cells within dR < 0.2 (`set_seed_radius`).
4. **Candidates.** A cell becomes a candidate region if both hold:
   - it is a local maximum of the window sum within its window; and
   - its window sum exceeds max(5 GeV, 3 σ_ring) (`set_seed_et_min`, `set_seed_nsigma`).

   Here σ_ring = 1.4826 × MAD of the window sums in that grid η row. This robust width follows the centrality-dependent UE fluctuations without being pulled up by the jets themselves.

   The region's position is the excess-weighted centroid of the positive cells in its window. The stored values are its E_T (the window sum) and significance (window sum / σ_ring).
5. **Accumulate and mask.**
   - A candidate within 0.2 of an already-excluded region is the same object.
   - New candidates are added; existing regions are never dropped.
   - A cone of R = 0.4 (`set_mask_radius`) around every region is masked in all layers, and the procedure returns to step 1.
   - It stops when an iteration adds nothing (converged) or after 5 iterations.

Why it is built this way:
- **Flow-aware UE.** Thresholding raw energy prefers in-plane towers, because the UE is larger there. Masking those removes in-plane energy and biases v2 low. Thresholding the excess over the flow-modulated UE removes most of that preference (section 4.3).
- **Robust per-ring σ.** A fixed threshold would either mask most of a central event or miss jets in peripheral events.
- **Accumulation.** Letting regions drop out made borderline central-event fluctuations flip between iterations and never converge.
- **Fixed cone size.** It does not depend on the jet energy.

In practice:
- **Iterations** (iteration 1 is the search on the unmasked fit; "converged" means an iteration added nothing):

  | Iterations | MB | data | jet30 |
  |---|---|---|---|
  | 1 | 71% | 66% | 0.2% |
  | 2 | 21% | 23% | 82% |
  | 3 or more | 8% | 11% | 18% |

  - Mean: 1.5 in MB.
  - Converged: 99.8% of MB events at 0–80%, and 98.1% (data) / 98.8% (MB) at 0–10%. The rest stop at 5 iterations with their regions kept.
- In jet30 events, the fraction of internal regions with no truth jet within 0.4 is 57 / 40 / 13 / 3% at 0–10 / 10–30 / 30–50 / 50–80%. These are HIJING minijets and upward UE fluctuations, which the afterburner flows (section 4.3).

### 2.3 Iterative-method seeds (`CaloFlow_Iter`)

This reproduces the seeds the standard HI jet background (`HIJetReco.C`) would exclude, then masks them CaloFlow's way. The chain runs in the macro, with flow off:

1. **Raw seeds.** `JetReco` builds R = 0.2 anti-kT jets on the retowered CEMC, HCALIN and HCALOUT towers: `AntiKt_TowerInfo_HIRecoSeedsRaw_r02`.
2. **Iteration 1.** `DetermineTowerBackground`, seed type 0. Seed = raw jet with pT > 7 GeV, D = max constituent E_T / mean constituent E_T > 3, and max constituent E_T > 3 GeV. The UE per η strip is computed outside the seeds.
3. **Subtraction.** `CopyAndSubtractJets` subtracts that UE from the R = 0.2 jets: `AntiKt_TowerInfo_HIRecoSeedsSub_r02`.
4. **Iteration 2.** `DetermineTowerBackground`, seed type 1. Seed = subtracted jet with pT > 7 GeV. These jets get `prop_SeedItr = 2`.
5. **Masking.** `CaloFlowReco` (EXTERNAL) masks an η strip |Δη| < 0.4 at all φ around every jet with `prop_SeedItr == 2`. This is the region `DetermineTowerBackground` itself excludes from its flow fit.

Characteristics:
- **Few seeds.** It has a high threshold (7 GeV subtracted, R = 0.2) and is non-iterative beyond two passes.
- **Expensive masks.**
  - One strip is 0.8 of the 2.2 units of η, about 36% of the acceptance.
  - In jet30 events, 53–62% of good towers are masked at every centrality, against 7–17% for the internal cones.
  - In MB/data at 0–10%: 16% / 24%, against 11% / 13% internal.
- **In-plane preference.** Iteration 2 subtracts a UE that is not flow-modulated (flow off), so in-plane UE fluctuations pass the threshold more easily. In data, 63% of its seeds at 10–50% are within 45° of Ψ_sEPD, against 56–58% for the internal regions.

### 2.4 Truth-jet oracle (`CaloFlow_Truth`)

Masks an R = 0.4 cone around every PYTHIA truth jet (`AntiKt_Truth_r04`, pT > 5 GeV) in the embedded samples.
- It removes exactly the hard scatter that was added, independent of the UE.
- It is not available in data. It is the benchmark for how much residual non-flow a perfect jet finder would leave.
- Its regions are uniform in φ − Ψ2^RP, as they must be for unflowed PYTHIA jets: in-plane fraction 0.500 in every class. This is a closure check on the diagnostic itself.

## 3. Embedded-sample truth and the non-flow measure

- Jet segment N and MB segment N contain the **same HIJING event**, with and without the PYTHIA jet.
- Δv2(emb − MB) for the same instance, with respect to Ψ2^RP, is therefore the residual hard-scatter non-flow, event by event.
- The analysis also stores:
  - the PYTHIA E_T inside and outside each instance's mask (`_emb_et_masked`);
  - the distance of each truth jet to the nearest excluded region (`_tjet_dr`).

  From these come the finding efficiency against jet pT, the leading-jet found/missed Δv2, and the fake rate.

## 4. Exclusion diagnostics (`caloflow_exclusion.pdf`)

### Definitions

All histograms are per instance (`<inst>_...`) in `HISTS_CALOFLOW_ANA_<sample>.root`.

| Histogram | Definition |
|---|---|
| `h2_reg_etaphi` | (η, φ) of every excluded region |
| `h2_nreg`, `p_nreg_int` | regions per event vs centrality |
| `h2_niter` | iterations of the internal search |
| `h2_reg_dphi_{rp,sepd,calo}` | \|φ_region − Ψ2\| folded to [0, π/2], vs centrality. The planes are the truth RP, sEPD N+S, and the **NoRej** instance's own calorimeter plane. |
| `h2_reg_dphi_rp_fake` | same as `h2_reg_dphi_rp`, for internal regions with no truth jet within 0.4 (embedded) |
| `p_maskfrac_<slot>` | masked / good towers per layer |
| `h2_dv2mask`, `p_dv2mask_nreg` | Δv2 = v2(inst) − v2(NoRej), ALL slot, both with respect to Ψ_sEPD. Usable in data and sim. |
| `p_ovl_int` | fraction of internal regions with an Iter seed within dR < 0.4 |
| `p_ovl_iter` | fraction of Iter seeds with an internal region within dR < 0.4 |

The in-plane fraction is the fraction of regions with \|Δφ\| < π/4. A value of 0.5 means no preference; a value above 0.5 means regions sit preferentially in-plane, so masking them pulls v2 down.

### 4.1 Location (page 1)

- Regions are uniform in φ and fall off toward the η edges. The internal search reaches |η| ≈ 1.07; the R = 0.4 cone extends beyond.
- The maps show holes at dead or bad tower clusters: regions cannot be found where there is no energy.
- There are no hot spots. The hottest (η, φ) cell is 1.9× the mean cell in data, 1.6× in MB sim and 1.4× in jet30. The φ-projection max/mean is 1.22 / 1.14 / 1.04.

### 4.2 Multiplicity (page 2)

Mean regions per event (in brackets: fraction of events with none):

| Class | Internal, data | Internal, MB | Internal, jet30 | Iter, data | Iter, MB | Iter, jet30 |
|---|---|---|---|---|---|---|
| 0–10% | 4.23 (4%) | 3.51 (6%) | 5.24 | 0.81 (45%) | 0.53 (60%) | 2.65 |
| 10–30% | 2.35 (18%) | 1.43 (35%) | 3.78 | 0.25 (79%) | 0.13 (88%) | 2.13 |
| 30–50% | 0.41 (72%) | 0.23 (83%) | 2.55 | 0.03 | 0.02 | 1.95 |
| 50–80% | 0.03 (98%) | 0.03 (98%) | 2.24 | 0.00 | 0.00 | 1.91 |

- Observed: data has about 1.2–1.8× more internal regions than MB sim at 0–50%. The data UE is lumpier than HIJING; the cause is not established.
- Iterative seeds are 4–10× rarer than internal regions in MB and data.
- jet30 events always have at least one internal region.

### 4.3 Orientation relative to the plane (page 3)

Fraction of regions within 45° of the plane:

| Instance, plane | 0–10 | 10–30 | 30–50 | 50–80 |
|---|---|---|---|---|
| MB internal, Ψ^RP | 0.553 | 0.607 | 0.646 | 0.618 |
| jet30 internal, Ψ^RP | 0.530 | 0.543 | 0.519 | 0.503 |
| jet30 internal not on a truth jet, Ψ^RP | 0.550 | 0.601 | 0.627 | 0.574 |
| jet30 truth jets, Ψ^RP | 0.500 | 0.500 | 0.500 | 0.501 |
| MB internal, Ψ^sEPD | 0.516 | 0.538 | 0.549 | 0.538 |
| data internal, Ψ^sEPD | 0.521 | 0.556 | 0.576 | 0.535 |
| data Iter seeds, Ψ^sEPD | 0.555 | 0.631 | 0.637 | 0.555 |
| MB internal, Ψ^calo(NoRej) | 0.589 | 0.648 | 0.735 | 0.834 |
| data internal, Ψ^calo(NoRej) | 0.583 | 0.638 | 0.713 | 0.806 |

Established:
- The truth jets are uniform, as they must be.
- The in-plane preference of the HIJING-only regions is real flow: the afterburner rotates *every* HIJING particle, including minijets, so HIJING's own hard structure is in-plane. Masking it removes genuinely flowing energy.
- Against the calorimeter's own plane the preference is much larger, because a region pulls Ψ^calo toward itself (autocorrelation). This is why the analysis never judges masking against the calo plane.

Observed:
- The data internal regions show the same pattern as MB sim with respect to Ψ^sEPD (0.52–0.58 against 0.52–0.55; Ψ^sEPD is diluted by its resolution).
- The iterative seeds are clearly more in-plane than the internal regions. This is consistent with their flow-off UE subtraction.

### 4.4 Cost (page 4)

Masked fraction of good towers, internal / Iter:

| Sample, class | Internal | Iter |
|---|---|---|
| data 0–10% | 0.133 | 0.243 |
| data 10–30% | 0.075 | 0.083 |
| MB 0–10% | 0.111 | 0.165 |
| MB 10–30% | 0.046 | 0.043 |
| jet30 0–10% | 0.165 | 0.616 |
| jet30 10–30% | 0.121 | 0.553 |

The strips cost 3–5× more acceptance whenever a jet is present.

### 4.5 Effect on v2 (page 5)

Δv2 = v2 − v2(NoRej), ALL slot with respect to Ψ^sEPD, mean / RMS:
- MB and data: the mean is within ±0.001 in every class, against v2 ≈ 0.04–0.06. The RMS is 0.01–0.016, from the event-by-event change in the masked fluctuations.
- Per additional internal region, ⟨Δv2⟩ falls by about 0.0003–0.0005 in MB and data. This is the in-plane preference of section 4.3, at the 1% level.
- jet30: the mean is about 0, but the RMS is 0.03–0.11. That is the jet's large, randomly oriented q2 contribution being removed.
- At 1–3 regions in jet30, ⟨Δv2⟩ is slightly positive. Removing the jet's energy from the denominator undilutes v2.

### 4.6 Agreement of the methods (page 6)

| Sample | Iter seeds with an internal region within 0.4 | Internal regions with an Iter seed within 0.4 |
|---|---|---|
| MB, data | 80–99% | 10–17% |
| jet30 | 93–100% | 48–79% |

- The internal search finds essentially everything the iterative method finds, plus many lower-E_T objects.
- In jet30 the agreement on the jet itself is high. The extra internal regions are HIJING structure.

## 5. Physicality of the per-event v2 (summary of `caloflow_ana.pdf`, pp. 10–11)

- A negative per-event v2 with respect to an external plane is estimation noise, not a bug. The pull (v2 − v2^true)/`q2_error` has RMS 1.05–1.11.
- |v2| > 0.5 happens only in failure-flagged, nearly empty events, which are excluded.
- Ensemble ⟨v2⟩, resolution-corrected with the sEPD S/N sub-event method (validated against the true resolution in sim):
  - data 0.041 / 0.059 / 0.057 at 10–30 / 30–50 / 50–80%;
  - MB sim 0.043 / 0.058 / 0.062.
