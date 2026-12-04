# Status — 2026-09-23

Study: UE subtraction for calorimeter jets in Au+Au. Rho method vs traditional iterative method,
run 54912 data and embedded HIJING + PYTHIA8 Jet30 simulation. Background in [README.md](README.md),
mechanics in [docs/REFERENCE.md](docs/REFERENCE.md).

## In one paragraph

The two implementations of the rho method (path 1, path 2) now give **bit-identical towers and
jets**, verified on 2.86 M simulated and 1.13 M data events. The seed comparison had been unfair
to `DetermineTowerRho` because of a jet |eta| < 0.7 acceptance cut the iterative method does not
have; with the cut lifted (v005) the two methods find the hard-scatter jets about equally often,
but the real `DetermineTowerRho` instances are per-layer and are still well behind. Rho and
iterative give similar jets above 11 GeV, but **remove 20-28 % different UE in the hadronic layers,
which is not yet understood**. Everything so far has flow modulation off.

**2026-09-18 review (section F, read-only, no new jobs):** about half of that hadronic UE gap in
v005 comes from a configuration mismatch. The eta calibration `w` was derived with rho at the 0.7
jet cut and is applied in v005 to rho computed without it. In v004, where the two match, the gap
is 11 % / 14 %. The "66 % of events share both seeds" figure for `DetermineTowerBackgroundv1` vs the
all-layer replica mostly reflects a strict dR < 0.01 axis test: both find the truth jets at the same
rate (to 0.1 %). The replica is also not built from the same towers as the external kT container.

**2026-09-19 code change (G) and the v006 campaign (H, plots in [results/v006/](results/v006/)):**
`DetermineTowerRho` now has **no eta cut of any kind** by default, plus opt-in event-by-event eta
weights (`ETA_STRIP`, `ETA_REGIONAL`) in place of the calibration file and opt-in seed ranking by
eta-flattened p_T. Six configurations ran over 189 673 sim and 113 302 data events each.
**1.a is closed**: the tower cut was the whole difference, and 100 % of `DetermineTowerBackgroundv1`
seeds are now all-layer `DetermineTowerRho` seeds; path 1 = path 2 stays bit-identical in every mode.
Against a truth-proxy UE, **rho's own level is right to 2-4 %** while the file calibration
over-subtracts the HCal by 32-53 %; the **shape** is what is missing, since the outermost HCal rings
carry 2.5-4.5x the central UE. Regional is robust but too coarse for that edge; strip gets the shape
but explodes in low-occupancy events; seed flattening costs 4-5 points of truth finding. The choice
of what to do next is in the handoff.

## Established

### A. Rho path 1 and path 2 are bit-identical
Path 1 and path 2 are two implementations of the same subtraction. They now agree exactly: 0 towers
differ, 0 events with a different jet count, and the rho stored in the new jet container equals the
`TowerRho` node value in every event.

| sample | events | result |
|---|---|---|
| sim jet30, v002 | 2,856,380 | 0 of 13.2 billion tower pairs differ; jets identical |
| data 54912, v002 | 1,126,844 | 0 of 5.2 billion tower pairs differ; jets identical |
| sim jet30, v005 (eta cut removed) | 189,673 | 0 tower / jet-count differences |

Four causes, all fixed (details in [REFERENCE.md](docs/REFERENCE.md#fixes-made-to-the-code)):

1. `SubtractTowers` never copied tower status into the cloned SUB1 containers, so on the first event
   of each sim job bad-channel towers were dropped (the 95 MeV jet differences in v001).
2. Path 2 had no cosh(eta) factor: `m_*_tower_eta` was filled only in a function nothing called.
3. `get_etaWeight` returned 1.0 for both "no calibration" and "calibrated to exactly 1.0", and the
   caller tested `== 1.0`. It now reports which case it was.
4. Float/double rounding, calorimeter radius type and the no-MBD-vertex fallback differed between
   the two paths. Both now call one shared piece of arithmetic, `RhoUEProfile.h`.

A deliberate difference remains: where no eta calibration applies, path 2 falls back to the event's
own strip shape while path 1 stays flat. It has not fired in run 54912 or in simulation. It would
show as tower mismatches on page 10.

### B. The kT jets inside `DetermineTowerRho`
- Of ~45 kT jets per event in the external container, 56 % have |eta| <= 0.7 and 2 are dropped as
  seeds, leaving ~23 (predicted 23.25, measured 23.20). This is the selector
  `(!NHardest(2)) * AbsEtaMax(cut)`, which applies the eta cut first.
- The eta cut is applied to the axis built with negative-energy towers flipped to +1 MeV, not to the
  physical axis. For ~6-7 % of kT jets the two disagree on acceptance (sim 6.9 %, data 6.1 %; v002).
- `DetermineTowerRho.add_method(..., jet_node)` now saves the jets that entered rho. Validated
  against an independent replication: 0 differences, both directions.

### C. Seeds against the two leading truth jets
Truth = the two highest-p_T `AntiKt_Truth_r04` jets with |eta| < 1.1. v005 (no eta cut), 189 k events:

| method | leading found | subleading found | both found | purity |
|---|---|---|---|---|
| Iterative, 2nd iteration | 97.1 % | 77.5 % | 75.5 % | **92.3 %** |
| `DetermineTowerRho`, all layers (diagnostic replica) | 94.9 % | 79.9 % | 76.3 % | 87.8 % |
| `DetermineTowerRho`, EMCal | 84.3 % | 71.0 % | 60.2 % | 78.3 % |
| `DetermineTowerRho`, IHCal | 70.2 % | 56.2 % | 39.7 % | 64.0 % |
| `DetermineTowerRho`, OHCal | 82.9 % | 66.2 % | 54.1 % | 75.6 % |
| Iterative, 1st iteration | 92.9 % | 73.3 % | 68.4 % | 75.6 % |

- **The eta cut was a confound.** With the 0.7 cut (v004) the all-layer replica found the leading
  truth jet in the 0.7 < |eta| < 1.1 band only 7.6 % of the time (78.6 % overall); without it,
  90.9 % (94.9 % overall). Efficiency vs eta is now flat.
- With the cut gone, the all-layer replica is on par with the iterative method (iterative is 4.5
  points purer). It is my own diagnostic clustering; the module does not run an all-layer instance.
- The **actual** `DetermineTowerRho` instances each find seeds from one layer's jets and are 15-35
  points behind on "both found". That is now the real difference. Whether missing the truth jet
  biases rho is a separate question that has **not** been tested.
- Truth efficiency falls for |eta_truth| > 1 for every method (cones leave the calorimeter).
- `DetermineTowerBackgroundv1` seeds vs the all-layer replica: 66 % of events share both seeds
  (v005; 43 % with the 0.7 cut).
- In data (v002-v003, 0.7 cut) only ~51 % of `DetermineTowerBackgroundv1` seeds were shared with the
  replica, and they pile up at |eta| ~ 0.8 and on a few hot (eta, phi) spots. Data has not been rerun
  without the cut.

### D. Rho vs iterative, v005 (189 k events)
- **Jets** (truth-matched, `AntiKt_Truth_r03`): above 11 GeV agree to ~0.01-0.02 in JES and ~0.03 in
  JER (JES 0.73-0.82, JER 0.17-0.40). Below 11 GeV they differ; the iterative 8-11 GeV bin
  (JES 0.53, JER 0.74 vs rho 0.72 / 0.38) looks like an unstable fit and should be checked on the
  response distribution before believing it. No JES correction is applied anywhere.
- **Jets per event above 1 GeV:** rho 29.7, iterative 25.9; mean p_T 3.28 vs 3.48 GeV.
- **UE removed per tower, iterative / rho:** EMCal **1.002**, IHCal **0.80**, OHCal **0.72**
  (per-eta range 0.77-0.84 and 0.66-0.78). They agree in the EMCal and disagree by 20-28 % in the
  hadronic layers. **Cause not investigated.**
- The iterative chain here is the standard `HIJetReco.C` chain, flow off. Its first iteration uses
  the class-default seed p_T threshold of **7 GeV**, whereas your production
  `Fun4All_Dijets_AuAu.C` sets 5 GeV (and its 2nd iteration lacks `SetSeedType(1)`, see below).

### E. The eta calibration matters
v002's data macro had used the *simulation* calibration by mistake (the sim path had been spliced
in). With run 54912's own calibration (v003) the mean weight rises 0.94 -> 0.96 (EMCal), 1.56 -> 1.61
(IHCal), 1.41 -> 1.51 (OHCal) and the UE removed rises by up to 12.5 % / 14.7 % / 10.7 %. All macros
now take the file from `RhoEtaCalibLookup::GetCalibPath(run)`.

### F. Review of existing v004/v005 output (2026-09-18, second session; no code changed, no jobs run)
Everything here comes from the merged histogram files already on disk, read with small ROOT scripts.
Labels follow AGENT_CONTEXT.md: *Observed* is a measured number, *Hypothesis* is untested.

**F1. `DetermineTowerBackgroundv1` vs the all-layer replica: the seeds nearly agree.**
Source: `rhosub_v005/HISTS_RHOSUB_sim_jet30_rhosub_v005.root`, 189,673 events.
- *Observed:* both find the leading truth jet at the same rate (180,126 vs 180,013 events) and the
  subleading one too (151,537 vs 151,565). These are totals; whether they are the same events is
  not stored.
- *Observed* (`h_seed_match_dR`, bin width 0.032, so dR < 0.01 cannot be resolved from it): per
  `DetermineTowerBackgroundv1` seed, 80 % have a replica seed within dR < 0.01 (from `h_seed_nshared`),
  86 % within 0.032, 90.7 % within 0.05, 95.7 % within 0.4. **Only ~4 % of seeds are a different
  object.** The other ~16 % are the same jet with a shifted axis.
- *Observed:* the replica and the external `Kt_TowerInfo_HIRecoSeedsRaw_r04` are **not clustered from
  the same towers**. External: 45.05 kT jets per event. Replica: 41.95 used + 2 seeds = 43.95. Jets
  at |eta| > 1.0 make up 9.4 % of external jets and 6.3 % of replica jets.
- *Code:* `DetermineTowerRho.cc:128` (and the replica, `RhoSubDebug.cc:384`) drops any tower whose
  **vertex-corrected** |eta| > `m_abs_input_eta_range` = 1.1 (`set_abs_eta`, the tower cut, not the
  jet cut `set_jet_abs_eta`). `FastJetAlgoSub::cluster_and_fill` has no such cut. The outermost
  tower ring is centred at |eta_det| ~ 1.05, so a z-vertex of roughly 7-15 cm (depending on the
  layer radius) pushes one edge ring past 1.1. Setting `kSeedJetAbsEta = 10` did not touch this cut.
  The comment at `RhoSubDebug.cc:740` ("built from the same towers as the external container") is
  therefore wrong.
- Checked, and the same on both sides: the negative-energy flip to +1 MeV, ranking on the
  flipped-axis p_T, `TowerJetInput` with the MBD vertex, skipping bad towers, and the EMCal retower
  radius (CEMC tower (0,0)). Remaining minor differences: `DetermineTowerBackgroundv1` recomputes p_T
  in double, not float, and falls back to the first vertex in the map when there is no MBD vertex,
  where `TowerJetInput` uses z = 0.
- *Hypothesis (untested):* the tower-level cut causes all or most of the remaining 1.a
  difference. If so, the mismatch rate should grow with |z_vtx| and vanish when the replica uses no
  tower cut. See Next steps.

**F2. The v005 hadronic UE gap is partly a calibration/configuration mismatch.**
Source: `HISTS_RHOSUB_sim_jet30_iter_rhosub_v00{4,5}.root`. Each number is the entry-weighted mean
over eta rings of the profile; STATUS D averaged differently, hence 0.79 / 0.70 here vs 0.80 / 0.72.

| iterative / rho, UE removed per tower | EMCal | IHCal | OHCal |
|---|---|---|---|
| v004 (jet cut 0.7, the same cut the calibration used) | 0.980 | 0.894 | 0.856 |
| v005 (jet cut lifted) | 1.000 | 0.794 | 0.698 |

- *Observed:* the iterative UE is identical in the two versions (0.18239 / 0.01369 / 0.03999 GeV).
  Lifting the cut changed the rho-path UE removed by -2.1 % (EMCal), +12.6 % (IHCal) and +22.6 % (OHCal).
- *Code:* the calibration `sim/rho_calib_30.root` is derived from HIJING MB trees made by
  `dijet-ana-auau/macros/hijing/Fun4All_UEScaling_Pass3.C`. There `DetermineTowerRho` has the
  default jet cut (0.7), and `w = <E_tower>/(rho * cosh eta)` absorbs that rho's normalization. The
  v005 comparison macros apply this `w` to rho computed with no jet cut. **The v005 rho-path UE
  normalization is inconsistent with its own calibration.** The v004 numbers are the self-consistent
  ones for "why do the hadronic layers differ".
- *Code:* the calibration's `<E_tower>` averages **all good towers per eta ring, with no jet masking**
  (`dijet-ana-auau/calibrations/rho_eta/code/read_tree_sim.C:164-173`). The rho path therefore
  reproduces a minimum-bias HIJING mean that includes minijets. The iterative method masks
  dR < 0.4 around its seeds in each event.
- *Hypotheses for the remaining v004 gap (11 % IHCal, 14 % OHCal), untested:* (a) the calibration's
  unmasked MB mean includes the hard/minijet component, and a jet puts a larger share of its energy
  in the HCal than the soft UE does, which fits the EMCal < IHCal < OHCal ordering; (b) iterative
  seeds are chosen on energy, so masking them also removes upward UE fluctuations and biases the
  iterative mean low, most in the sparse layers; (c) differences between the calibration sample and
  the analysis sample. Neither method has been compared with a truth UE, so **which one is biased is
  not known**.
- Naming pitfall: in the iterative file `p_w_vs_ieta_*` is `iterative UE / (rho cosh eta)`
  (`RhoSubDebug.cc:1048`, path B = iterative), not the calibration weight. It changes between
  v004 and v005 because rho changes.

**F3. Per-layer seeding in context.** *Observed:* the IHCal-only seeds have mean p_T 1.64 GeV and the
OHCal-only seeds 8.9 GeV (`h_st_seed_pt_all_rho_*`), so the hard-scatter "jet" in the IHCal alone is
barely above UE fluctuations and a low per-layer truth efficiency is expected. *Hypothesis:* rho is a
median over ~40 jets, so including or excluding one hard jet moves it by about one rank, and a low
per-layer seed efficiency may barely bias rho. The iterative *mean* has no such protection. Test by
measuring how much rho moves (see Next steps), not by seed efficiency.

**F4. Do the seeds pile up at the detector edge without an eta cut? (checked 2026-09-19 from existing
output.)** Concern: the edge regions have a higher UE response, so with no eta cut UE fluctuations
there could win the "2 hardest" ranking. The iterative method avoids this because its 2nd iteration
ranks subtracted seeds. Tables: share of seeds per |eta| band, and P(seed) = seeds / (seeds + used kT
jets) in the band.
- *Observed, sim Jet30 (v005 rho file; no jet cut, but the tower cut 1.1 was still on):* the
  all-layer seed |eta| distribution follows the two leading truth jets. Seeds: 39.3 / 21.5 / 15.8 /
  11.7 / 7.1 / 3.8 / 0.8 % in bands 0-0.3 / 0.3-0.5 / 0.5-0.7 / 0.7-0.8 / 0.8-0.9 / 0.9-1.0 / 1.0-1.1;
  truth 38.8 / 22.6 / 18.2 / 7.1 / 5.7 / 4.4 / 3.2 %. P(seed) *falls* toward the edge (0.072 at
  |eta| < 0.3, 0.012 at 1.0-1.1). The small 0.7-0.9 excess and 1.0-1.1 deficit fit truth jets near the
  edge being reconstructed with their axis pulled inward. The IHCal-only seeds show a larger 0.7-0.9
  excess (14.7 / 11.2 % vs 7.1 / 5.7 %). *Caveat:* every event has a ~30 GeV jet, which wins anyway.
- *Observed, data run 54912 (v003; `DetermineTowerBackgroundv1` seeds = the 2 hardest external kT
  jets, no cut of any kind):* **a pile-up at 0.7 < |eta| < 0.9.** Seed density per unit |eta| is 0.92 /
  0.91 / 0.64 / **1.79 / 1.59** / 0.62 / 0.12 in the same bands. P(seed | external kT jet) is 0.050 /
  0.044 / 0.040 / **0.079** / 0.051 / 0.021 / 0.010. In minimum-bias data most seeds are UE
  fluctuations, so they follow the non-uniform response. The excess is at 0.7-0.9, not at the
  outermost ring.
- *Interpretation:* the concern is real in data and hidden in Jet30 simulation. Ranking seeds on
  a UE-flattened p_T (G) is the proposed remedy; it has not been tested on data yet.

### G. Code changes 2026-09-19 (flowSub only; details in docs/REFERENCE.md)
- `DetermineTowerRho`: tower cut and jet cut **off by default** (old defaults 1.1 / 0.7 are
  reachable with `set_abs_eta` / `set_jet_abs_eta`).
- `DetermineTowerRho::set_eta_profile(ETA_FLAT | ETA_STRIP | ETA_REGIONAL)`: per-ring weights computed
  each event, stored in `TowerRho` (`TowerRhov1` class version 2). `SubtractTowersRhov1::set_useEventEtaWeights`
  and `DetermineTowerBackgroundv1::SetUseEventEtaWeights` read them in place of the file.
  - STRIP = the event's ring-average E_T with the seeds' constituents masked, normalized to the layer
    average (rho keeps the overall level).
  - REGIONAL = median p_T/N of the jets within |Delta eta| < 0.5 of the ring / rho.
- `DetermineTowerRho::set_seed_flattening(true)`: seeds = N highest eta-flattened p_T, using a
  REGIONAL profile built from all jets before exclusion.
- `add_method(..., seed_node)` saves the excluded seeds; `RhoSubDebug` uses them for the per-layer seed
  methods and adds a truth-proxy UE per ring (`p_truthue_*`, `p_dMULT_*`, `p_dSUB1_*`, `p_wevt_*`)
  and an external-vs-replica jet-count check.
- Macros: `kSeedJetAbsEta` removed; new trailing arguments `eta_weights` ("file" default | "flat" |
  "strip" | "regional") and `seed_flatten`; condor job variables `etaWeights`, `seedFlatten`.

**Validation so far:**
- Both packages build with `-Werror`.
- 5-event smoke test (segment 106, 4 selected; `strip` + flattening): path 1 = path 2 bit-identical
  (0 towers, 0 jets differ); external vs all-layer replica jet count equal in every event; **8 / 8
  `DetermineTowerBackgroundv1` seeds are all-layer replica seeds (100 %)** once the tower cut is gone,
  consistent with F1's hypothesis but only 4 events; flattening changed the per-layer seeds in 1/4
  (EMCal), 2/4 (IHCal), 0/4 (OHCal) events.
- *Observed in those 4 events:* STRIP weights are noisy event by event in the hadronic layers (RMS
  of w 0.3-0.5 in the EMCal rings, 0.5-1.7 in the IHCal). OHCal edge rings carry about 2x the flat
  rho cosh(eta) UE in the truth proxy (0.09-0.11 vs 0.05 GeV). Too few events to conclude.
- **Regression passed** (new code with the v005 cuts made explicit, segment 106, 192 events, vs
  `rhosub_v005/sim/jet30/hists/HISTS_RHOSUB_jet30_hijing31-00106.root`). `tools/compare_hists.C`:
  205 objects, **all 191 pre-existing ones bit-identical**; the 14 "differences" are the 14 new
  objects (13 histograms + `eta_weights`). Path 1 = path 2: 0 towers, 0 jets differ. So the
  refactor changes nothing when configured as before.
- **1.a resolved (established on segment 106, 192 events; the `rhosub_v006_wfile` campaign will
  confirm at 190 k).** New defaults (no eta cuts, file weights):
  - the external kT container and the all-layer replica have the same jet count in **every** event;
  - **384 / 384 `DetermineTowerBackgroundv1` seeds (100 %) are all-layer `DetermineTowerRho` seeds**
    (dR < 0.01);
  - identical truth finding (0/1/2 leading truth jets found in 1.6 / 21.4 / 77.1 % of events, purity
    87.5 %, for both);
  - saved seeds = replica seeds in 192 / 192 events; path 1 = path 2 (0 towers, 0 jets differ).

  The whole 1.a difference was the tower-level |eta_corr| < 1.1 cut that only `DetermineTowerRho` had.
- *Observed, same run: file weights vs the truth-proxy UE* (`tools/compare_eta_weights.C`). Removed /
  truth-proxy per tower, summed over rings: **EMCal 1.02, IHCal 1.34, OHCal 1.59**, fairly flat in eta
  (RMS over rings of ratio - 1: 0.03 / 0.33 / 0.59, so the HCal shapes are also off). The proxy
  excludes only PYTHIA jets: there are ~2 truth jets above 5 GeV per event, so `AntiKt_Truth_r0x`
  is PYTHIA-only here, and the proxy is the HIJING mean (minijets included).
  - Part of the excess is F2 (lifting the jet cut: +13 % / +23 %).
  - *Hypothesis:* the remaining ~19 % / ~30 % means the sim calibration (`sim/rho_calib_30.root`)
    over-normalizes the hadronic layers even in its own configuration. Candidate causes to check:
    which HIJING sample it was really made from (the README says unscaled MB; `read_tree_sim.C`
    defaults to the *scaled* list), and differences between that sample's rho configuration and
    this one.
  - 192 events only; the v006 campaign measures it for every weight mode and the iterative method.
- *Observed in the same regression run (confirms F1 on a full segment):* with the old tower cut the external
  kT container and the all-layer replica have **different jet counts in 91 of 192 events**. 78.9 %
  of `DetermineTowerBackgroundv1` seeds are replica seeds (v005 over 999 segments: 80 %).

### H. v006 campaign results -- **plots: [results/v006/](results/v006/)**
`results/v006/v006_eta_weights.pdf` (8 pages, made by `macros/hijing/plot_v006_eta_weights.C`):
1 UE per tower vs eta ring with the truth proxy; 2 removed / truth-proxy per ring (the key figure);
3 event-by-event RMS(removed - truth) / truth; 4 the stored event weights and their spread;
5-6 seed |eta| density in data and sim, with and without flattening; 7 truth finding and purity per
seed method; 8 JES and JER per mode. The standard 15-page PDFs per tag are next to it
(`sim_<tag>.pdf`, `sim_iter_wfile.pdf`, `data_<tag>.pdf`).

### H (numbers). v006 campaign results (2026-09-19; sim jet30 189,673 events per configuration, data 54912 113,302 events)
Merged files: `rhosub_compare/rhosub_v006_<cfg>/HISTS_RHOSUB_{sim_jet30,sim_jet30_iter,data_54912}_rhosub_v006_<cfg>.root`.
Every job succeeded except sim segment 00002 (the known corrupt input).

**H1. Invariants hold at full statistics (established).** They are summed from the job summaries, in
every configuration (file, flat, strip, regional, strip_sf, regional_sf), sim and data:
- path 1 = path 2 bit-identical: 0 towers, 0 events with any jet different;
- the external kT container and the all-layer replica have the same jet count in 0-difference events;
- **100 % of `DetermineTowerBackgroundv1` seeds are all-layer `DetermineTowerRho` seeds** (sim
  379,346 / 379,346; data 226,604 / 226,604).

**1.a is closed.** The only difference was the tower cut. Seed flattening changes the per-layer seeds in
19.5 / 36.2 / 26.4 % of sim events and 46.8 / 50.3 / 56.3 % of data events (EMCal / IHCal / OHCal).

**H2. UE removed vs the truth-proxy UE, per tower** (`tools/compare_eta_weights.C`; full table in
the handoff notes). Columns: overall ratio (sum over rings) and RMS over rings of (ratio - 1), which
measures the shape error.

| mode | EMCal ratio / shape | IHCal | OHCal | outermost HCal rings (0, 23) |
|---|---|---|---|---|
| file | 1.015 / 0.015 | 1.322 / 0.31 | 1.533 / 0.51 | 1.36, 1.58 |
| flat (w = 1) | 1.025 / 0.045 | 0.958 / 0.19 | 0.958 / 0.27 | **0.59, 0.43** (IH, OH) |
| regional | 1.020 / 0.031 | 0.960 / 0.11 | 0.956 / 0.20 | 0.67, 0.50 |
| strip | 1.010 / **0.30** | 0.983 / **0.028** | 0.995 / **0.041** | 0.97, 0.97 |
| iterative (path B) | 1.020 / 0.021 | 1.035 / 0.042 | 1.055 / 0.082 | 1.02, 1.01 |

- *Established:* **rho's own normalization (median, no cut) is within 2-4 % of the truth-proxy UE
  in every layer** (the flat row). The file calibration's normalization is what is off (+32 % / +53 %).
- *Established:* the problem is the **shape**. In the HCal the outermost rings carry 2.5-4.5x the
  central per-tower UE (OHCal truth: 0.111 GeV at ieta 0 vs 0.024 at ieta 12), far beyond cosh(eta).
  A flat rho under-subtracts them by 40-60 % and over-subtracts the central rings by 25-35 %.
- REGIONAL (median of jets within +-0.5 in eta) is robust and as quiet as the file weights. Its
  kT-jet resolution cannot follow the sharp outermost ring (still -33 % IHCal, -50 % OHCal).
- STRIP follows the shape (HCal rings within about +-6 %), but **fails badly event by event in the
  EMCal**: the RMS of (removed - truth) reaches 5-280x the UE in some rings. 634 of 1000 segments
  have an EMCal ring with RMS(w) > 2; the worst reaches 74,000. See H4.
- Seed flattening leaves the UE essentially unchanged.
- The iterative method is the most accurate here (+2 to +5 %, central OHCal rings +10-12 %).
  *Caveat:* its event-by-event spread vs the proxy (0.22 / 0.41 / 0.63) is not directly comparable,
  because mean-based estimators share towers with the proxy.

**H3. Seed flattening (divide by a regional shape before ranking) is not a good trade as implemented.**
- *Sim:* per-layer "both leading truth jets found" drops 60.1 -> 55.7 % (EMCal), 39.5 -> 34.6 % (IHCal),
  54.0 -> 50.3 % (OHCal); purity drops 2-3 points.
- *Data:* the 0.7-0.9 seed excess (density per unit |eta|, flat = 1) goes 1.55 / 1.82 -> 1.12 / 1.14
  (OHCal), 1.74 / 1.81 -> 1.33 / 1.32 (IHCal), and only 1.78 / 1.30 -> 1.57 / 1.43 (EMCal); the central
  seed density rises instead.
- *Interpretation:* dividing a jet's whole p_T by the local UE shape also scales down real jets in
  high-response regions. Ranking on p_T minus the local UE (additive, like the iterative 2nd
  iteration) would remove only the UE part. Not yet implemented.
- *Observed:* sim also has a seed excess at 0.7-0.8 over the truth-jet density (1.19 vs ~0.78). The
  |eta| ~ 0.7-0.9 feature looks detector-related and is reproduced by the simulation.

**H4. Why STRIP fails.** STRIP normalizes each ring's mean E_T by the layer-wide mean E_T of the event.
In low-occupancy events positive and negative towers nearly cancel, so that mean is tiny and the
weights explode (and go negative).
- Diagnostic run: segment 950 with verbosity. First flagged event, OHCal: layer <E_T> = 0.0073 GeV
  (sum 10 GeV out of sum|E_T| 48.8 GeV); ring means from -0.0018 to 0.049 GeV; w up to 6.8 and
  negative in some rings.
- **Established** (segment 950, first 152 events; the run then died because the shared `/tmp` filled
  up): 68 layer-events flagged with |w| > 5 (10 EMCal, 20 IHCal, 38 OHCal), all with the same
  signature. Worst case: **EMCal, net layer E_T 4e-5 GeV out of 152 GeV of |E_T|** (mean 2.9e-8 GeV
  per tower) -> **w = 1.0e6**. That is an almost empty event: all towers in [-0.40, +0.61] GeV. No
  hot or extreme-negative tower in any flagged event (most negative -0.44 GeV). This is purely the
  low-occupancy failure mode (objective 3.d) of a ratio-of-means shape.
- The code only guarded against a mean <= 0.
- Any ratio-of-means shape estimator needs a statistical floor. STRIP should not be used as is.

**H5. Jets (truth R = 0.3, |eta| < 0.8).** The modes differ only by 0.01-0.02 in JES:
- file is lowest (0.724 at 30-40 GeV), flat / regional highest (0.735 / 0.734), strip between;
- the iterative response (0.733) matches flat / regional above 15 GeV;
- strip is slightly wider (0.154 vs 0.151).

The |eta| < 0.8 acceptance hides the outer rings, where the modes differ most.

### I. Calorimeter v2 with jet rejection: `CaloFlowReco` (2026-09-23; flow work, separate from the rho study)
New code, all flowSub only (mechanics in [docs/REFERENCE.md](docs/REFERENCE.md#calorimeter-v2-caloflowreco-caloflow-caloflowtree-added-2026-09-23)):
`CaloFlow`/`CaloFlowv1` (DST node), `CaloFlowReco` (event-by-event q2 and v2 per layer and summed,
with internal flow-aware jet rejection or external jet lists), `CaloFlowTree` (tree with truth flow),
`SimEpdGeom`, `macros/hijing/Fun4All_CaloFlow_Sim.C`, `condor/caloflow_sim.{sh,job}`,
`tools/caloflow_check.C`. Both packages build with `-Werror`. Nothing existing was changed except the
two `Makefile.am` (new files, `-lEG` for myana), so the rho/iterative results are unaffected.

Inputs are the **central MDC2 run-31 DSTs** (0-20 fm HIJING + afterburner, no pileup), not the
scaled/unscaled re-outputs. Test sample: segments 106-108 of MB and of Jet30 (600 events each), run
locally; numbers from `tools/caloflow_check.C`, MB-flagged events, v2 wrt the truth Psi_2.

*Established (code / file inspection):*
- The EventHeader of every central DST carries b, npart, ncoll, ecc and `psi_1..6` from the afterburner
  (`psi_2` = HeavyIon plane wrapped to +-pi/2; `rplane` is unwrapped).
- Truth particles: `PHHepMCGenEventMap` is in `G4Hits_*` (MB) and `DST_TRUTH_G4HIT_*` (embedded);
  30 MB of each 5-8 GB file, so only that branch is read. HIJING = embedding id 0, PYTHIA = 2.
- **Segment N of MB and of JetN holds the same HIJING events** (event number, b, Psi_n identical;
  all 600 events of segments 106-108 match with identical b). The MB flag differs in 26 of them
  (25 MB-flagged only with the jet embedded, 1 only without); the matched table uses the 546 flagged in both.
  This gives an event-by-event measure of the embedded jet's effect on v2.
- The CDB has an `SEPD_EventPlaneCalib` for `sHijing_0_20fm` run 31; `EventPlaneReco` runs in sim on
  `TOWERINFO_CALIB_EPD`.
- With accumulating regions the internal rejection converges in 99.8 % (MB) / 100 % (Jet30) of events
  (it was 91 % when regions could drop out again).

*Observed (600 + 600 events):*

| same HIJING event, Jet30 minus MB, v2(ALL): mean / mean abs | b 0-6 fm | b 6-10 | b 10-14 |
|---|---|---|---|
| no rejection (`CaloFlow_NoRej`) | -0.0015 / 0.028 | **-0.011 / 0.075** | -0.019 / 0.217 |
| internal (`CaloFlow`) | +0.0006 / **0.015** | -0.0015 / **0.029** | -0.0013 / **0.112** |
| iterative 2nd-iteration seeds, eta strips (`CaloFlow_Iter`) | +0.0024 / 0.017 | -0.0043 / 0.036 | +0.0015 / 0.143 |
| truth PYTHIA jets > 5 GeV, oracle (`CaloFlow_Truth`) | +0.0001 / 0.016 | -0.0012 / 0.027 | -0.0062 / 0.110 |

- The internal rejection removes the embedded jet's effect as well as the truth-jet oracle does, and
  better than the iterative seeds. It masks 2.9 regions / 9.8 % of the HIJING truth E_T per Jet30
  event (0.7 regions / 2.7 % in MB); the oracle masks 7.8 %, the iterative eta strips 55 %. Fraction
  of the PYTHIA truth E_T (|eta| < 1.1) inside the masks: internal 0.80, oracle 0.83, iterative 0.87.
- Without rejection the jet lowers v2 on average (-0.011 at b 6-10: its energy enters the
  normalization with a random phase) and 27 % of peripheral Jet30 events fail |q2| < 0.5.
- **Calorimeter v2 is ~0.6 of the truth HIJING E_T-weighted v2** in every b class, the same for every
  instance including no rejection (the plain Fourier sum), so it is not the estimator. b 6-10 MB:
  truth 0.0746 +- 0.0029, calo ALL 0.046 (CEMC 0.047, HCALIN 0.048, HCALOUT 0.039), event-by-event
  correlation 0.70. Charged and neutral truth v2 are equal at the vertex; with charged phi taken at the
  EMCal radius in 1.4 T the truth drops to 0.064 (-15 %). Calo / (truth at EMCal) is still ~0.72.
- Truth measured v2 vs the afterburner input v2(b, eta, pT): 0.0416 vs 0.0353 (b < 6), 0.0746 vs 0.0718,
  0.0878 vs 0.0825 -- measured slightly above input everywhere (1-2 sigma each).
- sEPD resolution <cos 2(Psi_sEPD - Psi_2)>: 0.36 (b < 6), 0.39 (6-10), 0.09 (10-14).
- Peripheral events (5-60 HIJING particles in |eta| < 1.1) give q2 errors of 0.3-8 per event; the HCal
  per-layer values there are noise. `q2err` is stored for weighting / cuts; |q2(ALL)| > 0.5 sets the
  failure flag (10 % of MB-flagged MB events, almost all b > 10 fm).

*Hypotheses (untested):*
- The remaining ~0.7 calorimeter response to v2 comes from hadronic showers spreading in phi, the
  larger bending before the HCal radii, and zero suppression; test with the per-layer ratios vs
  truth swum to each layer's radius, or single-particle sim.
- Measured truth v2 above the input may be HIJING's own geometry-correlated anisotropy (jet quenching)
  or the fluctuation option of the afterburner; more statistics first.

*Code finding (read, not run):* `DetermineTowerBackgroundv1::process_event` marks the accepted seeds'
towers in `m_*_mask`, but the tower loop that follows overwrites every entry with the bad-tower flag
(`m_*_mask.at(jeta).at(jphi) = mask_tower`) and sets `m_*_flow_mask` to the same. Its flow modes
(calo Psi2, EBE v2) therefore include the jets. It does not affect anything run so far (flow off).


Root: `/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/<tag>/`. Trees are large and never merged;
histogram files are merged into `HISTS_RHOSUB_*_<tag>.root`.

| tag | date | contents | notes |
|---|---|---|---|
| `rhosub_v001` | 08-27 | sim jet30 (15 000 seg), data 54912 (25 seg) | before the fixes; path 1 and 2 differ. Superseded. ~384 GB of trees |
| `rhosub_v002` | 09-14 | sim jet30 (14 999 seg, 2.86 M evts), data 54912 (25 seg, 1.13 M evts) | bit-identical. **Data used the sim calibration**, so its UE shape is wrong; the identity result stands |
| `rhosub_v003` | 09-15 | data 54912, segments 0-4, 4500 events each (10 377 selected) | correct calibration |
| `rhosub_v004` | 09-15 | sim jet30: rho (999 seg) and iterative (999 seg), with seed-vs-truth | eta cut 0.7 |
| `rhosub_v005` | 09-17 | same as v004 | **eta cut removed** (`jet_abs_eta = 10`). rho 189,673 events; iterative 189,479 (segment 754 missing) |
| `SMOKETEST` | | scratch | can be deleted |
| `rhosub_v006_<cfg>` | 09-19 | **done, merged (section H).** Code of section G: no eta cuts. sim jet30 segments 0-999 per config (rho macro); `wfile` also has the iterative macro (`jet30_iter`); data 54912, 25 segments x 10 000 events read | cfg = `wfile` (file weights), `wflat` (w = 1), `wstrip`, `wregional`, `wstrip_sf`, `wregional_sf` (`_sf` = seed flattening); data has no `wflat`. Condor clusters 163396 (wfile rho), 163397 (wfile iter), 163398 (wflat), 163399 (wstrip), 163400 (wregional), 163401 (wstrip_sf), 163402 (wregional_sf), 163403-163407 (data wfile, wstrip, wregional, wstrip_sf, wregional_sf). The campaign ran with the section G code before the H4 diagnostic print was added |

PDFs (one per version, in `macros/hijing/`): older ones have fewer pages (9 -> 15) because pages
10-15 were added later. The plot macro reads the eta cut from the file; files before v005 lack it and
are drawn with 0.7, which is what they used.

Every merge excludes segment 00002 (a corrupt input). Its stubs are in `failed_segments/` when they
were moved out.

## Open items

### Decisions for you
1. **Eta cut: decided 2026-09-19, removed** from `DetermineTowerRho` (tower and jet cut). The file
   calibration was derived with the 0.7 cut, so `eta_weights = "file"` is now mis-normalized (F2).
   Replace it with an event-by-event profile, or re-derive the calibration without the cut.
   **Open: which eta-weight mode (file / strip / regional) becomes the default, and whether seed
   flattening is on.** Needs the evaluation in the handoff.
2. **Seed strategy.** Real per-layer seeding is well behind all-layer and iterative seeding. Options:
   an all-layer seed mode in `DetermineTowerRho`, or first test whether the missed truth jets bias rho.
3. **What "iterative" means.** Match the standard chain (as now) or production (5 GeV first-iteration
   threshold; and the production 2nd iteration needs `SetSeedType(1)`).
4. **Source of truth for `jetbackground`:** the fork (`ppg14`) or `flowSub/src/jetbackground`. The
   `DetermineTowerBackground` seed-node fix is uncommitted in the fork.
5. **Cleanup** of `macros/hijing/` and the duplicated files in the old tree ([README.md](README.md#cleanup-suggestions)).

### Physics follow-ups
- Explain the hadronic-layer UE difference (IHCal -20 %, OHCal -28 % for iterative in v005). Use v004
  or a calibration-consistent run: the self-consistent gap is -11 % / -14 % (F2). This needs a
  truth-UE reference to say which method is biased.
- Inspect the iterative response at 5-11 GeV.
- Rerun run 54912 with the current macros (no eta cut, own calibration) over all 25 segments; write a
  data version of the iterative macro if the iterative comparison is wanted on data.
- Only run 54912 has been studied in data; calibrations exist for 122 runs.

### Flow modulation (everything so far is flow off)
- `CaloFlowReco` (section I) now measures event-by-event v2 with jet rejection; nothing reads it yet.
  Open: whether the subtraction should use it, how to correct for the ~0.6 calorimeter response,
  and which Psi2 (sEPD in data).
This directory is named for it, so here is what exists:
- `DetermineTowerBackgroundv1` has `SetFlowMode` (`NoFlow`, `EBE`, `AVG`) and `SetPsi2Mode`
  (`NoPsi2`, `Calo`, `Truth`, `sEPD`); it computes Psi2 and v2 and stores them in the `TowerBackground` node.
- `SubtractTowers::SetFlowModulation(true)` multiplies each tower's UE by
  `max(0, 1 + 2 v2 cos(2(phi - Psi2)))`.
- **Path 1 has no flow modulation at all**: `SubtractTowersRhov1::set_flowMod` exists but nothing reads it.
- So turning flow on in path 2 breaks the path 1 = path 2 identity by construction, until path 1 gets
  the same modulation. The shared arithmetic in `RhoUEProfile.h` is the place to keep them together.

### Known bugs and problems
- `Fun4All_Dijets_AuAu.C` (old tree, production): the second `DetermineTowerBackground` never calls
  `SetSeedType(1)`, so it repeats the first-iteration selection and `SetSeedJetPt(7.0)` has no effect.
- `AnaTreev1` fills the `rho_jet_constituent_*` branches from the **unsubtracted** towers. The debug
  histograms are not affected.
- Sim pass2 DSTs: segment **00002** is corrupt (never closed; the job exits 11) and **00001, 00003,
  00004** are truncated (~0.4-0.5 GB vs ~5.5 GB typical). They report 200 events but only event 0 is
  readable, so their jobs log success after one event. Rerun pass2 for those segments.
- v005 iterative segment **754** failed (`HOME directory not set` at ROOT start-up on a worker node).
  Rerun by hand: `condor/rhosub_sim.sh 754 rhosub_v005 iter`, then merge again.
- `RhoUEProfile.h` is listed in `Makefile.am` in the copy here.
- `DetermineTowerBackgroundv1`'s fallback for rings without a calibrated weight multiplies
  rho cosh(eta) by the strip-average *energy* shape, which already contains cosh(eta), so cosh(eta)
  is counted twice. It is dormant: it has never fired, and it cannot fire with `SetUseEventEtaWeights(true)`.
- **v005 rho path uses a calibration derived for a different rho** (0.7 jet cut in the calibration,
  no cut in v005). See F2. The v005 UE-removed and JES numbers on the rho side carry this.
- `DetermineTowerBackgroundv1`: its seed masks are overwritten before the flow extraction, so its
  flow modes include the jets (section I, code reading only).
- `DetermineTowerRho` (and `RhoSubDebug`'s replica) drop towers with vertex-corrected |eta| > 1.1
  before clustering. `FastJetAlgoSub` (external kT seeds) does not. The two "same" kT
  clusterings therefore have different inputs (F1). Not yet decided whether this is intended.

## Pitfalls learned

- Judge a job by `Job completed successfully` and `^Error:` in its **.out**; the `.err` files only
  carry ROOT warnings. A job can also "succeed" on a truncated input: check the event count per
  segment (~190 selected for sim). A segment histogram file under ~90 KB is a stub.
- Rebuild after the central release moves (`./build.sh`). Results did not change between `new.10`
  and `new.11` (checked by `tools/compare_hists.C` on segment 106), but that is not guaranteed.
- Never `du` the output tree (hundreds of GB on GPFS); it hangs. `ls` is enough.
- Log directories under `condor/logs/` must exist before `condor_submit`.
- `hadd_rhosub.sh` hides `hadd` output; check the "done" line and the file size.
- The login node's `/tmp` is shared (98 GB) and can be full (2026-09-19). A local test writing its
  tree there died at event 152 with `WriteBuffer failed`. Write local test outputs to GPFS.

## Validation checklist for any change

After changing anything in `src/` or the macros:

1. `./build.sh`
2. rerun one segment (12 min) into a scratch tag with `condor/rhosub_sim.sh <seg> <scratchTag> rho`
3. `root -b -q 'tools/compare_hists.C("<scratch hist>","<archived hist for the same segment>")'`:
   **0 differ** means the change did not alter results. If you *meant* to change results, differences
   should be confined to the histograms you expected.
4. In the `RhoSubDebug SUMMARY`: `towers not bit-identical : 0 in 0 events` (rho macro).

## Next steps / handoff: calorimeter v2 (2026-09-23)

1. **Built:** `CaloFlowReco` + `CaloFlowTree` + macro + condor files (section I, REFERENCE.md).
   Validated on 3 segments per sample locally; **no condor campaign run yet** (needs your go-ahead).
2. **Next run:** `condor/submit_caloflow_all.sh [tag] --submit` (dry run without `--submit`): mb, jet10,
   jet20, jet30 x truth, sepd, calo, 15 000 segments each, 10 segments per job = 18 000 jobs
   (missing inputs are caught and listed per job, see REFERENCE.md). The macro now finds its inputs
   through FROG and reads them in full: MB 7.5 min / 3.5 GB, Jet30 4.8 min / 2.4 GB per segment
   (~16 000 CPU hours in total). Trees are identical to the earlier direct-path, branch-selected
   version (all branches, segment 106), and the three Psi2 modes differ only in `_psi2`, `_psi2_src`,
   `_v2`. Then `tools/caloflow_check.C` on the output.
3. **Open questions:** the ~0.6 calorimeter response to v2 (section I); the internal thresholds
   (5 GeV, 3 sigma, R 0.2 / 0.4) were not tuned -- the matched MB/Jet30 table is the figure of merit;
   the sEPD Psi2 is not yet used as the plane in any campaign (`psi2 = sepd`).

**Update 2026-10-02:** the campaign `v001_09232026` is done: 179 964 of 180 000 segment trees; the 36
missing are MB segments 1128 1930 2632 3291 3912 4382 4818 5242 5661 6062 6420 12978 x 3 Psi2 modes, which
have no central DST_GLOBAL (all job logs say so). No crashes or held jobs. The performance analysis
(`condor/submit_caloflow_ana.sh`, REFERENCE.md) was tested on segments 106-108 (all stored sepd/calo-mode v2
agree with the recomputed projection) and **submitted 2026-10-02 from sphnxuser01, clusters 165956-165959**
(mb, jet10, jet20, jet30; 150 jobs each). Then: `condor/caloflow_ana_merge.sh v001_09232026 mb,jet10,jet20,jet30 150`
-> `results/caloflow_v001_09232026/caloflow_ana.{pdf,txt}`. (A DAG does not work here; see REFERENCE.md.) Done 2026-10-02 (second pass,
clusters 165990-165993; the first pass, 165956-165959, had a bug: a few MB-flagged peripheral events have no
HIJING particle in |eta| < 1.1, their NaN truth v2 poisoned the 70-100 % profile bins; fills are now guarded).

### J. CaloFlow performance, full campaign v001_09232026 (2026-10-02)
`results/caloflow_v001_09232026/caloflow_ana.{pdf,txt}`; 2.7 M selected events per sample (MB flag,
|z| < 60 cm), ~2.7 M MB/embedded pairs per jet sample. Centrality from the MBD.

*Established:*
- The sepd- and calo-mode trees are exactly the truth-mode trees reprojected: 42.6 M stored v2 values
  checked against the recomputation, 0 differ. One Psi2 mode is enough for future campaigns.
- sEPD arms are consistent: resolution S 0.18-0.25, N 0.19-0.25, N+S 0.26-0.34, and <cos 2(Psi_S - Psi_N)>
  0.035-0.060 = their product. (The ~0 seen on 600 events was statistics; no phi convention problem.)

*Observed:*
- **Calorimeter response to v2:** calo v2 / truth HIJING v2 (E_T-weighted, wrt Psi_2) = 0.63 for ALL in every
  centrality class 0-80 % (MB, internal rejection; 0.66 with no rejection). CEMC 0.64-0.66, HCALIN 0.63-0.66,
  HCALOUT 0.48-0.54. Event-by-event correlation 0.65 (10-30 %). The field accounts for ~13 % (truth with charged
  phi at the EMCal radius / truth = 0.87); the rest is still unexplained.
- **Masking efficiency:** leading truth jet (|eta| < 0.7, pT > 20 GeV) inside a mask: internal 0.93-0.96 (jet10),
  0.95-0.99 (jet20), 0.99-1.00 (jet30); iterative seeds 0.89-0.92, 0.92-0.94, 0.99. All truth jets > 10 GeV:
  internal 0.61 / 0.91 / 0.96, iterative 0.35 / 0.84 / 0.96.
- **Masking cost:** HIJING E_T masked, 0-10 % -> 50-80 %: internal 0.17 -> 0.08 (jet30), 0.12 -> 0.002 (MB);
  iterative eta strips 0.63 -> 0.54 (jet30); oracle 0.08. Internal regions on a truth jet: 48 % (jet10),
  70 % (jet20), 75 % (jet30); in MB 3.5 regions/event at 0-10 %, 0.03 at 50-80 % (UE fluctuations / HIJING jets).
- **Non-flow left (same event, |v2_emb - v2_MB|), jet30:** no rejection 0.026 / 0.050 / 0.108 / 0.227
  (0-10 / 10-30 / 30-50 / 50-80 %); internal 0.017 / 0.021 / 0.038 / 0.120; oracle 0.015 / 0.019 / 0.036 / 0.116;
  iterative 0.019 / 0.025 / 0.045 / 0.127. Internal is within 10 % of the oracle everywhere and better than the
  iterative seeds. Mean shift with internal rejection -0.0003 / -0.0016 / -0.005 / -0.013, the same as the oracle
  (no rejection: -0.001 / -0.004 / -0.012 / -0.037).
- **Jet10 at 0-10 %: rejection does not pay.** No rejection 0.0085 vs internal 0.0140 (oracle 0.0135). Caveat on the
  metric: embedded and MB events are masked differently, so |dv2| includes the noise of masking itself, which is
  larger than a 10 GeV jet's effect in a central event.
- Algorithm health: failure 1.3-1.7 % (internal; 11.7 % without rejection in jet30, where the jet makes |q2| > 0.5),
  convergence 99.7-99.8 %, 1.5-2.3 iterations. MB masking bias v2 - v2(no rejection): -0.0002 to -0.0018.

*Hypotheses (untested):* the residual mean shift with the oracle (-0.013 at 50-80 %) is jet energy outside the
R = 0.4 masks entering the normalization; the 0.63 response is shower spreading + HCal-radius bending.

*Next:* decide the default rejection (internal; maybe off below some centrality / jet scale); explain or calibrate
the 0.63 response; one Psi2 mode per campaign.

### K. Negative / > 0.5 v2, residuals, masking detail, data (2026-10-02; summary pages 10-14)
*Established (MB sim, full statistics):*
- **A per-event v2 < 0 or > 0.5 is the noise of a one-event estimate, not a bug.** The truth HIJING particles,
  projected the same way onto the true plane, give v2 < 0 in 7 / 2 / 3.5 / 18 % of events (0-10 / 10-30 / 30-50 /
  50-80 %); calo ALL in 18 / 8 / 11 / 29 %, per layer more (HCALOUT up to 41 %). On 10k events the pull
  (v2_calo - 0.63 v2_truth) / q2err has mean 0.0 and RMS 1.05-1.11 in every class: calo values scatter around the
  expected value by exactly their stored error. |q2(ALL)| > 0.5 occurs only at 50-80 % (4.4 %), and those events
  carry the failure flag (v2 = 0); per layer |q2| > 0.5 reaches 6-13 % at 50-80 % and is not flagged
  (no per-layer flag exists; use q2err).
- v2 residual v2(calo ALL, wrt Psi_2) - v2(truth): mean -0.013 / -0.024 / -0.031 / -0.031, RMS 0.022 / 0.026 /
  0.040 / 0.115 (the mean is the 0.63 response). Per layer the RMS is 1-3x larger (HCALOUT worst).
- Psi2 residuals, RMS in rad (<cos 2 dPsi>), 10-30 %: calo ALL - Psi_2 0.44 (0.71); calo ALL - the particles' own
  plane 0.37 (0.79); particles' own plane - Psi_2 0.29 (0.86); sEPD - Psi_2 0.71 (0.34). The calorimeter follows the
  particles' plane better than the reaction plane; part of its RP residual is the particles' own fluctuation.
- Masking (0-80 %): subleading truth jet > 20 GeV masked 0.96 / 0.98 / 0.99 (jet10/20/30; iterative 0.93 / 0.95 /
  0.98); median distance of a 20-40 GeV truth jet to the nearest region 0.04-0.06 (iterative 0.09-0.11, oracle
  0.025); internal regions with E_T/sigma > 5 are on a truth jet in 82 / 93 / 96 %; ~0.9 unmatched regions per
  embedded event. Leading truth jet > 10 GeV missed in 39 % (jet10), 5.5 % (jet20), 1.1 % (jet30) of events
  (iterative 66 / 14 / 2.4 %); when missed, |dv2| is 0.068 vs 0.050 when found (jet10).
*Data:* `macros/data/Fun4All_CaloFlow_Data.C` (run 54912, sEPD-mode trees, MB trigger + classifier), tested on
300 events. Production: cluster 166013 (25 segments, ~8 h each in batch); a detached chain
(`condor/caloflow_data_chain.sh`, log `condor/logs/caloflow_chain_v001_09232026.log`) then submits the data
analysis and merges everything into `results/caloflow_v001_09232026/` (page 14 = data vs sim). Libraries rebuilt
2026-10-02 against `new.6` (the `new` release moved from new.16).
*Data, observed (done 2026-10-02 21:38; 25/25 reconstruction jobs, cluster 166013, ~4 h each; 1 126 844 MB-triggered
events), data vs HIJING MB sim, CaloFlow ALL, 0-10 / 10-30 / 30-50 / 50-80 %:*
- v2 wrt the sEPD plane (raw, not resolution corrected): data 0.0071 / 0.0218 / 0.0253 / 0.0103, sim 0.0063 / 0.0146 /
  0.0176 / 0.0119.
- sEPD S-N <cos 2(Psi_S - Psi_N)>: data 0.127 / 0.156 / 0.101 / 0.020, sim 0.035 / 0.060 / 0.048 / 0.018 -> the
  sEPD resolution (or v2 at forward rapidity) is ~1.6x higher in data than in this simulation.
- calo ALL vs sEPD plane <cos 2 dPsi>: data 0.16 / 0.35 / 0.31 / 0.09, sim 0.15 / 0.25 / 0.21 / 0.08.
- internal masked regions per event: data 4.24 / 2.35 / 0.41 / 0.03, sim 3.52 / 1.43 / 0.23 / 0.03.
- failure fraction at 50-80 %: data 0.019, sim 0.046.
*Resolution-corrected (2026-10-03, `results/caloflow_v001_09232026/caloflow_data54912.pdf`, tools/caloflow_data_summary.C):*
the sEPD resolution from the S-N sub-events reproduces the true one in sim (0.263 / 0.340 / 0.306 / 0.187 vs true
0.259 / 0.335 / 0.298 / 0.165). Data R_sEPD = 0.48 / 0.53 / 0.43 / 0.18. v2{sEPD}/R, calo ALL: data 0.015 / 0.041 /
0.059 / 0.057, sim 0.024 / 0.043 / 0.058 / 0.062 (sim truth x 0.63 = 0.022 / 0.041 / 0.054 / 0.053). **Once the sEPD
resolution is accounted for, data and sim calorimeter v2 agree from 10 to 80 %**; the raw difference was the sEPD
resolution, which is ~1.6x better in data. At 0-10 % data is lower (0.015 vs 0.024). The calo-calo S-N correlation
is also higher in data (0.47 vs 0.41 at 10-30 %).
*Hypotheses (untested):* the larger data correlations are larger flow in data than the HIJING afterburner gives,
or a better sEPD response; the extra regions are real jets (HIJING underproduces them?) or detector features (hot
towers). Next: compare the region positions (eta-phi map) and E_T spectrum in data with sim; resolution-correct
v2{sEPD} with the S-N (sub-event) method in both and compare to the calo response.

### L. Exclusion diagnostics (2026-10-03; `results/caloflow_v001_09232026/caloflow_exclusion.{pdf,txt}`)
Methods in detail: [docs/CALOFLOW_METHODS.md](docs/CALOFLOW_METHODS.md). Analysis re-run on all 150 x 4 sim + 25 data
jobs (clusters 166160-166164, all succeeded); `tools/caloflow_exclusion_summary.C` (6 pages, also run by the merge).
Fractions below are given for the classes 0-10 / 10-30 / 30-50 / 50-80 %.

*Established:*
- Truth-jet (PYTHIA) masks are uniform in phi - Psi2^RP: in-plane fraction 0.500 in every class. This is the
  closure check of the orientation diagnostic.
- HIJING-only internal regions are in-plane relative to Psi2^RP: MB 0.55 / 0.61 / 0.65 / 0.62. The jet30
  regions not on a truth jet give the same values. The afterburner flows HIJING minijets too, so this energy is
  genuinely flowing.
- Relative to the calorimeter's own no-rejection plane the in-plane fraction is much larger (MB 0.59-0.83):
  autocorrelation. Masking is never judged against the calo plane.
- No hot spots in the region maps: the hottest (eta, phi) cell is 1.9x the mean in data and 1.6x in MB.
  Regions reach |eta| ~ 1.07 and show holes at dead-tower clusters.
- Masked fraction of good towers is the same in all layers (one shape for all layers).
  - Internal cones: data 0.13 / 0.08, MB 0.11 / 0.05, jet30 0.17 / 0.12 (0-10 / 10-30 %).
  - Iterative eta strips: data 0.24 / 0.08, MB 0.17 / 0.04, jet30 0.62 / 0.55.
- v2 - v2(NoRej), ALL wrt the sEPD plane:
  - mean within +-0.001 in MB and data in every class;
  - about -0.0003 to -0.0005 per additional internal region (the in-plane preference, at the 1 % level);
  - jet30 RMS 0.03-0.11 (the removed jet).
- 80-99 % of iterative seeds have an internal region within 0.4. Only 10-17 % of internal regions in MB/data have
  an iterative seed nearby (48-79 % in jet30). The internal search is a superset.

*Observed:*
- Relative to Psi_sEPD:
  - data internal regions 0.52 / 0.56 / 0.58 / 0.54;
  - MB 0.52 / 0.54 / 0.55 / 0.54;
  - data iterative seeds 0.56 / 0.63 / 0.64 / 0.56. The seeds are more in-plane, consistent with their flow-off
    subtraction.
- The data/sim difference in the region rate (1.2-1.8x) is not from hot towers.

*Hypothesis (untested):* data has more (or more strongly flowing) minijet structure than HIJING.

### M. Calo v2 with the truth-jet oracle, RP and sEPD planes (2026-10-06; `results/caloflow_v001_09232026/caloflow_v2_oracle.{pdf,txt}`)
The jet samples use CaloFlow_Truth; MB uses NoRej, since it has no jet to mask. ALL slot, classes 0-10 / 10-30 /
30-50 / 50-80 %.

*Established:*
- MB: HIJING truth 0.034 / 0.064 / 0.085 / 0.087; v2{RP} 0.023 / 0.042 / 0.056 / 0.056; v2{sEPD}/R 0.026 /
  0.044 / 0.058 / 0.065 (R = 0.26 / 0.34 / 0.31 / 0.19).
- The HIJING truth v2 is the same in all samples to 1 %: the same events.
- Embedded/MB on the same events:
  - v2{RP}: jet30 0.988 / 0.973 / 0.929 / 0.783 (jet10 and jet20 within 0.02 of this);
  - v2{sEPD}/R: 0.99 / 0.98 / 0.93 / 0.85.
  The oracle does not restore MB v2 in peripheral events.
- PYTHIA truth E_T outside the masks is 1-2 % of the |eta| < 1.1 E_T at 0-30 % and 10-17 % at 50-80 %.

*Hypotheses (untested):*
- That unmasked PYTHIA energy (out-of-cone fragments, PYTHIA UE, jets below 5 GeV) carries no flow and dilutes
  v2 through the denominator. It explains most, but not all, of the 20 % peripheral deficit; the remainder may
  be calorimeter response to that energy.
- v2{sEPD}/R exceeds v2{RP} by 5-30 % (largest at 0-10 % and 50-80 %). This is consistent with the
  event-plane method's sensitivity to v2 and resolution varying together within a centrality bin.

### N. Background-method comparison tree (2026-10-09; built and tested, not yet submitted)

`Fun4All_UEComp_Sim.C` + `UECompTree` (docs/REFERENCE.md, "Background-method comparison tree") save, per event:
- the seeds and constituent towers of the nominal iterative method, the jstgtf03 per-layer rho, and the
  CaloFlow internal search;
- their UE estimates;
- the iterative and CaloFlow v2 wrt Psi2^RP, sEPD and calo;
- truth v2 and Psi2 at each calorimeter face;
- truth jets > 3 GeV;
- the embedded (PYTHIA) share of every tower from the G4 hits.

Tested on 5 jet30, 5 MB and 3 jet20 events (job script end to end).

*Observed:*
- jstgtf03's DetermineTowerBackground reads the seed-type-0 pT cut from `_seed_jet_pt` (default 7); master
  hard-codes 5. HIJetReco.C does not call SetSeedJetPt on the 1st iteration, so on that branch the nominal
  first iteration changes from 5 to 7 GeV.
- The nominal iterative chain with flow on (do_flow = 3) has no |v2| <= 0.5 guard. In a peripheral jet30 test
  event (83 %), iteration 1 measured v2 = 0.58:
  - its modulated UE summed to 77 GeV (0.4 GeV in iteration 2);
  - CopyAndSubtractJets produced 108 "subtracted" jets of 16-144 GeV, all of which became 2nd-iteration seeds.
  How often this happens is to be measured with the trees.

## Next steps / handoff (updated 2026-09-19, after the v006 campaign)

1. **Being investigated:** how to give the rho UE the right eta shape without a calibration tied to
   the rho definition, and how to keep seeds from following the non-uniform response.
2. **Learned:** 1.a is closed (H1). rho's own level is right to within 2-4 % once the jet cut is
   gone; the file calibration over-normalizes the HCal (+32 / +53 %) but its *shape* is good (its
   per-ring ratios are nearly constant). The HCal outermost rings need 2.5-4.5x the central UE (H2).
3. **Ruled out:**
   - REGIONAL as the full answer: it cannot follow the outermost ring.
   - STRIP as implemented: it blows up in low-occupancy events (H4).
   - Divide-by-shape seed flattening: it costs 4-5 points of truth finding and only partly fixes
     the data pile-up (H3).
4. **Uncertain:**
   - what the |eta| ~ 0.7-0.9 seed excess is;
   - why the iterative method is +10 % in the central OHCal rings.
5. **Options for the next step (need your choice):**
   - (a) **Shape-only file weights:** `w / <w>_rings` per event and layer, applied identically in both
     paths (put it in `RhoUEProfile.h`). It is independent of the rho definition and eta cut. It is
     still a calibration file, but it never needs re-deriving when rho changes. A rough estimate from H2
     (scaling the file ratios by flat/file) gives ratios of about 0.93-0.99 in every HCal ring.
   - (b) **Regularized STRIP:** require the layer mean to be significant (e.g. > 3 x its statistical
     error) and fall back to REGIONAL or flat otherwise. Optionally a truncated ring mean against
     hot towers.
   - (c) **Additive seed ranking:** p_T - N_const * rho_local(eta) instead of dividing by a shape.
   Each needs a code change + a v007-style campaign with the same figures of merit.
6. **Files:** v006 merged hists (H); `tools/compare_eta_weights.C`; scratch readers for truth
   efficiency (`h_st_*`), seed |eta| density (`h_seed_eta_*`), JES (`h_jes_rho` / `h_jes_sub1`);
   the diagnostic print in `DetermineTowerRho::CalcStripWeights` (Verbosity > 0, |w| > 5).


## 2026-10-22 — PYTHIA-into-HIJING embedding production and EMCal-only modulation study

- Production started: `docs/EMBED_PRODUCTION.md` (central embedding checked; own jobs keep HIJING-only towers).
  Stage 1 (14,000 jobs, 100 events each) submitted 2026-10-22 12:57; the driver `condor/run_embed_production.sh`
  submits the next stages. Analysis chain: `condor/run_emcflow_chain.sh submit|merge`.
- **2026-10-24:** production essentially complete: 130,830 of 133,000 DSTs (100 events each, verified on 30 random
  files), 18,978 per trigger for Jet10 / 20 / 30 / Detroit; Jet40 / Jet50 finishing; Jet15 stage 6000–7999 was
  lost to a condor authentication timeout (the driver advanced anyway; fixed to retry) and resubmitted (cluster
  394396). 22 jobs per trigger never run: HIJING segments 1128, 1930, 2632, 3291, 3912, 4382, 4818, 5242, 5661,
  6062, 6420 have no central DST_GLOBAL. The 7 triggers share the same 1.9M HIJING events (segments 0–9499): the
  MB comparison has 1.9M independent events, not 13.3M.
- Analysis trees + embedding QA submitted 2026-10-24 13:48: 6,543 jobs (20 DSTs each, ~130 s per DST) of
  `EmcFlowTree` + the new `EmbedQA` (`src/myana/EmbedQA`, histograms; pages via
  `crosschecks/uecomp/macros/embed_qa_plot.C`). Merge per trigger as condor jobs: `condor/emcflow_merge.job`.
  QA (all 7 triggers, 1.9M events each): 90.26 % min. bias with |z| < 60; three-layer response of the embedded
  jet (tower difference, no UE) 0.77, EMCal only 0.46; dE centroid offsets from the truth axis < 0.01 (RMS
  0.03 / 0.02): the vertex reuse is right. Pages `crosschecks/uecomp/pdfs/embed_qa_<trigger>.pdf`.
- **Result (2026-10-24, `crosschecks/uecomp/README.md` section 8, `pdfs/emcflow_<trigger>.{pdf,txt}`):** without
  jets the plain EMCal sum gives 85–87 % of the all-layer n = 1–4 modulation gain and no exclusion helps; with jets
  the plain sum collapses (Jet30: 0.43 / 0.25 / −0.31 at 0–10 / 10–30 / 30–50 %) and the EMCal ring fit with seeds
  > 8 GeV masked by R = 0.2 (one iteration) recovers 74–80 % (random cones) / 87–92 % (EMCal cones) in every jet
  sample, within 0.05 of the truth-jet oracle; at the jet position 46–50 % at 0–30 % with T = 5. Larger masks,
  second iterations and strips never help. **Recommendation:** T = 8 GeV, R = 0.2, n = 1–4, one iteration
  (optionally T = 12 / 8 / 5 for 0–10 / 10–30 / > 30 %). Stitched sample (σ_eff weights, leading-pT windows,
  `pdfs/emcflow_stitched.pdf`): the T = 8 gain is flat in the jet pT from 10 to 60 GeV (0.73–0.77 at 0–10 %),
  continuous across the trigger boundaries. Summary deck: https://claude.ai/artifact/65ej9qFLiTdzLED583QBga
- Cross-check results so far in `crosschecks/uecomp/README.md` sections 1–7 (stitching, pedestal, seeds, rho
  omission, exclusion areas, flow estimation, best UE modulation per method, EMCal-only options).
- **2026-10-29 JES / JER** (`docs/EMBED_PRODUCTION.md`, `pdfs/jes_stitched.pdf`): truth jets matched to PYTHIA-only
  reco jets (new: embedded - HIJING-only towers, HIJetReco jet chain) and to the embedded reco jets of the jstg03 JetPerf
  trees (iterative without flow, rho with the `mb_hijing31_std_v1` payload, verified as the right one: tower scale and
  closure). Stitched over the 7 samples. R = 0.4: PYTHIA-only JES 0.71-0.76 at every centrality; iterative and rho
  recover it within 0.02; JER 0-10 % 0.41 / 0.27 / 0.22 at 20 / 30 / 40 GeV vs 0.19 / 0.16 / 0.14 without UE; the two
  subtractions leave the same UE fluctuation within 0.01.
- **2026-10-29 JES with pT_reco > 5 GeV partners** (complete, 133 / 133 blocks): changes the Gaussian core by ~0.01
  only at 20 GeV in 0-10 % (removes the pT ~ 0 spike); rho / iterative unchanged. Uncut version kept as
  `pdfs/jes_stitched_nocut.pdf`.
- **2026-10-29 random-cone delta pT** (`docs/EMBED_PRODUCTION.md`, `pdfs/rc_deltapt.{pdf,txt}`, jstg03 cones, all
  DSTs): PYTHIA min. bias, all layers, sigma(dpT) 0-10 / 10-30 / 30-50 / 50-80 %: iterative 4.74 / 3.54 / 2.34 / 1.45,
  rho 4.99 / 3.72 / 2.46 / 1.52 GeV (rho 5 % wider in every class and layer), true UE fluctuation 7.06 / 4.91 / 3.02 /
  1.70; means within 0.13 GeV of 0. Jet samples: corrected <dpT> -0.4 to -0.8 (iterative) and down to -1.2 GeV (rho,
  growing with jet pT); about 0.3 GeV of it is PYTHIA soft activity, the rest *hypothesis*: jet leakage into the UE
  estimate.
- **2026-10-29 seed checks with the rho method** (`macros/embed/Fun4All_SeedTree_Sim.C`, `seedcmp_fill.C`,
  `seedcmp_plot.C`, `run_jes_chain.sh seedsubmit|seedfill|seedplot`): all 132,846 DSTs, `pdfs/seeds_rho_v2.{pdf,txt}`.
  Rho seeds are 2 per layer in every event (27-28 % chance match, measured with the HIJING-only towers); iterative
  2nd iteration 0.88-0.89 / 0.99 at 20-30 / 30-60 GeV in every class, rho 0.84 / 0.93 (0-10 %) to 0.97 / 0.98
  (50-80 %); rho finds more 10-20 GeV jets, half of it chance in 0-10 %; rho seeds stop at |eta| ~ 0.7.
- **2026-10-29 rho + EMCal flow** (`src/rhoflow`, `install_rhoflow`, `macros/embed/Fun4All_RhoFlow_Sim.C`,
  `docs/EMBED_PRODUCTION.md`): the jstg03 rho UE with the recommended EMCal flow estimator plugged into
  TowerRhoToBackground (derived class) and an n = 1-4 (and n = 2 only) modulated subtraction, next to the iterative
  subtraction with calo flow in the same job. Validated bit-identical to the jstg03 perf trees and to EmcFlowTree
  configuration 14. All 132,846 DSTs done 23:52 (0 failed); `pdfs/rhoflow_cmp.{pdf,txt}`. Rho + EMCal flow (n = 1-4)
  vs iterative + calo flow: random-cone sigma(dpT) equal in 0-50 % (4.43 vs 4.48 GeV at 0-10 %), 9 % better in 50-80 %;
  UE fluctuation under R = 0.4 jets 10-13 % smaller in 0-50 %, 33 % in 50-80 %; JER (core) 6 % better at 0-10 %, equal
  beyond 30 %; JES within 0.01. Both flow methods over-subtract 1-2 % of pT under the jet (hypothesis: jet-biased
  event plane). Iterative calo flow diverges beyond 70 % centrality.
- **2026-11-04 drop-in flow module for jstg03** (`src/jetbackground_alt/`, README inside): `DetermineTowerFlow`
  (the validated EMCal ring-fit estimator as a stand-alone module: internal seeds and / or an input jet node with the
  prop_SeedItr flag, Psi_n from the calorimeter / sEPD / seed jets) -> `TowerFlowQn` node (q_n, Psi_n, v_n);
  `SubtractTowers` gains `set_flow_source(FLOW_NONE | FLOW_BACKGROUND | FLOW_QN)` + `set_flow_harmonics`. Compiles
  with the jstg03 flags; not yet run on events in this form. Copy into coresoftware/offline/packages/jetbackground.
- **2026-11-04 embedding recipe moved out:** `/sphenix/user/tmengel/embedding` (stand-alone, README inside) holds
  everything needed to regenerate the hijing_emb samples (macros, condor chain, its own libembedana, the production
  log), the inventory of what exists on disk, and the QA that was done. The copies under flowSub (macros/embed,
  condor/embedcalo*, src/myana) are the originals the production ran from and stay as they are.
