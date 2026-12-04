# Reference

How the pieces work. For status and results see [../STATUS.md](../STATUS.md); for running jobs see
[../condor/README_rhosub.md](../condor/README_rhosub.md).

## Fixes made to the code

All in `src/jetbackground/` (committed in the fork as `a1769d2d8 "fix all"` unless noted).

| file | what changed | why |
|---|---|---|
| `SubtractTowers.cc` | copies tower status into the SUB1 container every event | the container is cloned once, so its status bits were stale; bad-channel towers were dropped on a job's first (sim) event |
| `DetermineTowerBackgroundv1.cc` | fills `m_*_tower_eta` in the live tower loop (declares `tower_r`, indexes per eta strip) | the vectors were only filled by `fill_energy_vectors()`, which is never called, so path 2 used cosh(0) = 1 |
| `DetermineTowerBackgroundv1.{h,cc}` | `get_etaWeight(layer, ieta, bool *is_calibrated)`; the reweight branch tests the flag | `get_etaWeight` returned 1.0 both for "no calibration" and "calibrated to exactly 1.0", and the caller tested `== 1.0` |
| `RhoUEProfile.h` (new) | `corrected_eta()` and `ue()`, both in float | one shared arithmetic; see below |
| `SubtractTowersRhov1.cc` | UE via `RhoUEProfile`; float - float subtraction; vertex fallback = first vertex in the map | path 1 rounded differently from path 2 and used z = 0 where path 2 used another vertex |
| `DetermineTowerRho.{h,cc}` | `add_method(method, rho_node, jet_node="")` stores the jets that entered rho; `set_save_fastjet_axis()` | to analyse the jets rho is built from |
| `DetermineTowerBackground.{h,cc}` | an empty `m_jetnode` means the standard node for the seed type (type 0 `AntiKt_TowerInfo_HIRecoSeedsRaw_r02`, type 1 `..._HIRecoSeedsSub_r02`) | commit `4718a71fd` had made the default the *raw* node for both, so a 2nd iteration without `set_jetnode` seeded from unsubtracted jets. **Uncommitted in the fork** |

**Changes made in flowSub only (2026-09-19, not in the fork):**

| file | what changed | why |
|---|---|---|
| `DetermineTowerRho.{h,cc}` | **no eta cut by default**: the tower cut (`set_abs_eta`, on vertex-corrected eta) and the jet cut (`set_jet_abs_eta`) both default to off; setting them restores the old behaviour (old defaults: 1.1 and 0.7) | the full-layer clustering must see exactly the inputs of the external JetReco kT pass (STATUS F1) |
| `DetermineTowerRho.{h,cc}` | `set_eta_profile(ETA_FLAT/STRIP/REGIONAL)`: per-ring weights computed each event and stored in the `TowerRho` node; `set_seed_flattening(bool)`; `add_method(..., seed_node)` saves the excluded seeds | event-by-event eta calibration; seeds not driven by the non-uniform response (STATUS F4) |
| `TowerRho.h`, `TowerRhov1.{h,cc}` | eta weights + profile type stored (`set_eta_weights`, `get_eta_weight(ieta, &valid)`); **`TowerRhov1` class version 1 -> 2** | carry the weights to both subtraction paths |
| `SubtractTowersRhov1.{h,cc}`, `DetermineTowerBackgroundv1.{h,cc}` | `set_useEventEtaWeights` / `SetUseEventEtaWeights`: w from the `TowerRho` node instead of the file | both paths read the same float, so they stay bit-identical |
| `DetermineTowerBackgroundv1.cc` | includes `"TowerRhov1.h"` instead of `<jetbackground/TowerRhov1.h>` | the angle-bracket form compiled against the previously *installed* header, not the source |

**Why `RhoUEProfile.h` exists.** Path 2 stores the UE in `TowerBackground` as `std::vector<float>`,
so it can never carry more than float precision. For the two paths to produce bit-identical towers
every intermediate has to be computed with the same types in the same order by the same code. Both
call these two functions; do not reimplement them inline or the paths drift apart and anti-kT
turns the ULP-level tower differences into different jets.

The only thing left different between path 1 and path 2 on purpose: when no calibrated eta weight
applies (no file, or the event's z-vertex / mbdQ is outside the calibrated range), path 2 uses the
event's own strip shape and path 1 stays flat.

## Modules

**`DetermineTowerRho`** (`src/jetbackground/DetermineTowerRho.{h,cc}`). One instance per layer here.
Clusters that layer's towers (E-scheme, negative-energy towers set to +1 MeV for clustering only)
with kT, R = 0.4 (`set_par`). **Since 2026-09-19 there is no eta cut by default**, so a full-layer
instance clusters exactly what `FastJetAlgoSub` clusters for the external
`Kt_TowerInfo_HIRecoSeedsRaw_r04`. Two optional cuts remain:
- `set_abs_eta(x)`: tower cut on the **vertex-corrected** eta, before clustering. Old default 1.1,
  which dropped an edge ring for |z_vtx| of roughly 7-15 cm.
- `set_jet_abs_eta(x)`: jet cut on the flipped fastjet axis. Old default 0.7 (= 1.1 - R).
  With it the selector is `(!SelectorNHardest(N)) * SelectorAbsEtaMax(cut)`; fastjet applies the
  right operand first, so the eta cut comes first and the N hardest are dropped from what survives.

N = 2 (`set_omit_nhardest`). The seeds are the N jets with the highest fastjet (flipped) p_T. With
`set_seed_flattening(true)` they are instead the N with the highest **eta-flattened** p_T,
`|sum_i p_i / s[ring_i]|` over the flipped constituent momenta. Here `s` is a regional profile
built from *all* jets before any is excluded (median of p_T/N near each ring / global median, i.e.
the REGIONAL estimator). The clustering is unchanged; only which jets are excluded changes. For the
MULT method rho is the median over the remaining jets of `|sum p_T| / N_const` (original, unflipped
momenta), with an empty-jet correction (`CalcPercentile`). The AREA method also exists and is not
used here. With no tower cut its ghosts extend to the largest tower |eta| of the event + 0.05.

`set_eta_profile(p)` stores per-ring weights `w[ieta]` with rho in the `TowerRho` node, each event
(ring = tower eta bin of the input container: 24 for HCal-type and retowered EMCal):
- `ETA_FLAT` (default): nothing stored, w = 1.
- `ETA_STRIP`: `w = <E_T>` of the ring's unmasked good towers / `<E_T>` of all unmasked good towers
  of the instance. Masked = constituents of the excluded seeds. Signed E_T, zero-energy towers
  included. The overall level stays rho; the shape comes from this event. **Unstable when the layer
  mean is near zero** (low occupancy: w explodes or turns negative; STATUS H4). With `Verbosity() > 0`,
  every event with |w| > 5 prints the layer mean, the E_T range and the ring means.
- `ETA_REGIONAL`: `w` = median of p_T/N over the rho jets whose (flipped) axis lies within
  `set_regional_half_width` (default 0.5) of the ring's eta, divided by rho. A ring with fewer than
  `set_regional_min_jets` (3) such jets stays at 1.

If the weights cannot be determined (e.g. no positive energy), nothing is stored and w = 1.
`add_method(method, rho_node, jet_node, seed_node)`: a non-empty `seed_node` saves the excluded
seeds as a JetContainer (physical axis), next to the used jets in `jet_node`.

**`SubtractTowersRhov1`** (path 1). For each target tower node: `E' = E - UE`, with
`UE = rho * cosh(eta_corr) * w(layer, ieta; zvtx, mbdQ)`. `eta_corr` is the tower eta corrected for the
event vertex (vertex type set by `set_globalVertexType`, MBD here). `w` comes from the eta
calibration file, or, with `set_useEventEtaWeights(true)`, from the `TowerRho` node (w = 1 where
none is stored); w = 1 with no calibration or outside its bins. mbdQ is `MbdOut` q(0) + q(1). Bad or NaN
towers are written as E = 0 with their status copied. Output nodes are `MULTSUB_<input node>`
(`set_subSuffix`). `set_flowMod` exists and is unused.

**`DetermineTowerBackgroundv1`** (path 2). Takes the external kT R = 0.4 jets
(`SetSeedJetName`), recomputes each jet's p_T from its constituents, ranks them, and takes the top
`SetNOmitSeeds` (2) as seeds, with **no eta cut**. It masks the seeds' towers (and bad towers),
averages the unmasked towers per (layer, eta strip), and fills `TowerBackground` with
`UE[layer][ieta]`: `rho * cosh(eta_corr) * w` where a calibrated weight applies, otherwise
`rho * cosh(eta_corr) * (strip average / mean of the strip averages)`. That fallback uses the strip
average of *E*, which already rises with cosh(eta), so it counts cosh(eta) twice. It has never fired
and does not fire with `SetUseEventEtaWeights(true)`, which reads w from the `TowerRho` nodes and
treats every ring as calibrated. Seeds are marked
`prop_SeedItr = 1` on the external container. It also has flow options (`SetFlowMode`,
`SetPsi2Mode`), off here. `SubtractTowers` then subtracts `UE[layer][ieta]` per tower into
`TOWERINFO_CALIB_*_SUB1` (`set_inputTowerBackgroundNode`).

**Iterative chain** (`DetermineTowerBackground` v0, `CopyAndSubtractJets`, `SubtractTowers`).
Seed type 0 selects R = 0.2 anti-kT jets on the raw towers by the D criterion
(`SetSeedJetD`, D = max tower E / mean E; also `SetSeedJetPt`, `SetSeedMaxConst`) and writes
`TowerInfoBackground_Sub1`. `CopyAndSubtractJets` subtracts that from the seeds
(`AntiKt_TowerInfo_HIRecoSeedsSub_r02`). Seed type 1 selects subtracted seeds by p_T
(`SetSeedJetPt`, default 7 GeV), tags them `prop_SeedItr = 2`, and writes
`TowerInfoBackground_Sub2`, which `SubtractTowers` uses. Class defaults: D = 4, max const = 3, p_T = 7,
reweighting on.

## Node names

| what | node |
|---|---|
| tower inputs | `TOWERINFO_CALIB_{CEMC_RETOWER,HCALIN,HCALOUT}` |
| rho | `TowerRho_MULT_{CEMC,HCALIN,HCALOUT}` (under `JETBACKGROUND`) |
| stored rho kT jets | `Kt_TowerRho_{CEMC,HCALIN,HCALOUT}_r04` (under `JETBACKGROUND`) |
| external kT seeds (path 2) | `Kt_TowerInfo_HIRecoSeedsRaw_r04` |
| path 1 towers / jets | `MULTSUB_TOWERINFO_CALIB_*` / `AntiKt_TowerInfo_r03_Rho1` |
| path 2 background / towers / jets | `TowerInfoBackground_Rho` / `TOWERINFO_CALIB_*_SUB1` / `AntiKt_TowerInfo_r03_Rho2` |
| iterative seeds | `AntiKt_TowerInfo_HIRecoSeedsRaw_r02`, `..._HIRecoSeedsSub_r02` |
| iterative background / jets | `TowerInfoBackground_Sub1`, `_Sub2` / `AntiKt_TowerInfo_r03_Iter` |
| truth (sim) | `AntiKt_Truth_r03` (JES/JER), `AntiKt_Truth_r04` (seeds) |

In the iterative file the "second" path is the iterative one: histogram suffix `_sub1` means "path B"
(Rho2 in the rho file, Iterative in the iterative file). The labels are stored in the file.

## `RhoSubDebug`

`src/myana/RhoSubDebug.{h,cc}`. Registered last in the chain; writes nothing to the node tree and one
histogram file. The macros configure it with:

| setter | meaning |
|---|---|
| `set_external_kt_node`, `set_background_node`, `set_rho_nodes`, `set_jet_nodes`, `set_saved_kt_nodes` | which nodes to read |
| `set_jet_abs_eta`, `set_input_abs_eta` | the jet and tower eta cuts of its replication of `DetermineTowerRho`. Both default to no cut, like the module; **must equal what the real instances got** |
| `set_saved_seed_nodes` | the module's saved seeds (`add_method(..., seed_node)`); seed methods 2-4 then use them instead of the replica's p_T ranking, and the two are compared per event |
| `set_truth_ue_cuts(dR, jet_ptmin)` | truth-proxy UE: towers farther than dR (1.0) from every `set_truth_seed_node` jet above jet_ptmin (5 GeV) |
| `set_eta_weight_label` | description of the eta weights used, stored in the file |
| `set_bkgd_seed_node(node, itr)`, `set_bkgd_seed_node_iter1(node, itr)` | the seeds of the compared background method: jets in `node` with `prop_SeedItr == itr` |
| `set_seed_share_dR` | radius for "same seed" (0.01 for two R=0.4 kT jets, 0.4 for iterative R=0.2 seeds) |
| `set_truth_jet_node`, `set_truth_cuts(ptmin, absetamax)` | JES/JER: `AntiKt_Truth_r03`, 5 GeV, 0.8 |
| `set_truth_seed_node`, `set_seed_truth_cuts(dR, absetamax)` | seed-vs-truth: `AntiKt_Truth_r04`, 0.4, 1.1 |
| `set_match_cuts(reco_ptmin, dRmax)` | JES match: highest-p_T reco jet above 3 GeV within 0.3 |
| `set_labels` | plot labels, stored in the file |
| `set_nprint` | number of events to print details for |

**Histogram families** (names are prefixes; the plots and the summary use them):
`h_kt_*` external vs internal kT jets; `h_stored_*` the stored `Kt_TowerRho_*` jets; `h_saved_kt_*`
stored vs replication; `h_tow_*`, `p_tow_*` tower differences; `p_ue_*`, `p_flat_*`, `p_rmMULT_*`,
`p_rmSUB1_*`, `p_w_*` UE per eta strip; `h_jet_*` final jets and their differences; `h_truth_*`,
`h_jes_*` truth matching; `h_seed_*` seeds; `h_st_*` seeds vs the two leading truth jets;
`h_kt_njet_ext_minus_all` external minus all-layer replica jet count per event; `p_truthue_*`,
`p_dMULT_*`, `p_dSUB1_*`, `p_wevt_*` truth-proxy UE (below). Metadata (`TNamed`): `label_path1`,
`label_path2`, `label_bkgd_seeds`, `label_bkgd_seeds_it1`, `seed_share_dR`, `jet_abs_eta`,
`input_abs_eta` ("none" = no cut), `eta_weights`. `hadd` sums the histograms; the metadata is not summed.

**Seed-vs-truth definitions.** Leading / subleading truth jet = the two highest-p_T
`AntiKt_Truth_r04` jets with |eta| < 1.1. *Efficiency* = fraction of truth jets that have a seed of
that method within dR < 0.4. *Purity* = fraction of a method's seeds within dR < 0.4 of either.
Seed methods: 0 the compared background method (`DetermineTowerBackgroundv1`, or iterative 2nd
iteration); 1 the all-layer `DetermineTowerRho` replica (**diagnostic only**, no such instance runs);
2-4 the real per-layer `DetermineTowerRho` instances; 5 iterative 1st iteration.

**The replication.** `cluster_like_rho()` repeats `DetermineTowerRho`'s clustering for the all-layer
and per-layer inputs, including the eta cuts (if set) and the N-hardest selection by raw p_T, and
tags each jet `seed` / `used`. Page 9 checks the stored jets against it in both directions. Up to
v005 it applied the tower cut |eta_corr| < 1.1, so the all-layer replica was *not* the same
clustering as the external kT container. With no cuts, `h_kt_njet_ext_minus_all` must be 0 in every
event. `h_kt_njet_*` for the internal collections counts only the **used** jets (total - 2);
`h_kt_njet_ext` counts all jets. With seed flattening the module's used jets differ from the
replica's raw-p_T ranking by design, so page 9 and the "replica jets with no stored partner" count
show those events.

**UE profiles.** `p_ue_*` = the path-B `TowerBackground` UE (Rho2 in the rho file, **iterative** in
the iterative file); `p_flat_*` = rho cosh(eta_corr) with no weight; `p_rmMULT_*` / `p_rmSUB1_*` =
what each path actually removed; `p_w_*` = `p_ue / p_flat`, which is the calibration weight only in
the rho file. `p_truthue_*` = the truth-proxy UE per ring: the mean energy of good towers farther
than dR = 1.0 from every truth R = 0.4 jet above 5 GeV. Embedded PYTHIA jets are thus excluded and
HIJING (minijets included) counts as UE. `p_dMULT_*` / `p_dSUB1_*` = removed minus truth proxy, event
by event; their bin errors are the event-by-event spread (option "s"), which includes the proxy's own
noise. `p_wevt_*` = the event-by-event weight stored in the `TowerRho` node (spread as error).

**What it prints at the end** (`RhoSubDebug SUMMARY`), and what is expected:

| line | expected |
|---|---|
| `towers not bit-identical` | 0 in 0 events (rho macro); large in the iterative macro |
| `jets (all) Rho1 = .., Rho2 = ..` | equal (rho macro) |
| `events with any jet not bit-identical` | 0 (rho macro) |
| `events with a per-layer count mismatch` | 0 |
| `external kT jets vs all-layer replica: events with a different jet count` | 0 (no cuts) |
| `events where the module's saved seeds differ from the replica's pT ranking` | 0 without seed flattening |
| `max \|container rho - TowerRho node rho\|` | 0 |
| `seeds vs the two leading truth jets` | per-method 0/1/2 found and purity |

## Plot pages (`plot_v006_eta_weights.C`)

Compares the eta-weight modes of one campaign (paths hard-wired to `rhosub_v006_*`; edit `ue_modes()`
and `kBase` for another). 8 pages, listed in STATUS section H. Run it from the output directory:
`cd results/<tag> && root -b -q '../../macros/hijing/plot_v006_eta_weights.C("<name>.pdf")'`.
ROOT prints to an A4 page, so the canvas is A4-portrait and the panels are stacked; a wide canvas
comes out small and clipped.

## Plot pages (`plot_rhosub_debug.C`)

1 external vs internal kT jets; 2 the stored kT jets per layer; 3 axis convention (flipped vs
physical; with no eta cut the acceptance panel states that it does not apply); 4 tower agreement;
5 UE per eta strip vs what each path removed; 6 final jets; 7 jet eta/phi; 8 truth-matched JES/JER
(sim only); 9 stored jets vs replication; 10 bitwise agreement; 11 seed eta-phi maps; 12 seed
comparison; 13 kT jet eta-phi maps; 14 seed efficiency vs truth p_T and eta; 15 per-event, dR and
purity. Pages 8, 14, 15 are empty for data. The macro reads `jet_abs_eta` and draws or omits the
acceptance lines accordingly ("none" = no cut; files without it are treated as 0.7). The
truth-proxy and event-weight profiles are not plotted yet.

## Macros

`Fun4All_RhoSubDebug_Sim.C(nEvents, jet_flag, infile, outfile_tree, outfile_hists, run_number, cdbtag, eta_weights, seed_flatten)`
and `_Iter_Sim.C` (same arguments): one pass2 DST in, a tree and a histogram file out. `jet_flag`
only labels the truth branches; the input is the explicit `infile`. `run_number = 31` sets the CDB
timestamp and the calibration lookup. The sim selection is `MinBiasCut` + `ZVertexCut(+-60 cm)`,
about 95 % of events (about 190 of 200 in a typical segment).

`Fun4All_RhoSubDebug_Data.C(nEvents, infile_calo, infile_zdc, infile_sepd, outfile_ana, outfile_hists, cdbtag, neighbor_mbd_run, eta_weights, seed_flatten)`
is the production data reconstruction front end (`Fun4All_Dijets_AuAu.C`) plus the comparison. The run
number is parsed from the file name. The data selection is `TriggerSelect` (packet 14001, trigger 10)
+ `MinBiasCut`, about 45 % of events read. `neighbor_mbd_run` borrows the MBD calibration from
another run for runs with a gap.

**Eta cuts and weights (since 2026-09-19).** `DetermineTowerRho` and `RhoSubDebug` run with no eta
cut (the old `kSeedJetAbsEta` knob is gone from the three live macros; the superseded
`Fun4All_RhoSubDebug.C` still sets a jet cut of 10, which is also no cut). To reproduce v004/v005,
call `set_abs_eta(1.1)` and `set_jet_abs_eta(0.7 or 10)` on the three instances and the matching
`set_input_abs_eta` / `set_jet_abs_eta` on `RhoSubDebug`. `eta_weights` picks w: `"file"` (default;
the calibration file, derived with the 0.7 jet cut, so mis-normalized without it), `"flat"`,
`"strip"`, `"regional"` (event by event, see `DetermineTowerRho`). `seed_flatten = true` ranks the
seeds by eta-flattened p_T. Each `DetermineTowerRho` instance also saves its seeds to
`Kt_TowerRho_<layer>_r04_Seeds`. The condor scripts pass both as optional arguments 4 and 5
(job-file variables `etaWeights`, `seedFlatten`).

## Eta calibration

`RhoEtaCalibLookup::GetCalibPath(run [, "scaled"])` (`src/myana/RhoEtaCalibLookup.h`) returns the run's
own file, else the dataset default; see [../calibrations/rho_eta/README.md](../calibrations/rho_eta/README.md).
Both `SubtractTowersRhov1` (`set_etaCalib_directPath`) and `DetermineTowerBackgroundv1`
(`SetEtaCalib_DirectPath`) must be given the same file.

The sim calibration (`sim/rho_calib_30.root`) was derived from HIJING MB with `DetermineTowerRho` at
its **default jet cut 0.7** (`dijet-ana-auau/macros/hijing/Fun4All_UEScaling_Pass3.C`), with
`<E_tower>` averaged over all good towers per ring and **no jet masking**. `w` absorbs that rho's
normalization, so it is only consistent with rho computed at the same jet cut.

## Numbers to expect

| | |
|---|---|
| sim segment | 200 events read, ~190 selected; ~12 min per segment |
| sim jet30 v005 | 189,673 events (999 segments) rho, 189,479 (998) iterative |
| data run 54912 | 25 segments, 1.13 M selected events; about 3 h per full segment |
| per-segment histogram file | ~100-140 KB (sim); under ~90 KB means a stub |
| kT jets per event | ~45 external (= all-layer replica with no cuts), ~23 used by `DetermineTowerRho` with the 0.7 cut |

## Calorimeter v2: `CaloFlowReco`, `CaloFlow`, `CaloFlowTree` (added 2026-09-23)

Event-by-event v2 of the calorimeter underlying event, per layer and summed, with the hard-scatter
(jet) contribution removed. Independent of the subtraction chains: nothing reads `CaloFlow` yet.

| file | what |
|---|---|
| `src/jetbackground/CaloFlow.h`, `CaloFlowv1.{h,cc}` | DST object (node `CaloFlow`, under `DST/JETBACKGROUND`) |
| `src/jetbackground/CaloFlowReco.{h,cc}` | the SubsysReco that fills it |
| `src/myana/CaloFlowTree.{h,cc}` | tree writer: CaloFlow nodes + truth flow + event planes + truth jets |
| `src/myana/SimEpdGeom.{h,cc}` | creates `TOWERGEOM_EPD` in sim if missing (`EventPlaneReco` needs it; `EpdReco` exits in sim) |
| `macros/hijing/Fun4All_CaloFlow_Sim.C` | the macro, MB and embedded, central MDC2 DSTs |
| `condor/caloflow_sim.{sh,job}`, `condor/submit_caloflow_all.sh` | batch jobs; all samples x all Psi2 modes |
| `tools/caloflow_check.C` | numerical quick look (truth vs calo, MB vs embedded matching) |

### `CaloFlow` contents
Slots `CEMC`, `HCALIN`, `HCALOUT`, `ALL` (= the configured layers together); regions `FULL`,
`SOUTH` (eta rings in the lower half of the detector, by ring index), `NORTH`.
- `get_q2x/y(slot, region)`: acceptance-corrected `<cos 2phi>_E`, `<sin 2phi>_E`. v2 with respect
  to any plane is `q2x cos 2Psi + q2y sin 2Psi` (`get_v2_wrt`); the slot's own plane is
  `atan2(q2y, q2x)/2` (`get_psi2_calo`).
- `get_v2(slot)`: v2 wrt `get_psi2()`, the plane of `get_psi2_source()` (`PSI2_TRUTH` = EventHeader
  `psi_2`, `PSI2_SEPD` = `EventplaneinfoMap` sEPD N+S shifted psi, `PSI2_CALO` = own plane of the
  configured slot, then v2 = |q2| and autocorrelated).
- `get_q2_error(slot)`: statistical error of each q2 component from the ring-fit residuals.
- `get_sumE`, `get_nTowers` (used), `get_nTowersMasked`, `get_nRings` (fitted).
- `get_flow_failure_flag()`: no plane, ALL not measured, or |q2(ALL)| > 0.5 (unphysical, nearly empty
  events). All v2 are then 0; q2 keeps the measured values.
- rejection record: mask shape and radius, iterations, converged, and every excluded region
  (eta, phi, E_T or jet pT, significance, source: 0 internal, n >= 1 external jet list n-1).

### Estimator
Each eta ring's good, unmasked towers are fitted by linear least squares with
`E(phi) = a + sum_{n=1..N} (c_n cos n phi + s_n sin n phi)` (N = `set_max_harmonic`, default 4).
With a complete ring this equals the plain Fourier sum exactly (the harmonics are orthogonal), so
q2 = sum E cos 2phi / sum E. With holes (bad towers, jet masks) the plain sum picks up the hole's own
second harmonic; the fit does not (the extra harmonics keep v1, v3, v4 from leaking into v2).
Rings enter a slot with their full-azimuth integrals, `N a` and `N c_2 / 2`, so
`q2x = sum_k N_k c_2k / (2 sum_k N_k a_k)`. A ring needs `>= min_ring_fraction` (0.5) of its towers
good and unmasked, and more towers than parameters. Energy weighting by default (E_T with
`set_et_weighting(true)`). EMCal: retowered by default (`set_cemc_retowered(false)` for native towers,
where bad EMCal towers are exact holes; with `RetowerCEMC` at `frac_cut = 1` a partly bad retower
keeps a reduced energy, which acts as an azimuthal acceptance dip). Vertex: MBD from
`GlobalVertexMap`, z = 0 if none (as `TowerJetInput`).

### Jet rejection
- **internal** (`REJECT_INTERNAL`, default), iterated:
  1. fit the rings with the current masks;
  2. UE model per tower `a_k (1 + 2 sum_n [q_nx cos n phi + q_ny sin n phi])`, q_n of ALL (dropped if
     |q_n| > 0.5);
  3. UE-subtracted E_T of all layers summed on a grid (IHCal binning in vertex-corrected eta),
     then in a window dR < `seed_radius` (0.2) around each cell;
  4. a local maximum of the window sum is a candidate if it exceeds
     `max(seed_et_min (5 GeV), seed_nsigma (3) * sigma_ring)`, sigma_ring = 1.4826 MAD of the
     window sums in that grid eta ring; position = excess-weighted centroid of the window;
  5. towers within `mask_radius` (0.4) of a region are masked in all layers.
  Regions only accumulate; a candidate within `seed_radius` of an existing region is the same
  object. Stops when nothing new is found, or after `max_iterations` (5). An earlier version let
  regions drop out again: in central MB events borderline 3-7 sigma fluctuations flipped in and
  out and 9 % of events never converged; with accumulation 99.8-100 % converge (segments 106-108).
  **Why flow-modulated:** candidates are ranked on energy above the modulated UE. Ranking raw
  energy would prefer upward UE fluctuations in plane, and masking them biases v2 low.
- **external** (`REJECT_EXTERNAL`): `add_exclusion_jets(node, pt_min, abs_eta_max, seed_itr)`. With
  `seed_itr >= 0` only jets whose `prop_SeedItr` equals it (the container's property is checked with
  `has_property` first, so a container is never modified).
- `set_mask_shape(MASK_ETASTRIP)` masks |deta| < radius at all phi (what `DetermineTowerBackground`
  does for its flow: +-4 eta bins around each seed).

### `Fun4All_CaloFlow_Sim.C`
`(nEvents, segment, jet_flag = -1 (mb) | 10 | 20 | 30, outfile, psi2_mode = 0 truth | 1 sepd | 2 calo,
do_iter_seeds = true, do_sepd = true)`, run 31, CDB tag MDC2. Central MDC2 0-20 fm HIJING
(flow afterburner), no-pileup DSTs, **found through FROG by file name** (as `Fun4All_UEScaling_Pass2.C`)
and read in full:

| sample | DSTs (`<type>_sHijing_0_20fm-...` or `<type>_pythia8_JetN_sHijing_0_20fm-...`) | FROG resolves to |
|---|---|---|
| mb | DST_CALO_CLUSTER, DST_GLOBAL, DST_MBD_EPD, G4Hits (truth HepMC) | `mdc2/shijing_hepmc/fm_0_20/{nopileup/*,g4hits}/run0031/` |
| jetN | DST_CALO_CLUSTER, DST_GLOBAL, DST_MBD_EPD, DST_TRUTH_G4HIT (truth HepMC), DST_TRUTH_JET (`AntiKt_Truth_r02..08`, PYTHIA only) | `mdc2/js_pp200_signal/embed_auau_nopileup/*/0_20fm/run0031/jetN/`, MBD_EPD from `embed_auau/mbdepd/...` |

Cost per 200-event segment on the login node (2026-09-23): **MB 7.5 min, 3.5 GB peak; Jet30 4.8 min,
2.4 GB**, almost all of it reading the truth files (G4Hits is 8 GB per segment, of which 30 MB is the
HepMC map; G4TruthInfo and the G4 hits are the rest). An earlier version read only
`PHHepMCGenEventMap` from them (`BranchSelect`) and took ~1.5 min; its trees were identical
(all branches, 200/200 events, segment 106). ~250 KB of tree per segment.
**Segment N of MB and of every jetN sample holds the same HIJING events** (same event numbers,
b and Psi_n), so MB and embedded trees match event by event on (segment, evt). The HIJING HepMC
event has embedding id 0 (HeavyIon record, flow psi map), PYTHIA id 2. HIJING final-state
particles are status 1 on a single vertex (status 2 = decayed).

Chain: MinimumBiasClassifier + CentralityReco (sim overwrite files, as the other sim macros; no
event is rejected, the flags go to the tree), SimEpdGeom + EventPlaneReco on `TOWERINFO_CALIB_EPD`
(CDB has `SEPD_EventPlaneCalib` for `sHijing_0_20fm` run 31), RetowerCEMC, optionally the
`HIJetReco.C` iterative seed chain (R=0.2 seeds, DTB iter 1 D > 3, CopyAndSubtractJets, DTB iter 2
pT > 7, flow off), then four CaloFlowReco instances, all with the same Psi2:

| node | rejection |
|---|---|
| `CaloFlow` | internal (defaults above) |
| `CaloFlow_NoRej` | none (reference; for a full-acceptance event this is the plain Fourier sum) |
| `CaloFlow_Iter` | external: `AntiKt_TowerInfo_HIRecoSeedsSub_r02` with `prop_SeedItr == 2`, eta strips 0.4 |
| `CaloFlow_Truth` | external: `AntiKt_Truth_r04` pT > 5 GeV, cones 0.4 (the oracle; embedded only) |

The Psi2 mode changes only `<node>_psi2`, `_psi2_src` and `_v2`; q2, masks and truth are identical
(checked, 5 events). Any tree therefore gives v2 for every plane: `q2x cos 2Psi + q2y sin 2Psi` with
`psi_rp[1]` or `sepd_psi2_NS` from the same tree.

### `CaloFlowTree` branches (tree `T`)
- event: `segment run evt zvtx cent centile is_minbias mbd_q_N mbd_q_S`
- truth plane (EventHeader): `b npart ncoll ecc rplane psi_rp[6]` (`psi_rp[1]` = Psi_2, wrapped to
  +-pi/2; `rplane` is the raw HeavyIon angle)
- sEPD: `sepd_psi2_S sepd_psi2_N sepd_psi2_NS` (shifted psi, n = 2)
- HIJING truth (status 1, no neutrinos, |eta| < 1.1): `hij_n hij_sumE hij_sumET`,
  `hij_q2x/y_E`, `hij_q2x/y_ET`, `hij_v2_E`, `hij_v2_ET` (wrt Psi_2), `hij_v2_model_ET` (E_T-weighted
  afterburner input v2(b, eta, pT), MINBIAS algorithm, no fluctuations or scale factors -- copied
  from `AfterburnerAlgo::calc_v2`, keep in step), charged / neutral split
  `hij_{sumET,q2x_ET,q2y_ET,v2_ET}_{ch,neu}`, and `hij_*_ET_emcal`: charged particles' phi taken at the
  EMCal radius (93.5 cm) in a uniform 1.4 T field, those that curl up before it dropped
  (`set_field(bz, radius)`); count-weighted per pT bin `npt hij_pt_n hij_pt_q2x hij_pt_q2y hij_pt_v2`
  (edges 0, 0.5, 1, 1.5, 2, 3, 4, 6, 10, 1000 GeV)
- embedded (every other HepMC event): `emb_n emb_sumE emb_sumET emb_q2x/y_E emb_q2x/y_ET`. The
  HIJING+PYTHIA truth q2 is the sum-weighted combination of the two.
- truth jets (`set_truth_jet_node`, pT > 5 GeV): `tjet_pt tjet_eta tjet_phi tjet_e`
- per CaloFlow node, prefix = node name: `_psi2 _psi2_src _failure _niter _converged _mask_shape
  _mask_R`, arrays [4] over (CEMC, HCALIN, HCALOUT, ALL): `_v2 _q2x _q2y _q2x_S _q2y_S _q2x_N _q2y_N
  _q2err _sumE _ntow _nmask _nring`; excluded regions `_nexcl _excl_eta _excl_phi _excl_et _excl_sig
  _excl_src`; truth diagnostics `_hij_et_masked`, `_emb_et_masked` (fraction of HIJING / embedded
  truth E_T in |eta| < 1.1 inside the excluded regions) and `_tjet_dr` (per truth jet, distance to
  the nearest excluded region, 999 if none).

### Jobs
```bash
cd condor
./submit_caloflow_all.sh [tag]            # dry run: what would be queued (12 clusters x 1500 jobs of 10 segments)
./submit_caloflow_all.sh [tag] --submit   # mb jet10 jet20 jet30  x  truth sepd calo
SAMPLES="mb" PSI2S="truth" NSEG=100 ./submit_caloflow_all.sh test_tag --submit   # a subset
```
Default tag `v001_09232026`. Each job runs `SEGPERJOB` (10) segments one after the other, one ROOT process
and one tree per segment: `caloflow_sim.sh <first seg> <tag> <sample> <truth|sepd|calo> <n segments> <end seg>`
maps the names to the macro's integers. A failed segment does not stop the rest; the job exits 1 at the end
and its .out lists `failed segments: ...`. **FROG not finding an input is not a Fun4All error** (the macro
exits 0 and writes an empty tree), so the script also fails a segment whose log has "Could not open file"
and deletes that tree. `CALOFLOW_NEVENTS=n` in the environment limits the events for a test.
Output: `/sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/<tag>/<sample>/psi2<psi2>/TREE_CALOFLOW_<sample>_psi2<psi2>-<seg>.root`,
logs `condor/logs/caloflow_sim/<tag>_<sample>_psi2<psi2>/`. `request_memory` 6 GB (MB peaks at 3.5 GB).
Full campaign: 18 000 jobs (180 000 segments), ~16 000 CPU hours at the costs above (a third of that
for one Psi2 mode); an MB job takes ~75 min, a jet job ~50 min.
Quick look: `root -l -b -q 'tools/caloflow_check.C+("<mb trees>", "<jet trees>")'`.

### Performance analysis of the campaign (`tools/caloflow_ana.cc`, added 2026-10-02)
Batch analysis of the CaloFlow trees, per sample: how well the masking finds and removes the jets, and how
well the calorimeter measures v2.
```bash
cd condor
./submit_caloflow_ana.sh [tag]            # builds build/caloflow_ana, dry run
./submit_caloflow_ana.sh [tag] --submit   # one cluster per sample, 150 jobs of 100 segments
# when all jobs are done (a few minutes on the login node, or condor_submit caloflow_ana_merge.job -a "tag = <tag>"):
./caloflow_ana_merge.sh <tag> mb,jet10,jet20,jet30 150
```
Each job (`caloflow_ana.sh` -> `build/caloflow_ana`) takes ~2 min and 0.3 GB. The merge (`caloflow_ana_merge.sh`)
`hadd`s per sample, checks there are 150 outputs each, and runs `tools/caloflow_ana_summary.C`. Environment of
the submit script: `SAMPLES`, `NSEG`, `SEGPERJOB`. **No DAG:** the site only accepts condor user logs under
`/tmp/`, and DAGMan aborts at start-up when its node log is in `/tmp` (`DAGMAN_USE_STRICT`), so the two steps
are submitted by hand.
- per-job histograms: `/sphenix/tg/tg01/jets/tmengel/ppg14/caloflow/<tag>/ana/<sample>/HISTS_CALOFLOW_ANA_<sample>-<first>.root`
- merged: `.../caloflow/<tag>/ana/HISTS_CALOFLOW_ANA_<sample>.root`
- summary: `results/caloflow_<tag>/caloflow_ana.pdf` (9 pages) and `.txt` (the numbers)
- job output: `condor/logs/caloflow_ana/<tag>/`

What it does: reads the **truth-mode** trees and recomputes v2 for the three planes from q2 (RP = truth
Psi_2, sEPD N+S, the slot's own calo plane). The sepd- and calo-mode trees are opened only to check that
their stored v2 equals that projection (`h_modecheck`, 0 mismatches on the test blocks). Jet-sample jobs also
read the MB tree of the same segment for the same-event comparison. Selection: MB flag, |z| < 60 cm;
centrality from the MBD in 10 % bins. Missing trees are counted (`h_segments`), not errors.

Main histograms (per instance `<inst>_`, all vs centrality unless noted): `p_v2_<rp|sepd|self>_<slot>`,
`p_res_self_<slot>` and `p_res_selfSN` (calo plane resolution vs truth, and S-N), `h2_v2_vs_truth_c<k>`,
`h2_tjet_all/cov` and `h2_lead_all/cov` ((pT, cent) of truth jets |eta| < 0.7, all and inside a mask),
`h2_reg_all/match` (internal regions, all and within 0.4 of a truth jet > 5 GeV), `p_hij_et_masked`,
`p_emb_et_masked`, `p_nreg_int`, `p_maskfrac`, `p_fail`, `p_conv`, `p_niter`, `p_dv2_match` and
`p_absdv2_match` (v2(embedded) - v2(MB), same event; the oracle is compared with MB `CaloFlow`),
`p_absdv2_match_lead` (vs leading truth jet pT), `p_dv2_mask_mb` (MB: v2 - v2(no rejection)). Global:
`p_truth_v2{,_emcal,_ch,_neu,_model}`, `p_res_sepd{,S,N,SN}`, `p_embfrac`, `p_dv2_truth_emb` (truth-level
contamination: v2 of HIJING + embedded - v2 of HIJING), `h_truth_pt_v2/_n`.

### Data (`macros/data/Fun4All_CaloFlow_Data.C`, added 2026-10-02)
`(nEvents, DST_CALOFITTING, DST_ZDC_RAW, DST_SEPD_RAW, outfile, psi2_mode = 1 sepd | 2 calo, do_iter_seeds)`:
reconstruction as `Fun4All_RhoSubDebug_Data.C` (MBD, sEPD towers + `EventPlaneReco`, ZDC, vertex,
`Process_Calo_Calib`, MB classifier, centrality, RetowerCEMC), events with the MB trigger (bit 10) and the MB
classifier, then `CaloFlow`, `CaloFlow_NoRej`, `CaloFlow_Iter` and `CaloFlowTree` without truth.
`condor/caloflow_data.{sh,job}` (one segment per job, ~0.65 s/event in batch) writes
`.../caloflow/<tag>/data<run>/psi2sepd/TREE_CALOFLOW_data<run>_psi2sepd-<seg>.root`; the analysis treats
`data<run>` as a sample (`SAMPLES="data54912" ./submit_caloflow_ana.sh <tag> --submit`, base mode sepd, one
segment per job) and the merge takes `sample:n` (e.g. `mb:150,...,data54912:25`).
`condor/caloflow_data_chain.sh <cluster> <tag> data54912 25` waits for the reconstruction, submits the analysis
and merges, detached on the submit node.

Analysis additions (2026-10-02): per-event v2 (`<inst>_h2_v2evt_<plane>`, `h2_truth_v2evt`), fractions
`<inst>_p_fneg_<plane>_<slot>`, `p_truth_fneg`, `<inst>_p_fbig_<slot>`; residuals `<inst>_h2_dv2_rp_<slot>`,
`<inst>_h2_dv2_emcal_ALL`, `<inst>_h2_dpsi_{rp,part,sepd}_<slot>`, `h2_dpsi_part_rp`, `h2_dpsi_sepd_rp`,
`h2_dpsi_sepd_SN`; masking `<inst>_h2_sub_{all,cov}`, `_h2_tjet_drmin`, `_h2_reg_dr_pt`, `_h2_reg_et_pt`,
`_h2_reg_sig_{all,match}`, `_p_nreg_fake`, `_p_absdv2_lead_{found,missed}`, `_p_emb_et_masked_lead`.
Summary pages 10-14.

### Data vs simulation plots (`tools/caloflow_data_summary.C`, added 2026-10-03)
`root -l -b -q 'tools/caloflow_data_summary.C("<ana dir>", "results/caloflow_<tag>/caloflow_data54912", "data54912")'`
(also run by `caloflow_ana_merge.sh` for every merged data sample). Six pages, data over HIJING MB sim: raw
v2{sEPD} per method and per layer; sEPD resolution from the S-N sub-events (k = 1 resolution function; checked
against the true resolution in sim) and v2{sEPD}/R with the sim truth; calo-vs-sEPD plane per layer and calo S-N;
per-event v2 and the fraction < 0 / |q2| > 0.5; masking (regions per event, masked fraction, iterative seeds, region
E_T spectra, significance, eta); health (failure, convergence, iterations, q2 error).

### Exclusion diagnostics (`tools/caloflow_exclusion_summary.C`, added 2026-10-03)
`root -l -b -q 'tools/caloflow_exclusion_summary.C("<ana dir>", "results/caloflow_<tag>/caloflow_exclusion", "data54912")'`
(also run by `caloflow_ana_merge.sh`).

Six pages for data, MB and jet30:
1. region eta-phi maps and projections;
2. regions per event and iterations;
3. in-plane fraction of regions (|dphi| < pi/4) relative to Psi2^RP, Psi_sEPD and the NoRej calo plane;
4. masked fraction;
5. v2 - v2(NoRej) wrt the sEPD plane, against centrality and against N regions;
6. internal/iterative overlap.

Histograms in `caloflow_ana.cc` (per instance):

| Histogram | Content |
|---|---|
| `h2_reg_etaphi` | region (eta, phi) |
| `h2_nreg` | regions per event |
| `h2_niter` | iterations |
| `h2_reg_dphi_{rp,sepd,calo}` | region phi relative to each plane |
| `h2_reg_dphi_rp_fake` | same, for internal regions with no truth jet within 0.4 (embedded) |
| `p_maskfrac_<slot>` | masked fraction per layer |
| `h2_dv2mask` | v2 - v2(NoRej) |
| `p_dv2mask_nreg` | v2 - v2(NoRej) against regions in the event |
| `p_ovl_int`, `p_ovl_iter` | overlap between the methods |

How every method works, and the definitions: [CALOFLOW_METHODS.md](CALOFLOW_METHODS.md).

### Calo v2 with the truth-jet oracle (`tools/caloflow_v2_summary.C`, added 2026-10-06)
`root -l -b -q 'tools/caloflow_v2_summary.C("<ana dir>", "results/caloflow_<tag>/caloflow_v2_oracle")'`
(also run by `caloflow_ana_merge.sh`). The jet samples use `CaloFlow_Truth`. MB uses `CaloFlow_NoRej`, because
there is no embedded jet to mask. Calo v2 (ALL and per layer) is shown wrt Psi2^RP, wrt Psi_sEPD raw, and as
v2{sEPD}/R (S-N resolution of each sample), with the HIJING truth v2.

Pages:
1. per sample;
2. overlays, embedded/MB on the same HIJING events, calo/truth, and v2{sEPD}/R over v2{RP};
3. per layer.

One sample on its own: `root -l -b -q 'tools/caloflow_v2_sample.C("<ana dir>", "results/caloflow_<tag>/caloflow_v2_jet30", "jet30")'`.
Its truth reference is the number-weighted HIJING v2, sum cos 2(phi - Psi2) / N, over all pT, rebuilt from the
per-pT-bin sums. Setting `kTruthFirstPtBin` = 1 drops the 0-0.5 GeV bin. The E_T-weighted truth is not shown.

Pages:
1. v2 and calo/truth;
2. per layer;
3. truth v2(pT) and the particle share per pT bin.

## Background-method comparison tree: `UECompTree` (added 2026-10-09)

**Macro:** `macros/hijing/Fun4All_UEComp_Sim.C(nEvents, segment, jet_flag, outfile, iter_flow = 3, do_pythia_towers = true, truth_jet_ptmin = 3)`.

**Jobs:**
- `condor/submit_uecomp_all.sh <tag> [--submit]`, built on `uecomp_sim.{sh,job}`. Environment: `SAMPLES`, `FIRSTSEG`, `NSEG` (default 1000), `SEGPERJOB` (default 10), `ITERFLOW`.
- Output: `/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/<tag>/<sample>/TREE_UECOMP_<sample>-NNNNN.root`.
- Logs: `condor/logs/uecomp_sim/<tag>_<sample>/`.

### Chain

1. **Nominal iterative method** (`HIJetReco.C` `MakeHITowerJets`, `do_flow = iter_flow`):
   - raw R = 0.2 seeds, built with `HIJETS::GetFJAlgo`;
   - `DetermineTowerBackground` iteration 1 (seed type 0, D > 3, pT > 5);
   - `CopyAndSubtractJets`;
   - iteration 2 (seed type 1, pT > 7).

   flowSub's `DetermineTowerBackground` reads the seed-type-0 cut from `SetSeedJetPt` (default 7); master hard-codes 5, so the macro sets 5. jstgtf03 also reads `_seed_jet_pt`, so the stock `HIJetReco.C` would silently change from 5 to 7 GeV there.

   A twin of iteration 2 with `SetFlow(1)` (`TowerInfoBackground_Sub2_CaloPlane`) gives the calorimeter plane Ψ_c and |q2| from the same seeds and strips. Then v2(Ψ) = |q2| cos 2(Ψ − Ψ_c) exactly; checked: `iter_v2_sepd` equals the nominal sEPD-plane v2 to the last digit.
2. **Per-layer rho as on coresoftware jstgtf03.**
   - `DetermineTowerRhoJstg` is a verbatim port of jstgtf03's `DetermineTowerRho`, renamed. `prop_signedSumeT` is used as `static_cast<Jet::PROPERTY>(14)` because the central jetbase lacks it.
   - Plus jstgtf03's `TowerRhoToBackground`.
   - One instance per layer: MULT, kT R = 0.4, 2 hardest omitted. Seeds in `TowerRho_<LAYER>_MULT_SeedJets`, UE in `TowerInfoBackground_Rho`.
3. **CaloFlow.** Internal rejection (`CaloFlow`, `set_store_detail(true)`) and `CaloFlow_NoRej`.

### Tree `T`

Layers: 0 = EMCal (retowered), 1 = IHCal, 2 = OHCal. Flat UE arrays are `[layer * 24 + ieta]`.

| Branches | Content |
|---|---|
| `segment run evt zvtx cent centile is_minbias mbd_q_N mbd_q_S` | event |
| `calo_sumET[3]` | event: towers / cosh η_corr |
| `b npart ncoll ecc psi_rp[6]` | truth event |
| `sepd_psi2[3] sepd_q2x[3] sepd_q2y[3]` | sEPD planes (S, N, NS) |
| `iter1_*` | iteration-1 seeds (SeedItr 1, raw jets, `_prop` = SeedD) |
| `iter2_*` | iteration-2 seeds (SeedItr 2, subtracted pT; constituents from the raw jet with the same id) |
| `rho_*` | per-layer rho seeds (`_src` = layer, `_prop` = signedSumeT) |
| `<seed set>_pt eta phi e prop src ncon` | per seed |
| `<seed set>_con_seed layer ch ieta iphi e eta phi` | constituent towers; calibrated E, vertex-corrected η |
| `cf_reg_eta phi et sig src` | internal regions |
| `cf_rt_reg layer ch ieta iphi e ue eta phi` | seed-window towers, with the flow-modulated UE each was judged against |
| `cf_ring_layer ieta eta a nused fitted` | UE model: ring constants |
| `cf_qnx/qny[4*6]` | UE model: harmonics n = 1..6 per slot |
| `cf_q2x/q2y/q2err/sumE/nmask[4]` | CaloFlow per slot |
| `cf_v2_rp/sepd/calo[4]` | CaloFlow v2 per slot; calo = own ALL plane |
| `cfnorej_*` | same for no rejection |
| `iter1_bkg_ iter2_bkg_ iter2c_bkg_ rho_bkg_` + `ue[72] v2 psi2 nstrips failure` | `TowerBackground` UE |
| `iter_psi2_nominal iter_v2_nominal iter_psi2_calo iter_v2_rp iter_v2_sepd iter_v2_calo iter_failure` | iterative v2 |
| `rho_rho[3] rho_sigma[3]` | rho |
| `hij_surf_* emb_surf_*` + `[4]` | truth at the vertex, EMCal face (93.5 cm), IHCal face (115 cm) and OHCal face (177 cm): `n sumET q2x_N q2y_N v2_N psi2_N q2x_ET q2y_ET v2_ET psi2_ET` |
| `tjet04_* tjet02_*` | truth jets > 3 GeV (embedded samples): `pt eta phi e m ncon`, `con_jet pid embed pt eta phi e` |
| `emb_tower_layer ieta iphi g4_all g4_emb e_reco e_emb` | towers with embedded share ≥ 1%; `e_emb = e_reco · g4_emb / g4_all` |
| `g4_nhits g4_nhits_noparticle` | hit counts behind `emb_tower_*` |

**Truth at the calorimeter faces.** Charged particles follow a helix in Bz = 1.4 T out to the coil radius (150 cm, approximate) and a straight line beyond it. Particles that curl up before a face are not counted there.

**Embedded tower energy.**
- Source: `DST_CALO_G4HIT` and `G4TruthInfo`.
- Hit weight: light yield, or edep where a hit has none.
- Embedded means `isEmbeded > 0`; HIJING is ≤ 0.
- Hits are mapped to towers by position: η from the origin on the IHCal grid for EMCal and IHCal, and on the OHCal grid for OHCal.
- Check on 5 events, corr(E_reco, G4) for towers above 0.3 GeV: EMCal 0.98 (371 towers), OHCal 0.94 (141), IHCal 0.58 (only 10 towers).

**Size.** About 25–35 kB per event for the embedded samples, about 15 kB for MB; 1–3 s per event; about 0.9 GB memory for jet30.

## PYTHIA-into-HIJING embedding and the EMCal-only modulation study (added 2026-10-22)

Documented in [EMBED_PRODUCTION.md](EMBED_PRODUCTION.md): `macros/embed/Fun4All_EmbedCalo.C` (production),
`Fun4All_MbdEpdGlobal.C` (MBD / sEPD / vertex for segments ≥ 15000), `Fun4All_EmcFlow.C` (analysis: `EmcFlowTree`
+ `EmbedQA`), `condor/run_embed_production.sh` (staged submission), `condor/run_emcflow_chain.sh submit|merge` and
`condor/emcflow_merge.job`; modules `src/myana/EmcFlowTree`, `EmbedQA`, `NodeRename`, `NodeSizePrint`; summaries
`crosschecks/uecomp/macros/emcflow_ana.C`, `emcflow_plot.C`, `embed_qa_plot.C`. DSTs and trees under
`/sphenix/tg/tg01/jets/tmengel/hijing_emb/`.
