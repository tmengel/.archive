# PYTHIA-into-HIJING embedding production (2026-10-22)

**Stand-alone recipe of this production (code, condor chain, QA): `/sphenix/user/tmengel/embedding/README.md`.**

Purpose: optimize the EMCal-only flow modulation of the UE against the HIJING-only tower modulation, with and
without jets, over a range of jet pT. The central MDC2 embedding keeps only the merged event; this production
also keeps the HIJING-only towers of the same event with the same noise.

## Checks of the central MDC2 embedding (`/sphenix/u/sphnxpro/MDC2`, `flowSub/MDC2`)

*Established* from `submit/JS_pp200_signal/pass2_embed_nopileup/rundir/Fun4All_G4_Embed.C` and the release
`G4_Input.C` / `PHHepMCGenHelper`:
- PYTHIA8 is generated in the G4 job (`Input::EMBED`, embedding id 2) and simulated with the full detector; the
  HIJING G4 hits (`G4Hits_sHijing_0_20fm-0000000031-*.root`, 200 events per file, embedding id 0, already
  simulated) are merged in by a `Fun4AllDstInputManager`.
- **Vertex:** `pythia8->set_reuse_vertex(0)`. `PHHepMCGenHelper` copies the HIJING event's collision vertex (x, y, z, t) and
  boost/rotation to the PYTHIA event; no extra smearing. Verified on the central jet20 DST_TRUTH_G4HIT: the two
  events have identical vertices event by event (z = −0.84, −44.4, +1.29, ... cm).
- **PYTHIA configs** (`$CALIBRATIONROOT/Generators/JetStructure_TG/phpythia8_<N>GeV_JS_MDC2.cfg`): Detroit tune,
  `HardQCD:all = on`, `PromptPhoton:all = on`, `PhaseSpace:pTHatMin` = 5.5 / 7 / 10 / 15 / 22 / 29 GeV for
  N = 10 / 15 / 20 / 30 / 40 / 50; `PHPy8JetTrigger` R = 0.4, |η| < 1.5, pT > N. The central Jet10 used the
  minimum-bias config (`SoftQCD:inelastic`) with the 10 GeV trigger instead of the 10 GeV config.
- Remarks: prompt-photon events are included in the "jet" samples (as centrally); the pT-hat floors sit at
  0.5–0.55 × the trigger pT (the pT-hat < 10 contribution to the ≥ 20 GeV window was < 1 %, section 1 of
  `crosschecks/uecomp/README.md`).
- Calorimeter pass (`Fun4All_G4_Calo.C`): `CaloWaveformSim` (template waveforms + pedestal waveforms of a random
  central file `pedestal-54256-0XXXX.root`) → `CaloTowerBuilder` (kWaveformTowerSimv1, software ZS 60 / 30 / 30 ADC)
  → `CaloTowerStatus` → `CaloTowerCalib`; the MC recalibration is inside the waveform sim for run ≥ 28.

## This production

`macros/embed/Fun4All_EmbedCalo.C`, `condor/embedcalo.{sh,job}`, `condor/submit_embedcalo.sh`; modules
`src/myana/NodeRename`, `NodeSizePrint`.

One job = 5 HIJING segments = 1000 events. Per event:
1. HIJING G4 hits of CEMC / HCALIN / HCALOUT and the HIJING HepMC event are read (branch selection: no TPC / MVTX /
   INTT / MICROMEGAS / BBC / EPD hits, no HIJING G4TruthInfo: 4 of the 9.2 GB per file).
2. The tower chain of the release macros runs on the HIJING hits → `TOWERINFO_CALIB_HIJ_<det>`. `CaloWaveformSim`
   and `CaloTowerBuilder` create their output nodes unconditionally, so a second chain in the same job would write
   into orphaned containers (found with `NodeSizePrint`: identical embedded and HIJING towers): `NodeRename` renames
   the first chain's `WAVEFORM_<det>` / `TOWERS_<det>` to `*_HIJ_<det>` at InitRun, before the second chain's
   InitRun, and the first chain's status / calib modules read the renamed nodes.
3. PYTHIA8 (JS config of the trigger, jet trigger as central, vertex reused from HIJING) + Geant4 of the PYTHIA
   event with the full detector; its hits are appended to the same G4HIT nodes.
4. The identical tower chain again on the merged hits → `TOWERINFO_CALIB_<det>` (embedded). Both chains read the
   pedestal waveforms of the same pedestal event, so the noise realization is identical.
5. `MbdOut`, `MbdVertexMap`, `GlobalVertexMap`, `TOWERINFO_CALIB_EPD` come from the central run-31 `DST_MBD_EPD` and
   `DST_GLOBAL` of the same segments (synchronized by the Sync node): HIJING only; the PYTHIA event adds nothing
   measurable to the MBD / sEPD and `MbdDigitization` would need the HIJING G4TruthInfo. Then
   `MinimumBiasClassifier` + `CentralityReco` (sim scales as in `Fun4All_UEComp_Sim.C`), `EventPlaneReco` (sEPD),
   PYTHIA truth jets (`TruthJetInput` embedding flag 2) R = 0.2 / 0.4.
6. Output `/sphenix/tg/tg01/jets/tmengel/hijing_emb/<trigger>/DST_EMBEDCALO_<trigger>_sHijing_0_20fm-0000000031-<firstSegment>.root`
   with the nodes above (no G4 hits, no HepMC, no G4 truth).

Segments ≥ 15000 have no central DST_MBD_EPD / DST_GLOBAL: `macros/embed/Fun4All_MbdEpdGlobal.C`
(`condor/mbdepd.{sh,job}`) produces them (`.../hijing_emb/mbdepd/`) as the central passes do.

Analysis: `src/myana/EmcFlowTree` (`macros/embed/Fun4All_EmcFlow.C`, `condor/emcflow.{sh,job}`): per event the
HIJING-only benchmark q-vectors, an EMCal-only estimator grid (seed thresholds × mask radii × iterations, strips,
truth-jet oracles) on the embedded and on the HIJING-only EMCal, and the cone sums (random cone, truth-jet cones)
that score any estimator offline with the true pedestal.

## Validation (3-event local test + 12-event condor tests, Jet20, segment 0)

*Observed:*
- All output nodes present; the chain runs end to end; `EmcFlowTree` reads the output.
- Embedded minus HIJING-only EMCal: +17 / +32 / +14 GeV in the three events, concentrated in a few towers (7 / 5 / 6
  towers differ by > 0.5 GeV); the embedded G4HIT_CEMC has 4–7k more hits than the HIJING-only (PYTHIA only; the
  HIJING event is not re-simulated).
- Many towers differ at the noise level (10365 of 24576 in the first event): the pedestal waveforms are shared, but the
  waveform sim's photon statistics and timing draws are not, so the HIJING-only towers are not noise-identical to the
  embedded ones away from the jets. Negligible for the modulation.
- HIJING-only EMCal sum vs the central MB DST_CALO_CLUSTER of the same events: 682 / 3.3 / 332 GeV against
  654 / 1.5 / 309 GeV (+4 to +7 %). *Hypothesis:* a calibration or build difference of the central MB pass; it does
  not affect the internal comparison (same chain for both tower sets). Not followed up.
- Timing: the Geant4 of the PYTHIA event dominates, about 110 s / event with the full detector on the login node and
  about 2 min / event on condor (12 events in 25–31 min including ~3 min initialization). The central pass2 log shows
  50 s for its first event. Everything else is < 2 s / event. Variants without the tracking volumes are being timed.
- MBD / sEPD / global extension (`Fun4All_MbdEpdGlobal.C`): 200 events in 5 min, 1.5 MB per segment; 10,000 jobs
  for segments 15000–24999 submitted 2026-10-22.

## Production (started 2026-10-22)

- 100 events per job (half a HIJING segment: `nSkip` = 0 or 100 via `Fun4AllServer::skip`, which needs the DST inputs
  opened with `fileopen`; the MBD / global inputs resync by event number: verified on events 101–102, vertices
  identical to the central DSTs). Full detector in the PYTHIA Geant4 (~2 min / event, ~3.5 h per job), 6 GB
  (measured peak 5.5 GB).
- 7 triggers (Jet10, Jet15, Jet20, Jet30, Jet40, Jet50, Detroit) × 19,000 jobs = 1.9M events per trigger, HIJING
  segments 0–9499, staged by `condor/run_embed_production.sh` (2,000 jobs per trigger per stage, next stage when fewer
  than 3,000 jobs of the trigger are queued; log `condor/logs/embed_production.log`).
- Output `hijing_emb/<trigger>/DST_EMBEDCALO_<trigger>_sHijing_0_20fm-0000000031-<segment>-<half>.root`
  (half 0 = events 1–100, half 1 = 101–200 of the segment).
- **State 2026-10-24:** 130,830 of 133,000 DSTs. 18,978 per trigger is the maximum: HIJING segments 1128, 1930,
  2632, 3291, 3912, 4382, 4818, 5242, 5661, 6062, 6420 have no central `DST_GLOBAL`, so those 22 jobs per trigger
  fail (could be filled with `Fun4All_MbdEpdGlobal.C`). The Jet15 stage 6000–7999 was not submitted (condor
  authentication timeout; the driver counted it as done, now fixed to advance only on a successful submission) and
  was resubmitted by hand (cluster 394396). Every DST checked holds 100 events (30 random files). The seven
  triggers embed into the **same** HIJING events: 1.9M independent HIJING events, 13.3M embedded events.

## Analysis chain (`condor/run_emcflow_chain.sh`)

- `submit`: one job per 20 DSTs (`condor/emcflow_list.job`, `condor/emcflow.sh` loops over `<segment>:<half>`
  items, ~130 s and 0.7 GB per DST), repeatable (DSTs with a tree are skipped). Per DST: `Fun4All_EmcFlow.C` →
  `hijing_emb/emcflow/<trigger>/TREE_EMCFLOW_<trigger>-<segment>-<half>.root` (`EmcFlowTree`) and
  `hijing_emb/emcflow/qa/<trigger>/QA_EMBED_<trigger>-<segment>-<half>.root` (`EmbedQA`, histograms).
  Submitted 2026-10-24 13:48 for the 130,830 DSTs: 6,543 jobs, clusters 394405–394411; all done by 15:10, no
  failures (the 7 DSTs of Jet40 / Jet50 that finished later were picked up by a second `submit`).
- `merge` (per trigger; as condor jobs: `condor_submit emcflow_merge.job -a trigger=<t>`, 15 min, 0.8 GB):
  `emcflow_ana.C` over the trees → `hijing_emb/emcflow/merged/ana_<t>.root`, `hadd` of the QA →
  `merged/qa_<t>.root`, pages `crosschecks/uecomp/pdfs/emcflow_<t>.pdf` and `embed_qa_<t>.pdf` (+ `.txt` tables).
  The macros are compiled in a private directory: the first round lost three triggers to concurrent ACLiC builds
  in `macros/`. Results: `crosschecks/uecomp/README.md` section 8.
- `EmbedQA` (`src/myana/EmbedQA`): event counts (all / towers ok / min. bias / |z| < 60 / both / truth jet > 10),
  z_vtx, centrality, event sequence; per layer the <E_emb − E_HIJ> and <E_HIJ> tower maps, bad-tower map, dE per
  tower, towers with |dE| > 0.5 GeV per event, ΣdE vs leading truth pT, ΣE vs centrality; leading truth jet
  (R = 0.4, |η| < 0.7): Σ_cone dE_T / pT (three layers and EMCal), dE-weighted centroid − truth axis (η, φ), dE
  map around the axis; truth-jet spectra; sEPD Ψ2 flatness and <cos 2(Ψ_sEPD − Ψ_RP)>. Pages:
  `crosschecks/uecomp/macros/embed_qa_plot.C`.
- First QA (Jet30, 300 DSTs, 30k events), *Observed*: 90.3 % min. bias with |z| < 60; 99.8 % with a truth jet
  > 10 GeV, 2.0 per event; response 0.77 ± 0.12 (three layers), 0.46 (EMCal) at 30–40 GeV, flat in pT; centroid
  offsets −0.001 (η), −0.006 (φ) with RMS 0.03 / 0.02: the PYTHIA event sits on the HIJING vertex; towers
  flagged bad in at least one event 1 / 75 / 9 in these 30k events (on the full 1.9M: ~190 / ~1350 / ~500, but none
  in > 1 % of the events: single-event status flags, `pdfs/embed_summary.txt`); ΣE_HIJ (EMCal, 0–10 %) 2041 GeV; sEPD Ψ2 max/min bin 1.2–1.3 (30k events).
- `stitch <t>` / `stitchmerge`: σ_eff per trigger from the `PHGenIntegral` run node of the DSTs (`macros/embed_xsec.C`,
  `condor/embed_xsec.job` → `crosschecks/uecomp/output/xsec_embed.txt`), weight σ_eff / N, leading-pT windows
  (Detroit < 10, Jet10 10–15, Jet15 15–20, Jet20 20–30, Jet30 30–40, Jet40 40–50, Jet50 ≥ 50 GeV); 7 condor jobs
  (`condor/emcflow_stitch.job`) + hadd → `merged/ana_stitched.root`, `pdfs/emcflow_stitched.pdf`.

## JES / JER: truth jets vs PYTHIA-only and embedded reco partners (2026-10-29)

- **No UE subtraction and no reco jets exist in the DSTs or in the EmcFlowTree trees.** The embedded reco jets with
  the iterative (Sub1, `do_flow = 0`) and the rho subtraction come from the jstg03 JetPerf trees
  (`/sphenix/tg/tg01/jets/tmengel/jstg03/rho_calib/perf/v002/emb_<sample>/perf_<DST>.root`, `condor/kin.sh emb`,
  all 18,978 DSTs per sample), which run `HIJetReco` on these DSTs; raw jets (no subtraction) are in the same trees.
- **Rho calibration check** (`crosschecks/uecomp/macros/rhocal_check.C`, segments 0-29, 5413 events): the jstg03 chain
  calls the `mb_hijing31_std_v1` payload (affine, interpolated; s-map and knee of the same chain; eta-window seeds;
  knee 1222.9 for run 31, identical in the std and scaled payloads since the MBD is the same). Tower scale on the same
  HIJING events, hijing_emb HIJING-only / std: IHCal 1.003-1.006, OHCal 1.02-1.04, EMCal 1.08-1.10 (native vs the
  retowered std sums: includes the ~5 % retowering loss); scaled / std: 1.10-1.12 in every layer. Closure in the
  Detroit sample with the std payload, <subtracted UE - true HIJING-only cone E_T> per R = 0.4 cone: EMCal +0.07 to
  -0.02 GeV over Q' (true UE 0.9-31 GeV), IHCal < 0.01, OHCal < 0.04 GeV. **The std payload is the right one; the scaled
  one would over-subtract by ~10 % of beta.**
- **PYTHIA-only reco jets** (`macros/embed/Fun4All_PyReco.C`, `src/myana/PyoTowerMaker`, `JesTree`; condor
  `pyreco.{sh,job}`, `run_jes_chain.sh submit`, 1,330 jobs of 100 DSTs, clusters 431886-431892, 48 s and 0.7 GB per
  DST): towers = embedded - HIJING-only (|dE| < 30 MeV set to 0: noise-level differences of the two waveform-sim draws),
  then the HIJetReco chain on them (RetowerCEMC frac_cut 1, no rescale; TowerJetInput CEMC retowered + HCALIN + HCALOUT,
  MBD vertex; anti-kT FastJetAlgoSub, R = 0.2 / 0.4). Trees `hijing_emb/pyreco/<sample>/TREE_PYRECO_<sample>-<seg>-<half>.root`
  with event info (cent, min. bias, z, MBD charge), truth jets R = 0.4 / 0.2 and the PYTHIA-only jets.
- **Matching and histograms** (`crosschecks/uecomp/macros/jes_fill.C`, `run_jes_chain.sh fill`): the two trees of a
  DST are joined on the MBD z_vtx (bit-identical) with the MBD charge as a check (the jstg03 `evt` is its own counter).
  Min. bias, |z| < 60; truth jets |eta| < 1.1 - R, pT > 10; partner = closest reco jet within 0.75 R for each of
  PYTHIA-only, raw, Sub1, rho; stitched as before (sigma_eff / N, leading-pT windows). Per jet also
  (pT_emb - pT_PYTHIA-only) / pT_truth: the UE left after subtraction with the detector response removed.
- **Pages** `crosschecks/uecomp/pdfs/jes_stitched.{pdf,txt}` (`jes_plot.C`, `run_jes_chain.sh plot`): Gaussian-core JES
  and JER vs truth pT per centrality class, the UE residual (mean, RMS), matching efficiency,
  response distributions.
- **Production (2026-10-29):** the 100-DST jobs were cancelled after 8,665 DSTs and resubmitted at 10 DSTs per job
  (12,400 jobs, clusters 431893-431899; the 6,273 trees written around the cancellation were checked: 100 events,
  none recovered). All 132,846 DSTs done in 40 min, 0 failed; fill 133 jobs (cluster 431904), 132,846 file pairs, 0
  missing, 0 join mismatches, 90 % of the events selected. The Gaussian-core fit searches the peak above 0.15 on 4x
  coarser bins: 1-3 % of the matched subtracted jets have pT ~ 0 and their spike at 0 could exceed the fine-binned peak.
- **Results** (`pdfs/jes_stitched.{pdf,txt}`), *Observed*, R = 0.4, JES / JER (Gaussian core) at truth pT 20-22 / 30-32 /
  40-44 GeV:

  | | PYTHIA-only | iterative (no flow) | rho | no subtraction |
  |---|---|---|---|---|
  | 0-10 % | 0.72/0.19, 0.74/0.16, 0.76/0.14 | 0.72/0.41, 0.75/0.27, 0.76/0.22 | 0.70/0.40, 0.73/0.28, 0.75/0.22 | 2.47, 1.93, 1.64 |
  | 30-50 % | 0.71/0.19, 0.74/0.16, 0.75/0.14 | 0.70/0.27, 0.74/0.20, 0.76/0.16 | 0.70/0.25, 0.73/0.19, 0.75/0.16 | 1.10, 1.01, 0.96 |
  | 50-80 % | 0.71/0.19, 0.74/0.16, 0.75/0.14 | 0.70/0.23, 0.74/0.18, 0.76/0.15 | 0.71/0.21, 0.74/0.17, 0.76/0.15 | 0.84, 0.83, 0.82 |

  - The detector response (PYTHIA-only) is 0.71-0.76 and independent of centrality (the HIJING event does not change
    the calorimeter response to the jet); its JER is 0.19 -> 0.14.
  - Both subtractions recover the PYTHIA-only JES within 0.02 (rho 0.01-0.02 below iterative in 0-50 %, equal in 50-80 %);
    the JER is set by the UE fluctuation: 0.41 / 0.27 / 0.22 in 0-10 % against 0.19 / 0.16 / 0.14 without UE.
  - UE left per jet, (pT_emb - pT_PYTHIA-only) / pT_truth: mean -0.04 at 20 GeV, -0.01 (iterative) / -0.03 (rho) at
    30 GeV in 0-10 % (both slightly over-subtract), RMS 0.30 / 0.21 / 0.15 at 20 / 30 / 40 GeV (iterative and rho within
    0.01; rho 0.003-0.01 narrower). R = 0.2: JES 0.65-0.70 PYTHIA-only, subtracted within 0.02; UE RMS 0.20 / 0.15 / 0.11.
- **Pages extended (2026-10-29; 72 pages since 2026-11-03, when the unsubtracted "no subtraction" set was removed from the pages and the table, still in jes_fill.C):** ratio panels rho / iterative on the JES, JER and UE-RMS pages (rho -
  iterative for the UE mean); R = 0.2 vs 0.4 per method with the ratio R = 0.2 / 0.4 (R = 0.3 not possible: no R = 0.3
  truth or PYTHIA-only jets); 2D pT_reco / pT_truth vs truth pT per method, class and R (column-normalised, core JES
  overlaid) and the 2D UE residual. *Observed*, R = 0.4, rho / iterative at 20 / 30 / 40 GeV: JES 0.978 / 0.972 / 0.976
  (0-10 %) to 1.016 / 1.004 / 1.001 (50-80 %); JER 0.97 / 1.02 / 1.01 (0-10 %), 0.91 / 0.98 / 0.99 (50-80 %: rho better
  at low pT). R = 0.2: rho = iterative within 1 %. R = 0.2 / 0.4: JES 0.91-0.93 (PYTHIA-only) and 0.93-0.95
  (subtracted); JER 1.33-1.41 without UE, 0.73-0.93 with UE in 0-10 % (the smaller cone collects less UE fluctuation),
  crossing 1 at 30-50 %.
- **pT_reco > 5 GeV partner cut (2026-10-29, now the default of `jes_fill.C`, `reco_minpt = 5`):** a truth jet's
  partner is the closest reco jet with pT > 5 GeV within 0.75 R (before: any reco jet). Refilled (cluster 431905, 133
  of 133 blocks) and replotted; the uncut version is kept as `pdfs/jes_stitched_nocut.{pdf,txt}` and
  `hijing_emb/pyreco/fill_nocut`. *Observed*, R = 0.4: the cut removes the partners below pT_reco / pT_truth = 0.25 at
  20 GeV in 0-10 % (the pT ~ 0 spike) and so moves the Gaussian core there by ~0.01 (iterative 0.718 / 0.409 ->
  0.710 / 0.422, rho 0.702 / 0.396 -> 0.695 / 0.407); at 30 GeV and above, and in 10-80 %, the change is <= 0.002.
  rho / iterative unchanged: JES 0.980 / 0.971 / 0.976 (0-10 %), 1.017 / 1.004 / 1.001 (50-80 %); JER 0.964 / 1.022 /
  1.008 (0-10 %), 0.906 / 0.983 / 0.989 (50-80 %). PYTHIA-only unchanged.

## Random-cone delta pT (2026-10-29)

- **Inputs:** the 8 random R = 0.4 cones per event of the jstg03 JetPerf trees (`cone_eta/phi`; E_T per layer of the
  good towers in the cone for the raw, iterative Sub1 without flow, rho-subtracted and HIJING-only towers:
  `rc_{raw,sub1,rhosub,hij}_{CEMC,HCALIN,HCALOUT}`), joined to the TREE_PYRECO trees for centrality and min. bias (MBD
  z_vtx, MBD charge check, as `jes_fill.C`). `crosschecks/uecomp/macros/rc_fill.C` (`run_jes_chain.sh rcfill`, cluster
  431906, 133 jobs, all DSTs of every sample), `rc_plot.C` (`rcplot`) -> `crosschecks/uecomp/pdfs/rc_deltapt.{pdf,txt}`
  (18 pages: distributions per class; <dpT> and sigma vs centrality for all layers and per layer with rho / iterative
  panels; corrected vs standard definition; per jet sample). Not stitched: the UE fluctuation is a property of the
  HIJING event, and the PYTHIA min. bias (Detroit) sample is the reference.
- **Definitions:** corrected dpT = rc_sub - (rc_raw - rc_hij) = true UE - estimated UE in every cone (the PYTHIA E_T in
  the cone is removed exactly, as the HIJING-only towers are known); standard dpT = rc_sub for cones > 0.8 from every
  truth jet with pT > 5 GeV; true UE fluctuation = RMS of rc_hij at fixed 5 % centrality (what a subtraction of the
  centrality-average UE would leave).
- **Results, PYTHIA min. bias, all layers** (*Observed*), <dpT> / sigma(dpT) in GeV:

  | class | iterative (no flow) | rho | true UE fluctuation | rho / iterative sigma |
  |---|---|---|---|---|
  | 0-10 % | +0.11 / 4.74 | +0.02 / 4.99 | 7.06 | 1.05 |
  | 10-30 % | -0.07 / 3.54 | -0.05 / 3.72 | 4.91 | 1.05 |
  | 30-50 % | -0.12 / 2.34 | -0.08 / 2.46 | 3.02 | 1.05 |
  | 50-80 % | -0.13 / 1.45 | -0.08 / 1.52 | 1.70 | 1.05 |

  - Both remove 29-33 % of the event-to-event UE fluctuation in 0-10 % (4.7-5.0 against 7.1 GeV) and less toward
    peripheral (1.45-1.52 against 1.70 in 50-80 %). The rho subtraction's sigma is 5 % larger in every class and in
    every layer (EMCal, IHCal, OHCal separately); its mean is closer to 0 (|<dpT>| <= 0.08 GeV, iterative <= 0.13).
  - The standard definition gives the same sigma (within 0.01 GeV) and a mean 0.13 GeV higher: the PYTHIA min. bias
    E_T in the cones.
  - The JES/JER UE-residual RMS shows rho slightly *narrower* at the jet (0.003-0.01): the random cones measure the
    UE far from the jet, the residual measures it under the jet with the jet's own seeds/exclusion; not a contradiction.
- **Jet samples** (*Observed*): corrected <dpT> is -0.4 to -0.8 GeV for the iterative method in every jet sample
  (flat in jet pT; -0.07 in Detroit) and -0.5 (Jet10) to -1.2 GeV (Jet50) in 0-10 % for rho, growing with the jet pT and
  with centrality; sigma(dpT) is the same as in Detroit within 0.07 GeV. A check on 8 DSTs per sample (all classes):
  cones > 0.8 from the jets carry 0.32-0.42 GeV of PYTHIA E_T in the jet samples, 0.13 in Detroit, and their corrected
  <dpT> is iterative -0.56 to -0.65, rho -0.44 (Jet10) to -0.78 (Jet50). *Hypothesis:* ~0.3 GeV of the offset is the
  PYTHIA event's own soft activity (MPI / ISR, counted as signal by the corrected definition but as UE by both
  subtractions, which is the intended behaviour); the rest is the jet's energy leaking into the UE estimate, larger
  and growing with jet pT for rho (its seed exclusion removes less of a hard jet). Not yet tested directly (would
  need rho from the embedded vs the HIJING-only towers per event).

## Seed checks with the jstg03 rho method (2026-10-29)

- **Inputs:** `macros/embed/Fun4All_SeedTree_Sim.C` (jstg03 environment, the Fun4All_JetPerf_Sim settings: iterative
  without flow; rho affine with the `mb_hijing31_std_v1` payloads, s-map, eta-window seed jets; plus the rho seeds of the
  HIJING-only towers with the same settings as the chance baseline) on every DST (13,286 jobs, clusters
  431908-431914, 132,846 trees, 0 failed); `seedcmp_fill.C` (cluster 431921, 133 blocks, 12.0M min.-bias events
  with |z| < 60), `seedcmp_plot.C` -> `crosschecks/uecomp/pdfs/seeds_rho_v2.{pdf,txt}` (27 pages). Seed sets: iterative
  1st iteration (`HIRecoSeedsRaw_r02`, SeedItr 1), 2nd iteration (`HIRecoSeedsSub_r02`, SeedItr 2), rho
  (`TowerRho_<layer>_MULT_SeedJets`, any layer and per layer). A truth R = 0.4 jet (pT > 10, |eta| < 0.7) is found when
  a seed is within dR < 0.4. Stitched (sigma_eff / N, leading-pT windows).
- **Results** (*Observed*), efficiency at truth pT 10-20 / 20-30 / 30-60 GeV:

  | class | iterative 2nd it. | rho, any layer | rho chance (HIJING-only) | rho, chance-corrected (e - c) / (1 - c) |
  |---|---|---|---|---|
  | 0-10 % | 0.36 / 0.88 / 0.99 | 0.61 / 0.84 / 0.93 | 0.28 | 0.47 / 0.77 / 0.90 |
  | 10-30 % | 0.30 / 0.89 / 0.99 | 0.74 / 0.91 / 0.95 | 0.27 | 0.65 / 0.88 / 0.94 |
  | 30-50 % | 0.26 / 0.89 / 0.99 | 0.88 / 0.96 / 0.97 | 0.27 | 0.83 / 0.94 / 0.96 |
  | 50-80 % | 0.25 / 0.89 / 0.99 | 0.95 / 0.97 / 0.98 | 0.27 | 0.93 / 0.96 / 0.97 |

  - **Rho seeds are a fixed number: 2 per layer, 6 per event, in every event and class** (the highest seed jets of each
    layer, not a threshold). Their coverage (6 x pi 0.4^2 of the |eta| < 0.7 acceptance) gives a 27-28 % chance match,
    measured with the HIJING-only towers; the raw rho efficiency must be read against it.
  - Iterative seeds are threshold-based: 0.56 2nd-iteration seeds per central min.-bias event (all fake), 0.02 in
    30-50 %; in Jet30 1.9-2.6 per event with 20 % / 6 % / 1 % / 0.4 % not on a truth jet (0-10 / 10-30 / 30-50 /
    50-80 %). Rho in Jet30: 55 / 46 / 36 / 28 % not on a truth jet.
  - Above 20 GeV the iterative 2nd iteration is the more efficient (0.99 plateau in every class); rho reaches 0.93 at
    30-60 GeV in 0-10 % (misses 7 % of the jets there: the UE fluctuations compete for the 2 slots per layer, and a dijet
    takes both). Below 20 GeV rho finds more jets, but in 0-10 % half of that is chance.
  - Per layer, rho at 30-60 GeV in 0-10 %: EMCal 0.59, IHCal 0.47, OHCal 0.72 (each layer ranks its own seed jets).
    The EMCal rho seed jets are unsubtracted: 20-50 GeV in central min. bias (OHCal ~6 GeV), so their ranking is set by
    the UE.
  - Rho seeds cover |eta| < ~0.7 only (the event tower range shrunk by R): jets at 0.7 < |eta| < 1.1 are never found
    by them (iterative seeds reach |eta| ~ 1). Both methods find in-plane jets more often at 10-20 GeV (0-10 %: rho
    0.64 -> 0.58, iterative 0.40 -> 0.30 from in- to out-of-plane; chance 0.31 -> 0.23): the flow-modulated UE adds to
    the jet.
  - Consequence for the random-cone result above (*Hypothesis*): rho's chance seeds on UE fluctuations exclude part of
    the UE from rho in every event (wider sigma(dpT)), and its missed / partially excluded hard jets leak into rho
    (the more negative <dpT> with the jet pT).

## Rho + EMCal flow vs the iterative subtraction with flow (2026-10-29, in production)

- **Package `src/rhoflow`** (built in the jstg03 environment: `source /sphenix/user/tmengel/jstg03/setup.sh;
  cd src/rhoflow/build; ../autogen.sh --prefix=/sphenix/user/tmengel/flowSub/install_rhoflow; make install`; the
  Makefile takes the jstg03 jetbackground headers and libraries from `$JSTG03_DIR/install`):
  - `TowerRhoFlowToBackground` derives from the jstg03 `TowerRhoToBackground`: the base fills the calibrated rho UE per
    (layer, eta strip) unchanged (same rho nodes, `mb_hijing31_std_v1` affine payload), then the recommended EMCal
    estimator of section 8 / `EmcFlowTree` configuration 14 runs on the native EMCal towers (ring fit n = 1-4, seeds
    > 8 GeV in a dR < 0.2 window against the ring means, mask R = 0.2, one iteration); v2 = |q_2| and Psi2 =
    arg(q_2) / 2 go into the TowerBackground, all q_n into a `TowerFlowQn` node.
  - `SubtractTowersFlowN`: SubtractTowers with UE x max(0, 1 + 2 sum_n Re(q_n e^{-i n phi})) over a chosen set of
    harmonics (retowered EMCal + IHCal + OHCal, as SubtractTowers).
- **Macro** `macros/embed/Fun4All_RhoFlow_Sim.C`: the jstg03 `Fun4All_JetPerf_Sim.C` chain of `condor/kin.sh emb`
  (iterative without flow Sub1, iterative with calo flow Sub1Flow = `flow_variant_mode` 1, RhoSub, HIJING-only rho and
  towers; same random-cone seed) plus RhoFlow2 (n = 2 term only) and RhoFlow (n = 1-4), R = 0.2 / 0.3 / 0.4 jets and
  random cones for all of them in one JetPerfTreeMaker tree, and a per-event q_n tree (`_qn.root`: Psi_RP, q_1..q_4,
  seeds, masked fraction, the iterative calo-flow v2 / Psi2). 40 s and 0.8 GB per DST, 2.6 MB of output.
- **Validation** (Jet30 000000-0, 18 events): cone positions and the raw / Sub1 / Sub1Flow / RhoSub cone sums and jets
  are bit-identical to the 2026-10-28 jstg03 perf tree of the same DST (so the jstg03 rebuild of 2026-10-29 15:07,
  commit a72c7afd2 "CDBHistos rho UE calibration ...", did not change the rho output; the seed trees that ran across
  it are consistent); q_n identical to EmcFlowTree configuration 14 (max |dq| = 0). jes_fill / rc_fill with source
  "rhoflow" reproduce the perf-source histograms of the common sets exactly.
- **Production:** `condor/run_jes_chain.sh rfsubmit` (PERJOB = 10: 13,286 jobs, clusters 431931-431936, 431938,
  `hijing_emb/rhoflow/<sample>/RHOFLOW_<sample>-<seg>-<half>{,_qn}.root`), then `rffill` (jes_fill.C / rc_fill.C with
  source "rhoflow": all sets, the cone dpT vs |phi - Psi_RP|, the estimators' event-plane resolution and v2) and
  `rfplot` (`crosschecks/uecomp/macros/rhoflow_plot.C` -> `pdfs/rhoflow_cmp.{pdf,txt}`, reference = iterative with flow).
- **Production done (2026-10-29 23:52):** 132,846 trees + q_n trees (18,978 per sample), 0 failed jobs; fills
  (clusters 431942 / 431943): 132,846 file pairs, 0 missing, 0 join mismatches, 10.25M selected events (JES), 12.0M
  min.-bias events (cones). `crosschecks/uecomp/pdfs/rhoflow_cmp.{pdf,txt}` (45 pages).
- **Results** (*Observed*; reference = iterative with calo flow, `flow_variant_mode` 1):
  - Flow estimators (PYTHIA min. bias): event-plane resolution <cos 2(Psi2 - Psi_RP)> EMCal ring fit vs iterative calo
    flow 0.54 / 0.49 (0-5 %), 0.75 / 0.75 (20-25 %), 0.50 / 0.51 (50-55 %), 0.12 / 0.16 (75-80 %): equal in 10-50 %,
    EMCal better in 0-10 %, iterative (three layers) slightly better beyond 50 %. <v2_est> equal up to 70 %; the
    iterative estimate diverges beyond 70 % (<v2> 0.22, 9.7, 0.54, 0.96 in the 70-90 % bins: no clamp).
  - Random cones R = 0.4, all layers, PYTHIA min. bias, sigma(dpT) [GeV] 0-10 / 10-30 / 30-50 / 50-80 %:
    iterative + flow 4.48 / 3.22 / 2.16 / 1.51; rho + EMCal flow (n = 1-4) 4.43 / 3.22 / 2.16 / 1.38; rho no flow
    4.99 / 3.72 / 2.46 / 1.52; iterative no flow 4.74 / 3.54 / 2.34 / 1.45; rho + flow n = 2 only 4.71 / 3.43 / 2.30 /
    1.47; true UE fluctuation 7.06 / 4.91 / 3.02 / 1.70. The flow modulation takes 11-14 % off sigma(dpT) of the rho
    subtraction in 0-50 % (n = 1-4; n = 2 only: 6-8 %); rho + flow equals iterative + flow in 0-50 % and is 9 % better in
    50-80 % (the iterative flow makes peripheral cones worse than no flow: 2.0 vs 1.1 GeV at 85-90 %). <dpT> vs
    |phi - Psi_RP| at 0-10 %: without flow +1.6 (in plane) to -1.5 GeV (out of plane); both flow methods +0.2 / -0.1
    (the rest is the event-plane resolution).
  - Under the jet, R = 0.4, UE residual (pT_sub - pT_PYTHIA-only) / pT_truth at 31 GeV, RMS 0-10 / 10-30 / 30-50 /
    50-80 %: iterative + flow 0.181 / 0.133 / 0.093 / 0.085; rho + flow 0.158 / 0.118 / 0.084 / 0.057; rho no flow
    0.169 / 0.127 / 0.085 / 0.053; n = 2 only 0.161 / 0.119 / 0.082 / 0.054. Rho + flow / iterative + flow = 0.87 /
    0.89 / 0.90 / 0.67 (flat in pT above 20 GeV). Mean: both flow methods over-subtract by 0.01-0.02 of pT_truth
    relative to their no-flow versions (rho + flow -0.015 / -0.019 / -0.019 / -0.013, rho -0.007 / -0.006 / -0.002 /
    +0.004).
  - Gaussian-core JES / JER, R = 0.4, 31 / 42 GeV: 0-10 % iterative + flow 0.735 / 0.286, 0.756 / 0.226; rho + flow
    0.725 / 0.269, 0.743 / 0.212 (JER ratio 0.94 / 0.94); 10-30 % ratio 0.97 / 0.97; 30-50 % 1.00 / 0.99; 50-80 % 0.98 /
    0.98. JES within 0.01. Below 25 GeV in 0-10 % the core fit jumps point to point (e.g. iterative + flow JER 0.317 at
    21 GeV between 0.39 and 0.35): use the residual RMS there.
  - R = 0.2: all four within 1-3 % in JES, JER and residual (flow changes little in an R = 0.2 cone).
  - *Hypotheses:* (1) the over-subtraction under the jet with either flow method is the jet pulling the event-plane
    estimate toward itself (its energy outside the R = 0.2 mask / the iterative seeds), so the modulation is largest at
    the jet; (2) n = 1, 3, 4 help the random cones (6 % in sigma) but not under the jet (n = 2 only is equal or better
    at the jet) because a jet feeds the odd harmonics, q_1 most, of the estimate. Neither tested directly (needs the
    jet - Psi2_est correlation per event).
  - Negative modulation (min over phi of 1 + 2 sum_n Re(q_n e^{-i n phi}) < 0, clamped to 0 in SubtractTowersFlowN;
    150 segments of Detroit and Jet30): never in 0-50 %; 23-25 % of the 50-80 % events with n = 1-4, never with n = 2
    only (<min> 0.86 / 0.79 / 0.66 / 0.21 in the four classes). The n = 1, 3, 4 terms are noise-dominated in
    peripheral events: n = 2 only there (or a centrality-dependent harmonic set) is the obvious refinement.
