# UECompTree cross checks

Step-by-step checks of the background-method comparison trees (`UECompTree`, tag `v001_10092026`).
The tree contents are in `../../docs/REFERENCE.md`, section "Background-method comparison tree"; a reader template is `../../tools/uecomp_read.C`.

| Directory | Contents |
|---|---|
| `macros/` | the check macros and tools |
| `pdfs/` | resulting plots, each with a `.txt` of the numbers |
| `output/` | small outputs, e.g. cross sections |
| `bin/` | compiled tools |
| `logs/` | condor logs |

## 1. Stitching the jet samples

The Jet10, Jet20 and Jet30 embedded samples are different PYTHIA8 setups. Each keeps only events with an R = 0.4 particle jet (`PHPy8JetTrigger`, particles with |η| < 1.5) above its threshold:

| Sample | PYTHIA8 setup | Jet filter | σ_gen in HepMC |
|---|---|---|---|
| Jet10 | Detroit tune, `SoftQCD:inelastic` | > 10 GeV | 42 mb |
| Jet20 | `HardQCD:all` + `PromptPhoton:all`, pT-hat > 10 | > 20 GeV | 5.2 × 10⁶ pb |
| Jet30 | `HardQCD:all` + `PromptPhoton:all`, pT-hat > 15 | > 30 GeV | 1.6 × 10⁵ pb |

Configs: `$CALIBRATIONROOT/Generators/phpythia8_detroit_minBias.cfg` (Jet10) and `JetStructure_TG/phpythia8_{20,30}GeV_JS_MDC2.cfg`. Trigger settings: `/sphenix/u/sphnxpro/MDC2/submit/JS_pp200_signal/pass1/rundir/Fun4All_G4_JS_pp_signal.C`.

**Cross sections.**
- The HepMC σ_gen is the cross section before the jet filter, so it cannot be used directly.
- `PHPythia8` writes a `PHGenIntegral` run node with N_processed (events kept by the filter) and the integrated luminosity N_generated / σ_gen. Then σ_eff = σ_gen × filter efficiency = Σ N_processed / Σ L.
- `bin/uecomp_xsec` computes this over the segments used (source: `macros/uecomp_xsec.cc`) and writes `output/xsec_<tag>.txt`.

**Event selection.** Each event is classified by its leading R = 0.4 truth jet with |η| < 1.1. All of that jet's constituents lie inside the filter's |η| < 1.5, so the filter is fully efficient above its threshold.

| Sample | Window |
|---|---|
| Jet10 | 10 ≤ pT_lead < 20 GeV |
| Jet20 | 20 ≤ pT_lead < 30 GeV |
| Jet30 | pT_lead ≥ 30 GeV |

Events outside their sample's window are dropped. Each kept event gets weight = σ_eff / N_events(sample), in pb.

**Running it.** `run_stitch.sh <tag>` (condor: `condor_submit run_stitch.job`) runs `uecomp_xsec` and `macros/stitch_jets.C`. Output: `/sphenix/tg/tg01/jets/tmengel/ppg14/uecomp/<tag>/jets_stitched/TREE_UECOMP_jets_stitched.root`. It contains every `UECompTree` branch plus `stitch_sample`, `weight`, `lead_pt` and `lead_eta`, and a `stitch_info` `TNamed`.

**Distributed version** (used for the full 3 × 15,000 segments). Run on the login node:

    nohup ./run_stitch_chain.sh <tag> [nSeg=15000] [segPerJob=500] > logs/stitch_chain_<tag>.log 2>&1 &

Each stage is submitted when the previous one has finished and all its outputs exist:
1. **Cross sections:** 90 jobs (`stitch_part.sh xsec`, `bin/uecomp_xsec` per sample and 500-segment block). `macros/combine_xsec.py` combines them into `output/xsec_<tag>.txt`, including the total tree events per sample.
2. **Stitching:** 90 jobs (`stitch_part.sh stitch`, `stitch_jets.C` in per-sample mode). Weights use the combined σ_eff and the sample's total N, so they are identical to a single job's. Parts go to `jets_stitched/parts/`.
3. **Merge and plots:** one job (`stitch_part.sh merge`). `macros/merge_parts.C` fast-merges the parts into `TREE_UECOMP_jets_stitched.root` (one file; the maximum tree size is raised) and rewrites `stitch_info`. Then `plot_truth_spectra.C` runs.

Logs: `logs/stitch_chain_<tag>.log`, `logs/stitch_{xsec,stitch,merge}/`. Interrupted at a stage: rerun the chain; it clears and redoes everything.

**Check.** `macros/plot_truth_spectra.C` writes `pdfs/truth_spectra.pdf`:
- pages 1–3: leading, inclusive R = 0.4 and inclusive R = 0.2 truth-jet dσ/dpT, split by sample, with the ratio to a smooth fit;
- page 4: each sample alone, without windows. Where two samples are both fully efficient, their spectra must agree; this checks the cross sections independently of the stitching.

### Result, v001_10092026 segments 0-999 (2026-10-13; `pdfs/truth_spectra_seg0-999.{pdf,txt}`, file `jets_stitched/TREE_UECOMP_jets_stitched_seg0-999.root`)

**Cross sections** (1000 segments each):

| Sample | σ_eff | File-to-file rms | Weight |
|---|---|---|---|
| Jet10 | 4.037 × 10⁶ pb | 0.29 × 10⁶ | 20.2 pb |
| Jet20 | 6.223 × 10⁴ pb | 0.44 × 10⁴ | 0.311 pb |
| Jet30 | 2.508 × 10³ pb | 0.17 × 10³ | 0.0125 pb |

**Stitched file:** 431,973 events, 9.6 GB.

| Sample | Kept | Below window | Above window |
|---|---|---|---|
| Jet10 | 156k | 41k | 3k |
| Jet20 | 134k | 61k | 6k |
| Jet30 | 142k | 58k | — |

*Established:*
- **The 30 GeV boundary is smooth.** Jet30/Jet20 above 30 GeV = 0.986 ± 0.013, and the stitched/fit ratio is continuous there: 1.006 → 0.988.

*Observed:*
- **The 20 GeV boundary is not smooth.** Jet20/Jet10 above 20 GeV = 0.753 ± 0.014, flat from 20 to 45 GeV. The stitched spectrum steps by about 20% at 20 GeV (stitched/fit 1.12 → 0.91). This holds for leading and inclusive R = 0.4 jets.
- R = 0.2 inclusive jets show no step at 20 GeV (0.93 → 0.93). Why is not checked; a possible reason is that R = 0.2 jets near 20 GeV mostly sit in events whose leading R = 0.4 jet is above 20.
- The Jet10 and Jet20 configs share the same tune, PDF and MPI settings. They differ only in process: `SoftQCD:inelastic` vs `HardQCD:all` + `PromptPhoton:all` with pT-hat > 10.

*Hypotheses (untested):*
- Leading R = 0.4 jets of 20–45 GeV that come from pT-hat < 10 GeV processes. Jet20 cannot contain them; the minimum-bias Jet10 sample can.
- The MB (MPI-based) and hard-process generation differ in normalization at fixed pT. The flatness of the ratio up to 45 GeV favours this.

Next: compare the pT-hat (HepMC `event_scale`) of Jet10 events with a leading jet above 20 GeV.

The ratio-to-fit panels of pages 1–3 also fall above 45 GeV. That comes from the fit form (χ²/ndf ≈ 1100/15), not from the stitching.

### Result, full sample (2026-10-13; `pdfs/truth_spectra.{pdf,txt}`, 1 GeV bins)

**Inputs:** 3 × 15,000 segments (3M events per sample). σ_eff = 4.034 × 10⁶ / 6.216 × 10⁴ / 2.502 × 10³ pb. The wiki's run-30 values are 3.997 × 10⁶ / 6.218 × 10⁴ / 2.502 × 10³.

**Stitched:** 6,478,145 events.

| Sample | Kept | Below window | Above window |
|---|---|---|---|
| Jet10 | 2.34M | 0.62M | 0.04M |
| Jet20 | 2.00M | 0.91M | 0.09M |
| Jet30 | 2.13M | 0.87M | — |

*Observed:*
- **The Jet30 filter is not fully efficient in the first GeV.** Jet30/Jet20 is 0.94 in 30–31 GeV and consistent with 1 from 31 GeV up (0.974 ± 0.003 averaged over > 30 GeV). This agrees with the wiki's R = 0.4 threshold of 32 GeV. The stitched spectrum is therefore about 6% low in the 30–31 GeV bin.
- **Jet20/Jet10 = 0.765 ± 0.004, flat from 20 GeV up.** The stitched spectrum steps by about 20% at 20 GeV (stitched/fit 1.18 → 0.96). The flat normalisation offset hides any Jet20 turn-on. The wiki would start Jet20 at 21 GeV, which does not change the step.
- The ratio-to-fit is curved overall: the simple fit form does not describe the spectrum (χ²/ndf ≫ 1). Only the discontinuities at 20 and 30 GeV are meaningful.

*Next:*
- Move the Jet30 threshold to 32 GeV (Jet20 window 20–32 GeV).
- Understand the Jet10/Jet20 normalisation (pT-hat of Jet10 events with a leading jet above 20 GeV) before choosing the Jet10/Jet20 boundary.

### pT-hat diagnostic (2026-10-13; `pdfs/pthat_diag.{pdf,txt}`, all 3 × 15,000 segments)

`bin/pthat_diag` (source `macros/pthat_diag.cc`, 450 jobs, `stitch_part.sh pthat`) pairs the PYTHIA pT-hat (HepMC `event_scale`) and process code of every event with its leading R = 0.4 truth jet (|η| < 1.1). All events were paired. Summary: `macros/pthat_diag_plot.C`.

*Established:*
- **Missing phase space does not cause the Jet10/Jet20 step.**
  - Jet10 events with pT_lead ≥ 20 GeV and pT-hat < 10 GeV (unreachable for Jet20) are 0.8% at 20–21 GeV and fall to 0 by 35 GeV.
  - Requiring pT-hat ≥ 10 in Jet10 barely changes the ratio: Jet20 / Jet10 = 0.765 ± 0.004 becomes Jet20 / Jet10(pT-hat ≥ 10) = 0.770 ± 0.004 (20–60 GeV).
- **Jet10 above 20 GeV is 99.6% non-diffractive** (process 101), 0.35% single-diffractive and 0.01% double-diffractive.
- **The two hard-QCD samples agree.** Jet30 / Jet20 = 0.996 ± 0.005 from 32 GeV, with or without pT-hat ≥ 15; the Jet20 fraction with pT-hat < 15 is ≤ 0.1% above 30 GeV.

*Observed:*
- **The minimum-bias Jet10 sample has 1.30× the jet cross section of the hard-QCD samples** at the same pT_lead and pT-hat, flat from 20 to 45 GeV. With the cross sections as published (they match the wiki), Jet10 is normalised about 30% high relative to Jet20/Jet30.

*Hypotheses (untested):*
- The hard-scattering cross section inside PYTHIA's minimum-bias MPI framework (SoftQCD:inelastic) differs from HardQCD:all at the same pT. Differences in α_s or scale treatment, pT0 damping, or the MPI enhancement are candidates.
- A bookkeeping difference in how σ_eff was obtained for the MB-based sample.

A standalone PYTHIA run of both configs (no GEANT; same cfg and jet filter) would tell these apart.

### Decision (2026-10-13)

**Nominal stitching:** windows 10 / 20 / 32 GeV, with Jet10 σ_eff scaled by 0.765 (`output/xsec_v001_10092026_jet10x0.765.txt`). The factor is the measured Jet20/Jet10 leading-jet ratio in the 20–60 GeV overlap, so the MB-based Jet10 sample matches the hard-QCD Jet20/Jet30 normalisation. Its cause is not investigated further.

*Assumption (untested):* the same factor applies below 20 GeV, where only Jet10 contributes.

**Output:** `jets_stitched/TREE_UECOMP_jets_stitched.root` and `pdfs/truth_spectra.pdf` (page 4 uses the scaled Jet10 weight). Previous versions: `*_edges10-20-30*` (unscaled, Jet30 from 30 GeV), `*_edges10-20-32*` (unscaled) and `*_seg0-999*`.

## 2. Pedestal (flow-unmodulated UE) of the three methods (2026-10-13; `pdfs/ue_pedestal.{pdf,txt}`)

**Inputs.** `macros/ue_ana.C` (1,200 jobs, `ue_part.sh`), plotted by `macros/ue_plot.C` (sPHENIX style). The `UEConeTree` friends (`src/myana/UEConeTree.*`, `macros/hijing/Fun4All_UECone_Sim.C`, `condor/uecone_sim.*`, 15,000 jobs) provide the ring sums and random cones (R = 0.2–0.6, kept > 0.8 from the two leading truth jets).

**Pedestal per method:**
- **Iterative:** `iter2_bkg_ue` is already unmodulated (`DetermineTowerBackground` divides each tower by its flow factor).
- **Rho:** `rho_bkg_ue`.
- **CaloFlow:** `cf_ring_a`.

**Truth:**
- **MB:** the event's own ring mean.
- **Jets:** the embedded ring energy minus the PYTHIA share from the G4 hits.

*Established (MB, exact truth; layer bias / event-by-event RMS):*
- **Iterative:** within 1% in every layer at 0–50% (EMCal −0.35% / 0.7% at 0–10%). Random-cone δpT (R = 0.4) is +0.22 GeV at 0–10% and 0 elsewhere; its RMS equals the true fluctuations (4.68 vs 4.65 GeV).
- **CaloFlow:** low by 1.5% (EMCal) to 3.4% (OHCal) at 0–10%, vanishing by 30–50%. δpT is +0.76 GeV at 0–10%.
- **Rho:** EMCal +2% at 0–10% to −22% at 50–80%. IHCal −17% to −67%, OHCal −25% to −71%. δpT is +0.9 GeV (R = 0.4) at all centralities, with a larger RMS (5.09 GeV at 0–10%).
- **Reaction plane:** all three show the cos 2Δφ pattern in δpT vs |φ − Ψ2^RP|, as expected for unmodulated pedestals.

*Observed (jets, truth = HIJING of the embedded event):*
- **PYTHIA energy in random cones:** truth-subtracted δpT is +0.38 GeV (R = 0.4) and +0.93 GeV (R = 0.6), flat in centrality. This is PYTHIA energy away from the two leading jets.
- **The iterative and CaloFlow pedestals absorb PYTHIA energy:** +1.2–1.6% at 0–10%, rising to +35–40% at 50–80%, where the HIJING pedestal is small. In R = 0.4 cones they over-subtract relative to HIJING by 0.4–0.8 GeV (iterative) and 0–0.6 GeV (CaloFlow).
- **Rho is the least affected by the jets** (its median is robust), but keeps its HCal underestimate.
- **MB and embedded productions differ in energy scale** for the same HIJING event. Embedded − PYTHIA over MB is 1.034 in the EMCal (0–50%) and 1.002–1.011 in the HCals. So the MB event is not a valid HIJING truth for the embedded event.

**PYTHIA contamination removed (jets).** The residual of the known-HIJING subtraction in jets is taken as PYTHIA energy in the cone.
- Means: ⟨δpT⟩ − ⟨δpT⟩_known.
- Widths: √(σ² − (σ²_known,jets − σ²_known,MB)).
- Reaction-plane plots: the class-averaged known residual is subtracted as a constant.

Done in `ue_plot.C`; the plots and the `.txt` show the corrected jet values.

Results at R = 0.4, mean / σ in GeV:

| Method | 0–10% | 10–30% | 30–50% | 50–80% |
|---|---|---|---|---|
| Iterative | −0.43 / 4.68 | −0.65 / 3.49 | −0.73 / 2.33 | −0.76 / 1.73 |
| CaloFlow | +0.08 / 5.09 | −0.25 / 3.66 | −0.55 / 2.36 | −0.64 / 1.47 |
| Rho | +0.08 / 5.13 | +0.18 / 3.75 | +0.27 / 2.45 | +0.08 / 1.51 |
| Known (HIJING) | 0 / 4.65 | 0 / 3.48 | 0 / 2.31 | 0 / 1.43 |

*Observed:*
- **The iterative method over-subtracts in jet events.** Its pedestal absorbs part of the jet energy outside its seed exclusions. Its width stays at the HIJING floor.
- **CaloFlow** is unbiased in central events and over-subtracts toward peripheral ones.
- **Rho is close to 0 in jets** only because its HCal underestimate (+0.9 GeV per cone in MB) roughly cancels its jet bias.

**Tower-by-tower HIJING subtraction (supersedes the statistical PYTHIA correction above).**

Method:
- For every random cone in the jet sample, `ue_ana.C` sums the PYTHIA E_T of the cone towers (`emb_tower_e_emb`).
- Tower positions: η from `cf_ring_eta` per event, φ from `output/tower_phi.txt`. The cone membership matches `UEConeTree`'s exactly, apart from 72 dead EMCal towers in 187k.
- Stored per cone:
  - `h2_err_<m>`: δpT − E_T^PYTHIA, i.e. the method relative to the actual HIJING energy in the cone; `true` = the exact ring-mean pedestal.
  - `h2_pederr_<m>`: δpT_m − δpT_ring-mean, the pedestal-estimate error alone. HIJING fluctuations and PYTHIA cancel exactly.

Results:
- PYTHIA E_T in the cones: 0.11 / 0.40 / 0.96 GeV at R = 0.2 / 0.4 / 0.6, flat in centrality.

Pedestal-estimate error alone, R = 0.4, mean / RMS (GeV):

| Method | MB, 0–10% | MB, 30–50% | Jets, 0–10% | Jets, 30–50% |
|---|---|---|---|---|
| Iterative | +0.21 / 0.52 | +0.01 / 0.11 | −0.43 / 0.79 | −0.73 / 0.53 |
| CaloFlow | +0.76 / 1.51 | +0.06 / 0.26 | +0.10 / 1.79 | −0.55 / 0.62 |
| Rho | +0.86 / 2.07 | +0.92 / 0.82 | +0.08 / 2.19 | +0.27 / 0.91 |

*Observed:*
- **Width added by each method's pedestal estimate.** The iterative estimate adds the least, then CaloFlow, then rho, at every centrality and R. The full-δpT widths look alike only because HIJING's own fluctuations (4.65 GeV at R = 0.4, 0–10%) dominate in quadrature.
- **The exact ring-mean pedestal leaves ⟨δpT − E_T^PYTHIA⟩ ≈ 0** in jets (−0.03 to −0.01 GeV). This confirms that the PYTHIA term is fully accounted for.
- **The iterative estimate's MB width is larger at 50–80%** (0.35 GeV) than at 30–50% (0.11 GeV). This is likely the peripheral iteration-1 flow failures; untested.

## 3. Seeds (2026-10-13; `pdfs/seeds.{pdf,txt}`)

**Inputs.** `macros/seed_ana.C` (1,200 jobs, `seed_part.sh`), plotted by `macros/seed_plot.C`. Seed sets:
- iterative: 2nd-iteration seeds;
- per-layer rho: the union and each layer;
- CaloFlow: internal regions.

**Efficiency definition.** R = 0.4 truth jets with pT > 10 GeV and |η| < 0.7; found if a seed is within ΔR < 0.4.

**D matching.** The 1st-iteration D of promoted seeds comes from matching the identical constituent towers.

*Observed:*
- **Seeds per event (MB / jets)** at 0–10 / 10–30 / 30–50 / 50–80%:
  - Iterative: 0.53 / 0.12 / 0.02 / **0.05** (MB) and 1.05 / 0.50 / 0.34 / 0.35 (jets).
  - CaloFlow: 3.5 / 1.4 / 0.23 / 0.03 (MB) and 4.3 / 2.6 / 1.2 / 0.8 (jets).
  - Rho: always exactly 2 per layer.
- **The rise of iterative seeds at 50–80% in MB is bogus.** Only 2% of those seeds come from a 1st-iteration seed, against 53–80% elsewhere. These are the subtracted jets created by the peripheral iteration-1 flow failures (|v2| > 0.5).
- **D of 1st-iteration seeds promoted to 2nd-iteration seeds** is not higher than for the others; it is slightly lower (MB 0–10%: 4.31 vs 4.70).
- **Efficiency at 0–10%:**

  | Method | 10–20 GeV | 20–30 GeV | 30–60 GeV |
  |---|---|---|---|
  | Iterative | 0.36 | 0.89 | 0.99 |
  | CaloFlow | 0.61 | 0.95 | 0.99 |
  | Rho, all layers | 0.62 | 0.85 | 0.93 |
  | Rho, single layer | 0.22–0.34 | 0.36–0.58 | 0.47–0.72 |

- **Centrality dependence.** Rho's efficiency improves toward peripheral events, because there are always 2 seeds per layer. CaloFlow and the iterative method are flat above 20 GeV.
- **Reaction-plane dependence.** At 10–20 GeV, 0–10%, the efficiency falls slightly from in-plane to out-of-plane for every method (e.g. iterative 0.39 → 0.33).
- **Hit maps.** Holes at dead-tower clusters and reduced density at |η| > 0.9 for every method.

### Outer-HCal rho-seed hot spot (2026-10-13; macros in `macros/diag/`)

**Question.** In MB, the outer-HCal rho seeds are 1.2–1.3× denser in two φ bands, iphi 16–23 (φ ≈ +1.6 to +2.2) and iphi 40–47 (φ ≈ −2.4 to −1.7).

*Observed:*
- **Peripheral only.** Band/rest of the seed maps:
  - 1.21–1.32 at 50–80%;
  - 0.99–1.03 at 0–50%.
- **Not seen in:** the inner-HCal rho seeds, the jet samples, or the iterative and CaloFlow seeds.
- **Ruled out:**
  - Ψ2 bias: truth Ψ2 is flat.
  - Mean outer-HCal response: random-cone E_T against φ is flat within ±3%, all centralities (MB and jet20).
  - Geometry: the constituent η/φ grid is regular.
  - Tree decoding: tree tower energies equal the DST `TOWERINFO_CALIB_HCALOUT` values for 19,295 of 19,295 constituents.
- **Note on `centile`.** It is a fraction from 0 to 1. A first leading-tower scan cut on it as a percentage, so it selected only the events with NaN centrality (about 12% of MB, with no MBD centrality, nearly empty).
- **NaN-centrality events: noise explains it.**
  - The outer-HCal seeds have pT of 0.1–0.4 GeV; their leading towers are 0.03–0.05 GeV. The seeds are built from noise, because rho always takes the 2 hardest kT jets per layer.
  - The towers that lead most often are those with the widest noise. Noise width is σ = √⟨E² | E < 0⟩ from the DST.
  - Tower (8,20) has σ = 1.61× average and leads 7–15× more often.
  - Over 1,024 towers, the lead rate tracks σ (r = 0.52):

    | σ / ⟨σ⟩ | Lead rate |
    |---|---|
    | 0.8–1.0 | 0.73× |
    | 1.2–1.4 | 1.74× |
    | 1.4–1.6 | 3.8× |

- **True 50–80% events: noise does not explain it.**
  - The band is still there: 1.18–1.29× leading towers per tower in each of 6 chunks; the same candidate towers lead 1.5–2.8× more often.
  - The lead rate no longer tracks noise width (r = −0.05).
  - **Open.** The cause in 50–80% is not identified. Next step: the mean outer-HCal tower energy against φ in DST events selected at 50–80%.

## 4. Robustness of rho against the number of omitted jets (2026-10-13; `pdfs/rho_omit.{pdf,txt}`)

**Method.** `DetermineTowerRhoJstg` (MULT, kT R = 0.4) is rerun per layer with `set_omit_nhardest(k)`, k = 0 to 5.
- Production: `Fun4All_RhoOmit_Sim.C` → `RhoOmitTree`, segments 0–2999 per sample, in `.../ppg14/rhoomit/v001_10092026`.
- Pedestal: ped_k = rho_bkg_ue × ρ_k/ρ_2. This is exact, and ρ_2 reproduces the tree's `rho_rho` in every event.
- Comparison: against the true HIJING ring pedestal, in R = 0.4 random cones (all layers), by `macros/rho_omit_ana.C` and `rho_omit_plot.C`.
- Sign: > 0 means under-subtraction.

*Observed* (R = 0.4, all layers, mean error in GeV):

| Sample, centrality | k = 0 | k = 2 (nominal) | k = 5 |
|---|---|---|---|
| MB 0–10% | +0.28 | +0.87 | +1.62 |
| MB 50–80% | +0.41 | +0.59 | +0.87 |
| Jets 0–10% | −0.54 | +0.09 | +0.89 |
| Jets 50–80% | −0.13 | +0.09 | +0.40 |

- **Each omitted jet costs a fixed amount.** It lowers ρ by 0.25–0.30 GeV per cone at 0–10% and 0.09 at 50–80%, in MB and jets alike.
  - Even k = 0 under-subtracts in MB, because the median of a skewed distribution sits below its mean.
  - The RMS barely changes with k (2.05 → 2.13 at 0–10%).
- **Omitting jets hardly removes the effect of the real jets.**
  - Jets − MB: −0.82 at k = 0 and −0.73 at k = 5 (0–10%); −0.54 → −0.46 at 50–80%.
  - Against leading truth-jet pT from 10 to 50 GeV at 0–10%, the error falls by 0.9 GeV at k = 0, 0.76 at k = 2 and 0.52 at k = 5.
  - Each additional truth jet above 10 GeV lowers the error by about 0.2–0.4 GeV for every k. Only 1–2 jets have statistics.
  - The k hardest kT jets are mostly UE up-fluctuations, not the real jets. At 0–10% the 2nd-hardest EMCal kT jet is 30 GeV, while a 20–25 GeV jet puts 11 GeV in the EMCal (section 3). So omission removes fluctuations, and the real jets stay in the median sample.
- **The near-zero nominal result in jets is a cancellation.** At k = 2, 0–10%, +0.87 from omission minus 0.78 from the jets gives +0.09. It drifts with jet pT: +0.11 at 10–15 GeV, −0.65 at 50–55 GeV.
- **About half of the jets − MB shift is real PYTHIA energy.** The PYTHIA E_T in random cones 0.8 or more away from the leading jets is 0.40 GeV (section 2). A UE estimate should include it; the truth here is HIJING only.

*Conclusion:* the median is robust to the real jets in the sense that 1–2 jets move the R = 0.4 pedestal by only a few tenths of a GeV. But this residual pull is not removed by omitting the hardest jets, because those are UE fluctuations. Each omitted jet adds a known downward bias of about 0.27 GeV per R = 0.4 cone at 0–10%. With k = 0 the bias in MB is smallest, and the jet-driven over-subtraction is about the same size as at the nominal k = 2.

## 5. Seed-exclusion areas (2026-10-14; `pdfs/seed_exclusion.{pdf,txt}`)

**Inputs.**
- Tower energies: `TowerDumpTree` (`Fun4All_TowerDump_Sim.C`), segments 0–999 per sample, in `.../ppg14/towerdump/v001_10092026`. Its ring sums equal the UEConeTree `ring_sumE`.
- PYTHIA E_T per tower: `emb_tower_e_emb`. Only towers with a PYTHIA share of at least 1% are stored.
- Analysis: `macros/excl_ana.C` (160 jobs, `excl_part.sh`, `run_excl_chain.sh`), plotted by `excl_plot.C`.

**Masks, as each method applies them:**

| Mask | Rule |
|---|---|
| iterUE | towers with ΔR < 0.4 of a 2nd-iteration seed (uncorrected IHCal-grid tower η/φ), all layers |
| iterFlow | whole η strips within ±4 strips of each seed's strip, all φ: the strips left out of the v2 fit |
| rhoUE | per layer, the constituents of that layer's 2 omitted kT jets; rho has no flow fit |
| cf | towers with ΔR < 0.4 of an internal region (corrected η), used for both the UE and the flow fit |

**Definitions.**
- **Truth jets:** R = 0.4, pT > 10 GeV, |η| < 0.7. Leading and subleading are taken among these.
- **Containment:** the share of the jet's PYTHIA E_T within ΔR < 0.4 that falls inside the mask. A jet counts as excluded at ≥ 50%.
- **Wasted:** excluded towers outside every truth-jet footprint with pT > 10 GeV.
- **Purity:** PYTHIA E_T / total E_T inside the mask.
- **HIJING bias:** excluded HIJING E_T / its ring-mean expectation.

*Observed (jets = stitched PYTHIA8 + HIJING):*
- **Excluded area, 0–10% (MB / jets):**

  | Mask | MB | Jets |
  |---|---|---|
  | iterUE | 1.9% | 3.6% |
  | iterFlow | 17% | 30% |
  | rhoUE | 6.9% | 7.0% |
  | cf | 11% | 13% |

  - At 30–40% the iterative and CaloFlow areas fall to 0.2–1.3%, while rho stays at about 7% in every class (always 2 kT jets per layer).
- **In-plane bias of the area.** At 0–10% the excluded area is larger in plane than out of plane:

  | Mask | MB in → out | Jets in → out |
  |---|---|---|
  | iterUE | 0.024 → 0.013 | 0.044 → 0.028 |
  | rhoUE | 0.080 → 0.059 | |
  | cf | 0.125 → 0.095 | 0.148 → 0.117 |

  The flow strips cover all φ by construction.
- **Truth-jet exclusion efficiency, 0–10%:**

  | Mask | 10–15 GeV | 20–25 GeV | 30–35 GeV | 50–55 GeV |
  |---|---|---|---|---|
  | iterUE | 0.32 | 0.88 | 0.99 | 1.00 |
  | iterFlow | 0.48 | 0.92 | 0.99 | 1.00 |
  | rhoUE | 0.31 | 0.56 | 0.72 | 0.90 |
  | cf | 0.57 | 0.94 | 1.00 | 1.00 |

  - Against centrality (pT 20–60): iterUE is flat at 0.90; cf rises from 0.95 to 0.98; rho rises from 0.59 to 0.91.
  - Leading and subleading jets behave the same.
  - There is no Ψ2 dependence for any method (flat within ±0.02 at 0–10%).
- **Wasted exclusion (jets), 0–10% → 70–80%:**

  | Mask | 0–10% | 70–80% |
  |---|---|---|
  | iterUE | 0.65 | 0.20 |
  | iterFlow | 0.94 | 0.90 |
  | rhoUE | 0.92 | 0.80 |
  | cf | 0.83 | 0.21 |

  - Seed regions with a truth jet within 0.4 at 0–10%: iterative 38%, CaloFlow 19%, rho 12%.
- **Purity (jets), 0–10% → 70–80%:**

  | Mask | 0–10% | 70–80% |
  |---|---|---|
  | iterUE | 0.09 | 0.90 |
  | iterFlow | 0.03 | 0.67 |
  | rhoUE | 0.05 | 0.70 |
  | cf | 0.05 | 0.89 |

  - At 0–10% it rises with leading-jet pT; for iterUE from 0.11 at 10–15 GeV to 0.39 at 45–50 GeV.
  - At 0–10%, more than 90% of the excluded E_T is HIJING for every method.
- **The seeds sit on HIJING up-fluctuations.** Excluded HIJING E_T / ring-mean expectation in MB:
  - 0–10%: 1.22 (iter), 1.17 (rho), 1.14 (cf);
  - 60–70%: 2.6, 2.4, 2.8.
  - The flow strips are 1.00 by construction.
- **PYTHIA capture.** The excluded share of all PYTHIA E_T in the layer is only 0.15–0.40. The denominator includes jets outside |η| < 0.7, jets below the seed thresholds and the PYTHIA underlying event.

## 6. Flow estimation (2026-10-14; `pdfs/flow_estimation.{pdf,txt}`)

**Inputs.** `macros/flow_ana.C` (600 jobs, all 15,000 segments per sample; `flow_part.sh`, `run_flow_chain.sh`), plotted by `flow_plot.C`. UECompTree only.
- **Truth:** HIJING particles at the inner face of each calorimeter, E_T- and count-weighted v2 relative to Ψ2^RP. For the all-layer estimators, the faces are combined with each layer's reconstructed E_T as weights.
- **Estimators:**
  - iter: `iter_v2_rp`, the calo-plane twin's strips, |q2| cos 2(Ψ_RP − Ψ_c);
  - cf: `cf_v2_rp` (ALL and per layer);
  - cfnorej: CaloFlow without jet rejection;
  - iternom: `iter2_bkg_v2`, the v2 the nominal subtraction applies (relative to the sEPD plane).
- **Failures:** flagged events are left out of part 1.

*Observed, v2 relative to Ψ2^RP:*
- **The calorimeter v2 sits between the two truth weightings.**

  | | 0–10% | 30–40% |
  |---|---|---|
  | iter (MB) | 0.022 | 0.055 |
  | cf (MB) | 0.022 | 0.054 |
  | Truth, E_T-weighted | 0.029 | 0.071 |
  | Truth, count-weighted | 0.021 | 0.049 |

  - Against the E_T-weighted truth, the response at 20–40% has slope 0.68–0.70 and intercept +0.005.
  - It is about 10% above the count-weighted truth.
  - Per layer the same pattern holds; the outer HCal is lowest (0.018 against 0.024 E_T / 0.017 N at 0–10%).
  - *Hypothesis:* the calorimeter's energy response weights particles between count and E_T; this has not been tested.
- **Event-by-event RMS of v2_reco − v2_truth^ET** (MB, 0–10% / 30–40% / 50–60%):
  - iter: 0.017 / 0.030 / 0.061;
  - cf: 0.021 / 0.031 / 0.061.
- **Effect of the jets.**
  - The residual does not depend on leading-jet pT at 0–10% or 20–40% for any method.
  - In peripheral events the jet samples sit lower than MB (cf at 50–60%: 0.048 against 0.058). The PYTHIA energy has no correlation with Ψ_RP, so it dilutes v2.
- **The nominal iterative v2 is 0.0065 at 0–10% and 0.018 at 30–40%**, i.e. 0.25 times the E_T-weighted truth.
  - It is the observed v2 relative to the sEPD plane and is never divided by the sEPD resolution (⟨cos 2ΔΨ⟩ = 0.26–0.34).
  - Dividing by the true resolution gives 0.025 and 0.058, consistent with the v2 relative to Ψ2^RP.
  - The nominal subtraction therefore applies about a quarter of the flow modulation.

*Observed, failures and impossible values:*
- **Iterative, 1st iteration:** the flow fit fails (v2 = 0) in 14.6% of MB events at 0–5% (24% in jets). 19% of 0–10% MB events have no η strip left, because each seed removes 9 of the 24 strips.
- **Iterative, 2nd iteration:** fails in 0.1–0.4% at 0–5% and 0.2–1.7% at 70–95%. With 10 or more seeds the failure rate is 57%.
- **CaloFlow:** fails (|q2(ALL)| > 0.5 or ALL not measured) in 7% at 70–75%, 19% at 75–80% and 68% at 90–95% (MB).
- **Unflagged |v2| > 0.5 in the iterative v2** (the modulation 1 + 2v2 cos goes negative):
  - 3% at 70–75%, 8–9% at 75–80% and 31% at 90–95% (MB). The nominal code never caps |v2|.
  - The event-by-event RMS at 70–90% is 0.32–0.33, against 0.18 for CaloFlow and 0.18 for the truth at the EMCal face.
  - *Hypothesis:* the iterative method divides by the plain ΣE of the strips, including negative towers, which becomes small in peripheral events.
- **CaloFlow per layer:**
  - The outer-HCal slot has |v2| > 0.5 in 4–36% at 65–95%.
  - The inner- and outer-HCal slots are NaN without a flag in up to 6% and 9% of MB events.
  - CaloFlow ALL never exceeds 0.5 without the flag.

*Observed, event planes (resolution ⟨cos 2(Ψ − Ψ2^RP)⟩):*

| Plane | MB 0–10% | MB 20–30% |
|---|---|---|
| HIJING particle plane at the EMCal face (finite-multiplicity limit) | 0.67 | 0.82 |
| Iterative calo plane | 0.56 | 0.75 |
| CaloFlow | 0.52 | 0.73 |
| CaloFlow, no rejection | 0.60 | 0.75 |
| sEPD | 0.26 | 0.34 |

- **In MB, jet rejection costs resolution** (0.52 against 0.60 at 0–10%). It masks in-plane UE up-fluctuations (section 5).
- **In the jet samples it is needed.** At 20–40%, from leading-jet pT 10–15 GeV to 55–60 GeV:
  - CaloFlow without rejection collapses from 0.62 to 0.11;
  - CaloFlow with rejection stays at 0.60–0.64;
  - the iterative plane is 0.52–0.62.
- **Jets lower the calo resolution in peripheral events:** at 70–80%, iter is 0.075 in the jet samples against 0.19 in MB.
- **v2 relative to the calo's own plane is autocorrelated.** |q2| is 0.034 at 0–10% (truth 0.029/0.021); |q2|/R overshoots, reaching 0.10 at 30–40% and ≫1 peripheral. Only the sEPD-plane v2 divided by its resolution reproduces the reaction-plane values.

### Event-by-event distributions and residuals (2026-10-14; `pdfs/flow_distributions.{pdf,txt}`, `macros/flow_dist_plot.C`)

**Contents.**
- v2 against centrality for each estimator and the truth: each 5% column normalized, with mean, median and 16–84% / 5–95% bands.
- v2_reco − v2_truth^ET against centrality, per method and per CaloFlow layer.
- Per-class overlays of the distributions.
- Event-by-event reco against truth.

**The truth v2 is the standard estimator.** v2 = Σ w cos 2(φ − Ψ2^RP) / Σ w over the HIJING particles that reach the face (w = 1 or E_T), computed as q2x cos 2Ψ + q2y sin 2Ψ.
- The bound |v2| ≤ 0.5 holds for the underlying single-particle density 1 + 2v2 cos 2(φ − Ψ). It does not hold for an event's finite-sample average, which can lie anywhere in [−1, 1].
- *Observed:* the truth RMS follows 1/√(2N). For example, 0.390 against 0.358 at N < 10, 0.100 against 0.095 at N = 40–80, and 0.036 against 0.033 at N = 320–640.
- |v2_truth| > 0.5 occurs only at N < 40 (20% of events with N < 10). That is 70–90% centrality, where ⟨N at the EMCal face⟩ is 62 and 29.
- E_T weighting lowers the effective N and widens the distribution further.

*Observed, residual medians and 16–84% ranges (MB):*

| Method | 0–10% | 30–40% | 70–80% |
|---|---|---|---|
| iter | −0.007 [−0.023, +0.009] | −0.016 [−0.045, +0.012] | −0.015 [−0.18, +0.15] |
| cf | −0.007 [−0.026, +0.011] | −0.017 [−0.047, +0.012] | −0.018 [−0.17, +0.13] |
| iternom | −0.018 [−0.052, +0.006] | −0.041 [−0.111, +0.003] | |

- The residual is narrower in the EMCal than in the HCal layers. At 0–10% the 16–84% half-width is 0.020 (EMCal), 0.045 (IHCal) and 0.057 (OHCal).
- In the jet samples the residual widens and shifts negative in peripheral events (cf at 70–80%: −0.037 [−0.24, +0.17]).
- Peripheral residual widths contain the finite-multiplicity noise of both the truth and the reconstruction. The two sample the same particles, so the noise is only partly correlated.

### Where the flow residual comes from (2026-10-14; `macros/diag/flow_decomp.C`, MB segments 0–39)

**Method.** The calorimeter's own v2 relative to the true plane, with no method: v2_tower = Σ E cos 2(φ − Ψ2^RP) / Σ E over all good towers of the three layers (TowerDumpTree). It is compared with the particle truth and with the methods.

*Observed* (mean v2, and RMS of the event-by-event difference):

| Centrality | Particle truth E_T | Truth N | Tower E | RMS(tower − truth E_T) | RMS(iter − tower) | RMS(cf − tower) |
|---|---|---|---|---|---|---|
| 0–10% | 0.028 | 0.020 | 0.022 | 0.015 | 0.011 | 0.017 |
| 30–40% | 0.072 | 0.050 | 0.056 | 0.033 | 0.007 | 0.011 |
| 50–60% | 0.077 | 0.054 | 0.062 | 0.061 | 0.002 | 0.007 |

- The ~0.78 ratio to the E_T-weighted truth, and most of the event-by-event scatter, are already in the tower energies. Both methods reproduce the tower v2 closely.
- Weighting the towers by E_T instead of E changes the mean by only 1–2%.
- Using only E > 0 towers lowers the v2 strongly in peripheral events (0.013 against 0.048 at 70–80%): the negative noise towers matter there.
- At 70–80% the plain E-weighted tower v2 is unstable, with RMS(tower − truth) = 1.2: Σ E including the negative towers gets close to 0 in some events. The iterative method inherits this; CaloFlow flags those events.
- *Hypothesis:* the calorimeter's energy response weights particles between count and E_T. For example, soft charged hadrons leave a roughly fixed MIP-like deposit, while energetic hadrons are under-measured in the HCal.

**Conclusion.** The particle-level truth is the wrong benchmark for the methods. The benchmark should be the HIJING tower-energy modulation (in jets: tower E minus the PYTHIA share), which is what the subtraction has to remove.

## 7. Flow vs the tower-energy benchmark, and the effect of the excluded area (2026-10-14; `pdfs/flow_tower.{pdf,txt}`)

**Method.** `macros/flowtow_ana.C` (160 jobs, segments 0–999 per sample; `flowtow_part.sh`, `run_flowtow_chain.sh`), plotted by `flowtow_plot.C`.
- **Benchmark:** q2^tower = Σ h e^{2iφ} / Σ h over all good towers of the three layers. h = tower E (MB), or E minus the PYTHIA share (jets).
- **Each method's flow mask, applied to the HIJING tower energies alone** (iter: strips ±4; CaloFlow: cones plus its ring fits), giving `*_hij`: the effect of the exclusion by itself.
- **Validation:** recomputing the masks and fits from the tower energies reproduces the methods' q2 to ⟨|Δq|⟩ = 0.0005 in every class (MB and jets).

*Observed, v2 relative to Ψ2^RP minus the benchmark, mean / RMS:*

| | MB 0–10% | MB 30–40% | Jets 0–10% | Jets 30–40% | Jets 70–80% |
|---|---|---|---|---|---|
| iter | −0.001 / 0.010 | 0.000 / 0.006 | −0.002 / 0.016 | −0.004 / 0.032 | −0.021 / 0.25 |
| cf | −0.001 / 0.016 | −0.001 / 0.010 | −0.002 / 0.019 | −0.004 / 0.027 | −0.020 / 0.21 |
| cfnorej | 0.000 / 0.001 | 0.000 / 0.001 | −0.001 / 0.009 | −0.004 / 0.034 | −0.024 / 0.25 |
| iternom | −0.011 / 0.018 | −0.025 / 0.033 | −0.011 / 0.020 | −0.027 / 0.040 | −0.034 / 0.25 |

- **MB:**
  - The CaloFlow fit itself is exact (no-rejection RMS 0.001).
  - All of CaloFlow's MB error comes from its masking.
  - The iterative strips are exact when no strip is removed.
- **Jets:**
  - The error comes mostly from the PYTHIA energy left outside the masks. Exclusion alone (`*_hij`) has an RMS ≤ 0.01 in central events, and the method's mean drifts negative peripheral (dilution).
  - At 0–10%, CaloFlow without rejection (RMS 0.009) beats CaloFlow with rejection (0.019).
- **Nominal iterative:** the sEPD plane, not resolution-corrected, dominates its error.

*Observed, autocorrelation and plane quality against the excluded flow area A, 0–10%:*
- **How large A gets.** Mean A in MB 0–10%: iter 0.17, cf 0.11.
  - MB 0–10%: A > 0.2 in 39% (iter) and 9.5% (cf) of events; A > 0.4 in 10% / 0.5%.
  - Jets 0–10%: A > 0.2 in 65% / 15%; A > 0.4 in 26% / 1%.
- **|q2| − |q2^tower| (MB):**
  - iter: +0.001 to +0.003 up to A ≈ 0.5, then +0.004 to +0.013 at A = 0.6–0.8.
  - cf: +0.002 (A = 0.12), +0.009 (0.23), +0.018 to +0.030 (0.3–0.5).
  - With ⟨v2⟩ ≈ 0.022 at 0–10%, that is a +40% to +140% inflation for CaloFlow at large A.
- **cos 2(Ψ − Ψ^tower) (MB):**
  - iter: 0.82 (A ≈ 0.25), 0.71 (0.48), 0.60 (0.6), 0.43 (0.78).
  - cf: 0.85 (0.08), 0.69 (0.18), 0.49 (0.28), 0.42–0.44 (0.43–0.48).
- **Resolution relative to Ψ2^RP:** the full HIJING tower plane stays at 0.6 at every A. CaloFlow falls to 0.29 at A = 0.33; the iterative plane to 0.35–0.41 at A = 0.5–0.8.
- **The degradation is the exclusion itself:** method and `*_hij` agree, identically in MB and within a few % in jets.
- **Per unit area, CaloFlow's cones cost about twice as much as whole strips.**
- *Hypothesis:* the |q2| inflation is the finite-sample term, ⟨|q_sub|²⟩ ≈ v2² + σ²/N_eff, which grows as towers are removed.

### Flow vs the tower-energy benchmark, and the calo plane vs excluded area (2026-10-14; `pdfs/flow_tower.{pdf,txt}`)

**Method.** `macros/flowtow_ana.C` (160 jobs, segments 0–999 per sample; `run_flowtow_chain.sh`), plotted by `flowtow_plot.C`.
- **Benchmark:** q2^tower = Σ h e^{2iφ} / Σ h over all good towers, with h = HIJING tower energy (jets: E − PYTHIA share).
- **Methods' masks re-applied:**
  - iterative: η strips ±4 around each 2nd-iteration seed;
  - CaloFlow: ΔR < 0.4 cones, with its ring fits (harmonics 1–4, a ring is used if ≥ 50% of it remains).
  - Applied to the full tower energies, these reproduce the methods' q2 to |Δq| = 0.0005 (validation).
  - Applied to the HIJING-only energies (`*_hij`), they isolate the exclusion effect.
- **Excluded flow area A:** the masked fraction of the good towers.

*Observed, residual v2(Ψ2^RP) − v2_tower(Ψ2^RP), mean / RMS per class:*

| Method | 0–10% | 40–50% | 60–70% |
|---|---|---|---|
| MB iter | −0.001 / 0.010 | 0.000 / 0.005 | 0.000 / 0.010 |
| MB cf | −0.001 / 0.016 | −0.001 / 0.009 | 0.000 / 0.010 |
| MB cfnorej | 0.000 / 0.001 | | |
| Jets iter | −0.002 / 0.016 | −0.007 / 0.048 | −0.015 / 0.134 |
| Jets cf | −0.002 / 0.019 | −0.006 / 0.039 | −0.014 / 0.114 |
| MB / jets iternom | −0.011 / −0.011 | −0.027 / −0.030 | −0.027 / −0.034 |

- In MB, cfnorej (CaloFlow without rejection) reproduces the benchmark exactly: the fit itself does not distort. So in MB the whole error of the methods comes from exclusion.
- In the jets samples the HIJING-only versions (`*_hij`) stay narrow outside central events: ±0.002 at 40–50%, against ±0.05 for the method. Peripheral errors in jet events come from PYTHIA energy outside the masks, not from the exclusion.
- The nominal iterative v2 is low by 0.011–0.034 at every centrality: the uncorrected sEPD resolution.

*Observed, calo plane against excluded area A (MB 0–10%; jet samples agree at the same A):*

| Metric | Iterative strips | CaloFlow cones |
|---|---|---|
| ⟨cos 2(Ψ − Ψ_tower)⟩ | 0.82 at A = 0.23, 0.70 at 0.48, 0.43 at 0.78 | 0.95 at A = 0.03, 0.69 at 0.18, 0.49 at 0.28, 0.44 at 0.48 |
| ⟨cos 2(Ψ − Ψ2^RP)⟩ (benchmark plane stays 0.57–0.63) | 0.61 at A ≈ 0.2, 0.35–0.41 at A > 0.5 | 0.61 at A ≈ 0.03, 0.42 at 0.23, 0.20–0.30 at 0.3–0.5 |
| ⟨\|q2\| − \|q2^tower\|⟩ (autocorrelation inflation) | +0.001–0.003 up to A = 0.5, +0.008–0.013 at 0.7–0.8 | +0.006 at 0.18, +0.02 at 0.3–0.4, +0.03 at 0.48 |
| ⟨\|q2 − q2^tower\|⟩ | 0.015 at A = 0.23, 0.040 at 0.78 | 0.005 at A = 0.03, 0.024 at 0.18, 0.04–0.05 at 0.3–0.5 |

- The |q2| inflation is large relative to ⟨v2⟩ = 0.022 at 0–10%. For CaloFlow at A ≈ 0.3–0.5 it is +90–140%.
- **Mean flow area at 0–10%:** iterative 17% (MB) / 30% (jets); CaloFlow 11% / 13%. In jet events the iterative strips reach A = 0.5–0.8.
- **Conclusion:** the plane quality and the autocorrelation inflation depend on the excluded area itself, the same in MB and jets.
  - Per unit area, CaloFlow's cones degrade the plane faster than the iterative strips. A cone leaves holes in many rings that the fit must bridge, and the masked regions are selected up-fluctuations.
  - The strips remove whole rings, which only reduces the sample.
  - *Hypothesis:* the selection on UE up-fluctuations contributes on top of the reduced sample. This is not separated yet.

### sEPD plane vs calorimeter planes (2026-10-19; `pdfs/flow_sepd.{pdf,txt}`, `macros/sepd_ana.C`, `sepd_plot.C`)

**Method.**
- **Metric:** the error of the applied modulation vector against the HIJING tower benchmark, RMS |q_app − q_tower|. The per-tower modulation error, RMS over φ, is √2 times this.
- **sEPD options** (q_app = a e^{2iΨ_sEPD}):
  - a = raw v2_obs, as the nominal code applies it;
  - a = v2_obs/R with the true resolution R;
  - a = CaloFlow's v2_obs;
  - a = the best constant per centrality class.
- **Calorimeter planes:** the methods' own q2.
- **Sample:** events where all estimators exist; segments 0–999 per sample.

*Observed, fraction of the modulation variance removed, 1 − MSE/⟨|q_tower|²⟩:*

| Estimator | MB 0–10% | MB 20–30% | MB 50–60% | Jets 0–10% | Jets 20–30% | Jets 50–60% |
|---|---|---|---|---|---|---|
| Iterative, calo plane | 0.84 | 0.98 | 1.00 | 0.59 | 0.77 | 0.18 |
| CaloFlow, calo plane | 0.61 | 0.93 | 0.99 | 0.48 | 0.78 | 0.44 |
| sEPD, raw v2_obs (nominal) | 0.43 | 0.52 | 0.50 | 0.30 | 0.41 | 0.09 |
| sEPD, CaloFlow v2_obs | 0.32 | 0.49 | 0.50 | 0.26 | 0.42 | 0.22 |
| sEPD, v2_obs/R | −4.8 | −1.4 | −5.9 | −6.5 | −2.0 | −13 |
| sEPD, best constant amplitude | 0.03 | 0.07 | 0.01 | 0.03 | 0.07 | 0.01 |

- **With the sEPD plane, at most the component of the event's modulation along Ψ_sEPD is removed: about half.** The raw v2_obs from the calorimeter is the projection of the event's own q2 onto Ψ_sEPD. That is why it beats any constant amplitude by far (0.5 against 0.03–0.07). The component perpendicular to the poorly measured plane (R = 0.25–0.35) remains.
- **Dividing by R is right for the ensemble ⟨v2⟩, wrong for subtraction.** It multiplies every event's projection by 3–8 and adds 1.4–27 times the modulation variance. As a v2 measurement, ⟨v2_obs⟩/R matches the benchmark at 0–40% (MB 30–40%: 0.0549 against 0.0545; 0–10%: 0.0256 against 0.0224) but overshoots peripherally (60–70%: 0.079 against 0.055). That overshoot is unexplained.
- **Against the excluded flow area (0–10%):**
  - The sEPD raw error is nearly flat: 0.025–0.032 for A < 0.6, rising to 0.04–0.05 at A > 0.75 because v2_obs is still measured on the remaining towers.
  - The iterative calo plane rises from 0.017 at A = 0.23 to 0.030 at 0.63, crossing the sEPD at A ≈ 0.6–0.7.
  - CaloFlow (vs cone area) rises from 0.008 at A = 0.03 to 0.035 at 0.23, crossing the sEPD at A ≈ 0.2.
- **Conclusion:** the calorimeter planes are much better for subtraction except at large excluded flow area. There the sEPD plane with the raw v2_obs is as good or better, and it never suffers the autocorrelation. Never divide the per-event modulation by R.

## 7. Best flow-modulated UE subtraction per exclusion method (2026-10-21; `pdfs/uesub_scan.{pdf,txt}`)

**Method.** `macros/uesub_ana.C` (160 condor jobs, segments 0–999 per sample; `uesub_part.sh`, `run_uesub_chain.sh`), summarized by `uesub_plot.C`.
- **Subtracted UE per tower:** ped_ring (1 + 2 Σ_n Re(q_n e^{−inφ})).
- **Score:** err = Σ_cone (E_HIJING − UE)/cosh η in R = 0.4 cones, with E_HIJING from the tower dumps (jets: minus the PYTHIA share).
- **Cone sets:**
  - random cones (UEConeTree; in jet events more than 0.8 from the two leading jets);
  - cones on the truth jets (pT > 10 GeV, |η| < 0.7).
- **Pedestals:** each method's own (iter2_bkg_ue, rho_bkg_ue, CaloFlow ring constant a), and the true ring mean (oracle).
- **Flows**, all recomputed from the tower dumps with the validated masks and fits; calo-plane vectors with |q| > 0.5 are set to 0:
  - none; nominal (as applied);
  - calo plane with the own mask, n = 2 or n = 1–4 (own, own4);
  - 0.4 cones (cone4); 0.2 cones, n = 2 or n = 1–4 (cone2, cone24);
  - no exclusion, n = 2 or n = 1–4 (all, all4);
  - sEPD projection of own / cone2 (sepd, sepd2);
  - CaloFlow's stored n = 1–4 model (cfmodel);
  - oracle tower q (oracle, oracle4).
- **Hybrid:** calo/sEPD switching per excluded-area bin.

*Observed:*
- **Harmonics n = 1–4 matter.** For example, iterative pedestal, MB 0–10%, random cones: own (v2 only) 4.40 → own4 4.15 GeV RMS.
  - CaloFlow's ring constant a is only consistent with its full n = 1–4 model. With any other flow vector its RMS is 6.2–6.5 GeV at 0–10%.
- **MB (no jets), random cones, own pedestal, RMSE:** `all4` is best for every method and equals the oracle (in MB all tower energy is HIJING).
  - 0–10%: iter 3.86 (nominal 4.54); rho 4.42 (nominal = no flow, 5.15); cf 4.23 (nominal 4.58).
  - 30–40%: iter 2.09 (nominal 2.43); rho 2.46 (2.85); cf 2.11 (2.15).
  - cone24 is within 1–3%.
- **Jets, random cones:** cone24 / all4 are best and close to the oracle. At 0–10%: iter 4.05 (oracle4 3.99, nominal 4.72); rho 4.56 (5.23); cf 4.41 (4.79).
- **Jets, cones on truth jets:**
  - Every calo-plane vector adds a jet-correlated over-subtraction: the q vector is pulled toward the jet, so the modulated UE is too high under it. Mean error at 0–10% / 30–40%:

    | Pedestal | none | own4 | cone24 | all4 | oracle4 |
    |---|---|---|---|---|---|
    | iter | −0.59 / −1.03 | −1.43 / −2.15 | −1.80 / −2.39 | −2.35 / −2.84 | −0.64 / −1.07 |
    | cf | −0.14 / −0.62 | | | −1.88 / −2.37 | −0.20 / −0.68 |

  - **By width** (bias removed, i.e. a calibratable offset), all4 is best to 50%. At 0–10%: iter 4.41 (oracle4 4.38, nominal 5.21, none 5.16); rho 4.68 (5.30); cf 4.84 (nominal 6.23, none 5.41). Above 50%, no modulation is best.
  - **By RMSE including the bias:** iter and cf are best with all4 at 0–10%, cone2 at 10–20%, and no modulation beyond 20%. rho is best with all4 / cone24 up to 50%.
- **The sEPD projection never wins overall; the hybrid gains ≤ 3%.** The crossover areas match the earlier study: about 0.45–0.55 for the iterative strips and about 0.2 for CaloFlow cones.

*Caveats:*
- The own pedestals were computed by each method with its own flow (iterative: with the nominal sEPD v2 when averaging E/modulation); they were not re-derived for each flow.
- The jet-cone bias probably grows with jet pT. Its pT dependence is not measured yet, and it decides whether the bias can be absorbed by a jet-energy-scale correction.
- One jets-sample event at 70–80% has a random-cone error beyond 40 GeV and dominates that class's hybrid MSE.
- **"oracle" / "oracle4" in the per-method tables is the oracle flow combined with that method's own pedestal.** Its differences between the methods are the pedestal errors alone. With the true pedestal, oracle4 is identical for every method: 3.82 / 3.08 / 2.52 GeV at 0–10 / 10–20 / 20–30% (MB).
  - Quadrature check at 0–10%: √(RMSE² − 3.82²) = 0.56 (iter), 1.82 (cf), 2.22 (rho) GeV, against pedestal errors (RMS / mean) of 0.52 / +0.21, 1.51 / +0.76 and 2.07 / +0.86 from section 2.
  - The RMSE pages now also show the full oracle (true pedestal + oracle flow) as the common floor.

### Modulation only: all methods with the true pedestal (2026-10-21; `pdfs/uesub_modulation.{pdf,txt}`, `macros/uemod_plot.C`)

**Method.**
- Every configuration of the scan uses the true ring-mean pedestal, so only the applied modulation differs.
- **Score:** gain = (MSE_none − MSE_f) / (MSE_none − MSE_oracle4), the fraction of the achievable modulation gain realized (1 = the true tower modulation n = 1–4, 0 = no modulation).
- **Also reported:** the modulation error √(MSE_f − MSE_oracle4) and the residual cos 2Δφ amplitude b.
- **Candidates:** each method's own options (its seeds or regions). The method-independent "no exclusion" (all, all4) is listed separately; in MB it equals the oracle by construction. 70–80% is left out, because there the oracle is not better than no modulation.

*Observed, gain at 0–10 / 20–30 / 40–50%:*

| Option | MB random cones | Jets random cones | Jets, cones on truth jets |
|---|---|---|---|
| iter nominal (sEPD plane, raw v2_obs) | 0.18 / 0.25 / 0.24 | 0.12 / 0.19 / 0.16 | −0.03 / 0.16 / 0.03 |
| rho nominal (no flow) | 0 | 0 | 0 |
| cf nominal (= cfmodel, 0.4 cones, n = 1–4) | 0.45 / 0.82 / 0.93 | 0.35 / 0.68 / 0.76 | −0.92 / −0.46 / −0.76 |
| iter cone24 (0.2 cones on the 2nd-iteration seeds, n = 1–4) | 0.96 / 0.98 / 1.00 | 0.91 / 0.88 / 0.74 | 0.51 / 0.37 / −0.41 |
| cf cone24 | 0.81 / 0.90 / 0.96 | 0.78 / 0.83 / 0.79 | 0.38 / 0.45 / 0.03 |
| rho cone24 | 0.87 / 0.83 / 0.73 | 0.81 / 0.73 / 0.58 | 0.47 / 0.39 / 0.08 |
| iter / rho / cf cone2 (v2 only) | 0.44 / 0.52 / 0.46, similar for all | 0.36–0.43 | 0.27–0.29 / 0.43–0.45 / 0.12–0.21 |
| iter own4 (strips, n = 1–4) | 0.65 / 0.93 / 0.98 | 0.30 / 0.68 / 0.59 | −0.70 / −0.27 / −0.98 |

- **Best fixed option of every method over 0–50%: 0.2 cones around its own seeds with harmonics 1–4 (cone24).** Mean gain in MB / jets random cones: iter 0.98 / 0.86, cf 0.90 / 0.81, rho 0.81 / 0.72. The iterative 2nd-iteration seeds give the best modulation, then CaloFlow's regions, then the rho seeds.
- **Harmonics n = 1–4 carry most of the gain away from jets.** For example, iter cone2 (v2 only) 0.44 against cone24 0.96 (MB 0–10%).
- **On the truth-jet cones every estimate is worse.** The higher harmonics in particular pick up the jet's own energy (own4 and cfmodel go strongly negative).
  - The best there is cone24 at 0–10% (0.38–0.51) and cone2 (v2 only) at 20–40% (0.31–0.45). Nothing helps beyond 50%.
- **Residual reaction-plane dependence b at 0–10% (MB):**
  - no modulation: +1.55 GeV;
  - iter nominal: +0.81 (under-modulated: raw v2 relative to the sEPD plane);
  - calo-plane options: +0.15–0.20 (oracle4: +0.12).

### EMCal-only flow vector (2026-10-21; same scan, options emc_*)

**Method.** q_n fitted from the EMCal towers alone and applied to all three layers, with the true pedestal; scored with the same gain as above.

*Observed, gain at 0–10 / 20–30 / 40–50 / 60–70%:*

| Option | MB random cones | Jets random cones | Jets, truth-jet cones |
|---|---|---|---|
| No exclusion, v2: all layers | 0.46 / 0.53 / 0.46 / 0.35 | 0.38 / 0.40 / 0.25 / −0.04 | 0.35 / 0.45 / 0.04 / −0.49 |
| No exclusion, v2: EMCal only | 0.41 / 0.49 / 0.42 / 0.29 | 0.35 / 0.38 / 0.26 / −0.02 | 0.34 / 0.45 / 0.08 / −0.36 |
| No exclusion, n = 1–4: all layers | 1.00 (= oracle in MB) | 0.92 / 0.87 / 0.67 / 0.40 | 0.66 / 0.29 / −0.87 / −2.82 |
| No exclusion, n = 1–4: EMCal only | 0.85 / 0.89 / 0.86 / 0.83 | 0.81 / 0.78 / 0.59 / 0.38 | 0.60 / 0.28 / −0.77 / −2.39 |
| iter 0.2 cones, n = 1–4: all layers | 0.96 / 0.98 / 1.00 / 1.00 | 0.91 / 0.88 / 0.74 / 0.52 | 0.51 / 0.37 / −0.41 / −1.85 |
| iter 0.2 cones, n = 1–4: EMCal only | 0.82 / 0.87 / 0.86 / 0.83 | 0.80 / 0.79 / 0.66 / 0.48 | 0.45 / 0.33 / −0.36 / −1.52 |
| cf 0.2 cones, n = 1–4: all layers | 0.81 / 0.90 / 0.96 / 0.98 | 0.78 / 0.83 / 0.79 / 0.60 | 0.38 / 0.45 / 0.03 / −0.87 |
| cf 0.2 cones, n = 1–4: EMCal only | 0.68 / 0.80 / 0.83 / 0.82 | 0.66 / 0.74 / 0.70 / 0.56 | 0.31 / 0.39 / 0.04 / −0.68 |
| rho 0.2 cones, n = 1–4: all layers | 0.87 / 0.83 / 0.73 / 0.63 | 0.81 / 0.73 / 0.58 / 0.37 | |
| rho 0.2 cones, n = 1–4: EMCal only | 0.75 / 0.75 / 0.64 / 0.50 | 0.72 / 0.66 / 0.53 / 0.33 | |

- **v2 alone: the EMCal recovers ~90% of the all-layer gain.** The global flow plane and amplitude are shared by the layers.
- **With n = 1–4: the EMCal recovers ~85–90% away from jets.** The harmonics 1, 3, 4 describe event-specific local structure, part of which is layer-specific (the HCal fluctuates on its own).
- **On the truth-jet cones** the EMCal-only vectors are as good or slightly less harmful (60–70%: −1.52 against −1.85 for iter): the HCal part of the jet no longer pulls the fit.

### Native vs retowered EMCal flow vector (2026-10-21; `pdfs/emcal_native.txt`, `macros/emcnat_ana.C`, `emcnat_sum.C`)

**Method.** EMCal-only q_n from the native towers (96 × 256, DST TOWERINFO_CALIB_CEMC) against the retowered EMCal (24 × 64), scored like the scan (true pedestal, gain against the all-layer oracle4).
- **Samples:** MB and Jet20 (unweighted), segments 0–99 each, 18k MB events; 40 condor jobs (`emcnat_part.sh`).
- **Native φ:** offset +2 native towers relative to the retowered grid, the same in every segment; φ-projection correlation 0.97–0.99.
- **Native energy:** about 5% more than retowered (the retowering keeps only fractions of the η-edge rows); 337 of 24,576 native towers are bad.
- **Native η for the masks:** approximated as uniform in |η| < 1.1.

*Observed, gain at 0–10 / 20–30 / 40–50%:*

| Option | MB random cones: retowered / native | Jet20 random cones: retowered / native | Jet20 truth-jet cones: retowered / native |
|---|---|---|---|
| v2, no exclusion | 0.43 / 0.42, 0.49 / 0.48, 0.42 / 0.41 | | |
| n = 1–4, no exclusion | 0.83 / 0.81, 0.92 / 0.88, 0.83 / 0.80 | | |
| n = 1–4, 0.2 cones on the iterative seeds | 0.81 / 0.75, 0.93 / 0.86, 0.83 / 0.80 | 0.80 / 0.73, 0.80 / 0.76, 0.58 / 0.53 | 0.35 / 0.30, 0.29 / 0.25, −0.53 / −0.54 |
| v2, 0.2 cones | | | 0.30 / 0.28, 0.37 / 0.36, 0.10 / 0.08 |

- |q_n^native − q_n^retowered| = 0.004 at 0–10% (|q_n| = 0.02–0.03), growing to 0.03 at 60–70%.
- **Conclusion: the native granularity does not improve the modulation.** It is equal for plain sums and slightly worse for the masked ring fits: 96 rings of fewer energetic towers give noisier fits, and the native η geometry is approximate.
  - Harmonics n ≤ 4 are fully sampled by 64 φ bins: the smearing factor sinc(nΔφ/2) is ≥ 0.994 at n = 4.

## 8. EMCal-only modulation on the own embedding production: MB vs PYTHIA-embedded, 7 triggers (2026-10-24; `pdfs/emcflow_<trigger>.{pdf,txt}`, `pdfs/emcflow_stitched.{pdf,txt}`, `pdfs/embed_qa_<trigger>.{pdf,txt}`, `macros/emcflow_ana.C`, `emcflow_plot.C`, `embed_qa_plot.C`; summary deck: https://claude.ai/artifact/65ej9qFLiTdzLED583QBga)

Pages (per trigger, 15; stitched, 25): gain vs centrality per cone set; gain vs leading pT per class (stitched);
the stitched leading-pT spectrum; gain vs seed threshold per mask radius at 0–10 and 30–50 %; RMS |q₂ − q₂ᴴᴵᴶ| and
the masked area. Only the main configs are drawn (plain sums, T = 5 / 8 / 12 with R = 0.2 and one iteration, the
0.2-cone oracle, the v₂-only truth); the `.txt` tables have all 30.

**Setup** (`docs/EMBED_PRODUCTION.md`). PYTHIA8 (JS configs, jet trigger as central) embedded into the run-31 HIJING
G4 hits by own jobs that keep the HIJING-only towers of the same event (same pedestal waveforms): 1.9M HIJING events
(segments 0–9499, 100 events per DST) × 7 triggers (Jet10 / 15 / 20 / 30 / 40 / 50, Detroit = PYTHIA MB), 1.71M
min.-bias |z| < 60 events per trigger. `EmcFlowTree`: 30 EMCal-only estimator configs on the embedded EMCal
("embedded") and on the HIJING-only EMCal of the same event ("MB", the same 1.9M events for every trigger; the seven
MB columns differ only by the waveform-sim draws). Score: gain = (MSE_none − MSE_c) / (MSE_none − MSE_oracle) of the
cone error S − A − 2Σ_n Re(q_n C_n) over the HIJING-only towers with the true (ring-mean) pedestal; oracle = the
HIJING-only tower q_n (n = 1–4) of the cone's layers. Cones: random cones R = 0.4 (|η| < 0.7, > 0.8 from the truth
jets), all layers or EMCal only; cones on the truth jets > 10 GeV. Estimators: plain sums / ring fits (n = 1–4) without
exclusion; seeds = local maxima of the UE-subtracted E_T in dR < 0.2 above T ∈ {3, 5, 8, 12} GeV masked with
R ∈ {0.2, 0.3, 0.4}, 1 or 2 iterations; strips; truth-jet oracles. Beyond 70 % centrality the all-layer benchmark
(q / ΣE) is unstable (ΣE ≈ 0 in the noise): classes 0–10 / 10–30 / 30–50 / 50–70 %.

**Embedding QA** (`embed_qa_<trigger>.txt`), *Observed*, identical across the triggers: 90.26 % min. bias with
|z| < 60; response of the embedded jet (Σ_cone ΔE_T / pT, tower difference, no UE) 0.77 ± 0.12 three layers,
0.46 EMCal at 30–40 GeV, flat in pT (0.79 for Jet50); dE centroid − truth axis −0.001 (η), −0.006 (φ) with RMS
0.03 / 0.02; no tower is bad in > 1 % of the events in any layer (towers flagged in at least one event: ~190 EMCal, ~1350 IHCal, ~500 OHCal of 1.9M events, i.e. single-event status flags; the "1 / 75 / 9" quoted first came from 30k events); leading-pT means 12.3 / 17.4 / 22.6 / 33.1 / 43.2 /
53.1 GeV for Jet10–50; Detroit has 127 events with a truth jet > 10 GeV. Vertex reuse and geometry are right.

*Observed, gain at 0–10 / 10–30 / 30–50 / 50–70 % (R = 0.2 masks, iteration 1; `emcflow_<t>.txt` has all 30):*

| Sample, cones | no exclusion | T = 5 | T = 8 | T = 12 | oracle 0.2 cones |
|---|---|---|---|---|---|
| MB, random, all layers | 0.85 / 0.87 / 0.87 / 0.85 | 0.35 / 0.65 / 0.80 / 0.84 | 0.78 / 0.86 / 0.86 / 0.86 | 0.85 / 0.87 / 0.87 / 0.86 | – |
| Detroit emb., random, all | 0.85 / 0.87 / 0.86 / 0.85 | 0.35 / 0.64 / 0.79 / 0.83 | 0.77 / 0.85 / 0.85 / 0.85 | 0.85 / 0.87 / 0.86 / 0.85 | – |
| Jet10 emb., random, all | 0.79 / 0.78 / 0.67 / 0.51 | 0.34 / 0.61 / 0.70 / 0.67 | 0.74 / 0.79 / 0.71 / 0.59 | 0.79 / 0.78 / 0.68 / 0.53 | 0.78 / 0.77 / 0.65 / – |
| Jet20 emb., random, all | 0.64 / 0.55 / 0.24 / – | 0.36 / 0.62 / 0.69 / – | 0.73 / 0.76 / 0.64 / – | 0.74 / 0.69 / 0.48 / – | – |
| Jet30 emb., random, all | 0.43 / 0.25 / −0.31 / −1.00 | 0.38 / 0.63 / 0.69 / 0.60 | 0.74 / 0.77 / 0.66 / 0.45 | 0.74 / 0.69 / 0.47 / 0.13 | 0.78 / 0.76 / 0.64 / 0.44 |
| Jet50 emb., random, all | 0.01 / −0.34 / −1.35 / −2.18 | 0.43 / 0.66 / 0.71 / 0.61 | 0.77 / 0.80 / 0.71 / 0.55 | 0.79 / 0.76 / 0.61 / 0.37 | – |
| Jet30 emb., random, EMCal only | 0.57 / 0.37 / −0.16 / −0.78 | 0.47 / 0.73 / 0.81 / 0.78 | 0.87 / 0.89 / 0.79 / 0.63 | 0.88 / 0.81 / 0.60 / 0.31 | 0.92 / 0.88 / 0.77 / – |
| Jet30 emb., cones on the truth jets, all | −1.05 / −1.96 / −4.57 / −7.58 | 0.46 / 0.47 / 0.22 / −0.26 | 0.35 / 0.26 / −0.24 / −1.07 | 0.05 / −0.20 / −1.18 / −2.67 | 0.52 / 0.43 / 0.03 / – |
| Jet50 emb., cones on the truth jets, all | −3.6 / −5.6 / −10.8 / −15.3 | 0.50 / 0.46 / 0.14 / −0.46 | 0.44 / 0.34 / −0.14 / −0.97 | 0.20 / −0.03 / −0.88 / −2.20 | – |

- **Without jets (MB, Detroit) no exclusion is needed and none helps:** the plain EMCal sum delivers 85–87 % of the
  all-layer n = 1–4 gain at every centrality (the remaining 13–15 % is HCal-specific local structure; the v2-only
  truth gets 46–55 %). Any mask below T = 8 GeV costs (T = 5: 35 % at 0–10 %, T = 3: ≤ 0), because the UE itself
  produces 3–5 GeV seeds in central events and the masked ring fits lose the modulation with the towers.
- **With jets the plain sum collapses** (Jet30: 0.43 / 0.25 / −0.31 / −1.00; Jet50 negative everywhere) and the
  **masked ring fit with a 0.2 cone recovers 74–80 % (random cones) and 87–92 % (EMCal cones) in all jet samples**,
  within 0.02–0.05 of the 0.2-cone truth-jet oracle. The best threshold falls with centrality: T = 12 at 0–10 %
  (equal to T = 8 within 0.01–0.04), T = 8 at 10–30 %, T = 5 at 30–70 %; the gap between T = 8 and the best is
  ≤ 0.04 everywhere, T = 8 / R = 0.2 / one iteration is the single best choice.
- **Mask radius and iterations:** R = 0.3 costs 0.01–0.03, R = 0.4 costs 0.05–0.10 (and with T ≤ 5 the fits
  degrade to −2 ... −29: the masked fraction reaches 0.3–0.8 and the n = 1–4 fit with large holes is unstable);
  iteration 2 never gains (−0.00 to −0.02). Strips are catastrophic (−5 at 0–10 %).
- **At the jet position** (cones on the truth jets, the case that matters for the subtraction under a jet) the
  gain is 0.46–0.50 at 0–30 % with T = 5 and falls to ≤ 0.2 at 30–50 %; higher thresholds leave more of the jet
  in the fit, which then over-predicts the modulation at the jet φ (T = 12: −1.2 at 30–50 %). The 0.4-cone truth
  oracles are negative there (−0.6 to −0.9): a 0.4 hole at the scored cone biases the n = 1–4 ring fit at the hole.
  *Hypothesis:* a lower-harmonic fit (n = 2, 3 only) or a mask-aware fit would be more robust at the jet; not tested
  (needs a new `EmcFlowTree` pass).
- **Trigger dependence:** the gain of the T = 8 / R = 0.2 config is flat across Jet10–Jet50 (0.73–0.77 at 0–10 %,
  0.76–0.80 at 10–30 %), i.e. the strategy does not depend on the jet pT once the hard jet is masked; the plain
  sum degrades monotonically with the jet pT (0.79 → 0.01 at 0–10 %).

**Stitched sample** (`pdfs/emcflow_stitched.{pdf,txt}`, `macros/embed_xsec.C`, `output/xsec_embed.txt`,
`run_emcflow_chain.sh stitch | stitchmerge`). σ_eff from the `PHGenIntegral` run node of 300 DSTs per trigger:
4.06 × 10⁶ / 4.10 × 10⁵ / 6.22 × 10⁴ / 2.52 × 10³ / 136 / 7.33 pb for Jet10–50 (Jet20 / Jet30 agree with the
central samples, section 1), 42.0 mb for Detroit. Weight σ_eff / N per trigger; windows by the leading truth jet
(R = 0.4, |η| < 1.1): Detroit < 10 GeV, Jet10 10–15, Jet15 15–20, Jet20 20–30, Jet30 30–40, Jet40 40–50, Jet50 ≥ 50.
The weighted sample is MB to 10⁻⁴, so its gain vs centrality equals the MB result (0.85 / 0.87 / 0.86 without
exclusion); the content is the gain vs leading pT, which within a window does not depend on the weights and is
continuous across the trigger boundaries (15, 20, 30, 40, 50 GeV) to 0.01:

| Leading truth pT (GeV) | none | 10–15 | 20–25 | 30–35 | 40–45 | 50–55 | 55–60 |
|---|---|---|---|---|---|---|---|
| 0–10 %, no exclusion | 0.85 | 0.80 | 0.66 | 0.45 | 0.24 | 0.03 | −0.04 |
| 0–10 %, T = 8, R = 0.2 | 0.77 | 0.74 | 0.73 | 0.73 | 0.75 | 0.76 | 0.77 |
| 0–10 %, T = 12, R = 0.2 | 0.85 | 0.80 | 0.75 | 0.74 | 0.76 | 0.78 | 0.80 |
| 0–10 %, oracle 0.2 cones | 0.85 | 0.82 | 0.80 | 0.78 | 0.78 | 0.78 | 0.80 |
| 10–30 %, no exclusion | 0.87 | 0.79 | 0.58 | 0.29 | −0.02 | −0.31 | −0.45 |
| 10–30 %, T = 8, R = 0.2 | 0.85 | 0.79 | 0.76 | 0.77 | 0.78 | 0.80 | 0.79 |
| 30–50 %, T = 5, R = 0.2 | 0.79 | 0.71 | 0.69 | 0.69 | 0.70 | 0.71 | 0.72 |
| 30–50 %, T = 8, R = 0.2 | 0.85 | 0.72 | 0.64 | 0.66 | 0.69 | 0.71 | 0.71 |
| at the jet, 0–10 %, T = 5 | – | 0.23 | 0.39 | 0.45 | 0.49 | 0.50 | 0.49 |
| at the jet, 0–10 %, T = 8 | – | 0.31 | 0.27 | 0.34 | 0.41 | 0.44 | 0.45 |

- **The gain of the T = 8 / R = 0.2 fit is flat in the jet pT** from 10 to 60 GeV (0.73–0.77 at 0–10 %, 0.76–0.80
  at 10–30 %) and equals the no-jet value within 0.04–0.08, while the plain sum falls linearly with the jet pT
  (0.80 → −0.04 at 0–10 %, −0.45 at 10–30 % for 55–60 GeV jets).
- At the jet position the gain *rises* with the jet pT (0.23 → 0.49 for T = 5): harder jets are found and masked
  more completely; the 10–15 GeV jets are mostly below the seed thresholds.

**Recommendation.** EMCal-only, n = 1–4 ring fits, seeds above T = 8 GeV masked with R = 0.2, one iteration;
optionally T = 12 / 8 / 5 GeV for 0–10 / 10–30 / > 30 % (gains ≤ 0.04). Expected: 74–80 % of the achievable
modulation gain away from the jets, 46–50 % at the jets in central events.

## 9. JES / JER and random-cone delta pT with the embedding production (2026-10-29)

Details and numbers in `docs/EMBED_PRODUCTION.md`. Iterative (Sub1, no flow) vs the jstg03 rho subtraction
(`mb_hijing31_std_v1`), stitched over the 7 samples. `pdfs/jes_stitched.{pdf,txt}`: truth jets matched (dR < 0.75 R,
pT_reco > 5 GeV) to PYTHIA-only and embedded reco jets, R = 0.2 / 0.4; both subtractions recover the PYTHIA-only
JES (0.71-0.76) within 0.02 and leave the same JER within ~3 % above 25 GeV (rho 6-9 % better at 20 GeV in 10-80 %).
`pdfs/rc_deltapt.{pdf,txt}`: random cones R = 0.4, sigma(dpT) iterative 4.74 / rho 4.99 GeV at 0-10 % (true UE
fluctuation 7.06); rho 5 % wider in every class and layer; in the jet samples rho's <dpT> becomes more negative with
the jet pT (to -1.2 GeV in Jet50 at 0-10 %, iterative flat at -0.4 to -0.8).
`pdfs/seeds_rho_v2.{pdf,txt}` (README section 3 redone with the jstg03 rho seeds): rho takes 2 seed jets per layer in
every event (27-28 % chance match); iterative 2nd-iteration efficiency 0.99 above 30 GeV in every class, rho 0.93
(0-10 %) to 0.98 (50-80 %); rho is higher below 20 GeV, half of it chance in 0-10 %.
`pdfs/rhoflow_cmp.{pdf,txt}`: rho + EMCal flow (the section 8 estimator plugged into TowerRhoToBackground, n = 1-4
modulation, `src/rhoflow`) vs the iterative subtraction with calo flow. Random cones: equal in 0-50 % (sigma 4.43 vs
4.48 GeV at 0-10 %), rho + flow 9 % better in 50-80 %. UE fluctuation under R = 0.4 jets: rho + flow 10-13 % smaller in
0-50 %, 33 % in 50-80 % (the iterative flow estimate diverges in peripheral events); core JER 6 % better at 0-10 %,
equal beyond 30 %. Both flow methods over-subtract 1-2 % of pT under the jet. R = 0.2: all within 1-3 %.
