# jetbackground_alt: stand-alone flow modulation for the UE subtractions

Drop-in files for `jstg03/src/coresoftware/offline/packages/jetbackground` (2026-11-04). Copy everything here into
that directory; `SubtractTowers.{h,cc}` and `Makefile.am` replace the versions of commit eff8e949d (the live-fraction
option of 2026-11-03 is kept), the rest is new.

| File | What |
|---|---|
| `TowerFlowQn.h`, `TowerFlowQnv1.{h,cc}`, `*LinkDef.h` | PHObject: q_n, Psi_n, v_n for n = 1..6, the Psi source, seeds / rings / masked fraction / sumE, a valid flag; `modulation(phi, harmonic mask)` |
| `DetermineTowerFlow.{h,cc}` | the module: EMCal ring fit with jet exclusion -> `TowerFlowQn` node (+ optionally v2 / Psi2 into a `TowerBackground`) |
| `SubtractTowers.{h,cc}` | `set_flow_source(FLOW_NONE / FLOW_BACKGROUND / FLOW_QN)`, `set_flow_qn_node`, `set_flow_harmonics`; `SetFlowModulation(bool)` unchanged in meaning |
| `Makefile.am` | the two dictionaries, the new sources and headers added |

All five new / changed sources compile with the jstg03 flags (`-Wall -Wshadow -Wextra -Werror`, C++20) in a scratch copy
of the package. Not yet run on events in this form: the algorithm is the one of `flowSub/src/rhoflow`
(`TowerRhoFlowToBackground`), which was validated bit-for-bit against `EmcFlowTree` configuration 14 and run on the full
embedding production; the port moves it into its own module and adds the jet-node and Psi-source options.

## The algorithm (unchanged from the study)

1. Native EMCal towers (`TOWERINFO_CALIB_CEMC`, 96 x 256; any other TowerInfo layer via `set_tower_node` /
   `set_geom_node` / `set_calo_id`). Ring eta corrected for the event vertex at the EMCal radius (as `TowerJetInput`).
2. Every eta ring fitted with E(phi) = a + sum_{n=1..N} [c_n cos n phi + s_n sin n phi] over its good, unmasked towers
   (N = `set_max_harmonic`, default 4; a ring needs >= 50 % of its towers).
3. Exclusion: internal seeds (local maxima above 8 GeV of the UE-subtracted E_T summed within dR < 0.2, UE = the ring
   constants of the unmasked fit), and / or the jets of a node; every tower within R = 0.2 of an axis is masked; refit.
4. q_n = sum_k N_k (c_n - i s_n)_k / (2 sum_k N_k a_k); q_n = 0 if not finite or |q_n| > 0.5.

## Options

```
DetermineTowerFlow::set_exclusion   EXCL_NONE | EXCL_INTERNAL (default) | EXCL_JETS | EXCL_BOTH
  add_exclusion_jets(node, pt_min, abs_eta_max, seed_itr)
      seed_itr >= 0: only jets whose prop_SeedItr == seed_itr (DetermineTowerRho tags its omitted seed jets with 1;
      DetermineTowerBackground its 1st / 2nd iteration seeds with 1 / 2); -1: every jet above pt_min
DetermineTowerFlow::set_psi_source  TowerFlowQn::PSI_CALO (default) | PSI_SEPD | PSI_SEEDS
  PSI_CALO   Psi_n = arg(q_n) / n, v_n = |q_n|
  PSI_SEPD   Psi_n = sEPD N+S shifted psi of order n (EventplaneinfoMap::sEPDNS), v_n = q_n projected on it
  PSI_SEEDS  Psi_n from the NON-seed jets of add_psi_jets(node, seed_itr): sum pT e^{i n phi} / sum pT, v_n = projection
DetermineTowerFlow::set_background_node(name)   also write v2 / Psi2 / failure into that TowerBackground (optional)
SubtractTowers::set_flow_source(FLOW_QN); set_flow_qn_node("TowerFlowQn"); set_flow_harmonics({1, 2, 3, 4})
```

With FLOW_QN the UE of a tower at phi is UE_0 x max(0, 1 + 2 sum_n v_n cos n(phi - Psi_n)); events whose `TowerFlowQn`
is not valid (no ring fitted, or no event plane from the requested source) are subtracted without modulation, and the
clamped events are counted in `End`.

## Wiring (HIJetReco.C, the rho chain)

```cpp
// after RetowerCEMC and the three DetermineTowerRho, before TowerRhoToBackground / SubtractTowers
auto *flow = new DetermineTowerFlow("DetermineTowerFlow_EMCal");
flow->set_output_node("TowerFlowQn");
flow->set_vertex_type(GlobalVertex::MBD);
flow->set_max_harmonic(4);
flow->set_exclusion(DetermineTowerFlow::EXCL_INTERNAL);          // the validated configuration
// flow->set_exclusion(DetermineTowerFlow::EXCL_JETS);           // or: the rho seed jets of each layer
// flow->add_exclusion_jets("TowerRho_CEMC_MULT_SeedJets", 0, 10, 1);
flow->set_psi_source(TowerFlowQn::PSI_CALO);                     // or PSI_SEPD, PSI_SEEDS (+ add_psi_jets)
se->registerSubsystem(flow);

SubtractTowers *st = new SubtractTowers("SubtractTowers_RhoSub");
st->set_inputTowerBackgroundNode("TowerInfoBackground_RhoSub");
st->set_flow_source(SubtractTowers::FLOW_QN);
st->set_flow_harmonics({1, 2, 3, 4});                            // {2} = the n = 2 term only
...
```

The iterative chain is untouched: `SetFlowModulation(HIJETS::do_flow)` still means `FLOW_BACKGROUND` (v2 / Psi2 of
the `TowerBackground`). It can also take the new estimate through `flow->set_background_node("TowerInfoBackground_Sub2")`
with no change to `SubtractTowers`' configuration, if the module runs between `DetermineTowerBackground` and
`SubtractTowers`; `CopyAndSubtractJets` then sees the same v2 / Psi2.

## Thoughts and caveats

- Only EXCL_INTERNAL with PSI_CALO and harmonics {1,2,3,4} / {2} has been validated (the embedding comparison in
  `flowSub/docs/EMBED_PRODUCTION.md`). EXCL_JETS with the rho seed jets, PSI_SEPD and PSI_SEEDS are new paths and
  need the same closure (random cones vs |phi - Psi_RP|, UE residual under the jet) before use.
- PSI_SEEDS: the "seed input objects" are read as the kT jets of the rho node that are NOT flagged as seeds, i.e. the
  background patches. That is one reading of the request; if the intent was the seeds themselves, that is a one-line
  change in `psi_from_jets` (keep instead of skip the flagged jets). A patch-based Psi_n is coarser than the tower fit
  (the EMCal has 256 phi bins, the kT jets ~ 30 patches), so I would expect it to be worse than PSI_CALO.
- PSI_SEPD with odd harmonics needs the sEPD psi_1 / psi_3 in the EventplaneinfoMap; where they are missing the
  module sets v_n = 0 for that n and keeps the others.
- The study found n = 1, 3, 4 help random cones (6 %) but not jets, and the n = 1-4 modulation goes negative in ~25 %
  of 50-80 % events (clamped). A centrality-dependent harmonic set is the obvious next option and would be a few
  lines in `SubtractTowers` (read `CentralityInfo`, pick the mask); not included here to keep the drop-in small.
- An s-map for the internal seeds is not included: the seeds are UE-subtracted local maxima on the native EMCal grid,
  which the tower-shape map was not made for (it is per retowered tower on the HCal grid). If hot towers turn out to
  seed in data, the cheapest guard is the existing bad-tower status (already honoured: bad towers are excluded from
  the fit and from the seed sums).
- Both flow methods over-subtract 1-2 % of pT under the jet (hypothesis: the jet biases Psi). Nothing here addresses
  it; it needs the per-event jet-Psi correlation first.
