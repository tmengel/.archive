# flowSub

Working directory for the study of **underlying-event (UE) subtraction for calorimeter jets in
Au+Au** in sPHENIX: the *rho* method (`DetermineTowerRho`) against the traditional *iterative*
method, on run 54912 data and on embedded HIJING + PYTHIA8 Jet30 simulation.

It was split out of `dijet-ana-auau` on 2026-09-18 (see [Relationship to dijet-ana-auau](#relationship-to-dijet-ana-auau)).

| read this | for |
|---|---|
| [STATUS.md](STATUS.md) | what is established, the numbers, what is open, decisions waiting for you |
| [docs/REFERENCE.md](docs/REFERENCE.md) | how each module, macro and histogram works |
| [condor/README_rhosub.md](condor/README_rhosub.md) | submitting, checking, merging and plotting jobs |
| [calibrations/rho_eta/README.md](calibrations/rho_eta/README.md) | the eta-shape calibration files |

## The three subtraction chains being compared

All three end in anti-kT R = 0.3 jets built from UE-subtracted towers.

```
Path 1  "Rho1" / MULTSUB
  TOWERINFO_CALIB_{CEMC_RETOWER,HCALIN,HCALOUT}
    -> DetermineTowerRho (one instance per layer)       -> TowerRho_MULT_<layer>
    -> SubtractTowersRhov1 (UE = rho * cosh(eta) * w)   -> MULTSUB_TOWERINFO_CALIB_*
    -> JetReco                                          -> AntiKt_TowerInfo_r03_Rho1

Path 2  "Rho2" / SUB1     (designed to do the same as path 1; verified bit-identical)
  same TowerRho nodes + external kT R=0.4 seeds (Kt_TowerInfo_HIRecoSeedsRaw_r04)
    -> DetermineTowerBackgroundv1                       -> TowerInfoBackground_Rho
    -> SubtractTowers                                   -> TOWERINFO_CALIB_*_SUB1
    -> JetReco                                          -> AntiKt_TowerInfo_r03_Rho2

Path 3  "Iter"            (the traditional method, as in HIJetReco.C)
  R=0.2 anti-kT seeds -> DetermineTowerBackground (seed type 0)
    -> CopyAndSubtractJets -> DetermineTowerBackground (seed type 1)
    -> SubtractTowers                                   -> TOWERINFO_CALIB_*_SUB1
    -> JetReco                                          -> AntiKt_TowerInfo_r03_Iter
```

`RhoSubDebug` (in `src/myana`) is a diagnostic module that sits at the end of the chain and
compares them tower by tower, jet by jet, seed by seed and against truth. It writes a histogram
file that `plot_rhosub_debug.C` turns into a 15-page PDF.

`CaloFlowReco` (in `src/jetbackground`, added 2026-09-23) measures the event-by-event v2 of the
calorimeter UE per layer with the jets removed, for the flow-modulation stage; `CaloFlowTree` (in
`src/myana`) writes it with the truth flow of the HIJING particles. See
[docs/REFERENCE.md](docs/REFERENCE.md#calorimeter-v2-caloflowreco-caloflow-caloflowtree-added-2026-09-23)
and STATUS sections I-L. How the estimator and each jet-exclusion method work:
[docs/CALOFLOW_METHODS.md](docs/CALOFLOW_METHODS.md).

| macro | compares | input |
|---|---|---|
| `macros/hijing/Fun4All_RhoSubDebug_Sim.C` | path 1 vs path 2 | sim pass2 DST |
| `macros/hijing/Fun4All_RhoSubDebug_Iter_Sim.C` | path 1 vs path 3 | sim pass2 DST |
| `macros/data/Fun4All_RhoSubDebug_Data.C` | path 1 vs path 2 (no truth in data) | run 54912 DSTs |
| `macros/hijing/Fun4All_RhoSubDebug.C` | older local test driver, hard-wired to one segment | superseded by `_Sim` |
| `macros/hijing/Fun4All_UEScaling_NoScale.C` | the original test macro | superseded by `_Sim` |
| `macros/hijing/plot_rhosub_debug.C` | makes the PDF/PNGs from a merged histogram file | |
| `macros/hijing/Fun4All_CaloFlow_Sim.C` | calorimeter v2 with jet rejection (`CaloFlowReco`) + truth flow tree (`CaloFlowTree`); not part of the rho/iterative comparison | central MDC2 run-31 DSTs, MB or JetN embedded |

## Layout

```
flowSub/
  README.md  STATUS.md  docs/REFERENCE.md
  setup.sh          environment; sets INSTALLDIR=flowSub/install
  build.sh          builds + installs jetbackground and myana into flowSub/install
  src/
    jetbackground/  copy of the fork's jetbackground (DetermineTowerRho, SubtractTowersRhov1, ...)
    myana/          RhoSubDebug, RhoEtaCalibLookup, AnaTreev1, AnaUtils, event cuts
    jetbase/        copy of the fork's jetbase -- reference only, NOT built (see below)
    jetbackground_alt/  drop-in stand-alone flow module for jstg03 coresoftware (DetermineTowerFlow, TowerFlowQn,
                    SubtractTowers with FLOW_QN); see its README
    rhoflow/        rho + EMCal flow modulation on top of the jstg03 rho chain (TowerRhoFlowToBackground,
                    SubtractTowersFlowN, TowerFlowQn); built in the jstg03 environment into flowSub/install_rhoflow
                    (see docs/EMBED_PRODUCTION.md "Rho + EMCal flow")
  macros/
    hijing/         sim macros, plot macro, and old plots/PDFs/logs (see "Cleanup")
    data/           data macro
  condor/           job files and scripts for sim + data, merge script, data file lists
  calibrations/rho_eta/   the eta-shape calibration files (snapshot of the master)
  tools/compare_hists.C   regression test: compare two histogram files bin by bin
  results/          put new plots/PDFs here (results/<tag>/), not next to the macros
```

## Quick start

```bash
cd /sphenix/user/tmengel/flowSub
source setup.sh
./build.sh                    # once, and again after editing anything in src/
```

Rebuild if the central release moves under you: `setup.sh` uses `sphenix_setup.sh -n new`, which
follows the newest release (it was `new.7` in August, `new.11` on 2026-09-18). Symptoms are
unresolved symbols or a crash at library load.

A 20-event local test (about a minute):

```bash
cd macros/hijing
SEG=00106
IN=/sphenix/tg/tg01/jets/tmengel/ppg14/sim_scaling/08_14_2026_v001/dsts/jet30_hijing/unsclaed/DST_UNSCALED_jet30_hijing31_pass2-$SEG.root
root -l -b -q "Fun4All_RhoSubDebug_Sim.C(20, 30, \"$IN\", \"/tmp/t.root\", \"/tmp/h.root\")"
```

At the end it prints a `RhoSubDebug SUMMARY` block. For the rho macro the line that must read zero is
`towers not bit-identical : 0 in 0 events`. Job submission, merging and plotting are in
[condor/README_rhosub.md](condor/README_rhosub.md).

The `unsclaed` spelling in the DST path is the real directory name.

## Results and versions

Everything is written under `/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/<versionTag>/`
(`sim/jet30`, `sim/jet30_iter`, `data/54912`, each with `hists/` and `trees/`), plus merged
`HISTS_RHOSUB_*.root` files next to them. The tags so far and what each contains are in
[STATUS.md](STATUS.md#runs-on-disk). Start a new study under a new tag; the job files refuse to run
without one.

## What lives outside this directory

| what | where | notes |
|---|---|---|
| central release | `/opt/sphenix/core/bin/sphenix_setup.sh -n new` | provides everything except jetbackground/myana, including **jetbase** |
| sim input DSTs | `/sphenix/tg/tg01/jets/tmengel/ppg14/sim_scaling/08_14_2026_v001/dsts/jet30_hijing/unsclaed/` | 15000 segments, 200 events each. Made by the old tree's `condor/sim_pass12.sh` with `macros/hijing/Fun4All_UEScaling_Pass1.C` and `Pass2.C`. Needed again only to regenerate segments (00001-00004 are broken) |
| data input DSTs | found by file name (lists in `condor/data_dsts/`) | `DST_CALOFITTING_..._v001-00054912-<seg>.root`; the ZDC and sEPD partners are derived from the name |
| eta calibration master | `dijet-ana-auau/calibrations/rho_eta/` | flowSub holds a snapshot; the makers, QA and validator stay there |
| the coresoftware fork | `dijet-ana-auau/src/coresoftware`, branch `ppg14` | see below |

## Relationship to dijet-ana-auau

Everything here was **copied** from `dijet-ana-auau`; nothing was removed from it. As of
2026-09-18 the following are byte-identical in both places (apart from the path edits below), so
they will drift unless you pick one home:

- `dijet-ana-auau/macros/hijing/rhosub_debug/*`, `macros/data/Fun4All_RhoSubDebug_Data.C`
- `dijet-ana-auau/src/myana/{RhoSubDebug,RhoEtaCalibLookup}.*`
- `dijet-ana-auau/condor/{rhosub_*,hadd_rhosub.sh,README_rhosub.md}`
- `dijet-ana-auau/src/coresoftware/offline/packages/jetbackground/` vs `src/jetbackground/`

**Edit only the flowSub copies.** The old tree keeps its own `install/` (built from its own
sources); jobs started from flowSub use `flowSub/install` only.

Changes made to the copies when flowSub was set up (2026-09-18), all mechanical:

- every script and job file now points at flowSub (`INSTALLDIR`, macro directory, `initialDir`);
- `RhoEtaCalibLookup.h`: default calibration directory is now `flowSub/calibrations/rho_eta`;
- `versionTag` no longer defaults to an existing version (it used to default to `rhosub_v002`, so a
  bare `condor_submit` would have overwritten it); the job scripts and `hadd_rhosub.sh` require one;
- added `build.sh`, `.gitignore`, `tools/compare_hists.C`, `calibrations/`, `condor/data_dsts/`, docs.

`src/jetbackground` vs the fork: the changes made for this study are committed in the fork as
`a1769d2d8 "fix all"` **except** the `DetermineTowerBackground.{h,cc}` seed-node fix, which is still
uncommitted there. Decide whether the fork or `flowSub/src/jetbackground` is the source of truth
and keep the other in step. `src/jetbase` is identical to the fork's; it is kept for reference and
`build.sh` skips it unless given `--with-jetbase`, because every result so far used the central
`libjetbase` and installing another would change that silently.

## Cleanup suggestions

Not done, because they move your files:

- `macros/hijing/` mixes code with old outputs (`*.pdf`, `plots*/`, `*.root`, `run*.log`, about 68 MB).
  Suggest moving them to `results/legacy/` and running the plot macro from `results/<tag>/`
  (`cd results/<tag> && root -b -q '../../macros/hijing/plot_rhosub_debug.C("<merged.root>","<name>.pdf")'`).
- `condor/rho.job`, `rho.sh`, `rho_sim*.job`, `rho_sim.sh` belong to the **calibration** production
  (they read `macros/rho_calib/` in the old tree). They are not part of this study and the maintained
  copies are in `dijet-ana-auau/calibrations/rho_eta/code/condor/`. Suggest deleting them here.
- `macros/hijing/Fun4All_RhoSubDebug.C` and `Fun4All_UEScaling_NoScale.C` are superseded.
