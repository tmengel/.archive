# Running the comparison on condor

Everything below runs from `/sphenix/user/tmengel/flowSub/condor` after `source ../setup.sh` and a
build (`../build.sh`). Background is in [../README.md](../README.md).

## Files

| file | what |
|---|---|
| `rhosub_sim.job`, `rhosub_sim.sh` | one sim jet30 segment per job; `method = rho` (path 1 vs 2) or `iter` (path 1 vs iterative) |
| `rhosub_data.job`, `rhosub_data.sh` | one run-54912 segment per job (all events, or `nEvents`) |
| `hadd_rhosub.sh` | merges the per-segment histogram files |
| `data_dsts/` | segment lists: `dst_calofitting-00054912.list` (25) and `..._first5.list` |
| `logs/` | job logs (git-ignored) |
| `rho*.job`, `rho*.sh` | **not part of this study**: calibration production from the old tree (see README cleanup notes) |

**A version tag is mandatory.** `versionTag` defaults to `UNSET` and the scripts refuse to run with it,
so an existing version can never be overwritten by accident. Pick a new tag per study, e.g. `rhosub_v006`.

## Submit

```bash
cd /sphenix/user/tmengel/flowSub/condor
TAG=rhosub_v006

# log directories must exist before condor_submit, or the jobs go on hold
mkdir -p logs/rhosub_sim/${TAG}_rho logs/rhosub_sim/${TAG}_iter logs/rhosub_data/${TAG}/54912

condor_submit rhosub_sim.job  -a "versionTag = $TAG" -a "method = rho"  -a "nSegments = 1000"
condor_submit rhosub_sim.job  -a "versionTag = $TAG" -a "method = iter" -a "nSegments = 1000"
condor_submit rhosub_data.job -a "versionTag = $TAG"                          # 25 segments, all events
```

- `nSegments` is the number of sim segments from 0 (the sample has 15 000). 1000 segments (~190 k
  events) has been enough for every comparison so far; wall time depends on how busy the pool is.
- Data: `-a "nEvents = 4500"` reads a fixed number of events per segment;
  `-a "segList = <list>"` selects segments (a first-5 list is provided); `-a "run_number = <run>"`
  for another run that has a `data_dsts/dst_calofitting-000<run>.list`.
- Rho eta weights and seed ranking (both job files, since 2026-09-19): `-a "etaWeights = strip"`
  (`file` default, `flat`, `strip`, `regional`) and `-a "seedFlatten = 1"`. The log directory
  includes only `versionTag` and `method`, so use a distinct `versionTag` per configuration.
- Dry run: `condor_submit -dry-run /dev/null rhosub_sim.job -a "versionTag = T" -a "nSegments = 3"`.

Resources: sim 4 GB, ~12 min per segment; data 5 GB, about 3 h per full segment.

## Where outputs go

`/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/<TAG>/`

```
sim/jet30/{hists,trees}/         HISTS_RHOSUB_jet30_hijing31-<seg>.root, TREE_RHOSUB_...
sim/jet30_iter/{hists,trees}/    the iterative comparison
data/54912/{hists,trees}/        HISTS_RHOSUB_00054912-<seg>.root, TREE_RHOSUB_...
```

The trees are ~20 MB per sim segment and ~4 GB per data segment. They are not merged; use a TChain.

## Check the jobs

Judge a job by its **.out**: it must contain `Job completed successfully` and no line starting
`Error:`. The `.err` files only hold ROOT warnings.

```bash
cd logs/rhosub_sim/${TAG}_rho
grep -L "Job completed successfully" *.out          # jobs that did not finish
grep -l  "^Error:" *.out                            # jobs that reported an error
```

Then check the outputs, because a job can log success after reading a truncated input:

```bash
B=/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/$TAG/sim/jet30
ls $B/hists | wc -l                                       # expect nSegments
find $B/hists -name '*.root' -size -90k                   # stubs and truncated-input jobs
comm -13 <(ls $B/hists | sed -E 's/.*-([0-9]{5})\.root/\1/' | sort) <(seq -f "%05g" 0 999 | sort)   # missing segments (set 999 to nSegments-1)
```

Known bad inputs: sim segment **00002** (corrupt, always fails) and **00001, 00003, 00004**
(truncated, read one event). Move their stubs out of the way before merging:

```bash
mkdir -p $B/../../failed_segments
mv $B/hists/*-00002.root $B/trees/*-00002.root $B/../../failed_segments/ 2>/dev/null
```

`hadd -k` skips unreadable files, so a stub does not break a merge, but keeping the inputs clean makes
the segment count add up.

**Fixing one segment** (for example a node that crashed with `HOME directory not set`): run it by hand,
it writes into the same tag, then merge again.

```bash
./rhosub_sim.sh 754 $TAG iter          # ~12 min
```

## Merge

```bash
./hadd_rhosub.sh $TAG sim          # sim jet30, rho comparison
./hadd_rhosub.sh $TAG sim_iter     # sim jet30, iterative comparison
./hadd_rhosub.sh $TAG data         # run 54912 (add a run number as the 3rd argument for another run)
```

Histograms only, in chunks of 500 (`--trees` also merges the trees, not recommended: hundreds of GB).
Outputs: `HISTS_RHOSUB_sim_jet30_<TAG>.root`, `..._sim_jet30_iter_<TAG>.root`, `..._data_<run>_<TAG>.root`
in the tag directory. The merge takes a few minutes for 1000 segments, and it prints only "done", so
check the file size.

## Plot

```bash
mkdir -p ../results/$TAG && cd ../results/$TAG
B=/sphenix/tg/tg01/jets/tmengel/ppg14/rhosub_compare/$TAG
root -b -q "../../macros/hijing/plot_rhosub_debug.C(\"$B/HISTS_RHOSUB_sim_jet30_$TAG.root\",\"rhosub_sim_jet30_$TAG.pdf\")"
```

This writes the PDF and a `plots_<pdfname>/` directory of PNGs into the current directory. The output
directory is derived from the PDF name, so several samples do not overwrite each other. Labels and the
eta-cut drawing come from metadata in the histogram file. Pages 8, 14, 15 are empty for data.

## Regression check

After any code change, rebuild, or release change, rerun one segment into a scratch tag and compare it
with the archived one. Identical inputs and code must give identical histograms.

```bash
./rhosub_sim.sh 106 SCRATCH rho
root -b -q 'tools/compare_hists.C("<...>/SCRATCH/sim/jet30/hists/HISTS_RHOSUB_jet30_hijing31-00106.root","<...>/rhosub_v005/sim/jet30/hists/HISTS_RHOSUB_jet30_hijing31-00106.root")'
rm -rf <...>/SCRATCH
```

On 2026-09-18 this gave **191 objects compared, 0 differ (exact)** for `flowSub`'s own build against
v005. Run `compare_hists.C` from the `flowSub/` directory (path `tools/compare_hists.C`).
