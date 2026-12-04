# Dijet-AuAu-PPG08

Code from `/sphenix/user/tmengel/Dijet-AuAu-PPG08` (files dated 2025-07-28 to 2026-01-23), archived 2026-12-04.
Paths below this directory are the same as under `/sphenix/user/tmengel/Dijet-AuAu-PPG08`. That directory was
retired on 2026-12-04; the data worth keeping is in `/sphenix/tg/tg01/jets/tmengel/archive/Dijet-AuAu-PPG08`,
at the same paths.

This was the Run-2024 Au+Au dijet work under PPG08 ("PPG08B"), which became PPG14 around 2026-01 (see
`PPG14/` in this repository). The Au+Au preliminary sPH-CONF-JET-2025-05 (passed 2025-08-19) was made in this
period. Areas: `working/datav3` (random cones in data), `working/datav4` (event-plane resolution, xJ and
dphi), `hijingAfterbuner` (flow afterburner on HIJING), `calibration-comps` (old vs new calorimeter
calibration), `sepd-calibration` (early sEPD Q-vector calibration, later merged into coresoftware as
`calibrations/sepd/sepd_eventplanecalib`), `condor`, `macros`. The scripts still use the directory's older
name, `/sphenix/user/tmengel/AuAu-Dijets`.

## What is here

The 170 code files that were not committed anywhere on a current GitHub branch, plus files kept to be safe:
13 with a related later file elsewhere (mostly the early `sepd_eventplanecalib`, whose later versions are in
`tmengel/coresoftware` and official coresoftware; content differs), and 4 whose only identical copy is in a
colleague's fork (`Steepspace/sPHENIX-macros`). `location_of_copy` notes these.

`sepd-calibration/macros/sPHENIX-macros` was a clone of that fork (branch `sEPD-Calib-Gen`, commit
`8d3affa8`); only its untracked `eventplane/scripts/runProd.py` is kept here. Its other untracked files were
copies of files in `sepd-calibration/macros/eventplane/`.

## What is not here

`MANIFEST.tsv` lists every code file (184):

| status | files | meaning |
|---|---|---|
| `archived_here` | 170 | stored in this directory |
| `backed_up` | 14 | identical content on a current GitHub branch (10 in `tmengel/coresoftware`, 4 in `sPHENIX-Collaboration/coresoftware` `SL7-final`); `location_of_copy` gives `repo:branch:path` as found in the local clones |

In the tg01 archive (`/sphenix/tg/tg01/jets/tmengel/archive/Dijet-AuAu-PPG08`, with its own README, a
`MANIFEST.tsv` and `md5sums.txt`): the random-cone trees of `working/datav3/merged` (the full-year
`2024.root` and the 53 per-run files), the small result ROOT files, plots and text outputs, and the logs and
`.list` files as tarballs.

Deleted on 2026-12-04 (see the tg01 README for the reasons): the copies of Dan Lis's HIJING-embedded v13 trees
(byte-identical to the originals in `/sphenix/tg/tg01/jets/dlis/sim/hijing/v13/`), intermediate ROOT files,
test outputs, build and install trees, and the `sPHENIX-macros` clone.
