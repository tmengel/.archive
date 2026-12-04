# flowSub (archive notes)

Code from `/sphenix/user/tmengel/flowSub` (files dated 2026-09-19 to 2026-11-04), archived 2026-12-04.
Paths below this directory are the same as under `/sphenix/user/tmengel/flowSub`; `README.md` here is the
project's own. That directory was retired on 2026-12-04: everything in it that was not code or a build
product is now in `/sphenix/tg/tg01/jets/tmengel/archive/flowSub`, at the same paths.

flowSub was the rho / flow underlying-event study: rho vs iterative subtraction, the calorimeter v2
with jet rejection (CaloFlow), the EMCal-only flow estimator, the PYTHIA-into-HIJING embedding
production of 2026-10-22, and the drop-in `DetermineTowerFlow` module (`src/jetbackground_alt/`).
`STATUS.md` and `docs/` are its own record of what was found; `docs/EMBED_PRODUCTION.md` describes the
embedding production, whose recipe was also copied to `/sphenix/user/tmengel/embedding` on 2026-11-04.

## What is here

The 239 code files (macros, scripts, condor job files, module sources, docs) that were not committed
anywhere on a current branch: the 26 files modified since flowSub's last commit (2026-09-18) and everything added after it.

Areas: `condor/`, `crosschecks/` (mostly `uecomp`), `docs/`, `macros/`, `src/` (`jetbackground`,
`jetbackground_alt`, `myana`, `rhoflow`, ...), `tools/`, plus `README.md`, `STATUS.md` and `setup.sh`.

## What is not here

`MANIFEST.tsv` lists every code file of the original directory (365):

| status | files | meaning |
|---|---|---|
| `archived_here` | 239 | stored in this directory |
| `backed_up` | 126 | identical content committed on a remote branch; `location_of_copy` gives `repo:branch:path` |

The flowSub git history itself is `github.com/tmengel/flowSub` (3 commits, last 2026-09-18); 15 of the
backed-up files are there unchanged. For 11 files in `src/jetbackground` and `src/myana` a later file with
the same name exists elsewhere (noted in `location_of_copy`), but its content differs, so the flowSub
version is kept here.

For the files backed up in `github.com/tmengel/coresoftware`, `location_of_copy` names the branch of the
local clone where the copy was found; some of those branches have moved or been deleted on GitHub since.
On 2026-12-04 every one of them was checked to be identical to a file on a current branch tip of the fork
(`jstgtf03`, `master`, `ppg14` or `ppg14-forapurva-20260817`); four that were only in older commits are
stored here instead and say so in `location_of_copy`.

In the tg01 archive (`/sphenix/tg/tg01/jets/tmengel/archive/flowSub`, with its own README, a
`MANIFEST.tsv` and `md5sums.txt`): ROOT files, plots, text outputs and the two `.list` files, plus
`condor_logs.tar.gz` with the 22,534 condor and chain logs.

Deleted on 2026-12-04: build and install trees (`build/`, `install/`, `install_rhoflow/`, ACLiC outputs, two
binaries in `crosschecks/uecomp/bin/`) and generated autotools files, and `MDC2/`, a clean clone of
`github.com/sPHENIX-Collaboration/MDC2` at commit `5fe009cc`. The embedding production's own condor logs
(`condor/logs/embedcalo`, with the PYTHIA seeds) had already been deleted on 2026-11-20; see
`/sphenix/tg/tg01/jets/tmengel/hijing_emb/truth_regen/seeds_regenerated_20261120.txt` for the seeds that
were recovered.

## Paths inside the code

The macros and condor scripts use absolute paths under `/sphenix/user/tmengel/flowSub` (now the tg01
directory above), `/sphenix/user/tmengel/jstg03` and `/sphenix/tg/tg01/jets/tmengel`.
