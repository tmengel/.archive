# PPG14

Code from `/sphenix/user/tmengel/PPG14` (files dated 2026-02-19 to 2026-07-06), archived 2026-12-03.
Paths below this directory are the same as under `/sphenix/user/tmengel/PPG14`.

## What is here

The 177 code files (macros, scripts, condor job files, module sources and autotools inputs) that
existed nowhere else: no identical copy was committed on a remote branch of any git repository in
`/sphenix/user/tmengel` or `~/coresoftware`.

Areas: `macros/{closure_v1, DeltaPhiAna, dphi, fun4all, fun4all_data, hijing_scaling, jesjer, jetUEmods,
mc_data_comps, plotting, sum_eT_weights, truthjet, uesub}`, `src/{anatreewriter, calomanip, calov2, myana}`,
and the top-level `setup.sh`.

## What is not here

`MANIFEST.tsv` lists every code file of the original directory (329):

| status | files | meaning |
|---|---|---|
| `archived_here` | 177 | stored in this directory |
| `backed_up` | 141 | identical content committed on a remote branch; `location_of_copy` gives `repo:branch:path` |
| `superseded` | 11 | a newer, different version is committed on a remote branch; this older version is not kept |

So a module here may hold only some of its files. The rest are at the locations in the manifest.

Not in this repository:
- ROOT files of 100 MB or more (688 files, 1,050.7 GB) were moved on 2026-12-04 to
  `/sphenix/tg/tg01/jets/tmengel/archive/PPG14`, at the same paths, with a `MANIFEST.tsv` and `md5sums.txt`.
- Smaller ROOT files, plots and logs.
- The 8,727 `.list` input lists, kept as `list_files.tar.gz` in the tg01 directory above.
  `macros/truthjet/fun4all_sim/lists*/makelists.sh` regenerates the simulation lists.
- Generated autotools files (`configure`, `Makefile.in`, `aclocal.m4`) and build and install trees.
- `macros/dijet-unfolding`, a clean, fully pushed clone of `github.com/danjlis/dijet-unfolding` at commit
  `ce4b733` (deleted 2026-12-04).

## Paths inside the code

The macros use absolute paths under `/sphenix/user/tmengel/PPG14` and `/sphenix/tg/tg01/jets/tmengel`.
`src/jetbackground` was a symlink to `/sphenix/user/tmengel/software/coresoftware/offline/packages/jetbackground`.
