# PPG14

Code from `/sphenix/user/tmengel/PPG14` (files dated 2026-02-19 to 2026-07-06), archived 2026-12-03.
Paths below this directory are the same as under `/sphenix/user/tmengel/PPG14`. That directory was
retired on 2026-12-04: everything in it that was not code or a build product is now in
`/sphenix/tg/tg01/jets/tmengel/archive/PPG14`, at the same paths.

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
| `superseded` | 11 | a newer, different version is committed on a remote branch; this older version is in the tg01 archive |

So a module here may hold only some of its files. The rest are at the locations in the manifest.

In the tg01 archive (`/sphenix/tg/tg01/jets/tmengel/archive/PPG14`, with its own `README.md`, a
`MANIFEST.tsv` and `md5sums.txt`):
- All ROOT files: the 688 of 100 MB or more (1,050.7 GB) and the 1,919 smaller ones (33.7 GB).
- Plots (png and pdf), text outputs, and the 11 superseded code versions.
- `list_files.tar.gz`: the 8,727 `.list` input lists. `macros/truthjet/fun4all_sim/lists*/makelists.sh`
  regenerates the simulation lists.
- `macros/jetUEmods/dr03/rootfiles/hadd.out`, the record of the inputs to `dr_04_grl_v3.root`.

Deleted on 2026-12-04:
- Build and install trees and generated autotools files; `autogen.sh` regenerates the latter.
- Logs: macro output dumps and the condor log folders, which were already empty.
- `macros/dijet-unfolding`, a clean, fully pushed clone of `github.com/danjlis/dijet-unfolding` at commit
  `ce4b733`.

## Paths inside the code

The macros use absolute paths under `/sphenix/user/tmengel/PPG14` (now the tg01 directory above) and
`/sphenix/tg/tg01/jets/tmengel`.
`src/jetbackground` was a symlink to `/sphenix/user/tmengel/software/coresoftware/offline/packages/jetbackground`.
