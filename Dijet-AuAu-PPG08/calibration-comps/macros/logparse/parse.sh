#!/usr/bin/env bash
set -euo pipefail

make

logs_glob="/sphenix/user/tmengel/AuAu-Dijets/condor/ana502_2024p022_v001/logs/*.out"
runlist="/sphenix/user/tmengel/AuAu-Dijets/run2auau_grl.list"
exe="./parse_runs"          # your per-run writer (parse_runs equivalent)
sumexe="./summarize_runs"    # aggregator that builds run_totals.root + good/bad lists
outdir="runs"

# customize prefix/suffix for per-run files
prefix="ana502_2024p022_v001_run"
suffix=".root"

mkdir -p "$outdir"

# sanity checks
missing=0
if [[ ! -f "$runlist" ]]; then echo "  - Not found: $runlist"; missing=1; fi
if [[ ! -x "$exe"     ]]; then echo "  - Not executable: $exe"; missing=1; fi
if [[ ! -x "$sumexe"  ]]; then echo "  - Not executable: $sumexe"; missing=1; fi
if (( missing )); then
  echo "ERROR: missing run list or executables"; exit 1
fi

# 1) parse all logs -> one ROOT per run
# $exe "$outdir" "$runlist" --prefix "$prefix" --suffix "$suffix" $logs_glob

# 2) summarize per-run files -> totals tree + good/bad lists
summary_root="run_totals.root"
"$sumexe" "$outdir" "$summary_root"

# 3) move/rename good/bad lists to sit next to the summary root
good_src="good_files.txt"
bad_src="bad_files.txt"
good_dst="good_files.txt"
bad_dst="bad_files.txt"

[[ -f "$good_src" ]] && mv -f "$good_src" "$good_dst"
[[ -f "$bad_src"  ]] && mv -f "$bad_src"  "$bad_dst"

echo "Done."
echo "  Summary tree:   $summary_root"
[[ -f "$good_dst" ]] && echo "  Good outputs:   $good_dst"
[[ -f "$bad_dst"  ]] && echo "  Bad inputs:     $bad_dst"
