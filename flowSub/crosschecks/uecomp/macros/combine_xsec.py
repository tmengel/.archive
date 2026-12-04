#!/usr/bin/env python3
"""Add the per-block outputs of uecomp_xsec into one cross-section file.

    combine_xsec.py <out.txt> <part1.txt> [part2.txt ...]

Output, one line per sample:
    jetN  n_files  N_processed  lumi_pb^-1  sigma_eff_pb  rms_over_files_pb  n_tree_events
with sigma_eff = sum N / sum L (stitch_jets.C reads this format).
"""
import math
import sys

tot = {}
for p in sys.argv[2:]:
    for line in open(p):
        if not line.strip() or line.startswith('#'):
            continue
        name, nf, n, lumi, s1, s2, ntree = line.split()
        t = tot.setdefault(name, [0, 0.0, 0.0, 0.0, 0.0, 0])
        t[0] += int(nf); t[1] += float(n); t[2] += float(lumi); t[3] += float(s1); t[4] += float(s2); t[5] += int(ntree)
with open(sys.argv[1], 'w') as out:
    out.write('# sample n_files N_processed lumi_pb^-1 sigma_eff_pb rms_over_files_pb n_tree_events   (%d parts)\n' % (len(sys.argv) - 2))
    for name in sorted(tot, key=lambda s: int(s[3:])):
        nf, n, lumi, s1, s2, ntree = tot[name]
        mean = s1 / nf if nf else 0
        rms = math.sqrt(max(0.0, s2 / nf - mean * mean)) if nf else 0
        out.write('%s %d %.0f %.10g %.10g %.6g %d\n' % (name, nf, n, lumi, n / lumi if lumi else 0, rms, ntree))
        print('%s: %d files, N %.0f, L %.6g pb^-1, sigma_eff %.6g pb, %d tree events' % (name, nf, n, lumi, n / lumi if lumi else 0, ntree))
