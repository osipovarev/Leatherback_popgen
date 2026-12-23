#!/usr/bin/env python3
"""
Convert a GONE output file (Output_Ne_<name>: a header line, then "Generation  Geometric_mean")
into the gen_ago,Ne table read by purging_two_pop.slim.

  python gone_to_csv.py Output_Ne_EP > EP_small_stable_GONE.csv
  python gone_to_csv.py Output_Ne_WP --max-gen 150 > WP_large_declining_GONE.csv

--max-gen drops the oldest generations (GONE is least reliable there); before the
oldest kept value the SLiM model holds Ne constant (or uses N_SMALL_PRE / N_LARGE_PRE).
"""
import argparse
import sys

ap = argparse.ArgumentParser()
ap.add_argument("gone_file")
ap.add_argument("--max-gen", type=float, default=None)
a = ap.parse_args()

rows, started = [], False
for line in open(a.gone_file):
    parts = line.split()
    if not parts:
        continue
    if parts[0].lower().startswith("generation"):
        started = True
        continue
    if started and len(parts) >= 2:
        g, ne = float(parts[0]), float(parts[1])
        if a.max_gen is None or g <= a.max_gen:
            rows.append((g, ne))
if not rows:
    sys.exit("No 'Generation' table found in " + a.gone_file)
print("gen_ago,Ne")
for g, ne in rows:
    print(f"{g:g},{ne:g}")
