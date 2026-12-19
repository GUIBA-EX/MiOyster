#!/bin/sh
set -eu
python3 scripts/refine.py
python3 scripts/pool.py
cp sequences/trials.tsv sequences/assays.tsv
for f in refined pool_pairs controls
do
 tail -n +2 "sequences/$f.tsv" | cut -f1-3 >> sequences/assays.tsv
done
"${THERMO_PYTHON:-python3}" scripts/thermo.py
"${CXX:-c++}" -O3 -std=c++17 scripts/scan.cpp -o results/scan
results/scan > results/products.tsv
gzip -n -f results/products.tsv
