#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
python3 scripts/panel.py
python3 scripts/alternatives.py
"${CXX:-c++}" -std=c++17 -O3 scripts/scan.cpp -o results/scan
results/scan > results/products.tsv
python3 scripts/crosscheck.py
"${THERMO_PYTHON:-python3}" scripts/thermo.py
python3 scripts/map_sites.py
python3 scripts/report_tables.py
python3 scripts/paired.py
python3 scripts/plot_binding.py
python3 scripts/audit.py
python3 scripts/html_report.py
