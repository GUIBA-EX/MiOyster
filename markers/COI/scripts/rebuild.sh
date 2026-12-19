#!/bin/sh
set -eu
export PYTHONDONTWRITEBYTECODE=1
mkdir -p figures results sequences
python3 scripts/panel.py
python3 scripts/project.py
sh scripts/search.sh
python3 scripts/assess.py
python3 scripts/crosscheck.py
python3 scripts/finalize.py
python3 scripts/plot_binding.py
python3 scripts/html_report.py
python3 scripts/audit.py
