#!/bin/sh
set -eu
cd "$(dirname "$0")/.."
export PYTHONDONTWRITEBYTECODE=1
sh scripts/rebuild_16S.sh
(cd markers/COI && sh scripts/rebuild.sh)
python3 scripts/integrate.py
python3 scripts/verify.py
