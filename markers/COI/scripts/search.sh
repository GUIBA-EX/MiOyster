#!/bin/sh
set -eu
python3 scripts/design.py
"${THERMO_PYTHON:-python3}" scripts/oligotm.py
python3 scripts/pairs.py
sh scripts/screen.sh
