set -eu
export MPLCONFIGDIR="${TMPDIR:-/tmp}/mioyster-v2-plot"
for f in windows coverage heatmaps benchmark; do "${PLOT_PY:-python3}" source/draw_$f.py;done
