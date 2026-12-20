#!/bin/bash
# run_extrapolated.sh
# Runs sims at beta/gamma values extrapolated to hit target tau multiples
# of baseline tau0 ~= 13.57: [1.1x, 2x, 5x, 10x, 20x, 40x]
# 6 beta sims (gamma=0) + 5 distinct gamma sims (beta=0) = 11 total, all parallel
RESULTS_DIR="results_sensitivity"
EXPORT_INTERVAL=500
BASE_DIR=$(pwd)
TEMPLATE="monolayer_B0.00_G0.00x1000.js"
COMPLETED_FILE="completed_sensitivity.txt"
# ── Beta values targeting tau = [14.927, 27.14, 67.85, 135.7, 271.4, 542.8] ──
# (Recomputed via fit_beta_gamma_from_tau.py against the full sensitivity-sweep dataset)
BETA_VALS=(
    0.686783
    0.937665
    0.987636
    1.005947
    1.020946
    1.035976
)
# ── Gamma values targeting tau = [67.85, 135.7, 271.4, 542.8] (4 distinct) ──
# Plus one shared stand-in (0.0195) for the two low targets (14.927, 27.14) —
# gamma can't reach tau below ~63 even at its smallest calibrated value.
GAMMA_VALS=(
    0.0195
    0.075756
    0.450193
    0.715045
    0.997736
)
mkdir -p "$RESULTS_DIR"
declare -A COMPLETED_SIMULATIONS
load_completed() {
    if [[ -f "$COMPLETED_FILE" ]]; then
        while IFS= read -r line; do
            COMPLETED_SIMULATIONS["$line"]=1
        done < "$COMPLETED_FILE"
        echo "Loaded ${#COMPLETED_SIMULATIONS[@]} completed sims from $COMPLETED_FILE"
    fi
}
mark_completed() {
    local sim_id="$1"
    if [[ -z "${COMPLETED_SIMULATIONS[$sim_id]}" ]]; then
        echo "$sim_id" >> "$COMPLETED_FILE"
        COMPLETED_SIMULATIONS["$sim_id"]=1
    fi
}
is_completed() {
    [[ -n "${COMPLETED_SIMULATIONS[$1]}" ]]
}
run_simulation() {
    local beta="$1"
    local gamma="$2"
    local label="$3"
    local sim_id="$label"
    local output_dir="$RESULTS_DIR/$label"
    if is_completed "$sim_id"; then
        echo "[$(date '+%H:%M:%S')] SKIP (already done): $sim_id"
        return 0
    fi
    mkdir -p "$output_dir"
    echo "[$(date '+%H:%M:%S')] START: $sim_id  (beta=$beta, gamma=$gamma)"
    local temp_file="${label}_tmp.js"
    sed \
        -e "s/const EXPORT_INTERVAL *= *[0-9]*;/const EXPORT_INTERVAL = ${EXPORT_INTERVAL};/" \
        -e "s/beta: *[0-9.]*,/beta: ${beta},/" \
        -e "s/gamma: *[0-9.]*$/gamma: ${gamma}/" \
        "$BASE_DIR/$TEMPLATE" > "$BASE_DIR/$temp_file"
    (cd "$output_dir" && node "$BASE_DIR/$temp_file")
    local exit_code=$?
    rm -f "$BASE_DIR/$temp_file"
    if [[ $exit_code -eq 0 ]]; then
        mark_completed "$sim_id"
        echo "[$(date '+%H:%M:%S')] DONE:  $sim_id"
    else
        echo "[$(date '+%H:%M:%S')] FAIL:  $sim_id (exit $exit_code)"
    fi
    return $exit_code
}
echo "========================================"
echo "  Extrapolated-target sweep — 11 sims"
echo "  Beta sims (gamma=0):  ${#BETA_VALS[@]}"
echo "  Gamma sims (beta=0):  ${#GAMMA_VALS[@]}"
echo "  Results -> $RESULTS_DIR/"
echo "  Start: $(date)"
echo "========================================"
load_completed
pids=()
for beta in "${BETA_VALS[@]}"; do
    label="betasweep_B${beta}_G0.0"
    run_simulation "$beta" "0.0" "$label" &
    pids+=($!)
done
for gamma in "${GAMMA_VALS[@]}"; do
    label="gammasweep_B0.0_G${gamma}"
    run_simulation "0.0" "$gamma" "$label" &
    pids+=($!)
done
echo ""
echo "All ${#pids[@]} sims launched - waiting for completion..."
for pid in "${pids[@]}"; do
    wait "$pid"
done
echo ""
echo "========================================"
echo "  All done."
echo "  End: $(date)"
echo "========================================"
