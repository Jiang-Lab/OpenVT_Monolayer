#!/bin/bash
# run_sensitivity.sh
# Sensitivity sweeps: impact of beta (gamma=0) and gamma (beta=0)
# 10 interior beta values + 10 interior gamma values = 20 sims, all parallel

RESULTS_DIR="results_sensitivity"
EXPORT_INTERVAL=500
BASE_DIR=$(pwd)
TEMPLATE="monolayer_B0.00_G0.00x10000.js"
COMPLETED_FILE="completed_sensitivity.txt"

# ── Interior beta values (gamma=0), evenly spaced in (0, 0.96), n=10
# step = 0.96/11
# Extended with 1.01, 1.02 per follow-up request
BETA_SWEEP=(
    0.087273
    0.174545
    0.261818
    0.349091
    0.436364
    0.523636
    0.610909
    0.698182
    0.785455
    0.872727
    1.01
    1.02
)

# ── Gamma values (beta=0), 0.50-0.95 in steps of 0.05, n=10
GAMMA_SWEEP=(
    0.50
    0.55
    0.60
    0.65
    0.70
    0.75
    0.80
    0.85
    0.90
    0.95
)

mkdir -p "$RESULTS_DIR"

# ── canvas check ─────────────────────────────────────────────────────────────
echo "Checking for 'canvas' npm module..."
if node -e "require('canvas')" 2>/dev/null; then
    echo "  canvas: available — PNG exports enabled"
else
    echo "  canvas: NOT found — PNG exports will be skipped"
fi

# ── Completed tracking ────────────────────────────────────────────────────────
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

# ── Single simulation runner ──────────────────────────────────────────────────
run_simulation() {
    local beta="$1"
    local gamma="$2"
    local label="$3"        # e.g. "betasweep_0.087273" or "gammasweep_0.039091"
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

# ── Main ──────────────────────────────────────────────────────────────────────
echo "========================================"
echo "  Sensitivity sweep — 22 sims total"
echo "  Beta sweep  (gamma=0): ${#BETA_SWEEP[@]} sims"
echo "  Gamma sweep (beta=0):  ${#GAMMA_SWEEP[@]} sims"
echo "  All running in parallel (up to 20 cores)"
echo "  Results → $RESULTS_DIR/"
echo "  Start: $(date)"
echo "========================================"

load_completed

pids=()

# Launch beta sweep (gamma fixed at 0)
for beta in "${BETA_SWEEP[@]}"; do
    label="betasweep_B${beta}_G0.0"
    run_simulation "$beta" "0.0" "$label" &
    pids+=($!)
done

# Launch gamma sweep (beta fixed at 0)
for gamma in "${GAMMA_SWEEP[@]}"; do
    label="gammasweep_B0.0_G${gamma}"
    run_simulation "0.0" "$gamma" "$label" &
    pids+=($!)
done

# Wait for all
echo ""
echo "All 20 sims launched — waiting for completion..."
for pid in "${pids[@]}"; do
    wait "$pid"
done

echo ""
echo "========================================"
echo "  All done."
echo "  Completed: ${#COMPLETED_SIMULATIONS[@]} / 22"
echo "  End: $(date)"
echo "========================================"
