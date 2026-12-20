#!/bin/bash
# run_replicates.sh
# Replicate sweeps for BOTH branches:
#   beta  branch (gamma=0): BETA_VALS  x N_REPLICATES
#   gamma branch (beta=0):  GAMMA_VALS x N_REPLICATES
# Usage:  ./run_replicates.sh [both|beta|gamma]     (default: both)
# Each run uses a fresh random seed automatically (Math.random() in the
# template), so replicates differ without any extra config changes.
# Output dirs:
#   betareplicate_B<beta>_G0.0_rep<n>      gammareplicate_G<gamma>_rep<n>
# Already-completed sims (completed_sensitivity.txt) are skipped, so the
# script can be re-run safely after an interruption.

MODE="${1:-both}"

RESULTS_DIR="results_sensitivity"
EXPORT_INTERVAL=500
BASE_DIR=$(pwd)
TEMPLATE="monolayer_B0.00_G0.00x1000.js"
COMPLETED_FILE="completed_sensitivity.txt"
N_REPLICATES=5
MAX_CONCURRENT=24

# -- Beta values (gamma=0). EDIT THESE: defaults are the calibrated betas from
# run_extrapolated.sh (targets 1.1x-20x and 40x); replace with the values you
# want replicated.
BETA_VALS=(
    0.686783
    0.937665
    0.987636
    1.005947
    1.020946
    1.035976
)

# -- Gamma values (beta=0): 3 triplets centered on 0.12, 0.5, 0.75
GAMMA_VALS=(
    0.08
    0.12
    0.16
    0.45
    0.5
    0.55
    0.7
    0.75
    0.8
)

case "$MODE" in
    both|beta|gamma) ;;
    *) echo "Usage: $0 [both|beta|gamma]"; exit 1 ;;
esac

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


# Build the full list of sim specs first, so we can batch them.
sim_specs=()
if [[ "$MODE" == "both" || "$MODE" == "beta" ]]; then
    for beta in "${BETA_VALS[@]}"; do
        for rep in $(seq 1 "$N_REPLICATES"); do
            sim_specs+=("${beta}|0.0|betareplicate_B${beta}_G0.0_rep${rep}")
        done
    done
fi
if [[ "$MODE" == "both" || "$MODE" == "gamma" ]]; then
    for gamma in "${GAMMA_VALS[@]}"; do
        for rep in $(seq 1 "$N_REPLICATES"); do
            sim_specs+=("0.0|${gamma}|gammareplicate_G${gamma}_rep${rep}")
        done
    done
fi

total=${#sim_specs[@]}

echo "========================================"
echo "  Replicate sweep (mode: $MODE) - $total sims, $N_REPLICATES reps each"
echo "  Beta values:  ${BETA_VALS[@]}"
echo "  Gamma values: ${GAMMA_VALS[@]}"
echo "  Max ${MAX_CONCURRENT} concurrent (batched)"
echo "  Results -> $RESULTS_DIR/"
echo "  Start: $(date)"
echo "========================================"

load_completed
echo "Total sims: $total  (batches of ${MAX_CONCURRENT})"
echo ""

batch_num=0
i=0
while [[ $i -lt $total ]]; do
    batch_num=$((batch_num + 1))
    batch_start=$i
    batch_end=$((i + MAX_CONCURRENT))
    if [[ $batch_end -gt $total ]]; then
        batch_end=$total
    fi

    echo "-- Batch $batch_num: sims $((batch_start + 1))-${batch_end} of $total --"

    pids=()
    for ((j = batch_start; j < batch_end; j++)); do
        IFS='|' read -r beta gamma label <<< "${sim_specs[$j]}"
        run_simulation "$beta" "$gamma" "$label" &
        pids+=($!)
    done

    for pid in "${pids[@]}"; do
        wait "$pid"
    done

    echo "-- Batch $batch_num done --"
    echo ""

    i=$batch_end
done

echo ""
echo "========================================"
echo "  All done."
echo "  End: $(date)"
echo "========================================"
