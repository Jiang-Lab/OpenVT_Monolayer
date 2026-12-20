#!/bin/bash
# run_gamma_replicates.sh
# Replication sweep: 9 gamma values (beta=0), centered on 0.12, 0.5, 0.75,
# each with 5 replicates = 45 sims total, all parallel.
# Each run uses a fresh random seed automatically (Math.random() in the
# template), so replicates differ without any extra config changes.

RESULTS_DIR="results_sensitivity"
EXPORT_INTERVAL=500
BASE_DIR=$(pwd)
TEMPLATE="monolayer_B0.00_G0.00x1000.js"
COMPLETED_FILE="completed_sensitivity.txt"
N_REPLICATES=5

# ── Gamma values: 3 triplets centered on 0.12, 0.5, 0.75 ─────────────────────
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

MAX_CONCURRENT=24

echo "========================================"
echo "  Gamma replicate sweep — ${#GAMMA_VALS[@]} values x ${N_REPLICATES} reps = $((${#GAMMA_VALS[@]} * N_REPLICATES)) sims"
echo "  Gamma values: ${GAMMA_VALS[@]}"
echo "  Max ${MAX_CONCURRENT} concurrent (batched)"
echo "  Results → $RESULTS_DIR/"
echo "  Start: $(date)"
echo "========================================"

load_completed

# Build the full list of sim specs first, so we can batch them.
sim_specs=()
for gamma in "${GAMMA_VALS[@]}"; do
    for rep in $(seq 1 "$N_REPLICATES"); do
        sim_specs+=("0.0|${gamma}|gammareplicate_G${gamma}_rep${rep}")
    done
done

total=${#sim_specs[@]}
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

    echo "── Batch $batch_num: sims $((batch_start + 1))-${batch_end} of $total ──"

    pids=()
    for ((j = batch_start; j < batch_end; j++)); do
        IFS='|' read -r beta gamma label <<< "${sim_specs[$j]}"
        run_simulation "$beta" "$gamma" "$label" &
        pids+=($!)
    done

    for pid in "${pids[@]}"; do
        wait "$pid"
    done

    echo "── Batch $batch_num done ──"
    echo ""

    i=$batch_end
done

echo ""
echo "========================================"
echo "  All done."
echo "  Completed: ${#COMPLETED_SIMULATIONS[@]} / $((${#GAMMA_VALS[@]} * N_REPLICATES))"
echo "  End: $(date)"
echo "========================================"
