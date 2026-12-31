#!/usr/bin/env bash

################################################################################
# CompuCell3D Relaxation Simulation Runner — Simplified Multi-Replicate
#
# Uses environment variables (no Python templating needed).
# Python steppables read k from environment: k = int(os.getenv('K_RUN_NUMBER'))
#
# Output directory structure:
#   <OUTPUT_ROOT>/
#   └── rep_NNN/
#       ├── metadata.txt
#       ├── status.txt
#       ├── sim.log
#       └── relaxation_rep_NNN/
#           ├── logs/
#           ├── data/
#           │   ├── Cell_Positions_NNN.csv
#           │   └── Tissue_Width_NNN.csv
#           └── cell_centroid_data_NNN/
#
# Usage:
#   bash run_multiple.sh              # 10 replicates (default)
#   bash run_multiple.sh --reps 10   # 10 replicates
#   bash run_multiple.sh --parallel 4  # 4 parallel jobs
#   bash run_multiple.sh --dry-run    # Preview commands
#   bash run_multiple.sh --verify    # Check outputs
################################################################################

set -euo pipefail

## ============================================================================
## CONFIGURATION
## ============================================================================

# Resolve paths from this checkout, not the caller's working directory.
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
OUTPUT_ROOT="${OUTPUT_ROOT:-$SCRIPT_DIR/../output/$(basename "$SCRIPT_DIR")}"
# An explicit environment setting or a later command-line option takes precedence.
CC3D_BIN="${CC3D_BIN:-$(command -v runScript.command || command -v runScript.sh || printf '%s\n' "$HOME/CompuCell3D/runScript.command")}"
CC3D_PROJECT="${CC3D_PROJECT:-$SCRIPT_DIR/Relaxation.cc3d}"

REPS=10
PARALLEL_JOBS=10
QUICK_TEST=false
DRY_RUN=false
VERIFY_ONLY=false

## Simulation parameters
MAX_MCS=1000
A00=25

## ============================================================================
## COLOR CODES
## ============================================================================

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
BOLD='\033[1m'
NC='\033[0m'

## ============================================================================
## HELPERS
## ============================================================================

log_info()     { echo -e "${GREEN}[INFO]${NC}     $*"; }
log_warn()     { echo -e "${YELLOW}[WARN]${NC}     $*"; }
log_error()    { echo -e "${RED}[ERROR]${NC}    $*"; }
log_debug()    { echo -e "${BLUE}[DEBUG]${NC}    $*"; }
log_rep()      { echo -e "${CYAN}[REP]${NC}      $*"; }

## ============================================================================
## USAGE
## ============================================================================

usage() {
    cat << 'EOF'

╔════════════════════════════════════════════════════════════════════════════╗
║        CompuCell3D Relaxation Runner — Simple Multi-Replicate             ║
╚════════════════════════════════════════════════════════════════════════════╝

USAGE: run_multiple.sh [OPTIONS]

OPTIONS:
  --reps N                    Number of replicates (default: 10)
  --parallel N                Parallel jobs (default: 10; 1 = sequential)
  --max-mcs N                 Runner MCS setting (default: 1000)
  --quick-test                Single replicate for validation
  --dry-run                   Preview without running CC3D (writes metadata/status)
  --verify                    Check output files from previous run
  --cc3d-bin PATH             Override CC3D runner path
  --project PATH              Override CC3D project path
  --output-root PATH          Override output directory
  --help                      Show this message

EXAMPLES:

  bash run_multiple.sh                    # 10 replicates
  bash run_multiple.sh --reps 10          # 10 replicates
  bash run_multiple.sh --reps 10 --parallel 4
  bash run_multiple.sh --quick-test       # 1 replicate
  bash run_multiple.sh --dry-run          # Preview
  bash run_multiple.sh --verify           # Check outputs

PYTHON STEPPABLES SETUP:

  In your Relaxation.py, add:

    import os
    k = int(os.getenv('K_RUN_NUMBER', '1'))

  Then use k in your filenames (already done in your code):

    self.position_file = open(...f"Cell_Positions_{k}.csv"...)
    self.tissue_width_file = open(...f"Tissue_Width_{k}.csv"...)
    self.output_dir1 = self.output_dir + f"/cell_centroid_data_{k}"

EOF
    exit 0
}

## ============================================================================
## ARGUMENT PARSING
## ============================================================================

while [[ $# -gt 0 ]]; do
    case $1 in
        --reps)              REPS="$2";                 shift 2 ;;
        --parallel)          PARALLEL_JOBS="$2";        shift 2 ;;
        --max-mcs)           MAX_MCS="$2";              shift 2 ;;
        --cc3d-bin)          CC3D_BIN="$2";             shift 2 ;;
        --project)           CC3D_PROJECT="$2";         shift 2 ;;
        --output-root)       OUTPUT_ROOT="$2";          shift 2 ;;
        --quick-test)        QUICK_TEST=true; REPS=1;   shift ;;
        --dry-run)           DRY_RUN=true;              shift ;;
        --verify)            VERIFY_ONLY=true;          shift ;;
        --help)              usage ;;
        *)
            log_error "Unknown option: $1"
            usage ;;
    esac
done

## ============================================================================
## VALIDATION
## ============================================================================

validate_setup() {
    log_info "Validating setup..."

    if [ ! -f "$CC3D_PROJECT" ]; then
        log_error "CC3D project not found: $CC3D_PROJECT"
        return 1
    fi
    log_debug "✓ CC3D project: $CC3D_PROJECT"

    if [ ! -f "$CC3D_BIN" ] || [ ! -x "$CC3D_BIN" ]; then
        log_error "CC3D runner missing or not executable: '$CC3D_BIN' (use --cc3d-bin)"
        return 1
    fi
    log_debug "✓ CC3D runner: $CC3D_BIN"

    mkdir -p "$OUTPUT_ROOT"
    log_debug "✓ Output root: $OUTPUT_ROOT"

    return 0
}

## ============================================================================
## METADATA
## ============================================================================

write_metadata() {
    local rep_dir=$1
    local k=$2
    local seed=$3

    cat > "$rep_dir/metadata.txt" << METADATA
================================================================================
RELAXATION SIMULATION METADATA
================================================================================
Timestamp:             $(date -u +"%Y-%m-%d %H:%M:%S UTC")
Hostname:              $(hostname)

REPLICATE:             Rep $k / $REPS
SEED:                  $seed

ENVIRONMENT VARIABLES:
  K_RUN_NUMBER:        $k
  K_SEED:              $seed
  K_A00:               $A00
  K_MAX_MCS:           $MAX_MCS

PATHS:
  CC3D Project:        $CC3D_PROJECT
  Rep Directory:       $rep_dir

OUTPUT FILES:
  Cell_Positions_${k}.csv       Cell centroid positions over time
  Tissue_Width_${k}.csv         Tissue width measurements
  cell_centroid_data_${k}/      Centroid snapshots every 10 MCS

================================================================================
METADATA
}

## ============================================================================
## SINGLE SIMULATION RUNNER
## ============================================================================

run_simulation() {
    local k=$1              # Replicate number
    local rep_dir=$2        # Rep directory
    local sim_dir=$3        # Simulation output dir
    local seed=$4           # Random seed

    write_metadata "$rep_dir" "$k" "$seed"

    # Export environment variables (read by Python steppables)
    export K_RUN_NUMBER=$k
    export K_SEED=$seed
    export K_A00=$A00
    export K_MAX_MCS=$MAX_MCS

    # Dry run
    if [ "$DRY_RUN" = true ]; then
        echo ""
        echo "DRY RUN ▶  rep $k"
        echo "  rep_dir:  $rep_dir"
        echo "  sim_dir:  $sim_dir"
        echo "  seed:     $seed"
        echo "  env:      K_RUN_NUMBER=$k K_SEED=$seed"
        echo "  cmd:      $CC3D_BIN -i $CC3D_PROJECT -o $sim_dir"
        echo "DRY_RUN" > "$rep_dir/status.txt"
        return 0
    fi

    # Execute CC3D
    local start_time
    start_time=$(date +%s)

    "$CC3D_BIN" \
        -i "$CC3D_PROJECT" \
        -o "$sim_dir" \
        > "$rep_dir/sim.log" 2>&1

    local exit_code=$?
    local elapsed=$(( $(date +%s) - start_time ))
    local mins=$(( elapsed / 60 ))
    local secs=$(( elapsed % 60 ))

    if [ $exit_code -eq 0 ]; then
        echo "SUCCESS  elapsed=${mins}m${secs}s" > "$rep_dir/status.txt"
        log_rep "✓ Rep $k completed (${mins}m${secs}s)"
    else
        echo "FAILED  exit_code=$exit_code" > "$rep_dir/status.txt"
        log_error "✗ Rep $k FAILED (exit code: $exit_code)"
        log_error "  See: $rep_dir/sim.log"
        return 1
    fi

    # Cleanup
    [ -d "$sim_dir/CC3Dworkspace" ] && rm -rf "$sim_dir/CC3Dworkspace"

    return $exit_code
}

export -f run_simulation write_metadata
export CC3D_BIN CC3D_PROJECT A00 MAX_MCS

## ============================================================================
## PARALLEL SLOT THROTTLE
## ============================================================================

wait_for_slot() {
    while true; do
        local running
        running=$(jobs -r -p 2>/dev/null | wc -l | tr -d ' ')
        (( running < PARALLEL_JOBS )) && break
        sleep 0.5
    done
}

## ============================================================================
## VERIFICATION
## ============================================================================

verify_outputs() {
    log_info "Verifying output files..."
    echo ""

    local total=0
    local ok=0
    local failed=0
    local missing=0

    while IFS= read -r -d '' rep_dir; do
        [ -d "$rep_dir" ] || continue
        (( ++total ))

        # Check status
        local status=""
        [ -f "$rep_dir/status.txt" ] && status=$(cat "$rep_dir/status.txt" 2>/dev/null || echo "")
        [ "$status" = "DRY_RUN" ] && continue

        if [[ "$status" != SUCCESS* ]]; then
            (( ++failed ))
            log_warn "FAILED: $rep_dir"
            continue
        fi

        # Check required files
        local check_ok=true
        [ -f "$rep_dir/metadata.txt" ] || { log_warn "  MISSING: metadata.txt"; check_ok=false; (( ++missing )); }
        [ -f "$rep_dir/status.txt" ] || { log_warn "  MISSING: status.txt"; check_ok=false; (( ++missing )); }
        [ -f "$rep_dir/sim.log" ] || { log_warn "  MISSING: sim.log"; check_ok=false; (( ++missing )); }

        # Check simulation output
        local sim_dir
        sim_dir=$(find "$rep_dir" -maxdepth 1 -type d -name "relaxation_rep_*" | head -1)
        if [ -n "$sim_dir" ]; then
            # Extract k from directory name
            local k
            k=$(echo "$sim_dir" | grep -oE '[0-9]+$')
            
            [ -f "$sim_dir/data/Cell_Positions_${k}.csv" ] || { log_warn "  MISSING: Cell_Positions_${k}.csv"; check_ok=false; (( ++missing )); }
            [ -f "$sim_dir/data/Tissue_Width_${k}.csv" ] || { log_warn "  MISSING: Tissue_Width_${k}.csv"; check_ok=false; (( ++missing )); }
            [ -d "$sim_dir/cell_centroid_data_${k}" ] || { log_warn "  MISSING: cell_centroid_data_${k}/"; check_ok=false; (( ++missing )); }
        fi

        $check_ok && (( ++ok ))

    done < <(find "$OUTPUT_ROOT" -type d -path "*/rep_*" -maxdepth 1 -print0 2>/dev/null)

    echo ""
    log_info "Verification complete:"
    log_info "  Total:       $total"
    log_info "  Complete:    $ok"
    log_info "  Failed:      $failed"
    log_info "  Missing:     $missing"
    echo ""
}

## ============================================================================
## MAIN
## ============================================================================

main() {
    echo ""
    echo -e "${BOLD}╔════════════════════════════════════════════════════════════════╗${NC}"
    echo -e "${BOLD}║       CompuCell3D Relaxation Runner — Multi-Replicate          ║${NC}"
    echo -e "${BOLD}╚════════════════════════════════════════════════════════════════╝${NC}"
    echo ""

    if [ "$VERIFY_ONLY" = true ]; then
        verify_outputs
        exit 0
    fi

    validate_setup || exit 1

    echo ""
    log_info "Configuration"
    log_info "  CC3D runner:     $CC3D_BIN"
    log_info "  CC3D project:    $CC3D_PROJECT"
    log_info "  Output root:     $OUTPUT_ROOT"
    log_info "  Replicates:      $REPS"
    log_info "  Parallel jobs:   $PARALLEL_JOBS"
    log_info "  Max MCS:         $MAX_MCS"
    [ "$QUICK_TEST" = true ] && log_warn "  ⚠ QUICK TEST — 1 replicate only"
    [ "$DRY_RUN"    = true ] && log_warn "  ⚠ DRY RUN — commands not executed"
    echo ""

    # Build job list
    declare -a JOBS=()

    for k in $(seq 1 $REPS); do
        local rep_dir="$OUTPUT_ROOT/rep_$(printf '%03d' "$k")"
        local sim_dir="$rep_dir/relaxation_rep_$(printf '%03d' "$k")"
        local seed=$(( 42 + k * 100 ))

        mkdir -p "$sim_dir/logs"
        mkdir -p "$sim_dir/data"

        JOBS+=("${k}|${rep_dir}|${sim_dir}|${seed}")
    done

    # Execute jobs
    local START_TIME
    START_TIME=$(date +%s)
    local submitted=0
    local skipped=0

    for job in "${JOBS[@]}"; do
        IFS='|' read -r k rep_dir sim_dir seed <<< "$job"

        # Skip if already completed
        if [ -f "$rep_dir/status.txt" ]; then
            local status
            status=$(cat "$rep_dir/status.txt" 2>/dev/null || echo "")
            if [[ "$status" == SUCCESS* ]]; then
                (( ++skipped ))
                continue
            fi
        fi

        local pct=$(( 100 * submitted / REPS ))
        log_rep "[$submitted/$REPS ${pct}%] Rep $k / $REPS"

        if [ "$PARALLEL_JOBS" -gt 1 ]; then
            wait_for_slot
            run_simulation "$k" "$rep_dir" "$sim_dir" "$seed" &
        else
            run_simulation "$k" "$rep_dir" "$sim_dir" "$seed"
        fi

        (( ++submitted ))
    done

    if [ "$PARALLEL_JOBS" -gt 1 ]; then
        log_info ""
        log_info "Waiting for parallel jobs..."
        wait
    fi

    # Summary
    local END_TIME
    END_TIME=$(date +%s)
    local elapsed=$(( END_TIME - START_TIME ))
    local hours=$(( elapsed / 3600 ))
    local mins=$(( (elapsed % 3600) / 60 ))
    local secs=$(( elapsed % 60 ))

    echo ""
    echo -e "${BOLD}╔════════════════════════════════════════════════════════════════╗${NC}"
    echo -e "${BOLD}║                 ✅ Batch Complete                             ║${NC}"
    echo -e "${BOLD}╚════════════════════════════════════════════════════════════════╝${NC}"
    echo ""
    log_info "Total time:   ${hours}h ${mins}m ${secs}s"
    log_info "Submitted:    $submitted"
    log_info "Skipped:      $skipped  (already completed)"
    log_info "Output root:  $OUTPUT_ROOT"
    echo ""
    log_info "Output structure:"
    log_info "  $OUTPUT_ROOT/rep_NNN/"
    log_info "  ├── metadata.txt"
    log_info "  ├── status.txt"
    log_info "  ├── sim.log"
    log_info "  └── relaxation_rep_NNN/"
    log_info "      ├── data/"
    log_info "      │   ├── Cell_Positions_N.csv"
    log_info "      │   └── Tissue_Width_N.csv"
    log_info "      └── cell_centroid_data_N/"
    echo ""

    [ "$DRY_RUN" = false ] && [ "$submitted" -gt 0 ] && {
        log_info "Verifying outputs..."
        verify_outputs
    }

    log_info "Done."
    echo ""
}

main
