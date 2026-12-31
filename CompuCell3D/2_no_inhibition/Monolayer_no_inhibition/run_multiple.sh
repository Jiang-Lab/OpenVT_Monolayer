#!/usr/bin/env bash

################################################################################
# CompuCell3D Monolayer Growth Simulation Runner — Stochastic + Deterministic
#
# Runs N replicates of each mode. The mode is decided by WHICH CC3D PROJECT
# is run (no STOCHASTIC flag any more):
#   stochastic    -> the supplied stochastic project
#                    (division when targetVolume >= X*A00, X ~ N(2, 0.4))
#   deterministic -> the supplied deterministic project
#                    (division when targetVolume >= 2*A00)
#
# Output directory structure (Python writes directly into each rep folder):
#   <OUTPUT_ROOT>/
#   ├── stochastic/
#   │   ├── beta_0p00__gamma_0p00__rep_001__stochastic/
#   │   │   ├── metadata.txt
#   │   │   ├── status.txt
#   │   │   ├── sim.log
#   │   │   ├── CC3D_5T_Monolayer_Metric_Data.csv
#   │   │   ├── CC3D_5T_Monolayer_FinalNeighborHist.csv
#   │   │   ├── cell_count_milestones.csv        (cell_count, MCS, time, generation)
#   │   │   ├── CC3D_5T_MonolayerGrowth_1000_Centroid_Data/
#   │   │   │   ├── cell_centroids_<i>.csv
#   │   │   │   └── timing.csv                   (index, MCS, t, t_T)
#   │   │   └── CC3D_5T_MonolayerGrowth_1000_Data/
#   │   │       ├── cell_data_no_inhibition_<i>.csv
#   │   │       └── timing.csv                   (index, MCS, t, t_T)
#   │   └── ...rep_100__stochastic/
#   └── deterministic/
#       ├── beta_0p00__gamma_0p00__rep_001__deterministic/
#       └── ...rep_100__deterministic/
#
# Time columns:  T = 155 MCS,  tau = 5T = 775 MCS (one cell-cycle generation)
#   t   = MCS / tau  -> generations, ~[0, 10] to reach ~1000 cells
#   t_T = MCS / T
#
# Environment variables exported to the Python steppables:
#   BETA, GAMMA, REP, K_SEED, K_MAX_MCS, K_CELL_COUNT, K_OUTPUT_DIR
#
# Usage:
#   bash run_multiple.sh                    # 100 stoch + 100 det (default)
#   bash run_multiple.sh --reps 10          # 10 of each
#   bash run_multiple.sh --stochastic-only
#   bash run_multiple.sh --deterministic-only
#   bash run_multiple.sh --parallel 4       # 4 parallel jobs
#   bash run_multiple.sh --dry-run
#   bash run_multiple.sh --verify
################################################################################

set -eo pipefail
export LC_NUMERIC=C   # make printf use '.' as decimal separator

## ============================================================================
## CONFIGURATION
## ============================================================================

# Resolve paths from this checkout, not the caller's working directory.
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
OUTPUT_ROOT="${OUTPUT_ROOT:-$SCRIPT_DIR/../output/$(basename "$SCRIPT_DIR")/batch}"
# An explicit environment setting or a later command-line option takes precedence.
CC3D_BIN="${CC3D_BIN:-$(command -v runScript.command || command -v runScript.sh || printf '%s\n' "$HOME/CompuCell3D/runScript.command")}"

# The original paired projects are not included in this checkout.
# Require the matching projects rather than silently changing division modes.
PROJECT_STOCHASTIC="${PROJECT_STOCHASTIC:-}"
PROJECT_DETERMINISTIC="${PROJECT_DETERMINISTIC:-}"

REPS=100
PARALLEL_JOBS=10
RUN_STOCHASTIC=true
RUN_DETERMINISTIC=true
QUICK_TEST=false
DRY_RUN=false
VERIFY_ONLY=false

## Simulation parameters
BETA=0.0
GAMMA=0.0
MAX_MCS=100000
CELL_COUNT=1000          # stop when N >= this (K_CELL_COUNT)

## Time scales (must match the Python steppables)
T_MCS=155                # T
TAU_MCS=775              # tau = 5T = one generation

## ============================================================================
## COLOR CODES
## ============================================================================

RED='\033[0;31m'
GREEN='\033[0;32m'
YELLOW='\033[1;33m'
BLUE='\033[0;34m'
CYAN='\033[0;36m'
MAGENTA='\033[0;35m'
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
log_mode()     { echo -e "${MAGENTA}[MODE]${NC}    $*"; }

# Same formatting as Python's _fmt_token: 0.0 -> 0p00, 0.25 -> 0p25
fmt_token() { printf '%.2f' "$1" | tr '.' 'p'; }

# Safe counter increment (plain (( x++ )) returns 1 when x is 0 and kills set -e)
inc() { eval "$1=\$(( $1 + 1 ))"; }

project_for_mode() {
    case "$1" in
        stochastic)    echo "$PROJECT_STOCHASTIC" ;;
        deterministic) echo "$PROJECT_DETERMINISTIC" ;;
        *)             return 1 ;;
    esac
}

## ============================================================================
## USAGE
## ============================================================================

usage() {
    cat << 'EOF'

╔════════════════════════════════════════════════════════════════════════════╗
║  CompuCell3D Monolayer Runner — Stochastic + Deterministic Multi-Replicate ║
╚════════════════════════════════════════════════════════════════════════════╝

USAGE: run_multiple.sh [OPTIONS]

OPTIONS:
  --reps N                      Replicates per mode (default: 100)
  --parallel N                  Parallel jobs (default: 10; 1 = sequential)
  --max-mcs N                   Hard MCS limit, K_MAX_MCS (default: 100000)
  --cell-count N                Stop at N cells, K_CELL_COUNT (default: 1000)
  --beta FLOAT                  Beta threshold (default: 0.0)
  --gamma FLOAT                 Gamma threshold (default: 0.0)
  --stochastic-only             Run only stochastic (skip deterministic)
  --deterministic-only          Run only deterministic (skip stochastic)
  --quick-test                  Single replicate per mode for validation
  --dry-run                     Preview without running CC3D (writes metadata/status)
  --verify                      Check output files from previous run
  --cc3d-bin PATH               Override CC3D runner path
  --stochastic-project PATH     Required for stochastic mode (or PROJECT_STOCHASTIC)
  --deterministic-project PATH  Required for deterministic mode (or PROJECT_DETERMINISTIC)
  --output-root PATH            Override output directory
  --help                        Show this message

EXAMPLES (set PROJECT_STOCHASTIC and PROJECT_DETERMINISTIC first,
or supply the matching project flags for each selected mode):

  bash run_multiple.sh                      # 100 stoch + 100 det
  bash run_multiple.sh --reps 10            # 10 of each
  bash run_multiple.sh --reps 50 --parallel 4
  bash run_multiple.sh --stochastic-only
  bash run_multiple.sh --quick-test         # 1 of each
  bash run_multiple.sh --dry-run            # Preview
  bash run_multiple.sh --verify             # Check outputs

TIME SCALES:
  T = 155 MCS, tau = 5T = 775 MCS (one generation).
  timing.csv columns: index, MCS, t (= MCS/tau, generations), t_T (= MCS/T)

EOF
    exit 0
}

## ============================================================================
## ARGUMENT PARSING
## ============================================================================

while [[ $# -gt 0 ]]; do
    case $1 in
        --reps)                    REPS="$2";                         shift 2 ;;
        --parallel)                PARALLEL_JOBS="$2";                shift 2 ;;
        --max-mcs)                 MAX_MCS="$2";                      shift 2 ;;
        --cell-count)              CELL_COUNT="$2";                   shift 2 ;;
        --beta)                    BETA="$2";                         shift 2 ;;
        --gamma)                   GAMMA="$2";                        shift 2 ;;
        --stochastic-only)         RUN_DETERMINISTIC=false;           shift ;;
        --deterministic-only)      RUN_STOCHASTIC=false;              shift ;;
        --quick-test)              QUICK_TEST=true; REPS=1;           shift ;;
        --dry-run)                 DRY_RUN=true;                      shift ;;
        --verify)                  VERIFY_ONLY=true;                  shift ;;
        --cc3d-bin)                CC3D_BIN="$2";                     shift 2 ;;
        --stochastic-project)      PROJECT_STOCHASTIC="$2";           shift 2 ;;
        --deterministic-project)   PROJECT_DETERMINISTIC="$2";        shift 2 ;;
        --output-root)             OUTPUT_ROOT="$2";                  shift 2 ;;
        --help)                    usage ;;
        *)
            log_error "Unknown option: $1"
            usage ;;
    esac
done

BETA_TOK=$(fmt_token "$BETA")
GAMMA_TOK=$(fmt_token "$GAMMA")

## ============================================================================
## VALIDATION
## ============================================================================

# Warn about XML settings that silently break a batch
check_project_xml() {
    local project=$1
    local sim_dir
    sim_dir="$(dirname "$project")/Simulation"
    [ -d "$sim_dir" ] || { log_warn "  No Simulation/ folder next to $project (skipping XML checks)"; return 0; }

    local steps
    steps=$(grep -ho '<Steps>[[:space:]]*[0-9]*' "$sim_dir"/*.xml 2>/dev/null | head -1 | tr -dc '0-9' || true)
    if [ -n "$steps" ] && [ "$steps" -lt "$MAX_MCS" ]; then
        log_warn "  XML <Steps>=$steps < K_MAX_MCS=$MAX_MCS: runs end at $steps MCS"
        log_warn "  (the colony may not reach $CELL_COUNT cells)."
    fi

    if grep -qs '<RandomSeed>' "$sim_dir"/*.xml; then
        log_warn "  XML contains a fixed <RandomSeed>: every replicate of this mode"
        log_warn "  will have IDENTICAL CPM noise. Remove it for independent replicates."
    fi
}

validate_setup() {
    log_info "Validating setup..."

    if [ ! -f "$CC3D_BIN" ] || [ ! -x "$CC3D_BIN" ]; then
        log_error "CC3D runner missing or not executable: '$CC3D_BIN' (use --cc3d-bin)"
        return 1
    fi
    log_debug "✓ CC3D runner: $CC3D_BIN"

    if [ "$RUN_STOCHASTIC" = true ]; then
        [ -f "$PROJECT_STOCHASTIC" ] || { log_error "Stochastic project not found: $PROJECT_STOCHASTIC (set --stochastic-project)"; return 1; }
        log_debug "✓ Stochastic project:    $PROJECT_STOCHASTIC"
        check_project_xml "$PROJECT_STOCHASTIC"
    fi

    if [ "$RUN_DETERMINISTIC" = true ]; then
        [ -f "$PROJECT_DETERMINISTIC" ] || { log_error "Deterministic project not found: $PROJECT_DETERMINISTIC (set --deterministic-project)"; return 1; }
        log_debug "✓ Deterministic project: $PROJECT_DETERMINISTIC"
        check_project_xml "$PROJECT_DETERMINISTIC"
    fi

    mkdir -p "$OUTPUT_ROOT"
    log_debug "✓ Output root: $OUTPUT_ROOT"

    return 0
}

## ============================================================================
## METADATA
## ============================================================================

write_metadata() {
    local rep_dir=$1
    local rep=$2
    local mode=$3      # "stochastic" or "deterministic"
    local seed=$4
    local project=$5

    local division_rule
    if [ "$mode" = "stochastic" ]; then
        division_rule="targetVolume >= X*A00, X ~ truncated Normal(2.0, 0.4), redrawn per cell"
    else
        division_rule="targetVolume >= 2*A00"
    fi

    cat > "$rep_dir/metadata.txt" << METADATA
================================================================================
MONOLAYER GROWTH SIMULATION METADATA
================================================================================
Timestamp:             $(date -u +"%Y-%m-%d %H:%M:%S UTC")
Hostname:              $(hostname)

MODE:                  $mode
DIVISION RULE:         $division_rule
REPLICATE:             Rep $rep / $REPS
SEED (NumPy):          $seed

TIME SCALES:
  T:                   $T_MCS MCS
  tau (= 5T):          $TAU_MCS MCS  (one generation)
  timing.csv:          index, MCS, t = MCS/tau, t_T = MCS/T

ENVIRONMENT VARIABLES:
  BETA:                $BETA
  GAMMA:               $GAMMA
  REP:                 $rep
  K_SEED:              $seed
  K_MAX_MCS:           $MAX_MCS
  K_CELL_COUNT:        $CELL_COUNT
  K_OUTPUT_DIR:        $rep_dir

PATHS:
  CC3D Project:        $project
  Rep Directory:       $rep_dir
  Mode Directory:      $OUTPUT_ROOT/$mode

================================================================================
METADATA
}

## ============================================================================
## SINGLE SIMULATION RUNNER
## ============================================================================

run_simulation() {
    local rep=$1              # Replicate number
    local mode=$2             # "stochastic" or "deterministic"
    local rep_dir=$3          # Rep directory
    local seed=$4             # NumPy seed
    local project=$5          # .cc3d project for this mode

    write_metadata "$rep_dir" "$rep" "$mode" "$seed" "$project"

    # Export environment variables (read by Python steppables)
    export BETA="$BETA"
    export GAMMA="$GAMMA"
    export REP="$rep"
    export K_SEED="$seed"
    export K_MAX_MCS="$MAX_MCS"
    export K_CELL_COUNT="$CELL_COUNT"
    export K_OUTPUT_DIR="$rep_dir"
    unset STOCHASTIC          # no longer used: the project decides the mode

    # Dry run
    if [ "$DRY_RUN" = true ]; then
        echo ""
        echo "DRY RUN ▶  $mode rep $rep"
        echo "  rep_dir:  $rep_dir"
        echo "  seed:     $seed"
        echo "  env:      BETA=$BETA GAMMA=$GAMMA REP=$rep K_SEED=$seed K_MAX_MCS=$MAX_MCS K_CELL_COUNT=$CELL_COUNT"
        echo "  cmd:      $CC3D_BIN -i $project -o $rep_dir"
        echo "DRY_RUN" > "$rep_dir/status.txt"
        return 0
    fi

    # Execute CC3D (capture the exit code without tripping set -e)
    local start_time
    start_time=$(date +%s)
    local exit_code=0

    "$CC3D_BIN" \
        -i "$project" \
        -o "$rep_dir" \
        > "$rep_dir/sim.log" 2>&1 || exit_code=$?

    local elapsed=$(( $(date +%s) - start_time ))
    local mins=$(( elapsed / 60 ))
    local secs=$(( elapsed % 60 ))

    if [ $exit_code -eq 0 ]; then
        echo "SUCCESS  elapsed=${mins}m${secs}s" > "$rep_dir/status.txt"
        log_rep "✓ $mode rep $rep completed (${mins}m${secs}s)"
    else
        echo "FAILED  exit_code=$exit_code" > "$rep_dir/status.txt"
        log_error "✗ $mode rep $rep FAILED (exit code: $exit_code)"
        log_error "  See: $rep_dir/sim.log"
        return 1
    fi

    # Cleanup workspace
    if [ -d "$rep_dir/CC3Dworkspace" ]; then
        rm -rf "$rep_dir/CC3Dworkspace"
    fi

    return 0
}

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
    local dry_run_skipped=0
    local not_reached=0

    for mode_dir in "$OUTPUT_ROOT"/stochastic "$OUTPUT_ROOT"/deterministic; do
        [ ! -d "$mode_dir" ] && continue

        local mode_name
        mode_name=$(basename "$mode_dir")
        log_mode "Checking $mode_name replicates..."

        while IFS= read -r -d '' rep_dir; do
            [ -d "$rep_dir" ] || continue
            inc total

            # Check status
            local status=""
            [ -f "$rep_dir/status.txt" ] && status=$(cat "$rep_dir/status.txt" 2>/dev/null || echo "")

            if [ "$status" = "DRY_RUN" ]; then
                inc dry_run_skipped
                continue
            fi

            if [[ "$status" != SUCCESS* ]]; then
                inc failed
                log_warn "FAILED: $rep_dir"
                continue
            fi

            # Check required files
            local check_ok=true
            local f
            for f in \
                "metadata.txt" \
                "status.txt" \
                "sim.log" \
                "CC3D_5T_Monolayer_Metric_Data.csv" \
                "CC3D_5T_Monolayer_FinalNeighborHist.csv" \
                "cell_count_milestones.csv" \
                "CC3D_5T_MonolayerGrowth_${CELL_COUNT}_Centroid_Data/timing.csv" \
                "CC3D_5T_MonolayerGrowth_${CELL_COUNT}_Data/timing.csv"
            do
                if [ ! -f "$rep_dir/$f" ]; then
                    log_warn "  MISSING in $(basename "$rep_dir"): $f"
                    check_ok=false
                    inc missing
                fi
            done

            # Did the colony reach the target cell count? (milestones are logged at 1000 and 10000)
            if { [ "$CELL_COUNT" = "1000" ] || [ "$CELL_COUNT" = "10000" ]; } && \
               [ -f "$rep_dir/cell_count_milestones.csv" ] && \
               ! grep -q "^${CELL_COUNT}," "$rep_dir/cell_count_milestones.csv"; then
                log_warn "  $(basename "$rep_dir"): never reached $CELL_COUNT cells (hit K_MAX_MCS or XML <Steps>?)"
                inc not_reached
            fi

            if [ "$check_ok" = true ]; then
                inc ok
            fi

        done < <(find "$mode_dir" -mindepth 1 -maxdepth 1 -type d -name "beta_*" -print0 2>/dev/null)
    done

    echo ""
    log_info "Verification complete:"
    log_info "  Total:              $total"
    log_info "  Complete:           $ok"
    log_info "  Failed:             $failed"
    log_info "  Dry-run (skip):     $dry_run_skipped"
    log_info "  Missing files:      $missing"
    log_info "  Did not reach N:    $not_reached"
    echo ""
}

## ============================================================================
## MAIN
## ============================================================================

main() {
    echo ""
    echo -e "${BOLD}╔════════════════════════════════════════════════════════════════╗${NC}"
    echo -e "${BOLD}║     CompuCell3D Monolayer Runner — Stochastic + Deterministic  ║${NC}"
    echo -e "${BOLD}╚════════════════════════════════════════════════════════════════╝${NC}"
    echo ""

    if [ "$VERIFY_ONLY" = true ]; then
        verify_outputs
        exit 0
    fi

    validate_setup || exit 1

    echo ""
    log_info "Configuration"
    log_info "  CC3D runner:       $CC3D_BIN"
    [ "$RUN_STOCHASTIC" = true ]    && log_info "  Stochastic proj:   $PROJECT_STOCHASTIC"
    [ "$RUN_DETERMINISTIC" = true ] && log_info "  Deterministic proj: $PROJECT_DETERMINISTIC"
    log_info "  Output root:       $OUTPUT_ROOT"
    log_info "  Replicates:        $REPS per mode"
    log_info "  Parallel jobs:     $PARALLEL_JOBS"
    log_info "  Beta:              $BETA"
    log_info "  Gamma:             $GAMMA"
    log_info "  Max MCS:           $MAX_MCS"
    log_info "  Stop at N:         $CELL_COUNT cells"
    log_info "  Time scales:       T = $T_MCS MCS, tau = 5T = $TAU_MCS MCS"
    [ "$QUICK_TEST" = true ] && log_warn "  ⚠ QUICK TEST — 1 replicate per mode"
    [ "$DRY_RUN" = true ] && log_warn "  ⚠ DRY RUN — commands not executed"
    echo ""

    # Build job list: "rep|mode|rep_dir|seed|project"
    declare -a JOBS=()
    local mode
    for mode in stochastic deterministic; do
        if [ "$mode" = "stochastic" ] && [ "$RUN_STOCHASTIC" != true ]; then continue; fi
        if [ "$mode" = "deterministic" ] && [ "$RUN_DETERMINISTIC" != true ]; then continue; fi

        local project
        project=$(project_for_mode "$mode")
        local seed_base=1000
        [ "$mode" = "deterministic" ] && seed_base=2000

        log_mode "Building $mode job queue ($REPS replicates)..."
        local mode_dir="$OUTPUT_ROOT/$mode"
        mkdir -p "$mode_dir"

        local rep
        for rep in $(seq 1 "$REPS"); do
            local rep_fmt
            rep_fmt=$(printf '%03d' "$rep")
            # Same name as the Python RUN_TAG
            local rep_dir="$mode_dir/beta_${BETA_TOK}__gamma_${GAMMA_TOK}__rep_${rep_fmt}__${mode}"
            local seed=$(( seed_base + rep ))
            JOBS+=("${rep}|${mode}|${rep_dir}|${seed}|${project}")
        done
    done

    echo ""
    log_info "Queued ${#JOBS[@]} total jobs"
    echo ""

    # Execute jobs
    local START_TIME
    START_TIME=$(date +%s)
    local submitted=0
    local skipped=0
    local total_queued=${#JOBS[@]}

    local job rep rep_dir seed project
    for job in "${JOBS[@]}"; do
        IFS='|' read -r rep mode rep_dir seed project <<< "$job"

        # Skip if already completed
        if [ -f "$rep_dir/status.txt" ]; then
            local status
            status=$(cat "$rep_dir/status.txt" 2>/dev/null || echo "")
            if [[ "$status" == SUCCESS* ]]; then
                inc skipped
                continue
            fi
        fi

        local done_count=$(( submitted + skipped ))
        local pct=0
        if [ "$total_queued" -gt 0 ]; then
            pct=$(( 100 * done_count / total_queued ))
        fi

        log_rep "[$done_count/$total_queued ${pct}%] $mode rep $rep"

        mkdir -p "$rep_dir"

        if [ "$PARALLEL_JOBS" -gt 1 ]; then
            wait_for_slot
            run_simulation "$rep" "$mode" "$rep_dir" "$seed" "$project" &
        else
            run_simulation "$rep" "$mode" "$rep_dir" "$seed" "$project" || true
        fi

        inc submitted
    done

    if [ "$PARALLEL_JOBS" -gt 1 ]; then
        log_info ""
        log_info "Waiting for parallel jobs..."
        wait || true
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
    echo -e "${BOLD}║                 ✅ Batch Complete                              ║${NC}"
    echo -e "${BOLD}╚════════════════════════════════════════════════════════════════╝${NC}"
    echo ""
    log_info "Total time:   ${hours}h ${mins}m ${secs}s"
    log_info "Submitted:    $submitted"
    log_info "Skipped:      $skipped  (already completed)"
    log_info "Output root:  $OUTPUT_ROOT"
    echo ""
    log_info "Output structure:"
    log_info "  $OUTPUT_ROOT/"
    log_info "  ├── stochastic/"
    log_info "  │   ├── beta_${BETA_TOK}__gamma_${GAMMA_TOK}__rep_001__stochastic/"
    log_info "  │   │   ├── metadata.txt, status.txt, sim.log"
    log_info "  │   │   ├── CC3D_5T_Monolayer_Metric_Data.csv"
    log_info "  │   │   ├── cell_count_milestones.csv"
    log_info "  │   │   ├── CC3D_5T_MonolayerGrowth_${CELL_COUNT}_Centroid_Data/ (+ timing.csv)"
    log_info "  │   │   └── CC3D_5T_MonolayerGrowth_${CELL_COUNT}_Data/          (+ timing.csv)"
    log_info "  │   └── ...rep_$(printf '%03d' "$REPS")__stochastic/"
    log_info "  └── deterministic/"
    log_info "      ├── beta_${BETA_TOK}__gamma_${GAMMA_TOK}__rep_001__deterministic/"
    log_info "      └── ...rep_$(printf '%03d' "$REPS")__deterministic/"
    echo ""

    if [ "$DRY_RUN" = false ] && [ "$submitted" -gt 0 ]; then
        log_info "Verifying outputs..."
        verify_outputs
    fi

    log_info "Done."
    echo ""
}

main
