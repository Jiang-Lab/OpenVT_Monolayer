#!/usr/bin/env bash

################################################################################
# CompuCell3D Monolayer Parameter Sweep — Gamma (and optionally Beta)
#
#   - Gamma sweep: gamma varies, beta = 0
#   - Beta sweep:  beta varies, gamma = 0
#   - Runs are intended to end when they reach the target cell count (default 10,000).
#     XML <Steps> and K_MAX_MCS are large implementation ceilings, not the
#     intended experimental stopping criterion. No wall-clock limit or stall watchdog.
#     Runs may take hundreds of thousands of MCS and several days.
#
# The only safety left: if CC3D crashes, that run is marked FAILED and the
# sweep continues with the next one.
#
# Run status (rep_XXX/status.txt):
#   SUCCESS  reached the target cell count
#   STOPPED  CC3D exited cleanly without reaching it (XML <Steps> ran out)
#   FAILED   CC3D crashed
#
# Output:
#   <OUTPUT_ROOT>/
#   |- gamma_sweep/beta_0__gamma_0p7/rep_001/ ...
#   |- beta_sweep/beta_0p9__gamma_0/rep_001/ ...
#   |- CC3D_time_to_10k_vs_gamma.csv     (value, time to 10k in MCS and in 5T)
#   |- CC3D_time_to_10k_vs_beta.csv
#   \- CC3D_time_to_10k_all_runs.csv     (one row per replicate)
#
# The CC3D project must use the sweep steppables (they read the K_* variables).
# The checked-in step ceilings are left unchanged; the target population is
# expected to be reached well before them.
#
# Usage:
#   bash run_beta_gamma.sh                            # gamma sweep (default)
#   bash run_beta_gamma.sh --values "0.7 0.75"        # selected gamma values
#   bash run_beta_gamma.sh --beta --reps 3
#   bash run_beta_gamma.sh --gamma --parallel 2
#   bash run_beta_gamma.sh --summary-only
#   bash run_beta_gamma.sh --dry-run
################################################################################

set -eo pipefail
export LC_NUMERIC=C

## ============================================================================
## CONFIGURATION
## ============================================================================

# Resolve paths from this checkout, not the caller's working directory.
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
OUTPUT_ROOT="${OUTPUT_ROOT:-$SCRIPT_DIR/../output/$(basename "$SCRIPT_DIR")/sweep}"
# An explicit environment setting or a later command-line option takes precedence.
CC3D_BIN="${CC3D_BIN:-$(command -v runScript.command || command -v runScript.sh || printf '%s\n' "$HOME/CompuCell3D/runScript.command")}"
CC3D_PROJECT="${CC3D_PROJECT:-$SCRIPT_DIR/Monolayer.cc3d}"

REPS=1
PARALLEL_JOBS=1
RUN_BETA_SWEEP=false
RUN_GAMMA_SWEEP=false
DRY_RUN=false
SUMMARY_ONLY=false
RETRY_FAILED=false
ONLY_VALUES=""

## Termination: cell count only
MAX_CELL_COUNT=10000
TAU_MCS=775                     # one generation = 5T, T = 155 MCS

## Parameter values
GAMMA_VALUES=( 0.7 0.75 0.8 0.85 0.9 0.95 )

BETA_VALUES=(
    0 0.05 0.1 0.15 0.2 0.25 0.3 0.35 0.4 0.45 0.5 0.55 0.6 0.65 0.7 0.7037
    0.7053 0.7108 0.717 0.75 0.8 0.85 0.9 0.9288 0.9349 0.9361 0.937 0.95
    0.96552125 0.9854 0.9867 0.9868 0.9869 0.98939235 0.998522125 0.999292935
    1 1.01 1.01 1.02 1.03 1.031 
)

## Output switches passed to the sweep steppables
export K_SWEEP_MODE=1                # light output
export K_METRIC_EVERY=1000           # metric CSV row every 1000 MCS (+ the final MCS)
export K_SNAPSHOT_EVERY_CELLS=1000   # per-cell snapshot at 1000, 2000, ... cells
export K_SNAPSHOT_EVERY=0            # no time-based snapshots
export K_FINAL_SNAPSHOT=1
export K_MILESTONE_EVERY=1000        # milestones at 1000, 2000, ..., 10000 cells
export K_VIS_FIELDS=0
export K_INHIBITION_EVERY=1          # exact model
export K_MAX_MCS=100000000           # effectively no MCS limit

## ============================================================================
## COLOR CODES / HELPERS
## ============================================================================

RED='\033[0;31m'; GREEN='\033[0;32m'; YELLOW='\033[1;33m'; BLUE='\033[0;34m'
CYAN='\033[0;36m'; MAGENTA='\033[0;35m'; BOLD='\033[1m'; NC='\033[0m'

log_info()  { echo -e "${GREEN}[INFO]${NC}     $*"; }
log_warn()  { echo -e "${YELLOW}[WARN]${NC}     $*"; }
log_error() { echo -e "${RED}[ERROR]${NC}    $*"; }
log_debug() { echo -e "${BLUE}[DEBUG]${NC}    $*"; }
log_param() { echo -e "${CYAN}[PARAM]${NC}    $*"; }
log_sweep() { echo -e "${MAGENTA}[SWEEP]${NC}   $*"; }

# Folder token that keeps the exact value: 0.96552125 -> 0p96552125
tok() { echo "$1" | tr '.' 'p'; }

## ============================================================================
## USAGE
## ============================================================================

usage() {
    cat << 'EOF'

CompuCell3D Monolayer Parameter Sweep - Gamma & Beta

USAGE: run_beta_gamma.sh [OPTIONS]

SWEEP SELECTION:
  --gamma                 Gamma sweep (beta = 0)   [default]
  --beta                  Beta sweep (gamma = 0)
  --both                  Both sweeps
  --values "v1 v2 ..."    Run only these values of the selected sweep(s)

OPTIONS:
  --reps N                Replicates per value (default: 1)
  --parallel N            Parallel jobs (default: 1)
  --cells N               Termination cell count (default: 10000)
  --retry-failed          Re-run everything that is not SUCCESS
  --summary-only          Only rebuild the summary CSVs
  --dry-run               Preview without running CC3D (writes metadata/status)
  --cc3d-bin PATH         Override CC3D runner
  --project PATH          Override CC3D project
  --output-root PATH      Override output directory
  --help                  Show this message

NOTE: the intended endpoint is the target cell count. The XML step limit and
K_MAX_MCS are large placeholder ceilings, not planned time cutoffs. There is
no wall-clock limit. Stop a sweep with Ctrl-C.

EOF
    exit 0
}

## ============================================================================
## ARGUMENT PARSING
## ============================================================================

while [[ $# -gt 0 ]]; do
    case $1 in
        --beta)           RUN_BETA_SWEEP=true;                       shift ;;
        --gamma)          RUN_GAMMA_SWEEP=true;                      shift ;;
        --both)           RUN_BETA_SWEEP=true; RUN_GAMMA_SWEEP=true; shift ;;
        --values)         ONLY_VALUES="$2";                          shift 2 ;;
        --reps)           REPS="$2";                                 shift 2 ;;
        --parallel)       PARALLEL_JOBS="$2";                        shift 2 ;;
        --cells)          MAX_CELL_COUNT="$2";                       shift 2 ;;
        --retry-failed)   RETRY_FAILED=true;                         shift ;;
        --summary-only)   SUMMARY_ONLY=true;                         shift ;;
        --dry-run)        DRY_RUN=true;                              shift ;;
        --cc3d-bin)       CC3D_BIN="$2";                             shift 2 ;;
        --project)        CC3D_PROJECT="$2";                         shift 2 ;;
        --output-root)    OUTPUT_ROOT="$2";                          shift 2 ;;
        --help)           usage ;;
        *)                log_error "Unknown option: $1"; usage ;;
    esac
done

if [ "$RUN_BETA_SWEEP" = false ] && [ "$RUN_GAMMA_SWEEP" = false ]; then
    RUN_GAMMA_SWEEP=true          # gamma sweep is the default
fi

## ============================================================================
## VALIDATION
## ============================================================================

validate_setup() {
    log_info "Validating setup..."
    [ -f "$CC3D_PROJECT" ] || { log_error "CC3D project not found: $CC3D_PROJECT"; return 1; }
    log_debug "OK CC3D project: $CC3D_PROJECT"
    [ -f "$CC3D_BIN" ] && [ -x "$CC3D_BIN" ] || { log_error "CC3D runner missing or not executable: '$CC3D_BIN' (use --cc3d-bin)"; return 1; }
    log_debug "OK CC3D runner: $CC3D_BIN"

    local sim_dir steps
    sim_dir="$(dirname "$CC3D_PROJECT")/Simulation"
    if [ -d "$sim_dir" ]; then
        if ! grep -qs "K_SNAPSHOT_EVERY" "$sim_dir"/*.py; then
            log_warn "  The project's steppables do not read K_SNAPSHOT_EVERY:"
            log_warn "  is the sweep version of the steppables installed?"
        fi
        steps=$(grep -ho '<Steps>[[:space:]]*[0-9]*' "$sim_dir"/*.xml 2>/dev/null | head -1 | tr -dc '0-9' || true)
        if [ -n "$steps" ]; then
            log_debug "OK XML <Steps> = $steps"
            log_debug "  Implementation ceiling; target population is the intended endpoint."
        fi
        if grep -qs '<RandomSeed>' "$sim_dir"/*.xml; then
            log_warn "  XML has a fixed <RandomSeed>: replicates will be identical."
        fi
    fi

    mkdir -p "$OUTPUT_ROOT"
    log_debug "OK Output root: $OUTPUT_ROOT"
}

## ============================================================================
## RUN STATUS HELPERS
## ============================================================================

# Last metric row -> "MCS N" (empty if not available yet)
last_metric() {
    local f="$1/CC3D_5T_Monolayer_Metric_Data.csv"
    [ -f "$f" ] || return 0
    awk -F, 'NR > 1 && $1 ~ /^[0-9]+$/ && NF >= 3 { m = $1; n = int($3) } END { if (m != "") print m, n }' "$f"
}

reached_target() {
    local m="$1/cell_count_milestones.csv"
    [ -f "$m" ] && grep -q "^${MAX_CELL_COUNT}," "$m"
}

## ============================================================================
## SINGLE SIMULATION RUNNER
## ============================================================================

run_simulation() {
    local rep=$1 beta=$2 gamma=$3 rep_dir=$4
    local seed=$(( 5000 + rep ))

    cat > "$rep_dir/metadata.txt" << META
Timestamp:        $(date -u +"%Y-%m-%d %H:%M:%S UTC")
Host:             $(hostname)
Project:          $CC3D_PROJECT
BETA:             $beta
GAMMA:            $gamma
REP:              $rep
K_SEED:           $seed
K_CELL_COUNT:     $MAX_CELL_COUNT
K_MAX_MCS:        $K_MAX_MCS  (no practical limit)
Time units:       generation = 5T = $TAU_MCS MCS
META

    export BETA="$beta"
    export GAMMA="$gamma"
    export REP="$rep"
    export K_SEED="$seed"
    export K_CELL_COUNT="$MAX_CELL_COUNT"
    export K_OUTPUT_DIR="$rep_dir"

    if [ "$DRY_RUN" = true ]; then
        echo "DRY RUN > beta=$beta gamma=$gamma rep=$rep -> $rep_dir"
        echo "DRY_RUN" > "$rep_dir/status.txt"
        return 0
    fi

    local start_time exit_code=0
    start_time=$(date +%s)

    "$CC3D_BIN" -i "$CC3D_PROJECT" -o "$rep_dir" > "$rep_dir/sim.log" 2>&1 || exit_code=$?

    local elapsed=$(( $(date +%s) - start_time ))
    local tstr="$(( elapsed / 3600 ))h$(( (elapsed % 3600) / 60 ))m"
    local line last_mcs last_cells status
    line=$(last_metric "$rep_dir" || true)
    last_mcs=${line% *}
    last_cells=${line#* }

    if reached_target "$rep_dir"; then
        status="SUCCESS"
    elif [ "$exit_code" -ne 0 ]; then
        status="FAILED"
    else
        status="STOPPED"      # clean exit without the target: XML <Steps> ran out
    fi

    echo "$status  exit_code=$exit_code  elapsed=$tstr  last_MCS=${last_mcs:-NA}  last_N=${last_cells:-NA}" \
        > "$rep_dir/status.txt"

    if [ "$status" = "SUCCESS" ]; then
        log_param "OK beta=$beta gamma=$gamma rep $rep: SUCCESS at MCS ${last_mcs:-?} ($tstr)"
    else
        log_warn  "XX beta=$beta gamma=$gamma rep $rep: $status (N=${last_cells:-?} at MCS ${last_mcs:-?}, $tstr) - continuing"
        tail -n 5 "$rep_dir/sim.log" 2>/dev/null | sed 's/^/           | /'
    fi

    [ -d "$rep_dir/CC3Dworkspace" ] && rm -rf "$rep_dir/CC3Dworkspace"
    return 0        # never propagate a failure: the sweep must continue
}

## ============================================================================
## PARALLEL SLOT THROTTLE
## ============================================================================

wait_for_slot() {
    while true; do
        local running
        running=$(jobs -r -p 2>/dev/null | wc -l | tr -d ' ')
        (( running < PARALLEL_JOBS )) && break
        sleep 5
    done
}

## ============================================================================
## SWEEP
## ============================================================================

value_selected() {
    local v=$1 x
    [ -z "$ONLY_VALUES" ] && return 0
    for x in $ONLY_VALUES; do [ "$x" = "$v" ] && return 0; done
    return 1
}

run_parameter_sweep() {
    local sweep_type=$1
    shift
    local param_values=("$@")
    local sweep_dir="$OUTPUT_ROOT/${sweep_type}_sweep"
    mkdir -p "$sweep_dir"

    log_sweep "$(echo "$sweep_type" | tr 'a-z' 'A-Z') sweep: ${#param_values[@]} values x $REPS reps -> $sweep_dir"
    echo ""

    local v beta gamma param_dir rep rep_dir status
    for v in "${param_values[@]}"; do
        value_selected "$v" || continue

        if [ "$sweep_type" = "beta" ]; then beta=$v; gamma=0; else beta=0; gamma=$v; fi
        param_dir="$sweep_dir/beta_$(tok "$beta")__gamma_$(tok "$gamma")"
        mkdir -p "$param_dir"
        log_info "beta=$beta gamma=$gamma"

        for rep in $(seq 1 "$REPS"); do
            rep_dir="$param_dir/rep_$(printf '%03d' "$rep")"
            mkdir -p "$rep_dir"

            # Resume: skip finished runs (only SUCCESS is kept with --retry-failed)
            status=$(cat "$rep_dir/status.txt" 2>/dev/null || echo "")
            status=${status%% *}
            if [ -n "$status" ] && [ "$status" != "DRY_RUN" ]; then
                if [ "$status" = "SUCCESS" ] || [ "$RETRY_FAILED" = false ]; then
                    continue
                fi
            fi

            if [ "$PARALLEL_JOBS" -gt 1 ]; then
                wait_for_slot
                run_simulation "$rep" "$beta" "$gamma" "$rep_dir" &
            else
                run_simulation "$rep" "$beta" "$gamma" "$rep_dir" || true
            fi
        done
    done

    if [ "$PARALLEL_JOBS" -gt 1 ]; then
        log_info "Waiting for running jobs..."
        wait || true
    fi
    echo ""
}

## ============================================================================
## SUMMARY CSVs (time to 10k cells)
## ============================================================================

write_summary() {
    if ! command -v python3 > /dev/null 2>&1; then
        log_warn "python3 not found: summary CSVs not written"
        return 0
    fi
    python3 - "$OUTPUT_ROOT" "$MAX_CELL_COUNT" "$TAU_MCS" << 'PYEOF' || log_warn "summary failed"
import csv, re, sys
from pathlib import Path
from statistics import mean, stdev

root, target, tau = Path(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
all_rows = []

def time_to_target(rep_dir):
    m = rep_dir / "cell_count_milestones.csv"
    if m.is_file():
        for r in csv.reader(open(m)):
            if r and r[0] == str(target):
                return int(float(r[1]))
    f = rep_dir / "CC3D_5T_Monolayer_Metric_Data.csv"
    if f.is_file():
        for r in csv.DictReader(open(f)):
            try:
                if float(r["N_simulation"]) >= target:
                    return int(float(r["MCS"]))
            except (KeyError, ValueError):
                pass
    return None

for sweep in ("beta", "gamma"):
    sdir = root / f"{sweep}_sweep"
    if not sdir.is_dir():
        continue
    out_rows = []
    for pdir in sdir.iterdir():
        mt = re.fullmatch(r"beta_(.+)__gamma_(.+)", pdir.name)
        if not pdir.is_dir() or not mt:
            continue
        beta, gamma = (s.replace("p", ".") for s in mt.groups())
        value = beta if sweep == "beta" else gamma
        times, statuses = [], []
        for rdir in sorted(pdir.glob("rep_*")):
            st = (rdir / "status.txt").read_text().split()[0] if (rdir / "status.txt").is_file() else "NOT_RUN"
            t = time_to_target(rdir) if st == "SUCCESS" else None
            statuses.append(st)
            if t is not None:
                times.append(t)
            all_rows.append([sweep, beta, gamma, rdir.name, st,
                             t if t is not None else "NA",
                             f"{t / tau:.2f}" if t is not None else "NA"])
        if times:
            m_mcs = mean(times)
            sd = f"{stdev(times) / tau:.2f}" if len(times) > 1 else "NA"
            out_rows.append([value, f"{m_mcs:.0f}", f"{m_mcs / tau:.2f}", sd,
                             len(times), len(statuses), ";".join(statuses)])
        else:
            out_rows.append([value, "NA", "NA", "NA", 0, len(statuses), ";".join(statuses)])
    out_rows.sort(key=lambda r: float(r[0]))
    out = root / f"CC3D_time_to_10k_vs_{sweep}.csv"
    with open(out, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow([sweep, "Time to 10k (MCS)", "Time to 10k (5T)", "SD (5T)",
                    "n_success", "n_runs", "statuses"])
        w.writerows(out_rows)
    ok = sum(1 for r in out_rows if r[1] != "NA")
    print(f"  {out.name}: {ok}/{len(out_rows)} values reached {target} cells")

if all_rows:
    with open(root / "CC3D_time_to_10k_all_runs.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["sweep", "beta", "gamma", "rep", "status", "Time to 10k (MCS)", "Time to 10k (5T)"])
        w.writerows(all_rows)
PYEOF
}

## ============================================================================
## MAIN
## ============================================================================

main() {
    echo ""
    echo -e "${BOLD}=== CompuCell3D Parameter Sweep - Gamma & Beta ===${NC}"
    echo ""

    if [ "$SUMMARY_ONLY" = true ]; then
        write_summary
        exit 0
    fi

    validate_setup || exit 1

    echo ""
    log_info "Configuration"
    log_info "  CC3D project:   $CC3D_PROJECT"
    log_info "  Output root:    $OUTPUT_ROOT"
    log_info "  Termination:    $MAX_CELL_COUNT cells (population target; large placeholder step ceilings)"
    log_info "  Replicates:     $REPS per value, $PARALLEL_JOBS parallel"
    [ "$RUN_GAMMA_SWEEP" = true ] && log_info "  Gamma values:   ${GAMMA_VALUES[*]}"
    [ "$RUN_BETA_SWEEP" = true ]  && log_info "  Beta sweep:     ${#BETA_VALUES[@]} values (gamma = 0)"
    [ -n "$ONLY_VALUES" ]         && log_info "  Only values:    $ONLY_VALUES"
    [ "$DRY_RUN" = true ]         && log_warn "  DRY RUN - commands not executed"
    echo ""

    local START_TIME
    START_TIME=$(date +%s)

    [ "$RUN_GAMMA_SWEEP" = true ] && run_parameter_sweep "gamma" "${GAMMA_VALUES[@]}"
    [ "$RUN_BETA_SWEEP" = true ]  && run_parameter_sweep "beta"  "${BETA_VALUES[@]}"

    local elapsed=$(( $(date +%s) - START_TIME ))
    echo ""
    echo -e "${BOLD}=== Parameter Sweep Complete ===${NC}"
    log_info "Total time: $(( elapsed / 3600 ))h $(( (elapsed % 3600) / 60 ))m $(( elapsed % 60 ))s"

    if [ "$DRY_RUN" = false ]; then
        echo ""
        log_info "Run status counts:"
        find "$OUTPUT_ROOT" -name status.txt -path "*_sweep/*" -exec head -c 8 {} \; -exec echo \; 2>/dev/null \
            | awk '{print $1}' | sort | uniq -c | sed 's/^/           /'
        echo ""
        log_info "Writing summary CSVs..."
        write_summary
    fi

    log_info "Done."
    echo ""
}

main
