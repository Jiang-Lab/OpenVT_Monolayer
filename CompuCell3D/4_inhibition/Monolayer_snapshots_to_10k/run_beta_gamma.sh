#!/usr/bin/env bash
set -euo pipefail
# Resolve paths from this checkout, not the caller's working directory.
SCRIPT_DIR=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
OUTPUT_ROOT="${OUTPUT_ROOT:-$SCRIPT_DIR/../output/$(basename "$SCRIPT_DIR")/sweep}"
# An explicit environment setting or a later command-line option takes precedence.
CC3D_BIN="${CC3D_BIN:-$(command -v runScript.command || command -v runScript.sh || printf '%s\n' "$HOME/CompuCell3D/runScript.command")}"
CC3D_PROJECT="${CC3D_PROJECT:-$SCRIPT_DIR/Monolayer.cc3d}"
PYTHON="${PYTHON:-python3}"
REPS=1
PARALLEL_JOBS=1
MAX_CELL_COUNT=10000
MAX_MCS=1000000
SNAPSHOT_MCS=1000
PROGRESS_SECONDS=1

BASE_SEED=2026
MODE=both
QUICK_TEST=false
DRY_RUN=false
# CC3D Table 1, baseline 13.57 x 5T; use the reported four-decimal values.
BETA_VALUES=(0.7034 0.9430 0.9916 1.0109 1.0237)
GAMMA_VALUES=(0.0987 0.4610 0.7599)
BETA_FACTORS=(1.1 2 5 10 20)
GAMMA_FACTORS=(5 10 20)
usage() {
    cat <<'HELP'
Usage: bash run_beta_gamma.sh [options]
  --beta | --gamma | --both   Sweep selection (default: both)
  --reps N                   Replicates per value (default: 1)
  --parallel N               Must be 1 for the single-line display
  --cells N                  Stop at this population (default: 10000)
  --max-mcs N                MCS limit (default: 1000000)
  --snapshot-mcs N           Snapshot interval (default: 1000 MCS)
  --progress-seconds N       Progress update interval (default: 1 second)
  --seed N                   Base seed (default: 2026)
  --project PATH             Path to Monolayer.cc3d
  --cc3d-bin PATH            Path to runScript.command
  --output-root PATH         Parent output folder
  --quick-test               All selected cases, one replicate, 100 MCS
  --dry-run                  Preview without running or writing files
  --help                     Show this help
Runs five beta cases with gamma=0 and three gamma cases with beta=0.
The two NA gamma cases are skipped. These are separate axes, not a grid.
Uses your standard-output MonolayerSteppables.py: metrics every 10 MCS,
CSV snapshots every 1000 MCS plus the final CSV snapshot.
PNG screenshots use the embedded project configuration and -fs 1000
(or --snapshot-mcs). An off-interval final PNG is not forced.
Snapshot settings are applied to each private project copy.
Each run uses a private project copy and independent reproducible seed.
Run folders: project/ (copied model), data/ (CSV), players/ (CC3D and
PNG outputs), logs/ (engine and setup logs).
Capped runs are reported separately from runs reaching the cell target.
HELP
}
fail() { printf 'Error: %s\n' "$*" >&2; exit 1; }
while [[ $# -gt 0 ]]; do
    case "$1" in
        --beta) MODE=beta; shift ;;
        --gamma) MODE=gamma; shift ;;
        --both) MODE=both; shift ;;
        --quick-test) QUICK_TEST=true; shift ;;
        --dry-run) DRY_RUN=true; shift ;;
        --help|-h) usage; exit 0 ;;
        --reps|--parallel|--cells|--max-mcs|--snapshot-mcs|--progress-seconds|--seed|--project|--cc3d-bin|--output-root)
            [[ $# -ge 2 && -n "$2" ]] || fail "Missing value for $1"
            case "$1" in
                --reps) REPS=$2 ;;
                --parallel) PARALLEL_JOBS=$2 ;;
                --cells) MAX_CELL_COUNT=$2 ;;
                --max-mcs) MAX_MCS=$2 ;;
                --snapshot-mcs) SNAPSHOT_MCS=$2 ;;
                --progress-seconds) PROGRESS_SECONDS=$2 ;;
                --seed) BASE_SEED=$2 ;;
                --project) CC3D_PROJECT=$2 ;;
                --cc3d-bin) CC3D_BIN=$2 ;;
                --output-root) OUTPUT_ROOT=$2 ;;
            esac
            shift 2 ;;
        *) fail "Unknown option: $1" ;;
    esac
done
for value in "$REPS" "$PARALLEL_JOBS" "$MAX_CELL_COUNT" "$MAX_MCS" "$SNAPSHOT_MCS" "$PROGRESS_SECONDS" "$BASE_SEED"; do
    [[ "$value" =~ ^[1-9][0-9]*$ && ${#value} -le 9 ]] || fail "Numeric options must be positive integers of at most 9 digits."
done
[[ $((SNAPSHOT_MCS % 10)) -eq 0 ]] || fail "--snapshot-mcs must be a multiple of 10."
[[ $((MAX_MCS % 10)) -eq 0 ]] || fail "--max-mcs must be a multiple of 10 for the data steppable."
[[ "$PARALLEL_JOBS" -eq 1 ]] || fail "Use --parallel 1 for the single-line display."

if [[ "$QUICK_TEST" == true ]]; then
    REPS=1
    MAX_MCS=100
fi
# Keep seed assignment stable between --both and single-axis runs.
BETA_RUNS=$((${#BETA_VALUES[@]} * REPS))
[[ $((BASE_SEED + (${#BETA_VALUES[@]} + ${#GAMMA_VALUES[@]}) * REPS)) -lt 2147483647 ]] || fail "Seed range is too large."
printf 'Mode=%s; reps=%s; parallel=%s; target=%s; max MCS=%s\n' "$MODE" "$REPS" "$PARALLEL_JOBS" "$MAX_CELL_COUNT" "$MAX_MCS"
printf 'Available CC3D Figure 7 cases: beta=%s, gamma=%s\n' "${#BETA_VALUES[@]}" "${#GAMMA_VALUES[@]}"
if [[ "$DRY_RUN" == true ]]; then
    BATCH_DIR="$OUTPUT_ROOT/preview"
else
    command -v "$PYTHON" >/dev/null || fail "Python 3 not found: $PYTHON"
    [[ -f "$CC3D_PROJECT" ]] || fail "Project not found: $CC3D_PROJECT (use --project)"
    [[ -x "$CC3D_BIN" ]] || fail "Runner missing or not executable: $CC3D_BIN"
    # Reject output inside the source project to avoid recursive project copies.
    "$PYTHON" - "$CC3D_PROJECT" "$OUTPUT_ROOT" <<'PY'
from pathlib import Path
import sys
source = Path(sys.argv[1]).resolve().parent
output = Path(sys.argv[2]).resolve()
if output == source or source in output.parents:
    raise SystemExit('Output root must be outside the source project directory.')
PY
    mkdir -p "$OUTPUT_ROOT"
    BATCH_DIR=$(mktemp -d "$OUTPUT_ROOT/snapshots_to_10k_$(date +%Y%m%d_%H%M%S)_XXXXXX")
    BATCH_DIR=$(cd "$BATCH_DIR" && pwd)
    printf 'axis\tmultiplier\tbeta\tgamma\trep\tseed\trun_dir\n' > "$BATCH_DIR/runs.tsv"
fi
prepare_project() {
    "$PYTHON" - "$CC3D_PROJECT" "$1" "$2" "$MAX_MCS" "$SNAPSHOT_MCS" <<'PY'
from pathlib import Path
import shutil
import sys
import xml.etree.ElementTree as ET
source = Path(sys.argv[1]).resolve()
destination = Path(sys.argv[2]).resolve() / 'project'
shutil.copytree(source.parent, destination,
                ignore=shutil.ignore_patterns('__pycache__', '.git', '*.pyc'))
project = destination / source.name
root = ET.parse(project).getroot()
for tag in ('XMLScript', 'PythonScript', 'Resource'):
    for node in root.findall(tag):
        if not node.text:
            continue
        path = (destination / node.text.strip()).resolve()
        if destination not in path.parents or not path.is_file():
            raise SystemExit('Project resources must be files inside the project folder.')
xml_node = root.find('XMLScript')
if xml_node is None or not xml_node.text:
    raise SystemExit('Project requires an XMLScript entry for Monolayer.xml.')
xml_path = destination / xml_node.text.strip()
tree = ET.parse(xml_path)
potts = tree.getroot().find('Potts')
if potts is None:
    raise SystemExit('XML has no Potts section.')
for name, value in [('RandomSeed', sys.argv[3]), ('Steps', str(int(sys.argv[4]) + 1))]:
    node = potts.find(name)
    if node is None:
        node = ET.SubElement(potts, name)
    node.text = value
tree.write(xml_path, encoding='utf-8', xml_declaration=True)
# The current model hardcodes its cadence, so update only this run's copy.
import ast
import re
files = list(destination.rglob('MonolayerSteppables.py'))
if len(files) != 1:
    raise SystemExit('Expected one MonolayerSteppables.py inside the project.')
steppables = files[0]
text = steppables.read_text()
lines = text.splitlines(keepends=True)
changes = []
for name, value in [('SNAPSHOT_EVERY_MCS', sys.argv[5]), ('FINAL_SNAPSHOT', 'True')]:
    matches = []
    for node in ast.parse(text).body:
        targets = node.targets if isinstance(node, ast.Assign) else ([node.target] if isinstance(node, ast.AnnAssign) else [])
        if any(isinstance(t, ast.Name) and t.id == name for t in targets):
            matches.append(node)
    if len(matches) != 1:
        raise SystemExit(f'{steppables}: expected one top-level {name}; found {len(matches)}.')
    node = matches[0]
    changes.append((node.lineno - 1, node.end_lineno, f'{name} = {value}\n'))
for start, end, replacement in sorted(changes, reverse=True):
    lines[start:end] = [replacement]
text = ''.join(lines)
ast.parse(text)
steppables.write_text(text)
print(project)
PY
}
run_simulation() {
    local beta=$1 gamma=$2 rep=$3 seed=$4 run_dir=$5
    local project rc=0
    mkdir -p "$run_dir/players" "$run_dir/data" "$run_dir/logs"
    printf "[beta=%s gamma=%s rep=%s] Preparing project...\n" "$beta" "$gamma" "$rep"
    if ! project=$(prepare_project "$run_dir" "$seed" 2> "$run_dir/logs/setup.log"); then
        printf 'FAILED: project preparation\n' > "$run_dir/status.txt"
        cat "$run_dir/logs/setup.log" >&2
        return 1
    fi
    printf 'RUNNING\n' > "$run_dir/status.txt"
    env BETA="$beta" GAMMA="$gamma" REP="$rep" K_SEED="$seed" \
        K_SWEEP_MODE=0 K_OUTPUT_DIR="$run_dir/data" K_VIS_FIELDS=1 \
        K_CELL_COUNT="$MAX_CELL_COUNT" K_MAX_MCS="$MAX_MCS" \
        K_SNAPSHOT_EVERY_CELLS=0 K_FINAL_SNAPSHOT=1 \
        K_SNAPSHOT_EVERY="$SNAPSHOT_MCS" K_METRIC_EVERY=10 \
        "$PYTHON" - "$CC3D_BIN" "$project" "$run_dir" "$MAX_CELL_COUNT" "$MAX_MCS" "$PROGRESS_SECONDS" <<'MONITOR' || rc=$?
import csv
import math
import subprocess
import sys
import time
from collections import deque
from pathlib import Path
import os

runner, project, run_dir = sys.argv[1:4]
target, cap, interval = map(int, sys.argv[4:])
folder = Path(run_dir)
label = f"beta={os.environ['BETA']} gamma={os.environ['GAMMA']} rep={os.environ['REP']}"
metric = folder / 'data' / 'CC3D_5T_Monolayer_Metric_Data.csv'
history = deque(maxlen=40)
started = time.monotonic()
last_mcs = None
last_update = started

def duration(seconds):
    if seconds is None or not math.isfinite(seconds):
        return 'unknown'
    minutes, sec = divmod(max(0, int(seconds)), 60)
    hours, minutes = divmod(minutes, 60)
    return f'{hours:02d}:{minutes:02d}:{sec:02d}'

def latest():
    try:
        with metric.open('rb') as fh:
            header = fh.readline().decode().strip().split(',')
            offset = fh.tell()
            fh.seek(0, 2)
            start = max(offset, fh.tell() - 65536)
            fh.seek(start)
            if start > offset:
                fh.readline()
            lines = fh.read().splitlines(keepends=True)
        for line in reversed(lines):
            if not line.endswith(b'\n'):
                continue
            row = dict(zip(header, next(csv.reader([line.decode()]))))
            try:
                return int(float(row['MCS'])), int(float(row['N_simulation']))
            except (ValueError, KeyError):
                continue
    except (OSError, UnicodeError, csv.Error):
        pass
    return None

def report(finished=False):
    global last_mcs, last_update
    now = time.monotonic()
    state = latest()
    spinner = "|/-\\"[int(now - started) % 4]
    message = f"{spinner} {label} | Loading CC3D | {duration(now-started)}"
    if state is not None:
        mcs, n = state
        if mcs != last_mcs:
            history.append((now, mcs, n))
            last_mcs, last_update = mcs, now
        remaining = 100 * max(0, target - n) / target
        eta = None
        if len(history) >= 2 and now-last_update <= max(60, 3*interval):
            t0, _, n0 = history[0]
            t1, _, n1 = history[-1]
            if t1 > t0 and n1 > n0:
                eta = max(0, target-n1) * (t1-t0) / (n1-n0)
        if n >= target:
            eta = 0
        message = (f"{spinner} {label} | N={n:,} | {remaining:.1f}% cells left | "
                   f"MCS={mcs:,} | ETA ~{duration(eta)}")
    if finished:
        message = f"{label} | Engine exited | elapsed {duration(now-started)}"
    if sys.stdout.isatty():
        import shutil
        width = shutil.get_terminal_size((120, 24)).columns
        print("\r\033[2K" + message[:max(1, width-1)],
              end="\n" if finished else "", flush=True)
    elif finished:
        print(message, flush=True)

with (folder / 'logs' / 'log.txt').open('w') as log:
    process = subprocess.Popen(['/bin/bash', runner, '-i', project, '-fs', os.environ['K_SNAPSHOT_EVERY'], '-o', str(folder / 'players')], stdout=log, stderr=subprocess.STDOUT)
    try:
        while True:
            report()
            try:
                code = process.wait(timeout=interval)
                break
            except subprocess.TimeoutExpired:
                pass
        report(finished=True)
    except KeyboardInterrupt:
        process.terminate()
        try:
            process.wait(timeout=10)
        except subprocess.TimeoutExpired:
            process.kill()
            process.wait()
        print(flush=True)
        raise SystemExit(130)
sys.exit(code)
MONITOR
    # Verify the outputs written by the current standard-output steppable.
    if "$PYTHON" - "$run_dir" "$rc" "$MAX_CELL_COUNT" "$MAX_MCS" <<'CHECK'
from pathlib import Path
import csv
import sys
folder = Path(sys.argv[1])
rc, target, cap = map(int, sys.argv[2:])
status, message = 'failed', f'Engine exit code: {rc}'
try:
    if rc == 0:
        data = folder / 'data'
        with (data / 'CC3D_5T_Monolayer_Metric_Data.csv').open() as fh:
            rows = list(csv.DictReader(fh))
        last = rows[-1]
        n, mcs = int(float(last['N_simulation'])), int(float(last['MCS']))
        for suffix, pattern in [('Centroid_Data', 'cell_centroids_*.csv'),
                                ('Data', 'cell_data_*.csv')]:
            snapshots = data / f'CC3D_5T_MonolayerGrowth_{target}_{suffix}'
            if not list(snapshots.glob(pattern)) or not (snapshots / 'timing.csv').is_file():
                raise ValueError(f'Missing full snapshots or timing.csv: {snapshots}')
            with (snapshots / 'timing.csv').open() as fh:
                timing = list(csv.DictReader(fh))
            if not timing or int(timing[-1]['MCS']) != mcs:
                raise ValueError('Final snapshot does not match final metric time.')
        status = 'reached_target' if n >= target else ('max_mcs_reached' if mcs >= cap else 'incomplete')
        message = f'N={n}; MCS={mcs}'
except (OSError, ValueError, KeyError, IndexError) as error:
    status, message = 'failed', str(error)
(folder / 'status.txt').write_text(f'{status}: {message}\n')
print(f'{folder}: {status} ({message})')
sys.exit(0 if status in ('reached_target', 'max_mcs_reached') else 1)
CHECK
    then
        return 0
    else
        printf 'Check %s\n' "$run_dir/logs/log.txt" >&2
        return 1
    fi
}
PIDS=()
FAILED=0
wait_batch() {
    local pid
    for pid in "${PIDS[@]}"; do
        if ! wait "$pid"; then FAILED=$((FAILED + 1)); fi
    done
    PIDS=()
}
run_sweep() {
    local axis=$1 offset=$2
    shift 2
    local value beta gamma rep seed run_dir factor index=0
    for value in "$@"; do
        if [[ "$axis" == beta ]]; then factor=${BETA_FACTORS[$index]}; else factor=${GAMMA_FACTORS[$index]}; fi
        beta=0; gamma=0
        if [[ "$axis" == beta ]]; then beta=$value; else gamma=$value; fi
        for ((rep=1; rep<=REPS; rep++)); do
            seed=$((BASE_SEED + offset + index * REPS + rep - 1))
            run_dir="$BATCH_DIR/${axis}_cases/${factor}x/beta_${beta//./p}__gamma_${gamma//./p}/rep_$(printf '%03d' "$rep")"
            if [[ "$DRY_RUN" == true ]]; then
                printf 'PREVIEW: %sx beta=%s gamma=%s rep=%s seed=%s; full snapshots every %s MCS + final\n' "$factor" "$beta" "$gamma" "$rep" "$seed" "$SNAPSHOT_MCS"
                printf '  project=%s; output=%s\n' "$CC3D_PROJECT" "$run_dir"
                continue
            fi
            printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$axis" "$factor" "$beta" "$gamma" "$rep" "$seed" "$run_dir" >> "$BATCH_DIR/runs.tsv"
            run_simulation "$beta" "$gamma" "$rep" "$seed" "$run_dir" &
            PIDS+=("$!")
            if [[ ${#PIDS[@]} -ge "$PARALLEL_JOBS" ]]; then wait_batch; fi
        done
        index=$((index + 1))
    done
}
if [[ "$MODE" != gamma ]]; then run_sweep beta 0 "${BETA_VALUES[@]}"; fi
if [[ "$MODE" != beta ]]; then run_sweep gamma "$BETA_RUNS" "${GAMMA_VALUES[@]}"; fi
if [[ ${#PIDS[@]} -gt 0 ]]; then wait_batch; fi
if [[ "$DRY_RUN" == true ]]; then exit 0; fi
printf 'Outputs: %s\n' "$BATCH_DIR"
"$PYTHON" - "$BATCH_DIR" <<'PY'
from collections import Counter
from pathlib import Path
import csv
import sys
folder = Path(sys.argv[1])
counts = Counter()
with (folder / 'runs.tsv').open() as handle:
    for row in csv.DictReader(handle, delimiter='\t'):
        path = Path(row['run_dir']) / 'status.txt'
        status = path.read_text().split(':', 1)[0].strip() if path.exists() else 'missing'
        counts[status] += 1
for status, count in sorted(counts.items()):
    print(f'{status}: {count}')
PY
[[ "$FAILED" -eq 0 ]]
