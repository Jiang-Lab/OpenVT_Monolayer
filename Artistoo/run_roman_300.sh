#!/bin/bash
# run_roman_300.sh
# One-off: runs a short sim to 300 cells and produces an 8000x8000 Roman PNG
# (area colored, cool-to-warm, true CPM pixel shapes with 1px borders).
# Does NOT modify the main sweep template — patches a temp copy instead.

set -e

BASE_DIR=$(pwd)
TEMPLATE="monolayer_B0.00_G0.00x1000.js"   # must already have exportRomanPNG added
OUTPUT_DIR="results_roman_300"
TMP_FILE="roman_300_tmp.js"

if [[ ! -f "$TEMPLATE" ]]; then
    echo "ERROR: $TEMPLATE not found in $(pwd)"
    echo "This must be the version with exportRomanPNG already added."
    exit 1
fi

mkdir -p "$OUTPUT_DIR"

echo "Patching template: TARGET_CELLS -> 300, field_size -> [800, 800]"

sed \
    -e 's/const TARGET_CELLS *= *[0-9]*;/const TARGET_CELLS     = 300;/' \
    -e 's/field_size *: *\[[0-9]*, *[0-9]*\]/field_size: [800, 800]/' \
    "$BASE_DIR/$TEMPLATE" > "$BASE_DIR/$TMP_FILE"

echo "Running sim (target: 300 cells, grid: 800x800, output: 8000x8000 PNG)..."
(cd "$OUTPUT_DIR" && node "$BASE_DIR/$TMP_FILE")
exit_code=$?

rm -f "$BASE_DIR/$TMP_FILE"

if [[ $exit_code -eq 0 ]]; then
    echo "Done. Check $OUTPUT_DIR/ for roman_300cells.png"
else
    echo "FAILED (exit $exit_code)"
fi

exit $exit_code
