#!/usr/bin/env bash
# Builds the four programs and runs them end to end on a tiny synthetic data set.
# Requires g++, make and python3. nucount_map needs at least 7 hardware threads
# (see "Known issues" in README.md).
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
make -C "$ROOT"
WORK="$(mktemp -d)"
python3 "$ROOT/tests/make_synthetic.py" "$WORK"
cd "$WORK"
"$ROOT/extract_reference" references all_reference_genome_lengths.csv
"$ROOT/nucount_map" sample.fastq references
MAP="allReferences_withRC_exactmatchMaxDist3_sample.csv"
"$ROOT/analyze_coverage" "$MAP" all_reference_genome_lengths.csv
"$ROOT/evaluate_assignments" "${MAP%.csv}_weighted.csv"
echo "Smoke test finished. Outputs in: $WORK"
ls -1 "$WORK"
