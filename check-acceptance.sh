#!/bin/sh
set -eu
bin="${1:-build}/comfort_plate"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT
"$bin" solve fixtures/demo.plate "$scratch/result.plate-result" > "$scratch/solve.txt"
cat "$scratch/solve.txt"
"$bin" verify "$scratch/result.plate-result"
"$bin" study fixtures/demo.plate 8 16 32
sed 's/grid 32 32/grid 64 64/' fixtures/demo.plate > "$scratch/fine.plate"
"$bin" solve "$scratch/fine.plate" > "$scratch/fine.txt"
cat "$scratch/fine.txt"
awk -F= '/^peak_rss_kib=/{if ($2 > 65536 || $2 <= 0) exit 1; seen=1} END {if (!seen) exit 1}' "$scratch/fine.txt"
echo 'normal_memory_pass=yes limit_kib=65536'
"${2:-build-asan}/comfort_plate" solve fixtures/demo.plate > "$scratch/asan.txt"
grep '^max_error=.*passed=yes' "$scratch/asan.txt"
echo 'asan_boundary_case_pass=yes'
