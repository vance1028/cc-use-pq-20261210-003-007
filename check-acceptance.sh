#!/bin/sh
set -eu
# Run from the repository root; allow invocation from any cwd.
cd "$(dirname "$0")"
bin="${1:-build}/comfort_plate"
asan_dir="${2:-build-asan}"
asan_bin="$asan_dir/comfort_plate"
scratch=$(mktemp -d)
trap 'rm -rf "$scratch"' EXIT

if [ ! -x "$bin" ]; then
    build_dir=$(dirname "$bin")
    echo "normal binary $bin missing; configuring and building $build_dir"
    cmake -S . -B "$build_dir" -DCMAKE_CXX_COMPILER=clang++ -DCMAKE_BUILD_TYPE=Release
    cmake --build "$build_dir" -j 2
fi

# --- 既有常值物性验收（回归基线） -------------------------------------------
"$bin" solve fixtures/demo.plate "$scratch/result.plate-result" > "$scratch/solve.txt"
cat "$scratch/solve.txt"
"$bin" verify "$scratch/result.plate-result"
"$bin" study fixtures/demo.plate 8 16 32
sed 's/grid 32 32/grid 64 64/' fixtures/demo.plate > "$scratch/fine.plate"
"$bin" solve "$scratch/fine.plate" > "$scratch/fine.txt"
cat "$scratch/fine.txt"
awk -F= '/^peak_rss_kib=/{if ($2 > 65536 || $2 <= 0) exit 1; seen=1} END {if (!seen) exit 1}' "$scratch/fine.txt"
echo 'normal_memory_pass=yes limit_kib=65536'

# --- 非线性：64x64 分段规律、20 ms 代表性合成场，RSS 必须低于 64 MiB --------
"$bin" solve fixtures/nonlinear_segmented.plate > "$scratch/seg.txt"
cat "$scratch/seg.txt"
grep -q 'nonlinear_balance_pass=yes$' "$scratch/seg.txt"
grep -q 'segment_crossings=[1-9][0-9]*' "$scratch/seg.txt"
awk -F= '/^peak_rss_kib=/{if ($2 >= 65536 || $2 <= 0) exit 1; seen=1} END {if (!seen) exit 1}' "$scratch/seg.txt"
echo 'nonlinear_segmented_memory_pass=yes limit_kib=65536'

# --- 非线性：平滑规律 + 独立参考数据，内部温度/边缘通量/网格收敛 -------------
"$bin" nlcheck fixtures/nonlinear_smooth.plate fixtures/nonlinear_smooth.ref.csv 16 32 64 \
    > "$scratch/nlcheck.txt"
cat "$scratch/nlcheck.txt"
grep -q '^nl_check_pass=yes$' "$scratch/nlcheck.txt"
echo 'nonlinear_smooth_reference_pass=yes'

# --- 非线性：超出有效温度区间必须显式失败（非零退出 + error 报告） -----------
if "$bin" solve fixtures/nonlinear_range_violation.plate > "$scratch/range.txt" 2>&1; then
    echo 'expected out-of-range run to fail' >&2
    exit 1
fi
cat "$scratch/range.txt"
grep -q '^error=' "$scratch/range.txt"
grep -q '有效区间' "$scratch/range.txt"
echo 'nonlinear_range_report_pass=yes'

# --- ASan：既有边缘测点工况 + 热源启停跨越物性分段点的非线性工况 -------------
if [ ! -x "$asan_bin" ]; then
    echo "ASan binary $asan_bin missing; configuring and building $asan_dir"
    cmake -S . -B "$asan_dir" -DCMAKE_CXX_COMPILER=clang++ \
        -DCMAKE_BUILD_TYPE=RelWithDebInfo -DENABLE_ASAN=ON
    cmake --build "$asan_dir" -j 2
fi
"$asan_bin" solve fixtures/demo.plate > "$scratch/asan.txt"
grep '^max_error=.*passed=yes' "$scratch/asan.txt"
echo 'asan_boundary_case_pass=yes'
ASAN_OPTIONS=detect_leaks=1:halt_on_error=1 \
    "$asan_bin" solve fixtures/nonlinear_asan_cross.plate > "$scratch/asan_cross.txt" 2>&1
cat "$scratch/asan_cross.txt"
grep -q 'nonlinear_balance_pass=yes$' "$scratch/asan_cross.txt"
grep -q 'segment_crossings=[1-9][0-9]*' "$scratch/asan_cross.txt"
if grep -Ei 'AddressSanitizer|runtime error|LeakSanitizer|SUMMARY: ' "$scratch/asan_cross.txt"; then
    echo 'ASan diagnostic detected' >&2
    exit 1
fi
echo 'asan_nonlinear_crossing_pass=yes'

# ASan 构建同时跑全部 CTest（含 35 个单元测试与全部非线性集成测试）。
ctest --test-dir "$asan_dir" --output-on-failure
echo 'all_acceptance_checks_pass=yes'
