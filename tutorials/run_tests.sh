#!/usr/bin/env bash
# =============================================================================
# IARM-GeoGridInterface - regression tests
#
# Runs the tutorial cases and checks that the full-annulus mesh is produced
# with the expected number of points and cells (see <case>/expected.txt).
#
# Usage:
#   ./tutorials/run_tests.sh            # quick test (tutorial 02, ~2 min)
#   ./tutorials/run_tests.sh --all      # all tutorials (tutorial 01 takes longer)
#
# Environment variables:
#   IARM_BIN   path to the IARM_TurbGrid executable
#              (default: ../build/IARM_TurbGrid, then IARM_TurbGrid in PATH)
#   IARM_KEEP  if set to 1, keep the output directories after the tests
# =============================================================================
set -u

TUT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT_DIR="$(dirname "$TUT_DIR")"

# Locate the executable
if [[ -n "${IARM_BIN:-}" ]]; then
    BIN="$IARM_BIN"
elif [[ -x "$ROOT_DIR/build/IARM_TurbGrid" ]]; then
    BIN="$ROOT_DIR/build/IARM_TurbGrid"
elif command -v IARM_TurbGrid >/dev/null 2>&1; then
    BIN="$(command -v IARM_TurbGrid)"
else
    echo "ERROR: IARM_TurbGrid not found. Build it first (./install.sh) or set IARM_BIN." >&2
    exit 1
fi
if ! command -v gmsh >/dev/null 2>&1; then
    echo "ERROR: gmsh not found in PATH." >&2
    exit 1
fi

CASES=("02_fan_coarse_no_tip_gap")
if [[ "${1:-}" == "--all" ]]; then
    CASES=("02_fan_coarse_no_tip_gap" "03_rotor_8_blades" "01_fan_rotor")
fi

echo "Executable : $BIN"
echo "gmsh       : $(command -v gmsh) ($(gmsh --version 2>&1 | tail -n 1))"
echo

n_fail=0
for case in "${CASES[@]}"; do
    out_dir="$(mktemp -d "${TMPDIR:-/tmp}/iarm_test_${case}_XXXXXX")"
    printf '%-28s ' "$case"
    start=$(date +%s)

    # Run the case in a scratch directory (outputs go to the current directory)
    ( cd "$out_dir" && "$BIN" "$TUT_DIR/$case/config.txt" > log.txt 2>&1 )
    status=$?
    elapsed=$(( $(date +%s) - start ))

    result="PASS"
    msg=""
    vtk="$out_dir/Rotor_full.vtk"
    if [[ $status -ne 0 ]]; then
        result="FAIL"; msg="exit status $status"
    elif [[ ! -s "$vtk" ]]; then
        result="FAIL"; msg="Rotor_full.vtk not created"
    else
        # Compare the number of points and cells with the reference values
        source "$TUT_DIR/$case/expected.txt"
        got_points=$(awk '/^POINTS/ {print $2; exit}' "$vtk")
        got_cells=$(awk '/^CELLS/ {print $2; exit}' "$vtk")
        if [[ "$got_points" != "$points" || "$got_cells" != "$cells" ]]; then
            result="FAIL"
            msg="points $got_points (expected $points), cells $got_cells (expected $cells)"
        else
            msg="$got_points points, $got_cells cells"
        fi
    fi

    echo "$result  (${elapsed}s)  $msg"
    if [[ "$result" == "FAIL" ]]; then
        n_fail=$((n_fail + 1))
        echo "    log: $out_dir/log.txt"
    elif [[ "${IARM_KEEP:-0}" == "1" ]]; then
        echo "    output: $out_dir"
    else
        rm -rf -- "$out_dir"
    fi
done

echo
if [[ $n_fail -eq 0 ]]; then
    echo "All tests passed."
else
    echo "$n_fail test(s) failed."
fi
exit $n_fail
