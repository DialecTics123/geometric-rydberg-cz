#!/usr/bin/env bash
set -euo pipefail
cd -- "$(dirname -- "$0")"
PYTHON=${PYTHON:-python3}
if ! "$PYTHON" -c 'import numpy, mpmath; assert __debug__' 2>/dev/null; then
    echo 'Use Python with assertions enabled. Install the verification dependencies:' >&2
    echo 'python3 -m venv .venv && .venv/bin/pip install -r requirements.txt' >&2
    echo 'PYTHON=.venv/bin/python bash run_all_checks.sh' >&2
    exit 2
fi
PYTHON=$("$PYTHON" -c 'import sys; print(sys.executable)')
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
CXX=${CXX:-g++}
command -v "$CXX" >/dev/null || { echo 'A C++17 compiler is required (set CXX).' >&2; exit 2; }
# Build and regenerate the reference enclosures in a private temporary tree.
# This prevents stale modules, concurrent runs, or edits to the supplied arrays.
scratch=$(mktemp -d)
trap 'rm -rf -- "$scratch"' EXIT
cp -R 0[1-4]_*/ "$scratch/"
cd "$scratch"
a=01_coalescence
b=02_circle_rigidity_and_bounds
c=03_singular_parking_root
d=04_strict_local_minimum
compile() {
    "$CXX" -std=c++17 -O2 -fPIC -shared -fno-fast-math -ffp-contract=off "${@:3}" "$1" -o "$2"
}
coalescence() {
    "$PYTHON" "$a/signs.py"
    "$PYTHON" "$a/explicit12.py"
    "$PYTHON" "$a/box.py"
    "$PYTHON" "$a/verify.py"
}
rigidity() {
    "$PYTHON" "$b/formulas.py"
    "$PYTHON" "$b/combined.py" 12.5512
}
parking() {
    "$PYTHON" "$c/lockproof_bb/check.py"
    "$PYTHON" "$c/lockproof_bb/parking.py"
    "$PYTHON" "$c/interior.py"
    for variant in lockproof_regular lockproof_audit; do
        compile "$c/$variant/flow.cpp" "$c/$variant/flow.so"
        if [[ $variant == lockproof_regular ]]; then order=(9 3); else order=(10 4); fi
        "$PYTHON" "$c/$variant/validate.py" 1e-9 128 "${order[@]}"
    done
}
local_minimum() {
    ref="$d/soft_reference"
    check="$d/soft_riccati_validate"
    compile "$ref/flow.cpp" "$ref/flow.so"
    "$PYTHON" "$ref/bb_cache.py"
    "$PYTHON" "$ref/regular_cache.py" 4.2e-11 128 9 3
    "$PYTHON" "$ref/reference.py"
    "$PYTHON" "$check/endpoints.py"
    compile "$check/cells.cpp" "$check/cells.so"
    "$PYTHON" "$check/verify.py"
    compile "$check/cells.cpp" "$check/cells_cross.so" -DENDPOINT_CROSSCHECK
    CELLSLIB=cells_cross.so "$PYTHON" "$check/verify.py"
}
run_step() {
    local step=$1 label=$2 function=$3 start=$SECONDS
    printf '\n[Step %s/4] %s\n' "$step" "$label"
    "$function"
    printf '[PASS] Step %s (%ss)\n' "$step" "$((SECONDS-start))"
}
"$PYTHON" -c 'import sys, numpy, mpmath; print("Python", sys.version.split()[0], "NumPy", numpy.__version__, "mpmath", mpmath.__version__)'
"$CXX" -dumpfullversion
run_step 1 'Theorem 1 (Coalescent Objective Separation & Explicit A=12 Family)' coalescence
run_step 2 'Theorem 2 (Single-Circle Rigidity & Continuous Universal Lower Bounds)' rigidity
run_step 3 'Theorem 3A (56-Order Briot-Bouquet + 766-Step Taylor + 3x3 Krawczyk Root)' parking
run_step 4 'Theorem 3B (171,461-Cell Piecewise-Cubic Riccati Storage Certificate)' local_minimum
