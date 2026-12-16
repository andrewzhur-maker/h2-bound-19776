#!/usr/bin/env bash
# Full recomputation of the H_2 <= 19776 certificate from Kapila's published bundle (about 15-20 minutes).
# Usage:  bash scripts/verify_all.sh [BUNDLE]
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd)
BUNDLE=$(cd "${1:-$HOME/maths-proofs/prime-gaps/certs/prime_gap_verified/prime_gap_boundary_bundle}" && pwd)
K=2296; D=19776; B=5
WORK=$HERE/work; CERT=$WORK/cert; T=$CERT/m2_k$K.json
rm -rf "$CERT" "$WORK/pairs_sandbox"; mkdir -p "$CERT"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} OPENBLAS_NUM_THREADS=1
python -c "import flint, numpy, scipy; print('python-flint', flint.__version__)"
echo "== 0. parameters"; python "$HERE/scripts/make_trial.py" "$BUNDLE" $K "$T"
if [ -f "$HERE/data/m2_k$K.json" ]; then cmp -s "$T" "$HERE/data/m2_k$K.json" && echo "trial identical to stored trial" || echo "WARNING: trial differs from stored trial"; fi
cp "$HERE/scripts/run_bands.py" "$BUNDLE/continued/run_bands.py"
cd "$BUNDLE"
echo "== 1. quotient enclosure (~4 min)";    python -u continued/run_quotient.py "$T" | tail -3
echo "== 2. band enclosures (~4 min)";       python -u continued/run_bands.py "$T" | tail -25
echo "== 3. amplitude";                      python -u focus23/moment_amplitude.py "$T" "${T%.json}.amp.json"
echo "== 4. restriction + minorant (~4 min)"; python -u "$HERE/scripts/final_minorant.py" "$T"
cd "$HERE"
echo "== 5. pair penalty + tuple (~4 min)";  python -u scripts/pairs.py "$BUNDLE" "$CERT" $K "$WORK/pairs_sandbox"
echo "== 6. exact parameter checks";        python scripts/check_params.py "$T" "$CERT/m2_k$K.bands.json"
echo "== 7. independent tuple check";       python scripts/verify_tuple.py "$CERT/pairs/tuple_${K}_${D}.txt" $K $D $B
echo "== 8. comparison with stored data";   python scripts/compare.py "$HERE/data" "$CERT" $K || true
echo "== 9. final inequality";              python scripts/recheck.py "$CERT" $K | tee "$WORK/VERDICT.txt"
