#!/usr/bin/env bash
# Copy the certificate of record from ~/h2_cert_2296 into data/ and evaluate the final inequality on it.
set -euo pipefail
HERE=$(cd "$(dirname "$0")/.." && pwd); SRC=${1:-$HOME/h2_cert_2296}; K=2296
mkdir -p "$HERE/data/pairs"
for s in json interval_certificate.json bands.json amp.json final.json; do cp "$SRC/m2_k$K.$s" "$HERE/data/"; done
cp "$SRC"/pairs/{result.json,pair_calculation.json,long_pairs.csv,tuple_${K}_19776.txt} "$HERE/data/pairs/"
[ -f "$SRC/pairs_run.log" ] && cp "$SRC/pairs_run.log" "$HERE/data/pairs/" || true
python "$HERE/scripts/recheck.py" "$HERE/data" $K | tee "$HERE/data/RECHECK.txt"
python "$HERE/scripts/verify_tuple.py" "$HERE/data/pairs/tuple_${K}_19776.txt" $K 19776 5 | tee -a "$HERE/data/RECHECK.txt"
(cd "$HERE/data" && sha256sum $(find . -type f ! -name SHA256SUMS | sort) > SHA256SUMS)
echo "data/ ready"
