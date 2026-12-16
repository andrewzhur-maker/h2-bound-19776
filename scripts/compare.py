"""Compare a fresh recomputation (WORK) with the stored certificate (DATA).
Usage:  python compare.py DATA WORK K
"""
import json, sys
from pathlib import Path
D, W, K = Path(sys.argv[1]), Path(sys.argv[2]), int(sys.argv[3])
items = [('interval_certificate', ['den_lower', 'den_upper', 'Q_lower']),
         ('bands', ['Q0_lower', 'Qplus_lower', 'Qplus_upper', 'E0_upper', 'w_m']),
         ('amp', ['amplitude_upper']),
         ('final', ['loss_tau_m_upper', 'removed_mass_upper', 'X_upper'])]
worst = 0.0
def show(name, a, b):
    global worst
    if a is None or b is None:
        print(f'{name:45s} stored={a!r:>24} fresh={b!r:>24}   (missing)'); return
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        rel = abs(a - b)/max(abs(a), abs(b), 1e-300); worst = max(worst, rel)
        print(f'{name:45s} stored={a:<24.17g} fresh={b:<24.17g} rel.diff={rel:.1e}')
    else:
        print(f'{name:45s} stored={a!r} fresh={b!r}', '' if a == b else '  <-- DIFFERENT')
for suf, keys in items:
    try: a = json.load(open(D/f'm2_k{K}.{suf}.json'))
    except FileNotFoundError: a = {}
    b = json.load(open(W/f'm2_k{K}.{suf}.json'))
    for key in keys: show(f'{suf}.{key}', a.get(key), b.get(key))
a = json.load(open(D/'pairs/result.json')) if (D/'pairs/result.json').exists() else {}
b = json.load(open(W/'pairs/result.json'))
for key in ['pair_upper', 'strict_pair_upper', 'D', 'long_pairs', 'first', 'last']: show(f'pairs.{key}', a.get(key), b.get(key))
print(f'largest relative difference: {worst:.1e}')
