"""Stdlib-only consistency check of the stored H_2 <= 19776 certificate (seconds).
1 trial sha256 = sha recorded in quotient certificate and amplitude file
2 minorant margin recomputed from the stored band/loss bounds (Theorem 4.1 inequality, 50-digit decimal)
3 final margin = minorant margin - 5 * pair bound > 0
4 tuple: 2296 distinct integers, admissible, exactly 5 pairs farther apart than 19776"""
import json, hashlib, sys
from decimal import Decimal as Dd, getcontext
from pathlib import Path
getcontext().prec = 50
D = Path(sys.argv[1] if len(sys.argv) > 1 else 'data'); K = 2296; DIAM = 19776
h = hashlib.sha256((D/'m2_k2296.json').read_bytes()).hexdigest()
tr = json.load(open(D/'m2_k2296.json')); ce = json.load(open(D/'m2_k2296.interval_certificate.json'))
am = json.load(open(D/'m2_k2296.amp.json')); bd = json.load(open(D/'m2_k2296.bands.json')); fn = json.load(open(D/'m2_k2296.final.json'))
pc = json.load(open(D/'pairs/pair_calculation.json'))
assert h == ce['trial_sha256'] == am['trial_sha256'], 'hash mismatch'
q = lambda x: Dd(repr(x)); tiny = Dd('1e-15')
rho = Dd(1)/4 + q(tr['omega']); kdef = Dd(1)/50000; m0 = 1-kdef; Kex = Dd(17)/50
Jt = q(bd['Q0_lower']) + q(bd['Qplus_lower']) - q(fn['loss_tau_m_upper']) - tiny
X = q(fn['X_upper']) + tiny
Jpu = (q(bd['Qplus_upper']).sqrt() + X.sqrt())**2; E0u = (q(bd['E0_upper']).sqrt() + X.sqrt())**2
p = (kdef*Kex*E0u).sqrt()
margin = rho*(Jt - kdef*(2-kdef)*Jpu - 2*m0*p*Jpu.sqrt()) - 2
final = margin - 5*(q(pc['pair_upper']) + tiny)
print('trial sha256', h); print('minorant margin', margin); print('final margin (5 long pairs)', final)
assert margin > 0 and final > 0
T = [int(x) for x in open(D/'pairs/tuple_2296_19776.txt').read().split()]
ps = [p for p in range(2, K+1) if all(p % r for r in range(2, int(p**.5)+1))]
assert len(T) == K == len(set(T)) and all(len({t % p for t in T}) < p for p in ps)
lp = [(i, j) for i in range(K) for j in range(i+1, K) if T[j]-T[i] > DIAM]
assert len(lp) == 5, lp
print('tuple: k=2296 admissible, long pairs', lp)
print('OK: H_2 <= 19776 certificate consistent')
