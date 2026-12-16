"""Final inequality of the paper (Section 6.5) from stored certificate files, in 256-bit ball arithmetic.
All stored binary64 bounds are first rounded outward by one ulp.
Usage:  python recheck.py CERTDIR K
"""
import json, math, sys
from pathlib import Path
from flint import arb, ctx
ctx.prec = 256
C = Path(sys.argv[1]); K = int(sys.argv[2])
fin = json.load(open(C/f'm2_k{K}.final.json')); bd = json.load(open(C/f'm2_k{K}.bands.json'))
res = json.load(open(C/'pairs/result.json')); tr = json.load(open(C/f'm2_k{K}.json'))
assert fin['k'] == bd['k'] == res['k'] == tr['k'] == K
dn = lambda x: arb(math.nextafter(float(x), -math.inf)); upx = lambda x: arb(math.nextafter(float(x), math.inf))
rho = arb(1)/4 + arb(tr['omega'])
Q0 = dn(bd['Q0_lower']); Qp = dn(bd['Qplus_lower']); Qpu = upx(bd['Qplus_upper']); E0 = upx(bd['E0_upper'])
Lm = upx(fin['loss_tau_m_upper']); X = upx(fin['X_upper'])
kd = arb(1)/50000; m0 = 1 - kd; Kex = arb(17)/50
Jtot = Q0 + Qp - Lm
Jp = (Qpu.sqrt() + X.sqrt())**2
E0u = (E0.sqrt() + X.sqrt())**2
p = (kd*Kex*E0u).sqrt()
lhs = rho*(Jtot - kd*(2-kd)*Jp - 2*p*m0*Jp.sqrt())
pair = upx(max(res['pair_upper'], res['strict_pair_upper']))
B = res['long_pairs']
final = lhs - 2 - B*pair
out = dict(k=K, D=res['D'], long_pairs=B, margin_minorant=float((lhs-2).lower()), pair_upper=float(pair.upper()),
           FINAL_margin=float(final.lower()), tuple_first=res['first'], tuple_last=res['last'])
print(json.dumps(out, indent=1))
ok = float(final.lower()) > 0
print(('CERTIFIED H_2 <= %d' % res['D']) if ok else 'FAILS')
sys.exit(0 if ok else 1)
