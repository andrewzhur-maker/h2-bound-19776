"""Pair penalty for the restricted trial at k, using Kapila's four-moment pair majorant (four_moment/postprocess.estimate),
re-fed with freshly computed k-dependent inputs.  See paper, Section 6.3-6.4.

Usage:  python pairs.py BUNDLE CERTDIR K SANDBOX
  BUNDLE  : Kapila's prime_gap_boundary_bundle (read only; never modified)
  CERTDIR : directory with m2_kK.json, .interval_certificate.json, .amp.json, .final.json
  SANDBOX : scratch directory; a hard-linked copy of BUNDLE is made there; every file that is written
            is first unlinked, so the original bundle is never touched.
Outputs: CERTDIR/pairs/{result.json, pair_calculation.json, tuple_K_D.txt, long_pairs.csv}
Steps: (1) trials/m2_final.json -> k, beta*log(k)/log(2305); (2) the 10 tagged power CDFs regenerated (RawCDF, 256-bit);
(3) norms from our quotient certificate, removed mass C^2 p_bad with the sharp amplitude; (4) pair_upper and strict variant,
budget B = max #long pairs with margin - B*pair > 0; (5) tuple from Kapila's witness sieve, admissibility and long pairs checked.
"""
from pathlib import Path
from fractions import Fraction as F
import sys, os, json, time, math, shutil, hashlib, subprocess
import numpy as np

ORIG = Path(sys.argv[1]).resolve(); CERT = Path(sys.argv[2]).resolve(); K = int(sys.argv[3]); SB = Path(sys.argv[4]).resolve()
OUT = CERT/'pairs'; OUT.mkdir(parents=True, exist_ok=True)
T0 = time.time()
def log(**kw):
    kw['t'] = round(time.time()-T0, 1); print(json.dumps(kw), flush=True)
def fresh(p):
    p = Path(p)
    if p.exists() or p.is_symlink(): p.unlink()
    return p
def write_text(p, txt): fresh(p).write_text(txt)
def copyfile(a, b): shutil.copyfile(a, fresh(b))
def find(name):
    if (CERT/name).exists(): return CERT/name
    raise SystemExit(f'missing {name} in {CERT}')
f_trial = find(f'm2_k{K}.json'); f_cert = find(f'm2_k{K}.interval_certificate.json')
f_amp = find(f'm2_k{K}.amp.json'); f_final = find(f'm2_k{K}.final.json')
fin = json.load(open(f_final)); assert fin['certified'] and fin['k'] == K
log(stage='inputs', margin_minorant=fin['margin_lower'])

# ---------- 0. sandbox ----------
if not SB.exists():
    subprocess.run(['cp', '-al', str(ORIG), str(SB)], check=True); log(stage='sandbox_hardlinked')
os.chdir(SB); sys.path.insert(0, str(SB))
for rel in ['continued/pair_improvement.py', 'radial23/final_compute.py']:
    p = SB/rel; s = p.read_text(); s2 = s.replace('k=2305;', "k=tr['k'];")
    if s2 != s: write_text(p, s2)

# ---------- 1. trials ----------
orig_final = json.load(open(ORIG/'trials/m2_final.json')); assert orig_final['k'] == 2305
tr = dict(orig_final); tr['k'] = K; tr['beta'] = orig_final['beta']*math.log(K)/math.log(2305)
fine = json.load(open(f_trial))
for key in ['k', 'theta', 'beta', 'relative_shift', 'profiles', 'basis', 'omega', 'smooth_delta']:
    assert fine[key] == tr[key], key
assert [F(fine['delta'])*e for e in fine['E']] == [F(tr['delta'])*e for e in tr['E']]
assert F(fine['delta'])*fine['eps_cells'] == F(tr['delta'])*tr['eps_cells']
tp = SB/'trials/m2_final.json'; write_text(tp, json.dumps(tr, indent=1)+'\n')
copyfile(f_trial, SB/'continued/m2_fine.json')
copyfile(f_cert, SB/'continued/m2_fine.interval_certificate.json')
copyfile(f_cert, SB/'trials/m2_final.interval_certificate.json')
sha = hashlib.sha256(tp.read_bytes()).hexdigest()
cert = json.load(open(f_cert)); assert cert['k'] == K

# ---------- 2. removed square mass with sharp amplitude ----------
sys.path[:0] = [str(SB/'analysis'), str(SB/'rescaled'), str(SB/'baseline/inherited/analysis')]
from flint import arb, ctx
ctx.prec = 256
from scaled_slicing import bad_probability, down
amp = json.load(open(f_amp)); assert amp['k'] == K
C = F(amp['amplitude_upper'])
rho_a = arb(1)/4 + arb(fine['omega'])
kp = down((arb(1)/4 + arb(fine['smooth_delta'])/2)/rho_a - arb('0.0001'))
pb, bins = bad_probability(fine, fine['ufrac'], kp)
bad = C*C*F(pb)
log(stage='removed_mass', C=float(C), pbad=pb, bad=float(bad), bad_in_final_json=fin['removed_mass_upper'])
dl, du = F(cert['den_lower']), F(cert['den_upper']); assert dl > bad

su = json.load(open(SB/'radial23/m2_k2305_support.json'))
su.update(k=K, removed_mass_upper=[str(bad.numerator), str(bad.denominator)], amplitude_upper=float(C), trial='trials/m2_final.json')
su['restriction'] = dict(su['restriction'], loss_upper=fin['loss_tau_m_upper'])   # enters only Kapila's q, not the pair bound
write_text(SB/'radial23/m2_k2305_support.json', json.dumps(su, indent=1)+'\n')
src = json.load(open(SB/'radial23/m2_k2305_cell_masses.json'))
src.update(k=K, den_upper=[du.numerator, du.denominator], removed_square_mass_upper=[bad.numerator, bad.denominator])
write_text(SB/'radial23/m2_k2305_cell_masses.json', json.dumps(src)+'\n')

# ---------- 3. fresh tagged power CDFs (RawCDF, as in run_mpfr_pair_moments.py, but python-flint) ----------
sys.path.insert(0, str(SB/'direct_mean'))
import capped_mean
from capped_mean import CappedMeanCDF, ar, up, acb
from multi_core import single_moments
from polynomial_core import weights
capped_mean.tagged_weights = lambda n, mu, nu, keys: weights(n, mu, keys)
TAGS = ((1,), (2,), (3,), (4,), (2, 2), (5,), (6,), (2, 3), (2, 4), (3, 3))
class RawCDF(CappedMeanCDF):
    def __init__(self, tr, sigma):
        super().__init__(tr, sigma); self.base_keys = self.keys[:]
        self.keys = sorted({tuple(sorted(a+b)) for a in self.base_keys for b in TAGS}, key=lambda x: (len(x), x))
        self.co = {key: [F(0)]*(len(self.y)-1) for key in self.keys}; self.jmax = max(map(sum, self.keys))
        self.nmin = self.k-max(map(len, self.keys))-1; self.J = 128
        while True:
            z = self.phi(acb(self.freq*self.J))
            if z.abs_upper() < 1 and self.nmin*z.abs_upper().log() < -140: break
            self.J = int(self.J*1.25)+1; assert self.J < 100000
    def moments(self, kind='zero', value=0):
        mu = single_moments(self.S, self.jmax, kind, value); return mu, [x/self.k for x in mu]
done_flag = SB/'four_moment'/f'.fresh_k{K}'
if not done_flag.exists():
    sigma = 1+F(tr['delta'])*tr['eps_cells']; cdf = RawCDF(tr, sigma)
    log(stage='pair_moments_start', keys=len(cdf.keys), J=cdf.J)
    cdf.run_setup(); cdf.evaluate()
    for tag in TAGS:
        name = ''.join(map(str, tag)); folder = SB/('continued' if tag == (2,) else ('next_pair' if tag in TAGS[:5] else 'four_moment'))
        stem = folder/f'm2_power{name}'; meta = json.load(open(stem.with_suffix('.json')))
        assert meta['moment_keys'] == [list(x) for x in cdf.base_keys] and meta['trial'] == 'trials/m2_final.json'
        factor = (cdf.S['T']/ar(sigma))**sum(tag); inds = [cdf.keys.index(tuple(sorted(key+tag))) for key in cdf.base_keys]
        ls = np.array([[max(0., capped_mean.down(arb(float(x))*factor)) for x in cdf.L[i]] for i in inds])
        us = np.array([[up(arb(float(x))*factor) for x in cdf.V[i]] for i in inds])
        old = np.load(str(stem)+'_cdf.npz'); assert np.array_equal(old['y'], cdf.y)
        np.savez_compressed(str(fresh(str(stem)+'_cdf.npz')), y=cdf.y, L=ls, V=us)
        meta.update(k=K, trial_sha256=sha, recomputed_backend='python-flint k=%d' % K, highest_power=cdf.jmax)
        write_text(stem.with_suffix('.json'), json.dumps(meta, indent=2)+'\n')
    write_text(done_flag, 'ok\n'); log(stage='pair_moments_done')

# ---------- 4. pair bound (Kapila four_moment estimate) ----------
sys.set_int_max_str_digits(0); sys.path.insert(0, str(SB/'four_moment'))
import postprocess as pp
v = pp.hp.inputs(2); assert v['k'] == K
raw = pp.load_raw(2)
v['src']['den_upper'] = [du.numerator, du.denominator]; v['src']['removed_square_mass_upper'] = [bad.numerator, bad.denominator]
pp.norm.norm_endpoints = lambda vv: (dl, du)
oldn = json.load(open(SB/'abel_pair/norm_m2_result.json')); eta = pp.ab.frac(oldn['eta']); a0 = pp.ab.frac(oldn['intercept'])
nodes = json.load(open(SB/'four_moment/m2_nodes.json'))
rho = v['rho']; sig = v['sigma']; z = 2*rho*sig
rr = pp.estimate(2, v, raw, eta, z, a0, node_plan=nodes); pair = rr['pair_upper']
lam = rho-F(1, 2**60); b = F(1, 2)-F(1, 2**60)
sr = pp.estimate(2, v, raw, eta, lam*sig/b, a0, node_plan=nodes); spair = sr['pair_upper']
P = max(pair, spair)
margin = F(fin['margin_lower']) - F(1, 10**14)          # float rounding + strict-level slack
Bmax = int(margin/P);
if margin - Bmax*P <= 0: Bmax -= 1
log(stage='pair', pair_upper=float(pair), strict_pair_upper=float(spair), kapila_k2305=1.9869304490977014e-05,
    margin_minorant=float(margin), ratio=float(margin/P), budget=Bmax)

# ---------- 5. tuple ----------
base = pp.hp.base
w = base.load_witness(v['witness']); arr = base.allowed(w, -v['extent'], v['extent'])
sub, sel = base.choose(arr, K, Bmax)
for p in base.primes_up_to(K):
    if int(p) not in w:
        miss = np.flatnonzero(np.bincount(sub % p, minlength=int(p)) == 0); assert len(miss); w[int(p)] = int(miss[0])
assert len(sub) == K and len(set(sub.tolist())) == K
for p in base.primes_up_to(K):                                   # admissibility, primes > k are automatic
    assert not np.any(sub % p == w[int(p)] % p), p
pairs = base.enumerate_long_pairs(sub, sel['D']); assert len(pairs) == sel['long_pairs'] <= Bmax
final_margin = margin - len(pairs)*P; assert final_margin > 0
np.savetxt(OUT/f'tuple_{K}_{sel["D"]}.txt', sub, fmt='%d')
np.savetxt(OUT/'long_pairs.csv', pairs, fmt='%d', delimiter=',', header='i,j,hi,hj,separation', comments='')
res = dict(k=K, D=sel['D'], long_pairs=len(pairs), budget=Bmax, pair_upper=float(pair), strict_pair_upper=float(spair),
           margin_minorant=float(margin), final_margin=float(final_margin), first=int(sub[0]), last=int(sub[-1]),
           full_diameter=int(sub[-1]-sub[0]), admissible=True, eta=float(eta), seconds=time.time()-T0)
(OUT/'result.json').write_text(json.dumps(res, indent=2)+'\n')
pd = {kk: (float(vv) if isinstance(vv, F) else vv) for kk, vv in rr.items() if not isinstance(vv, dict)}
(OUT/'pair_calculation.json').write_text(json.dumps(pd, indent=2, default=str)+'\n')
print('\nRESULT: H_2 <=', sel['D'], ' (k=%d, %d long pairs, final margin %.3e)' % (K, len(pairs), float(final_margin)), flush=True)
