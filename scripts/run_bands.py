"""Band-resolved numerator for Kapila's m=2 trial + prime-minorant criterion (OpenAI Thm 4.5 adapted to m=2).

Same certified machinery as continued/run_quotient.py (Abel sums against positive Fourier-enclosed CDFs), but the
outer-sum integral of the marginal square is split into bands:
   J0 : outer sum in (0, tau]          tau  = 1 - eps            (full primes, Kapila's region)
   J+ : outer sum in (tau, tau_m]      tau_m = 2 rho_m/rho - sigma (Stadlmann minorant level 1/2 + 2 w_m)
   R  : outer sum in (tau_m, sigma]    (only needed for E0 = J+ + R, upper bound)
Criterion (m = 2, symmetric):  rho * [ Q0 + ( m0 sqrt(Q+) - sqrt(kdef Kex E0q) )_+^2 ] > 2  (informational here;
the certified margin, with support restriction, is computed by final_minorant.py),
with Q-values normalised as Kapila's quotient: Q = k/m2 * num/den.
Constants (OpenAI 2026): kdef = 1/50000, Kex = 17/50, w_m from Prop 2.22 with delta = smooth_delta.
Usage: copy into <bundle>/continued/ and run from <bundle>:  python continued/run_bands.py TRIAL.json [w_m]
"""
from pathlib import Path
import sys, json, time, math
import numpy as np
B = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(B/'progress'), str(B/'focus23'), str(B/'accurate'), str(B/'analysis'), str(B/'baseline/inherited/analysis'), str(B/'baseline/polynomial')]
from flint import arb, ctx
from point_cdf import PointCDF
from fast_gtable import gtable
import certify_multi
certify_multi.gtable = gtable
sys.path.insert(0, str(B/'onward'))
from chunk_tables import make_tables
from polynomial_core import marginal_terms
from parallel_profile import profile_bounds
from certify_lifted import D, H, add, mul, square, scale, integrate_bound

def run(path, wm=None):
    d = json.load(open(path)); start = time.time(); ctx.prec = 256; k, m = d['k'], d['m']
    spacing = d['delta']; eps = spacing * d['eps_cells']; one = round(1 / spacing)
    basis = [tuple(x) for x in d['basis']]; E = np.array(d['E'], np.int64); hs = [np.array(x, float) for x in d['profiles']]
    omega = arb(d['omega']); dl_s = arb(d['smooth_delta']); rho = arb(1) / 4 + omega
    # minorant level (OpenAI Prop 2.22 with sigma_m = 1/2 - a*, delta = smooth_delta)
    a_star = arb('0.40481'); c_star = arb('0.33856'); sig_m = arb(1) / 2 - a_star
    lim = [(1 - 2 * sig_m - 20 * dl_s) / 64, (c_star - arb(1) / 4 - 2 * dl_s) / 7,
           (arb(19) / 200 - arb(1) / 18 - 2 * dl_s / 9) * 9 / 28, (1 - 4 * sig_m - 16 * dl_s) / 48, (1 - 24 * dl_s) / 72]
    wmax = min(float(x.lower()) for x in lim)
    w_m = arb(wm) if wm is not None else arb(str(wmax * (1 - 1e-9)))
    assert float((w_m - min(lim, key=lambda x: float(x.mid()))).upper()) < 0, 'w_m violates Prop 2.22 constraints'
    rho_m = arb(1) / 4 + w_m; sigma = 1 + arb(eps)
    tau_m = 2 * rho_m / rho - sigma
    i_tau = one - d['eps_cells']; i_sig = one + d['eps_cells']
    i_m = int(math.floor(float((tau_m / spacing).lower())))          # band end rounded DOWN (lower bound for J+)
    assert i_tau < i_m <= i_sig
    print(json.dumps(dict(stage='setup', k=k, omega=float(omega.mid()), w_m=float(w_m.mid()), w_m_max=wmax,
                          tau=float(1 - eps), tau_m=float(tau_m.mid()), sigma=float(sigma.mid()))), flush=True)
    cdf = PointCDF(k, d['theta'], d['beta'], d['relative_shift'], basis=basis, DELTA=spacing, P=d.get('period', 8.), ymax=1.125)
    tdata = dict(d); tdata['powers'] = list(range(1, max(map(sum, basis)) + 1)); tabs, m2, S = make_tables(tdata, cdf)
    print(json.dumps(dict(stage='tables', seconds=time.time() - start)), flush=True)
    ki = {key: i for i, key in enumerate(cdf.moment_keys)}
    dc = {key: (np.zeros(len(hs[0])), np.zeros(len(hs[0]))) for key in cdf.moment_keys}
    for a, ma in enumerate(basis):
        for b in range(a, len(basis)):
            key = tuple(sorted(ma + basis[b])); co = square((hs[a], hs[a])) if a == b else scale(mul((hs[a], hs[a]), (hs[b], hs[b])), 2.)
            dc[key] = add(dc[key], co)
    denlo = arb(0); denhi = arb(0)
    for key in cdf.moment_keys:
        co = dc[key]; L, V = cdf.bounds(k, ki[key], E * spacing)
        denlo += arb(integrate_bound(co[0], L, V, -1)); denhi += arb(integrate_bound(co[1], L, V, 1))
    dl = float(D(float(denlo.lower()))); dh = float(H(float(denhi.upper())))
    pairs = {key: [] for key in cdf.moment_keys}
    for a, ma in enumerate(cdf.marginal_basis):
        for b in range(a, len(cdf.marginal_basis)):
            mb = cdf.marginal_basis[b]; pairs[tuple(sorted(ma + mb))].append((ma, mb, 1 if a == b else 2))

    def band(i0, i1, want):
        """sum over outer-sum cells [i0, i1): lower bound (want=-1) or upper bound (want=+1)."""
        tot = arb(0); block = 2**18
        for first in range(i0, i1, block):
            last = min(first + block, i1); I = np.arange(first, last, dtype=np.int64)
            AA = {key: (np.zeros(len(I)), np.zeros(len(I))) for key in cdf.marginal_basis}
            for h, mon in zip(hs, basis):
                for keep, power, co in marginal_terms(mon):
                    AA[keep] = add(AA[keep], scale(profile_bounds(h, tabs[power], E, I), float(co)))
            points = np.arange(first, last + 1) * spacing
            for key in cdf.moment_keys:
                co = (np.zeros(len(I)), np.zeros(len(I)))
                for ma, mb, factor in pairs[key]:
                    co = add(co, scale(square(AA[ma]) if ma == mb else mul(AA[ma], AA[mb]), float(factor)))
                L, V = cdf.bounds(k - 1, ki[key], points)
                tot += arb(integrate_bound(co[0], L, V, -1) if want < 0 else integrate_bound(co[1], L, V, 1))
        return tot
    J0 = band(int(E[1]), i_tau, -1); print(json.dumps(dict(stage='J0', seconds=time.time() - start)), flush=True)
    Jp = band(i_tau, i_m, -1); print(json.dumps(dict(stage='J+', seconds=time.time() - start)), flush=True)
    Jp_up = band(i_tau, i_m, +1)
    Rr = band(i_m, i_sig, +1); print(json.dumps(dict(stage='rest', seconds=time.time() - start)), flush=True)
    nrm = arb(k) / m2 / arb(dh)                      # Q-normalisation with the denominator UPPER bound (conservative)
    Q0 = nrm * arb(float(J0.lower())); Qp = nrm * arb(float(Jp.lower())); Qp_up = arb(k) / m2 / arb(dl) * arb(float(Jp_up.upper()))
    E0 = arb(k) / m2 / arb(dl) * (arb(float(Jp_up.upper())) + arb(float(Rr.upper())))   # upper bound
    m0 = 1 - arb(1) / 50000; kdef = arb(1) / 50000; Kex = arb(17) / 50
    gain = (m0 * Qp.sqrt() - (kdef * Kex * E0).sqrt())   # (m0 sqrt(J+) - sqrt(kdef Kex E0))_+^2, informational only
    gainsq = gain * gain if float(gain.lower()) > 0 else arb(0)
    lhs = rho * (Q0 + gainsq)
    out = dict(k=k, Q0_lower=float(Q0.lower()), Qplus_lower=float(Qp.lower()), Qplus_upper=float(Qp_up.upper()), E0_upper=float(E0.upper()),
               rho=float(rho.mid()), rho_m=float(rho_m.mid()), w_m=float(w_m.mid()),
               plain_rhoQ0=float((rho * Q0).lower()), minorant_lhs_lower=float(lhs.lower()), target=2,
               plain_margin=float((rho * Q0 - 2).lower()), minorant_margin=float((lhs - 2).lower()),
               minorant_gain_in_Q=float(gainsq.lower()), seconds=time.time() - start)
    print(json.dumps(out, indent=1), flush=True)
    Path(path).with_suffix('.bands.json').write_text(json.dumps(out, indent=2) + '\n')

if __name__ == '__main__':
    run(sys.argv[1], sys.argv[2] if len(sys.argv) > 2 else None)
