"""Exact checks of every parameter inequality used in the paper (Theorem C, Theorem 4.1, Lemma 3.4).
Rational arithmetic (fractions) for polynomial inequalities, 256-bit balls for logarithms.
Usage:  python check_params.py TRIAL.json BANDS.json
"""
import json, sys
from fractions import Fraction as F
from flint import arb, ctx
ctx.prec = 256
tr = json.load(open(sys.argv[1])); bd = json.load(open(sys.argv[2]))
w = F(bd['w_m']); om = F(tr['omega']); ds = F(tr['smooth_delta']); dl = F(tr['delta']); eps = dl*tr['eps_cells']
a_s, b_s, c_s, xi_s, xi0 = F('0.40481'), F('0.59519'), F('0.33856'), F('0.19038'), F(19037, 100000)
sm = F(1, 2) - a_s; rho = F(1, 4) + om; rw = F(1, 4) + w; sig = 1 + eps; tau = 1 - eps
taum = 2*rw/rho - sig; one = round(1/dl); i_m = int(taum/dl); taup = i_m*dl
checks = {
 'Thm A: 240w+80d<3': 240*om + 80*ds < 3,
 'Thm C (2.24a) 1/4+7w+2d<c*': F(1, 4) + 7*w + 2*ds < c_s,
 'Thm C (2.24b) 1/18+28w/9+2d/9<19/200': F(1, 18) + F(28, 9)*w + F(2, 9)*ds < F(19, 200),
 'Thm C (2.24c) 1/2+2w<b*': F(1, 2) + 2*w < b_s,
 'Thm C (2.14) 72w+24d<1': 72*w + 24*ds < 1,
 'Thm C (2.14) 48w+16d+4sm<1': 48*w + 16*ds + 4*sm < 1,
 'Thm C (2.14) 64w+20d+2sm<1': 64*w + 20*ds + 2*sm < 1,
 'Thm C 0<w<1/12, 0<d<1/4+w': 0 < w < F(1, 12) and 0 < ds < F(1, 4) + w,
 'w >= omega': w >= om,
 "tau <= tau' <= 1": tau <= taup <= 1,
 "sigma + tau' <= 2 rho_w/rho": sig + taup <= 2*rw/rho,
 'rho*sigma < 11/40': rho*sig < F(11, 40),
 '2 rho sigma < 1': 2*rho*sig < 1,
 "2 rho tau' < 2 rho": 2*rho*taup < 2*rho,
}
T = arb(tr['beta'])/arb(tr['k']).log()
checks['rho*T < xi0 (ball)'] = float((arb(rho.numerator)/rho.denominator*T).upper()) < float(xi0)
# Lemma 3.4: K_ex bin sum, right-endpoint upper bound (density increasing)
N = 1024; h = (a_s - 2*xi_s)/N; xs = arb(xi_s.numerator)/xi_s.denominator; tot = arb(0)
for j in range(1, N+1):
    s1 = 2*xi_s + j*h; z = (1 - F(11, 20) - s1)/2 - F(1, 10000)
    assert F(224, 10000) < z < F(346, 10000)
    sa = arb(s1.numerator)/s1.denominator
    tot += arb(h.numerator)/h.denominator*((sa - xs)/xs).log()/sa/(arb(z.numerator)/z.denominator)
kbin = arb(12)/5*tot
checks['Lemma 3.4: kappa_bin <= 0.33614 < 17/50'] = float(kbin.upper()) <= 0.33614 < 0.34
for k_, v in checks.items(): print(('OK  ' if v else 'FAIL'), k_)
print(dict(w_m=float(w), tau_m=float(taum), tau_prime=float(taup), slack_64=float(1 - (64*w + 20*ds + 2*sm)), kappa_bin_upper=float(kbin.upper())))
sys.exit(0 if all(checks.values()) else 1)
