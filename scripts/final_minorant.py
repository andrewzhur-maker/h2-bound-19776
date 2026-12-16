"""Certified minorant margin (no pair penalty) for the restricted trial F = F0 * 1_R.

Implements Sections 4-5 of the paper (Theorem 4.1, Remark after it, Lemmas 5.1-5.2):
   J0 + J+  >= Q0^- + Q+^- - L(tau_m)                         (Kapila's finite-bin loss, inner cap tau_m)
   J+       <= ( sqrt(Q+^+) + sqrt(X) )^2,  E0 <= ( sqrt(E0^+) + sqrt(X) )^2,   X = 2 eps k bad / den^-
   Lambda   >= rho * [ J0+J+ - kdef(2-kdef) J+ - 2 m0 sqrt(kdef Kex E0) sqrt(J+) ]
with bad = C^2 p_bad (sharp amplitude C from focus23/moment_amplitude.py).
Inputs next to TRIAL.json: .interval_certificate.json (continued/run_quotient.py), .bands.json (run_bands.py),
.amp.json (focus23/moment_amplitude.py).  Output: TRIAL.final.json
Run from the bundle root:  python final_minorant.py TRIAL.json
"""
from pathlib import Path
import sys, json, time
B = Path.cwd()
sys.path[:0] = [str(B/'analysis'), str(B/'rescaled'), str(B/'baseline/inherited/analysis'), str(B/'progress'), str(B/'focus23'), str(B/'accurate')]
from flint import arb, ctx
from loss_tagged import restriction_loss
from scaled_slicing import bad_probability, down
ctx.prec = 256


def main(tp):
    tp = Path(tp); tr = json.load(open(tp))
    cert = json.load(open(tp.with_suffix('.interval_certificate.json')))
    bd = json.load(open(tp.with_suffix('.bands.json'))); amp = json.load(open(tp.with_suffix('.amp.json')))
    k = tr['k']; assert cert['k'] == k == bd['k'] == amp['k']
    eps = tr['delta']*tr['eps_cells']; sigma = 1 + arb(eps)
    rho = arb(1)/4 + arb(tr['omega']); w_m = arb(bd['w_m']); rho_m = arb(1)/4 + w_m
    tau_m = 2*rho_m/rho - sigma
    C = arb(amp['amplitude_upper']); den_lo = arb(cert['den_lower'])
    scaled = float(down(den_lo/(C*C)))
    t = time.time()
    Lm = restriction_loss(k, tr['theta'], tr['beta'], tr['smooth_delta'], tr['omega'], scaled, inner_cap=float(tau_m.upper()),
                          eta=1e-8, ufrac=tr['ufrac'], ratio=1.005, sum_cap=1 + eps, relative_shift=tr['relative_shift'])
    Lm_up = arb(Lm['loss_upper'])
    kp = down((arb(1)/4 + arb(tr['smooth_delta'])/2)/rho - arb('0.0001'))
    pb, bins = bad_probability(tr, tr['ufrac'], kp)
    bad = C*C*arb(pb)
    X = arb(k)*2*arb(eps)*bad/den_lo
    Q0 = arb(bd['Q0_lower']); Qp = arb(bd['Qplus_lower']); Qp_up = arb(bd['Qplus_upper']); E0 = arb(bd['E0_upper'])
    Jtot = Q0 + Qp - Lm_up
    Jp_up = (Qp_up.sqrt() + X.sqrt())**2
    E0_up = (E0.sqrt() + X.sqrt())**2
    kdef = arb(1)/50000; m0 = 1 - kdef; Kex = arb(17)/50
    p = (kdef*Kex*E0_up).sqrt()
    lhs = rho*(Jtot - kdef*(2 - kdef)*Jp_up - 2*p*m0*Jp_up.sqrt())
    margin = lhs - 2
    out = dict(k=k, Q0_lower=float(Q0.lower()), Qplus_lower=float(Qp.lower()), loss_tau_m_upper=float(Lm_up.upper()),
               amplitude_upper=amp['amplitude_upper'], pbad=pb, removed_mass_upper=float(bad.upper()), X_upper=float(X.upper()),
               Jplus_F_upper=float(Jp_up.upper()), E0_F_upper=float(E0_up.upper()), lhs_lower=float(lhs.lower()),
               margin_lower=float(margin.lower()), certified=bool(float(margin.lower()) > 0), w_m=bd['w_m'],
               criterion='rho*[J0+J+ - kdef(2-kdef)J+ - 2 m0 sqrt(kdef Kex E0) sqrt(J+)] > 2', seconds=time.time() - t)
    print(json.dumps(out, indent=1), flush=True)
    tp.with_suffix('.final.json').write_text(json.dumps(out, indent=2) + '\n')


if __name__ == '__main__':
    main(sys.argv[1])
