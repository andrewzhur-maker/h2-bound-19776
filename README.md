# Certificate for H₂ ≤ 19 776

Andrii Zhuravlov — companion data and programs for the note
*Three primes in bounded intervals: a minorant band and H₂ ≤ 19 776* (`paper/H2_19776_paper.pdf`).

## Claim

DHL[2296, 3] holds, and the admissible 2296-tuple `data/pairs/tuple_2296_19776.txt` gives **H₂ ≤ 19 776**,
where H₂ = liminf (p_{n+2} − p_n).

The proof uses Kapila's tail-restricted, enlarged-support sieve criterion and his pair majorant
([hexagon:2610.00419v2](https://github.com/a-kapila/maths-proofs)). To these it adds one band of Stadlmann's prime minorant,
inserted through a signed Selberg inequality: Theorem 4.1 of the paper, adapted from OpenAI's *Improved short gaps between primes*, Thm. 4.5.

**Dependencies.** The result relies on Theorems A–C of the paper. These come from unrefereed preprints: OpenAI, Cor. 2.19 and
Prop. 2.21–2.22, and Stadlmann, Prop. 2. It relies on no unproved hypothesis beyond the correctness of those preprints.

Lower conditional bounds exist: Niedbala Giraudin (19 284) and Olivier (19 156, 19 136). They assume a distribution hypothesis for the sharp minorant of the H₁ ≤ 182 argument. As far as we know, 19 776 is the best bound that does not rely on such a hypothesis.

**Status and use of AI.** This work was produced with substantial assistance from an AI system (Claude, Anthropic): the scripts, the computations and the text. The adaptation of OpenAI's signed criterion to DHL[k, 3] with pair penalties (Theorem 4.1) and the exceptional-square bound (Proposition 3.4) have been checked against the sources only by AI, not yet by an independent human expert. The numerical certificate can be re-checked with `python3 scripts/check_stdlib.py`, which needs only the standard library. Corrections are welcome.

## The inequality that is certified

All quantities are in units of I(F₀). They are computed in 256-bit ball arithmetic (python-flint).

| quantity | value |
|---|---|
| Q₀⁻ (inner sizes ≤ τ = 1−ε) | 7.616174770962166 |
| Q₊⁻, Q₊⁺ (band (τ, τ′], τ′ ≤ τ_m = 0.9956844) | 0.003776831318638, 0.003778102385457 |
| E₀⁺ | 0.018665868583665 |
| support loss L(τ′) | 7.6456·10⁻⁵ |
| removed-mass term X = 2εk·bad/I⁻ | 1.37247·10⁻³ |
| minorant margin Λ(F) − 2 | ≥ 1.0479687·10⁻⁴ |
| pair bound C_pair (per long pair) | ≤ 2.0004378·10⁻⁵ |
| long pairs at D = 19 776 | 5 |
| **Λ(F) − 2 − 5·C_pair** | **≥ 4.7749·10⁻⁶ > 0** |

## Layout

```
paper/        the note (PDF + LaTeX)
data/         certificate of record (copied from the original run by scripts/collect_data.sh)
  m2_k2296.json                       trial function (Kapila's m2_fine trial, k = 2296, beta rescaled)
  m2_k2296.interval_certificate.json  quotient/denominator enclosure  (Kapila's continued/run_quotient.py)
  m2_k2296.bands.json                 band enclosures Q0, Q+, E0       (scripts/run_bands.py)
  m2_k2296.amp.json                   sharp amplitude bound C          (Kapila's focus23/moment_amplitude.py)
  m2_k2296.final.json                 support loss, removed mass, X    (final_minorant.py)
  pairs/result.json, pair_calculation.json, tuple_2296_19776.txt, long_pairs.csv
  RECHECK.txt                         final inequality evaluated on the stored data
  SHA256SUMS
scripts/
  make_trial.py      k-retargeted trial from Kapila's continued/m2_fine.json
  run_bands.py       band-resolved numerator enclosures (runs inside Kapila's bundle)
  final_minorant.py  restriction loss (Lemma 5.1), Minkowski bounds (Lemma 5.2), minorant margin (Thm 4.1)
  pairs.py           pair penalty via Kapila's four-moment majorant with fresh k = 2296 inputs; tuple selection
  check_params.py    exact checks of every parameter inequality, and the K_ex constant (Lemma 3.4)
  verify_tuple.py    independent admissibility and long-pair check (pure Python)
  recheck.py         final inequality from stored files (outward rounding of all stored floats)
  compare.py         stored vs. recomputed values
  verify_all.sh      full recomputation from scratch
  collect_data.sh    assemble data/ from a finished run
```

## How to verify

Requirements:
- Linux or WSL with Python ≥ 3.11 and `python-flint`, `numpy`, `scipy`;
- Kapila's bundle, extracted as in his repository: `certs/prime_gap_verified/prime_gap_boundary_bundle`;
- about 2 GB of free disk space.

Quick check on the stored data (seconds; the first line needs only the Python standard library):

python3 scripts/check_stdlib.py
```bash
python scripts/recheck.py data 2296
python scripts/check_params.py data/m2_k2296.json data/m2_k2296.bands.json
python scripts/verify_tuple.py data/pairs/tuple_2296_19776.txt 2296 19776 5
```

Full recomputation from Kapila's published trial (about 15–20 minutes):
```bash
bash scripts/verify_all.sh /path/to/prime_gap_boundary_bundle
```
The last line should be `CERTIFIED H_2 <= 19776`. The script writes only to `work/`, to a hard-linked scratch copy of the bundle
(every file written there is unlinked first), and copies `run_bands.py` into the bundle's `continued/` directory.

## Notes

* The stored `m2_k2296.final.json` was produced with an earlier evaluation of the criterion. That version used √(m₀J₊) where the
  correct form is m₀√J₊. `recheck.py` and the current `final_minorant.py` use the correct form. The difference in the margin is
  5·10⁻⁸.
* The pair majorant reuses Kapila's auxiliary parameters (η = 46843/40000, intercept, quartic nodes). The majorant is valid for any
  such choice. All k-dependent inputs (ten tagged power-sum CDFs, norms, removed mass) are recomputed at k = 2296.
* Fourier truncation tail < 10⁻⁵¹ and aliasing error < 2·10⁻²⁶ in the pair CDFs. Both are absorbed into the enclosures.
