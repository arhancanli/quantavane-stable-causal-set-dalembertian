# Stable averaged causal set d'Alembertians in every dimension, and a bounded Green function in four dimensions

**Arhan Canli** (Quantavane). Preprint, version 2.3, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. Not in Lean.

Aslanbeigi, Saravani and Sorkin ([arXiv:1403.1622](https://arxiv.org/abs/1403.1622), 2014) studied retarded, Lorentz invariant wave operators that are averages, over all sprinklings into Minkowski space, of discrete operators on causal sets. They asked whether any of these averaged operators is stable in 3+1 dimensions. **S. Kaneko found stable ones numerically (2 October 2026). A. M. Khedayr answered the question with a proof (23 November 2026). Y. Umemoto proved that six is the smallest number of layers (2 December 2026).**

This paper adds:
- a proof by hand that the family contains stable operators in every dimension D ≥ 2; for D = 3 and D ≥ 5 we know no earlier proof;
- a proof by hand that the operator with the fewest layers is stable for D = 3 (known numerically since Belenchia, Benincasa and Liberati, 2014), and a proof that it is unstable for every D ≥ 4 (for D = 4 and 6 ≤ D ≤ 11 due to Khedayr; for D = 5 and D ≥ 12 we know no earlier proof; by hand for D ≥ 40, computer-assisted below). So it is stable for D = 2 and D = 3 only;
- in four dimensions, for every operator of the family whose symbol has no zero except Z = 0 (both sides of the cut included): the retarded Green function is a delta function plus a function of the proper time τ that is bounded on the whole future cone and is O(τ^(-3/2)).

It also contains one more explicit operator and a second proof of the theorem on five layers.

## Version 2.3: corrections of credit, and an added section
Version 2.3 (25 December 2026).
- **Correction.** Versions 2.0 to 2.2 named only S. Kaneko for the numbers of zeros of the minimal operators in dimensions 2 to 7. That was wrong. A. Belenchia, D. M. T. Benincasa and S. Liberati published them in 2014 ([arXiv:1411.6513](https://arxiv.org/abs/1411.6513), Table 1). The count of Y. Umemoto for D = 4, 6 and 8 (4 December 2026, [zenodo.24782221](https://doi.org/10.5281/zenodo.24782221), Appendix D.2) was missing as well.
- **Correction.** The record of A. M. Khedayr of 24 December 2026 ([zenodo.25580591](https://doi.org/10.5281/zenodo.25580591)) was missing. It proves that for 6 ≤ D ≤ 11 every operator of the family with at most floor(D/2)+4 layers is unstable, the minimal one included.
- **Added.** Theorems 5 and 6, Lemma 4, Proposition 1, Section 9 and its programs. Theorems 1 to 4, their proofs and all earlier numbers of theorems, lemmas and formulas are unchanged. The sections "Open questions" and "What rests on what" are now Sections 10 and 11.

## Version 2.2

Version 2.2 (24 December 2026): the abstract, the list of what is not claimed and the scope below now name a later result on curved spacetimes. No theorem, proof, number or program is changed.

## Version 2.1

Version 2.1 (24 December 2026): wording only; no statement, proof, number or program is changed.

## Version 2.0
We found the works listed under "Earlier work" on 23 December 2026, after version 1.0 was public. Version 1.0 presented the question as open and Theorems 1 and 4 as new. That was wrong. Version 2.0 has a new title and abstract and gives the credit in the text and in the headings of the theorems. The mathematical statements and the proofs are unchanged.

## Earlier work
| Result | Who |
|---|---|
| zeros of the minimal operators for 2 ≤ D ≤ 7, numerically: none for D = 2, 3, one pair for D = 4, 5, two pairs for D = 6, 7 | A. Belenchia, D. M. T. Benincasa, S. Liberati, 2014, [arXiv:1411.6513](https://arxiv.org/abs/1411.6513), Table 1 |
| the same numbers with growth rates, and critical dimensions for a fixed number of vanishing moments, numerically | S. Kaneko, 2 October 2026, [zenodo.23091783](https://doi.org/10.5281/zenodo.23091783) |
| one, two and four pairs of zeros of the minimal operators for D = 4, 6 and 8, numerically | Y. Umemoto, version 2, 4 December 2026, [zenodo.24782221](https://doi.org/10.5281/zenodo.24782221), Appendix D.2 |
| stable operators with six and more layers in 3+1 dimensions, numerically | S. Kaneko, 2 October 2026, [zenodo.23091783](https://doi.org/10.5281/zenodo.23091783) |
| proof for an explicit operator with six layers, for Kaneko's operator, and for small boxes around both; bound of the Green function for each spatial momentum | A. M. Khedayr, 23 and 25 November 2026, [zenodo.24459340](https://doi.org/10.5281/zenodo.24459340), newest version [zenodo.25056533](https://doi.org/10.5281/zenodo.25056533) |
| no stable operator with five layers, a stable one with six; the spectral function takes both signs for every D ≥ 3 | Y. Umemoto, 2 December 2026, [zenodo.24748879](https://doi.org/10.5281/zenodo.24748879), version 2 [zenodo.24782221](https://doi.org/10.5281/zenodo.24782221) |
| another explicit operator with six layers, and others with up to 15 | record with the author name Claude (Anthropic), 6 December 2026, [zenodo.24885634](https://doi.org/10.5281/zenodo.24885634) |
| existence in four dimensions without a computer, for every prescribed a < 0 and with a spectral function that is positive on a prescribed interval | Y. Umemoto, 8 December 2026, [zenodo.24972372](https://doi.org/10.5281/zenodo.24972372) |
| for 6 ≤ D ≤ 11 every operator with at most floor(D/2)+4 layers is unstable, the minimal one included; operators with six layers that are stable numerically for D = 5 | A. M. Khedayr, 24 December 2026, [zenodo.25580591](https://doi.org/10.5281/zenodo.25580591) |
| sum rule for the integral of the spectral density | S. M. Cleary, 13 December 2026, [zenodo.25163647](https://doi.org/10.5281/zenodo.25163647) |

Aslanbeigi, Saravani and Sorkin already derived the infrared conditions, counted zeros by the argument principle, proved that the minimal operator is stable in two dimensions, and wrote the retarded Green function of an operator without zeros as a delta function plus an integral over the imaginary part of g, without a singularity on the light cone. Saravani and Aslanbeigi ([arXiv:1502.01655](https://arxiv.org/abs/1502.01655)) gave a stable operator in four dimensions in a wider class, with an extra delta function on the light cone. They also noted that without this term the spectral density cannot have one sign, and that this leads to a Hamiltonian that is not bounded from below. If you know other earlier work, please open an issue and it will be credited.

## Scope
- The results are about the average over sprinklings. Nothing is proved about the operator on a single causal set.
- Nothing is proved about a quantum theory. The spectral density takes negative values.
- S. Kaneko asks whether the minimal operator with a fixed number of vanishing moments becomes stable again at a real dimension above its critical one. This is not decided here.
- For D ≥ 5 the smallest number of layers of a stable operator is not determined here. The total numbers of zeros of the minimal operators are numerical; only lower bounds are proved, with a computer.
- Interacting fields and curved spacetimes are not treated here. A later paper, [causal-set-stability-at-cusps](https://github.com/arhancanli/quantavane-causal-set-stability-at-cusps), proves that in curved spacetimes of dimension four the mean of every stable operator of the family, also of the one below, grows like ρ^(3/14) at simple cusps of the past light cone (Corollary 3 there).

## The explicit operator
In units with sprinkling density ρ = 1 and with V the volume of the causal interval between y and x:

□Φ(x) = a Φ(x) + ∫ over the causal past of x of e^(-V) (b₀ + b₁V + b₂V²/2! + ... + b₅V⁵/5!) Φ(y) d⁴y,

a = -15/(4√6), (b₀, ..., b₅) = (8, -97, 323, -538, 464, -160)/(2√6).

On a plane wave e^(ip·x) it acts as multiplication by g(Z), Z = p·p. A zero of g at Z ≠ 0 off the cut Z ≤ 0 gives a plane wave, with Im p timelike, that grows exponentially in time. The minimal operator, with four coefficients (4/√6)(1, -9, 16, -8), has two such zeros.

## Results
1. **Theorem 1 (computer-assisted; one more example, existence is due to Khedayr).** For the operator above g(Z) = -Z + o(Z) at 0 holds exactly, and g(Z) ≠ 0 for all Z ≠ 0, both sides of the cut included. On the cut |g(Z)| ≥ 0.44 min(|Z|, |a|).
2. **Theorem 2 (proved by hand; D = 2 and D = 4 were known).** Operators of the family with this property exist in every dimension D ≥ 2. For a given number of coefficients they form an open set.
3. **Theorem 3 (proved by hand).** For every such operator in four dimensions the retarded Green function is δ⁴(x)/a plus a bounded function of the proper time τ inside the future cone, which is O(τ^(-3/2)). The spectral density has integral -1 (sum rule of Cleary).
4. **Theorem 4 (due to Umemoto; second proof, computer-assisted, one case by hand).** With at most five layers (bₙ = 0 for all n ≥ 5) there is always a zero Z ≠ 0.
5. **Theorem 5 (proved by hand; known numerically from Belenchia, Benincasa and Liberati and from Kaneko).** For D = 3 the operator with the fewest layers, b = b₀(1, -27/8, 9/4), has no zero Z ≠ 0. So three layers are enough for D = 3.
6. **Theorem 6 (D = 4 and 6 ≤ D ≤ 11 due to Khedayr).** For every D ≥ 4 the operator with the fewest layers has a zero off the cut, so it is unstable. By hand for D ≥ 40, computer-assisted for 4 ≤ D ≤ 39.
7. **Proposition 1 (Jensen's formula).** The sum of the growth rates of all growing plane waves with spatial momentum 0 is (1/π) ∫ ln|g(-ω² + i0)/a| dω over ω > 0.

## What a reader should check
The proofs of Theorems 2, 3 and 5 are done by hand, and so is Theorem 6 for D ≥ 40. Theorems 1 and 4 rest in addition on `certA.py` and `certD.py`, and Theorem 6 for 4 ≤ D ≤ 39 on `minimal.py`; all three use ball arithmetic. `minimal2.py` repeats Theorem 6 for 4 ≤ D ≤ 40 and the count for D = 3 by rigorous integration, with the same library. `certB.py` and `certD2.py` repeat the computations for Theorems 1 and 4 by other methods, in double precision with explicit error terms; some constants there are grid sums enlarged by two per cent, so these two are checks and not proofs.

## Programs
Tested with Python 3.12: `pip install python-flint==0.9.0 numpy==2.5.4 scipy==1.18.1 matplotlib==3.11.2`. Each program needs seconds to a few minutes on one core and prints a line that begins with `RESULT`.

| Program | What it does | Control |
|---|---|---|
| `certA.py` | Theorem 1, number of zeros, ball arithmetic | `certA.py 0 0`: the minimal operator, two zeros |
| `certB.py` | the same by numerical integration with error terms | `certB.py 0 0`: two zeros |
| `certD.py` | Theorem 4, chain of discs that follow a zero, ball arithmetic | `certD.py --g2 1/8`: a family that contains the stable operator, must fail |
| `certD2.py` | Theorem 4 with one curve for all operators, error terms | `certD2.py --g2 0.125`: must fail |
| `exact.py` | infrared conditions in rational arithmetic; numbers for the estimate of the fluctuations | one changed coefficient must fail |
| `defcheck.py` | numerical comparison of the definition of g with the integral used by the programs | one changed coefficient must fail |
| `minimal.py` | Theorem 5 (check) and Theorem 6 for D = 4 to 40, power series in ball arithmetic | D = 4 and D = 5: two zeros each; for D = 3 the test for instability must fail |
| `minimal2.py` | the same by rigorous integration, for D = 3 and 4 from the definition of g | D = 4: two zeros; for D = 3 the test for instability must fail |
| `minimal_large.py` | Theorem 6 for D ≥ 40, the constants of the hand proof in ball arithmetic | D = 10 and 11 must fail |
| `closed.py` | Lemma 4 against the definition, D = 2 to 9, numerical | one changed coefficient must fail |
| `pairs.py` | lower bounds for the number of pairs of zeros, D = 4 to 12, ball arithmetic | D = 3 must give none |
| `sumrule.py` | Proposition 1 and the numbers of zeros, numerical | the sum with one zero left out must fail |
| `figure.py` | Figure 1 and the numerical values of the spectral density | |

`run_and_check.sh` runs a program and requires the expected RESULT line in its whole output. The workflow `Checks` runs everything.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
