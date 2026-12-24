# Stable averaged causal set d'Alembertians in every dimension, and a bounded Green function in four dimensions

**Arhan Canli** (Quantavane). Preprint, version 2.2, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. Not in Lean.

Aslanbeigi, Saravani and Sorkin ([arXiv:1403.1622](https://arxiv.org/abs/1403.1622), 2014) studied retarded, Lorentz invariant wave operators that are averages, over all sprinklings into Minkowski space, of discrete operators on causal sets. They asked whether any of these averaged operators is stable in 3+1 dimensions. **S. Kaneko found stable ones numerically (2 October 2026). A. M. Khedayr answered the question with a proof (23 November 2026). Y. Umemoto proved that six is the smallest number of layers (2 December 2026).**

This paper adds:
- a proof by hand that the family contains stable operators in every dimension D ≥ 2; for D = 3 and D ≥ 5 we know no earlier proof;
- in four dimensions, for every operator of the family whose symbol has no zero except Z = 0 (both sides of the cut included): the retarded Green function is a delta function plus a function of the proper time τ that is bounded on the whole future cone and is O(τ^(-3/2)).

It also contains one more explicit operator and a second proof of the theorem on five layers.

## Version 2.2

Version 2.2 (24 December 2026): the abstract, the list of what is not claimed and the scope below now name a later result on curved spacetimes. No theorem, proof, number or program is changed.

## Version 2.1

Version 2.1 (24 December 2026): wording only; no statement, proof, number or program is changed.

## Version 2.0
We found the works listed under "Earlier work" on 23 December 2026, after version 1.0 was public. Version 1.0 presented the question as open and Theorems 1 and 4 as new. That was wrong. Version 2.0 has a new title and abstract and gives the credit in the text and in the headings of the theorems. The mathematical statements and the proofs are unchanged.

## Earlier work
| Result | Who |
|---|---|
| stable operators with six and more layers in 3+1 dimensions, numerically | S. Kaneko, 2 October 2026, [zenodo.23091783](https://doi.org/10.5281/zenodo.23091783) |
| proof for an explicit operator with six layers, for Kaneko's operator, and for small boxes around both; bound of the Green function for each spatial momentum | A. M. Khedayr, 23 and 25 November 2026, [zenodo.24459340](https://doi.org/10.5281/zenodo.24459340), newest version [zenodo.25056533](https://doi.org/10.5281/zenodo.25056533) |
| no stable operator with five layers, a stable one with six; the spectral function takes both signs for every D ≥ 3 | Y. Umemoto, 2 December 2026, [zenodo.24748879](https://doi.org/10.5281/zenodo.24748879), version 2 [zenodo.24782221](https://doi.org/10.5281/zenodo.24782221) |
| another explicit operator with six layers, and others with up to 15 | record with the author name Claude (Anthropic), 6 December 2026, [zenodo.24885634](https://doi.org/10.5281/zenodo.24885634) |
| existence in four dimensions without a computer, for every prescribed a < 0 and with a spectral function that is positive on a prescribed interval | Y. Umemoto, 8 December 2026, [zenodo.24972372](https://doi.org/10.5281/zenodo.24972372) |
| sum rule for the integral of the spectral density | S. M. Cleary, 13 December 2026, [zenodo.25163647](https://doi.org/10.5281/zenodo.25163647) |

Aslanbeigi, Saravani and Sorkin already derived the infrared conditions, counted zeros by the argument principle, proved that the minimal operator is stable in two dimensions, and wrote the retarded Green function of an operator without zeros as a delta function plus an integral over the imaginary part of g, without a singularity on the light cone. Saravani and Aslanbeigi ([arXiv:1502.01655](https://arxiv.org/abs/1502.01655)) gave a stable operator in four dimensions in a wider class, with an extra delta function on the light cone. They also noted that without this term the spectral density cannot have one sign, and that this leads to a Hamiltonian that is not bounded from below. If you know other earlier work, please open an issue and it will be credited.

## Scope
- The results are about the average over sprinklings. Nothing is proved about the operator on a single causal set.
- Nothing is proved about a quantum theory. The spectral density takes negative values.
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

## What a reader should check
The proofs of Theorems 2 and 3 are done by hand. Theorems 1 and 4 rest in addition on `certA.py` and `certD.py`, which use ball arithmetic. `certB.py` and `certD2.py` repeat both by other methods, in double precision with explicit error terms; some constants there are grid sums enlarged by two per cent, so these two are checks and not proofs.

## Programs
Tested with Python 3.12: `pip install python-flint==0.9.0 numpy==2.5.4 scipy==1.18.1 matplotlib==3.11.2`. Each program needs a few seconds on one core and ends with a line that begins with `RESULT`.

| Program | What it does | Control |
|---|---|---|
| `certA.py` | Theorem 1, number of zeros, ball arithmetic | `certA.py 0 0`: the minimal operator, two zeros |
| `certB.py` | the same by numerical integration with error terms | `certB.py 0 0`: two zeros |
| `certD.py` | Theorem 4, chain of discs that follow a zero, ball arithmetic | `certD.py --g2 1/8`: a family that contains the stable operator, must fail |
| `certD2.py` | Theorem 4 with one curve for all operators, error terms | `certD2.py --g2 0.125`: must fail |
| `exact.py` | infrared conditions in rational arithmetic; numbers for the estimate of the fluctuations | one changed coefficient must fail |
| `defcheck.py` | numerical comparison of the definition of g with the integral used by the programs | one changed coefficient must fail |
| `figure.py` | Figure 1 and the numerical values of the spectral density | |

`run_and_check.sh` runs a program and requires the expected RESULT line in its whole output. The workflow `Checks` runs everything.

## Use of AI
Artificial intelligence was used for assistance: in finding and writing the proofs, in the programs, in the literature search, in the internal checks and in the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
