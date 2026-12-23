# A stable averaged causal set d'Alembertian in four dimensions

**Arhan Canli** (Quantavane). Preprint, version 1.0, 23 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. Not in Lean.

Aslanbeigi, Saravani and Sorkin ([arXiv:1403.1622](https://arxiv.org/abs/1403.1622), 2014) studied retarded, Lorentz invariant wave operators that are averages, over all sprinklings into Minkowski space, of discrete operators on causal sets. They asked whether any of these averaged operators is stable in 3+1 dimensions. We show that some are.

**Scope first.**
- The results are about the average over sprinklings. Nothing is proved about the operator on a single causal set.
- Nothing is proved about a quantum theory. The spectral density takes negative values, as Saravani and Aslanbeigi had already noted for operators of this type.
- Interacting fields and curved spacetimes are not treated.

## The operator
In units with sprinkling density ρ = 1 and with V the volume of the causal interval between y and x:

□Φ(x) = a Φ(x) + ∫ over the causal past of x of e^(-V) (b₀ + b₁V + b₂V²/2! + ... + b₅V⁵/5!) Φ(y) d⁴y,

a = -15/(4√6), (b₀, ..., b₅) = (8, -97, 323, -538, 464, -160)/(2√6).

On a plane wave e^(ip·x) it acts as multiplication by g(Z), Z = p·p. A zero of g at Z ≠ 0 off the cut Z ≤ 0 gives a plane wave, with Im p timelike, that grows exponentially in time. The minimal operator, with four coefficients (4/√6)(1, -9, 16, -8), has two such zeros.

## Results
1. **Theorem 1 (computer-assisted).** For the operator above g(Z) = -Z + o(Z) at 0 holds exactly, and g(Z) ≠ 0 for all Z ≠ 0, both sides of the cut included. On the cut |g(Z)| ≥ 0.44 min(|Z|, |a|).
2. **Theorem 2 (proved by hand).** Operators of the family with this property exist in every dimension D ≥ 2. For a given number of coefficients they form an open set.
3. **Theorem 3 (proved by hand).** For every such operator in four dimensions the retarded Green function is δ⁴(x)/a plus a bounded function of the proper time τ inside the future cone, which is O(τ^(-3/2)). The spectral density has integral -1, so it takes negative values.
4. **Theorem 4 (computer-assisted; one case by hand).** With at most five layers (bₙ = 0 for all n ≥ 5) there is always a zero Z ≠ 0. So six is the smallest number of layers in 3+1 dimensions.

## Earlier work
Aslanbeigi, Saravani and Sorkin already derived the infrared conditions, counted zeros by the argument principle, and wrote the retarded Green function of an operator without zeros as a delta function plus an integral over the imaginary part of g, without a singularity on the light cone. Theorem 3 adds the bound for all τ, the decay and the integral of the spectral density.

Saravani and Aslanbeigi ([arXiv:1502.01655](https://arxiv.org/abs/1502.01655)) gave a stable operator in four dimensions in a wider class, with an extra delta function on the light cone. They also noted that without this term the spectral density cannot have one sign, and that this leads to a Hamiltonian that is not bounded from below. That obstacle remains. If you know an earlier answer to the question, please open an issue and it will be credited.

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
