# A reversible cubic mass-action system with a circular limit cycle

**Xiuzhi Yang** · Preprint · 30 November 2026

[Read the paper (PDF)](cubic_reversible_limit_cycle.pdf) · [LaTeX source](cubic_reversible_limit_cycle.tex)

This paper constructs a two-species mass-action network with ten reversible reaction pairs. Every complex has total stoichiometric degree at most three, and all rates are positive rationals. The induced cubic vector field has the circle `(x − 1)² + (y − 1)² = 1/4` as a hyperbolic attracting limit cycle in the positive quadrant.

This gives an affirmative answer to the cubic **existence** question in [Craciun and Erban, *Journal of Mathematical Biology* 90, 64 (2025), §6](https://doi.org/10.1007/s00285-025-02221-0). It does not determine the maximum number of cycles or claim that this cycle is globally unique. Reversibility refers to the reaction graph; detailed balance is not assumed.

## Verification

Run from the repository root:

```sh
python3 -S verification/independent_verify.py cubic_reversible_limit_cycle.tex --script verification/verify_cubic_reversible.py
```

The standard-library checker reads the displayed equations and tables directly from the LaTeX source. A separate exact check uses SymPy:

```sh
python3 -m pip install -r verification/requirements.txt
python3 verification/verify_cubic_reversible.py
```

Build the paper with `latexmk -pdf cubic_reversible_limit_cycle.tex`. Check the deposited files with `sha256sum -c SHA256SUMS.txt`.

The scripts verify the algebraic certificates and rational bounds; the analytic proof is in the paper. This preprint has not been peer reviewed. Generative AI assisted the search, drafting, and verification scripts.
