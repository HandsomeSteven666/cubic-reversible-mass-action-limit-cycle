# An Algebraic Limit Cycle in a Reversible Cubic Mass-Action System

[Citable preprint on Zenodo (DOI: 10.5281/zenodo.24720812)](https://doi.org/10.5281/zenodo.24720812)

**Xiuzhi Yang** · English preprint, version 2.0 · 1 December 2026

[Paper (PDF)](cubic_reversible_limit_cycle.pdf) · [LaTeX source](cubic_reversible_limit_cycle.tex) · [Reproduction package](cubic_reversible_limit_cycle_support.zip)

The paper constructs a two-species network with ten reversible reaction pairs. All complexes have total degree at most three, and all rates are positive rationals. Its cubic vector field has the circle `(x − 1)² + (y − 1)² = 1/4` as a hyperbolic attracting algebraic limit cycle in the positive quadrant.

This answers the cubic existence question posed by [Craciun and Erban, *Journal of Mathematical Biology* 90, article 64 (2025), §6](https://doi.org/10.1007/s00285-025-02221-0). The ten-pair minimality result concerns reversible realizations of this particular vector field under the stated degree bound. The uniqueness result concerns periodic orbits wholly contained in the disk of radius 39/50 about (1,1); it is not a global uniqueness claim or an upper bound for the entire class.

## Reproduction

Extract the reproduction package into its own directory. From there:

```sh
sha256sum -c SHA256SUMS.txt
python3 -S verification/independent_verify.py cubic_reversible_limit_cycle.tex --script verification/verify_cubic_reversible.py
python3 -m pip install -r verification/requirements.txt
python3 verification/verify_cubic_reversible.py
latexmk -pdf cubic_reversible_limit_cycle.tex
```

The scripts verify the rational identities and inequalities. The analytic proof is in the paper. ChatGPT assisted the derivations and preparation. This preprint has not been peer reviewed.
