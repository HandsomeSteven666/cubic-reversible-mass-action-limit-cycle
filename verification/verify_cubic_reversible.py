#!/usr/bin/env python3
"""Exact checks for a reversible cubic mass-action system with a circular limit cycle.

Run: python verify_cubic_reversible.py
Dependency: SymPy (tested with 1.14.0).

Every proof check below uses exact rational arithmetic. No numerical ODE solver,
floating-point optimization, numerical integration, or external data is required.
The analytic justification connecting these certificates to a hyperbolic limit
cycle is given in cubic_reversible_limit_cycle.pdf / .tex.
"""

import sympy as s

R = s.Rational
x, y, u, v = s.symbols("x y u v", real=True)


def require(condition, message):
    if not condition:
        raise RuntimeError(message)


def identical(lhs, rhs, message):
    require(s.expand(lhs - rhs) == 0, message)


h = (x - 1)**2 + (y - 1)**2 - R(1, 4)
A = 3*x - 3*y - 2*x**2 + R(11, 4)*x*y + 2*y**2
b = R(1, 2) - 4*x + 5*y
c = R(1, 2) + 5*x - 15*y
P = s.expand(-A*s.diff(h, y) + h*b)
Q = s.expand(A*s.diff(h, x) + h*c)

# Each row is (left complex, right complex, forward rate, reverse rate).
# The complex (i,j) denotes i X + j Y; (0,0) denotes the zero complex.
reaction_pairs = [
    ((0, 0), (0, 1), R(7, 8), R(39, 2)),
    ((0, 0), (1, 0), R(7, 8), R(1, 4)),
    ((0, 1), (1, 0), R(7, 4), R(7, 4)),
    ((0, 2), (0, 3), R(27), R(14)),
    ((0, 2), (1, 1), R(1, 2), R(5, 2)),
    ((0, 3), (1, 2), R(1), R(19, 2)),
    ((1, 1), (1, 2), R(6), R(1, 2)),
    ((2, 0), (2, 1), R(1, 2), R(1, 2)),
    ((2, 0), (3, 0), R(9, 2), R(3)),
    ((2, 1), (3, 0), R(9), R(1)),
]

network_P = s.Integer(0)
network_Q = s.Integer(0)
edges = set()
complexes = set()
for alpha, beta, forward, reverse in reaction_pairs:
    require(alpha != beta, "Self-reaction encountered")
    require(forward > 0 and reverse > 0, "Nonpositive rate")
    for z in (alpha, beta):
        require(all(isinstance(n, int) and n >= 0 for n in z), "Invalid complex")
        require(sum(z) <= 3, "Complex exceeds degree three")
        complexes.add(z)
    for source, target, rate in ((alpha, beta, forward), (beta, alpha, reverse)):
        require((source, target) not in edges, "Duplicate directed reaction")
        edges.add((source, target))
        monomial = x**source[0] * y**source[1]
        network_P += rate * monomial * (target[0] - source[0])
        network_Q += rate * monomial * (target[1] - source[1])

require(len(complexes) == 10 and len(edges) == 20, "Network size mismatch")
require(all((target, source) in edges for source, target in edges), "Missing reverse")
require(max(sum(z) for z in complexes) == 3, "Network is not exactly cubic")
identical(network_P, P, "Reaction reconstruction failed for P")
identical(network_Q, Q, "Reaction reconstruction failed for Q")
require(s.Poly(P, x, y).total_degree() == 3, "P is not cubic")
require(s.Poly(Q, x, y).total_degree() == 3, "Q is not cubic")
print("PASS: 10 complexes; 20 positive-rate reactions; every reaction reversible")
print("PASS: maximum complex degree 3; exact reconstruction of both cubic polynomials")

K = -8*x**2 + 20*x*y - 30*y**2 - x + 21*y - 2
identical(K, s.diff(h, x)*b + s.diff(h, y)*c, "Cofactor expansion failed")
identical(s.diff(h, x)*P + s.diff(h, y)*Q, K*h, "Invariance identity failed")
print("PASS: exact invariant-curve identity grad(h) dot F = K h")

# Disk positivity certificate: h <= 0 implies A >= 867/796 > 0.
A_uv = s.expand(A.subs({x: u + 1, y: v + 1}))
h_uv = u**2 + v**2 - R(1, 4)
A_certificate = (
    -3*h_uv
    + (u + R(11, 8)*v + R(7, 8))**2
    + R(199, 64)*(v + R(43, 199))**2
    + R(867, 796)
)
identical(A_uv, A_certificate, "Disk sum-of-squares certificate failed")
require(R(199, 64) > 0 and R(867, 796) > 0, "Invalid positivity certificate")

# Derive the elementary lower-bound data from the actual polynomial.
# This ties the Cauchy-Schwarz and matrix estimates to A, rather than
# checking a separately hard-coded matrix and unrelated scalar bounds.
center = {u: 0, v: 0}
A_constant = A_uv.subs(center)
A_linear = s.Matrix([s.diff(A_uv, u).subs(center), s.diff(A_uv, v).subs(center)])
M = s.hessian(A_uv, (u, v))/2
require(A_constant == R(11, 4), "Centered constant term failed")
require(A_linear.dot(A_linear) == R(274, 16), "Linear norm identity failed")
require(M == M.T and all(not e.free_symbols for e in M), "Invalid quadratic matrix")
identical(A_uv, A_constant + (A_linear.T*s.Matrix([u, v]))[0]
          + (s.Matrix([[u, v]])*M*s.Matrix([u, v]))[0],
          "Centered quadratic decomposition failed")
require(M*M == R(377, 64)*s.eye(2), "Quadratic norm identity failed")
require(274 < R(50, 3)**2 and 377 < 20**2, "Radical bounds failed")
require(R(11, 4)-R(50, 3)/8-R(20, 32) == R(1, 24), "Lower bound arithmetic failed")
print("PASS: exact positive-speed certificate A >= 867/796 > 0 on the closed disk")
print("PASS: independent elementary disk estimate A > 1/24")

N = s.expand(A*(s.diff(b, x) + s.diff(c, y)) - b*s.diff(A, x) - c*s.diff(A, y))
N_expected = R(33, 4)*(x**2 + y**2) - R(235, 8)*x - R(51, 8)*y
N_uv_expected = R(33, 4)*(u**2 + v**2) - R(103, 8)*u + R(81, 8)*v - R(77, 4)
identical(N, N_expected, "Divergence numerator failed")
identical(N.subs({x: u+1, y: v+1}), N_uv_expected, "Translated numerator failed")
N_uv = s.Poly(s.expand(N.subs({x: u+1, y: v+1})), u, v)
radial_coefficient = N_uv.coeff_monomial(u**2)
require(N_uv.coeff_monomial(v**2) == radial_coefficient
        and N_uv.coeff_monomial(u*v) == 0 and radial_coefficient > 0,
        "Numerator has no validated radial quadratic decomposition")
N_bound_from_polynomial = (radial_coefficient*R(1, 4)
                          + abs(N_uv.coeff_monomial(u))*R(1, 2)
                          + abs(N_uv.coeff_monomial(v))*R(1, 2)
                          + N_uv.coeff_monomial(1))
N_bound = -R(91, 16)
require(N_bound_from_polynomial == N_bound and N_bound < 0,
        "Strict negativity bound failed")
print("PASS: div((b,c)/A) = N/A^2 with N <= -91/16 < 0 throughout the disk")

# On h=0, div(F)-K equals d(log A)/dt. We verify the off-curve
# identity whose restriction to h=0 proves this assertion.
div_F = s.diff(P, x) + s.diff(Q, y)
tangent_derivative = -s.diff(h, y)*s.diff(A, x) + s.diff(h, x)*s.diff(A, y)
identical(div_F - K - tangent_derivative, h*(s.diff(b, x)+s.diff(c, y)),
          "Divergence/cofactor comparison failed")
identical(s.diff(A, x)*P+s.diff(A, y)*Q,
          A*tangent_derivative+h*(b*s.diff(A, x)+c*s.diff(A, y)),
          "Derivative of log A on the orbit failed")
print("PASS: exact divergence/cofactor identities for the Floquet multiplier")
print("ALL EXACT CHECKS PASSED")
