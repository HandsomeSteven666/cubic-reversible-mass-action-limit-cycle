#!/usr/bin/env python3
"""Independent, exact manuscript audit using only Python's standard library.

No SymPy, floating-point arithmetic, numerical trajectories, or numerical
integration is used.  Run with ``python -S independent_verify.py MANUSCRIPT``.
The parser accepts only the small arithmetic grammar used in this manuscript;
unsupported notation is rejected rather than evaluated as Python.

This checks finite algebraic certificates and their stated elementary bounds.
The ODE/Green/Liouville implications remain a mathematical argument, not a
machine-checked theorem in a proof assistant.
"""

import argparse
import ast
from fractions import Fraction as F
import json
from pathlib import Path
import re

VARS = "xyuv"
ZERO_EXP = (0, 0, 0, 0)


class AuditError(Exception):
    pass


def demand(condition, message):
    if not condition:
        raise AuditError(message)


class Poly:
    """Sparse polynomial, with exact Fraction coefficients and four variables."""

    def __init__(self, terms=None):
        self.terms = {tuple(e): F(c) for e, c in (terms or {}).items() if c}

    @staticmethod
    def constant(value):
        return Poly({ZERO_EXP: F(value)})

    @staticmethod
    def variable(index):
        e = [0] * 4
        e[index] = 1
        return Poly({tuple(e): F(1)})

    @staticmethod
    def cast(value):
        return value if isinstance(value, Poly) else Poly.constant(value)

    def __add__(self, other):
        out = dict(self.terms)
        for e, c in Poly.cast(other).terms.items():
            out[e] = out.get(e, F(0)) + c
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({e: -c for e, c in self.terms.items()})

    def __sub__(self, other):
        return self + -Poly.cast(other)

    def __rsub__(self, other):
        return Poly.cast(other) + -self

    def __mul__(self, other):
        out = {}
        for e, c in self.terms.items():
            for f, d in Poly.cast(other).terms.items():
                g = tuple(a + b for a, b in zip(e, f))
                out[g] = out.get(g, F(0)) + c * d
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, other):
        scalar = Poly.cast(other).scalar()
        demand(scalar != 0, "division by zero")
        return self * (1 / scalar)

    def __pow__(self, exponent):
        exponent = Poly.cast(exponent).scalar()
        demand(exponent.denominator == 1 and exponent >= 0,
               "only nonnegative integer powers are supported")
        out = Poly.constant(1)
        for _ in range(exponent.numerator):
            out = out * self
        return out

    def __eq__(self, other):
        return self.terms == Poly.cast(other).terms

    def scalar(self):
        demand(all(e == ZERO_EXP for e in self.terms), "scalar expected")
        return self.terms.get(ZERO_EXP, F(0))

    def diff(self, index):
        out = {}
        for e, c in self.terms.items():
            if e[index]:
                f = list(e)
                f[index] -= 1
                out[tuple(f)] = c * e[index]
        return Poly(out)

    def substitute(self, replacements):
        out = Poly()
        for e, c in self.terms.items():
            term = Poly.constant(c)
            for i, n in enumerate(e):
                term = term * replacements.get(i, Poly.variable(i)) ** n
            out = out + term
        return out

    def degree(self):
        return max((sum(e) for e in self.terms), default=-1)

    def coefficient(self, **powers):
        e = tuple(powers.get(name, 0) for name in VARS)
        return self.terms.get(e, F(0))

    def serialized(self):
        return {" ".join(f"{v}^{n}" for v, n in zip(VARS, e) if n) or "1": str(c)
                for e, c in sorted(self.terms.items())}


def tex_arithmetic(source):
    """Convert only arithmetic TeX to tokens; unknown commands remain errors."""
    source = re.sub(r"\\hspace\{[^{}]*\}", "", source)
    source = source.replace(r"\notag", "").replace(r"\\", "")
    for command in (r"\left", r"\right", r"\qquad", r"\quad", r"\,", r"\!"):
        source = source.replace(command, "")
    source = source.replace("&", "").replace("{}", "")

    def atom(text, pos):
        while pos < len(text) and text[pos].isspace():
            pos += 1
        demand(pos < len(text), "missing fraction argument")
        if text[pos] != "{":
            demand(text[pos].isdigit(), "unsupported unbraced fraction argument")
            return text[pos], pos + 1
        level, end = 1, pos + 1
        while end < len(text) and level:
            if text[end] == "{":
                level += 1
            elif text[end] == "}":
                level -= 1
            end += 1
        demand(level == 0, "unclosed fraction argument")
        return text[pos + 1:end - 1], end

    while True:
        match = re.search(r"\\(?:t?frac)", source)
        if match is None:
            break
        numerator, pos = atom(source, match.end())
        denominator, end = atom(source, pos)
        replacement = "((" + tex_arithmetic(numerator) + ")/(" + tex_arithmetic(denominator) + "))"
        source = source[:match.start()] + replacement + source[end:]
    source = source.replace("{", "(").replace("}", ")")
    return source.strip().rstrip(".,")


def parse_poly(source, extra=None):
    source = tex_arithmetic(source)
    tokens = re.findall(r"\d+|[xyuvh]|[-+*/^()]", source)
    demand("".join(tokens) == re.sub(r"\s+", "", source),
           f"unsupported arithmetic notation: {source!r}")
    env = {name: Poly.variable(i) for i, name in enumerate(VARS)}
    env.update(extra or {})
    pos = 0

    def peek():
        return tokens[pos] if pos < len(tokens) else None

    def atom():
        nonlocal pos
        token = peek()
        demand(token is not None, "unexpected end of expression")
        pos += 1
        if token.isdigit():
            return Poly.constant(int(token))
        if token in env:
            return env[token]
        if token == "(":
            value = expression()
            demand(peek() == ")", "unclosed parenthesis")
            pos += 1
            return value
        raise AuditError(f"unexpected arithmetic token: {token!r}")

    def unary():
        nonlocal pos
        if peek() in ("+", "-"):
            sign = peek()
            pos += 1
            value = unary()
            return value if sign == "+" else -value
        value = atom()
        if peek() == "^":
            pos += 1
            value = value ** atom()
        return value

    def term():
        nonlocal pos
        value = unary()
        while peek() not in (None, "+", "-", ")"):
            operator = peek()
            if operator in ("*", "/"):
                pos += 1
            else:
                operator = "*"
            rhs = unary()
            value = value / rhs if operator == "/" else value * rhs
        return value

    def expression():
        nonlocal pos
        value = term()
        while peek() in ("+", "-"):
            operator = peek()
            pos += 1
            rhs = term()
            value = value + rhs if operator == "+" else value - rhs
        return value

    out = expression()
    demand(pos == len(tokens), "unconsumed arithmetic tokens")
    return out


def capture(pattern, source, label):
    matches = list(re.finditer(pattern, source, re.S))
    demand(len(matches) == 1, f"expected exactly one {label}, found {len(matches)}")
    return matches[0]


def labeled_equation(tex, label):
    return capture(r"\\begin\{equation\}\\label\{" + re.escape(label) +
                   r"\}(.*?)\\end\{equation\}", tex, label).group(1)


def tabular_before_label(tex, label):
    marker = r"\label{" + label + "}"
    demand(tex.count(marker) == 1, f"missing or duplicate table label {label}")
    end = tex.index(marker)
    start = tex.rfind(r"\begin{tabular}", 0, end)
    demand(start >= 0, f"missing tabular for {label}")
    finish = tex.index(r"\end{tabular}", start)
    demand(finish < end, f"table structure wrong for {label}")
    return tex[start:finish]


def complex_from_tex(text):
    text = re.sub(r"\s+", "", text)
    if text == r"\varnothing":
        return (0, 0)
    counts = {"X": 0, "Y": 0}
    for term in text.split("+"):
        match = re.fullmatch(r"(\d*)([XY])", term)
        demand(match is not None, f"unsupported complex {text!r}")
        count = int(match.group(1) or 1)
        demand(count > 0, "nonpositive stoichiometric coefficient")
        counts[match.group(2)] += count
    return counts["X"], counts["Y"]


def ast_integer(node):
    if isinstance(node, ast.Constant) and type(node.value) is int:
        return node.value
    if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
        value = ast_integer(node.operand)
        return value if isinstance(node.op, ast.UAdd) else -value
    raise AuditError("unsupported integer expression in script")


def extract_script_inputs(script):
    """Read selected candidate-script expressions without importing/executing it."""
    tree = ast.parse(script)
    env = {name: Poly.variable(i) for i, name in enumerate(VARS)}
    selected = {"h", "A", "b", "c", "P", "Q", "K", "A_uv", "h_uv",
                "A_certificate", "N", "N_expected", "N_uv_expected", "N_bound"}

    def evaluate(node):
        if isinstance(node, ast.Constant) and type(node.value) is int:
            return Poly.constant(node.value)
        if isinstance(node, ast.Name) and node.id in env:
            return env[node.id]
        if isinstance(node, ast.UnaryOp) and isinstance(node.op, (ast.UAdd, ast.USub)):
            value = evaluate(node.operand)
            return value if isinstance(node.op, ast.UAdd) else -value
        if isinstance(node, ast.BinOp):
            left, right = evaluate(node.left), evaluate(node.right)
            if isinstance(node.op, ast.Add):
                return left + right
            if isinstance(node.op, ast.Sub):
                return left - right
            if isinstance(node.op, ast.Mult):
                return left * right
            if isinstance(node.op, ast.Div):
                return left / right
            if isinstance(node.op, ast.Pow):
                return left ** right
        if isinstance(node, ast.Call):
            if isinstance(node.func, ast.Name) and node.func.id == "R":
                return Poly.constant(F(*[ast_integer(a) for a in node.args]))
            if isinstance(node.func, ast.Attribute):
                if isinstance(node.func.value, ast.Name) and node.func.value.id == "s":
                    if node.func.attr == "expand":
                        demand(len(node.args) == 1, "unexpected expand arity")
                        return evaluate(node.args[0])
                    if node.func.attr == "diff":
                        demand(len(node.args) == 2 and isinstance(node.args[1], ast.Name),
                               "unexpected differentiation syntax")
                        return evaluate(node.args[0]).diff(VARS.index(node.args[1].id))
                if node.func.attr == "subs":
                    demand(len(node.args) == 1 and isinstance(node.args[0], ast.Dict),
                           "unexpected substitution syntax")
                    replacements = {}
                    for key, value in zip(node.args[0].keys, node.args[0].values):
                        demand(isinstance(key, ast.Name) and key.id in VARS, "unsupported substitution key")
                        replacements[VARS.index(key.id)] = evaluate(value)
                    return evaluate(node.func.value).substitute(replacements)
        raise AuditError("unsupported selected script arithmetic: " + ast.dump(node))

    reactions = None
    for node in tree.body:
        if not isinstance(node, ast.Assign) or len(node.targets) != 1 or not isinstance(node.targets[0], ast.Name):
            continue
        name = node.targets[0].id
        if name in selected:
            env[name] = evaluate(node.value)
        elif name == "reaction_pairs":
            demand(isinstance(node.value, ast.List), "script reaction_pairs must be a literal list")
            reactions = []
            for row in node.value.elts:
                demand(isinstance(row, ast.Tuple) and len(row.elts) == 4, "invalid script reaction row")
                alpha, beta = [tuple(ast_integer(n) for n in item.elts) for item in row.elts[:2]]
                kf, kr = [evaluate(item).scalar() for item in row.elts[2:]]
                reactions.append((alpha, beta, kf, kr))
    demand(reactions is not None, "missing script reaction data")
    demand(selected <= env.keys(), "missing selected script polynomial definitions")
    return env, reactions


def verify(tex, script=None):
    checks = []

    def check(condition, message):
        demand(condition, message)
        checks.append(message)

    h = parse_poly(capture(r"h\(x,y\)&=(.*?)\\label\{eq:h\}", tex, "h definition").group(1))
    A = parse_poly(capture(r"A\(x,y\)&=(.*?)\\label\{eq:A\}", tex, "A definition").group(1))
    bc = capture(r"b\(x,y\)&=(.*?),\\qquad\s*c\(x,y\)=(.*?)\\label\{eq:bc\}", tex, "b,c definitions")
    b, c = parse_poly(bc.group(1)), parse_poly(bc.group(2))
    P = parse_poly(capture(r"P=\{\}&(.*?)\\label\{eq:P\}", tex, "expanded P").group(1))
    Q = parse_poly(capture(r"Q=\{\}&(.*?)\\label\{eq:Q\}", tex, "expanded Q").group(1))
    x, y, u, v = [Poly.variable(i) for i in range(4)]
    check(h == (x - 1) ** 2 + (y - 1) ** 2 - F(1, 4), "circle equation and radius")
    check(P == -A * h.diff(1) + h * b, "printed P equals factorized field")
    check(Q == A * h.diff(0) + h * c, "printed Q equals factorized field")
    check(P.degree() == Q.degree() == 3, "both printed vector-field components have degree three")

    rows = re.findall(r"^\$(.*?)\\rightleftharpoons(.*?)\$\s*&\s*\$(.*?)\$\s*&\s*\$(.*?)\$\\\\",
                      tabular_before_label(tex, "tab:network"), re.M)
    check(len(rows) == 10, "ten reaction pairs parsed directly from manuscript")
    reactions, edges, complexes = [], set(), set()
    network_P, network_Q = Poly(), Poly()
    for left, right, k1, k2 in rows:
        alpha, beta = complex_from_tex(left), complex_from_tex(right)
        forward, reverse = parse_poly(k1).scalar(), parse_poly(k2).scalar()
        demand(alpha != beta, "self reaction")
        demand(forward > 0 and reverse > 0, "nonpositive reaction rate")
        for z in (alpha, beta):
            demand(sum(z) <= 3, "complex degree exceeds three")
            complexes.add(z)
        for source, target, rate in ((alpha, beta, forward), (beta, alpha, reverse)):
            demand((source, target) not in edges, "duplicate directed reaction")
            edges.add((source, target))
            monomial = x ** source[0] * y ** source[1]
            network_P = network_P + monomial * rate * (target[0] - source[0])
            network_Q = network_Q + monomial * rate * (target[1] - source[1])
        reactions.append((alpha, beta, forward, reverse))
    check(len(complexes) == 10 and len(edges) == 20, "ten complexes and twenty distinct directed reactions")
    check(all((t, s) in edges for s, t in edges), "every directed reaction has its reverse")
    check(max(map(sum, complexes)) == 3, "maximum complex degree is exactly three")
    check(network_P == P and network_Q == Q, "reaction sums equal printed P and Q")
    components, unseen = [], set(complexes)
    while unseen:
        component, todo = set(), {min(unseen)}
        while todo:
            node = todo.pop()
            if node in component:
                continue
            component.add(node)
            todo.update(t for s, t in edges if s == node and t not in component)
        unseen -= component
        components.append(component)
    check(sorted(map(len, components)) == [3, 3, 4], "three linkage classes with sizes three, three, four")

    coefficient_rows = re.findall(r"^\$(.*?)\$\s*&\s*\$(.*?)\$\s*&\s*\$(.*?)\$\\\\",
                                 tabular_before_label(tex, "tab:coefficients"), re.M)
    check(len(coefficient_rows) == 10, "ten coefficient-table rows parsed")
    table_P, table_Q, monomials = Poly(), Poly(), set()
    for monomial, p_value, q_value in coefficient_rows:
        mono = parse_poly(monomial)
        demand(len(mono.terms) == 1 and next(iter(mono.terms.values())) == 1,
               "table source must be a unit-coefficient monomial")
        exponent = next(iter(mono.terms))
        demand(exponent not in monomials, "duplicate source monomial in table")
        monomials.add(exponent)
        table_P = table_P + mono * parse_poly(p_value).scalar()
        table_Q = table_Q + mono * parse_poly(q_value).scalar()
    check(table_P == P and table_Q == Q, "appendix coefficient table equals printed P and Q")

    K = parse_poly(labeled_equation(tex, "eq:K").split("=", 1)[1])
    check(K == h.diff(0) * b + h.diff(1) * c, "printed cofactor equals gradient(h) dot (b,c)")
    check(h.diff(0) * P + h.diff(1) * Q == K * h, "exact invariant-circle identity")
    centered = {0: u + 1, 1: v + 1}
    A_uv, h_uv = A.substitute(centered), h.substitute(centered)
    A_centered = parse_poly(labeled_equation(tex, "eq:Acentered").split("=", 1)[1])
    check(A_uv == A_centered, "printed centered A equals translation of A")
    sos_tex = labeled_equation(tex, "eq:Asos").split("=", 1)[1].split(r"\qquad", 1)[0]
    sos = parse_poly(sos_tex, {"h": h_uv})
    check(A_uv == sos, "printed sum-of-squares certificate is an exact identity")
    # Connect every sign and coefficient of the positivity bound to that identity.
    expected_sos = (-3 * h_uv + (u + F(11, 8) * v + F(7, 8)) ** 2
                    + F(199, 64) * (v + F(43, 199)) ** 2 + F(867, 796))
    check(sos == expected_sos, "sum-of-squares polynomial matches the audited positive decomposition")
    check(F(199, 64) > 0 and F(867, 796) > 0 and -3 < 0,
          "sum-of-squares signs prove A >= 867/796 on h <= 0")

    # Derive the main proof's elementary estimate from the actual A coefficients.
    a0, lu, lv = A_uv.coefficient(), A_uv.coefficient(u=1), A_uv.coefficient(v=1)
    m11, m12, m22 = A_uv.coefficient(u=2), A_uv.coefficient(u=1, v=1) / 2, A_uv.coefficient(v=2)
    check(A_uv == a0 + lu * u + lv * v + m11 * u ** 2 + 2 * m12 * u * v + m22 * v ** 2,
          "elementary estimate uses all coefficients of actual centered A")
    matrix_tex = capture(r"M=\\begin\{pmatrix\}(.*?)\\end\{pmatrix\}", tex, "displayed M").group(1)
    matrix = [[parse_poly(item).scalar() for item in row.split("&")]
              for row in matrix_tex.split(r"\\")]
    check(matrix == [[m11, m12], [m12, m22]], "displayed symmetric matrix is derived from actual quadratic coefficients")
    msq = [[sum(matrix[i][k] * matrix[k][j] for k in range(2)) for j in range(2)] for i in range(2)]
    check(msq == [[F(377, 64), F(0)], [F(0), F(377, 64)]], "derived quadratic matrix has exact squared norm 377/64")
    check(lu * lu + lv * lv == F(274, 16), "actual linear coefficients have squared norm 274/16")
    radius_squared = F(1, 4)
    linear_bound, quadratic_bound = F(25, 12), F(5, 8)
    check((lu * lu + lv * lv) * radius_squared < linear_bound ** 2,
          "actual linear contribution is strictly bounded by 25/12 on the disk")
    check(msq[0][0] * radius_squared ** 2 < quadratic_bound ** 2,
          "actual quadratic contribution magnitude is strictly bounded by 5/8 on the disk")
    check(a0 - linear_bound - quadratic_bound == F(1, 24), "derived elementary lower bound is A > 1/24")
    check(F(1) - F(1, 2) > 0, "disk is contained in strictly positive quadrant")

    N = A * (b.diff(0) + c.diff(1)) - b * A.diff(0) - c * A.diff(1)
    N_printed = parse_poly(labeled_equation(tex, "eq:N").split("=", 1)[1])
    N_uv = N.substitute(centered)
    N_centered = parse_poly(labeled_equation(tex, "eq:Ncentered").split("=", 1)[1])
    check(N == N_printed, "printed divergence numerator equals derived numerator")
    check(N_uv == N_centered, "printed centered divergence numerator equals actual translation")
    n0, nu, nv = N_uv.coefficient(), N_uv.coefficient(u=1), N_uv.coefficient(v=1)
    n2 = N_uv.coefficient(u=2)
    check(n2 >= 0 and N_uv == n0 + nu * u + nv * v + n2 * (u ** 2 + v ** 2),
          "negativity estimate uses all coefficients of actual centered N")
    N_bound = n0 + (abs(nu) + abs(nv)) * F(1, 2) + n2 * radius_squared
    check(N_bound == -F(91, 16) and N_bound < 0, "derived disk bound is N <= -91/16 < 0")

    div_F = P.diff(0) + Q.diff(1)
    tangent_derivative = -h.diff(1) * A.diff(0) + h.diff(0) * A.diff(1)
    check(div_F - K - tangent_derivative == h * (b.diff(0) + c.diff(1)),
          "divergence/cofactor off-curve identity")
    check(A.diff(0) * P + A.diff(1) * Q == A * tangent_derivative + h * (b * A.diff(0) + c * A.diff(1)),
          "orbital derivative identity needed for log(A)")

    if script is not None:
        inputs, script_reactions = extract_script_inputs(script)
        check(script_reactions == reactions, "candidate-script reaction inputs equal manuscript table")
        expected = {"h": h, "A": A, "b": b, "c": c, "P": P, "Q": Q, "K": K,
                    "A_uv": A_uv, "h_uv": h_uv, "A_certificate": sos,
                    "N": N, "N_expected": N, "N_uv_expected": N_uv,
                    "N_bound": Poly.constant(N_bound)}
        for name, value in expected.items():
            check(inputs[name] == value, f"candidate-script {name} matches independently derived manuscript value")

    return {
        "status": "PASS",
        "check_count": len(checks),
        "checks": checks,
        "reaction_pair_count": len(reactions),
        "complex_count": len(complexes),
        "directed_reaction_count": len(edges),
        "linkage_classes": [sorted(component) for component in components],
        "coefficients": {"P": P.serialized(), "Q": Q.serialized(), "K": K.serialized(),
                         "A_centered": A_uv.serialized(), "N_centered": N_uv.serialized()},
        "derived_bounds": {"A_sos_lower_bound": "867/796", "A_elementary_strict_lower_bound": "1/24",
                           "N_upper_bound": str(N_bound), "linear_norm_squared": str(lu * lu + lv * lv),
                           "quadratic_norm_squared": str(msq[0][0])},
        "scope": "Exact algebraic and elementary-bound verification; analytic theorems are not formally mechanized."
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manuscript", type=Path)
    parser.add_argument("--script", type=Path, help="also read selected original-script inputs using ast, without executing it")
    parser.add_argument("--json-output", type=Path)
    args = parser.parse_args()
    try:
        result = verify(args.manuscript.read_text(), args.script.read_text() if args.script else None)
    except (AuditError, ValueError, IndexError, KeyError) as exc:
        result = {"status": "FAIL", "error": str(exc)}
    rendered = json.dumps(result, indent=2) + "\n"
    if args.json_output:
        args.json_output.write_text(rendered)
    print(rendered, end="")
    return 0 if result["status"] == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
