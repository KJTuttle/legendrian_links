"""Helpers shared by the tests."""
import json
import re

import sympy

from legendrian_links import algebra


def comparable_list_of_dicts(l):
    # Have to convert to sets of json strings as we cannot make sets of dicts in TestCase.AssertEqual
    return sorted([json.dumps({str(k): str(v) for k, v in d.items()}, sort_keys=True) for d in l])


def github_anchor(heading):
    """The anchor GitHub gives a heading: lower case, without punctuation, with - for each space."""
    return re.sub(r'[^\w\- ]', '', heading.strip().lower()).replace(' ', '-')


def solver_alone(dga, **options):
    """dga, with its augmentations found by the solver, which does not ask the rulings first whether there are any
    (aug_choice.py). For tests that check rulings, the sweep or the differential against the solver."""
    dga.aug_shortcut = None
    dga.set_augmentations(**options)
    return dga


def mod_2(expr):
    """Reduce the coefficients of a (non-commutative) polynomial mod 2."""
    return algebra.Differential(sympy.expand(expr), coeff_mod=2).expression


def at_t_equals_1(pd, expr):
    """Set every t variable of pd to 1, for comparing with values computed without base points."""
    return at_t(pd, expr, 1)


def at_t(pd, expr, value):
    """Set every t variable of pd to value."""
    return sympy.expand(sympy.sympify(expr).subs(dict.fromkeys(pd.t_symbols, value)))


def generators_by_index(pd):
    """Map k to the LCH generator {k} (the crossing at x = k) of a diagram without 1-handles."""
    return {int(str(g)[1:-1]): g for g in pd.lch_dga.symbols}


def apply_differential(expr, diff, gradings=None):
    """Apply d to a non-commutative polynomial by the Leibniz rule d(xy) = d(x)y + (-1)^{|x|} x d(y), where diff
    maps each generator to its differential. With gradings=None the signs are dropped (fine mod 2).
    Commuting factors (integers and the t variables) are coefficients: d(t) = 0 and |t| is even."""
    output = 0
    for term in sympy.Add.make_args(sympy.expand(expr)):
        commuting, non_commuting = term.args_cnc()
        coeff = sympy.Mul(*commuting)
        factors = []
        for f in non_commuting:
            base, exp = f.as_base_exp()
            factors += [base] * int(exp)
        degree_so_far = 0
        for k in range(len(factors)):
            sign = 1 if gradings is None else (-1) ** (degree_so_far % 2)
            output += sign * coeff * sympy.Mul(*factors[:k]) * diff[factors[k]] * sympy.Mul(*factors[k + 1:])
            if gradings is not None:
                degree_so_far += gradings[factors[k]]
    return sympy.expand(output)


def term_degree(term, gradings):
    """Degree of a monomial, with the gradings of its generators and t variables."""
    degree = 0
    for factor in sympy.Mul.make_args(term):
        if factor.is_number:
            continue
        base, exp = factor.as_base_exp()
        degree += gradings[base] * int(exp)
    return degree


# sympy has difficulty with equality
# https://docs.sympy.org/latest/explanation/gotchas.html#double-equals-signs

def poly_equal(p1, p2):
    return sympy.expand(p1 - p2) == 0
