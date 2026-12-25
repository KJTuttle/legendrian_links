"""Tests of the RSFT DGA (Avdek's planar diagram algebra, arXiv:2205.13031).

The worked examples are written out below; the polyfillable link is from his section 6.5.
Differentials are compared as sets of monomials, each monomial a tuple of generator names such as ('{2,4}', '{1}'),
so the tests do not depend on how the code stores words. The empty tuple is the constant term 1. Coefficients
are mod 2, so a monomial is either in the differential or not.
"""
import logging
import math
import re

import pytest
import sympy

import legendrian_links as ll
from legendrian_links.data import LINKS

logging.disable(logging.CRITICAL)


# Links in links.json whose RSFT DGA builds in about a second or less. The others are single-component knots
# whose RSFT DGA is the Chekanov-Eliashberg DGA, and take up to 10 seconds each.
QUICK_LINKS = [
    'm10_132_v', 'm10_132_nv', 'm3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2', 'polyfillable', 'poly_double_trefoil',
    'K9_46', 'K10_140_2', 'K11n139', 'K14n8579', 'K14n12406', 'm8_21',
]

# Links where d^2 = 0 fails in the tensor algebra T(V) and holds in the commutative quotient.
TENSOR_D_SQUARED_FAILURES = {'poly_double_trefoil'}


def link_args(name):
    data = LINKS[name]
    return {'n_strands': data['n_strands'], 'front_crossings': data['front_crossings']}


def build_rsft(lazy_augs=True, rsft_algebra='tensor', **kwargs):
    """The worked examples are differentials in the tensor algebra T(V), so the tests default to it."""
    pd = ll.PlatDiagram(rsft_algebra=rsft_algebra, **kwargs)
    pd.set_rsft(lazy_augs=lazy_augs, lazy_bilin=lazy_augs)
    return pd


# --- Comparing differentials ---------------------------------------------------------------------------------------

def parse_terms(text):
    """'1 + {1} + {2,4}{1}' -> {(), ('{1}',), ('{2,4}', '{1}')}. '0' is the empty set."""
    terms = set()
    for term in text.split('+'):
        term = term.strip()
        if term == '0':
            continue
        if term == '1':
            terms.add(())
        else:
            terms.add(tuple(re.findall(r'\{[^}]*\}', term)))
    return terms


def expression_terms(expr):
    """Monomials with odd coefficient of a sympy expression in non-commuting generators, as tuples of names."""
    counts = {}
    for term in sympy.Add.make_args(sympy.expand(sympy.sympify(expr))):
        if term == 0:
            continue
        commuting, non_commuting = term.args_cnc()
        coeff = 1
        names = []
        for f in commuting + non_commuting:
            if f.is_number:
                coeff *= int(f)
                continue
            base, exp = f.as_base_exp()
            names += [str(base)] * int(exp)
        key = tuple(names)
        counts[key] = counts.get(key, 0) + coeff
    return {k for k, v in counts.items() if v % 2}


def differential_terms(pd):
    """Map each RSFT generator name to the set of monomials of its differential."""
    return {str(g): expression_terms(d.expression) for g, d in pd.rsft_dga.differentials.items()}


def gradings_by_name(pd):
    return {str(g): g.grading for g in pd.rsft_generators}


def check_example(pd, expected):
    """expected maps generator name -> (grading, differential as text). Also checks there are no other generators."""
    self_terms = differential_terms(pd)
    gradings = gradings_by_name(pd)
    assert set(gradings) == set(expected)
    for name, (grading, d) in expected.items():
        assert gradings[name] == grading, name
        assert self_terms[name] == parse_terms(d), name


# --- d^2 in the tensor and commutative algebras --------------------------------------------------------------------

def d_squared_terms(pd, commutative):
    """Map generator name -> monomials of d(d(g)) mod 2, with factors sorted if commutative. Mod 2 the signs of the
    Leibniz rule do not matter, and in the commutative quotient a monomial is its multiset of factors."""
    diff = {str(g): expression_terms(d.expression) for g, d in pd.rsft_dga.differentials.items()}
    output = {}
    for g, terms in diff.items():
        counts = {}
        for term in terms:
            for k, factor in enumerate(term):
                for replacement in diff[factor]:
                    new_term = term[:k] + replacement + term[k + 1:]
                    if commutative:
                        new_term = tuple(sorted(new_term))
                    counts[new_term] = counts.get(new_term, 0) + 1
        output[g] = {t for t, c in counts.items() if c % 2}
    return output


def bad_generators(pd, commutative):
    return sorted(g for g, terms in d_squared_terms(pd, commutative).items() if terms)


# --- Worked examples -----------------------------------------------------------------------------------------------

HOPF = {
    '{3}': (1, '0'),
    '{4}': (1, '0'),
    '{1,2}': (1, '1'),
    '{2,1}': (1, '1'),
}


def test_hopf_link():
    pd = build_rsft(n_strands=4, front_crossings=[1, 1])
    check_example(pd, HOPF)
    assert bad_generators(pd, commutative=False) == []


def test_hopf_link_with_orientation_flip():
    pd = build_rsft(n_strands=4, front_crossings=[1, 1], orientation_flips=[True, False])
    assert bad_generators(pd, commutative=False) == []


def test_hopf_link_constant_comes_from_two_positive_corner_disk():
    pd = build_rsft(n_strands=4, front_crossings=[1, 1])
    two_positive = [
        sorted((c.chord.x, c.corner) for c in d.disk_corners)
        for d in pd.disks if len(d.pos_corners) == 2 and len(d.disk_corners) == 2
    ]
    assert [(1, 'l'), (2, 'r')] in two_positive


def test_trefoil():
    pd = build_rsft(n_strands=4, front_crossings=[1, 1, 1])
    d = differential_terms(pd)
    assert d['{4}'] == parse_terms('1 + {1} + {1}{2}{3} + {3}')
    assert d['{5}'] == parse_terms('1 + {1} + {3} + {3}{2}{1}')
    for name in ['{1}', '{2}', '{3}']:
        assert d[name] == set()


# Avdek section 6.5. Avdek's names: l1 = {1}, l2 = {6}, l3 = {7}, l4 = {9}, l5 = {10}, l^{2,2} = {8},
# l^{1,2}_1 = {2}, l^{1,2}_2 = {3}, l^{2,1}_1 = {4}, l^{2,1}_2 = {5}.
POLYFILLABLE = {
    '{1}': (0, '0'),
    '{6}': (0, '0'),
    '{7}': (0, '0'),
    '{8}': (1, '0'),
    '{9}': (1, '1 + {1} + {1}{6}{7} + {7}'),
    '{10}': (1, '1 + {1} + {7} + {7}{6}{1}'),
    '{2,4}': (0, '0'),
    '{4,2}': (0, '0'),
    '{2,5}': (1, '1 + {2,4}{1}'),
    '{3,4}': (1, '1 + {2,4}{1}'),
    '{3,5}': (2, '{2,5}{1} + {3,4}{1}'),
    '{4,3}': (1, '1 + {4,2}{1}'),
    '{5,2}': (1, '1 + {1}{4,2}'),
    '{5,3}': (2, '{1}{4,3} + {5,2}{1}'),
}
POLYFILLABLE_ARGS = {'n_strands': 6, 'front_crossings': [3, 1, 2, 2, 1, 3, 3]}


def test_polyfillable():
    pd = build_rsft(**POLYFILLABLE_ARGS)
    check_example(pd, POLYFILLABLE)
    assert bad_generators(pd, commutative=False) == []


@pytest.fixture(scope='module')
def polyfillable_with_augs():
    return build_rsft(lazy_augs=False, spec_poly=True, **POLYFILLABLE_ARGS)


def test_polyfillable_augmentations(polyfillable_with_augs):
    """Avdek Table 2: exactly three augmentations."""
    dga = polyfillable_with_augs.rsft_dga
    names = ['{1}', '{6}', '{7}', '{2,4}', '{4,2}']
    values = sorted(tuple(int(aug[s]) for name in names for s in aug if str(s) == name) for aug in dga.augmentations)
    assert values == sorted([(1, 1, 0, 1, 1), (1, 0, 0, 1, 1), (1, 1, 1, 1, 1)])


def test_polyfillable_spectral_polynomials(polyfillable_with_augs):
    """Avdek's (1+x)y P with P = 2 + 2t when i = j and P = 1 + t when i != j."""
    dga = polyfillable_with_augs.rsft_dga
    p, q, r = sympy.symbols('p q r')
    for (i, j), poly in dga.bilin_polys.items():
        expected = (2 if i == j else 1) * (1 + r) * p * (1 + q)
        assert sympy.expand(poly - expected) == 0, (i, j)


# Chords 7, 8, 9 are pure on components 0, 1, 2. Mixed chords (bottom -> top component):
# 1: 1->0, 2: 2->1, 3: 2->0, 4: 0->2, 5: 1->2, 6: 0->1.
UNKNOT_3_COPY = {
    '{7}': (1, '0'),
    '{8}': (1, '0'),
    '{9}': (1, '0'),
    '{1,6}': (1, '1'),
    '{6,1}': (1, '1'),
    '{2,5}': (1, '1'),
    '{5,2}': (1, '1'),
    '{3,4}': (1, '1'),
    '{4,3}': (1, '1'),
    '{1,4,2}': (1, '0'),
    '{2,1,4}': (1, '0'),
    '{4,2,1}': (1, '0'),
    '{3,6,5}': (3, '{1,6}{2,5} + {3,4}{1,6} + {3,4}{2,5}'),
    '{5,3,6}': (3, '{4,3}{1,6} + {5,2}{1,6} + {5,2}{4,3}'),
    '{6,5,3}': (3, '{2,5}{4,3} + {6,1}{2,5} + {6,1}{4,3}'),
}


def test_unknot_3_copy():
    pd = build_rsft(n_strands=2, front_crossings=[], n_copy=3)
    check_example(pd, UNKNOT_3_COPY)
    assert bad_generators(pd, commutative=False) == []


# --- Structural tests ----------------------------------------------------------------------------------------------

EXTRA_LINKS = {
    'hopf': {'n_strands': 4, 'front_crossings': [1, 1]},
    'trefoil': {'n_strands': 4, 'front_crossings': [1, 1, 1]},
    'unknot_2_copy': {'n_strands': 2, 'front_crossings': [], 'n_copy': 2},
    'unknot_3_copy': {'n_strands': 2, 'front_crossings': [], 'n_copy': 3},
    'hopf_2_copy': {'n_strands': 4, 'front_crossings': [1, 1], 'n_copy': 2},
    'trefoil_2_copy': {'n_strands': 4, 'front_crossings': [1, 1, 1], 'n_copy': 2},
}
EXTRA_TENSOR_D_SQUARED_FAILURES = {'hopf_2_copy', 'trefoil_2_copy'}

_CACHE = {}


def quick_link(name):
    if name not in _CACHE:
        args = EXTRA_LINKS[name] if name in EXTRA_LINKS else link_args(name)
        _CACHE[name] = build_rsft(**args)
    return _CACHE[name]


ALL_QUICK = QUICK_LINKS + list(EXTRA_LINKS)


@pytest.mark.parametrize('name', ALL_QUICK)
def test_commutative_d_squared(name):
    assert bad_generators(quick_link(name), commutative=True) == []


@pytest.mark.parametrize('name', [n for n in ALL_QUICK
                                  if n not in TENSOR_D_SQUARED_FAILURES | EXTRA_TENSOR_D_SQUARED_FAILURES])
def test_tensor_d_squared(name):
    assert bad_generators(quick_link(name), commutative=False) == []


def test_tensor_d_squared_counterexample_is_pinned():
    """The known failure of d^2 = 0 in T(V) on poly_double_trefoil, pinned to its exact terms."""
    pd = quick_link('poly_double_trefoil')
    d = differential_terms(pd)
    assert d['{4,11}'] == parse_terms('1 + {4,10}{1} + {4,9} + {4,9}{3}{2}')
    assert d['{4,9}'] == parse_terms('{4,8}{1}')
    assert d['{4,10}'] == parse_terms('{4,8} + {4,8}{3}{2}')
    assert d_squared_terms(pd, commutative=False)['{4,11}'] == parse_terms('{4,8}{1}{3}{2} + {4,8}{3}{2}{1}')
    assert len(bad_generators(pd, commutative=False)) == 12


@pytest.mark.xfail(strict=True, reason="d^2 = 0 in the tensor algebra T(V) is open: d^2{4,11} = {4,8}{1}{3}{2} + "
                                       "{4,8}{3}{2}{1} on poly_double_trefoil. It vanishes once words commute.")
@pytest.mark.parametrize('name', sorted(TENSOR_D_SQUARED_FAILURES | EXTRA_TENSOR_D_SQUARED_FAILURES))
def test_tensor_d_squared_known_failures(name):
    assert bad_generators(quick_link(name), commutative=False) == []


@pytest.mark.parametrize('name', ALL_QUICK)
def test_grading_identity(name):
    """grading(w) = sum(mu(top k_i) - mu(bottom k_i)) + len(w) - 1 when every rotation number is 0."""
    pd = quick_link(name)
    assert all(k['rot'] == 0 for k in pd.knots)
    for g in pd.rsft_generators:
        maslov = sum(c.top_line_segment.maslov_potential - c.bottom_line_segment.maslov_potential for c in g.word)
        assert g.grading == maslov + len(g.word) - 1, str(g)


@pytest.mark.parametrize('name', ALL_QUICK)
def test_differential_has_degree_minus_one(name):
    pd = quick_link(name)
    gradings = gradings_by_name(pd)
    for g, terms in differential_terms(pd).items():
        for term in terms:
            assert sum(gradings[f] for f in term) == gradings[g] - 1, (g, term)


@pytest.mark.parametrize('name', ALL_QUICK)
def test_output_words_are_no_longer_than_input(name):
    """Each output word is a region of PD(w) minus a disk with at least one positive corner at a letter of w."""
    pd = quick_link(name)
    lengths = {str(g): len(g.word) for g in pd.rsft_generators}
    for g, terms in differential_terms(pd).items():
        for term in terms:
            assert all(lengths[f] <= lengths[g] for f in term), (g, term)


@pytest.mark.parametrize('name', [n for n in ALL_QUICK if n in LINKS or n == 'trefoil'])
def test_knot_reduces_to_chekanov_eliashberg(name):
    """For a knot every word has length 1 and the RSFT differential is the CE differential mod 2 at t = 1."""
    args = EXTRA_LINKS[name] if name in EXTRA_LINKS else link_args(name)
    pd = quick_link(name)
    if len(pd.knots) != 1:
        pytest.skip("not a knot")
    lch = ll.PlatDiagram(**args)
    lch.set_lch(lazy_augs=True, lazy_bilin=True)
    t_subs = dict.fromkeys(lch.t_symbols, 1)
    ce = {str(g): expression_terms(sympy.sympify(d.expression).subs(t_subs))
          for g, d in lch.lch_dga.differentials.items()}
    assert ce == differential_terms(pd)


# --- Direct inscription (pda.py) against the original method -------------------------------------------------------

def rsft_words(**kwargs):
    """A diagram with its RSFT generators set, without building the DGA."""
    pd = ll.PlatDiagram(**kwargs)
    pd._set_composable_admissible_words()
    pd._set_rsft_grading_mod()
    pd._set_rsft_generators()
    return pd


@pytest.mark.parametrize('name', sorted(LINKS) + sorted(EXTRA_LINKS))
def test_pda_agrees_with_legacy(name):
    args = EXTRA_LINKS[name] if name in EXTRA_LINKS else link_args(name)
    pd = rsft_words(**args)
    assert pd._rsft_terms_pda() == pd._rsft_terms_legacy()


def test_legacy_method_builds_the_same_dga():
    new = build_rsft(**POLYFILLABLE_ARGS)
    old = ll.PlatDiagram(**POLYFILLABLE_ARGS)
    old.set_rsft(lazy_augs=True, lazy_bilin=True, method='legacy', rsft_algebra='tensor')
    assert old.rsft_method == 'legacy' and new.rsft_method == 'pda'
    assert differential_terms(old) == differential_terms(new)


def test_order_output_words_rule():
    """Each word starts at its least position in the traversal from k_0; words are ordered by their starts."""
    from legendrian_links.pda import order_output_words
    # Word (a, b, c) of length 3. Region 1: negative chord x on arc 0 skipping b. Region 2: y on arc 1 skipping c.
    regions = [[((0, 1, 0), 'x'), ((1, 0, 0), 'b')], [((1, 1, 1), 'y'), ((2, 0, 0), 'c')]]
    assert order_output_words(regions) == (('x', 'b'), ('y', 'c'))
    # The same disk read from (c, a, b): y on arc 2 skips c at 0, so its word contains k_0 and starts there.
    regions = [[((1, 1, 0), 'x'), ((2, 0, 0), 'b')], [((2, 1, 1), 'y'), ((0, 0, 0), 'c')]]
    assert order_output_words(regions) == (('c', 'y'), ('x', 'b'))
    assert order_output_words([]) == ()


# --- The algebra option -------------------------------------------------------------------------------------------

def sorted_terms(terms):
    return {tuple(sorted(t)) for t in terms}


def test_default_algebra_is_commutative():
    pd = ll.PlatDiagram(**POLYFILLABLE_ARGS)
    assert pd.rsft_algebra == 'commutative'
    pd.set_rsft(lazy_augs=True, lazy_bilin=True)
    assert pd.rsft_dga.commutative


def test_unknown_algebra_is_rejected():
    with pytest.raises(ValueError, match="rsft_algebra must be one of"):
        build_rsft(rsft_algebra='free', **POLYFILLABLE_ARGS)


@pytest.mark.parametrize('name', ALL_QUICK)
def test_commutative_differential_sorts_factors(name):
    """Mod 2 the commutative quotient forgets the order of factors and nothing else."""
    args = EXTRA_LINKS[name] if name in EXTRA_LINKS else link_args(name)
    pd = build_rsft(rsft_algebra='commutative', **args)
    tensor = differential_terms(quick_link(name))
    commutative = differential_terms(pd)
    assert {g: sorted_terms(t) for g, t in commutative.items()} == {g: sorted_terms(t) for g, t in tensor.items()}


@pytest.mark.parametrize('name', ALL_QUICK)
def test_check_d_squared_in_commutative_and_cyclic_algebras(name):
    args = EXTRA_LINKS[name] if name in EXTRA_LINKS else link_args(name)
    for rsft_algebra in ['commutative', 'cyclic']:
        assert build_rsft(rsft_algebra=rsft_algebra, **args).rsft_dga.check_d_squared() == [], rsft_algebra


def test_check_d_squared_in_tensor_algebra_finds_the_counterexample():
    bad = [str(g) for g in quick_link('poly_double_trefoil').rsft_dga.check_d_squared()]
    assert len(bad) == 12 and '{4,11}' in bad


def test_cyclic_generators_are_rotation_classes():
    pd = build_rsft(rsft_algebra='cyclic', n_strands=2, front_crossings=[], n_copy=3)
    names = set(differential_terms(pd))
    # 3 pure chords, 3 classes of length 2 and 2 of length 3 ({1,4,2} and {3,6,5})
    assert names == {'{7}', '{8}', '{9}', '{1,6}', '{2,5}', '{3,4}', '{1,4,2}', '{3,6,5}'}
    assert differential_terms(pd)['{3,6,5}'] == parse_terms('{1,6}{2,5} + {1,6}{3,4} + {2,5}{3,4}')


def test_cyclic_rejects_rotations_with_different_images():
    from legendrian_links.pda import to_algebra

    class Letter:
        def __init__(self, x):
            self.x = x

    a, b, c = Letter(1), Letter(2), Letter(3)
    terms = {(a, b): {((), ((c,),))}, (b, a): set()}
    with pytest.raises(ValueError, match="have different differentials"):
        to_algebra(terms, 'cyclic', letter_key=lambda letter: letter.x)


@pytest.mark.parametrize('rsft_algebra', ['commutative', 'cyclic'])
def test_polyfillable_in_quotient_algebras(rsft_algebra):
    """Augmentations do not see the order of factors, so the same three. Linearized homology agrees with T(V);
    bilinearized homology with two different augmentations is not defined in a commutative algebra."""
    pd = build_rsft(lazy_augs=False, spec_poly=True, rsft_algebra=rsft_algebra, **POLYFILLABLE_ARGS)
    dga = pd.rsft_dga
    assert dga.n_augs == 3
    assert sorted(dga.bilin_polys) == [(0, 0), (1, 1), (2, 2)]
    p, q, r = sympy.symbols('p q r')
    for poly in dga.bilin_polys.values():
        assert sympy.expand(poly - 2 * (1 + r) * p * (1 + q)) == 0


def test_spectral_sequence_needs_a_z_grading():
    """The error says what grades the DGA mod 2, and what to do about it."""
    arguments = {'n_strands': 4, 'front_crossings': [0, 1], 'spec_poly': True, 'lazy_disks': False}
    with pytest.raises(ValueError, match=r'rotation numbers -1 grade it mod 2.*rsft_h1_coefficients'):
        ll.PlatDiagram(**arguments).set_rsft()
    pd = ll.PlatDiagram(**arguments, rsft_h1_coefficients=True)
    pd.set_rsft()
    assert pd.rsft_dga.grading_mod == 0


# --- F[H1] coefficients ----------------------------------------------------------------------------------------------

def t_differentials(pd):
    """Map generator name -> its differential as a commutative sympy expression in the generators and the T_j."""
    to_commutative = {g.symbol: sympy.Symbol(str(g.symbol)) for g in pd.rsft_generators}
    return {str(g): sympy.expand(sympy.sympify(d.expression).subs(to_commutative))
            for g, d in pd.rsft_dga.differentials.items()}


def test_hopf_link_with_h1_coefficients():
    """Each T_j counts the passes of the disk boundary through component j's base point, as the t_j of LCH do.

    Avdek's Section 6.2 (arXiv:2205.13031v3, page 35, checked against the PDF) has d(kappa_3) = 1 + T2^-1,
    d(kappa_4) = 1 + T1 and d(kappa_1 kappa_2) = d(kappa_2 kappa_1) = T2^-1. With T2 = T_0 and T1 = T_1 these agree
    with ours after replacing {4} by T_1 {4} and {1,2}, {2,1} by T_0^-1 {1,2}, T_0^-1 {2,1}. No Hopf generator appears
    in a differential, so these rescalings are an isomorphism of DGAs. The difference is the choice of base points or
    capping paths."""
    pd = build_rsft(rsft_algebra='commutative', rsft_h1_coefficients=True, n_strands=4, front_crossings=[1, 1])
    T0, T1 = pd.rsft_t_symbols
    d = t_differentials(pd)
    assert d == {'{3}': 1 + 1 / T0, '{4}': 1 + 1 / T1, '{1,2}': 1, '{2,1}': 1}
    avdek = {'{3}': 1 + 1 / T0, '{4}': 1 + T1, '{1,2}': 1 / T0, '{2,1}': 1 / T0}
    rescale = {'{3}': 1, '{4}': T1, '{1,2}': 1 / T0, '{2,1}': 1 / T0}
    assert all(sympy.expand(rescale[g] * d[g] - avdek[g]) == 0 for g in d)


def test_h1_coefficients_specialize_to_t_equals_one():
    pd = build_rsft(rsft_algebra='commutative', rsft_h1_coefficients=True, **POLYFILLABLE_ARGS)
    plain = build_rsft(rsft_algebra='commutative', **POLYFILLABLE_ARGS)
    subs = dict.fromkeys(pd.rsft_t_symbols, 1)
    d = {g: Poly2(expr.subs(subs)) for g, expr in t_differentials(pd).items()}
    assert d == {g: Poly2(expr) for g, expr in t_differentials(plain).items()}


def Poly2(expr):
    """A polynomial mod 2 as the set of its monomials with odd coefficient."""
    return {m for m, c in sympy.Poly(sympy.expand(expr), *sorted(expr.free_symbols, key=str) or [sympy.Symbol('x')])
            .terms() if c % 2}


def test_h1_coefficients_need_the_pda_method():
    with pytest.raises(ValueError, match=r"F\[H1\] coefficients are only computed"):
        build_rsft(rsft_h1_coefficients=True, rsft_method='legacy', n_strands=4, front_crossings=[1, 1])


@pytest.mark.parametrize('name', ['m3_1', '4_1', '6_1', 'm5_2_1', 'm6_1_2', 'm8_21', 'trefoil'])
def test_knot_with_h1_coefficients_reduces_to_lch(name):
    """For a knot the RSFT differential with T is the LCH differential mod 2 with t_0 = T_0, the same base point.
    For a link, length-1 words give the LCH differential of pure chords only, so we check knots."""
    args = EXTRA_LINKS[name] if name in EXTRA_LINKS else link_args(name)
    pd = build_rsft(rsft_algebra='commutative', rsft_h1_coefficients=True, **args)
    assert len(pd.knots) == 1
    lch = ll.PlatDiagram(**args)
    lch.set_lch(lazy_augs=True, lazy_bilin=True)
    subs = dict(zip(lch.t_symbols, pd.rsft_t_symbols, strict=True))
    to_commutative = {g: sympy.Symbol(str(g)) for g in lch.lch_dga.symbols}
    ce = {str(g): Poly2(sympy.sympify(d.expression).subs(to_commutative).subs(subs) * pd.rsft_t_symbols[0] ** 20)
          for g, d in lch.lch_dga.differentials.items()}
    ours = {g: Poly2(expr * pd.rsft_t_symbols[0] ** 20) for g, expr in t_differentials(pd).items()}
    assert ce == ours


@pytest.mark.parametrize('name', ['hopf', 'polyfillable', 'poly_double_trefoil', 'm10_132_v', 'unknot_3_copy',
                                  'hopf_2_copy', 'trefoil_2_copy'])
@pytest.mark.parametrize('rsft_algebra', ['commutative', 'cyclic'])
def test_d_squared_with_h1_coefficients(name, rsft_algebra):
    args = EXTRA_LINKS[name] if name in EXTRA_LINKS else link_args(name)
    pd = build_rsft(rsft_algebra=rsft_algebra, rsft_h1_coefficients=True, **args)
    assert pd.rsft_dga.check_d_squared() == []


# --- Gradings when a rotation number is nonzero ----------------------------------------------------------------------

# Random plats with nonzero rotation numbers, (n_strands, front_crossings) -> rotation numbers.
ROTATING_LINKS = {
    (2, (0,)): [-1],
    (4, (0,)): [-1, 0],
    (4, (2, 0)): [-1, -1],
    (6, (0, 0, 4, 4, 0, 3, 4)): [-1, 1],
    (6, (4, 2, 1, 2, 2, 4, 0, 2, 2)): [-2, 0],
    (8, (4, 1, 0, 3, 0, 2, 5)): [2],
    (6, (2, 0, 3, 3, 2, 4, 3, 2)): [-1, -2],
    (8, (6, 4, 5, 5, 4, 5, 4)): [0, 0, -2],
}


def rotating_link(key, **kwargs):
    n, crossings = key
    return build_rsft(rsft_algebra='commutative', n_strands=n, front_crossings=list(crossings), **kwargs)


def assert_homogeneous(pd):
    """Every monomial of d(g), T's included, has degree |g| - 1 mod the grading modulus."""
    dga = pd.rsft_dga
    m = dga.grading_mod
    for g in pd.rsft_generators:
        for term in sympy.Add.make_args(sympy.expand(sympy.sympify(dga.differentials[g.symbol].expression))):
            if term != 0:
                assert dga.degree(term) == ((g.grading - 1) % m if m else g.grading - 1), (g, term)


@pytest.mark.parametrize('key', list(ROTATING_LINKS))
def test_grading_modulus_is_twice_gcd_of_rotation_numbers(key):
    pd = rotating_link(key)
    rots = [k['rot'] for k in pd.knots]
    assert rots == ROTATING_LINKS[key]
    assert pd.rsft_grading_mod == 2 * math.gcd(*map(abs, rots))
    assert_homogeneous(pd)
    assert pd.rsft_dga.check_d_squared() == []


@pytest.mark.parametrize('key', list(ROTATING_LINKS))
def test_h1_coefficients_give_integer_gradings(key):
    """With T_j of degree -2 rot_j (the jump of the Maslov potential at the base point), gradings are in Z, and
    reduce to the gradings without T."""
    pd = rotating_link(key, rsft_h1_coefficients=True)
    plain = rotating_link(key)
    assert pd.rsft_grading_mod == 0
    expected = {t: -2 * k['rot'] for t, k in zip(pd.rsft_t_symbols, pd.knots, strict=True)}
    assert pd.rsft_dga.coefficient_gradings == expected
    m = plain.rsft_grading_mod
    assert {str(g): g.grading % m for g in pd.rsft_generators} == {str(g): g.grading for g in plain.rsft_generators}
    assert_homogeneous(pd)
    assert pd.rsft_dga.check_d_squared() == []


@pytest.mark.parametrize('name', ALL_QUICK)
def test_maslov_gradings_agree_with_capping_paths(name):
    """With every rotation number 0, the Maslov potential grading equals the original capping path grading."""
    pd = quick_link(name)
    for g in pd.rsft_generators:
        assert g.grading == pd.rsft_capping_path_grading(g), str(g)


# --- Partitions of the link ----------------------------------------------------------------------------------------

def lin_polys(dga):
    return sorted(map(str, dga.lin_poly_list))


@pytest.mark.parametrize('name', ['polyfillable', 'poly_double_trefoil'])
def test_one_block_partition_is_lch(name):
    """With the whole link in one block, every chord is a word of length 1 and only disks with one positive corner
    inscribe, so the RSFT DGA is the LCH DGA mod 2 (where t = -1 = 1): same generators, gradings and linearized
    homology, in both the tensor and the commutative algebra."""
    pd = ll.PlatDiagram(**link_args(name))
    pd.set_lch(coeff_mod=2)
    for rsft_algebra in ('tensor', 'commutative'):
        pd.set_rsft(rsft_algebra=rsft_algebra, partition=[list(range(len(pd.knots)))])
        assert len(pd.rsft_generators) == len(pd.lch_generators)
        assert sorted(g.grading for g in pd.rsft_generators) == sorted(int(g.grading) for g in pd.lch_generators)
        assert pd.rsft_dga.n_augs == pd.lch_dga.n_augs
        assert lin_polys(pd.rsft_dga) == lin_polys(pd.lch_dga)
        assert bad_generators(pd, commutative=rsft_algebra != 'tensor') == []


def test_partitions_of_unknot_3_copy():
    """The 3-copy of the unknot has three partitions into a pair and a single component. Each has 13 generators: the
    chords with both ends in one block, and the cyclic words of two chords through both blocks. d^2 = 0 in the
    commutative algebra. In the tensor
    algebra d^2 = 0 fails for one of them, as it does for some links with the finest partition."""
    pd = ll.PlatDiagram(n_strands=2, front_crossings=[], n_copy=3)
    bad_tensor = []
    for partition in ([[0, 1], [2]], [[0, 2], [1]], [[1, 2], [0]]):
        for rsft_algebra in ('tensor', 'commutative'):
            pd.set_rsft(lazy_augs=True, lazy_bilin=True, rsft_algebra=rsft_algebra, partition=partition)
            assert len(pd.rsft_generators) == 13
            blocks = pd.rsft_blocks()
            pure = [c for c in pd.chords
                    if blocks[c.top_line_segment.knot_label] == blocks[c.bottom_line_segment.knot_label]]
            assert sum(len(g.word) == 1 for g in pd.rsft_generators) == len(pure)
            assert all(len(g.word) <= 2 for g in pd.rsft_generators)
            commutative = rsft_algebra != 'tensor'
            if bad_generators(pd, commutative=commutative):
                assert not commutative
                bad_tensor.append(partition)
    assert bad_tensor == [[[0, 2], [1]]]


def test_finest_partition_is_the_default():
    pd = ll.PlatDiagram(**POLYFILLABLE_ARGS, rsft_partition=[[1], [0]])
    assert pd.rsft_partition is None
    pd.set_rsft(lazy_augs=True, lazy_bilin=True, rsft_algebra='tensor')
    def words(diagram):
        return {tuple(c.x for c in g.word) for g in diagram.rsft_generators}

    assert words(pd) == words(build_rsft(**POLYFILLABLE_ARGS))
    with pytest.raises(ValueError, match="rsft_partition must split"):
        pd.set_rsft_partition([[0]])
    with pytest.raises(ValueError, match="rsft_partition must split"):
        pd.set_rsft_partition([[0, 1], [1]])
    pd.set_rsft_partition([[0, 1]])
    with pytest.raises(ValueError, match="Partitions other than the finest"):
        pd.set_rsft(lazy_augs=True, lazy_bilin=True, method='legacy')


# A trefoil-like plat through one 1-handle (also in test_one_handles.py), in #^1(S^1 x S^2)
HANDLE_ARGS = {'n_strands': 4, 'front_crossings': [1, 1, 1], 'num_one_handle': 1, 'num_strands_per_handle': [2]}


def test_one_handles_are_refused():
    """No published construction defines RSFT for links in #^k(S^1 x S^2), so set_rsft refuses them rather than
    return a DGA that misses the disks through the handles."""
    pd = ll.PlatDiagram(**HANDLE_ARGS)
    with pytest.raises(NotImplementedError, match=r"not defined for links in #\^k\(S\^1 x S\^2\)"):
        pd.set_rsft(lazy_augs=True, lazy_bilin=True)
    assert pd.rsft_dga is None
    with pytest.raises(NotImplementedError, match="1-handles"):
        ll.PlatDiagram(**HANDLE_ARGS, lazy_rsft=False)
    # LCH of the same diagram still builds
    pd.set_lch(lazy_augs=True, lazy_bilin=True)
    assert pd.lch_dga is not None
