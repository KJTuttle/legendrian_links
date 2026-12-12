"""Tests of the RSFT DGA (Avdek's planar diagram algebra, arXiv:2205.13031).

The worked examples and their sources are in the plan "RSFT in legendrian_links: coding plan and test examples".
Differentials are compared as sets of monomials, each monomial a tuple of generator names such as ('{2,4}', '{1}'),
so the tests do not depend on how the code stores words. The empty tuple is the constant term 1. Coefficients
are mod 2, so a monomial is either in the differential or not.
"""
import logging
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
    return dict(n_strands=data['n_strands'], front_crossings=data['front_crossings'])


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
    counts = dict()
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
    output = dict()
    for g, terms in diff.items():
        counts = dict()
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
POLYFILLABLE_ARGS = dict(n_strands=6, front_crossings=[3, 1, 2, 2, 1, 3, 3])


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
    'hopf': dict(n_strands=4, front_crossings=[1, 1]),
    'trefoil': dict(n_strands=4, front_crossings=[1, 1, 1]),
    'unknot_2_copy': dict(n_strands=2, front_crossings=[], n_copy=2),
    'unknot_3_copy': dict(n_strands=2, front_crossings=[], n_copy=3),
    'hopf_2_copy': dict(n_strands=4, front_crossings=[1, 1], n_copy=2),
    'trefoil_2_copy': dict(n_strands=4, front_crossings=[1, 1, 1], n_copy=2),
}
EXTRA_TENSOR_D_SQUARED_FAILURES = {'hopf_2_copy', 'trefoil_2_copy'}

_CACHE = dict()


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
    t_subs = {t: 1 for t in lch.t_symbols}
    ce = {str(g): expression_terms(sympy.sympify(d.expression).subs(t_subs)) for g, d in lch.lch_dga.differentials.items()}
    assert ce == differential_terms(pd)


# --- Phase 1: direct inscription (pda.py) against the original method ----------------------------------------------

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


# --- Phase 2: the algebra option ----------------------------------------------------------------------------------

def sorted_terms(terms):
    return {tuple(sorted(t)) for t in terms}


def test_default_algebra_is_commutative():
    pd = ll.PlatDiagram(**POLYFILLABLE_ARGS)
    assert pd.rsft_algebra == 'commutative'
    pd.set_rsft(lazy_augs=True, lazy_bilin=True)
    assert pd.rsft_dga.commutative


def test_unknown_algebra_is_rejected():
    with pytest.raises(ValueError):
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
    terms = {(a, b): {((c,),)}, (b, a): set()}
    with pytest.raises(ValueError):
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
