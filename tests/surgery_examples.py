"""Hand-entered quiver DGAs for the surgery tests, written out independently of the plat diagram code.

Each example is (generators, differential): generators is a list of (name, degree, top, bottom), where top and bottom
are the components of the upper and lower strands of the chord, and differential maps a generator's name to a list of
(integer coefficient, word) pairs, a word being a tuple of names and () the constant 1. A word c1 c2 is composable when
bottom(c1) == top(c2). All examples are at t = -1.
"""

# The tb = -1 unknot: one chord of degree 1 with d a = 1 + t^-1 = 0 at t = -1.
UNKNOT = (
    [('a', 1, 0, 0)],
    {'a': []},
)

# The right-handed trefoil with tb = 1, Example 3.6 of Etnyre and Ng, "Legendrian contact homology in R^3"
# (arXiv:1811.10966): d a1 = 1 + a3 + a5 + a5 a4 a3 and d a2 = 1 - t (a3 + a5 + a3 a4 a5), here at t = -1.
TREFOIL = (
    [('a3', 0, 0, 0), ('a4', 0, 0, 0), ('a5', 0, 0, 0), ('a1', 1, 0, 0), ('a2', 1, 0, 0)],
    {
        'a1': [(1, ()), (1, ('a3',)), (1, ('a5',)), (1, ('a5', 'a4', 'a3'))],
        'a2': [(1, ()), (1, ('a3',)), (1, ('a5',)), (1, ('a3', 'a4', 'a5'))],
        'a3': [], 'a4': [], 'a5': [],
    },
)

# The Hopf link of two tb = -1 unknots, written out from the standard two-component plat with crossings [1, 1]:
# x (degree -1) goes from component 0 to 1, y (degree 1) from 1 to 0, and the pure chords p, q have d p = -x y and
# d q = -y x at t = -1.
HOPF = (
    [('x', -1, 0, 1), ('y', 1, 1, 0), ('p', 1, 0, 0), ('q', 1, 1, 1)],
    {'x': [], 'y': [], 'p': [(-1, ('x', 'y'))], 'q': [(-1, ('y', 'x'))]},
)

EXAMPLES = {'unknot': UNKNOT, 'trefoil': TREFOIL, 'hopf': HOPF}

# Plat diagrams used across the surgery tests: name -> (n_strands, front_crossings). All have rot = 0.
PLATS = {
    'unknot': (2, []),                          # tb = -1, one chord of degree 1
    'unknot_n4': (4, [1]),                      # tb = -1, chords of degree 0, 1, 1
    'trefoil': (4, [1, 1, 1]),                  # tb = 1
    'hopf': (4, [1, 1]),                        # two tb = -1 unknots
    'figure_eight': (4, [1, 2, 2, 0, 0, 1, 1]),  # tb = -3
    'unknot_tb-3': (2, [0, 0]),
    'unknot_tb-5': (2, [0, 0, 0, 0]),
}
