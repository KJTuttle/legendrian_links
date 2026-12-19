"""A literal reference for the augmentation category (algebra/aug_category.py): the m-copy DGA of
Ng-Rutherford-Shende-Sivek-Zaslow (arXiv:1502.04939, Proposition 4.26) written out as non-commutative polynomials, its
differential squared, and the coefficients of m_1 and m_2 read off the conjugated differential d_e = phi_e d phi_e^-1.

Polynomials are dicts {word: coefficient mod p}; a word is a tuple of letters ('a', k, i, j), ('x', i, j), ('y', i, j),
('t', i) and ('t_inv', i), with copies numbered from 1 as in the paper."""
import itertools

from legendrian_links.algebra.aug_category import T_INV, T


def _add_into(poly, word, coefficient, p):
    value = (poly.get(word, 0) + coefficient) % p
    if value:
        poly[word] = value
    else:
        poly.pop(word, None)


def poly_sum(polys, p):
    result = {}
    for poly in polys:
        for word, c in poly.items():
            _add_into(result, word, c, p)
    return result


def poly_product(left, right, p):
    result = {}
    for (w_1, c_1), (w_2, c_2) in itertools.product(left.items(), right.items()):
        _add_into(result, _cancel_t(w_1 + w_2), c_1 * c_2, p)
    return result


def scale(poly, c, p):
    return {w: v * c % p for w, v in poly.items() if v * c % p}


def _cancel_t(word):
    """Reduce t^i t_inv^i and t_inv^i t^i to 1."""
    out = []
    for letter in word:
        if out and out[-1][1:] == letter[1:] and {out[-1][0], letter[0]} == {'t', 't_inv'}:
            out.pop()
        else:
            out.append(letter)
    return tuple(out)


def letter(*name):
    return {(name,): 1}


def mat_product(left, right, p):
    m = len(left)
    return [[poly_sum([poly_product(left[i][k], right[k][j], p) for k in range(m)], p) for j in range(m)]
            for i in range(m)]


def mat_sum(left, right, p, sign=1):
    return [[poly_sum([a, scale(b, sign, p)], p) for a, b in zip(row_l, row_r, strict=True)]
            for row_l, row_r in zip(left, right, strict=True)]


class MCopy:
    """The m-copy (A^m, d^m) of a BasePointedDGA, by the matrix formulas of NRSSZ Proposition 4.26."""

    def __init__(self, dga, m):
        self.dga, self.m, self.p = dga, m, dga.coeff_mod
        p, rng = self.p, range(1, m + 1)
        one = {(): 1}
        self.x_mat = [[one if i == j else letter('x', i, j) if i < j else {} for j in rng] for i in rng]
        self.y_mat = [[letter('y', i, j) if i < j else {} for j in rng] for i in rng]
        self.delta = [[letter('t', i) if i == j else {} for j in rng] for i in rng]
        self.delta_inv = [[letter('t_inv', i) if i == j else {} for j in rng] for i in rng]
        # X^-1 = sum_n (I - X)^n, a finite sum since I - X is nilpotent
        identity = [[one if i == j else {} for j in rng] for i in rng]
        nilpotent = mat_sum(identity, self.x_mat, p, sign=-1)
        x_inv, power = identity, identity
        for _ in range(m):
            power = mat_product(power, nilpotent, p)
            x_inv = mat_sum(x_inv, power, p)
        self.x_inv = x_inv
        self.differential = self._differential()

    def phi(self, word):
        """Phi of a word of the original DGA: a_k -> A_k, t -> Delta X, t^-1 -> X^-1 Delta^-1."""
        rng = range(1, self.m + 1)
        result = [[{(): 1} if i == j else {} for j in rng] for i in rng]
        for x in word:
            if x == T:
                factor = mat_product(self.delta, self.x_mat, self.p)
            elif x == T_INV:
                factor = mat_product(self.x_inv, self.delta_inv, self.p)
            else:
                factor = [[letter('a', x, i, j) for j in rng] for i in rng]
            result = mat_product(result, factor, self.p)
        return result

    def _differential(self):
        """{letter: d(letter)} for the generators a_k^{ij}, x^{ij}, y^{ij}; d t = 0."""
        p, m, dga = self.p, self.m, self.dga
        d = {}
        for k, terms in enumerate(dga.differentials):
            phi_d = [[{} for _ in range(m)] for _ in range(m)]
            for c, word in terms:
                phi_d = mat_sum(phi_d, [[scale(e, c, p) for e in row] for row in self.phi(word)], p)
            a_mat = [[letter('a', k, i, j) for j in range(1, m + 1)] for i in range(1, m + 1)]
            sign = (-1) ** (dga.gradings[k] % 2)
            d_a = mat_sum(mat_sum(phi_d, mat_product(self.y_mat, a_mat, p), p),
                          mat_product(a_mat, self.y_mat, p), p, sign=-sign)
            for i, j in itertools.product(range(m), repeat=2):
                d[('a', k, i + 1, j + 1)] = d_a[i][j]
        conjugated_y = mat_product(mat_product(self.delta_inv, self.y_mat, p), self.delta, p)
        d_x = mat_sum(mat_product(conjugated_y, self.x_mat, p), mat_product(self.x_mat, self.y_mat, p), p, sign=-1)
        d_y = mat_product(self.y_mat, self.y_mat, p)
        for i, j in itertools.combinations(range(m), 2):
            d[('x', i + 1, j + 1)] = d_x[i][j]
            d[('y', i + 1, j + 1)] = d_y[i][j]
        return d

    def degree(self, x):
        if x[0] == 'a':
            return self.dga.gradings[x[1]]
        return -1 if x[0] == 'y' else 0

    def apply_d(self, poly):
        """The differential extended as a derivation: d(w_1 ... w_n) = sum (-1)^|w_1 ... w_{i-1}| ... d(w_i) ..."""
        result = {}
        for word, c in poly.items():
            prefix_degree = 0
            for i, x in enumerate(word):
                sign = (-1) ** (prefix_degree % 2)
                for w, v in self.differential.get(x, {}).items():
                    _add_into(result, _cancel_t(word[:i] + w + word[i + 1:]), sign * c * v, self.p)
                prefix_degree += self.degree(x)
        return result

    def d_squared(self):
        """{generator: d(d(generator))}, nonzero ones only."""
        return {x: dd for x, d in self.differential.items() if (dd := self.apply_d(d))}

    def conjugated(self, x, augs):
        """d_e(x) for an off-diagonal generator x and the diagonal augmentation e = (e_1, ..., e_m) (augs[i - 1] = e_i):
        t^i -> e_i(t), and phi_e(a^{ii}) = a^{ii} + e_i(a) (phi_e^-1 fixes the off-diagonal x)."""
        p, result = self.p, {}
        for word, c in self.differential[x].items():
            expansions = [((), c)]
            for y in word:
                if y[0] in ('t', 't_inv'):
                    value = augs[y[1] - 1].t if y[0] == 't' else pow(augs[y[1] - 1].t, -1, p)
                    options = [((), value)]
                elif y[0] == 'a' and y[2] == y[3]:
                    options = [((y,), 1), ((), augs[y[2] - 1].values[y[1]])]
                else:
                    options = [((y,), 1)]
                expansions = [(w + w_y, v * v_y % p) for w, v in expansions for w_y, v_y in options if v * v_y % p]
            for w, v in expansions:
                _add_into(result, w, v, p)
        return result


def hom_letter(dga, b, i, j):
    """The generator of A^m dual to the basis element b of Hom_+, in copies (i, j)."""
    if b < dga.n_generators:
        return ('a', b, i, j)
    return ('x' if b == dga.x else 'y', i, j)


def reference_m1_columns(dga, e_1, e_2):
    """{b: {a: Coeff_{b^{12}}(d_e a^{12})}} from the 2-copy."""
    copy = MCopy(dga, 2)
    columns = {}
    for a in range(dga.n_generators + 2):
        d_e = copy.conjugated(hom_letter(dga, a, 1, 2), (e_1, e_2))
        for b in range(dga.n_generators + 2):
            c = d_e.get((hom_letter(dga, b, 1, 2),), 0)
            if c:
                columns.setdefault(b, {})[a] = c
    return columns


def reference_m2_coefficients(dga, e_1, e_2, e_3):
    """{(b_1, b_2): {a: Coeff_{b_1^{12} b_2^{23}}(d_e a^{13})}} from the 3-copy."""
    copy = MCopy(dga, 3)
    coefficients = {}
    size = dga.n_generators + 2
    for a in range(size):
        d_e = copy.conjugated(hom_letter(dga, a, 1, 3), (e_1, e_2, e_3))
        for b_1, b_2 in itertools.product(range(size), repeat=2):
            c = d_e.get((hom_letter(dga, b_1, 1, 2), hom_letter(dga, b_2, 2, 3)), 0)
            if c:
                coefficients.setdefault((b_1, b_2), {})[a] = c
    return coefficients
