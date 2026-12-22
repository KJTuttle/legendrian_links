"""A literal reference for the augmentation category (algebra/aug_category.py): the m-copy DGA of
Ng-Rutherford-Shende-Sivek-Zaslow (arXiv:1502.04939v3, Proposition 4.14; Proposition 4.26 for a knot) written out as
non-commutative polynomials, its differential squared, and the coefficients of m_1 and m_2, and m_k for any k, read off
the conjugated differential d_e = phi_e d phi_e^-1.

Polynomials are dicts {word: coefficient mod p}; a word is a tuple of letters ('a', k, i, j), ('x', c, i, j),
('y', c, i, j), ('t', c, i) and ('t_inv', c, i), with components c numbered from 0 as in BasePointedDGA and copies i, j
numbered from 1 as in the paper."""
import itertools

from legendrian_links.algebra.aug_category import t_inverse_letter, t_letter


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
    """The m-copy (A^m, d^m) of a BasePointedDGA, by the matrix formulas of NRSSZ Proposition 4.14: one X, Y and Delta
    for the base point of each component."""

    def __init__(self, dga, m):
        self.dga, self.m, self.p = dga, m, dga.coeff_mod
        self.identity = self._matrix(lambda i, j: {(): 1} if i == j else {})
        components = range(dga.n_components)
        self.x_mats = [self._matrix(lambda i, j: letter('x', c, i, j) if i < j else {(): 1} if i == j else {})
                       for c in components]
        self.y_mats = [self._matrix(lambda i, j: letter('y', c, i, j) if i < j else {}) for c in components]
        self.deltas = [self._matrix(lambda i, j: letter('t', c, i) if i == j else {}) for c in components]
        self.delta_invs = [self._matrix(lambda i, j: letter('t_inv', c, i) if i == j else {}) for c in components]
        self.phi_letters = self._phi_letters()
        self.differential = self._differential()

    def _matrix(self, entry):
        """The m x m matrix with this (i, j) entry, i and j from 1."""
        return [[entry(i, j) for j in range(1, self.m + 1)] for i in range(1, self.m + 1)]

    def _unipotent_inverse(self, x_mat):
        """X^-1 = sum_n (I - X)^n, a finite sum since I - X is nilpotent."""
        nilpotent = mat_sum(self.identity, x_mat, self.p, sign=-1)
        inverse, power = self.identity, self.identity
        for _ in range(self.m):
            power = mat_product(power, nilpotent, self.p)
            inverse = mat_sum(inverse, power, self.p)
        return inverse

    def _phi_letters(self):
        """{letter of the original DGA: its matrix}: a_k -> A_k, t_c -> Delta_c X_c, t_c^-1 -> X_c^-1 Delta_c^-1."""
        matrices = {k: self._matrix(lambda i, j: letter('a', k, i, j)) for k in range(self.dga.n_generators)}
        for c, (x_mat, delta, delta_inv) in enumerate(zip(self.x_mats, self.deltas, self.delta_invs, strict=True)):
            matrices[t_letter(c)] = mat_product(delta, x_mat, self.p)
            matrices[t_inverse_letter(c)] = mat_product(self._unipotent_inverse(x_mat), delta_inv, self.p)
        return matrices

    def phi(self, word):
        """Phi of a word of the original DGA."""
        result = self.identity
        for x in word:
            result = mat_product(result, self.phi_letters[x], self.p)
        return result

    def _differential(self):
        """{letter: d(letter)} for the generators a_k^{ij}, x_c^{ij}, y_c^{ij}; d t = 0."""
        p, dga = self.p, self.dga
        d = {}
        for k, terms in enumerate(dga.differentials):
            d_a = self._matrix(lambda i, j: {})
            for c, word in terms:
                d_a = mat_sum(d_a, self.phi(word), p, sign=c)
            # Phi(d a) + Y_{r(a)} A - (-1)^|a| A Y_{c(a)}, r(a) the component of the upper end and c(a) of the lower
            a_mat = self.phi_letters[k]
            d_a = mat_sum(d_a, mat_product(self.y_mats[dga.upper_components[k]], a_mat, p), p)
            d_a = mat_sum(d_a, mat_product(a_mat, self.y_mats[dga.lower_components[k]], p), p,
                          sign=-(-1) ** (dga.gradings[k] % 2))
            for i, j in itertools.product(range(self.m), repeat=2):
                d[('a', k, i + 1, j + 1)] = d_a[i][j]
        for c in range(dga.n_components):
            x_mat, y_mat = self.x_mats[c], self.y_mats[c]
            conjugated_y = mat_product(mat_product(self.delta_invs[c], y_mat, p), self.deltas[c], p)
            d_x = mat_sum(mat_product(conjugated_y, x_mat, p), mat_product(x_mat, y_mat, p), p, sign=-1)
            d_y = mat_product(y_mat, y_mat, p)
            for i, j in itertools.combinations(range(self.m), 2):
                d[('x', c, i + 1, j + 1)] = d_x[i][j]
                d[('y', c, i + 1, j + 1)] = d_y[i][j]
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
        t_c^i -> e_i(t_c), and phi_e(a^{ii}) = a^{ii} + e_i(a) (phi_e^-1 fixes the off-diagonal x)."""
        p, result = self.p, {}
        for word, c in self.differential[x].items():
            expansions = [((), c)]
            for y in word:
                if y[0] in ('t', 't_inv'):
                    unit = augs[y[2] - 1].units[y[1]]
                    value = unit if y[0] == 't' else pow(unit, -1, p)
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
    r, n_components = dga.n_generators, dga.n_components
    if b < r:
        return ('a', b, i, j)
    if b < r + n_components:
        return ('x', b - r, i, j)
    return ('y', b - r - n_components, i, j)


def reference_m1_columns(dga, e_1, e_2):
    """{b: {a: Coeff_{b^{12}}(d_e a^{12})}} from the 2-copy."""
    copy = MCopy(dga, 2)
    columns = {}
    for a in range(dga.hom_dimension):
        d_e = copy.conjugated(hom_letter(dga, a, 1, 2), (e_1, e_2))
        for b in range(dga.hom_dimension):
            c = d_e.get((hom_letter(dga, b, 1, 2),), 0)
            if c:
                columns.setdefault(b, {})[a] = c
    return columns


def reference_m2_coefficients(dga, e_1, e_2, e_3):
    """{(b_1, b_2): {a: Coeff_{b_1^{12} b_2^{23}}(d_e a^{13})}} from the 3-copy."""
    copy = MCopy(dga, 3)
    coefficients = {}
    size = dga.hom_dimension
    for a in range(size):
        d_e = copy.conjugated(hom_letter(dga, a, 1, 3), (e_1, e_2, e_3))
        for b_1, b_2 in itertools.product(range(size), repeat=2):
            c = d_e.get((hom_letter(dga, b_1, 1, 2), hom_letter(dga, b_2, 2, 3)), 0)
            if c:
                coefficients.setdefault((b_1, b_2), {})[a] = c
    return coefficients


def reference_sigma(degrees):
    """sigma of NRSSZ (3.1) for the degrees (|alpha_1|, ..., |alpha_k|) in Hom_+:
    k(k-1)/2 + sum_{p<q} |alpha_p||alpha_q| + |alpha_{k-1}| + |alpha_{k-3}| + ..."""
    k = len(degrees)
    alternate = sum(degrees[i - 1] for i in range(k - 1, 0, -2))
    return k * (k - 1) // 2 + sum(c * d for c, d in itertools.combinations(degrees, 2)) + alternate


def reference_mk(copy, augs):
    """{(b_1, ..., b_k): m_k(b_k^+, ..., b_1^+)}, the nonzero ones, for the (k + 1)-copy and augs = (e_1, ..., e_{k+1}):
    the words b_1^{12} b_2^{23} ... b_k^{k,k+1} of each d_e g^{1,k+1}, with the sign (-1)^sigma."""
    dga, k = copy.dga, copy.m - 1
    steps = [{hom_letter(dga, b, i, i + 1): b for b in range(dga.hom_dimension)} for i in range(1, k + 1)]
    table = {}
    for g in range(dga.hom_dimension):
        for word, c in copy.conjugated(hom_letter(dga, g, 1, k + 1), augs).items():
            if len(word) == k and all(x in step for x, step in zip(word, steps, strict=True)):
                basis = tuple(step[x] for x, step in zip(word, steps, strict=True))
                sign = (-1) ** (reference_sigma([dga.hom_degree(b) for b in basis]) % 2)
                table.setdefault(basis, {})[g] = sign * c % dga.coeff_mod
    return table
