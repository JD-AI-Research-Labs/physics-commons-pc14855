# SPDX-License-Identifier: Apache-2.0
"""Exact coefficient test for shifted O(3) moments on a wheel with four rim vertices.

The compared coordinates are a = r_1 and b = n_23.  The other
powers are (A, C, D, p, q, z) = (n_12, n_34, n_41, r_2, r_3, r_4).
In the second family p and z are also arbitrary nonnegative reals.
"""
from argparse import ArgumentParser
from functools import cache
from itertools import product
from math import comb, factorial, prod


def times_linear(row, constant):
    """Multiply a polynomial in increasing powers by x + constant."""
    return [constant * v + w for v, w in zip(row + [0], [0] + row)]


@cache
def rising(length):
    out = [1]
    for j in range(1, length + 1):
        out = times_linear(out, j)
    return out


@cache
def interpolation(K, M):
    """Columns for multiplication by the known denominators and interpolation."""
    columns = []
    for b in range(K + 1):
        row = [1]
        for j in range(K + 1):
            if j != b:
                row = times_linear(row, -j)
        scale = ((-1) ** (K - b) * comb(K, b)
                 * (factorial(K) // factorial(b))
                 * (factorial(K + M + 1) // factorial(b + M + 1)))
        columns.append([scale * x for x in row])
    return columns


@cache
def bins(n, d):
    return [comb(n, j) * comb(n, j + d) for j in range(n + 1 - d)]


@cache
def step(n, m, r, d):
    """Run from edge of power n through spoke r to edge of power m."""
    T = n + m + r
    return [[c * factorial(i + j + d) * factorial(T - i - j - d)
             for i in range(n + 1 - d)] for j, c in enumerate(bins(m, d))]


def apply(rows, columns):
    return [[sum(x * y for x, y in zip(row, col)) for col in columns]
            for row in rows]


@cache
def left_path(A, b, C, p, q, d):
    """Propagate from 12 to 34. Include the two current signs here."""
    weights = [(1 + int(d > 0)) * x for x in bins(A, d)]
    first = step(A, b, p, d)
    rows = [[x * col[i] for col in first] for i, x in enumerate(weights)]
    return apply(rows, step(b, C, q, d))


def side_column(A, C, D, p, q, z, b):
    """Compute one polynomial column before interpolation in b."""
    L = A + D
    h = [0] * (L + 1)
    for d in range(min(A, b, C, D) + 1):
        rows = left_path(A, b, C, p, q, d)
        terminal = apply(rows, step(C, D, z, d))
        for i, row in enumerate(terminal):
            for j, weight in enumerate(row):
                h[L - i - j - d] += weight
    out = [0] * (L + 1)
    for j, weight in enumerate(h):
        factor = weight * factorial(L - j)
        for k, x in enumerate(rising(j)):
            out[k] += factor * x
    return out


def coefficients(A, C, D, p, q, z):
    """Scaled monomial coefficient array in a, b."""
    K, M = sorted((A + p, C + q))
    rows = [[0] * (K + 1) for _ in range(A + D + 1)]
    for b, column in enumerate(interpolation(K, M)):
        for row, w in zip(rows, side_column(A, C, D, p, q, z, b)):
            for j, x in enumerate(column):
                row[j] += w * x
    return rows


def two_free(limit):
    entries = minors = tables = 0
    values = range(1, limit + 1)
    for A, C, p, q in product(values, repeat=4):
        left_path.cache_clear()
        for D, z in product(values, repeat=2):
            exponents = A, C, D, p, q, z
            rows = coefficients(*exponents)
            for row in rows:
                if min(row) <= 0:
                    raise ValueError("nonpositive coefficient", exponents, row)
                entries += len(row)
            for row, lower in zip(rows, rows[1:]):
                for i in range(len(row) - 1):
                    if row[i] * lower[i + 1] <= row[i + 1] * lower[i]:
                        raise ValueError("nonpositive minor", exponents, row, lower, i)
                    minors += 1
            tables += 1
    print(f"Other powers 1 to {limit}, independently")
    print(f"Arrays checked: {tables}")
    print(f"Positive entries: {entries}")
    print(f"Positive adjacent 2-by-2 minors: {minors}")


def beta_values(x, maximum, degree):
    """Beta integrals against u^x, multiplied by D_maximum(x)."""
    tail = prod(x + j for j in range(degree + 2, maximum + 2))
    return [factorial(i) * prod(x + j for j in range(1, degree - i + 1)) * tail
            for i in range(degree + 1)]


def tree_column(A, C, D, q, b, p, z):
    """Like side_column, with normalized beta integrals at sites 2 and 4."""
    L = A + D
    at_two = beta_values(p, A + C + q, A + b)
    at_four = beta_values(z, C + D, C + D)
    h = [0] * (L + 1)
    for d in range(min(A, b, C, D) + 1):
        first = [[x * y * at_two[i + j + d] for j, y in enumerate(bins(b, d))]
                 for i, x in enumerate(bins(A, d))]
        middle = apply(first, step(b, C, q, d))
        last = [[x * at_four[i + j + d] for j in range(C + 1 - d)]
                for i, x in enumerate(bins(D, d))]
        for i, row in enumerate(apply(middle, last)):
            for j, weight in enumerate(row):
                h[L - i - j - d] += (1 + int(d > 0)) * weight
    out = [0] * (L + 1)
    for j, w in enumerate(h):
        for i, x in enumerate(rising(j)):
            out[i] += x * factorial(L - j) * w
    return out


def tree_matrix(A, C, D, q, p, z):
    """Matrix of coefficients in a,b at the supplied values of p,z."""
    K = C + q
    rows = [[0] * (K + 1) for _ in range(A + D + 1)]
    for b in range(K + 1):
        basis = [1]
        for j in range(K + 1):
            if j != b:
                basis = times_linear(basis, -j)
        scale = (-1) ** (K - b) * comb(K, b) * (factorial(K) // factorial(b))
        col = tree_column(A, C, D, q, b, p, z)
        for row, w in zip(rows, col):
            for i, x in enumerate(basis):
                row[i] += w * scale * x
    return rows


def packing_width(L, K, H, G):
    """Each signed coefficient fits into one base-2^width digit."""
    bound = (factorial(K) * factorial(L + 2) * factorial(G + 2) * factorial(H + 2)
             * sum(comb(K, b) * (factorial(b + K + 1) // factorial(b))
                   * (factorial(K + 1) // (b + 1)) for b in range(K + 1)))
    return (4 * (G + 1) * (H + 1) * bound ** 2).bit_length()


def unpack(number, width, H, G):
    """Decode all coefficients [p^j z^i], including the padding zeros on entries."""
    mask = (1 << width) - 1
    half = 1 << (width - 1)
    rows = []
    for _ in range(G + 1):
        row = []
        for j in range(2 * H + 1):
            x = number & mask
            if x >= half:
                x -= 1 << width
            number = (number - x) >> width
            row.append(x)
        rows.append(row)
    if number:
        raise ArithmeticError("unexpected higher degrees")
    return rows


def cone(terms, x, y):
    """Substitute p=x*(u+v), z=y*v. Output rows indexed by powers of u."""
    P = len(terms[0]) - 1
    Z = len(terms) - 1
    out = [[0] * (P + Z + 1) for _ in range(P + 1)]
    for i, row in enumerate(terms):
        for j, c in enumerate(row):
            a = c * x ** j * y ** i
            for k in range(j + 1):
                out[k][i + j - k] += a * comb(j, k)
    return out


def translate(row):
    """Substitute x+1 into a univariate polynomial in x."""
    return [sum(c * comb(i, j) for i, c in enumerate(row[j:], j))
            for j in range(len(row))]


def positive_on_quadrant(rows, depth=0):
    """Check nonnegativity by splitting one coordinate at one, alternating axes."""
    if all(min(row) >= 0 for row in rows):
        return True
    if depth >= 12:
        return False
    # Substitutions 1+t and 1/(1+t), clearing the latter denominator.
    # Transpose at each split so the axes alternate.
    return all(positive_on_quadrant([translate(col[::direction]) for col in zip(*rows)],
                                    depth + 1)
               for direction in (1, -1))


def four_free(limit):
    entries = minors = tables = 0
    for A, C, D, q in product(range(1, limit + 1), repeat=4):
        L, K, H, G = A + D, C + q, A + C + q, C + D
        width = packing_width(L, K, H, G)
        x, y = A * K, D * C
        matrix = tree_matrix(A, C, D, q, 1 << width, 1 << (width * (2 * H + 1)))
        for row in matrix:
            for number in row:
                terms = unpack(number, width, H, G)
                if any(min(r[:H + 1]) <= 0 or any(r[H + 1:]) for r in terms):
                    raise ValueError("entry failed", A, C, D, q)
                entries += 1
        for i, (row, lower) in enumerate(zip(matrix, matrix[1:])):
            for j in range(K):
                number = row[j] * lower[j + 1] - row[j + 1] * lower[j]
                terms = unpack(number, width, H, 2 * G)
                terms[0][0] -= 1
                if (terms[0][0] < 0
                        or not positive_on_quadrant(cone(terms, x, y))
                        or not positive_on_quadrant(cone(list(zip(*terms)), y, x))):
                    raise ValueError("minor failed", A, C, D, q, i, j)
                minors += 1
        tables += 1
    print(f"Fixed powers A,C,D,q from 1 to {limit}, independently")
    print(f"Polynomial arrays checked: {tables}")
    print(f"Positive entries for all p,z >= 0: {entries}")
    print(f"Positive adjacent 2-by-2 minors for all p,z >= 0: {minors}")


if __name__ == "__main__":
    parser = ArgumentParser()
    parser.add_argument("--two-free", default=6, type=int)
    parser.add_argument("--four-free", default=5, type=int)
    args = parser.parse_args()
    if min(args.two_free, args.four_free) < 1:
        parser.error("limits must be positive")
    two_free(args.two_free)
    four_free(args.four_free)
