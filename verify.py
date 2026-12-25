# SPDX-License-Identifier: Apache-2.0
"""Finite exact checks for the spoke inequalities. Requires Python 3.10+."""

from collections import defaultdict
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, factorial as fac, prod


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def current(n, r):
    """Fourier expansion in spinor coordinates, N=3. Rim edge i joins i to i+1."""
    w = range(len(n))
    degrees = [n[i - 1] + n[i] + r[i] for i in w]
    numerator = 0
    for d in range(min(n) + 1):
        for k in product(*(range(v - d + 1) for v in n)):
            term = 1 if d == 0 else 2
            for i in w:
                b = k[i - 1] + k[i] + d
                term *= (comb(n[i], k[i]) * comb(n[i], k[i] + d)
                         * fac(b) * fac(degrees[i] - b))
            numerator += term
    return Q(numerator, prod(fac(v + 1) for v in degrees))


@cache
def cartesian_terms(n, dim):
    """Expand (1 + dot product)^n, tracking powers of each component."""
    return tuple((a, fac(n) // (prod(map(fac, a)) * fac(n - sum(a))))
                 for a in product(range(n + 1), repeat=dim) if sum(a) <= n)


def monomial(a):
    """Integral of a coordinate monomial under uniform probability on S^(dim-1)."""
    if any(v % 2 for v in a):
        return Q(0)
    return Q(prod(prod(range(1, v, 2)) for v in a),
             prod(range(len(a), len(a) + sum(a), 2)))


@cache
def vertex(a, b, r):
    powers = tuple(x + y for x, y in zip(a, b))
    return sum(comb(r, h) * monomial(powers[:-1] + (powers[-1] + h,))
               for h in range(r + 1))


def cartesian(n, r, dim=3):
    """Second evaluation by transfer of Cartesian monomials, hub on last axis."""
    numerator = Q(0)
    for initial, _ in cartesian_terms(n[-1], dim):
        left = {initial: Q(1)}
        for edge, spoke in zip(n, r):
            right = defaultdict(Q)
            for a, weight in left.items():
                for b, c in cartesian_terms(edge, dim):
                    v = vertex(a, b, spoke)
                    if v:
                        right[b] += weight * c * v
            left = right
        numerator += left[initial]
    return numerator / (2 ** (sum(n) + sum(r)))


def connected(n, i, j):
    """Active rim edges form a path between i and j in at least one direction."""
    return all(n[i:j]) or all(n[j:] + n[:i])


EDGES = ((1, 2), (2, 3), (3, 4), (4, 1),
         (0, 1), (0, 2), (0, 3), (0, 4))


def check_common_vertex(n, i, j):
    """Strictness criterion for two wheel edges incident at any one hub."""
    (hub,) = set(EDGES[i]) & set(EDGES[j])
    (start,) = set(EDGES[i]) - {hub}
    (target,) = set(EDGES[j]) - {hub}
    reached = {start}
    for _ in range(3):
        for edge, power in zip(EDGES, n):
            if power and hub not in edge and reached.intersection(edge):
                reached.update(edge)
    return target in reached


def check_squares(table, indices, classify=False, common_only=False):
    """Check all elementary squares contained in the given table."""
    tested = strict = 0
    for a, value in table.items():
        check(value > 0, a)
        for i, j in combinations(indices, 2):
            if common_only and not set(EDGES[i]).intersection(EDGES[j]):
                continue
            b = a[:i] + (a[i] + 1,) + a[i + 1:]
            c = a[:j] + (a[j] + 1,) + a[j + 1:]
            d = b[:j] + (a[j] + 1,) + b[j + 1:]
            if b in table and c in table and d in table:
                det = value * table[d] - table[b] * table[c]
                check(det >= 0, a, i, j, det)
                if classify:
                    check((det > 0) == connected(a[:4], i - 4, j - 4), a, i, j, det)
                if common_only:
                    check((det > 0) == check_common_vertex(a, i, j), a, i, j, det)
                strict += int(det > 0)
                tested += 1
    return tested, strict


def check_ode(dim, n, d):
    """Laurent coefficients from the normalized integral in dimension.md."""
    twice_alpha = dim - 3
    m = n - d
    c = defaultdict(Q)
    moment = Q(1)
    for k in range(m // 2 + 1):
        if k:
            moment *= Q(2 * k - 1, 2 * k + 2 * d + twice_alpha)
        power = m - 2 * k
        factor = comb(m, 2 * k) * moment / (2 ** power)
        for j in range(power + 1):
            c[power - 2 * j] += factor * comb(power, j)
    for j in range(-m - 2, m + 1):
        a = c[j + 2] * (m + j + 2) * (n + d + twice_alpha + j + 2)
        b = c[j] * (m - j) * (n + d + twice_alpha - j)
        check(a == b, dim, n, d, j, a, b)
    if dim == 3:
        for j in range(m + 1):
            check(c[m - 2 * j] / c[m] == Q(comb(n, j) * comb(n, j + d), comb(n, d)),
                  n, d, j)


def main():
    grid = {a: current(a[:4], a[4:]) for a in product(range(3), repeat=8)}
    for a, value in grid.items():
        check(value == cartesian(a[:4], a[4:]), a)
    print("O(3) matching values on {0,1,2}^8:", len(grid))
    print("Spoke squares (tested, strict):", check_squares(grid, range(4, 8), classify=True))
    print("Common vertex squares (tested, strict):", check_squares(grid, range(8), common_only=True))
    print("All pairs, diagnostic only (tested, strict):", check_squares(grid, range(8)))

    n = (2, 3, 2, 3)
    sample = {(a, b): current(n, (a, 0, b, 1)) for a, b in product(range(9), repeat=2)}
    for (a, b), value in sample.items():
        check(value == cartesian(n, (a, 0, b, 1)), a, b)
    print("Tomar test, matching values:", len(sample))
    print("Opposite spoke squares (tested, strict):", check_squares(sample, range(2)))

    for dim in (4, 5, 6):
        table = {a: cartesian(a[:4], a[4:], dim) for a in product(range(2), repeat=8)}
        print(f"O({dim}) spoke squares (tested, strict):", check_squares(table, range(4, 8), classify=True))

    count = 0
    for dim, n in product(range(3, 13), range(16)):
        for d in range(n + 1):
            check_ode(dim, n, d)
            count += 1
    print("Exact ODE checks:", count)


if __name__ == "__main__":
    main()
