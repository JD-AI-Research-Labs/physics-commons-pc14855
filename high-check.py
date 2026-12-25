# SPDX-License-Identifier: Apache-2.0
"""Exact consistency checks for high.md. Python 3.10+ standard library."""

from fractions import Fraction as Q
from itertools import product
from math import comb, factorial, prod


EDGES = ((1, 0), (2, 0), (3, 0), (4, 0), (1, 2), (2, 3), (3, 4), (4, 1))


def check(ok, *data):
    if not ok:
        raise AssertionError(data)


def grounded_inverse(weights):
    """Return determinant and inverse padded with a zero hub row and column."""
    rows = [[Q(0)] * 5 + [Q(i == j) for j in range(5)] for i in range(5)]
    for (i, j), w in zip(EDGES, weights):
        rows[i][i] += w
        rows[j][j] += w
        rows[i][j] -= w
        rows[j][i] -= w
    det = Q(1)
    for i in range(1, 5):
        pivot = rows[i][i]
        check(pivot > 0, weights, i)
        det *= pivot
        rows[i] = [v / pivot for v in rows[i]]
        for k in range(1, 5):
            if k != i:
                rows[k] = [v - rows[k][i] * w for v, w in zip(rows[k], rows[i])]
    return det, [[Q(0)] * 5] + [row[5:] for row in rows[1:]]


def test_point(weights, balanced):
    a, p, q, z, A, b, C, D = weights
    det, G = grounded_inverse(weights)
    u = [row[1] for row in G]
    v = [row[2] - row[3] for row in G]
    cofactor = A * (q + C) * z + A * q * (C + D) - D * C * p
    check((u[2] - u[3]) * det == v[1] * det == cofactor, weights)
    check((cofactor == 0) == balanced, weights)
    h = [row[i] for i, row in enumerate(G)]
    wick = -2 * sum(h)
    energy = Q(0)
    slope = Q(0)
    for (i, j), w in zip(EDGES, weights):
        resistance = h[i] + h[j] - 2 * G[i][j]
        wick += w * (h[i] ** 2 + h[j] ** 2 - 2 * G[i][j] ** 2)
        energy += w * ((h[i] - h[j]) ** 2 + resistance ** 2)
        if balanced:
            # At zero transfer the mixed derivative of G vanishes.
            # Differentiate the original fourth moments, including the weights.
            slope += 2 * w * (u[i] * v[i] - u[j] * v[j]) ** 2
            if (i, j) == (1, 0) or (i, j) == (2, 3):
                r = v if (i, j) == (1, 0) else u
                slope -= 2 * (h[i] * r[i] ** 2 + h[j] * r[j] ** 2
                              - 2 * G[i][j] * r[i] * r[j])
    check(2 * wick == -energy, weights, wick, energy)
    if balanced:
        formula = 2 * (z + C + D) * (u[4] - u[2]) ** 2 * v[4] ** 2
        check(slope == formula > 0, weights, slope, formula)
        check((u[4] - u[2]) * C * (A + p) == q * A * u[1], weights)
        check(-v[4] * (A * (z + C + D) + D * C) == A * C * (v[2] - v[3]),
              weights)
    return slope


def check_laplacian():
    count = 0
    for A, C, D, q in product(range(1, 4), repeat=4):
        for a, b, z in product((0, Q(1, 3), 9), (0, Q(3, 2), 20), (0, 1, 10**4)):
            p = Q(A * ((q + C) * z + q * (C + D)), D * C)
            test_point((a, p, q, z, A, b, C, D), True)
            test_point((a, p + 1, q, z, A, b, C, D), False)
            count += 1
    print("Cofactor and Wick checks, balanced and off balance:", count, count)
    slope = test_point((1, 4, 1, 1, 1, 1, 1, 1), True)
    check(slope == Q(1, 1944), slope)
    print("First correction at (1,4,1,1,1,1,1,1):", slope)


def matmul(left, right):
    cols = list(zip(*right))
    return [[sum(x * y for x, y in zip(row, col)) for col in cols] for row in left]


def current(weights):
    """Exact spinor expansion of mixed.md, here with integer powers on all edges."""
    spokes, rim = weights[:4], weights[4:]
    degrees = [spokes[i] + rim[i - 1] + rim[i] for i in range(4)]
    fac = [factorial(i) for i in range(max(degrees) + 2)]
    numerator = 0
    for d in range(min(rim) + 1):
        matrices = []
        for i, m in enumerate(rim):
            factors = [comb(m, k) * comb(m, k + d) for k in range(m + 1 - d)]
            vertex = [fac[j] * fac[degrees[i] - j] for j in range(degrees[i] + 1)]
            matrices.append([[c * vertex[j + k + d] for k, c in enumerate(factors)]
                             for j in range(rim[i - 1] + 1 - d)])
        left = matmul(matrices[0], matrices[1])
        right = matmul(matrices[2], matrices[3])
        trace = sum(z * right[j][i] for i, row in enumerate(left)
                    for j, z in enumerate(row))
        numerator += trace if d == 0 else 2 * trace
    return Q(numerator, prod(fac[v + 1] for v in degrees))


def finite_moments():
    print("N, N^3 times the excess of the moment cross ratio over one")
    for n in (1, 2, 4, 8, 16, 32):
        values = {(i, j): current((n + i, 4 * n, n, n, n, n + j, n, n))
                  for i, j in product(range(2), repeat=2)}
        cross = values[0, 0] * values[1, 1] / (values[0, 1] * values[1, 0])
        check(cross > 1, n, cross)
        print(n, format(float(n**3 * (cross - 1)), ".10g"))
    print("Predicted limit:", format(float(Q(1, 1944)), ".10g"))


if __name__ == "__main__":
    check_laplacian()
    finite_moments()
