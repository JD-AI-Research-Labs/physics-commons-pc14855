# SPDX-License-Identifier: Apache-2.0
"""Exact independent-sector checks for the dimension extension of rim.md."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, prod


def rising(a, m):
    return prod((a+i for i in range(m)), start=Q(1))


@cache
def eigen(a, n, k):
    if k > n:
        return Q(0)
    return rising(a+1, n)*rising(n-k+1, k)/rising(2*a+2, n+k)


@cache
def coeff(a, n, p, k, l):
    if l > k:
        return Q(0)
    return (eigen(a, n, l)*comb(k-p, l-p)*rising(l+a+1, k-l)
            / rising(n+l+2*a+2, k-l))


def harmonic(a, n, r, p):
    total, moment = Q(0), Q(0)
    for d in range(p, n[0]+1):
        x = {d: Q(1)}
        for m, shift in zip(n, r):
            x = {k: v*eigen(a, m, k) for k, v in x.items() if k <= m}
            for _ in range(shift):
                y = {}
                for k, v in x.items():
                    b = (k-p)/(2*(2*k+2*a+1))
                    for j, t in ((k-1, b), (k, Q(1, 2)), (k+1, Q(1, 2)-b)):
                        if t:
                            y[j] = y.get(j, 0) + v*t
                x = y
        val = x.get(d, Q(0))
        total += val
        moment += d*(d+2*a+1)*val
    return total, moment


def path(a, n, r, p):
    total, moment = Q(0), Q(0)
    for degrees in product(*(range(p, m+1) for m in n)):
        w = prod(coeff(a, m, p, degrees[i-1]+r[i-1], degrees[i])
                 for i, m in enumerate(n))
        if not w:
            continue
        total += w
        if not any(r):
            moment += w*degrees[0]*(degrees[0]+2*a+1)
            continue
        for lap in range(min(k for k, s in zip(degrees, r) if s)-p+1):
            for k, s in zip(degrees, r):
                if s and w:
                    x = k-lap
                    b = (x+a)*(x-p)/((x+s+a)*(x+s-p))
                    moment += w*(k*(k+2*a+1)-b*(k+s)*(k+s+2*a+1))
                    w *= b
        if w:
            raise ArithmeticError
    return total, moment


def main():
    count = 0
    for dim in range(3, 10):
        a = Q(dim-3, 2)
        for n in ((0, 3, 2, 1), (3, 2, 1, 2), (3, 2, 3, 2)):
            for r in list(product(range(2), repeat=4)) + [(4, 2, 0, 3)]:
                prev = Q(-1)
                for p in range(min(n)+1):
                    mass, score = harmonic(a, n, r, p)
                    if (mass, score) != path(a, n, r, p) or score < prev*mass:
                        raise ArithmeticError(dim, n, r, p)
                    prev = score/mass
                    count += 1
    print("Matching traces and inserted traces in dimensions 3 to 9:", count)


if __name__ == "__main__":
    main()
