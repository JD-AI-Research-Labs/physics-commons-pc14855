# SPDX-License-Identifier: Apache-2.0
"""Exact diagnostics for the angular-degree method. Python standard library."""
from fractions import Fraction as Q
from math import comb, factorial
from functools import cache
from itertools import product


@cache
def lam(n, k):
    if k < 0 or k > n:
        return Q(0)
    return Q(factorial(n)**2, factorial(n-k)*factorial(n+k+1))


@cache
def row(p, k):
    return {j: Q(a, 2*(2*k+1)) for j, a in
            ((k-1, k-p), (k, 2*k+1), (k+1, k+p+1)) if a}


def apply_T(p, weights):
    result = {}
    for k, val in weights.items():
        for j, a in row(p, k).items():
            result[j] = result.get(j, 0) + val*a
    return result


def diagonal(n, r, p):
    entries = []
    for start in range(n[0]+1):
        if start < p:
            entries.append(Q(0))
            continue
        x = {start: Q(1)}
        for m, shift in zip(n, r):
            x = {k: a*lam(m, k) for k, a in x.items() if k <= m}
            for _ in range(shift):
                x = apply_T(p, x)
        entries.append(x.get(start, Q(0)))
    return entries


def response(path, r, p):
    """Scalar expansion of the Q insertion immediately after rim edge 0."""
    if not any(r):
        return path[0]*(path[0]+1)
    survival, result = Q(1), Q(0)
    for a in range(min(k for k, s in zip(path, r) if s)-p+1):
        for k, s in zip(path, r):
            if not s:
                continue
            x = k-a
            b = Q(x*(x-p), (x+s)*(x+s-p))
            result += survival*(k*(k+1)-b*(k+s)*(k+s+1))
            survival *= b
            if not survival:
                return result
    raise ArithmeticError


def beta_trace(n, r, p):
    """Alternative monomial-basis trace, r[i] at vertex AFTER edge i."""
    f = factorial
    total, moment = Q(0), Q(0)
    for path in product(*(range(p, m+1) for m in n)):
        w = Q(1)
        for i, l in enumerate(path):
            k, m = path[i-1]+r[i-1], n[i]
            if k < l:
                w = Q(0)
                break
            w *= Q(f(m)**2*f(k)*f(k-p),
                   f(m+k+1)*f(m-l)*f(k-l)*f(l)*f(l-p))
        if w:
            total += w
            moment += w*response(path, r, p)
    return total, moment


def check(ok):
    if not ok:
        raise ArithmeticError


def main():
    f = factorial
    for p in range(10):
        for m in range(p, 12):
            for k in range(p, m+3):
                check(sum(val*lam(m, j) for j, val in row(p, k).items())
                      == Q(m+1-p, m+1)*lam(m+1, k))
    for m, n in product(range(11), repeat=2):
        for k in range(12):
            check(lam(m, k)*lam(n, k)
                  == Q(f(m)*f(n), f(m+n+1)) *
                  sum(comb(m, l)*comb(n, l)*lam(l, k)
                      for l in range(min(m, n)+1)))
    print("Both column recurrences agree exactly.")
    count = 0
    for n in list(product(range(3), repeat=4)) + [(3, 5, 3, 6), (5, 4, 3, 3), (2, 4, 5), (4, 3, 3, 3, 2)]:
        for r in list(product(range(2), repeat=len(n))) + [tuple(range(len(n)))]:
            prev = Q(-1)
            for p in range(min(n)+1):
                diag = diagonal(n, r, p)
                total, moment = beta_trace(n, r, p)
                check(sum(diag) == total)
                check(sum(k*(k+1)*v for k, v in enumerate(diag)) == moment)
                check(prev <= moment/total)
                prev = moment/total
                count += 1
    print("Matching traces and inserted traces:", count)
    n = (6, 10, 4, 10)
    r = (0, 2, 2, 0)
    a, b = [diagonal(n, r, p) for p in (0, 1)]
    print("Harmonic label ratios at 5 and 6:", b[5]/a[5], b[6]/a[6])
    check(b[5]*a[6] > b[6]*a[5])


if __name__ == "__main__":
    main()
