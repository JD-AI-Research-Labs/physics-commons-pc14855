# SPDX-License-Identifier: Apache-2.0
"""Direct finite series checks, separate from the formal log calculation."""
from fractions import Fraction as Q
from functools import cache
from itertools import product
from math import comb, factorial


@cache
def moment(n, j):
    return Q(1, comb(n, j))


@cache
def law(k, d, i):
    return tuple(comb(k, j)*comb(d, i-j) for j in range(i+1))


@cache
def radial(offset, i):
    # Coefficients through order three for the law at a large spoke P.
    # Return the expansion in 1/P of 1/binomial(P+offset, i).
    a = [0]*4
    a[i] = factorial(i)
    for u in range(i):
        for j in range(i+1, 4):
            a[j] -= (offset-u)*a[j-1]
    return a


def log_terms(k, l, c, g, H, d, scale):
    # P = 1/z and R = 1/(scale*z).
    T, V = H+k+l, d+g+c
    coeff = [Q(0)]*4
    for i in range(4):
        for j in range(4-i):
            # For fixed inner radial indices i,j multiply the two
            # holomorphic polynomials, then use angular orthogonality.
            vec = [0]*(i+j+1)
            for m, f in enumerate(law(k, d, i)):
                for n, b in enumerate(law(l, c, j)):
                    vec[m+n] += f*b
            wt = sum(v*v*moment(T, b)*moment(V, i+j-b)
                     for b, v in enumerate(vec) if v)
            for m in range(i, 4-j):
                for n in range(j, 4-m):
                    coeff[m+n] += (wt*radial(k+d, i)[m]
                                   * radial(l+c, j)[n]*scale**n)
    one, a, b, e = coeff
    if one != 1:
        raise ValueError(coeff)
    return a, b-a*a/2, e-a*b+a**3/3


def check():
    count = balanced = 0
    for k, l, c, g in product(range(1, 5), repeat=4):
        h = g+c
        w = Q(k*h, l*c)
        for scale in (w, 2*w, w/3):
            values = [Q(0)]*3
            for H, d in product((0, 7), (0, 5)):
                sign = 1 if bool(H) == bool(d) else -1
                T, V = H+k+l, d+h
                a, b, e = log_terms(k, l, c, g, H, d, scale)
                values[0] += sign*a
                values[1] += sign*(b-(k*h-l*c*scale)**2/(T*V))
                if scale == w:
                    formula = 2*k*k*(h*h*(1+w)/(T*(T-1)*V) + w*g*g/(T*(V-1)))
                    values[2] += sign*(e-formula)
            if any(values):
                raise ValueError(k, l, c, g, scale, values)
            count += 1
            balanced += scale == w
    print("Quadratic differences / balanced cubic differences:", count, balanced)


if __name__ == "__main__":
    check()
