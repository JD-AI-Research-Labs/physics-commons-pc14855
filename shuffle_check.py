"""Exact diagnostics for shuffle.md. Run with python3 -IB shuffle_check.py."""
from collections import defaultdict
from fractions import Fraction as F
from itertools import product
from math import comb, factorial


def require(condition):
    if not condition:
        raise ArithmeticError("subset identity failed")


def rows(A, D, p, z, C, q, b):
    # F_b(x) = sum row[k] x^(A+D-k) (1-x)^k.
    # After conjugating the odd rim coordinates, keep the coefficients
    # of the product of the four binomials, then square them.
    coeff = defaultdict(int)
    for i, j, m, n in product(*(range(d + 1) for d in (A, D, C, b))):
        coeff[i + j, i + n, m + n, m + j] += (
            comb(A, i) * comb(D, j) * comb(C, m) * comb(b, n)
        )
    powers = (p + A + b, q + C + b, z + C + D)
    row = [0] * (A + D + 1)
    for (k, r, s, t), c in coeff.items():
        w = c * c
        for deg, i in zip(powers, (r, s, t)):
            w *= factorial(i) * factorial(deg - i)
        row[k] += w
    den = 1
    for deg in powers:
        den *= factorial(deg + 1)
    return [F(w, den) for w in row]


def overlap(A, D, K, L, q, i, j):
    # Return Y_k from (7). Keep binomial ratios scaled by a common factor.
    n = A + D
    h = i + j + q
    scale = comb(K, A)*comb(L, D)
    y = [F(0)]*(n+1)
    for r in range(min(K-i, A)+1):
        for s in range(min(L-j, D)+1):
            w = [0]*(min(i+j, n-r-s)+1)
            for d in range(r, min(A, i+r)+1):
                for e in range(s, min(D, j+s)+1):
                    w[d+e-r-s] += (comb(K-d, K-A)*comb(L-e, L-D)
                                   * comb(i, d-r)*comb(j, e-s))
            mult = comb(K-i, r)*comb(L-j, s)
            for m, v in enumerate(w):
                y[r+s+m] += F(mult*v*v, comb(h, m)*scale**2)
    return y


def coefficients(A, D, p, z, C, q):
    K, L = A + p, D + z
    out = {}
    for i, j in product(range(K+1), range(min(C, L)+1)):
        y = overlap(A, D, K, L, q, i, j)
        require(y[0] == 1)
        if i:
            require(all(x >= v for x, v in zip(out[i-1, j], y)))
            if j == 0:
                require(out[i-1, j][1] > y[1])
        if j:
            require(all(x >= v for x, v in zip(out[i, j-1], y)))
        out[i, j] = y
    return out


def predicted(A, D, p, z, C, q, b, out):
    K, L = A + p, D + z
    row = [F(0)]*(A+D+1)
    for (i, j), y in out.items():
        w = F(comb(K, i)*comb(b, i)*comb(L, j)*comb(C, j), q+i+j+1)
        for k, v in enumerate(y):
            row[k] += w*v
    c = F(factorial(K)*factorial(b)*factorial(L)*factorial(C),
          factorial(K+b+1)*factorial(L+C+1))
    return [c*v for v in row]


def invert_moments(values):
    # Reconstruct the coefficients of a polynomial in y from its moments.
    n = len(values)
    a = [[F(1, i+j+1) for j in range(n)] + [values[i]] for i in range(n)]
    for i in range(n):
        a[i] = [v / a[i][i] for v in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [u - a[j][i]*v for u, v in zip(a[j], a[i])]
    return [r[-1] for r in a]


def edges(args):
    A, D, p, z, C, q = args
    # Integrating vertex 3 on the prescribed circle gives y-degree <= q+C.
    data = [rows(*args, b) for b in range(q+C+1)]
    for u in (0, 1):
        if u == 0:
            s = [r[-1] for r in data]
            t = [r[-2] - (A+D)*r[-1] for r in data]
        else:
            s = [r[0] for r in data]
            t = [(A+D)*r[0] - r[1] for r in data]
        f, g = map(invert_moments, (s, t))
        F0 = sum(v*u**i for i, v in enumerate(f))
        Fx = sum(v*u**i for i, v in enumerate(g))
        Fy = sum(i*v*u**(i-1) for i, v in enumerate(f) if i)
        Fxy = sum(i*v*u**(i-1) for i, v in enumerate(g) if i)
        yield F0, Fx/F0, Fy/F0, Fxy/F0, (F0*Fxy - Fx*Fy)/F0**2


def thresholds():
    for m, a, expected in [(4, 0, F(9, 8)), (6, 1, F(1138, 725)),
                           (11, 5, F(53225, 25807))]:
        values = []
        for A in range(1, m):
            for p in range(1, m-1):
                for q in range(1, m-p):
                    args = (A, m-A, p, m-p-q, 1, q)
                    r = rows(*args, 1)
                    out = {(i, j): overlap(A, m-A, A+p, 2*m-A-p-q, q, i, j)
                           for i, j in product(range(2), repeat=2)}
                    require(r == predicted(*args, 1, out))
                    w = [v*factorial(k)*factorial(a+m-k) for k, v in enumerate(r)]
                    mean = sum(k*x for k, x in enumerate(w))/sum(w)
                    t = (a+m+1-mean)/(a+m+2)
                    values.append(t/(1-t)-a-1)
        require(len(values) == (m-1)*comb(m-1, 2))
        require(min(values) == expected > F(m-a-2, 2))
        print("Minimum effective power (m, count, value):", m, len(values), min(values))


def second_test(A, D, p, z, q):
    K, L, N = A+p, D+z, A+D
    H, T = {}, {}
    for i, j in product(range(K+1), range(L+1)):
        y = overlap(A, D, K, L, q, i, j)
        w = [v*factorial(k)*factorial(N-k) for k, v in enumerate(y)]
        H[i, j] = sum(w)/(q+i+j+1)
        T[i, j] = sum(x*(N+1-k) for k, x in enumerate(w))/sum(w)
        require(H[i, j] > 0)
        if i:
            require(T[i, j] >= T[i-1, j])
            if not j:
                require(T[i, j] > T[i-1, j])
        if j:
            require(T[i, j] >= T[i, j-1])
        if i and j:
            require(H[i, j]*H[i-1, j-1] >= H[i-1, j]*H[i, j-1])


def exhaust_five():
    pending = {(A, 5-A, p, z, 5-p-z)
               for A in range(1, 5) for p in range(1, 4) for z in range(1, 5-p)}
    tested = set()
    extra = 0
    while pending:
        args = pending.pop()
        if args in tested:
            continue
        tested.add(args)
        require(len(tested) <= 221)
        A, D, p, z, q = args
        N = A+D
        row = rows(A, D, p, z, 1, q, 1)
        w = [v*factorial(k)*factorial(N-k) for k, v in enumerate(row)]
        t = sum(v*(N+1-k) for k, v in enumerate(w))/((N+2)*sum(w))
        if t > F(5, 7):
            continue
        second_test(*args)
        extra += 1
        for i in range(5):
            child = list(args)
            child[i] += 1
            if min(sum(child[:2]), sum(child[2:])) == 5:
                pending.add(tuple(child))
    require((len(tested), extra) == (221, 68))
    print("M=5 tuples and second tests:", len(tested), extra)


def main():
    count = 0
    for args in product((1, 2, 3), repeat=6):
        out = coefficients(*args)
        for b in range(5):
            row = rows(*args, b)
            require(row == predicted(*args, b, out))
            count += 1
    print("Matching coefficient arrays:", count)
    thresholds()
    exhaust_five()
    for m in range(5):
        n = m + 11
        args = (1, 5, 3*n, n, 1, 5)
        opposite, aligned = edges(args)
        base = F(factorial(6)*factorial(3*n)*factorial(5)*factorial(n),
                 factorial(3*n+8)*factorial(n+7))
        predicted_value = -F(1625568 + 2832324*m + 633304*m*m
                             + 50139*m**3 + 1341*m**4, 6*(25*n+13)**2)
        require(opposite[0] == base*(25*n+13))
        require(opposite[-1] == predicted_value < 0)
        require(aligned[-1] > 0)
        if m == 0:
            first = opposite[-1]
    print("Opposite corner polynomial checks:", 5)
    print("Mixed log derivative at the opposite corner, n=11:", first)


if __name__ == "__main__":
    main()
