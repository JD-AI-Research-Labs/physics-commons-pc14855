# Rim comparisons, 25 December 2026

The [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855) asks for MTP2 of all eight powers, including mixed spoke and rim changes. The rim theorem covers the six pairs of rim edges and all lattice comparisons that leave the spoke powers fixed. Tomar's [§5.11](https://hexagonmath.org/pdf/2611.01234v2#page=40) gives examples where transfer-density total positivity fails for a spoke pair and for adjacent rim edges. The question about the moments therefore requires a different comparison.

## Development, UTC

* 22:38–22:41. Fixing the hub made a harmonic degree path available in each angular sector. The tridiagonal transfer gives fixed-sector MTP2. This observation was also made in parallel in the work on neighboring pairs. Comparing the sectors by a monotone likelihood ratio in the harmonic degree failed. A basis of latitude monomials instead produced the positive factorial formula (R2).
* 22:41–22:45. Tried to compare the ensuing hypergeometric transitions after normalization to Markov kernels. A cyclic trace has an extra closure constraint. The obvious open-chain ordering did not settle it. A useful preliminary case was obtained by cutting at an edge whose power equals the frequency magnitude. The harmonic degree there is forced to its smallest value. The resulting open arcs propagate nonnegative mixtures of the sequences $\lambda_m$.
* 22:46–22:49. The key simplification was to compare only the mean of the Casimir eigenvalue $k(k+1)$, suggested within the team by the ratio of adjacent rim powers. In the monomial basis the Casimir has just two terms. Moving it through a spoke leaves a positive scalar source and a diagonal factor for the next turn. Iterating and subtracting the lower reference level $q_{p+a}$ gave (R7) and the missing monotonicity.
* 22:49–22:51. Wrote the trace argument and checked both the ordinary and inserted traces in exact arithmetic. The rim proof supersedes the preliminary missing-edge argument.
* 22:53–22:55. Adapted the monomial expansion to the beta latitude density in dimension $N$. The new parameters preserve the signs in the source and the continuation term. A diagnostic initially used floating point for empty products. Starting the product with the rational number one fixed the check, which was rerun for dimensions three through nine.

## A stronger assertion fails

The following gives a counterexample to likelihood-ratio ordering of individual harmonic labels as the frequency magnitude increases. Take rim powers $(6,10,4,10)$ and spoke powers $(0,2,2,0)$ in the terminal-vertex convention of [rim.md](rim.md). Write $A_p(k)$ for the contribution in (R1) with first label $k$. The exact ratios are

$$
 \frac{A_1(5)}{A_0(5)}=\frac{258}{275}>
 \frac{14}{15}=\frac{A_1(6)}{A_0(6)}.
$$

This explains why the change of basis is useful. The desired mean comparison (R8) is weaker.

## Exact diagnostics

Run the following command in this directory.

~~~sh
python3.11 -IB -W error check.py
~~~

The output was

~~~text
Both column recurrences agree exactly.
Matching traces and inserted traces: 1928
Harmonic label ratios at 5 and 6: 258/275 14/15
~~~

The first tests concern the preliminary open-chain construction. With the convention in [rim.md](rim.md), $T_p\lambda_m=(m+1-p)\lambda_{m+1}/(m+1)$ on degrees $k\ge p$ when $m\ge p$. Pointwise multiplication by another eigenvalue sequence uses

$$
 \lambda_m\lambda_n=\frac{m!\,n!}{(m+n+1)!}
 \sum_{l=0}^{\min(m,n)}\binom ml\binom nl\lambda_l .
$$

Both follow directly from the factorial formula, the second by Vandermonde's identity. Neither is needed for the final proof. The main tests compare the mass and the quadratic observable from the harmonic representation with those from the path recursion. The program checks all four-edge rims with powers at most two and binary spoke powers, additional asymmetric spoke choices and individual larger examples at lengths three, four and five. The proof does not depend on these finite calculations.

The separate dimension check compares both traces from the two bases in [the generalization](rim-dimension.md), including the monotonicity of the inserted trace after normalization.

~~~sh
python3.11 -IB -W error dimension-check.py
~~~

~~~text
Matching traces and inserted traces in dimensions 3 to 9: 714
~~~
