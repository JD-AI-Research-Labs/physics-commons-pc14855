# Arbitrary spoke moments on a wheel

Consider the [Physics Commons problem PC-14855](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855). We prove the lattice inequality when the two exponent vectors agree on the rim, allowing all four spoke powers to vary simultaneously and imposing no bound or symmetry on the common rim powers. This gives every local square indexed by two spokes, whether adjacent or opposite. We give the result for every rim length and more general bases. We also obtain a version for the usual Gibbs measure that covers products of hub correlations.

[Tejasvi Singh Tomar, version 2, Theorem 5.3 and §5.11](https://hexagonmath.org/pdf/2611.01234v2#page=19) proves the shifted moment result on graphs without a four-rim wheel minor and points out the open case of the wheel itself. Proposition 5.44 shows that a density of two opposite spokes need not itself be totally positive. We will apply total positivity to **absolute latitudes and reversed current magnitudes**. Sign averaging yields a different monotonicity statement for the desired observables.

For ordinary exponential couplings alone, [Tomar, Theorem 3.2 and Remark 5.6](https://hexagonmath.org/pdf/2611.01234v2#page=9) already treats products of common-vertex bonds on arbitrary graphs for $N=3,4$ by Dunlop's method. Our focus is the shifted power case. We give an independent proof for the exponential case here because it also handles the added factors in (W1) and works for $N\ge5$ on this graph class. See [the dimension extension](dimension.md) for all $N\ge3$.

## 1. Statements

Let $G$ be a finite simple graph in which no edge belongs to two distinct simple cycles, allowing disconnected components. Add a hub $0$ joined to every vertex. Let $\sigma_i$ be independent uniform points of $S^2$ before weighting. Put
$$
 X_i=\sigma_0\cdot\sigma_i,\qquad
 q_{ij}=\sigma_i\cdot\sigma_j,\qquad u_{ij}=(1+q_{ij})/2.
$$
The base edges $ij\in E(G)$ use one of the following two prescriptions throughout the base.

1. For each edge take $u_{ij}^{n_{ij}}$ with an arbitrary nonnegative integer $n_{ij}$.
2. For each edge take $\exp(J_{ij}q_{ij})$ with arbitrary $J_{ij}\ge0$.

For either prescription multiply by
$$
 \prod_i u_{0i}^{r_i}\,
 \exp\left(\sum_{A} h_A\prod_{i\in A} X_i\right),\qquad r_i,h_A\ge0,        \tag{W1}
$$
where $A$ ranges over subsets of the base vertices. One can also use any finite list of monomials with repeated indices in the exponential, as will be clear from the proof. Normalize to a probability.

**Theorem.** Under this measure, for any two monomials $M,N$ in the $X_i$ with nonnegative integer powers,
$$
             \mathbb E M\ge0,\qquad \operatorname{Cov}(M,N)\ge0.       \tag{W2}
$$
The same inequalities hold by linearity for polynomials with nonnegative coefficients. In particular prescription 2 with $r_i=0$ and only singleton terms in the exponential of (W1) gives the ordinary ferromagnetic $O(3)$ model with arbitrary nonnegative couplings on the cone, and proves both inequalities for the whole algebraic cone of spoke observables.

**Moment consequence.** Write $U(r)$ for the unnormalized integral with base weights fixed and spoke weights as in (W1). For $i\ne j$ let $e_i,e_j$ denote unit vectors in the spoke coordinates. By (W2),
$$
 U(r+e_i+e_j)U(r)-U(r+e_i)U(r+e_j)
 =\tfrac14 U(r)^2\operatorname{Cov}(X_i,X_j)\ge0 .
$$
Thus $U$ is multivariate totally positive of order two (MTP2) in the spoke exponents on each translate $r+\mathbb N_0^{V(G)}$ with $r\ge0$. Indeed the first differences of $\log U$ are nondecreasing in every other coordinate. Sum them along two parallel paths from the coordinatewise minimum and from one of the input points, adding the coordinates where the other input is larger. This gives
$$
                   U(b\wedge c)U(b\vee c)\ge U(b)U(c).
$$
All normalizations are positive since almost every configuration has strictly positive weight. This does not yet compare arbitrary changes of base powers.

## 2. Two positivity facts

For a strictly positive function on a product of intervals and finite chains, MTP2 means that its logarithm has increasing differences in every pair of distinct variables with the rest fixed, by the same telescoping argument. For smooth variables one can check the sign of the mixed derivative. We recall two consequences and include details.

* Summing or integrating out one variable preserves MTP2 when all resulting integrals are finite. For fixed values $x,x'$ of the other variables put $l=x\wedge x'$ and $h=x\vee x'$. Under the probability density proportional to $f(l,z)$, the ratios $f(x,z)/f(l,z)$ and $f(x',z)/f(l,z)$ are nondecreasing in $z$. Their product is at most $f(h,z)/f(l,z)$. Apply the one-dimensional nonnegative covariance inequality for increasing functions, obtained by taking half the expectation of the product of differences on two independent copies.
* A probability with positive MTP2 density has nonnegative covariance for bounded increasing functions. Condition on all but one coordinate. Conditional covariances are nonnegative by the one-dimensional statement. Conditional means are increasing in the other coordinates, since increasing these tilts the conditional distribution by an increasing likelihood ratio. Apply the first bullet and induction to the means. These arguments apply also to product counting measures. For unbounded integration domains one can first work on bounded boxes and then pass to the limit by integrability.

We also need the elementary Ising inequalities. For signs $\epsilon_i=\pm1$ write $\epsilon_A=\prod_{i\in A}\epsilon_i$. Under weights $\exp(\sum_A K_A\epsilon_A)$ for $K_A\ge0$, expectations of all sign products are nonnegative by expanding the exponential. Covariances of two sign products are nonnegative as well. To see this take two copies $\epsilon,\epsilon'$ and insert the product of differences $(\epsilon_A-\epsilon_A')(\epsilon_B-\epsilon_B')$ in the doubled unnormalized weight. Write $a_i=(\epsilon_i+\epsilon_i')/2$, $b_i=(\epsilon_i-\epsilon_i')/2$. Each sum or difference of corresponding products in the two copies has nonnegative coefficients in $a,b$, retaining terms of even or odd $b$-degree respectively. Expand the two differences and the exponential of the sum of Hamiltonian exponents. Every monomial has nonnegative mean under the uniform pairs of signs, since each $(a_i,b_i)$ is uniform on the four signed coordinate vectors and the pairs are independent. This proves the covariance assertion. The same proof allows repeated indices. Thus sign expectations increase with every coupling, and the log partition function has nonnegative first and second partial derivatives in the couplings.

## 3. Latitudes and currents

By rotation fix the hub at the north pole. Write $X_i=\tanh s_i$ and let $\theta_i$ be the azimuth. The measure per base vertex is
$$
 \frac{ds_i}{2\cosh^2s_i}\frac{d\theta_i}{2\pi},\quad
 u_{0i}=\frac{e^{s_i}}{2\cosh s_i},\quad
 u_{ij}=\frac{\cosh(s_i+s_j)+\cos(\theta_i-\theta_j)}
                   {2\cosh s_i\cosh s_j}.                           \tag{W3}
$$
Expand each base edge in the azimuthal difference using integer Fourier indices. Integration of all azimuths forces zero divergence at every vertex. A bridge carries zero, and every simple cycle can carry an arbitrary signed integer current constant around that cycle in cyclic orientation, subject only to the edge supports. Indeed delete one edge from each cycle, leaving a forest. Subtract the circulation determined by each deleted edge. Every edge of the remaining divergence-free forest has zero flow by leaf removal. The cycle edges are disjoint, which proves independence of the **ranges** of the currents.

The Fourier coefficients below are even in the current. Thus we sum each cycle magnitude $d\ge0$ with multiplicity two if $d>0$, one otherwise. Write $d_e$ for its value on an edge, zero on a bridge. For prescription 1 the cycle range is zero through its smallest edge power. For prescription 2 it is all nonnegative integers, or just zero when a coupling on that cycle vanishes. All coefficients are nonnegative and their sums are finite for fixed latitudes, by the explicit series below. The integrated marginal is therefore a positive sum of positive weights. We may truncate each unbounded current to a finite range and take limits at the end, by monotone convergence for weights and domination for bounded observables.

Put $t_i=|s_i|$ and $s_i=\epsilon_i t_i$. After integrating the angles, we have a positive measure on the absolute latitudes, currents and signs. We prove that its marginal on $t$ and the **reversely ordered** cycle magnitudes is MTP2. Also, the conditional means of $M,N$ in these variables are nonnegative and increasing, and their conditional covariance is nonnegative. By §2 and the covariance decomposition this will prove (W2).

At fixed magnitudes and signs the measure, the powers in (W1) and the denominators in (W3) contribute univariate factors in $t_i$ and the fields $r_i t_i\epsilon_i$. The exponential in (W1) adds nonnegative Ising couplings $h_A\prod_{i\in A}\tanh t_i$. Every such coupling is nondecreasing in all $t_i$ and has nonnegative mixed derivatives in distinct $t_i$. This remains true with repetitions. In what follows the univariate factors do not affect MTP2.

## 4. Polynomial edges

For a single edge let
$$
 F_{n,d}(s)=2^{-n}\sum_{k=0}^{n-d}
       \binom nk\binom n{k+d}e^{(n-2k-d)s},\qquad 0\le d\le n .
$$
This is the Fourier coefficient of index $d$ in $(\cosh s+\cos\theta)^n$, by factoring the base as $e^{-s}(e^s+e^{i\theta})(e^s+e^{-i\theta})/2$. It is positive, even and log convex.

**A comparison of successive indices.** For $0\le d<n$ the even function
$$
                 R(s)=F_{n,d}(s)/F_{n,d+1}(s)                        \tag{W4}
$$
is strictly increasing for positive $s$ and log convex on the line. To prove this abbreviate $F_d=F_{n,d}$. It satisfies on $s>0$
$$
 F_d''-2n\coth(s)F_d'+(n^2-d^2)F_d=0 .
$$
Indeed, the coefficients $c_m$ of $e^{ms}$ in $F_d$ satisfy $c_{m+2}((n+m+2)^2-d^2)=c_m((n-m)^2-d^2)$, with zero boundary terms at the ends. This is the equation after multiplication by $\sinh s$.

Put $L_d=(\log F_d)'$, $D=L_d-L_{d+1}$ and $a(s)=2n\coth(s)-L_d(s)-L_{d+1}(s)$. Then
$$
                  D'=a(s)D-(2d+1).
$$
By log convexity of $F_d,F_{d+1}$, the function $a(s)$ decreases strictly to $2d+1$, using the largest exponents $n-d,n-d-1$. The solution $D$ is bounded, so
$$
 D(s)=(2d+1)\int_0^\infty
           \exp\left(-\int_0^v a(s+y)\,dy\right)\,dv .
$$
This is positive and increasing in $s>0$. Evenness and smoothness of $R$ prove the claim. In particular $R$ is convex.

**Conditional signs.** For an edge $ij$ with index magnitude $d$, the sign-dependent factor is $F_d(\epsilon_i t_i+\epsilon_j t_j)$. Up to a positive sign-independent factor, this is a pair interaction of strength
$$
 J_d(t_i,t_j)=\tfrac12\left(\log F_d(t_i+t_j)-\log F_d(t_i-t_j)\right).
$$
It is nonnegative and nondecreasing in both arguments by evenness and log convexity. It also increases weakly as $d$ decreases, by (W4). Thus the sign law is ferromagnetic and its couplings increase in the specified order. A monomial in $X_i$ is a product of signs times a nonnegative increasing function of $t$. The sign inequalities of §2 give both conditional assertions of §3.

**MTP2 in the absolute latitudes with indices fixed.** For each edge independently, expand $F_d(s_i+s_j)$ using its symmetric nonnegative exponential coefficients. Group exponents by magnitude $m_e\ge0$ and use an extra sign $\eta_e$ for their sign. For a zero exponent use either sign with half the coefficient. The joint sign weight now has additional Ising couplings
$$
        m_e t_i\eta_e\epsilon_i + m_e t_j\eta_e\epsilon_j
$$
in the exponent, as well as (W1). The coefficients of the exponential series for the edges give separate univariate weights in each $m_e$. The sign partition function is log supermodular in $(t,m)$, because all Ising couplings are nonnegative, nondecreasing and have nonnegative mixed derivatives in distinct coordinates. Apply the chain rule to the derivatives of the log partition function from §2, initially treating the $m_e$ as continuous. Restrict to their finite supports and sum out $m$ by §2. This gives MTP2 in $t$.

**Changing an index.** During this argument allow independent indices on all edges, even if a temporary assignment need not come from a circulation. In the weight after summing signs, the ratio when changing $d+1$ to $d$ on a single edge $ij$ is
$$
 p R(t_i+t_j)+(1-p)R(t_i-t_j),\qquad
 p=\mathbb P(\epsilon_i=\epsilon_j)
$$
where $p$ uses the former indices. By §2 and the conditional sign analysis, $p\ge1/2$ and $p$ is nondecreasing in all latitudes $t$ and reversed indices on other edges. The ratio increases with $p$ by (W4). At fixed $p\ge1/2$ it is also nondecreasing in either latitude, since $R'$ is odd and increasing and $t_i+t_j\ge|t_i-t_j|$. Thus every mixed comparison involving a reversed index holds. Together with the preceding paragraph this gives joint MTP2. Restricting the edge indices to be constant along cycles preserves joins and meets because all use the same reversed order. The multiplicities of cycle magnitudes are univariate factors. This proves the required marginal assertion for prescription 1.

## 5. Exponential edges

For an edge of strength $J$ the angular coefficient of index magnitude $d$ is
$$
 e^{J\epsilon_i\epsilon_j\tanh t_i\tanh t_j}\,
 I_d(J\operatorname{sech}t_i\operatorname{sech}t_j),
 \qquad
 I_d(z)=\sum_{k\ge0}\frac{(z/2)^{2k+d}}{k!(k+d)!}.
$$
This follows by expanding the two exponentials of $z e^{\pm i\theta}/2$. At $J=0$ only $d=0$ occurs and the edge can be ignored in the sign and magnitude weights. The conditional sign laws are again ferromagnetic and now independent of the currents. Summing signs gives an MTP2 weight in $t$ by the same chain rule.

For $J>0$ the additional $I_d$ factor is MTP2 in $t_i,t_j$ since $v\mapsto\log I_d(e^v)$ is convex by the positive series, and $\log\operatorname{sech}t$ decreases. Also $I_{d+1}(z)/I_d(z)$ increases for $z>0$. Compare Tomar, Lemma 2.2. For an elementary verification, differentiation of the series gives for this ratio $q$
$$
 q'=1-q^2-(2d+1)q/z.
$$
It starts as $z/(2d+2)+O(z^3)$. A first zero of the derivative would have $q''=(2d+1)q/z^2>0$, impossible when approaching from positive derivatives. Hence the ratio of weights for a decrease from $d+1$ to $d$ is nondecreasing in both latitudes. Multiplying the positive factors and imposing the cycle restrictions proves the remaining joint MTP2 assertion, concluding (W2).

## 6. Strictness and equality

Call a base edge active when its power or coupling is positive. For distinct $i,j$ connected by a path of active base edges, the covariance of $X_i,X_j$ is strictly positive. Indeed the event of zero current on every cycle has positive measure, and all $t_i>0$ almost surely. On that event each active edge gives a strictly positive Ising pair coupling. In prescription 1 this follows from strict increase of $F_{n,0}$ on the positive half-line for $n>0$, by its exponential sum. In prescription 2 the assertion follows directly from the pair interaction. Under these conditional sign laws $\operatorname{Cov}(\epsilon_i,\epsilon_j)>0$. In the two-copy expansion of §2 take a simple active path from $i$ to $j$ and retain the factor $2K_{uv} b_u b_v$ once from each pair term on the path. Multiplication by $4 b_i b_j$ leaves a monomial of strictly positive mean. Hence the conditional covariance contributes strictly positively in the decomposition of §3, and the term from the conditional means is nonnegative.

If the extra monomials in (W1) are confined to single active components, spins in different components are independent after fixing the hub. Hence a local spoke square is strict **exactly** when its vertices belong to the same active component. More generally the lattice inequality for $b,c$ is an equality exactly when their restrictions to each active component are comparable. Indeed the integrals factor over components, yielding equality in this case. If some component contains $i,j$ with $b_i>c_i$ and $b_j<c_j$, the path comparison of §1 includes a strictly increasing first difference because of this pair. This classification applies in particular to PC-14855.

## 7. Scope

For the four-rim wheel there are six pairs of distinct spokes and 22 other unordered pairs of distinct edges. This establishes all six spoke comparisons for all exponents. The argument does not require the wheel to be symmetric. For instance the opposing spokes and all choices of rim weights in Tomar, Proposition 5.44, are covered. In that case the failure of total positivity of the original transfer density is compatible with the moment inequality. The [parallel-path extension](theta.md) proves twelve further local inequalities with a common rim vertex in dimension three. The separate [rim argument](rim.md) settles the two disjoint rim pairs.
