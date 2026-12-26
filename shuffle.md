# A finite subset model for the disjoint spoke and rim comparison

For the four-rim wheel let $U(a,b)$ be the expectation of the product of bond powers with independent uniform spins on the unit two-sphere and $u_{ij}=(1+\sigma_i\cdot\sigma_j)/2$. Use these exponents.

| Edge | 01 | 02 | 03 | 04 | 12 | 23 | 34 | 41 |
|---|---|---|---|---|---|---|---|---|
| Power | $a$ | $p$ | $q$ | $z$ | $A$ | $b$ | $C$ | $D$ |

**Theorem.** Suppose $A,D,C,q$ are positive integers and $p,z$ are nonnegative integers. Put
$$
 M=\min(A+D,p+q+z).
$$
For real $0\le a<a'$ and integers $0\le b<b'$,
$$
 U(a,b)U(a',b')>U(a',b)U(a,b')
 \qquad\text{if}\qquad (a+1)(a'+1)\ge M(M-1). \tag{1}
$$
There is a second sufficient condition for comparisons with $a'-a\ge1$. Define
$$
 \rho=\frac{Ap}{A+p}+\frac{Dz}{D+z},\qquad
 \lambda=\frac{M-\rho}{M+a}.
$$
The strict comparison in (1) also holds when $a'\ge a+1$ and
$$
 \sum_{k=2}^M(k-1)\lambda^k\le1. \tag{2}
$$

In particular each of the following suffices for the elementary comparison $a'=a+1$, $b'=b+1$.

* The spoke power satisfies $a\ge M-2$ or $a\ge M-2\rho$.
* Both $p\ge A$ and $z\ge D$, with arbitrary comparison powers.
* All background powers are positive and $M\le3$, again with arbitrary comparison powers. For integer $a$ and positive background powers, §6 gives all $a\ge M-5$ and even $a\ge M-6$ when $M\ge11$. Thus $M\le5$ has no restriction on the comparison powers in the integer problem.

By symmetry this applies to all eight disjoint spoke and rim pairs in [PC-14855](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855). The unrestricted statement remains open.

The key representation expresses the density of $x=u_{01}$ under the remaining powers, divided by its value at $1$, as the probability generating function of the size of the set difference of two random subsets of equal size. Increasing $b$ weakly decreases all binomial moments of the overlap, both for the subsets and for their complements.

## 1. Two paths and their indices

Let $F_b(x)$ denote the conditional mean of all factors except $u_{01}^a$ given $u_{01}=x$. Fix the hub at the north pole. Represent each remaining spin by a complex coordinate $Z_i$ with $u_{0i}=1/(1+|Z_i|^2)$ and argument equal to its azimuth. Then
$$
 u_{ij}=u_{0i}u_{0j}|1+\overline{Z_i}Z_j|^2.
$$
Write $K=A+p$, $L=D+z$, $N=A+D$. At $x=1$ the tilted law of the remaining three spins is proportional to
$$
 u_{02}^{K} u_{04}^{L} u_{03}^q u_{23}^b u_{34}^C.
$$
For general $x$ average over the phase of $Z_1$ in the two factors for edges 12 and 14. This yields
$$
 \frac{F_b(x)}{F_b(1)}=\sum_{k=0}^N x^{N-k}(1-x)^k
 \mathbb E\left|\sum_{d+e=k}\binom Ad\binom De Z_2^d Z_4^e\right|^2. \tag{3}
$$
The expectation uses the tilted law at $x=1$. The powers of $u_{02},u_{04}$ ensure integrability. Identities at the endpoints are understood by continuity.

Conditional on spin 3, vertices 2 and 4 are independent. For $w=u_{03}$, integration at vertex 2 gives
$$
 \int u_{02}^{K} u_{23}^{b}\,d\sigma_2
 =\frac{K!\,b!}{(K+b+1)!}\sum_{i=0}^K \binom Ki\binom bi w^i. \tag{4}
$$
Indeed, condition on the uniform variable $v=u_{02}$. Then $u_{23}=|\sqrt{vw}+e^{\mathrm i\theta}\sqrt{(1-v)(1-w)}|^2$ for a uniform angle $\theta$. Expanding, integrating the angle and then integrating $v$ gives the prefactor in (4) times
$\sum_j\binom bj w^j(1-w)^{b-j}\binom{K+j}j$.
Use $\binom{K+j}j=\sum_i\binom Ki\binom ji$ and the binomial factorial moments.

View the summands in (4) as weights for an auxiliary index $I$ given spin 3. Use an independent index $J$ at vertex 4 with powers $L,C$, conditional on the same spin. The resulting law and conditional distribution are
$$
 \begin{aligned}
 \mathbb P_b(I=i,J=j)&\ \propto
 \binom Ki\binom bi\binom Lj\binom Cj\frac{1}{q+i+j+1},\\
 w\mid i,j&\quad\text{has density }(q+i+j+1)w^{q+i+j}.
 \end{aligned} \tag{5}
$$
In particular for $m\le q+i+j$ the conditional mean of $|Z_3|^{2m}$ is $1/\binom{q+i+j}m$ by the beta integral.

We need all moments in (3). For any complex $t$, rotate the first axis in (4) from 0 to the spin of coordinate $\bar t$. Multiplying by $(1+|t|^2)^K$ and dividing by the original integral gives
$$
 \mathbb E[|1+tZ_2|^{2K}\mid\sigma_3]
 =\mathbb E[(1+|t|^2)^{K-I}|1+tZ_3|^{2I}\mid\sigma_3]. \tag{6}
$$
Here the left expectation uses the conditional spin law and the right one the conditional index law. Comparing coefficients of $t^d\bar t^{d'}$ gives the moment of $Z_2^d\overline{Z_2}^{d'}$ times $\binom Kd\binom K{d'}$. The summand at $I=i$ is
$$
 \sum_r\binom{K-i}r\binom i{d-r}\binom i{d'-r}
       Z_3^{d-r}\overline{Z_3}^{d'-r}.
$$
Use only terms with valid binomial indices throughout, or equivalently take invalid binomials in numerators as zero and omit terms with zero denominator.

Apply this formula and its vertex 4 counterpart to the squared sum in (3). For fixed $i,j$, define
$$
 W_{r,s,m}=
 \sum_{\substack{d+e=r+s+m\\0\le d\le A,\ 0\le e\le D}}
 \frac{\binom Ad\binom De}{\binom Kd\binom Le}
 \binom i{d-r}\binom j{e-s}.
$$
The coefficient in (3) is $\mathbb E_b Y_k(I,J)$, where
$$
 Y_k(i,j)=\sum_{r+s+m=k}
 \binom{K-i}r\binom{L-j}s\frac{W_{r,s,m}^2}{\binom{q+i+j}m}. \tag{7}
$$
Here $r,s,m$ are nonnegative, $r\le K-i$, $s\le L-j$ and $m\le i+j$. Indeed for a common $r,s$ the two powers of $Z_3$ and its conjugate are both $m=k-r-s$. The two copies of the sum give the square in (7), and (5) supplies the denominator.

## 2. A random subset and its overlap

Take three disjoint sets of sizes $K,L,q$. Choose a subset $S$ consisting of a uniform $A$-subset of the first and an independent uniform $D$-subset of the second. Let $H$ contain the first $i$ positions of the first set, the first $j$ of the second and the entire third set. Apply a uniformly random permutation within $H$ to $S$, leaving the other positions fixed. Write $T$ for the resulting subset. All choices here are conditional on $i,j$.

For a fixed $k$-subset $B$, let $r,s$ count its positions outside $H$ in the first two sets and let $m$ count its positions in $H$. Then
$$
 \mathbb P(B\subseteq T)=\frac{W_{r,s,m}}{\binom{q+i+j}m}.
$$
In fact the inverse image of the $m$ positions is a uniform $m$-subset of $H$. To be contained in $S$ it must avoid the third set. Choosing $d-r$ positions in the first set and $e-s$ in the second gives the two binomial factors in $W$. The probability that $S$ contains the resulting $d$ and $e$ prescribed positions is the ratio of binomial coefficients there.

Take two independent copies $T,T'$ given $i,j$, including independent initial subsets and independent permutations. Summing the squares of the inclusion probabilities gives
$$
 Y_k(i,j)=\mathbb E\binom{|T\cap T'|}k.
$$
The binomial theorem in (3) now gives the promised representation, where the expectation first draws $i,j$ by (5),
$$
 \frac{F_b(x)}{F_b(1)}=\mathbb E_b x^{R},\qquad
 R=N-|T\cap T'|=|T\setminus T'|. \tag{8}
$$
We can equally use complements since $|T^c\setminus (T')^c|=R$. For the rest of the proof choose the smaller of the two subset sizes $N$ and $K+L+q-N=p+q+z$, breaking ties arbitrarily. Denote the resulting subsets by $B_1,B_2$ and set $V=|B_1\cap B_2|=M-R$.

## 3. Projection and strictness

For fixed $k$, the function
$$
 (i,j)\longmapsto\mathbb E\left[\binom Vk\mid i,j\right]
$$
is nonincreasing in each index. Indeed take the vector indexed by all $k$-subsets whose entries are their inclusion probabilities before the permutation, using complements if appropriate. Averaging this vector over permutations of $H$ gives the new inclusion probabilities. Their squared Euclidean norm is the displayed expectation by independence. Enlarging $H$ amounts to averaging this new vector again over the larger permutation group, because that group contains the old one. Averaging permutations cannot increase squared norm.

For $k=1$ the initial probabilities are $A/K,D/L,0$ on the three sets, or their complements. At $j=0$ each step $i\to i+1$ decreases the squared norm strictly, since the current mean on $H$ differs from the value at the new position by $(A/K)q/(q+i)>0$ in absolute value.

The conditional law of $j$ given $i$ in (5) is stochastically increasing in $i$. Its probability ratio at $i+1$ against $i$ is proportional to $(q+i+j+1)/(q+i+j+2)$, increasing in $j$. For any increasing test function the comparison follows by taking its covariance with that ratio. Thus averaging the displayed expectation over $j$ leaves a nonincreasing function of $i$, strictly decreasing for $k=1$ since $j=0$ always has positive mass. Finally the marginal on $i$ increases stochastically as $b$ increases. On raising $b$ by one the probability ratio on the old support is proportional to $(b+1)/(b+1-i)$ and the support can grow only at the upper end. The laws differ at every step, including the first from $b=0$. Hence
$$
 c_k(b):=\mathbb E_b\binom Vk\ \ge\ c_k(b')\qquad (b<b'),
$$
strictly for $k=1$ and with $c_0=1$.

## 4. The comparison

By (8) and the beta integral,
$$
 W_b(a):=\frac{U(a,b)}{F_b(1)}
 =\mathbb E_b\frac{1}{a+R+1}
 =\sum_{k=0}^M c_k(b)\int_0^1 x^{a+M-k}(1-x)^k\,dx. \tag{9}
$$
In $W_b-W_{b'}$ only terms $k\ge1$ occur and they have nonnegative coefficients, with a positive one at $k=1$. The ratio of the integral at $a'$ to the integral at $a$ is largest among these terms at $k=1$. Indeed the integral equals $k!/\prod_{j=0}^k(a+M+1-j)$ and each further factor in the ratio is less than one. Therefore
$$
 \frac{W_b(a')-W_{b'}(a')}{W_b(a)-W_{b'}(a)}
 \le \frac{(a+M)(a+M+1)}{(a'+M)(a'+M+1)}
 \le \frac{a+1}{a'+1}
 < \frac{W_{b'}(a')}{W_{b'}(a)}.
$$
The middle inequality is exactly the hypothesis in (1), by cross multiplication. The last follows from the first expectation in (9) since $(a+R+1)/(a'+R+1)$ is strictly increasing in $R$ and $R>0$ has positive probability. For instance $i=1,j=0$ has positive probability at $b'\ge1$ and the permutation can exchange a selected position with an unselected one from the third set. Rearrangement proves (1).

## 5. A stronger bound from the initial subsets

Write $B_k(a)$ for the beta integral in (9). Before the permutation the two independent subsets have expected overlap $M-\rho$. Indeed the expected size of the difference of the two original subsets is $Ap/K+Dz/L$, unchanged when taking complements. For every $b$ we have
$$
 c_k(b)\le\binom Mk\left(\frac{M-\rho}{M}\right)^k.
$$
By §3 it suffices to prove this at $i=j=0$, when the permutation leaves the subset unchanged. Fix the first subset. For its $M$ positions take the marginal probabilities of inclusion in the second subset. Their sum is $M-\rho$ regardless of the choice of the first subset, since the block counts are fixed. Sampling without replacement within either independent block can only decrease the conditional probability of choosing the next specified position after previous successes. Membership in the third block is deterministic. Thus the probability of simultaneous inclusion of any $k$ positions is at most the product of their marginal probabilities. Summing and applying the elementary symmetric mean inequality gives the bound. Indeed among nonnegative variables of given sum the $k$-th elementary symmetric sum is maximized at equality. Averaging the largest and smallest entries cannot decrease it, since their sum is unchanged and their product increases. Repetition converges to equality by the decrease of the sum of squares.

Consequently
$$
 \frac{c_k(b')B_k(a)}{B_0(a)}
 \le \left(\frac{M-\rho}{M}\right)^k
    \prod_{j=0}^{k-1}\frac{M-j}{M+a-j}
 \le \lambda^k.
$$
The bound at $k=2$ is strict when $M\ge2$. To see this, condition on $i=1,j=0$, an event of positive probability for $b'$. If the squared norm of the pair inclusion vector were unchanged, that vector would already be invariant under all permutations of $H$, as averaging is orthogonal projection. Summing over the other position of each pair gives $M-1$ times the singleton inclusion vector. This would contradict the strict change of that vector in §3.

Set $r_k=B_k(a')/B_k(a)$. These ratios decrease with $k$. When $a'-a\ge1$ their successive drops are nonincreasing, since
$$
 \frac{r_k-r_{k+1}}{r_{k-1}-r_k}
 =\frac{a+M+1-k}{a'+M-k}\le1\qquad (1\le k<M).
$$
Hence $r_1-r_k\le(k-1)(r_0-r_1)$ for $k\ge2$. Using (2),
$$
 \begin{aligned}
 W_{b'}(a')-r_1W_{b'}(a)
 &\ge (r_0-r_1)\left[B_0(a)-\sum_{k=2}^M (k-1)c_k(b')B_k(a)\right]>0.
 \end{aligned}
$$
Strictness follows from the strict bound at $k=2$ when the sum in (2) equals one. If $M=1$ the sum is empty. The ratio for the difference $W_b-W_{b'}$ is at most $r_1$ as before, proving the comparison.

For $a\ge M-2\rho$ we have $\lambda\le1/2$ and the infinite version of the sum in (2) is at most one. When $p\ge A$ and $z\ge D$, $2\rho\ge A+D\ge M$. For $M\le2$ the first comparison already suffices at $a'=a+1$. If $M=3$ and all background powers are positive then $A+D\ge3$ forces $\rho\ge1/2+2/3=7/6$. Thus $\lambda\le11/18$ and $\lambda^2+2\lambda^3<1$.

## 6. Improving the integer threshold by using incident pairs

Assume all six background powers are positive and $a$ is a nonnegative integer. The elementary square is strict in each row of this table. In particular **all comparison powers are allowed for $M\le5$**, using §5 for $M<4$ and the extra argument below for $M=5$.

| Range of $M$ | Sufficient condition |
|---|---|
| $M=4$ | $a\ge0$ |
| $M=5$ | $a\ge0$ |
| $6\le M\le10$ | $a\ge M-5$ |
| $M\ge11$ | $a\ge M-6$ |

For the particular background and rim power $b'$ under comparison, let
$$
 t(a)=\frac{U(a+1,b')}{U(a,b')},\qquad
 e(a)=\frac{t(a)}{1-t(a)}-a-1.
$$
For an elementary step in $a$, the bound on the difference ratio in §4 is $r_1=(a+M)/(a+M+2)$. It suffices to show
$$
 t(a)>r_1,\qquad\text{equivalently}\qquad e(a)>(M-a-2)/2.
$$
There are three useful properties.

1. For fixed powers $e(a)$ is nondecreasing in $a$. By (9) it is the mean of $R$ under weights proportional to its probabilities divided by $(a+R+1)(a+R+2)$. These weights have increasing likelihood ratio in $R$ as $a$ increases.
2. At fixed nonnegative integer $a$, increasing any of $A,D,p,q,z$ cannot decrease $e(a)$, since each corresponding edge shares a vertex with 01. This uses the [common vertex inequalities](theta.md) proved separately in this study.
3. At fixed $a,A,D,p,q,z$ the condition $t(a)>r_1$, once true, persists under increases of $b'$ or $C$. Indeed by (9) it is equivalent to
$$
 B_0(a)>\sum_{k=2}^M (k-1)c_k(b')B_k(a),
$$
since $B_k(a+1)/B_k(a)=(a+M+1-k)/(a+M+2)$. The coefficients on the right are nonincreasing with $b'$ by §3. They are also nonincreasing with $C$ by interchanging the two paths in (5) and using the same argument.

We use three starting points $(m,a_*)=(4,0),(6,1),(11,5)$. Test positive integer choices
$$
 A+D=p+q+z=m,\qquad C=b'=1
$$
at $a=a_*$. The [exact check](shuffle_check.py) in §9 gives the following minima.

| $m$ | $a_*$ | Choices | Minimum $e(a_*)$ | $(m-a_*-2)/2$ |
|---|---|---|---|---|
| 4 | 0 | 9 | $9/8$ | $1$ |
| 6 | 1 | 50 | $1138/725$ | $3/2$ |
| 11 | 5 | 450 | $53225/25807$ | $2$ |

To check the entries, write $F_1(x)=\sum_k f_k x^{m-k}(1-x)^k$. By beta integration use weights $f_k k!(a_*+m-k)!$. If $\bar k$ is the weighted mean index then $t(a_*)=(a_*+m+1-\bar k)/(a_*+m+2)$.

Property 3 now gives $e(a_*)>(m-a_*-2)/2$ for all $C,b'\ge1$ at the tested sums. Every positive background with $M\ge m$ can be obtained from some choice at these sums by increasing the five incident powers. Thus property 2 preserves this numerical lower bound on $e(a_*)$. Property 1 preserves it at $a\ge a_*$. Whenever $a\ge M-m+a_*$ this proves the desired inequality since $(M-a-2)/2\le(m-a_*-2)/2$. The only case in the table still needed is $M=5,a=0$.

### A second criterion using the two indices

Here is a sufficient test for the step $a=0\to1$ at any fixed $A,D,p,z,q$, simultaneously for all integers $0\le b<b'$ and $C\ge1$. Use the original subset size $N$, even if the complement is smaller. On the full rectangle $0\le i\le K$, $0\le j\le L$ define
$$
 \begin{aligned}
 w_k(i,j)&=Y_k(i,j)\, k!\,(N-k)!,\\
 H(i,j)&=\frac{\sum_k w_k(i,j)}{q+i+j+1},\\
 T(i,j)&=\frac{\sum_k(N+1-k)w_k(i,j)}{\sum_k w_k(i,j)}.
 \end{aligned}
$$
It suffices that $H$ have nonnegative adjacent ordered minors of size two and $T$ be nondecreasing in both indices, strictly increasing in $i$ at $j=0$.

Indeed (3), (5), (7) and the beta integral give
$$
 \frac{U(1,b)}{U(0,b)}
 =\frac{1}{N+2}\mathbb E[T(i,j)]
$$
under weights proportional to $\binom Ki\binom bi\binom Lj\binom Cj H(i,j)$. The entries of $H$ are positive since $Y_0=1$. The adjacent minors give increasing likelihood ratios in $j$ on raising $i$. Thus the conditional expectation of $T$ given $i$ increases strictly, using the positive conditional mass at $j=0$. The marginal ratio in $i$ on raising $b$ is ordered as in §3, proving the strict comparison.

### Exhaustion at $M=5$

Start with all positive five-tuples $(A,D,p,z,q)$ with $A+D=p+q+z=5$. At each tuple first test $t(0)>5/7$ with $C=b'=1$. If it holds, the whole upper set at $M=5$ is covered by properties 2 and 3. Otherwise verify the second criterion at that tuple and add all its one-coordinate increments still satisfying $M=5$. Treat repeated tuples just once. The [exact check](shuffle_check.py) finishes after 221 distinct tuples, including 68 applications of the second criterion. Every tuple with $M=5$ is reachable by such increments from a starting tuple. Thus any path to it either meets a tuple covering its entire upper set or is tested through to the end. This completes the table.

## 7. A finite decision for four fixed powers

For any fixed positive integers $A,C,D,q$ the elementary comparison at all nonnegative integers $a,b,p,z$ reduces to finitely many univariate tests. Indeed the [large neighboring spoke theorem](cubic.md) gives strict positivity when $\max(p,z)$ is sufficiently large, uniformly in $a,b$. The result above covers all $a\ge A+D-2$. For the finitely many remaining triples $a,p,z$ only a univariate sign problem in $b$ remains.

For effectiveness, the tree integration in [cubic.md, §1](cubic.md) gives the moment as a computable rational function of the four varying powers with positive denominators. One can find the neighboring-spoke cutoff by testing successive integers for that theorem's conclusion on the real domain, using [quantifier elimination over the reals](https://mathworld.wolfram.com/TarskisTheorem.html) on the polynomial sign condition after clearing denominators. Existence guarantees termination. For each remaining triple clear positive denominators in the elementary inequality to get a polynomial in $b$. Check the zero polynomial separately. Otherwise a root bound and the leading sign decide the tail and finitely many integer values decide the rest. This argument makes no complexity claim. It leaves the universal assertion over all four-power inputs unresolved.

## 8. Failure of the stronger density assertion

[Tomar, Proposition 5.44](https://hexagonmath.org/pdf/2611.01234v2#page=40) gives examples of failure of TP2 for other pairs of edges on this wheel. For our pair, write $x=u_{01}$ and $y=u_{23}$. Under the independent spin law these are independent uniform variables. Let $F(x,y)$ be the conditional mean of the six background factors. Thus
$$
 F_b(x)=\int_0^1 y^b F(x,y)\,dy.
$$
This transfer density is polynomial. Indeed as the shifted bond $x$ to an axis $\nu$ is held fixed, the spin has the form $(2x-1)\nu+2\sqrt{x(1-x)}\,e$ with $e$ uniform on the perpendicular unit circle. Average at vertices 1 and 3 with axes 0 and 2, respectively. Odd powers of the respective perpendicular directions vanish. For our examples take
$$
 (A,D,p,z,C,q)=(1,5,3n,n,1,5),\qquad n=11,12,\ldots.
$$
We will see that $\partial_x\partial_y\log F(0,0)<0$. Continuity and integration over a small rectangle inside the square disprove TP2 of $F$. Yet all these backgrounds are in family 2 of [the exact mixed comparison](mixed.md), where the moment inequality is strict even for all real comparison powers.

At $x=y=0$ put $r=1-u_{02}$, $s=1-u_{04}$ and $h=1-u_{24}$. The background product there is
$W=r^{A+q}s^D h^C(1-r)^p(1-s)^z$.
Write $\langle f\rangle$ for the integral of $W f$ over the remaining spins 2 and 4 with 0 fixed. For a smooth function $f$ the derivative of the circle average at shifted bond zero is $+\Delta f(-\nu)$, where $\Delta$ is the spherical Laplacian with negative eigenvalues on nonconstant harmonics. In normal coordinates the mean at angular distance $\theta$ from $-\nu$ is $f(-\nu)+\theta^2\Delta f(-\nu)/4+o(\theta^2)$ and the shifted bond is $\theta^2/4+o(\theta^2)$. Applying the two derivatives gives
$$
 F(0,0)=\langle 1\rangle,\quad
 F_x(0,0)=\langle X\rangle,\quad
 F_y(0,0)=\langle Y\rangle,\quad
 F_{xy}(0,0)=\langle XY\rangle,
$$
where
$$
 \begin{aligned}
 X&=(A+D)(A/r+D/s)-AD h/(rs)-(A+D)(A+D+1),\\
 Y&=(q+C)(q/r+C/h)-qC s/(rh)-(q+C)(q+C+1).
 \end{aligned}
$$
Here $\Delta u^a=a^2 u^{a-1}-a(a+1)u^a$ for a shifted bond to a fixed axis. The cross term in the Laplacian for vertex 1 uses
$2\nabla u_{12}\cdot\nabla u_{14}=r+s-h-2rs$ at $\sigma_1=-\sigma_0$. The two derivative operators act on disjoint factors at fixed spins 0, 2 and 4.

For nonnegative integers $B,E,T$ the integral of $r^B s^E h^T(1-r)^p(1-s)^z$ is
$$
 \sum_{i=0}^T \binom Ti^2
 \frac{(B+i)!(p+T-i)!}{(B+p+T+1)!}
 \frac{(E+T-i)!(z+i)!}{(E+z+T+1)!}.
$$
Indeed $h=|\sqrt{r(1-s)}-e^{\mathrm i\theta}\sqrt{s(1-r)}|^2$ and azimuthal integration keeps the equal binomial indices. For our choices, divide the four integrals by the common factor
$$
 B_0=\frac{6!\,(3n)!}{(3n+8)!}\frac{5!\,n!}{(n+7)!}.
$$
Substitution gives $\langle 1\rangle/B_0=25n+13$. With $m=n-11$ it gives
$$
 \frac{\langle XY\rangle\langle1\rangle-\langle X\rangle\langle Y\rangle}{\langle1\rangle^2}
 =-\frac{1625568+2832324m+633304m^2+50139m^3+1341m^4}
 {6(25n+13)^2}.
$$
For a short way to check the algebra, each term of $\langle 1\rangle,\langle X\rangle,\langle Y\rangle,\langle XY\rangle$ divided by $B_0$ is a polynomial in $n$ of degree at most $1,2,2,3$, respectively. Indeed a monomial $r^a s^d h^c$ in the multiplier has $a+c\le0$ and $d+c\le0$. In the factorial formula above the two numerator ratios with $n$ contribute degree $1+c$ in total, the two denominator ratios contribute $-(a+c)-(d+c)$, and each nonconstant term in $X$ or $Y$ has $a+d+c=-1$. Thus after multiplication by $(25n+13)^2$ five exact checks suffice.

## 9. Reproduction

Run `python3.11 -IB -W error shuffle_check.py` with the Python standard library. The [diagnostic](shuffle_check.py) computes $F_b(x)$ by expanding the four rim factors in azimuthal coordinates and squaring the coefficients of equal vertex degrees. Indeed one can conjugate the phases at the odd vertices of the even rim, so each edge contributes a sum of two terms inside a squared modulus, with its second term carrying the product of the two endpoint phases. The three integrated radial variables give beta factors. For $b=0,\ldots,q+C$ the resulting rows determine the coefficients in $y$ of $F$ and $F_x$ at both ends of the $x$ interval by inversion of a Hilbert matrix. Here the circle average at 3 gives $y$-degree at most $q+C$ and the Gram matrix of the monomials is positive definite.

For all six background powers independently in $\{1,2,3\}$ the program compares the full coefficient arrays at $b=0,\ldots,4$ with (5) and (7), including the prefactors from (4). It also checks the coordinatewise decrease of (7) on these finite ranges. The minima for §6 use both coefficient calculations with the two degree sums equal to $m$. The exhaustion uses the direct expansion for the first test and (7) for the second. For $n=11,\ldots,15$ the program checks the opposite corner formula of §8 including the normalization.

~~~text
Matching coefficient arrays: 3645
Minimum effective power (m, count, value): 4 9 9/8
Minimum effective power (m, count, value): 6 50 1138/725
Minimum effective power (m, count, value): 11 450 53225/25807
M=5 tuples and second tests: 221 68
Opposite corner polynomial checks: 5
Mixed log derivative at the opposite corner, n=11: -16933/5184
~~~
