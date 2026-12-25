# All pairs of rim edges on the shifted $O(3)$ wheel

Consider a wheel with $L\ge3$ rim vertices in cyclic order. Write $n_i$ for the power on the edge from $i-1$ to $i$, and $r_i$ for the spoke power at its terminal vertex $i$. Use independent uniform spins on $S^2$ and the shifted bond $u_{ij}=(1+\sigma_i\cdot\sigma_j)/2$. All powers are nonnegative integers. Write $U(n,r)$ for the integral of the product of bond powers.

**Theorem.** For fixed spoke powers $r$ the array $n\mapsto U(n,r)$ is MTP2. This gives every rim-rim square of [PC-14855](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855), including opposite edges, with arbitrary powers on all eight edges.

We work with traces on azimuthal sectors. Inside a sector the rim comparison follows from tridiagonal matrices. To combine sectors, a different basis gives an ordered path measure. We compute the mean of a quadratic function of the harmonic degree by a recursion on those paths. The recursion is monotone even though replacing it by a monotone likelihood ratio assertion about the harmonic degrees can fail. The proof does not use total positivity of the original two-edge transfer density, which can fail already for adjacent rim edges by [Tomar, Proposition 5.44](https://hexagonmath.org/pdf/2611.01234v2#page=40).

## 1. Two representations of the same trace

Fix the hub at the north pole. Let $z$ be the vertical coordinate, $u=(1+z)/2$ the shifted spoke variable and $\theta$ the azimuth. Write $K_n$ for the integral operator with kernel $u_{ij}^n$ using uniform probability on the sphere and $S_r$ for multiplication by $u^r$. The partition integral is the trace of the cyclic product acting successively by $K_{n_i}$ and $S_{r_i}$. This follows by composing kernels. They have finite rank wherever a $K_n$ is used. Each operator preserves the azimuthal frequency, and the two signs give equal contributions. Write $Z_p(n,r)$ for one sector of frequency magnitude $p$. Then

$$
 U(n,r)=Z_0(n,r)+2\sum_{p=1}^{\min_i n_i} Z_p(n,r).
$$

**Harmonic basis.** In this sector the spherical harmonic degrees are $k\ge p$. The addition formula gives the eigenvalue of $K_n$ in degree $k$ as

$$
 \lambda_n(k)=\int_0^1 u^n P_k(2u-1)\,du
 =\frac{(n!)^2}{(n-k)!(n+k+1)!}\quad(0\le k\le n),
 \qquad \lambda_n(k)=0\quad(k>n).
$$

Here $P_k$ is the Legendre polynomial with $P_k(1)=1$. Its Rodrigues formula gives the integral by parts. Choose the normalization of the sector basis functions proportional to

$$
 e^{ip\theta}(1-z^2)^{p/2} \frac{P_k^{(p)}(z)}{P_k^{(p)}(1)}
$$

where the superscript means differentiation. In this basis multiplication by $u$ sends degree $k$ to its neighbors and itself with coefficients

$$
 T_p(k,k-1)=\frac{k-p}{2(2k+1)},\qquad T_p(k,k)=\frac12,\qquad
 T_p(k,k+1)=\frac{k+p+1}{2(2k+1)} .
$$

This is the associated Legendre recurrence, with $P_k^{(p)}(1)=(k+p)!/(2^p p!(k-p)!)$. Consequently the trace is a sum over rim degrees $k_i\ge p$ with factors

$$
 \prod_i \lambda_{n_i}(k_i) T_p^{r_i}(k_i,k_{i+1}). \tag{R1}
$$

All weights are nonnegative. For fixed $p$ the trace is MTP2 in $n$. Indeed the tridiagonal $T_p$ is TP2. The only possible negative two-by-two minors would come from consecutive rows with the same consecutive columns, where the diagonal product is $1/4$ and the off-diagonal product is at most $1/4$. Thus $T_p^r$ is TP2 by Cauchy–Binet. The kernel $\lambda_n(k)$ is TP2 in $(n,k)$ since its ratio at $n+1$ against $n$ increases with $k$ on the old support and the support expands upward. Multiplication and summation over the $k_i$ preserve MTP2. We use here and below the finite four-functions inequality, which permits zeros. For each comparison one may truncate indices above the largest power in the comparison.

**Monomial basis.** In the same sector use

$$
 |d\rangle=e^{ip\theta}[u(1-u)]^{p/2}u^{d-p},\qquad d\ge p.
$$

The first $D-p+1$ vectors span exactly the same space as the harmonic degrees $p,\ldots,D$. A spoke sends $|d\rangle$ to $|d+r\rangle$. Write $C_{n,p}(k,l)$ for the coefficient of $|l\rangle$ in $K_n|k\rangle$. We have

$$
 C_{n,p}(k,l)=\frac{(n!)^2 k!(k-p)!}{(n+k+1)!(n-l)!(k-l)!l!(l-p)!},
 \qquad p\le l\le\min(k,n). \tag{R2}
$$

It is zero otherwise. To check this, at two latitudes $u,v$ the shifted edge is the squared modulus of $\sqrt{uv}+e^{i(\theta-\theta')}\sqrt{(1-u)(1-v)}$. The Fourier coefficient of magnitude $p$ after taking the power $n$ is

$$
 [u(1-u)v(1-v)]^{p/2}\!
 \sum_{j=0}^{n-p}\binom nj\binom n{j+p}
 (uv)^j((1-u)(1-v))^{n-p-j}.
$$

Integrating against $[v(1-v)]^{p/2}v^{k-p}$ contributes $(k+j)!(n-j)!/(n+k+1)!$. Removing the common latitude factor, the remaining polynomial is

$$
 \frac{(n!)^2}{(n+k+1)!(n-p)!}
 \sum_{j=0}^{n-p}\binom{n-p}j u^j(1-u)^{n-p-j}
 \frac{(k+j)!}{(j+p)!}.
$$

Use $\binom{k+j}{k-p}=\sum_a\binom ja\binom{k}{k-p-a}$ and binomial factorial moments. The coefficient of $u^{l-p}$ is (R2).

In this basis the trace is a sum over degrees $d_i$ just before spoke $i$, with weights

$$
 W_p(d)=\prod_i C_{n_{i+1},p}(d_i+r_i,d_{i+1}),\qquad
 p\le d_i\le n_i,\qquad d_{i+1}\le d_i+r_i. \tag{R3}
$$

In all these traces we may work at common degree cutoff $D=\max_i(n_i+r_i)$, since each $K_{n_i}$ has image of degree at most $n_i$, the following spoke increases degree by $r_i$ and the inserted operator below never increases degree. Equivalently, insert projection to this span after each spoke. This also justifies the cyclic shifts of the trace below. The trace is positive for $p\le \min_i n_i$ by the constant path $d_i=p$.

For fixed $n,r$, (R3) is jointly MTP2 in $(p,d)$. The support is closed under coordinatewise minimum and maximum. After canceling factorials cyclically, the only non-univariate factors involving $p$ are

$$
 \frac{(d_i+r_i-p)!}{(d_i-p)!}.
$$

They are TP2 in $(p,d_i)$ since the ratio at $p+1$ against $p$ is $(d_i-p)/(d_i+r_i-p)$ on the common support. The remaining cross terms are $1/(d_i+r_i-d_{i+1})!$, TP2 by the consecutive factorial ratio. This proves the assertion. Consequently conditional expectations of increasing functions of the path are nondecreasing in $p$ by the finite FKG inequality. Equivalently, on the old support the ratio at the new sector to that at the old one is increasing, with value zero on the removed states.

## 2. Passing a quadratic observable around the trace

Write $q_d=d(d+1)$ and let $Q$ have these eigenvalues in the harmonic basis. For a chosen rim edge $f$ insert $Q$ just after that edge. Dividing the resulting trace by $Z_p$ gives the mean of $q_{k_f}$ under (R1). The operator commutes with every $K_n$ and preserves the cutoff space. In the monomial basis it acts as

$$
 Q|d\rangle=q_d|d\rangle-d(d-p)|d-1\rangle. \tag{R4}
$$

Indeed the negative spherical Laplacian in this frequency is $-\partial_u(u(1-u)\partial_u)+p^2/(4u(1-u))$. Applying it to the monomial with its latitude factor gives (R4), omitting the lower term at $d=p$.

Suppose first that some spoke power is positive. Pass $Q$ forward through the factors, starting at spoke $f$. A spoke with $r=0$ can be skipped. For $r>0$ define

$$
 \beta_r(x)=\frac{x(x-p)}{(x+r)(x+r-p)},\qquad x\ge p.
$$

For a diagonal multiplier $h$ in the monomial basis, (R4) gives the identity

$$
 S_r h Q |d\rangle=
 h'(d) Q S_r |d\rangle+
 \big(q_d h(d)-q_{d+r}h'(d)\big)S_r|d\rangle,\qquad
 h'(d)=\beta_r(d)h(d-1). \tag{R5}
$$

Here $h'$ denotes a new multiplier, with $h'(p)=0$. This is an equality of two coefficients. In the first term $Q$ has moved past the spoke, leaving the multiplier $h'$ at its input. The second term has no $Q$ and is evaluated by (R3).

Start each spoke multiplier at $h_0=1$. At each visit to a positive spoke keep passing $Q$ in the first term of (R5), adding the scalar trace from the second. After passing the last edge of a circuit use cyclicity of the trace to continue. Each spoke keeps its own multiplier. After $a$ full rounds at a positive spoke,

$$
 h_a(d)=\prod_{b=0}^{a-1}\beta_r(d-b) \quad (d\ge p+a),\qquad
 h_a(d)=0\quad (d<p+a).
$$

In particular all surviving paths at that spoke have $d\ge p+a$, and $h_{a+1}(d)/h_a(d)=\beta_r(d-a)$ when $h_a(d)>0$. The residual trace eventually vanishes, since a positive spoke is preceded by a bounded-degree edge and its multiplier then vanishes on that edge's image.

It follows that the normalized inserted trace is the expectation under (R3) of the following scalar function $F_p(d)$ of a path. Visit the positive spokes repeatedly in cyclic order from $f$, using round number $a=0,1,\ldots$. At the current spoke of power $r$ and degree $d$ write $x=d-a$. The value at this visit in terms of the next visit's value is

$$
 F=q_d-\beta_r(x)(q_{d+r}-F_{\rm next}). \tag{R6}
$$

Stop with value $q_d$ when $x=p$. In fact each scalar contribution in (R5) is $q_d-\beta_r(x)q_{d+r}$ multiplied by the product of the $\beta$ factors from preceding visits. Summing these contributions is exactly (R6). Along a fixed path the stopping rule always occurs, by repeated visits to its smallest positive-spoke degree.

## 3. Monotonicity and the rim comparison

We show that at every visit

$$
 q_{p+a}\le F\le q_d.
$$

For the upper bound use backwards induction, since the next visited degree is at most $d+r$ even after skipped zero spokes. For the lower bound note that the next round number is at least $a$ and use the exact identity

$$
 F=q_{p+a}+
 \frac{(x-p)r(p+2a+1)}{x+r}
 +\beta_r(x)(F_{\rm next}-q_{p+a}). \tag{R7}
$$

This also proves that $F$ increases with the path in coordinatewise order for fixed $p$. Both the displayed fraction and $\beta_r(x)$ are nondecreasing in $x$ and the last parenthesis is nonnegative. Compare by backward induction up to the earlier stopping time. If the smaller path stops, the larger has value at least $q_{p+a}$ there.

For a fixed path admissible in both sectors, $F$ is also nondecreasing when $p$ increases. Use (R6), since $\beta_r(x)$ decreases in $p$, $F_{\rm next}\le q_{d+r}$, and the higher sector stops first with the maximum value $q_d$ at that visit. Thus the expectation of $F_p$ under (R3) is nondecreasing in $p$. If all spoke powers vanish, the trace in (R1) uses a single common degree with weights $\prod_i\lambda_{n_i}(k)$ restricted to $k\ge p$. The same conclusion for the inserted trace follows by truncation. We have proved in all cases that

$$
                 E_p[q_{k_f}]\ \text{is nondecreasing in }p \tag{R8}
$$

where $E_p$ uses (R1).

Finally for $n_f\ge1$,

$$
 \frac{Z_p(n-e_f,r)}{Z_p(n,r)}
 =\frac{n_f(n_f+1)-E_p[q_{k_f}]}{n_f^2}.
$$

This uses the eigenvalue ratio even at $k_f=n_f$, where it is zero. By (R8) this ratio decreases with $p$. Together with fixed-sector MTP2 from §1, the sector weights are jointly MTP2 in $(n,p)$. Indeed their support $p\le\min n_i$ is a sublattice and on any required rectangle with both cross values positive one can telescope the elementary ratios, first raising the rim powers at fixed smaller $p$ and comparing the sector ratios over rim powers admissible for the larger $p$. More explicitly, for two points $(n,p),(m,q)$ with $p\le q$, first apply fixed-$p$ MTP2 to $n,m$, then use that $Z_q/Z_p$ is nondecreasing from $m$ to $m\vee n$. Summation over $p$ with the positive univariate multiplicities proves the theorem.
