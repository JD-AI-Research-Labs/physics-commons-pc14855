# Extension to every dimension $N\ge3$

Use the notation of [spokes.md](spokes.md) with spins now uniform on $S^{N-1}\subset\mathbb R^N$. Both the theorem (W2) and the moment consequence hold unchanged. The proof below also derives the angular expansion for the original dimension by polynomials alone.

## 1. Angular integration on the base

Fix the hub again. Write $X_i=\tanh s_i$ and put $\xi_i\in S^{N-2}$ for the direction orthogonal to the hub. Its uniform probability measure is independent of the latitude. Up to a constant the latitude measure is $\operatorname{sech}^{N-1}(s_i)\,ds_i$, by the sphere area element in the coordinate $X_i$. Formula (W3) holds with $\cos(\theta_i-\theta_j)$ replaced by $v=\xi_i\cdot\xi_j$. Write
$$
 \alpha=(N-3)/2,\qquad \gamma=\alpha-1/2.
$$
The dot product with a fixed direction on this smaller sphere has density $w(v)=c(1-v^2)^\gamma$ on $(-1,1)$, with $c$ the normalizing constant.

Here is an elementary derivation of the kernel expansion. In the space of square integrable functions for this uniform measure on $S^{N-2}$, let $V_d$ be the space of restrictions of polynomials of total degree at most $d$ orthogonal to all those of lower degree. Its dimension $h_d$ is positive, as is seen by restriction to a great circle and the harmonic of frequency $d$ in two coordinates. The orthogonal projection has kernel
$$
 Z_d(\xi,\eta)=\sum_{\nu=1}^{h_d}Y_\nu(\xi)Y_\nu(\eta)
$$
in any real orthonormal basis of $V_d$. Simultaneous orthogonal rotations preserve this kernel. For fixed $\eta$ the kernel is a polynomial of degree at most $d$ in $v=\xi\cdot\eta$. In fact on any meridian, write $\xi=v\eta+\sqrt{1-v^2}\,e$ with $e$ a perpendicular unit vector. Averaging over $e,-e$ removes odd powers of the square root. Invariance makes the resulting value independent of the meridian.

The kernel has constant diagonal $h_d$ by integration. Thus $Z_d=h_d P_d(v)$ for the unique orthogonal polynomial of degree $d$ for $w$ normalized at $P_d(1)=1$. By orthogonality of projections
$$
 \int Z_d(\xi,\eta) Z_e(\eta,\zeta)\,d\eta
       =\mathbf1_{\{d=e\}} Z_d(\xi,\zeta).
$$
In particular $\int P_d^2 w=1/h_d$, and $|P_d|\le1$ by Cauchy–Schwarz. Any polynomial $f(v)$ therefore expands as $\sum_d b_d Z_d$ with $b_d=\int_{-1}^1 fP_dw$. For computing these coefficients use
$$
 P_d(v)=c_d(-1)^d(1-v^2)^{-\gamma}
      \frac{d^d}{dv^d}(1-v^2)^{d+\gamma},\qquad c_d>0.
$$
Indeed the expression is polynomial by the product rule on $(1-v)^{d+\gamma}(1+v)^{d+\gamma}$. At $v=1$ the term differentiating only the first factor gives a positive limit after the normalization and the other terms vanish. Orthogonality follows by integration by parts. The boundary terms vanish since $\gamma>-1$. In particular
$$
              b_d=c\,c_d\int_{-1}^1 f^{(d)}(v)(1-v^2)^{d+\gamma}\,dv.       \tag{H1}
$$

For the polynomial edge weights the sum is finite. For $\exp(zv)$ with $z\ge0$, (H1) applied to each Taylor monomial gives a nonnegative coefficient, zero for odd remaining degree. The sum of the coefficients weighted by $h_d$ equals $e^z$ by evaluation at one and nonnegative summation. The bound $|P_d|\le1$ therefore gives absolute uniform convergence in $v$, and we may use the expansion on each edge.

A bridge uses only index zero, and around a cycle the indices must agree and the contribution is
$$
                     h_d\prod_{e\ \text{in the cycle}} b_{e,d}.
$$
Indeed, a cycle attached at a single vertex contracts by the projection identity to a diagonal value. A pendant edge contracts by integration against the constant function. More explicitly the incidence graph of base vertices and pieces (cycles and individual bridges) is a forest. In a connected component with $v$ vertices, $b$ bridges and $k$ cycles, deleting one edge per cycle leaves a tree and hence the original edge count is $v-1+k$. The incidence graph is connected, has $v+b+k$ nodes and $v-1+k+b$ incidences. Thus root at one vertex and contract pieces from the leaves upwards. This proves the claimed rule including cycles meeting at cut vertices. All multiplicities are univariate in the cycle indices.

## 2. Polynomial edges

For a base edge with $f(v)=(\cosh s+v)^n$, (H1) yields positive indices $0\le d\le n$, with coefficient proportional by a positive constant independent of $s$ to
$$
 F_d(s)=\int_{-1}^1(\cosh s+v)^{n-d}(1-v^2)^{d+\gamma}\,dv .
$$
Each $F_d$ is a symmetric sum of exponentials with nonnegative coefficients by expansion and parity. It satisfies
$$
 F_d''-2(n+\alpha)\coth(s) F_d' + (n-d)(n+d+2\alpha)F_d=0.
$$
To verify this put $x=\cosh s$, $m=n-d$, and write $F_d(s)=f_m(x)$. Differentiation gives $F_d''=x f_m'+(x^2-1)f_m''$. For $m\ge1$ integrate the derivative in $v$ of $(x+v)^{m-1}(1-v^2)^{d+\gamma+1}$. This gives
$$
 (m-1)\int (1-v^2)(x+v)^{m-2}(1-v^2)^{d+\gamma}\,dv
 =(2d+2\alpha+1)\int v(x+v)^{m-1}(1-v^2)^{d+\gamma}\,dv .
$$
The result follows by using $x^2-1=2x(x+v)-(x+v)^2-(1-v^2)$ in $F_d''$. The case $m=0$ is constant.

In the proof of (W4) replace $2n$ by $2(n+\alpha)$ and $2d+1$ by $2d+2\alpha+1$. The argument applies verbatim because the largest exponent of $F_d$ is $n-d$. Positive constants depending on $n,d$ do not affect the logarithmic derivatives. Thus the same absolute-latitude and index comparison proves (W2).

## 3. Exponential edges

For $f(v)=e^{zv}$, $z>0$, (H1) gives a coefficient proportional by a positive constant independent of $z$ to
$$
 z^{-\alpha} I_{d+\alpha}(z),\qquad
 I_\nu(z)=\sum_{k\ge0}\frac{(z/2)^{2k+\nu}}{k!\,\Gamma(k+\nu+1)} .
$$
Indeed the integral of $v^{2k}$ with weight $(1-v^2)^{d+\gamma}$ equals the beta integral with parameters $k+1/2,d+\gamma+1$. Consecutive nonzero terms of the integrated exponential series have ratio $z^2/[4(k+1)(k+d+\alpha+1)]$, as in the display. This also covers $z=0$ by limits. The series with nonnegative coefficients after taking out $z^\alpha$ gives log convexity in $\log z$. The differential equation for $I_{\nu+1}/I_\nu$ in §5 of [spokes.md](spokes.md) follows from the same series for every $\nu\ge0$. This proves the reversed-index comparison and completes the proof.
