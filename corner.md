# Exact cancellation at two large spoke powers

Use the notation of [the large-power theorem](high.md). We show that for every sufficiently large fixed $N$ the Taylor polynomial through total degree two in $x,y$ of $F_N$ at $x=y=0$ is
$$
 \frac{[A(q+C)x-DCy]^2}{s^2t^2(a+A+D)^2(b+q+C)^2}.               \tag{K}
$$
This is also the polynomial of $F_0$ by (B), since
$\Delta(s,t,0,0)=st(a+A+D)(b+q+C)$
by the coefficient of $pz$ in $\det L$. The cancellation is exact before taking any limit in $N$.

## 1. Conditioning on the odd rim vertices

Write the actual powers as
$$
 H=Na,\quad d=Nb,\quad P=Np,\quad R=Nz,\quad
 k=NA,\quad c=NC,\quad l=ND,\quad g=Nq,\qquad
 T=H+k+l,\quad V=g+d+c .
$$
First suppose all these are finite and $d>10$, with $N\kappa>20$. In the stereographic coordinates of [the expansion proof](compact.md), let $\zeta,\omega,\xi,\eta$ be the variables at $1,3,2,4$, respectively. For any $m>1$ let $\mu_m$ have density
$$
       \frac{m+1}{\pi(1+|w|^2)^{m+2}}\, d^2w .
$$
Its second and fourth absolute moments are $1/m$ and $2/[m(m-1)]$, by radial integration. Use independent laws $\mu_T,\mu_V$ for $\zeta,\omega$. Define
$$
 J_{k,d,P}=\int |1+\bar\zeta\xi|^{2k}|1+\bar\omega\xi|^{2d}
                        \,d\mu_{P+k+d}(\xi).
$$
The second factor $J_{l,c,R}$ uses the variable $\eta$ in place of $\xi$. Grouping the denominators at each vertex gives the exact identity
$$
 U_N=\frac{\mathbb E[J_{k,d,P}J_{l,c,R}]}
 {(T+1)(V+1)(P+k+d+1)(R+l+c+1)} .
$$
Each factor of the denominator involves at most one of $H,d$. The same separability holds for the normalization $N^4/(stxy)$.

Inside this expectation the expansion through order $P^{-2}$ uses
$$
 J_{k,d,P}\ \sim\
 1+\frac{U}{P+k+d}
     +\frac{2W}{(P+k+d)(P+k+d-1)},                                    \tag{K1}
$$
where
$$
 U=|k\zeta+d\omega|^2,\qquad
 W=\left|\binom{k}{2}\zeta^2+kd\zeta\omega+\binom{d}{2}\omega^2\right|^2 .
$$
Use primed letters $U',W'$ for the replacement $(k,d,P)\mapsto(l,c,R)$. Formula (K1) follows from the Taylor coefficients at $\xi=0$. Angular integration retains only matching powers of $\xi$ and $\bar\xi$.

Here is a justification for real powers without requiring termwise integration of an infinite series. By [the uniform expansion proof](compact.md) the normalized integral has a $C^5$ extension. To identify its Taylor coefficients in $x,y$ it suffices to use rays $x=\lambda X$, $y=\lambda Y$ for arbitrary fixed $X,Y>0$ and let $\lambda\downarrow0$. Thus $P,R$ grow at comparable rates. In the original sphere integral the region where either $|\xi|$ or $|\eta|$ exceeds a fixed small positive constant gives an exponentially small error, even after the polynomial normalization, by the spoke factors at 2 and 4.

On the remaining region expand the product of the two numerator integrands in $\xi,\eta$ through total degree five. For uniform Taylor remainders keep the factors $(1+|\zeta|^2)^{-k-l}(1+|\omega|^2)^{-d-c}$ from the outer densities attached to this product. The resulting function equals the product of the four original rim powers times $(1+|\xi|^2)^{k+d}(1+|\eta|^2)^{l+c}$. These have bounded derivatives through order six there, uniformly over the two outer spins at fixed parameters, including at a zero of a rim bond. The outer measures left over have finite mass. Thus the integrated remainder is $O(\lambda^3)$ by the sixth moments of the two radial laws, which are $6/[m(m-1)(m-2)]$ for $m>2$. Extending the Taylor terms over the full radial laws incurs exponentially small error. This proves the claimed finite expansion when multiplying (K1) and its primed version and keeping total order at most two.

## 2. The mixed terms of the logarithm

For a coefficient write $\equiv$ for equality up to a sum of functions depending on at most one of $H,d$, keeping all controlled powers fixed. We have
$$
 \mathbb E U=k^2/T+d^2/V,\qquad
 \mathbb E U'=l^2/T+c^2/V .
$$
Both are $\equiv0$. The constant term of the normalized log also has zero mixed derivative. The coefficients of $P^{-2},R^{-2},P^{-1}R^{-1}$ in $\log\mathbb E[J_{k,d,P}J_{l,c,R}]$ are respectively
$$
 \begin{aligned}
 -(k+d)\mathbb E U+2\mathbb E W-(\mathbb E U)^2/2
       &\equiv -\frac{k^2d(g+c)}{TV},\\
 -(l+c)\mathbb E U'+2\mathbb E W'-(\mathbb E U')^2/2
       &\equiv \frac{l^2c^2}{TV},\\
 \operatorname{Cov}(U,U') &\equiv \frac{2kdlc}{TV}.
 \end{aligned}
$$
Indeed only $k^2d^2/(TV)$ in $\mathbb E W$ and $l^2c^2/(TV)$ in $\mathbb E W'$ involve both outer radial laws. In the covariance the two mixed angular terms pair in opposite orientations.

Apply $\partial_H\partial_d$ to these coefficients. Their sum with the indicated inverse powers is
$$
                   \frac{[k(g+c)/P-lc/R]^2}{T^2V^2}.
$$
To degree two we may now replace $P^{-1},R^{-1}$ in this square by $x/N,y/N$. Lower-order terms were separable. Since $\partial_s\partial_t=N^2\partial_H\partial_d/(s^2t^2)$, this gives (K). The differentiation is of Taylor coefficients of a $C^5$ function, justified by equality of the coefficients on the open parameter set.

## 3. Small free powers

For fixed large $N$ and $0<s\le1$ the Taylor coefficients of the normalized log at the corner are real analytic in $d$ for $d\ge0$. Indeed in (A1) leave the coordinate $w_{23}$ *unscaled*, with density factor $\exp(-(1+d)|w_{23}|^2)$, instead of using $\rho_{23}Z_{23}/\sqrt N$. The change also leaves an outside factor $N/t=N+d$. Thus all dependence on $d$ lies in these two factors. Derivatives through order four in the signed roots of $x,y$ are bounded under the integral by a polynomial times an integrable Gaussian, uniformly for $d$ in compact subsets of $\operatorname{Re}d>-1$. This uses the fixed-$N$ Gaussian in the remaining coordinates and the differentiability of the controlled powers. The same holds with the extra derivatives in the signed root of $s$ through the orders needed here. Integration gives analytic dependence for the integral coefficients, hence real analyticity for the log coefficients by positivity at real $d\ge0$. The mixed derivative coefficients inherit it.

By uniqueness for real analytic functions (K) therefore extends from $d>10$ to $d\ge0$. Continuity gives the remaining boundary values $s=0$ or $t=0$, with the denominator in (K) read by continuity. This completes the cancellation.
