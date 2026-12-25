# Rim comparisons for $O(N)$ in every dimension $N\ge3$

The theorem of [rim.md](rim.md) holds with independent uniform spins on $S^{N-1}$ in every integer dimension $N\ge3$. We give the changes to the argument, retaining the terminal-vertex indexing there. Set

$$
 \alpha=(N-3)/2,\qquad
 B_n=\frac{\Gamma(2\alpha+2)}{\Gamma(\alpha+1)}\,n!\,\Gamma(n+\alpha+1).
$$

Write a spin in terms of its shifted latitude $u=(1+z)/2$ and transverse direction $\xi\in S^{N-2}$. The latitude measure has density $[u(1-u)]^\alpha/B(\alpha+1,\alpha+1)$ and the transverse direction is independent and uniform. A sector is now a transverse spherical harmonic of degree $p$. All the harmonics at this degree give the same contribution, so the multiplicity again depends only on $p$.

## Angular and monomial kernels

Fix two latitudes $u,v$ and set $X=uv$, $Y=(1-u)(1-v)$. The shifted edge with transverse dot product $t$ is $X+Y+2\sqrt{XY}\,t$. The transverse degree-$p$ projection coefficient of its $n$-th power vanishes for $n<p$. Otherwise it equals

$$
 \Gamma(\alpha+1)n!\,\Gamma(n+\alpha+1)(XY)^{p/2}
 \sum_{j=0}^{n-p}
 \frac{X^jY^{n-p-j}}{j!(n-p-j)!\,\Gamma(j+p+\alpha+1)\Gamma(n-j+\alpha+1)} .
 \tag{D1}
$$

For details, write $A=\alpha+p$ and $m=n-p$. As in the normalized projection rule (H1) of [the dimension argument](dimension.md), the angular weight is a constant times $(1-t^2)^{\alpha-1/2}$ and the degree-$p$ polynomial has Rodrigues multiplier $\Gamma(\alpha+1/2)/(2^p\Gamma(p+\alpha+1/2))$ with the sign $(-1)^p$. The normalization is obtained by evaluation at one. Integration by parts gives

$$
 \frac{\Gamma(\alpha+1)n!(XY)^{p/2}}{\sqrt\pi\,\Gamma(A+1/2)m!}
 \int_{-1}^1 (X+Y+2\sqrt{XY}\,t)^m(1-t^2)^{A-1/2}\,dt .
$$

Expand even powers and use the beta integral for $t^{2k}$. After extracting the factor $\Gamma(\alpha+1)n!(XY)^{p/2}$, the coefficient of $X^jY^{m-j}$ is

$$
 \sum_{0\le k\le\min(j,m-j)}
 \frac{1}{(j-k)!(m-j-k)!k!\,\Gamma(A+k+1)}
 =\frac{\Gamma(A+m+1)}
 {j!(m-j)!\,\Gamma(A+j+1)\Gamma(A+m-j+1)}.
$$

The identity follows by extracting the coefficient of $x^j$ in $(1+x)^{A+j}(1+x)^{m-j}$. This proves (D1).

Let $Y_p(\xi)$ be one fixed transverse harmonic. The monomial basis is $|d\rangle=Y_p(\xi)[u(1-u)]^{p/2}u^{d-p}$ for $d\ge p$. Instead of (R2) we have

$$
 C_{n,p}(k,l)=\frac{B_n\,\Gamma(k+\alpha+1)(k-p)!}
 {\Gamma(n+k+2\alpha+2)(n-l)!(k-l)!\,\Gamma(l+\alpha+1)(l-p)!},
 \qquad p\le l\le\min(k,n). \tag{D2}
$$

Indeed the latitude integral against $|k\rangle$ in (D1) contains the beta factor
$\Gamma(j+k+\alpha+1)\Gamma(n-j+\alpha+1)/\Gamma(n+k+2\alpha+2)$. The remaining ratio $\Gamma(j+k+\alpha+1)/\Gamma(j+p+\alpha+1)$ equals $(k-p)!\binom{j+k+\alpha}{k-p}$. Expand the binomial as $\sum_a\binom ja\binom{k+\alpha}{k-p-a}$, then sum the binomial factorial moments as in (R2). The support, factorials depending on $p$ and cross factors $1/(k-l)!$ are unchanged from (R2), so the joint MTP2 property of (R3) follows as before.

## Harmonic basis and the inserted operator

In the sector the orthogonal polynomial basis after factoring out $Y_p(\xi)[u(1-u)]^{p/2}$ is Jacobi with both parameters equal to $\alpha+p$. The self-adjoint operator $K_n$ is triangular by (D2), hence diagonal in this orthogonal basis. Its degree-$k$ eigenvalue and the two neighboring entries of multiplication by $u$, using Jacobi polynomials normalized to one at $u=1$, are

$$
 \lambda_n(k)=\frac{B_n}{(n-k)!\,\Gamma(n+k+2\alpha+2)},\qquad
 T_p(k,k-1)=\frac{k-p}{2(2k+2\alpha+1)},\qquad
 T_p(k,k+1)=\frac{k+p+2\alpha+1}{2(2k+2\alpha+1)}.
$$

As usual the eigenvalue vanishes for $k>n$. The recurrence follows from the equal-parameter Jacobi recurrence. The diagonal is $1/2$. Thus (R1) again gives MTP2 within each sector.

Take $q_d=d(d+2\alpha+1)$. The negative spherical Laplacian in this sector is

$$
 -u(1-u)\partial_u^2-(\alpha+1)(1-2u)\partial_u+
 \frac{p(p+2\alpha)}{4u(1-u)} .
$$

Applying it to $|d\rangle$ gives $q_d|d\rangle-(d+\alpha)(d-p)|d-1\rangle$. By symmetry and triangularity its eigenvalues in the orthogonal basis are $q_d$. Therefore in (R5) and (R6) use

$$
 \beta_r(x)=\frac{(x+\alpha)(x-p)}{(x+r+\alpha)(x+r-p)} .
$$

The lower-bound identity (R7) becomes

$$
 F=q_{p+a}+
 \frac{(x-p)r(p+2a+\alpha+1)}{x+r+\alpha}
 +\beta_r(x)(F_{\rm next}-q_{p+a}).
$$

The same bounds and monotonicities follow, including at the stopping value. Finally

$$
 \frac{\lambda_{n-1}(k)}{\lambda_n(k)}
 =\frac{n(n+2\alpha+1)-q_k}{n(n+\alpha)},\qquad
 n\ge1,\quad 0\le k\le n .
$$

The mean comparison (R8) and the marginalization over the transverse multiplicities prove the theorem.
