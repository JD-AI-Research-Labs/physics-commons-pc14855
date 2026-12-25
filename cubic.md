# An unbounded region with four arbitrary fixed integer powers

Use the wheel, spins and bonds of [the large-power theorem](high.md), but here label the **actual** powers as follows.

| Edge | 01 | 02 | 03 | 04 | 12 | 23 | 34 | 41 |
|---|---|---|---|---|---|---|---|---|
| Power | $H$ | $P$ | $g$ | $R$ | $k$ | $d$ | $c$ | $l$ |

**Theorem.** For any fixed positive integers $k,l,c,g$ there is $M=M(k,l,c,g)$ such that
$$
      \partial_H\partial_d\log U>0
      \quad(H,d,P,R\ge0,\ \max(P,R)\ge M).
$$
All four varying powers can be real. In particular the strict two-point comparison in $H,d$ holds on every rectangle at these fixed values of $P,R$. There is no comparability or largeness assumption on $k,l,c,g$.

## 1. Compactification

Write
$$
 s=(1+H)^{-1},\quad t=(1+d)^{-1},\quad x=(1+P)^{-1},\quad y=(1+R)^{-1},
 \qquad Z=U/(stxy),\quad F=\partial_s\partial_t\log Z .
$$
The desired derivative equals $s^2t^2F$. The normalized moment $Z$ is a strictly positive rational function regular on the closed cube. To see the rationality, integrate a spin against its shifted bond to an axis raised to power $a$, with normalization $a+1$. On a polynomial in that spin of degree at most $m$, the result is polynomial in the axis of degree at most $m$. Its coefficients are linear combinations of $(a+1)/(a+i+1)$ for integers $0\le i\le m$. Indeed at fixed shifted latitude $v$ a spin has the form $(2v-1)\sigma+2\sqrt{v(1-v)}\,e$, with $e$ uniform on the orthogonal unit circle. The odd moments of $e$ vanish and its even moments of order $2j$ are polynomial in $\sigma$ of degree at most $2j$, by the projection formula applied to any linear functional. Thus the average is polynomial in $v$ of degree at most $m$, giving the asserted ratios. They are regular at $(1+a)^{-1}=0$ as well.

Apply this first at vertex 3 with axis 2 and power $d$, then at vertices 1, 2 and 4 with the hub as axis and powers $H,P,R$. The integer powers in the remaining factors permit all these integrations. At any boundary value where a free power is infinite the corresponding normalized measure concentrates at its axis. Equivalently, on the tree of the four varying edges, the conditional child is set equal to its parent on every such edge. The remaining factors have positive integral since all spins can be near the hub with positive probability. Hence $F$ is smooth on the closed cube.

## 2. A single infinite spoke

Let $K_m(v,a)$ be the normalized integral, with weight $(a+1)u^a$ about one axis, of the shifted bond to another axis raised to an integer power $m\ge1$. Here $v$ is the shifted bond between the axes. Averaging over the azimuth and then over $u$ gives
$$
 K_m(v,a)=\sum_{j=0}^m
     \binom mj^2(m-j)!\,\frac{(a+1)_j}{(a+2)_m}
            v^j(1-v)^{m-j},
$$
where $(b)_j=b(b+1)\cdots(b+j-1)$. Indeed the azimuthal average retains equal indices when expanding the squared modulus of
$(\sqrt{uv}+e^{\mathrm i\theta}\sqrt{(1-u)(1-v)})^m$.

For $w=(1+a)^{-1}$ the score $\partial_w\log K_m(v,a)$ is strictly decreasing in $0<v<1$ for every $0\le w\le1$. For $w>0$ the ratio of any higher to any lower coefficient is strictly decreasing with strictly negative derivative in $w$, while the same ratio of the basis functions is strictly increasing in $v$. Expanding the cross product at two different $v$'s proves the assertion. At $w=0$ only the top coefficient survives, with value 1, and the next coefficient has $w$-derivative $m^2>0$. This gives the same strict sign. Adding a nonnegative constant to $a$ preserves it, since $w\mapsto w/(1+\mathrm{const}\cdot w)$ has positive derivative.

If $x=0$ and $y>0$, spin 2 equals the hub. After integrating 1 and 3, $Z$ equals, up to positive factors separable in $H,d$,
$$
      \int_0^1 v^R K_l(v,H+k)K_c(v,d+g)\,dv ,
$$
with $v$ the shifted latitude of spin 4. If $y=0$ and $x>0$, spin 4 equals the hub and the corresponding integral at spin 2 is
$$
      \int_0^1 v^P K_k(v,H+l)K_{g+c}(v,d)\,dv .
$$
In the second kernel use axis 2 for the normalized power $d$. In each case $F$ is the covariance of two strictly decreasing scores under a density positive on $(0,1)$, hence strictly positive. This includes $s=0$ or $t=0$ by the endpoint score formula. The expectations of the scores and their product exist even there by cancellation of the kernel denominators under the given density.

## 3. The quadratic term at the double corner

Write
$$
       T=H+k+l,\qquad h=g+c,\qquad V=d+h,\qquad
       w=\frac{kh}{lc}.
$$
At $x=y=0$ the Taylor polynomial through total degree two of $F$ is
$$
                  \frac{[khx-lcy]^2}{s^2 t^2 T^2 V^2}.              \tag{Q}
$$
This is the calculation of [the corner expansion](corner.md) with the actual exponents used directly. To justify it and the next order here even for small fixed integers, first take $H,d$ sufficiently large integers. Then both inner factors $J$ from that calculation are finite polynomials in the outer coordinates with rational coefficients in $P,R$. All radial moments needed for these polynomials exist, since the total holomorphic degrees at 1 and 3 are at most $k+l$ and $d+c$. Taylor coefficients through any fixed order follow by ordinary finite expansion of the rational factors. In particular the coefficients through degree two of the **logarithm** are those computed there, up to separable terms as indicated there.

The Taylor coefficients of positive degree of $\log Z$ are rational in $H,d$ by Section 1. An identity of rational functions at all sufficiently large integer pairs extends identically by clearing denominators and applying univariate polynomial uniqueness twice. An identity modulo separable terms extends as well, by first subtracting values at fixed large reference values of $H$ and $d$ in each variable and adding back the value at their intersection. One can thus differentiate the resulting identities in $H,d$. The constant log term is separable directly by gluing 2 and 4 to the hub. These arguments prove (Q) for all $H,d\ge0$ and apply to the following cubic calculation too.

## 4. Exact cubic term on the zero direction

Take $P^{-1}=\lambda$, $R^{-1}=w\lambda$. We will show that the coefficient of $\lambda^3$ in $\log Z$, modulo terms separable in $H,d$, equals
$$
       2k^2\left(\frac{h^2(1+w)}{T(T-1)V}
                    +\frac{w g^2}{T(V-1)}\right).                 \tag{C1}
$$
Both terms have strictly positive mixed derivatives. The second alone gives a lower bound for the mixed $s,t$ derivative of
$$
                     \frac{2k^2 w g^2}{s^2 t^2 T^2(V-1)^2},
$$
strictly positive even at $s=0$ or $t=0$ by continuity. Since $x=\lambda/(1+\lambda)$ and $y=w\lambda/(1+w\lambda)$, the square in (Q) is $O(\lambda^4)$ along this curve. Hence (C1) gives the sign of the homogeneous cubic of $F$ on the line $y=wx$.

Here are details of the coefficient calculation. Use independent outer variables $\zeta,\omega$ of laws $\mu_T,\mu_V$ as in [the corner calculation](corner.md). Let
$$
     r=|\zeta|^2,\quad v=|\omega|^2,\quad
     j=\zeta\bar\omega+\bar\zeta\omega,\quad
     R_i=\mathbb E r^i,\quad S_i=\mathbb E v^i.
$$
The conditional angular mean of $j$ is zero and that of $j^2$ is $2rv$. For a single inner factor write $(K,L)=(k,d)$ or $(l,c)$, with scale $m=1$ or $w$, respectively. Set
$$
 A=K^2,\quad B=L^2,\quad C=KL,\quad \Sigma=K+L,\qquad
 B_i=\left|\sum_{j'=0}^i\binom K{j'}\binom L{i-j'}\zeta^{j'}\omega^{i-j'}\right|^2 .
$$
Using the radial moments through order three, the expansion of this factor in $\epsilon=m\lambda$ is
$$
 J=1+\epsilon U_1+\epsilon^2 U_2+\epsilon^3 U_3+O(\epsilon^4),
 \quad
 \begin{aligned}
 U_1&=B_1=Ar+Bv+Cj,\\
 U_2&=2B_2-\Sigma B_1,\\
 U_3&=6B_3+2(1-2\Sigma)B_2+\Sigma^2 B_1 .
 \end{aligned}
$$
Treat logarithms of these factors as formal series, with coefficients
$$
 L_1=U_1,\qquad L_2=U_2-U_1^2/2,\qquad
 L_3=U_3-U_1 U_2+U_1^3/3 .
$$
Put $D_i=\sum m^i L_i$, summing over the two inner factors. Expanding $\log\mathbb E\exp(\lambda D_1+\lambda^2 D_2+\lambda^3D_3+\cdots)$ gives the cubic coefficient
$$
       \mathbb E D_3+\operatorname{Cov}(D_1,D_2)
                      +\mathbb E(D_1-\mathbb E D_1)^3/6.             \tag{C2}
$$

For transparency the angular calculations are given next. Denote by $\langle\cdot\rangle$ the average over the relative angle at fixed $r,v$. Then
$$
 \begin{aligned}
 \langle L_2\rangle
   &= A(1/2-K)r^2+B(1/2-L)v^2-\Sigma(Ar+Bv),\\
 \langle jL_2\rangle
   &=-2Crv(Kr+Lv+\Sigma),\\
 \langle L_3\rangle
   &= AB(r^2v+rv^2+2rv)
      +\Sigma A(2K-1)r^2+\Sigma^2 Ar
      +\text{terms independent of $r$ or depending only on $K,r$}.
 \end{aligned}                                                    \tag{C3}
$$
For example the $r^2v$ coefficient in the last line, divided by $AB$, is
$3(K-1)^2/2-[(K-1)^2/2+2K^2+2K(K-1)]+3K^2=1$.
These identities follow by keeping the same holomorphic and antiholomorphic powers of each variable.

Let
$$
     A_*=k^2+w l^2,\quad B_*=d^2+w c^2,\quad C_*=kd+wlc=kV ,
$$
so $D_1=A_*r+B_*v+C_*j$. Write $\equiv$ for equality up to separable terms. From (C3),
$$
\begin{aligned}
 \mathbb E D_3
 &\equiv dk^2(2k-1)R_2+(2kd+d^2)k^2 R_1\\
 &\quad+\sum m^3 AB(R_2S_1+R_1S_2+2R_1S_1),\\
 \operatorname{Cov}(D_1,D_2)
 &\equiv -A_*dk^2\operatorname{Var}(r)
          -2 C_*\sum m^2 C(KR_2S_1+LR_1S_2+\Sigma R_1S_1),\\
 \mathbb E(D_1-\mathbb E D_1)^3/6
 &\equiv C_*^2[A_*\operatorname{Var}(r)S_1+B_*R_1\operatorname{Var}(v)] .
\end{aligned}
$$
The net coefficient of $\operatorname{Var}(r)$ is $A_*k^2h$, independent of $d$. Using $wlc=kh$, $S_1=1/V$, $S_2=2/[V(V-1)]$, the remaining coefficients of $R_2,R_1$ divided by $k^2$ are, up to constants independent of $d$,
$$
\begin{aligned}
 -d+\frac{d^2+w h^2}{V}
       &\equiv \frac{h^2(1+w)}{V},\\
 -d^2+\frac{2(d^2+w h^2)-4(d^2+w h c)+(V+1)(d^2+w c^2)}{V-1}
       &\equiv \frac{2w g^2}{V-1}.
\end{aligned}
$$
Here the constants discarded in the last display multiply only functions of $T$. Since $R_2=2/[T(T-1)]$ and $R_1=1/T$, this proves (C1).

## 5. Compactness

Write $r_0=x+y$ and $\theta=x/r_0$ when $r_0>0$. Uniformly for $s,t,\theta\in[0,1]$,
$$
                  F=r_0^2 Q(\theta)+r_0^3 B(\theta)+O(r_0^4)
$$
with continuous coefficients also depending on $s,t$. By (Q) the first is nonnegative, vanishing only at $\theta=1/(1+w)$. At that point the second is strictly positive by (C1). Compactness gives a positive uniform lower bound for $B$ near this direction and for $Q$ away from it. Thus $F>0$ for all sufficiently small $r_0>0$. Away from that corner Section 2 gives positivity on both boundary faces $x=0$ or $y=0$. Another application of compactness gives $F>0$ for all finite powers with $\min(x,y)$ sufficiently small, as claimed.
