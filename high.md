# A uniform large-power result for a spoke and a disjoint rim edge

Consider the wheel with hub 0 and rim $1234$. Use independent uniform spins on $S^2$ and let $u_{ij}=(1+\sigma_i\cdot\sigma_j)/2$. The eight **actual powers** in the integral $U_N$ are $N$ times the following parameters.

| Edge | 01 | 02 | 03 | 04 | 12 | 23 | 34 | 41 |
|---|---|---|---|---|---|---|---|---|
| Parameter | $a$ | $p$ | $q$ | $z$ | $A$ | $b$ | $C$ | $D$ |

**Theorem.** For any $0<\kappa\le\Lambda<\infty$ there is $N_0(\kappa,\Lambda)$ such that
$$
     \partial_a\partial_b\log U_N>0
     \qquad(N\ge N_0,\quad A,C,D,q\in[\kappa,\Lambda],
                    \quad a,b,p,z\in[0,\infty)).
$$
The parameters and powers can be real. In particular for $a'>a$, $b'>b$ and fixed remaining powers,
$$
            U_N(a',b')U_N(a,b)>U_N(a',b)U_N(a,b').
$$
This follows by integrating the mixed derivative on the rectangle. Since multiplication by $N$ maps $[0,\infty)$ onto itself, these four free powers can be arbitrarily small or large compared to the four controlled ones. Rotation and reflection give analogous results for all eight mixed disjoint pairs of [PC-14855](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855).

The first Gaussian approximation has a zero set even among strictly positive parameters. The proof uses the sign of its first correction on that entire set. A further cancellation is needed when $p,z$ both tend to infinity.

## 1. Expansion and the Gaussian term

Write $\alpha_{ij}$ for the parameters in the table. Use the weighted graph Laplacian grounded at 0,
$$
      L=\sum_{h=ij}\alpha_h d_hd_h^{\mathsf T},\qquad
      d_h=e_i-e_j,\qquad e_0=0 ,
$$
where $e_i$ for $i>0$ are the four coordinate vectors. Orient the two edges of interest by $d_e=e_1$ and $d_f=e_2-e_3$. The four controlled edges form a spanning tree, so $L$ is positive definite. Set
$$
 G=L^{-1},\qquad h_i=G_{ii},\qquad R_j=d_j^{\mathsf T}Gd_j
$$
where $j$ in $R_j$ indexes edges. Use the compact variables
$$
 s=(1+a)^{-1},\quad t=(1+b)^{-1},\quad
 x=(1+p)^{-1},\quad y=(1+z)^{-1}.
$$
By [the expansion proof](compact.md),
$$
 \log\frac{N^4 U_N}{stxy}
  =-\log\Delta+\frac{\beta}{N}+O_{C^5}(N^{-2}),
 \quad
 \Delta=stxy\det L,\qquad
 \beta=-\tfrac12\left(h^{\mathsf T}Lh+\sum_j \alpha_j R_j^2\right).    \tag{A}
$$
This is uniform on the **closed** cube in $s,t,x,y$ with the four controlled parameters in their compact range. All the named coefficient functions and their indicated derivatives extend continuously there, also in the controlled parameters. In particular $\Delta$ is bounded above and bounded away from zero.

Put
$$
 F_N=\partial_s\partial_t\log\frac{N^4 U_N}{stxy}
     =F_0+F_1/N+\mathcal R_N ,
$$
where $F_0=-\partial_s\partial_t\log\Delta$, $F_1=\partial_s\partial_t\beta$. The target derivative is $s^2t^2F_N$. With $T=d_e^{\mathsf T}Gd_f$, matrix differentiation and a cofactor expansion give
$$
 F_0=\frac{T^2}{s^2t^2}
 =\frac{\left[A(q+C)x(1-y)+Aq(C+D)xy-DC(1-x)y\right]^2}{\Delta^2}. \tag{B}
$$
Indeed $T\det L=A(q+C)z+Aq(C+D)-DCp$. This cofactor difference is independent of $a,b$ by the rank-one inverse formula or direct expansion.

## 2. First correction on the balance set

Suppose first $s,t,x,y>0$ and $T=0$. Let $u=Gd_e$, $v=Gd_f$, initially extended by $u_0=v_0=0$. These are the potentials for unit currents on $e$ and $f$. Write $\nabla_j$ for an endpoint difference on edge $j$, and let $\mathcal E(r,w)=\sum_j\alpha_j\nabla_j r\nabla_j w$. Then
$$
 s^2t^2 F_1
   =-\mathcal E(u^2,v^2)-\sum_j\alpha_j(\nabla_j u)^2(\nabla_j v)^2. \tag{C}
$$
Squares of functions are pointwise. To see the identity, $\partial_aG=-uu^{\mathsf T}$ and $\partial_bG=-vv^{\mathsf T}$ while $\partial_a\partial_bG=0$ at balance. In differentiating (A), terms differentiating a weight and the other potential vanish by $\nabla_e v=\nabla_f u=0$. The remaining terms give (C).

Shift $u$ by subtracting its common value at 2 and 3. This does not change (C), since $\mathcal E(u,v^2)=v_1^2-v_0^2=0$. Now $u_2=u_3=v_0=v_1=0$. Denote the full, ungrounded Laplacian by $\mathcal L$. Since $\mathcal L v$ is supported at 2 and 3, expanding $\mathcal L(v^2)$ gives
$$
 \mathcal E(u^2,v^2)
  =-\sum_{j=il}\alpha_j(u_i^2+u_l^2)(v_i-v_l)^2.
$$
Thus the right side of (C) becomes $2\sum_{j=il}\alpha_j u_i u_l(v_i-v_l)^2$. Only the terms for 04 and 41 can remain. Harmonicity of $u$ at 4 gives $zu_0+Du_1=(z+C+D)u_4$. Consequently
$$
               F_1=2(z+C+D)(u_4/s)^2(v_4/t)^2.                   \tag{D}
$$

In fact on this set
$$
                         F_1\ge c_{\kappa,\Lambda}x^2 y.          \tag{E}
$$
To verify this let $R_e=u_1-u_0$, $R_f=v_2-v_3$. Harmonicity of $u$ at 2 and 3, and of $v$ at 4 and 1, respectively, gives
$$
 u_4=\frac qC\frac{A}{A+p}R_e,\qquad
 -v_4=\frac{AC}{A(z+C+D)+DC}R_f .
$$
For $R_e$ the reciprocal equals $a$ plus the effective conductance between the endpoints with $e$ removed. This latter quantity lies between positive constants depending only on the compact range. Indeed it is the minimum energy at unit potential difference, by the harmonic equations. A path in the controlled tree gives the lower bound by Cauchy–Schwarz. The test potential supported at vertex 1 gives the upper bound $A+D$. For $R_f$ use the same argument with $b$ removed and vertex 3 as the test support, giving upper bound $q+C$. Hence $R_e/s$ and $R_f/t$ are bounded above and below by positive constants. Substitution proves (E).

## 3. Uniform control of the corner

Let $r=x+y$. As proved in [the corner calculation](corner.md), the Taylor polynomial through total degree two in $x,y$ of $F_N-F_0$ at $x=y=0$ vanishes **exactly** for every sufficiently large $N$. Taking $N\to\infty$ in $N(F_N-F_0)$ and using (A) in $C^3$ after the two derivatives shows that the same Taylor coefficients vanish for $F_1$. They then vanish for $\mathcal R_N$ as well. Taylor's estimate gives
$$
                |\mathcal R_N|\le C_{\kappa,\Lambda} N^{-2} r^3.   \tag{F}
$$

For $r>0$ write $\theta=x/r$. Include the limit points $r=0$ with arbitrary $0\le\theta\le1$, using the compact domain $0\le r\le2$, $r\theta,r(1-\theta)\le1$. Then $F_0/r^2$ and $F_1/r^3$ extend continuously, by (B) and Taylor's formula with continuous third derivatives.

The second extended function is strictly positive wherever the first vanishes. For $r>0$ a zero requires $x,y>0$ by (B), and (E) applies also at $s=0$ or $t=0$ by continuity, since the balance equation is independent of $s,t$. For $r=0$ the only zero direction is
$$
                  \theta_*=\frac{DC}{A(q+C)+DC}\in(0,1).
$$
It is approached by exactly balanced points. For example take $z\to\infty$ and $p=[A(q+C)z+Aq(C+D)]/(DC)$. Along these points (E) gives $F_1/r^3\ge c_{\kappa,\Lambda}\theta^2(1-\theta)$, strictly positive in the limit.

By compactness $F_1/r^3$ has a positive uniform lower bound on a neighborhood of the zero set of $F_0/r^2$. There (F) gives $F_N>0$ for all large $N$ and $r>0$. On the compact complement $F_0/r^2$ has a positive lower bound and $F_1/r^3$ is bounded. Equations (A) and (F) give the same conclusion there. This proves the theorem.
