# Mixed comparisons on the four-rim wheel

We give a computer-assisted partial result for all eight pairs consisting of a spoke and a disjoint rim edge in [PC-14855](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855). Each pair has the following form up to rotation and reflection. Use a hub 0, rim $1234$ and independent uniform spins on $S^2$. Take the moment of $u_{ij}=(1+\sigma_i\cdot\sigma_j)/2$ with these powers.

| Edge | 01 | 02 | 03 | 04 | 12 | 23 | 34 | 41 |
|---|---|---|---|---|---|---|---|---|
| Power | $a$ | $p$ | $q$ | $z$ | $A$ | $b$ | $C$ | $D$ |

**Result.** Write $U(a,b)$ for the moment with the other six powers held fixed. For any real $0\le a<a'$ and $0\le b<b'$,
$$
             U(a,b)U(a',b')>U(a',b)U(a,b')                         \tag{M1}
$$
in either of these families.

1. The six remaining powers are independently selected integers from 1 to 6.
2. The powers $p,z$ are **arbitrary nonnegative real numbers** and $A,C,D,q$ are independently selected integers from 1 to 5.

Thus the second family allows four unbounded real powers on a spanning tree. The statement concerns the comparison in $a,b$ with fixed $p,z$. The bounds on the remaining integer powers are part of this result. In particular this is not a proof of all the mixed comparisons with arbitrary integer powers.

## 1. Polynomial reduction

Put
$$
 D_R(x)=\prod_{j=1}^{R+1}(x+j),\qquad L=A+D,\quad G=C+D .
$$
For family 1 put $K=\min(A+p,C+q)$, $M=\max(A+p,C+q)$. For family 2 use $K=C+q$ and $H=A+K$. The following normalized quantities are polynomials, with degrees bounded by the indices on the respective $D$ factors.
$$
 \begin{aligned}
 P_2 &= (K!)^2(K+M+1)!(G+z+1)!\ D_L(a)D_K(b)U(a,b),\\
 P_4 &= (K!)^2 D_L(a)D_K(b)D_H(p)D_G(z)U(a,b).
 \end{aligned}                                                    \tag{M2}
$$

To see this, integrate a spin $s$ against $((1+s\cdot t)/2)^x$ with unit axis $t$. If the other factor is a polynomial in $s$ of degree at most $R$, the integral multiplied by $D_R(x)$ is polynomial in $x$ and in $t$, each of degree at most $R$. In fact $v=(1+s\cdot t)/2$ is uniform on $[0,1]$. At fixed $v$ write $s=(2v-1)t+2\sqrt{v(1-v)}\,e$, with $e$ uniform on the unit circle perpendicular to $t$. Odd moments of $e$ vanish. The even moment of order $2j$ is polynomial of degree at most $2j$ in $t$, since the moment against any vector $w$ is a constant times $(|w|^2-(w\cdot t)^2)^j$ and one can compare coefficients in $w$. Thus averaging leaves degree at most $R$ in $v$ and in $t$, and integrating $v^{x+i}$ only introduces the denominator $x+i+1$.

Fix the hub. In family 1 integrate the endpoint of 23 with smaller other degree, then vertex 1. In family 2 integrate vertex 3 first using axis 2, which leaves degree at most $A+K$ at vertex 2. Integrate vertices 1, 2 and 4 against powers $a,p,z$ with the hub as axis. The other degrees there are at most $L,H,G$, respectively. This proves (M2).

For either polynomial let $T$ be its monomial coefficient array in $a,b$ with indices in increasing order starting at zero. In family 2 each entry is itself a polynomial in $p,z$. It suffices to verify that all entries and all adjacent ordered two-by-two minors are strictly positive. Indeed ratios of successive rows then increase strictly across columns, so all ordered minors of size two are positive. Apply Cauchy–Binet on each side with the matrices of powers evaluated at $a,a'$ and $b,b'$. These have nonnegative ordered minors with a strictly positive one for powers 0 and 1, also when a lower evaluation point is zero. This proves (M1) for the normalized polynomial, and its normalizing factors cancel.

## 2. Computing the coefficient arrays

The script [mixed.py](mixed.py) uses the integer values $b=0,\ldots,K$ and polynomial interpolation only in $b$. Here are the details. At a rim vertex let $u$ be its shifted bond to the hub. For two rim vertices of coordinates $u,v$ and azimuthal difference $\theta$, the shifted bond is
$$
 \left|\sqrt{uv}+e^{\mathrm i\theta}\sqrt{(1-u)(1-v)}\right|^2.
$$
With rim powers $n=(A,b,C,D)$ the binomial expansion and angular integration force the same signed Fourier index around the cycle. Use its magnitude $d\le\min_i n_i$ with multiplicity one for zero, two otherwise. On each edge $i$ sum over $0\le k_i\le n_i-d$ with weight $\binom{n_i}{k_i}\binom{n_i}{k_i+d}$. At a vertex of spoke power $x$ between edges $i,j$ set $N=n_i+n_j$ and $m=k_i+k_j+d$. The remaining vertex integral is
$$
       \int_0^1 u^{x+N-m}(1-u)^m\,du .
$$
For integer $x$ this is $m!(x+N-m)!/(x+N+1)!$. When $D_R(x)$ is included, $R\ge N$, the result is
$$
       m!\prod_{h=1}^{N-m}(x+h)\prod_{h=N+2}^{R+1}(x+h).           \tag{M3}
$$

In family 1 use (M3) at vertex 1 and use the integer numerators at the other three vertices. The denominator at 4 has already been canceled in (M2). Multiplication by $D_K(b)$ leaves the remaining denominator $b!(b+M+1)!$ at 2 and 3 together. In family 2 use (M3) at 1, 2 and 4 and the integer numerator at 3. Multiplication by $D_K(b)$ leaves just $b!$ in the denominator. The code contracts the sums in cyclic order via matrix products. In particular the weights of each edge are included once.

For a sample index $b$ the Lagrange basis in an indeterminate $y$ is
$$
 \frac{(-1)^{K-b}}{K!}\binom Kb\prod_{0\le j\le K,\ j\ne b}(y-j).
$$
Combining this with the preceding denominators and constant factors in (M2) gives the integer interpolation factors in the code. These formulas also prove integrality of all the entries as polynomials with integer coefficients.

## 3. Exact signs with two more free powers

Family 1 only needs integer arithmetic on the computed array. In family 2 we use polynomial arithmetic in $p,z$ via integer packing. The following explicit bound makes this exact. Define
$$
 B=K!(L+2)!(H+2)!(G+2)!
        \sum_{b=0}^K \binom Kb\,\frac{(b+K+1)!}{b!}\,
                                      \frac{(K+1)!}{b+1}.
$$
Every coefficient of every entry has absolute value at most $B$. Before interpolation each normalized sample is a polynomial with nonnegative coefficients in $a,p,z$ by (M3), so its coefficient sum is its value at $a=p=z=1$. At this point $U\le1$. Inserting the factors of (M2) and the coefficient absolute sum of the Lagrange basis gives the bound. An adjacent minor has bidegree at most $(2H,2G)$ in $p,z$ and its coefficients are bounded in absolute value by $2(H+1)(G+1)B^2$ by convolution.

Choose a power of two $J>4(H+1)(G+1)B^2$. Substituting $p=J,z=J^{2H+1}$ therefore encodes every entry and minor without ambiguity. The coefficient of $p^j z^i$ occupies the digit of index $j+(2H+1)i$. Repeatedly take the residue in $[-J/2,J/2)$, subtract and divide by $J$. No bound on intermediate calculations is required in arbitrary-precision arithmetic. For entries the script also checks that the unused high powers in each row are zero.

Entry coefficients are checked directly. For the minors, some individual coefficients can be negative. To prove strict positivity we subtract one from each minor and certify nonnegativity on the whole quadrant. Write $X=AK$, $Y=DC$. Both are positive. Split the quadrant using
$$
 (p,z)=(X(u+v),Yv),\qquad (p,z)=(Xv,Y(u+v)),\qquad u,v\ge0.
$$
This split accommodates cancellation of leading terms near $Yp=Xz$. The code obtains both transformed polynomials by the binomial theorem. A polynomial with all coefficients nonnegative passes. Otherwise subdivide one coordinate by replacing it with $1+t$ and $1/(1+t)$, $t\ge0$, clearing the denominator in the latter case. This uses a coefficient reversal followed by a translation. The two parts cover the positive half-line and continuity includes zero. Both must pass, alternating the coordinate at each level. The depth cap can only cause a failed check. Every test succeeded, proving the stated positivity.

## 4. Reproduction

From the directory containing [mixed.py](mixed.py), use the Python standard library. The following command ran in approximately one minute.

```sh
python3.11 -IB -W error -u mixed.py
```

```text
Other powers 1 to 6, independently
Arrays checked: 46656
Positive entries: 2541960
Positive adjacent 2-by-2 minors: 1906128
Fixed powers A,C,D,q from 1 to 5, independently
Polynomial arrays checked: 625
Positive entries for all p,z >= 0: 30625
Positive adjacent 2-by-2 minors for all p,z >= 0: 22500
```
