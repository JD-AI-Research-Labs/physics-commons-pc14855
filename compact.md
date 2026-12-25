# Uniform expansion on a compact cube

This proves (A) in [the large-power theorem](high.md), including the derivative bounds on the boundary. All constants are uniform in the controlled parameters $A,C,D,q\in[\kappa,\Lambda]$.

## 1. Normalizing the free edges

For a complex unit column $\psi=(u,v)^{\mathsf T}$ put
$$
 \sigma(\psi)=(2\operatorname{Re}(\bar u v),2\operatorname{Im}(\bar u v),
                   |u|^2-|v|^2).
$$
Thus $u_{ij}=|\psi_i^*\psi_j|^2$, and a simultaneous unitary change of spinor frame preserves the spin dot products. By rotational invariance fix $\psi_0=(1,0)^{\mathsf T}$. For $w\in\mathbb C$ use
$$
 g(w)=\begin{pmatrix}
 e^{-|w|^2/2}&-\bar w\,k(|w|^2)\\
 w\,k(|w|^2)&e^{-|w|^2/2}
 \end{pmatrix},\qquad k(v)=\sqrt{(1-e^{-v})/v},\quad k(0)=1.
$$
This is unitary with determinant one. Its entries are smooth with polynomially bounded derivatives of each fixed order, by the power series at zero and the formula for $v\ge1$.

The free edges form a tree rooted at 0, with children 1, 2, 4 and grandchild 3 via 2. Starting with the identity frame at 0, obtain the frame at each child by right multiplication of the parent's frame by $g(w_j)$, where $j$ denotes the corresponding edge. Use its first column for the child spinor. Independent variables of law $e^{-|w_j|^2}d^2w_j/\pi$ generate independent uniform child spins. Indeed conditionally on the previous frames the shifted latitude $e^{-|w_j|^2}$ is uniform on $[0,1]$ and the azimuth uniform and independent. In particular $u_j=e^{-|w_j|^2}$ exactly on each free edge.

Use the free-edge order $01,23,02,04$. With $S=\operatorname{diag}(s,t,x,y)$ let $\rho_j^2=S_{jj}$ and set $w_j=\rho_j Z_j/\sqrt N$. For positive $s,t,x,y$ the integral $N^4 U_N/(stxy)$ becomes
$$
 \int_{\mathbb C^4}
 \exp\left(-\sum_j (1-\rho_j^2+\rho_j^2/N)|Z_j|^2\right)
 \prod_{l\ {\rm controlled}}u_l(w)^{N\alpha_l}
                 \prod_j\frac{d^2 Z_j}{\pi}.                 \tag{A1}
$$
This formula extends the integral to arbitrary signed $\rho_j\in[-1,1]$. It is even in each root separately by the corresponding change of sign of $Z_j$.

## 2. Expansion in the signed roots

For all large $N$ the integrand in (A1) has continuous derivatives through order ten in the roots. A derivative through this order costs at most a factor $C N^K(1+\|Z\|)^K$ for some fixed $K$ when retaining the Gaussian and half the exponents on the controlled factors. This follows by the chain rule, since $N\kappa>20$ and each $u_l$ is in $[0,1]$.

The controlled edges also form a spanning tree. Using $4(1-u_{il})=|\sigma_i-\sigma_l|^2$ along its paths gives
$$
 \sum_{l\ {\rm controlled}}(1-u_l)
 \ \ge\ c\sum_{j\ {\rm free}}(1-u_j)
 \ \ge\ c'\sum_j \min(1,\rho_j^2|Z_j|^2/N).
$$
Hence, including derivatives, an integrable bound is
$$
 C N^K(1+\|Z\|)^K
 e^{-c\|Z\|^2/N}\exp\left(-c\sum_j\min(N,|Z_j|^2)\right).
$$
Indeed $1-\rho_j^2+\rho_j^2/N$ controls both $1/N$ and $1-\rho_j^2$, and the retained powers give the missing concentration for large $|\rho_j|$. For $\|Z\|>N^{1/20}$ this bound integrates to less than any inverse power of $N$, by keeping the first exponential to integrate the polynomial.

On the remaining ball the logarithm of the integrand takes the form
$$
 -Q_2(\rho,Z)+N^{-1}B(\rho,Z)+O_{C^{10}_\rho}(N^{-2}\|Z\|^6),
$$
with $Q_2$ quadratic in $Z$ and $B$ a sum of homogeneous polynomials of degrees two and four in the real coordinates of $Z$. All coefficients are smooth in $\rho$. This follows by Taylor expansion of $\log u_l(w)$ near zero through degree five. Odd terms vanish under simultaneous sign reversal of the $w_j$ since $g(-w)=Jg(w)J$, $J=\operatorname{diag}(1,-1)$. For a derivative of order $m\le10$ the remainder in $w$ is bounded by $C\|w\|^{\max(6-m,0)}$. The root derivatives also contribute $(\|Z\|/\sqrt N)^m$, giving the stated bound after multiplication by $N$. The path estimate above applied with fixed $\rho,Z$ and $N\to\infty$ shows $Q_2\ge c\|Z\|^2$. Its coefficients are uniformly bounded.

Exponentiating gives $e^{-Q_2}(1+B/N)$ with an error bounded, also for the indicated derivatives, by $C N^{-2}(1+\|Z\|)^K e^{-c\|Z\|^2}$ after increasing $K$. Indeed $B/N$ and the logarithmic remainder are uniformly small on the ball, so the exponential Taylor remainder and its derivatives have these bounds. Integration and the tail estimate give a uniform two-term expansion in $C^{10}_\rho$, with continuous dependence on the controlled parameters. The leading integral is uniformly bounded away from zero by integrating over a unit ball. The logarithm has the same quality of expansion.

All coefficients and remainders are even in each signed root separately. They consequently give a $C^5$ expansion in $s,t,x,y$ with the same error order. For an even function $H$ one uses
$$
 \frac{d}{d v} H(\sqrt v)=\tfrac12\int_0^1 H''(\lambda\sqrt v)\,d\lambda
$$
and iterates in the required coordinates, consuming two ordinary derivatives per derivative in a squared variable.

## 3. Identifying the coefficients

For fixed finite parameters use instead the independent stereographic coordinates
$$
 \psi_i=\frac{(1,z_i)^{\mathsf T}}{\sqrt{1+|z_i|^2}},
 \qquad \frac{d^2 z_i}{\pi(1+|z_i|^2)^2},\qquad z_0=0 .
$$
Outside a fixed small neighborhood of all spins aligned with 0 the controlled tree gives exponential decay in $N$ by compactness. Inside, put $z_i=Z_i/\sqrt N$. The Gaussian exponent is $-Z^*LZ$ and the first multiplicative correction is $1/N$ times
$$
 -2\sum_{i=1}^4 |Z_i|^2+
 \frac12\sum_{j=il}\alpha_j
      \left(|Z_i|^4+|Z_l|^4-2\operatorname{Re}[(\bar Z_i Z_l)^2]\right).
$$
This follows by expanding the measure and
$u_{il}=|1+\bar z_i z_l|^2/[(1+|z_i|^2)(1+|z_l|^2)]$.
Termwise integration follows by the same small-ball expansion as above since $L$ is positive definite.

The Gaussian integral in the measure $\prod d^2Z_i/\pi$ is $(\det L)^{-1}$. Its normalized complex covariance is $G=L^{-1}$, with $G_{i0}=G_{0i}=0$ by extension. The fourth moments are
$\mathbb E|Z_i|^4=2h_i^2$ and $\mathbb E(\bar Z_i Z_l)^2=2G_{il}^2$
by the Gaussian pairing formula. The first log correction is therefore
$$
 -2\operatorname{tr}G+\sum_{j=il}\alpha_j(h_i^2+h_l^2-2G_{il}^2).
$$
Use
$$
 h_i^2+h_l^2-2G_{il}^2
   =\tfrac12(h_i-h_l)^2+(h_i+h_l)R_j-\tfrac12R_j^2,\qquad
 \sum_{j\ni i}\alpha_j R_j=2-(Lh)_i\quad(i\ne0).
$$
The second identity follows from $(LG)_{ii}=1$. Substitution gives $\beta$ in (A). The leading normalized log is $-\log(stxy\det L)$. Uniqueness of the two coefficients identifies them with those obtained in Section 2, so the formulas extend with the claimed regularity to the closed cube.

Equivalently, if $M$ has as columns the free-edge vectors in the above order, then $|\det M|=1$ and
$$
 \Delta=\det\left(I-S+S^{1/2}M^{-1}L_{\rm controlled}M^{-\mathsf T}S^{1/2}\right).
$$
Here $L_{\rm controlled}$ uses only the four controlled edges. The matrix in parentheses is uniformly positive definite, since $M$ is fixed and $L_{\rm controlled}$ has a uniform positive lower bound.
