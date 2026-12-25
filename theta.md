# Spokes above a graph of parallel paths

This extends the shifted-power proof of [spokes.md](spokes.md) in dimension three. It allows **any common vertex** in the wheel $W_4$, giving 18 of its 28 local inequalities.

**Theorem.** Suppose the base $G$ consists of at least two internally disjoint paths joining the same two endpoints, with no other edges. Use prescription 1 and (W1) of [spokes.md](spokes.md), including the optional nonnegative couplings of spoke monomials. Then (W2), the moment consequence and the strictness and equality conclusions of that file hold.

To apply this with a rim vertex as the hub, take vertex 1 of the wheel with center 0 and rim $1234$. The remaining graph has paths $03$, $023$, $043$. The weight on the missing spoke $13$ has power zero. Thus we can compare any two of $01,12,14$ at arbitrary powers of all eight edges. Rotating this choice accounts for twelve further pairs in addition to the six in [spokes.md](spokes.md). The separate [rim argument](rim.md) settles the two disjoint rim pairs.

The proof needs only **two** current magnitudes at a time. First we verify a property of the angular partition function with independent edge parameters. Then we introduce bond variables that impose constraints on signs. For a mixed derivative we leave the two relevant bonds unexpanded, retaining at most two current magnitudes. A conditional covariance argument allows us to average all the other bonds.

## 1. Angular weights

Write $c_{n,d}(a)$ for the Fourier coefficient of index $d\in\mathbb Z$ of $(a+\cos\theta)^n$, with $a\ge1$. Thus
$$
          c_{n,d}(\cosh s)=F_{n,|d|}(s)
$$
in the notation of [spokes.md](spokes.md), with zero outside $|d|\le n$. For each edge choose any such sequence. The angular partition function is the sum of products of the edge coefficients over divergence-free integer currents. Every current is constant along each oriented path from the first endpoint to the second, and the sum of the signed path currents is zero.

We claim that the joint weight of the magnitudes on any two distinguished edges is TP2. The claim still holds when we omit the two distinguished edge factors, capping their magnitudes at any fixed finite bounds. In this last case currents still obey all the conservation laws.

**Sequences.** A sequence on $[-m,m]\cap\mathbb Z$ is used below when positive and symmetric there, zero outside, with generating polynomial $\sum_k c_k z^{m+k}$ having only negative real roots. The coefficients $c_{n,d}(a)$ have this property by the polynomial $2^{-n}(z^2+2az+1)^n$. Ordinary convolution preserves the property. So does pointwise product, as the following argument shows.

Write $P(z)=\sum p_i z^i$, $Q(z)=\sum q_i z^i$ for the generating polynomials, with radii $m\ge l$, respectively, and write $P(z)=p_0\prod_{j=1}^{2m}(1+a_jz)$, $a_j>0$. The coefficient of $y^{2m}$ in
$$
       p_0\prod_{j=1}^{2m}(y+a_j x)\ y^{m-l}Q(y)
$$
is the desired polynomial in $x$ times $x^{m-l}$. For $\operatorname{Im}x>0$ the displayed polynomial in $y$ has no root in the upper half-plane. Neither does its derivative of order $2m$ by Gauss–Lucas. Evaluating that derivative at $y=\mathrm i\delta$, $\delta>0$, gives polynomials free of zeros in the upper half-plane of $x$. Sending $\delta$ to zero gives the same conclusion for the coefficient by continuity of roots, since it is not identically zero. Real coefficients exclude nonreal roots, and positivity excludes nonnegative roots after removing the indicated power of $x$.

For such a sequence $c$, the matrix on nonnegative integers
$$
                      T(p,q)=c_{p-q}+c_{p+q}
$$
is TP2. Indeed the polynomial factors into positive multiples of $z^2+2az+1$ with $a\ge1$, by pairing reciprocal roots (any remaining roots at $-1$ have even multiplicity). Each factor corresponds to convolution by $(1/2,a,1/2)$ up to scale. On even sequences, indexed by nonnegative integers, a convolution matrix has entries $T(p,q)$ except for a factor $1/2$ in column zero. For a single factor it is tridiagonal with diagonal $a$, off-diagonal entries $1/2$ except for entry $(0,1)$ equal to one. Its ordered minors of size two are nonnegative since a potentially negative cross term occurs only for two adjacent principal indices. Products preserve TP2 by the two-row Cauchy–Binet formula. This proves the assertion, including $m=0$.

**Two edge magnitudes.** If the distinguished edges lie on a common path the matrix is diagonal. Otherwise all other paths contribute, by convolution of their within-path pointwise products, a sequence $c$ of the preceding type. Conservation and summation over the two signs on each distinguished path give $T(p,q)$ times positive row and column factors, including corrections for zero magnitudes and a global constant. Other weights on the two distinguished paths multiply rows and columns, possibly by zero. This proves the claim. In using it below, a TP2 probability on two finite chains is associated even in the presence of zeros. The conditional laws of one variable given the other are stochastically ordered on the nonempty rows, by summing the ordered two-by-two minors, so the covariance argument of §2 of [spokes.md](spokes.md) applies.

**Changing a sequence.** We will use the replacement
$$
                 c_{n,d}(a)\ \longrightarrow\ c_{n-1,d}(u),
                       \qquad n\ge1,\quad u\ge a ,
$$
followed possibly by increasing $u$. Each step has likelihood ratio nonincreasing in $|d|$ on the old support. Increasing the argument follows from (W4), or is trivial for degree zero. For the degree drop first hold the argument fixed and put $c_d=c_{n-1,d}(a)$. Then
$$
                   c_{n,d}(a)=a c_d+(c_{d-1}+c_{d+1})/2.
$$
The last summand divided by $c_d$ is $T(|d|,1)/T(|d|,0)$ and is nondecreasing by TP2. At the two old end indices the new weight vanishes. This proves the stated order.

## 2. Positive bond variables

For each edge $e=ij$ let $x_e,y_e>0$ be separate arguments, later set to $t_i,t_j$. Use the factors
$$
      (\cosh(\epsilon_i x_e+\epsilon_j y_e)+\cos(\theta_i-\theta_j))^{n_e}.
$$
Include also independent parameters $H_A>0$ with factors $\exp(H_A\epsilon_A)$. Denote the partition function obtained by summing signs and integrating angles by $Z$. Zero powers can just be retained as constant edges, carrying zero current and no variable. The aim is to prove that $\log Z$ is nondecreasing in every parameter and has nonnegative mixed derivatives in distinct parameters. Zero arguments and fields follow by continuity.

For a positive-power edge write $a=\cosh(x_e-y_e)$ and $b=\cosh(x_e+y_e)$. With $v=\cos(\theta_i-\theta_j)$ expand the factor as
$$
      (a+v)^n+\mathbf1_{\epsilon_i=\epsilon_j}
        \int_0^1 n(b-a)\big(a+\lambda(b-a)+v\big)^{n-1}d\lambda.
$$
The bond variable is inactive, or active with $0\le\lambda\le1$ ordered above the inactive state. For a field use
$$
       e^{H_A\epsilon_A}
        =e^{-H_A}\big(1+(e^{2H_A}-1)\mathbf1_{\epsilon_A=1}\big)
$$
with a binary bond variable. Call each edge factor or field factor one block of parameters for the remainder of this proof.

After sign and angle integration the bond density, with a point mass for inactivity and Lebesgue measure for each active continuous variable, is positive and MTP2. Indeed scalar prefactors are univariate in the bonds. The sign count for active constraints is a power of two with exponent equal to the vertex count minus the binary rank of the constraints, since sign products become linear equations over $\mathbb F_2$. Adding one equation to a larger set increases the rank by at most as much as adding it to a smaller set. Thus the sign count is log supermodular. For two increasing edge-bond changes, the two ratios of angular sequence weights are decreasing functions of their respective magnitudes by §1. The angular partition function has increasing differences in its logarithm because the joint expectation of the two ratios under the old angular current law is at least the product of their expectations, again by §1. The all-zero current ensures positivity. This proves the MTP2 assertion.

## 3. Leaving one or two blocks unexpanded

Fix all bond variables except those of one or two selected blocks. Keep the selected factors in their original form, which sums or integrates their bonds back out. The remaining sign constraints have the uniform solution measure before the selected weights. This measure is obtained by taking independent uniform signs on a basis of free binary variables and writing each original sign as a product of them, by linear elimination. In particular every product of original signs is a sign monomial, possibly constant. The Ising inequalities of [spokes.md](spokes.md) apply after this substitution.

**Conditional derivatives.** Let $Z_*$ denote the resulting density in the fixed bonds, viewed as a function of the selected parameters. Then $\log Z_*$ has nonnegative first and distinct mixed derivatives in those parameters. Here are details.

* At fixed magnitudes of the selected edges the sign partition function uses at most two factors $F_{n,d}(\epsilon_i x_e+\epsilon_j y_e)$, as well as any selected fields. Its logarithm has nonnegative first and distinct mixed derivatives by the auxiliary signs and exponent magnitudes $m_e$ in §4 of [spokes.md](spokes.md). In detail, fixing $m$ gives a log partition function with nonnegative first and mixed derivatives in $(x,y,H,m)$, because the new couplings are $m_e x_e,m_e y_e$ and $H_A$, all attached to sign products. Summing $m$ with positive univariate weights preserves monotonicity and MTP2.
* This sign partition function is jointly MTP2 in the selected parameters and reversed magnitudes. Indeed the ratio when changing $d+1$ to $d$ is the same two-term average of (W4) as in §4 of [spokes.md](spokes.md). The sign pair may now be a product of free signs or a constant. Its probability of agreement is still at least $1/2$ and increasing in the parameters and other reversed indices by the sign inequalities. The proof of the ratio comparison is unchanged.
* The remaining angular weight for these magnitudes is independent of the selected parameters and is TP2 by §1, since both orders are reversed. Multiplying it by the sign partition function gives an associated law on at most two magnitudes. The first log derivatives of the sign partition function are increasing in the reversed magnitudes by the preceding bullet. The first derivative of $\log Z_*$ is their average. The mixed derivative is the average mixed log derivative plus a nonnegative covariance of the two first log derivatives. This proves the assertion even with zero entries in the remaining angular weight.

**Dependence on the fixed bonds.** First leave only one block unexpanded. For each of its parameters the first derivative of $\log Z_*$ is nondecreasing in every fixed bond.

For a field factor the derivative is $\tanh H_A$ or one according as $\epsilon_A=1$ is free or forced by the fixed constraints. For an edge factor, put $d$ equal to its current magnitude. The sign average at that magnitude is proportional to one of
$$
     C_d^0=\tfrac12\big(F_{n,d}(x_e+y_e)+F_{n,d}(x_e-y_e)\big),
     \qquad C_d^1=F_{n,d}(x_e+y_e),
$$
according as the endpoint equality is free or forced. The proportionality factor counts solutions of the fixed constraints and is independent of the selected parameters and $d$. The first derivatives of $\log C_d^j$ are nondecreasing in reversed $d$ by the preceding comparison. Also $C_d^1/C_d^0$ is nondecreasing in $x_e,y_e$ and reversed $d$, being $1+\tanh J_d(x_e,y_e)$ in the notation of [spokes.md](spokes.md). Hence forcing equality only increases the log derivatives and tilts the magnitude toward smaller values.

An increase in any other bond can only add sign constraints. Its angular change, if present, also tilts the selected magnitude toward smaller values. Indeed, holding the free or forced status fixed for this step, the joint law of the selected magnitude and the changed magnitude is TP2 by §1 with the selected factor $C_d^j$ multiplying rows. The tilt on the changed edge is decreasing in its magnitude by §1. Association gives the asserted ordering for the selected magnitude. Combining the two effects proves the monotonicity.

If two blocks are left unexpanded, the first log derivative for a parameter of one block is the conditional average of its one-block derivative over the other bond. This follows by differentiation of the marginal density. The latter bond's conditional law given all fixed bonds is stochastically increasing in them, by the MTP2 marginal of §2. Thus the two-block first log derivatives are also increasing in every fixed bond.

## 4. Averaging and strictness

For any two distinct parameters leave their one or two blocks unexpanded. The mixed derivative of $\log Z$ is the average of the conditional mixed derivative of $\log Z_*$ plus the covariance of the two conditional first log derivatives. Both terms are nonnegative by §3 and association of the fixed bonds from §2. First derivatives are nonnegative by averaging. These differentiations take place on fixed compact bond domains with smooth weights and locally bounded derivatives at positive parameters.

Now restore $x_e=t_i$, $y_e=t_j$ for $e=ij$, and use
$$
                    H_{\{i\}}=r_i t_i,\qquad
                    H_A=h_A\prod_{i\in A}\tanh t_i
$$
as separate fields, allowing repetitions. Each parameter is nondecreasing and has nonnegative mixed derivatives in distinct $t_i$. The pure second derivative of $\log Z$ in any field parameter is a variance. No single edge argument depends on two latitudes. Therefore the chain rule gives MTP2 in $t$, and the omitted factors of (W3) and the latitude measure are univariate. The conditional expectation of a sign product at fixed $t$ is a first log derivative with respect to a new field at zero. It is nonnegative, nondecreasing in $t$, and has nonnegative covariance with any other sign product by the mixed derivative result. This proves (W2) by conditioning on $t$ as in §3 of [spokes.md](spokes.md).

For strictness with connected vertices $i,j$, use two new singleton fields at these vertices. In the conditional covariance calculation leave these two fields unexpanded and consider the event that the edge bonds along a simple active path between the vertices are active, with all other bonds inactive. At positive latitudes this event has positive probability, including when the two new fields are set to zero. The signs at the two vertices are then equal and unbiased at zero test fields. This term contributes strictly positively to the conditional covariance, with all other contributions nonnegative. The component factorization and path comparison in §6 of [spokes.md](spokes.md) now give the same strictness and equality conclusions.
