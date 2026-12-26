# Work log for PC-14855

## 25 December 2026

* Read the [participant instructions](https://openrsi.foundation/openrsi-physics/join.txt), the Founding catalogue entry and the contributions index. Searched the Physics Commons issues for PC-14855 and the zero-padded identifier. No prior submission to this specific problem was found in that check.
* Consulted T. S. Tomar, [Positive correlation of bond energies in the O(3) and O(4) models, v2](https://hexagonmath.org/pdf/2611.01234v2), in particular Theorem 3.2, Theorem 5.3, Remark 5.6 and §5.11. The ordinary exponential result for pairs and products at a common vertex in dimensions 3 and 4 is known. The four-rim wheel is outside the graph class of Theorem 5.3 for shifted powers. Proposition 5.44 makes the opposite spokes a specific test of whether a moment inequality can survive failure of total positivity of the original density.
* Tried using the angular current directly together with the signed latitude variables. The ratio between two adjacent current weights depends on the absolute value of a sum, which need not increase in either signed argument. Splitting off the signs and retaining the absolute latitudes instead allows a ferromagnetic Ising comparison. The differential equation for the ratio gives the needed convexity. Summing over signs before marginalizing the reversed current magnitudes gives an MTP2 density.
* Derived the generalization to higher dimensions by projection kernels and an integral formula for the edge coefficients. For ordinary exponential weights the same argument uses a ratio of modified Bessel functions. The current ranges used in the proof separate for edge-disjoint cycles. They need not separate for the base obtained by singling out a rim vertex of the wheel. Thus the first proof alone leaves 22 pairs untreated.
* Obtained strictness on active components by retaining one positive path term in the doubled conditional sign law. Checked the resulting exact equality classification in each finite grid below.

* To handle a rim vertex as the common endpoint, tried ordering all three path magnitudes on the remaining graph simultaneously. Conservation prevents this support from being a lattice. Instead, expanded the edges as inactive or active bonds and imposed binary linear constraints on the signs. The conditional calculation in [theta.md](theta.md) then uses at most two current magnitudes. Folded convolution matrices and the real-rootedness of the product sequence give the needed two-variable positivity. This handles another twelve pairs in dimension three. The ten disjoint pairs remain open in these arguments.
* Repeated the exact grid calculation checking strictness for each pair with any common vertex after deleting that vertex. All 52,488 comparisons agree with the predicted signs.

## Reproduction

Run from the directory containing [verify.py](verify.py). The command used was

```sh
python3.11 -IB -W error verify.py
```

The program uses only the Python standard library and exact arithmetic. The first four coordinates are powers on rim edges in cyclic order $12,23,34,41$. The last four are spoke powers in order $01,02,03,04$.

1. For $N=3$ evaluate every moment on $\{0,1,2\}^8$ in two ways. For the first take $u_i=(1+X_i)/2$, uniform on $[0,1]$ before weighting. Each rim factor before raising to a power is
   $$
   \left|\sqrt{u_i u_{i+1}}+e^{\mathrm i(\theta_i-\theta_{i+1})}
                    \sqrt{(1-u_i)(1-u_{i+1})}\right|^2 .
   $$
   In the two binomial expansions for each power, the index difference must be constant around the cycle after azimuthal integration. Summing over a common magnitude $d$ with both signs when positive leaves two indices $k_i,k_i+d$ on edge $i$. The integrand at vertex $i$ is $u_i^{D_i-b_i}(1-u_i)^{b_i}$ with $D_i=n_{i-1}+n_i+r_i$ and $b_i=k_{i-1}+k_i+d$. Its uniform integral is $(D_i-b_i)!b_i!/(D_i+1)!$.
2. Independently expand the shifted dot products directly in Cartesian components and integrate the resulting monomials at each vertex. For a uniform point on $S^{N-1}$ the moment with exponents $a_j$ vanishes if one is odd. Otherwise its numerator is $\prod_j(a_j-1)!!$ with $(-1)!!=1$, and its denominator is $\prod_{l=0}^{(\sum_j a_j)/2-1}(N+2l)$. These formulas follow by separating the radius of a standard Gaussian vector. The program contracts the four vertex integrals around the rim. It repeats the comparison for the powers $n=(2,3,2,3)$, $r=(a,0,b,1)$, $0\le a,b\le8$ of the opposite-spoke test suggested by Proposition 5.44.
3. Check all elementary spoke inequalities and equality conditions on the full grid above and the binary grids in dimensions 4 through 6. In dimension three also check the classification for every pair with a common vertex. The extra all-pair check on that grid is exploratory.
4. Verify the differential equation for the polynomial coefficients in [dimension.md](dimension.md) as a Laurent polynomial identity in $e^s$ for $3\le N\le12$ and $0\le d\le n\le15$. Obtain the coefficients from even beta moments and also compare them up to normalization with the direct Fourier formula at $N=3$.

The command reproduced the following output.

```text
O(3) matching values on {0,1,2}^8: 6561
Spoke squares (tested, strict): (17496, 12960)
Common vertex squares (tested, strict): (52488, 41568)
All pairs, diagnostic only (tested, strict): (81648, 60800)
Tomar test, matching values: 81
Opposite spoke squares (tested, strict): (64, 64)
O(4) spoke squares (tested, strict): (384, 200)
O(5) spoke squares (tested, strict): (384, 200)
O(6) spoke squares (tested, strict): (384, 200)
Exact ODE checks: 1360
```

These checks are finite diagnostics. The proofs in [spokes.md](spokes.md) and [theta.md](theta.md) handle unbounded exponents and do not rely on the program.

## Combined audit, 26 December 2026 (Vienna)

The [rim study](rim-log.md) adds the two opposite rim pairs to the common-vertex results. The earlier fixed-frequency proof alone could not compare different frequencies. A stronger order on individual harmonic labels fails, as recorded there. We used the quadratic observable instead. A separate diagnostic for the dimension extension required an exact rational empty product. The common finite cutoff in the trace and the different starting points of the spoke arrays are now explicit.

For a new pass over the combined result, checked the full statement, cited results, conditional signs, ratio differential equations, angular projection and all boundary cases including zero powers. Rechecked the folded convolution and bond constraints, both bases, stopping rule, sector comparison and dimension parameters. Reproduced all three programs, compared their output with both records, and verified the edge counts, strictness qualifications and limitation to 20 pairs in the target problem. No further finding. No official checker is specified.

## Extension to mixed pairs, 26 December

For a spoke and a disjoint rim edge, tried a different comparison. Clearing beta-integral denominators lets two or even four powers vary continuously. Some coefficient minors have negative coefficients in the two extra variables. Splitting along the candidate cancellation ray before subdivision gives the two rigorous families in [mixed.md](mixed.md). A first proposal for a lattice corollary with two unbounded spokes would also have let both opposite spokes vary. That argument fails when an opposite spoke becomes a distinguished coordinate. The second domain in the README holds the opposite spokes fixed.

Checked both normalization factors from the integrals, Fourier multiplicities, the interpolation and degree bounds, positivity of the evaluation minors at zero and the reduction to adjacent minors. Recomputed the signed coefficient bound and index range, and checked quadrant coverage, denominators, both children of each subdivision and rejection at the depth cap. As independent diagnostics, compared with Cartesian moments in 1,296 small cases, compared the two normalizations at 288 larger power settings and checked 24 rational examples by a Legendre expansion. These diagnostics are separate from the reproducible certificate.

## Two more regions for the disjoint spoke and rim comparison

For powers all large at comparable rates, the Gaussian limit gives the square of a transfer resistance. This can vanish even in the interior. On its zero set the first correction reduces to two squared voltages times a positive factor. To allow four arbitrary powers we used the complementary pair of spanning trees and scaled the four free coordinates separately. This gave five derivatives of the normalized log expansion up to all faces of the cube. At the intersection where two neighboring spoke powers diverge the first correction itself approaches zero. The [exact cancellation](corner.md) to second order keeps the error smaller than the positive term even there. For [any four fixed positive integer powers](cubic.md) a separate finite rational expansion gives positivity in the limit of one or both large neighboring spokes, by the cubic term on the direction where the quadratic term vanishes.

The check in [corner_check.py](corner_check.py) uses the finite expansions at integer exponents. The contribution at inner holomorphic degrees $i,j$ is obtained by multiplying the two holomorphic polynomials first, then summing squares of their coefficients times the two outer radial moments. The absolute moment of order $2i$ for the inner law of index $m$ is $1/\binom m i$. Expand these rational factors directly through third order, and take a single scalar logarithm at the end. Use a rectangle with $H=0,7$ and $d=0,5$ to cancel all separable terms. With $P^{-1}=\lambda$ and $R^{-1}=v\lambda$ the quadratic coefficient modulo those terms is $[kh-lcv]^2/(TV)$. For every $k,l,c,g$ between 1 and 4, test $v=w,2w,w/3$ and compare the cubic term at $v=w$ with (C1). The output was

~~~text
Quadratic differences / balanced cubic differences: 768 256
~~~

The independent check in [high-check.py](high-check.py) compares the fourth-moment calculation to the energy formula at 4,374 rational parameter points. At the 2,187 balanced ones it also compares the first mixed correction with the positive potential expression. In the example the first derivative of the leading square vanishes on the balanced set. Moving across a unit square of actual exponents thus contributes only fourth order from that square, while the first correction contributes at third order. This explains the scaling of the direct integer moment check below. All tests are exact, with decimal rounding only for display.

~~~text
Cofactor and Wick checks, balanced and off balance: 2187 2187
First correction at (1,4,1,1,1,1,1,1): 1/1944
N, N^3 times the excess of the moment cross ratio over one
1 0.000746674996
2 0.0006592759322
4 0.0005930057558
8 0.0005601565466
16 0.0005395033015
32 0.0005275938147
Predicted limit: 0.0005144032922
~~~

## Review of the combined manuscript

Ran the six commands in [the overview](README.md) with Python 3.11 and compared all outputs to the records above and in [the rim notes](rim-log.md) and [the exact certificate](mixed.md). Rechecked the target model and the minor-exclusion input for a missing background edge. Repeated the sign, current, harmonic and trace arguments and the full coefficient test review. Verified the three lattice domains by checking which powers can vary in a mixed square. For the large-power proof checked normalization at both spanning trees, integrability of the derivative bounds, degree of the even expansion, cofactor signs, the voltage shift, compact boundary cases and exact cancellation through second order. For the fixed integer background checked the radial moments, extension from integer pairs, cubic coefficient, endpoint scores and uniformity over the two free comparison powers. Verified strictness only where asserted, the absence of an explicit asymptotic threshold, the references, links, license and contribution statement. Complete internal review after corrections found no further issue. The unrestricted statement still needs a proof or counterexample.

Removed trailing blank lines in four files. The formulas and program syntax were unchanged. Repeated the full review and all six runs on the cleaned files with the same results.

## 26 December 2026 · Subset representation

For the open mixed pairs we sought a criterion that allows arbitrary powers on all four spokes. Instead of requiring total positivity of the underlying density, condition on two integer indices and identify the remaining polynomial as an overlap transform. Orthogonal projection under nested permutation groups controls its binomial moments. The resulting comparison uses two different overlap sizes and the earlier inequalities for edges sharing a vertex.

The [new proof](shuffle.md) records the exact finite checks and the failure of the stronger density assertion. In developing the proof the effective-power test alone did not cover all tuples at threshold five. Added a second test on the two conditional indices and exhausted all remaining branches. Independently checked 288 conditional distributions by direct subset enumeration, 414 further elementary comparisons and all 1424 latent entries in the exceptional tables by inverse binomial transformation.

After integration, repeated the full review of the target and cited inputs, the earlier pair classifications, the eight mixed rotations, absent edges, phase expansion, normalization, complement argument, nested averaging, strictness, beta ratios, integer thresholds, exhaustion, the finite decision procedure and the corner identity. Checked the new box statement with the two successive thresholds at 10 and 11. Reproduced the seven commands in the overview, including both exact certificates. Checked the file links and restricted scope. No remaining issue in the claims made here. The other mixed comparisons are still open.
