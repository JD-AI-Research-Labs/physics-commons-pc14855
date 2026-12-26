# Positive correlation for shifted bond powers on the four-rim wheel

We propose a partial proof of [Physics Commons PC-14855](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14855). The vertices are the hub $0$ and the rim $1234$ in cyclic order. For independent uniform unit vectors in three dimensions put $u_{ij}=(1+\sigma_i\cdot\sigma_j)/2$. For nonnegative integer edge powers let $U(a)$ be the expectation of $\prod_e u_e^{a_e}$. Write $\delta_e$ for one unit of power on edge $e$.

We prove **20 of the 28 pairs** of local inequalities
$$
 U(a+\delta_e+\delta_f)U(a)\ge U(a+\delta_e)U(a+\delta_f)
$$
at **every** $a$. The other six powers are unrestricted. A local inequality is equivalent to nonnegative covariance of the two indicated bonds in the probability law weighted by all eight powers.

| Two edges | Number | Result in three dimensions | Argument |
|---|---:|---|---|
| Two spokes | 6 | All powers | [Sign and latitude comparison](spokes.md) |
| One spoke and an incident rim edge | 8 | All powers | [Parallel paths](theta.md) |
| Adjacent rim edges | 4 | All powers | [Parallel paths](theta.md) or [trace argument](rim.md) |
| Opposite rim edges | 2 | All powers | [Trace argument](rim.md) |
| One spoke and a nonincident rim edge | 8 | New explicit thresholds, open in general | [Exact certificates](mixed.md), [large powers](high.md), [one large spoke](cubic.md), [subset argument](shuffle.md) |

For any two exponent vectors $a,b$ the desired inequality
$$
                 U(a\vee b)U(a\wedge b)\ge U(a)U(b)
$$
therefore holds whenever every edge with $a_e>b_e$ and every edge with $a_f<b_f$ form one of the covered pairs. Indeed the moments are strictly positive. Add the positive differences in the same order starting at $a\wedge b$ and at $b$. Each difference of log moments on the second path is at least the corresponding one on the first by the local comparisons. The same proof explains why all 28 pairs would give the full conjecture. When an edge is absent from both vectors the whole comparison follows separately from the known minor-exclusion result.

**Four domains with the full lattice inequality.** The proof for the other eight pairs gives the inequality for all $a,b$ in the following domains.

1. The integer box $\{0,\ldots,6\}^8$.
2. Allow any nonnegative integer powers at **two adjacent spokes**, say $01,02$. Hold the other two spokes fixed at integers between 0 and 5, and vary all rim powers from 0 to 5.
3. For any fixed finite $K>1$, take the integer box $[N,KN]^8$ for all sufficiently large $N$ depending on $K$.
4. All spoke powers arbitrary, with the rim powers ranging in a box whose two upper endpoints at each rim vertex sum to at most 5. More generally the box criterion below allows large rim powers as well.

The third domain follows from [the large-power theorem](high.md) by restricting all sides to the indicated box. For the first domain, apply family 1 of [the mixed proof](mixed.md) to each remaining square. In the second, the varying spoke in any such square is opposite a fixed spoke. Family 2 allows both its neighboring spokes to have arbitrary powers. The rim powers outside the square are bounded by 5. In the first two domains, if any background power is zero, apply the minor-exclusion theorem to the wheel with that edge deleted. The two fixed spokes in the second domain matter. Varying one could require a comparison with an unbounded opposite power.

## A new box criterion

Fix any nonnegative integer lower and upper bounds on all eight powers. At a rim vertex $v$ let $a_0$ be the lower bound for spoke $0v$. Let $H$ be the smaller of two numbers, the sum of the upper bounds on the **two incident rim edges**, and the sum of the upper bounds on the **other three spokes**. It is enough that at each rim vertex
$$
     a_0\ge H-5 \quad\text{or}\quad (H\ge 11\ \text{and}\ a_0\ge H-6).
$$
Indeed in each mixed elementary square involving $0v$ the number $M$ in the [subset proof, §6](shuffle.md) is at most $H$. Its required lower bound on the exponent of $0v$ is nondecreasing in $M$, including the transition from 10 to 11. If any of the six background powers is zero use the minor-exclusion result instead. All elementary squares in the box are therefore covered. The same test applies to the smallest box containing just the two vectors in a given comparison. This yields domain 4 by allowing the spoke upper bounds to grow without restriction.

For a concrete example the powers on the four rim edges may range independently from zero to $2,3,2,3$ in cyclic order. All four spokes may then vary independently over all nonnegative integers.

## Scope and proof routes

[Tejasvi Singh Tomar, version 2, Theorem 5.3 and §5.11](https://hexagonmath.org/pdf/2611.01234v2#page=19) gives the shifted moment theorem without a four-rim wheel minor. Proposition 5.44 identifies an obstruction to proving the wheel result by total positivity of certain two-edge densities. The comparisons here include the opposite-spoke and adjacent-rim arrangements at arbitrary backgrounds. Ordinary exponential interactions and shifted powers are different questions.

* For spokes, expand the angular modes. The conditional sign interactions at fixed absolute latitudes are ferromagnetic. Summing signs and ordering the current magnitudes in reverse leads to positive association. The [first proof](spokes.md) works over any base in which every edge belongs to at most one simple cycle. It includes a strictness criterion. The [dimension extension](dimension.md) gives the spoke comparison in every dimension $N\ge3$.
* For comparisons at a rim vertex, changing the choice of pole leaves three parallel paths. Their currents obey a joint constraint. The [second proof](theta.md) reduces the comparison to at most two current magnitudes at a time. This part uses dimension three.
* For two rim edges, a harmonic basis handles a fixed azimuthal frequency. To sum the frequencies we pass a quadratic operator around a cyclic trace in a separate monomial basis. The [result](rim.md) holds on wheels of all lengths and [in every dimension at least three](rim-dimension.md). Ordering individual harmonic labels by likelihood ratio would be too strong, as shown by [a counterexample](rim-log.md).
* For the disjoint spoke and rim pair $01,23$, [mixed.md](mixed.md) proves strict comparison for both powers ranging over all nonnegative reals if the six background powers are integers from 1 to 6. Alternatively, the powers on $02,04$ may also range over all nonnegative reals if the other four background powers are integers from 1 to 5. Integrating out spins gives a polynomial after separate normalizations. Exact signs of its coefficient minors suffice.
* For the same comparison $01,23$, [the large-power theorem](high.md) allows arbitrary nonnegative real powers on $01,23,02,04$ whenever the **four others** $12,34,41,03$ are sufficiently large and their ratio of largest to smallest is bounded by a fixed constant. They can be real as well. This follows from a [uniform Laplace expansion](compact.md). Its leading mixed derivative is a square which can vanish. The proof uses the next term on the zero set and [exact cancellation at a corner](corner.md).
* Alternatively fix **any** positive integers on $12,34,41,03$. The [cubic calculation](cubic.md) proves the same strict comparison for arbitrary nonnegative real powers on $01,23$ if at least one of the powers on $02,04$ is sufficiently large, with threshold depending only on the four fixed integers. The other neighboring spoke power may be any nonnegative real. Both asymptotic thresholds are existential.
* The [subset proof](shuffle.md) treats the eight mixed pairs using the overlap of two random subsets. Besides the box criterion it gives strict comparisons for $01,23$ when the powers on $02,04$ dominate those on $12,41$ respectively and the six background powers are positive integers. It gives a finite decision procedure when the powers on $12,34,41,03$ are fixed positive integers. A family with negative mixed log derivative at a corner shows why a stronger assertion about the two-edge density would fail.

## Verification

This is a written problem with expert review. In the repository root run

~~~sh
python3.11 -IB -W error verify.py
python3.11 -IB -W error check.py
python3.11 -IB -W error dimension-check.py
python3.11 -IB -W error -u mixed.py
python3.11 -IB -W error corner_check.py
python3.11 -IB -W error high-check.py
python3.11 -IB -W error shuffle_check.py
~~~

The [main log](log.md), [rim log](rim-log.md) and [mixed certificate](mixed.md) describe the checks, conventions and expected output. The programs use the Python standard library. In the first program the spoke array begins at vertex 1 and the edge array at $12$. In the two rim programs the spoke entry paired with an edge is at the **end** of the edge, so rotate the spoke array one place left for that same edge order. The fourth program is part of the proof of the two families in [mixed.md](mixed.md). The seventh program supplies the finite exhaustion and rational checks in [the subset proof](shuffle.md). The other programs are diagnostics. The general mixed case remains open.

Jacob Damböck initiated the project and authorized autonomous research. OpenAI Codex (GPT-6) and collaborating agents selected the problem, derived and checked the arguments and prepared the materials. See [licensing](LICENSE.md).
