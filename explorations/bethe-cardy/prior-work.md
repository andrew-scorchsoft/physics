# K02 · What the sources already establish

Search on 27 December 2026. [Back to the investigation](README.md).

## The three targets

Eghrari, Fazzi and Krawczyk, [*Black hole entropy from the Bethe–Cardy map*](https://arxiv.org/abs/2612.35637v1),
obtain the leading large-rank entropy function of a particular contribution.
Identifying it with the full index requires dominance. The authors discuss
the limits of that identification in §3.1.4 and §4.

| Question | What to check in the paper | What is left |
| --- | --- | --- |
| Q0242 · Uniqueness | §3.1.4 and Appendix D.3.3, Table 7. The isolated classes followed to the origin in the Cardy limit give one physical orbit in each tested algebra. Some continuations were incomplete. | At fixed rank, control **all** branches approaching the origin, including potential splittings at walls. A unique zero on a chosen logarithm branch, as in Appendix B.1.5, leaves other branches to check. |
| Q0243 · Inverse bound | Equations (B.32)–(B.39) in §B.1.5. Proposition B.1(i) already handles sufficiently small $\varepsilon$ uniformly in rank. | Assumption (A) in part (ii) asks for a bound on $\lVert F'(0)^{-1}\rVert_{\infty\to\infty}$ at fixed parameters for **all sufficiently large ranks**. It concerns the basic configuration. The numerical check uses (3.15) on both sheets for $B,C,D$ super Yang–Mills. |
| Q0244 · Cancellation | §§B.2.3–B.2.7, especially (B.58), (B.65), (B.67) and (B.75). The polynomial matter calculation is already available. | Control the vector and Jacobian factors on the **displaced** solution. Cancelling $N\log N$ alone would still leave a stronger conjecture in (B.75), which allows no extra linear term and requires a remainder bounded in rank and nonperturbative in $\varepsilon$. |

For the counting problem, Appendix A.2, (A.11)–(A.12), specifies the
symmetries and requires a nonzero integrand. For the analytic estimates,
(B.10) and (B.14) give the exact convergent remainder and the affine part
between walls. Equations (B.16)–(B.18) specify the region and sign. Neither
an estimate at fixed rank as $\varepsilon\to0$ nor one at fixed interior
potentials as rank grows automatically controls a simultaneous limit.

The authors call $\log\Gamma_Z$ the finite term in the Cardy limit.
Equation (2.29) counts the elements of the centre of the simply connected
cover that act trivially on the matter. For adjoint matter $\Gamma_Z$ is $2$ for
$B,C$ and $4$ for $D$. Our [large-rank formula](limit.md) concerns
what remains in (3.12) **after** subtracting this term and the term
proportional to the exact dimension. In §4 the authors report numerical
evidence for a common remainder and suggest that a closed form exists.
Appendix B.3 lists the inverse bound, the vector and Jacobian calculation
and dominance as separate questions.

For the matter factors, (B.50) and footnote 37 use the original
$\tilde y$ of (B.6) on both sheets. Both terms proportional to $t$ in
the square brackets have a minus sign. The source writes (B.50) for
real $t$. On the [displaced solution](cancellation.md) the same series
converges in a narrow complex strip by the strict interior inequalities,
so the identity continues there.

## Closest calculations

- [Fazzi and Krawczyk, 2608.18209](https://arxiv.org/abs/2608.18209),
  §§2.3, 5 and 7, analyse rank two and the Cardy map. They distinguish
  Weyl-fixed solutions from those annihilated by a root. Some Weyl-fixed
  solutions contribute, so discarding every such solution would be unsafe.
- [Eghrari, Fazzi and Krawczyk, 2612.11902](https://arxiv.org/abs/2612.11902),
  §§2.2 and 4.2, classify low-rank examples by polynomial methods. Their
  results include continuous families in types $A,D$. Uniqueness above
  one saddle would leave the global classification open.
- [Mamroud, 2212.11925v4](https://arxiv.org/abs/2212.11925v4), Appendix B.2,
  (B.21)–(B.22), and §3, (3.8)–(3.11), diagonalises the $SU(N)$
  Hong–Liu Jacobian by a discrete Fourier transform. The scalar factors
  involving three fugacities already occur there. The question for $B,C,D$
  is how their different grids and roots affect the actual inverse norm.
- [González Lezcano et al., 2007.12604v5](https://arxiv.org/abs/2007.12604v5),
  §§4.1–4.2, study subleading terms for $SU(N)$ and equal-rank quivers.
  Just below (4.38) they take $u^{ab}_{ij}=\tau(i_a-j_b)/N$.
  The $N\log N$ terms in (4.44) and (4.50) cancel. Equation (4.51)
  leaves an $O(N^0)$ remainder at large rank. The exponential error
  in (4.52) concerns the subsequent Cardy limit.
- [Amariti, Fazzi and Segati, 2012.15208](https://arxiv.org/abs/2012.15208),
  §§3–4, obtain symplectic and orthogonal Cardy asymptotics by matrix
  integrals. [Their generalisation, 2103.15853](https://arxiv.org/abs/2103.15853),
  §3, gives the expected anomaly and logarithmic terms. A check on one
  Bethe orbit needs a separate argument.

## Standard ingredients

The affine Weyl alcove count and the sine product at level zero are
established mathematics. [Quella, math-ph/0111020](https://arxiv.org/abs/math-ph/0111020),
between (1) and (3), describes integrable weights, coroot translations
and the Kac–Peterson matrix with its lattice factor.
[Coquereaux, 1003.2589](https://arxiv.org/abs/1003.2589), Theorem 1,
relates its vacuum entry to the Weyl denominator.
[Khudaverdian and Mkrtchyan, 1602.00337](https://arxiv.org/abs/1602.00337),
§2.1, (11)–(12) and Remark 1, explain why that entry equals one at
level zero. Applying these identities to a finite-parameter Bethe
solution requires control of the correction to the limiting expression.

There is also a precedent for replacing sums over Bethe roots by
integrals using the function that assigns each root its position on a
uniform grid. [Izergin, Kitanine, Maillet and Terras, solv-int/9812021](https://arxiv.org/abs/solv-int/9812021),
Proposition 3.1 and Appendix B, do this for the massive XXZ spin chain.
For smooth periodic functions their error is smaller than every inverse
power of the chain length. Our [exponential estimate](exponential.md)
uses analyticity in a strip of fixed width and a cancellation between
the diagonal of the Jacobian and the sine product on the reflected grid.

## What the finite-rank comparisons show

In §3.1.4, Figure 4a of [the source](https://arxiv.org/abs/2612.35637v1)
shows $(\log|\mathcal I_{\widehat u}|-\log\Gamma_Z)/\dim\mathfrak g$.
Figure 4b plots the absolute value of the remainder for
$B_3,B_{200},C_{200},D_{200}$.
Our [rank-four comparison](README.md#a-finite-rank-check) uses the
potentials of (3.15) and finds different real parts for $B_4$ and $D_4$.
That difference is compatible with (B.75) and a common large-rank limit.

For $B$ and $C$ the evidence goes beyond the rank-two isomorphism of
Appendix D.2.3. In §4.2 under *S-duality*,
[Eghrari, Fazzi and Krawczyk](https://arxiv.org/abs/2612.11902)
report matching contributions of individual physical solutions at
ranks three and four. Of the 46 solutions of $B_3$, 45 match a single
solution of $C_3$ and one matches a pair. Of the 151 solutions of
$B_4$, 142 match a single solution of $C_4$ and nine match pairs.
In each pair the two contributions on the $C$ side add up to the one
on the $B$ side.

[Amariti and Zanetti, 2307.08391](https://arxiv.org/abs/2307.08391),
§4 and Appendix D, match finite-rank Cardy saddle contributions using
Chern–Simons partition functions. [Huang, Ren and Wang, 2611.34487](https://arxiv.org/abs/2611.34487),
§3, prove equality of the flavoured Schur indices at every rank.
These results leave open [whether the two displaced orbits agree](../../DIRECTIONS.md#d47)
at every rank for fixed interior potentials.

## Search limits

We searched the web and arXiv full text using the source title, identifier,
authors and combinations of Bethe–Cardy, origin, orthosymplectic, $SO$,
$USp$, unequal ranks, inverse Jacobian, Fredholm, Fourier, logarithmic
corrections, Verlinde and Kac–Peterson. We followed relevant references
in the paper and looked for citing work by title and identifier. Searches
restricted to GitHub, Zenodo and INSPIRE returned no matching follow-up
proof. The source was only days old. Indexing delays and the lack of a
complete citation list limit this check. We found no earlier resolution
of the three targets in this search. This is no claim of priority.

## Follow-up search after the calculation

On 27 December 2026 we repeated the searches with the actual results,
including nonperturbative corrections, all orders in inverse rank,
orthogonal and symplectic indices, deformed grids, one-loop exactness,
Weyl denominators, quiver path counts and Laufer's determinant. We also
searched for S-duality of individual Bethe contributions, giant graviton
expansions and finite-size corrections in the XXZ chain. We checked recent
arXiv results, full-text matches and indexed web, GitHub and Zenodo results.

- [Mamroud](https://arxiv.org/abs/2212.11925v4) already gives the
  order-one term with exponentially small rank corrections for the
  unitary basic solution. [Colombo and Turetta, 2612.21856](https://arxiv.org/abs/2612.21856),
  §2.3 and Appendix B, extend the perturbative calculation to further
  $SU(N)$ Hong–Liu solutions. The $B,C,D$ calculation must also account
  for the displacement of the holonomies. We draw no conclusion about loops in
  the gravity theory.
- [Choi, Kim and Song, 2309.07614v3](https://arxiv.org/abs/2309.07614v3),
  pp. 29–30, conjecture cancellations at subleading orders for a
  parallelogram saddle of the matrix integral. They identify the error
  in replacing sums by integrals and the fluctuation determinant as
  outstanding issues. Our estimate concerns one Bethe orbit.
- [Fujiwara et al., 2310.03332v3](https://arxiv.org/abs/2310.03332v3),
  §3.3, study finite-rank corrections to the full orthogonal and
  symplectic indices through sums over giant graviton wrapping numbers.
  That expansion does not isolate the contribution in (3.12).
- The adjacency matrices and Hilbert series in the
  [quiver extension](quivers.md) are known. The extra step is relating
  invertibility of these blocks to a uniform bound for the derivative
  on different finite grids.

We found no earlier example of the displaced B, C and D calculation
with this error estimate in the sources checked. The source and its
authors deserve credit for the proposed form and the numerical evidence.
