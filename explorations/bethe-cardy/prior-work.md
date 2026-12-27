# K02 · What the sources already establish

Search on 27 December 2026. [Back to the investigation](README.md).

## The three targets

Eghrari, Fazzi and Krawczyk, [*Black hole entropy from the Bethe–Cardy map*](https://arxiv.org/abs/2612.35637),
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

## Closest calculations

- [Fazzi and Krawczyk, 2608.18209](https://arxiv.org/abs/2608.18209),
  §§2.3, 5 and 7, analyse rank two and the Cardy map. They distinguish
  Weyl-fixed solutions from those annihilated by a root. Some Weyl-fixed
  solutions contribute, so discarding every such solution would be unsafe.
- [Eghrari, Fazzi and Krawczyk, 2612.11902](https://arxiv.org/abs/2612.11902),
  §§2.2 and 4.2, classify low-rank examples by polynomial methods. Their
  results include continuous families in types $A,D$. Uniqueness above
  one saddle would leave the global classification open.
- [Mamroud, 2212.11925](https://arxiv.org/abs/2212.11925), Appendix B.2,
  (B.21)–(B.22), and §3, (3.8)–(3.11), diagonalises the $SU(N)$
  Hong–Liu Jacobian by a discrete Fourier transform. The scalar factors
  involving three fugacities already occur there. The question for $B,C,D$
  is how their different grids and roots affect the actual inverse norm.
- [González Lezcano et al., 2007.12604](https://arxiv.org/abs/2007.12604),
  §§4.1–4.2, study subleading terms for $SU(N)$ and quivers with
  equal spacing on each node. Equation (119) and the configuration
  immediately below it show which quiver ansatz they use.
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
Weyl denominators, quiver path counts and Laufer's determinant. We
checked recent arXiv results, full-text matches and indexed web, GitHub
and Zenodo results. Some useful distinctions emerged.

- [Mamroud](https://arxiv.org/abs/2212.11925) already gives the finite
  term and absence of further inverse powers for unitary contributions.
  Here the displacement for B, C and D is essential. We have no
  independent argument about loops on the gravity side.
- [Choi et al.](https://arxiv.org/abs/2309.07614) treat a leading
  large-rank saddle including tensor matter. That comparison alone
  does not establish the finite term of the displaced Bethe orbit.
- The adjacency matrices and Hilbert series in the
  [quiver extension](quivers.md) are known. The extra step is relating
  invertibility of these blocks to a uniform bound for the derivative
  on different finite grids.
- For the finite-rank question, §3.1.4 and Figure 4 of
  [the source](https://arxiv.org/abs/2612.35637) discuss numerical
  agreement. Appendix D.2.3 discusses the rank-two dual pair. We
  searched for S-duality of individual B and C contributions, including
  the low-rank works above. Equality of full indices would leave open
  equality of a designated term on a specified branch.

We found no earlier example of the displaced B, C and D calculation
with this error estimate in the sources checked. The source and its
authors deserve credit for the proposed form and the numerical evidence.
