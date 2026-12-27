# A finite correction to the black hole count

[Gravity 18 paper and checks](../../papers/gravity/gravity-18/) · [K02](../open-problems/DOMINOES.md#k02) · [What the source already did](prior-work.md) · [Results](../../RESULTS.md#r131) · 27 December 2026

One contribution to a black hole state count appears almost identical in
three different families of theories. **How close is the agreement?**
At rank four we see a clear difference. By rank 32 the difference can be
smaller than ordinary numerical precision. We derive a shared limiting
formula and an exponentially small error in rank for that contribution.

The starting point is Eghrari, Fazzi and Krawczyk,
[*Black hole entropy from the Bethe–Cardy map*](https://arxiv.org/abs/2612.35637).
They gave the leading entropy function and numerical evidence for the
finer structure. The three families are the Lie algebras of $SO(2N+1)$,
$USp(2N)$ and $SO(2N)$, called B, C and D. Rank $N$ controls the size
of the system of equations.

> **Scope.** These are AI-written proofs and calculations, checked by
> other AI readers. No specialist has reviewed them. We study one orbit
> of solutions at equal angular fugacities. Other orbits can compete or
> cancel it. The leading entropy formula is unchanged. There is no direct
> observational prediction.

A [parallel investigation](../dominoes/k02/PROOFS.md) obtained overlapping
results on the three steps. Its Theorem 2 gives a test for mixed classical
groups and an example where the bound can fail. The additional result
here is the explicit series and its exponential rank error.

## What the three questions led to

| Question | What we obtained | Main qualification |
| --- | --- | --- |
| [Q0242](../open-problems/areas/mathematical-physics.md#q0242) | [One physical orbit over the origin](origin.md) at every rank. The exact correction keeps branches on root walls from starting to contribute. | Small angular parameter, inside the specified chamber and away from its walls. |
| [Q0243](../open-problems/areas/mathematical-physics.md#q0243) | [Uniform inverse bound](inverse.md) for the four classical series of maximally supersymmetric Yang–Mills theory and for Laufer’s theory, plus a [test for further unitary quivers](quivers.md). | Fixed interior parameters and sufficiently large ranks. General matter still needs a separate inverse check. |
| [Q0244](../open-problems/areas/mathematical-physics.md#q0244) | The [bounded remainder in (B.75)](cancellation.md) follows under that inverse bound. Both source examples satisfy it. | The proof uses the actual displaced solution on a specified logarithm branch. |

The strongest extension is the [explicit common finite term](limit.md)
and its [exponential error estimate](exponential.md). In the notation of
(3.12), for the three series on either fixed sheet, we obtain

$$
\log\mathcal I_{\widehat u}\equiv
-\pi i\,\dim\mathfrak g\,\frac{\Delta_1\Delta_2\Delta_3}{\omega^2}
+\log\Gamma_Z+R_\infty(\Delta,\omega)+O(e^{-cN})
\pmod{2\pi i},\qquad c>0 .
$$

Here $\Gamma_Z$ is the multiplicity in (2.29).
[Equation (2)](limit.md) computes $R_\infty$ from the potentials alone.
The exact dimension already contains a term linear in rank. After
subtracting it and the multiplicity, no extra powers of rank or its
inverse remain in this expansion.

## A finite-rank check

We evaluated the complex remainder $R_N$ after subtracting the first
two terms above. These are the positive sheet and chemical potentials
of (3.15), at $\varepsilon=1$. The table shows real parts so that a
different branch of the logarithm cannot account for the gap.

| Rank | B | C | D |
| ---: | ---: | ---: | ---: |
| 4 | −1.05210549226 | −1.05210549226 | −1.21784531168 |
| 8 | −1.05480964031 | −1.05480964031 | −1.05629725177 |
| 16 | −1.05480970722 | −1.05480970722 | −1.05480971663 |
| 32 | −1.05480970722 | −1.05480970722 | −1.05480970722 |
| Limit from the series | −1.05480970722 | −1.05480970722 | −1.05480970722 |

Section 3.1.4 describes agreement across ranks and series in a numerical
comparison. Our calculation supports a common limit. A literal reading
as exact equality at finite rank does not fit these values. This is
consistent with the bound proposed in (B.75). We have not compared the
authors' raw numerical files. At the ranks used in their Figure 4b, our
[direct check](../../papers/gravity/gravity-18/check_figure.py) gives a
magnitude of 1.13790486 for B3 and 1.16179937 for B200, C200 and D200
at the same inputs. See [C22](../../CLAIMS.md#c22).

## Reproduce the checks

From the repository root with Python 3, NumPy and mpmath installed, run

~~~sh
cd explorations/bethe-cardy
export OPENBLAS_NUM_THREADS=1
python check_direct.py
python check_orbit.py
python check_modular.py
python check_matter.py
python check_precision.py
~~~

| Script | Independent check | Observed here |
| --- | --- | --- |
| [check_direct.py](check_direct.py) | Original theta derivatives, finite differences, root normalisation and the small-parameter displacement. | 96 inverse tests through rank 400. At $\varepsilon=1.82$ the predicted common maximum row norms approach 1.83435 and 1.82165 on the two sheets. |
| [check_orbit.py](check_orbit.py) | Original elliptic products and a coroot basis. Track the solution as the parameter changes and test the shifted ratios. | 48 cases across both sheets, B, C, D and ranks 4, 8, 16, 32. |
| [check_modular.py](check_modular.py) | Solve the zero logarithm branch independently and compare the rearranged expression against the original products. Also evaluate the limiting series. | Largest absolute difference between the two finite-rank calculations below $2\times10^{-12}$. All rank-32 cases within $2\times10^{-9}$ of the limit. |
| [check_matter.py](check_matter.py) | Further parameters, including Laufer and a unitary example with two-index matter. Factors out the orbit count. | 60 cases. Largest discrepancy in the rearrangement below $6\times10^{-13}$. |
| [check_precision.py](check_precision.py) | Track from $\varepsilon=0.2$ and evaluate the original product ratios and derivatives at rank four with 54 and 70 decimal digits. | B minus D gives $0.165739819421096+0.073078837843841i$. The two precision runs agree within $10^{-40}$. |

The computations are numerical checks. They do not certify the infinite
sums or establish uniqueness. The proofs give those arguments separately.

## What could have gone wrong

- **Counting only the linearised targets.** A branch on a wall could
  move off it. The strip argument checks the exact inverse and every
  branch integer.
- **Relying on eigenvalues.** The earlier [screening calculation](../open-problems/dominoes-check/REPORT.md)
  was encouraging. The paper needs the maximum row norm. We bounded
  the projections in that norm and checked the result from the original
  products. Separate calculations recovered the two-node determinant.
- **Ignoring the motion of close neighbours.** The relative displacement
  of a pair needs its own estimate. A diagonal term in the Jacobian then
  cancels a corresponding term in the vector product. Two derivations
  gave the same limit. Another reader checked the stronger exponential
  estimate, including the endpoints and the change to complex variables.
- **Tracking a different solution.** At small rank a single Newton run
  with principal logarithms can change branch. We used continuation
  and compared against the unwrapped modular equations. Increasing the
  Fourier cutoff from 96 to 192 removed a small truncation error in B
  at rank four. The arbitrary-precision check also caught and corrected
  a factor of ten in its initial transcription of the flavour inputs.
  It now checks them against the published decimals.

A [separate continuation](../../papers/gravity/gravity-18/check_wall.py)
also explains a failure at a nearby test point. For D6 the original
theta products continue past a chiral chamber boundary near
$\varepsilon=1.7741043$ on the positive sheet. The original Fourier
expansion then loses its convergence guarantee. Increasing the mode
cutoff alone cannot fix that problem.

## What remains open

1. Is there a proof of dominance over the other orbits in any additional
   region, including the effects of continuous families?
2. Can the exceptional points of the mixed-group test occur in an
   interacting theory with a known gravity dual?
3. [Do B and C agree exactly at the same finite rank?](../../DIRECTIONS.md#d47)
   Their agreement in these tests persists even where D separates.
   The exponential estimate alone cannot decide this.
