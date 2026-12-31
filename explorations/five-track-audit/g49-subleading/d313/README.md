# D313 · Can protected amplitudes determine the D3 instanton correction?

31 December 2026. Andrew Ward requested an independent test of the D312 proposal. OpenAI Codex performed the work and parallel AI reviews, including a blind comparison from primary sources. No human specialist review. Started from [#162](https://github.com/andrew-scorchsoft/physics/pull/162), including [D295](../README.md), [D309](../d309/README.md), [D310](../d310/README.md), [D311](../d311/README.md) and [D312](../d312/README.md).

**Decision • partial.** The physical coefficient of the relative square root of the string coupling remains unresolved. We can now replace the proposed identification of the full classical minimum by a test on three pole residues with the two branes held apart. We can also arrange the two protected measurements so a common unknown scalar contact cancels. Neither step licenses identifying two different regulated amplitudes without matching them. A direct finite-momentum disk calculation passed a quantitative check from both protected sectors. This merits further calculation before approaching specialists.

## Exact target and conditional theorem

Let g=1/Im τ, the dimensionless g_B of [Scheinpflug, Wang and Yin v1](https://arxiv.org/pdf/2602.21281v1) (A.35). Their string coupling labelled g_s is dimensionful. Divide the local, charge-one, eight-derivative four-photon coefficient by the leading expression in (3.16), including its exponential. Call the coefficient of √g in this ratio c₁/₂. Keep the nonlocal part separate.

In D309 variables the leading measure is exp(−r²+z)d³W, r=|W|, z=J·W. Use the **unnormalised** moments of (J²)ⁿ. For the relative insertion √g times

    A r + B r³ + C r z + D z/r + E r J² + F/r

write yₙ for the relative coefficient divided by mₙ=Γ(n+2)/Γ(n+3/2). Angular integration followed by the gamma recurrence gives

    (n+1)yₙ = p₀+n p₁+n²p₂,
    p₀=A+2B+F,   p₁=A+3B+2C+2D+2E,   p₂=B+2C+4E.

**PROVED within this class.** Let L=p₀−p₁+p₂=F−2D+2E. Then

    3y₂ = L + 3(2y₁−y₀).

The protected data plus the cylinder test give the following implication.

| Physical input required in the same prescription | Equation if matched exactly |
|---|---|
| Four-derivative R² measures the source-free moment | p₀=0 |
| Six-derivative D²RF² measures the two-source moment | p₀+p₁+p₂=0 |
| The integrated mixed quadratic action reproduces the separated flux and spin poles, with canonical neutral measure | p₀−p₁+p₂=0 |

The determinant of the three rows is 2. **If** these transfers hold and exhaust the coefficient, all three invariants and c₁/₂ vanish. The independent classical BPS check would instead give p₂=0 and can replace the third row. The cylinder is useful precisely because it does not need a construction of the deformed bound-state saddle.

More generally let eₙ be the actual relative coefficient in units of mₙ minus yₙ. Using the two protected zeros gives

    c₁/₂ = 16/(5√π) [ L/3 + e₂−2e₁+e₀ ] .

Only the second difference of the discrepancies matters. In particular a common error per additional scalar disk, proportional to r, cancels for an affine number of spectators. This weaker condition does not fix each p separately. See [the transfer calculation](TRANSFER.md).

**FALSE inference.** Even matching both protected minimal coefficients and the higher slopes below does not suffice by itself. The reduced insertion z(r/2−1/r) preserves these data, gives (p₀,p₁,p₂)=(0,−1,1) and shifts the four-photon coefficient by 32/(15√π). It fails the third test. This is a counterexample to an inference, not a physical string deformation.

## What the calculations establish

1. **Known protected information.** [Green and Gutperle §7](https://arxiv.org/pdf/hep-th/0002011) evaluate the minimal two-graviton sector. [Lin, Shao, Wang and Yin §§3.2–3.3](https://arxiv.org/pdf/1503.02077) give the protected couplings. The nonzero Fourier modes in their Z₁ convention have no half-power. Even a decaying homogeneous solution of the fixed-mode Laplace equation cannot supply it. The neutral logarithm is separate. This says nothing directly about the unprotected four-photon coefficient.
2. **Projected measurement.** Use eight bulk dilatinos at each source multiplicity. Their wavefunctions consume four powers of momenta. The eight exact Grassmann integrations can be saturated with one per disk. The [component proof and grading](R2.md) count possible joined disks, including a nominally cheaper pair. This binds an unknown mixed dilatino normalisation to a common density without setting any ghost Jacobian to zero. The [independent Ward review](WARD-REVIEW.md) identifies precisely the additional chiral soft-limit input.
3. **Nonzero check at higher derivative order.** The [mixed amplitude](RF2.md) reproduces the leading ratio πgQ²/4 to the elementary vertex after stripping the exponential, Q=α′k_perp². The two higher protected comparisons require the same complex scalar source slope 1/(8π) multiplying g(bar w w)Q. A [direct NSNS angular disk](SCALAR.md) gives that number in the stated cell and displacement normalisation. The [blind calculation](BLIND.md) also recovers the sign and magnitude of the joined-photon contribution. The slope is distinct from the constant at issue. The real NSNS test does not separately compute the RR mixed disk.
4. **Quadratic-sector test.** The [separated cylinder](BV.md) selects the three subleading singularities at J², Jλ² and λ⁴. In the analytic split their deviations enter L with weights −2, 8, −20 in √a units. A [second derivation](SPIN-REVIEW.md) checks the gluing block, relative quartic normalisation and the distribution at coincidence. A radial gauge or Goldstino factor in A cancels in L. A residual h=χ² factor does not. The extended BV counterexample to naïve off-shell closure survives.
5. **Tree test.** The [physical component analysis](TREE.md) and [independent four-fermion proof](TREE-REVIEW.md) rule out an independent local degree-two four-point vertex with two mixed hypers and two physical D5/D9 gauge legs after lower factorisations are fixed. This extends the one-D9/four-hyper check. The lower mixed cubic carries the known factor 4^(−α′q²) in ordinary NN normal ordering. The tree test supplies no off-shell measure equivalence.
6. **Limits.** [The joint separation estimate](UNIFORM.md) bounds a class of nonpolynomial remainders by O(g). A moving contribution invisible in either endpoint expansion can scale as √g if the bound fails. No such physical contribution has been established. [Additional checks](CHECKS.md) include arbitrary-volume BPS parity, the fixed-angle ordinary term, a second numerical method through J¹⁰, the first massive threshold and the modular ambiguity.

## Reproduction

From the repository root with Python 3, SymPy, mpmath, NumPy and SciPy installed, run

```sh
set -e
cd explorations/five-track-audit/g49-subleading
for test in d313/check_*.py; do python "$test"; done
```

All eight scripts passed. We also ran the 28 predecessor scripts matching check.py and d309–d312/check*.py. Some predecessor programs print finite fixtures, so success means they ran to completion. This does not convert a fixture into a proof. The independent reviews challenge the physical hypotheses as well as the arithmetic. [Search and prior work](SEARCH.md) documents the literature coverage. There is no independently observable prediction at this stage.

## What remains open

**None of p₀, p₁, p₂ is separately proved zero in the complete physical scheme.** In particular we did not compute the full cyclic ghost and auxiliary sum, prove the eight-dilatino soft comparison with the same massless subtraction, or obtain a uniform bound for the actual string-field cycle. The one-residual-density assumption has not been substituted. The ordinary g coefficient is consequently not claimed. The +g j⁴/(192π) stationary shift and the vanishing quadratic massive source-only term are sector checks. The [leading all-charge calculation and its contour issue](../../g49-physical-action/d307/README.md) are unchanged.

The next calculation should compare the normal Hessian with gluing variations and with actual soft photon vertices at h>0, in a single cyclic projection, then evaluate the weighted residues and the scalar spectator discrepancy of [TRANSFER §3](TRANSFER.md). A surviving second difference or singular subtraction would be evidence against the calibration. A vanishing sum with the missing uniform estimates would decide this order. Neither would determine the full modular coupling.
