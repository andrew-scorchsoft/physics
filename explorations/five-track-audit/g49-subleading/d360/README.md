# D360 · What survives the M5 two-loop test?

**The physical charge-one square-root coefficient is still undetermined.** There is a definite cancellation one step below that question. For the leading single abelian M5 tree the complete two-pair state sum contains a nonzero polynomial. With standard graph weights it cancels exactly the degree-eight contribution of the doubled-edge triangle at fixed torus area. This holds in the local rational sewing and homogeneous subtraction specified below. It tests the formal one-loop answer of [D358](../d358/README.md) through a second worldvolume loop.

31 December 2026. Andrew Ward asked to distinguish the nonlinear physical tree from the linear test in [D359](../d359/OCTIC-REVIEW.md), and to keep the small-torus matching separate (paraphrase). OpenAI Codex and parallel OpenAI agents derived and challenged the result. This is a restricted calculation for brane-amplitude specialists. No human specialist has validated it.

## The calculation in one equation

Let V=s²+t²+u², let λ=4π³/M_pl⁴ and write the two-minus two-plus photon component of δ⁸Q as 4K in the [SWY](https://arxiv.org/pdf/2602.21281) convention. H is the sum of the oriented, labelled tree openings of the chain and doubled-edge triangle with the **quadratic** numerators specified in [TRACE](TRACE.md). At generic complex six-null cut momenta, after stripping λ³δ⁸Q,

    complete forward trace = H − 8V.

This is a statement about the **sum**. An allocation to a particular off-shell octic contact depends on the representation. The coefficient −8 is in the stated routing and numerator convention. The graph with two independent tadpoles has symmetry factor 1/8, so the polynomial contributes −V J², with J the compact scalar tadpole. The chain starts above degree eight. The two choices of triangle per channel carry ½ each. Its numerator contains (r²)², where r is the momentum through the doubled edge, and at zero external momentum both outer propagators cancel. This gives +V J². The external factor already has four powers of ordinary momentum.

| Test | What fixes the result |
|---|---|
| [Nonlinear eight-point tree](TREE.md) | An all-line soft interpolation of the 4×6 residues fixes the entire tree assuming the HSW single-soft identities. The scalar zero excludes an independent leading contact. The M5 benchmark is (143)–(144) and its following contact. Equation (145) starts the D5 theory. |
| [Independent scalar action](SCALAR.md) | A derivative-supercharge change of variables reduces the state sum to a four-top, four-bottom scalar tree divided by (2L·M)². Direct expansion of the induced metric includes the actual nonzero octic vertex. Exact polynomial division over the rationals gives the same −8V across all 28 distinct remaining denominators. |
| [Sewing and lower graphs](SEW.md) | Two generic forward recoils, 16 shrinking triplets, 144 surviving labelled double residues, the three-line sunset test, repeated lines, tadpoles and external residues. Deleting the six-contact leaves a spurious three-particle residue. |
| [Lattice and thresholds](LATTICE.md) | The two-loop Schwinger derivative is an exact boundary at this order. At nonzero transfer the angular average is log(1+t)/t. Neither the gapless sector nor an edge collapse restores the term. Separately the charge-one coefficient of J_f² is strictly positive. |
| [Cutoff challenge](CUTOFF.md) | A floor ε on every proper time leaves a charged power divergence −8N J_f/(9ε²), N=v/(4π)³. Subtracting its local subgraph and the shear-independent overall divergence leaves zero finite part. |
| [IIB limit](SCOPE.md) | Only the leading one-loop worldvolume sector has area power zero in a finite homogeneous local expansion at nonzero Fourier charge. The expansion parameter diverges in the physical limit. A bulk exchange gives a concrete noncommuting threshold limit. |

## Where the conclusion stops

The tree uses the leading uncompactified HSW amplitude before fixing KK labels. The regulator approaches its rational forward limit on a generic transverse chart. Equality to a quantum compact amplitude requires physical state factorisation, common smooth currents for coalescing poles, a supersymmetric canonical LSZ prescription, and the stated assignment of polynomial subloops and local counterterms. We have no construction of an off-shell chiral-tensor measure enforcing these conditions, or proof ruling out every evanescent or distributional contribution. The second cutoff checks the specified representative.

Even granting those conditions, the area v tends to zero at fixed T₃ in the IIB limit. Higher terms need not be small, the wrapped M2 tower becomes light and single-cycle strings retain finite tension. The [one-loop saddle](../d358/CUTOFF.md) is outside uniform derivative control. An area-independent coefficient of the formal expansion cannot be identified with the limit of the full answer. Ordinary tilt fixes a leading soft response, while the four-open invariant has additional soft powers. [SWY §5](https://arxiv.org/pdf/2602.21281) allows an independent mixed D-term. [D295](../SYMMETRY.md) and the independently merged [D361](../d361/README.md) show why leading modular data and positivity tests cannot fill the gap. None of their countermodels establishes a physical correction.

## Reproduce

Run from the repository root with Python, NumPy, SymPy, SciPy and mpmath.

```bash
set -e
cd explorations/five-track-audit/g49-subleading/d360
for f in check_*.py; do python -B "$f"; done
```

The scalar identity and the division in TRACE are algebraic. The HSW component, 16-supercharge, R and factorisation checks in the tree scripts are finite samples supplementing the conditional argument. The independent [audit](check_audit.py) tests 64 soft derivatives, 24 nonforward scalar components, 30 asymmetric forward projections and four direct KK sums. The first common-cutoff asymptotic test missed an exponentially small tail. [The corrected check](check_cutoff.py) retains that point and verifies the exact finite correction. The earlier D358 and D359 scripts were also rerun, including their intentional negative controls. No priority, empirical prediction or breakthrough is claimed.

## Smallest remaining physical calculation

Compute one independently normalised elastic helicity coefficient at **90 degrees**. First decompactify at fixed y=Im τ and generic nonzero momentum. Use the same finite hard prescription as [D356](../d356/README.md), removing reducible bulk exchange, poles and nonanalytic massless terms at a fixed scale and retaining finite cancelled-propagator contacts. Then take the local low-energy coefficient on t=u=−s/2. For charge +1 (the coefficient of exp(2πix), x=Re τ) put

    R(y) = exp(2πy) M_pl⁸ [Â_{++→++, hard}^{(8)}]₁ / (6π⁴ K s²).

The denominator follows from V=3s²/2 and the **whole** leading [SWY (3.16)](https://arxiv.org/pdf/2602.21281). R starts at one. For the CP-even neutral tensor one equivalent interference test, if the lower photon coupling is protected and no other charged threshold or reducible piece is left at this order, is

    [|Â|²]₁ / [|Â|²]₀ = (3π/4)(s²/M_pl⁴) exp(−2πy) R(y) + o(s²).

Indeed the leading zero-mode amplitude is 16π³K/M_pl⁴ by SWY (5.3) and the two conjugate cross terms give a factor of two. Use the amplitude itself if the reality or subtraction conditions are in doubt. This extracts one coefficient without an inclusive forward sum. An independent computation needs the actual UV-complete charged input, for instance the full marked string source and the hard difference of D356 in the same section. Substituting the proposed modular function in this test would be circular.

Check for a y⁻¹ᐟ² log y term first. If absent and the expansion exists, the required answer is lim √y [R(y)−1] as y→∞. A bound R(y)−1=o(y⁻¹ᐟ²) would suffice. The calculation here removes the proposed leading tensor two-loop contamination in its stated class. It supplies no such bound on the omitted physical remainder. This is the point at which to park further finite-loop extensions unless an independent matching input becomes available.
