# D379 · Can the D3 instanton have a square-root correction?

**Conditional answer: zero.** In a local D3/IIB low-energy theory with a common dynamical axiodilaton background, the nonzero Fourier modes of the connected four-photon D⁴F⁴ coefficient are harmonic. This eliminates the relative √g_B term in the full charge-one [SWY v1](https://arxiv.org/pdf/2602.21281v1) (3.16), independently of inversion symmetry. **A direct string calculation of the common-background identity remains open.** A counterexample shows why sewing separately at each vacuum cannot establish it.

31 December 2026 · Andrew Ward asked for a physical decision, for challenges to a putative zero including the order of limits, and for the strongest defensible duality test (paraphrase). Derivations and independent adversarial calculations by OpenAI Codex. No specialist review. No direct laboratory prediction.

## Observable and hypotheses

Write τ=x+iy, y=1/g_B, Q₁=exp(2πiτ) and Δ=4y²∂τ∂barτ. Take the coefficient F of M⁻⁸ K Σs² with SWY's K and fixed Einstein scale M²=√y/α′. Include reducible bulk exchange. Subtract massless logarithms at fixed M and retain all analytic quotients, even when a numerator cancels a propagator. Use the complete supersymmetric amplitude in a common external frame. Write

    F₁ = 4π⁴ Q₁ (1 + c_half / √y + …).

The nonzero-mode result uses the following inputs, detailed in [COMPARISON §§1–4](COMPARISON.md).

* Ordinary local matching and massless factorisation on a single infinite flat D3 in noncompact IIB. Use the standard leading supersymmetric DBI/WZ and bulk actions, preserved on-shell charges, abelian charge conjugation, nonnegative derivative excess and no extra singular support on the parallel slice.
* Translation covariance of the entire brane experiment, including the integrated instanton centre, and a smooth local background functional whose dynamical scalar waves change the same vacuum. Include the response of the gauge quotient, regulator and external states when changing variables.
* Take the homogeneous low-energy coefficient at fixed y first. Use the axion shift frame to take Fourier components. Require moderate cusp growth to select the decaying solution.

## Why a transverse scalar helps

[SWY §5 following (5.8)](https://arxiv.org/pdf/2602.21281v1) point out an allowed local D-term. The preserved charges do allow it. The extra question is whether a deformation with that projection can obey the broken **translation** identity with the four-open coefficient held fixed.

1. At one vacuum subtract the whole disk-order six-point amplitude multiplied by the ratio of the selected four-open coefficient to its disk value. **Hold that number fixed during both soft insertions.** All integrated massless graphs at this degree have neutral leading vertices, so the nonzero-frequency continuum vanishes before any soft or collinear limit. External conversion on the nonzero null normal cone has exactly two spectators. The surviving tree residues on the selected 4/0 slice cancel, including the reversed grades in the one-bulk five-point factors. [BOUNDARY](BOUNDARY.md) treats the complex divisors, rank drops and intersections. This leaves a polynomial difference.
2. [D375 FLAG](../d375/FLAG.md) leaves exactly one symmetric polynomial at active degree twelve and momentum degree eight. A soft brane displacement X with two bulk scalars tests it with value **681984** in that basis. Choose the displacement perpendicular to both hard normal momenta. Translating the plane gives zero by [Lin, Shao, Wang and Yin (2.47)](https://arxiv.org/pdf/1503.02077). No soft cubic residue on the scalar component can compensate the nonzero test. Hence the whole projected difference vanishes. [DISPLACEMENT](DISPLACEMENT.md) gives two evaluations and [PRIOR](PRIOR.md) checks the scope of the soft theorem.
3. In [D375's units](../d375/SOURCE-TEST.md), the two independent fermion rows are (75/296, 765/592) X, the projected current is J=−15 X and the mixed scalar row is T=(31/222) X. The disk multiple has no Q₁√y. Both enhanced rows of the full physical output therefore vanish. This computes the net projection without determining each term in a nonlinear broken-supercharge transformation.
4. Soften the bulk wave U=2y∂barτ first at generic nonzero momentum of V=2y∂τ. The Maxwell/WZ attachments cancel the photon normalisation terms. Trace reversal and conservation of the complete metric current suppress the graviton by one soft momentum. The tangent connection gives (U−i)V=Δ. Now soften V. [COMPARISON §4](COMPARISON.md) obtains ΔF_k=0 for k≠0 since the disk is linear in y. Thus F_k=C_k exp(2πikx−2π|k|y). The coefficient of Q₁√y in ΔF₁/(4π⁴) is 2π c_half, and it vanishes.

In this matching the enhanced J and the finite identification shift δ are both zero. With a shift, [DISPLACEMENT](DISPLACEMENT.md) gives c_half = −J/(852480π) − δ/(7936π) in the original fixture units. The distinction between H and SWY's K=H/4 matters for a nonzero defect.

## The shortest way to refute the physical identification

Hold the other inputs fixed. Measure one number in the normalisation F₁/(4π⁴), stripping the same photon tensor and wave factors from the ordered mixed insertion G,

    E = [Q₁√y] { G − (U−i)V (F₁/(4π⁴)) },       c_half = −E/(2π).

The bracket takes the coefficient of the indicated power. A multiplicative fugacity 1+β/√y held fixed on each instanton under local insertions preserves graded sewing but gives E=−2πβ. This is a counterexample to a weaker inference. There is no evidence that IIB admits such a boundary parameter. The common dynamical action excludes it. [COMPARISON §6](COMPARISON.md) specifies the test on the source-labelled integration cycle, including the constant RR potential. This is D383.

[SEWING](SEWING.md) independently computes the induced Ramond bilinear, NS photon contact, exceptional covariance and displaced free BRST seam for the retained SWY interactions. Their normalised second differences 4 and 2 each cancel their long partners. A mismatched radial cutoff leaves a false −2/e. This calculation does **not** construct all horizontal, vertical and interacting BRST insertions on the absolute string vertices. Nor does a tail estimate on the leading density control an arbitrarily marked chain.

## Duality tests

* **D⁴F⁴.** Identify the leading actions at two backgrounds by the classical shift and rescaling. With single-scale annulus matching, [SOURCE](SOURCE.md) gives ΔF=2π⁴. Open and closed cuts each give 2π⁴ multiplying the negative momentum log. Conversion to Planck units gives −2π⁴ log y. The constants C_k still require independent data.
* **If inversion is supplied.** With global smooth modular invariance, no interior sources and moderate growth, F=−2π⁴ log(y |η|⁴)+B. Hence C_k=4π⁴ σ₋₁(|k|) and C₂/C₁=3/2. This cannot establish the all-charge integration cycle independently.
* **D⁶F⁴.** The leading displacement alone fails. The surviving contact vector (6,1,8) has nonzero scalar response. An infinitesimal tilt detects it but must act on the entire amplitude including lower poles. [TILT](TILT.md) gives a rank-five test on six columns. Under its additional pole, tilt and transport assumptions the necessary relation is Δf=96π³g, where g multiplies stu in the lower two-bulk two-open ratio. [BOUNDARY §6](BOUNDARY.md) tests generic cuts. Extra nonlocal terms and g beyond disk remain to be checked (D384). Neither a homogeneous equation nor the ordinary two-loop coefficient follows.

## Reproduction and review

From this directory run the following with Python and SymPy.

```sh
for test in check_*.py
do
    python -B "$test" || exit 1
done
```

The six scripts cover the displacement and two soft directions, boundary and excess counts, retained sewing, ordered transport with a deliberate false positive, and rational pole completion with an explicit Maxwell sign test. Independent AI checks targeted the soft theorem, scalar normalisation, rank-deficient loci, higher-degree kernel and residue signs. The exact tests cannot validate the assumed microscopic equivalence. The earlier checks used for comparison are in D365, D367 and D372–D378. See [PRIOR](PRIOR.md) for primary sources and search limits.
