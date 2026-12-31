# D363 · Can the missing M5 spectrum change the physical D3 half-order?

**Decision on 31 December 2026 — open.** We can exclude an entire family of **real production** contributions from a specified dispersive measurement. We can also identify one inclusive observable with absolute normalisation that would decide the question. We cannot evaluate it, prove all of its analytic hypotheses in string theory or exclude a virtual contribution through lighter states. This reaches the observable criterion (C) conditionally. It supplies neither a value (A) nor a complete exclusion (B). No specialist has reviewed it.

Andrew Ward asked for ultraviolet matching beyond the fixed-area cancellation and directed attention to both new merges during the calculation (paraphrase). OpenAI Codex agents did the derivations, calculations and adversarial checks. Starting point [#184](https://github.com/andrew-scorchsoft/physics/pull/184), updated through [#187](https://github.com/andrew-scorchsoft/physics/pull/187). The [direct IIB work](../d364/README.md) is separate. The [source survey](SOURCES.md) and [dispersion comparison](PRIOR-FORWARD.md) record prior work. There is no priority claim.

## The measurement

Use one identical, canonically normalised transverse scalar in the D3 vector multiplet. Its Ward-related four-point tensor is K_X=V/8 with V=s²+t²+u² in dimensionful variables. Take the area to zero at fixed T₃,x,y (x the axion, y=1/g_B). Restore all long propagations once, subtract massless propagation and nonanalytic thresholds in one Einstein-frame convention, and retain finite numerator cancellations. Do not assign a new charged contact to the subtraction. Take the local coefficient before taking y large. The [SWY v1 (3.16)](https://arxiv.org/pdf/2602.21281v1) ratio is

    [F_X,hard^(8)]₁ = π⁴ V² exp(−2πy) R(y)/(2 M_pl⁸) ,
    R(y) → 1,        c_half = lim √y (R(y)−1)    if this limit exists.

A half-order logarithm requires separate reporting. In the full unitary channel let v be energy squared, i the identical incoming pair, f=(S−1)/(2i) and X any final state. Define

    a₂ = 1/(2T₃),
    dμ_y(x,v) = (64/a₂) dx dv v⁻³ Σ_{J even} (2J+1) Σ_X |f^J_Xi(v;x,y)|² .

Under the [forward hypotheses](FORWARD.md) this is a probability with uniform x marginal. Its decisive moment is

    R(y) = (2 M_pl⁴/π) exp(2πy) lim_{d→0} ∫_{v≥d} exp(−2πix) dμ_y / v² .

Sum over the full physical initial column including phase space in this partial-wave convention. Take the first Fourier coefficient of the absorption, **before** removing the common infrared cutoff. It is signed interference. The neutral inverse-square moment generally diverges. A constant graded trace or the square of an instanton transition is a different operation. This prescription needs one inclusive elastic channel. It includes virtual modifications to every allowed light transition and does not require preparing a separate heavy state. There is no laboratory prediction.

## What has been eliminated?

1. [Real heavy production](ASYMPTOTIC.md). In the full unitary amplitude, average over a smooth transfer patch h=−t=εr and take a fourth divided difference. At physical energy squared v≥Λ the absolute contribution of **any** set of final states is bounded by a test-dependent constant divided by εΛ³. At fixed y, a particle with nonzero torus momentum costs v≥4π² min(y,1/y)/A. The entire real tail, including mixed KKA/KKB states and opposite windings, is O_y(A³/ε). The same applies to pure KKB with |w|≥const/A. Take A→0 first at fixed ε. There is no need for a termwise bound on the degeneracy. Pure KKB with |w| of order A⁻¹ᐟ², finite-tension strings, resonances into light states and other finite-energy channels remain.
2. [Subtractions and the infrared](PHYSICAL.md). The analytic reconstruction requires hermitian analyticity, crossing, control of real singularities and either finite subtractions or [smeared subexponential growth](ARC.md). Under these assumptions the remaining entire freedom is affine. Ordinary matched massless power counting gives only a brane pair and a single bulk particle through degree eight. Their protected jumps are neutral. A distributional infrared expansion on shrinking patches then removes the overlapping cuts from the first harmonic. The physical-angle formula works without a forward endpoint. The checks include [a full disk Mellin sum](AUDIT-ARC.md), [an independent reconstruction](AUDIT-DISPERSION.md) and [a calibrated failure at finite exponential type](AUDIT-EXAMPLE.md) with a [polarisation check](CHECK-EXAMPLE.md). The last example has no common analytic inelastic completion.
3. [Forward bound](FORWARD.md). Extend the analytic and compact infrared inputs to transfer tests reaching zero. The [positive crossed kernel](AUDIT-FORWARD.md) yields the probability above. A single neutral log and the charged expansion on imaginary forward rays suffice for the sharp cutoff via a [Tauberian check](AUDIT-LIMIT.md). A direct integrable bound on the charged forward strip is an alternative. The [sharp harmonic bound](CHECK-FORWARD.md) gives an error in √y R of at most 2√y exp(2πy) M_pl⁴/(π²Λ²) from v≥Λ. Taking Λ=M_pl² exp(πy) √y makes this O(y⁻¹ᐟ²). This leaves an exponentially large interval. Stronger spin estimates cost additional assumptions and have y-dependent constants.
4. [Why a bounded tower ansatz fails](ESCAPE.md). If the leading SWY polynomial holds with a power-rate error at each fixed imaginary string energy in an interval, even the leading instanton needs at least order log² y total variation in the dimensionless rescaled charged spectrum there defined. The order is sharp for abstract signed measures. [The independent check](AUDIT-ESCAPE.md) distinguishes escape at increasing y from decompactification at fixed y. Knowing the local leading term alone does not justify this extra assumption.

## Independent checks from the brane

* [Sources](BULK.md) and [spectrum](SPECTRUM.md). The shape polarisation of the eleven-dimensional graviton gives a nonzero crossed soft residue proportional to the derivative of the BPS mass squared, conditional on a regular one-particle pole. The first mixed level has 4096 bulk states. Its ordinary polarisation sum and simple supertrace differ. Level matching, the twelfth helicity trace and the shear arithmetic constrain possible weights. None gives the regular timelike two-photon transition with all exchanges, off-diagonal polarisations and seagulls. The excited membrane has no creation operator in the massless eleven-dimensional and M5 actions used here.
* [Quantum chiral comparison](CHIRAL.md) and [audit](AUDIT-CHIRAL.md). Including the crossed evanescent poles gives the full scalar control and a finite match removes it. For the leading tensor sector the opening of the remaining line is suppressed beyond degree eight **if** a common local subtraction commutes with marking that line and the renormalised six-leg Ward identities hold. This identifies a test for an actual quantum measure. It leaves a nonlocal completion and anomaly or inflow effects open.
* [D4 static response](TRANSFER.md), [window](WINDOW.md) and [audit](AUDIT-DUAL.md). The connected fourth derivative of the twisted displacement functional gives a separate signed test, with six cyclic orderings, a neutral denominator, virtual states and matched LSZ residues. Its curvature and four-open benchmarks fix the constants. For the stated completed threshold density 1+a√e and no logarithm, c_half=a/(2√2). Neither a bound-state index nor fixed-radius smoothness computes a. The [one-wave test](PROBE.md) uses differences over a finite interval in y to avoid differentiating an uncontrolled asymptotic series.

## What changed after #186 and #187

[D364](../d364/README.md) supplies nonzero restricted pair disks. Their existence fits the crossed source here. Its [two-bulk continuum cut](../d364/CUTS.md) begins at p¹⁶, exactly the multiplicity bound for two bulk particles in AUDIT-ARC. The estimate above controls the **integrated** real heavy-production tail left open there. The [fixed-gap Ward result](../d364/WARD.md) concerns a homogeneous regular graded trace. The physical signed absorption uses squared transition amplitudes before Fourier projection. These operations need not agree. D364's [moving open pole](../d364/FLUX-SOFT.md) is one reason to retain exchanges. With D=y∂y, our one-wave response is DR under soft matching, while the [covariant double insertion](../d364/SOFT-HESSIAN.md) measures (D+1)DR/4 and gives −1/16 on y⁻¹ᐟ².

[The D365 double-top calculation](../d365/README.md) gives cancelling leading marks and a **nonzero section-dependent** term for an auxiliary cell. The new [integrated comparison](INTERVAL.md) converts the completed two-top source into a three-coupling measurement of the same signed moment. It removes the leading and ordinary 1/y powers, separates a half-order log and requires only an integrated bound on the transfer error. The individual cell cannot fix that bound or a physical sign. D364 and D365 are unchanged.

## Reproduction and open question

From the repository root, with Python 3, SymPy, NumPy, SciPy and mpmath available, run

```bash
set -e
export OPENBLAS_NUM_THREADS=1
for study in d360 d362 d363 d364 d365; do
  (cd "explorations/five-track-audit/g49-subleading/$study"
   for script in check*.py; do python -B "$script"; done)
done
python tools/build.py
python tools/check.py
```

The 21 D363 scripts and 45 comparison scripts passed. Tests cover explicit formulae, numerical examples and failure cases. They cannot check an unknown S matrix. Independent AI readers reviewed the main reductions. The paired interpolation upper bound and extension of the finite-type control to coherent open polarisations are additional internal calculations. No external validation.

**The next decisive question** is whether the complete first Fourier coefficient of the finite-energy absorption, including its dependence on y at moving string energy, obeys the imaginary-energy reconstruction with a controlled order-y⁻¹ᐟ² remainder. A specialist with access to the exact amplitude can test (3) of FORWARD at nonzero imaginary energy first. A failure tests the analytic or matching hypotheses before the local coefficient is inferred. Alternatively one can compute the normalised connected D4 response in TRANSFER (1) with its virtual and neutral subtractions. No calculation here fixes that response.
