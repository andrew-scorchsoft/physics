# D358 — T-dual D0/D4 response and compact-source control

**Decision: the duality and the reduced ground-state response are controllable; the complete physical charge-one half-order is not obtained from the two-derivative D0/D4 quantum mechanics.** The short dual circle is precisely the wrong limit for claiming a long, low-energy particle loop exhausts an unprotected string interaction. There are useful exact tests, however: a compact ground-state determinant excludes a relative half-order from nonzero compact momentum modes at fixed radius in the stable constant-flux block; the scalar connected eight-source geometric annulus inherits the D345 missing next singular power on compactification. Neither establishes the marked physical source equality. AI work only, 31 December 2026.

## 1. Derive the compact duality without choosing an unprotected modular completion

Use flat string-frame IIB on a circle in a direction **transverse** to both the D(−1) and D3, radius `R_B`, not along D3. Set `l_s=√α′`, `ρ=R_B/l_s`, `g=g_B=1/τ₂`. T-duality sends the transverse Dirichlet direction to Neumann on both boundaries,

```
R_A = α′/R_B = l_s/ρ;   g_A = g/ρ;     L = 2πR_A,
D(−1)/D3  ↔  a Euclidean D0 worldline of winding one / D4 on S¹_A.
```

Use periodic fermions on the spatial dual circle, analytically continuing the wrapped D0 description as appropriate for the Euclidean instanton, not a thermal antiperiodic ensemble. The D0 rest mass is `M₀=(g_A l_s)^−1`, so `LM₀=2π/g`. With consistent RR Wilson line `∮ C₁/l_s=2π C₀`, the weight of positive RR charge k is `exp(−kLM₀ + 2π i k C₀)=exp(2π i k τ)`. The common four translational collective coordinates remain transverse to the worldline and tangent to D4. Five separation scalars and one relative Wilson line replace the six D(−1)/D3 separation scalars. The wrapped D0 is not an independent source of electric charge under the ordinary D4 photon: RR/instanton charge is different from electric charge.

Sources opened: Joan Simón [hep-th/9812095v3](https://arxiv.org/abs/hep-th/9812095), introduction and DBI/WZ reduction (13–14), derives the radius/coupling relation, scalar–gauge potential map `z̃=2πα′V_ρ`; A.A. Tseytlin [hep-th/9705139v3](https://arxiv.org/abs/hep-th/9705139) §3 obtains the tensions. Compagnin, Kim, Schachner, Schreyer [2612.27028v1](https://arxiv.org/abs/2612.27028) conclusion explicitly identifies D0 worldline/M5 KK reinterpretation; its concrete calculation concerns protected bulk-state coupling. In the same convention as SWY (A.34), action `−(4gYM²)^−1 Tr F²`, the string-frame tension `T_p=[(2π)^p g_s l_s^(p+1)]^−1` and quadratic DBI expansion give

```
LT₄=T₃,    g_{5,abelian}²=(2π)² g_A l_s,
g_{4,abelian}²=g_{5,abelian}²/L=2πg_B,
g_{1}²=g_A/[(2π)² l_s³],  g_{0d}²=g_{1}²/L=g_B/[(2π)³ α′²].
```

The last line is precisely the square of SWY (2.24); compare [SWY arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281), (2.24),(A.34),(A.35). A matrix trace normalized instead by `Tr(t_at_b)=δ_ab/2` may use a factor of two different YM coupling. Thus the D4 connection `A_μ`, `μ=0..3`, has the same zero-mode canonical normalization as SWY after reduction. In five-dimensional canonical variables `A^c_{4}=√L A^c_{5}` for a constant circle mode, so any **translation-invariant local density** `c₅ (∂F_5^c)^4` integrates to `c₅/L (∂F_4^c)^4`. A wrapped-source effective action itself can be nonlocal around the circle; do not blindly apply a density relation to its kernel. External polarization and momentum tangent to the four uncompactified directions are unchanged. The benchmark is charge one

```
Â_{1-inst} = 4π⁴ α′⁴ g_B² exp(2πiτ) K(e,k) (s_M²+t_M²+u_M²)
```

in the identical amplitude stripping and canonical normalization of SWY (3.16). This is inherited from SWY, not independently calculated by the DBI normalization alone.

### What the particle mechanics knows and does not

Kim, Kim, Kim and Lee [1110.2175v3](https://arxiv.org/abs/1110.2175) §2.1 (2.2, 2.9–12) gives the 0–0 adjoint, 0–4 fundamental hypermultiplets and the instanton charge separately from ordinary electric charge. At k=1, the adjoint commutators vanish; the fundamental hypermultiplet moment map persists. Eliminating the auxiliary D-triplet gives the quartic and reducing the fifth scalar together with the relative circle holonomy produces the sixth separation. This recovers the structure of the zero-mode action. The accepted normalization and Wick measure must still be the ones of SWY and D306. Crucially, (2.9) is written for scalar VEVs and a worldline connection; it does NOT specify the physical derivative four-photon response at finite string scale. The ordinary static gauge-field coupling cannot be replaced by an arbitrary electrically charged scalar loop. SWY (2.27, 3.2) requires *mixed disks with 0–4 endpoint fields and photons*, plus eight broken-supercharge insertions and the mixed action saturation. The appearance of `Tr (−1)^F` or a single BPS particle mass does not fix their four-source matrix element. Four photons do not minimally couple to the BPS RR/KK charge alone.

Dorey–Hollowood–Khoze [hep-th/0011247](https://arxiv.org/abs/hep-th/0011247) §1 (1.12) explicitly identifies the reduced FI-regularized partition function with the **bulk** contribution to the D0/D4 quantum-mechanical index, and gets Σ_{d|k}1/d using a deficit and index-one argument. The noncompact continuum means the deficit is not zero just because states pair. This connects directly to the conditional G49 all-k proof, including k=2 yielding 3/2, and is an important independent norm check, not a calculation of an unprotected mixed source response. For an FI-resolved vacuum, the index need not represent a photon insertion; a source that is not the index is not protected from continuum and finite-vertex changes. The D306 finite-volume `(Tr W)^2` counterterm is a warning about **compactifying the original four directions of D3**. The present circle is transverse, so the original D3 remains infinite and (D306) finite V₄ formula cannot simply be imported. The D4 has infinite R⁴ volume times a circle as well. Its compact KK modes must instead be treated explicitly.

## 2. The radius and frequency trap

At a separation `y∈S¹_B` and noncompact five-dimensional separation `r`, define

```
u=r²/(4π²α′), v=y/(2πl_s), a=v/ρ (mod 1), h=u+v²,
α′ m²_{n,N}=u+ρ²(n+a)²+N.
```

The allowed DD open-string images `y+2πnR_B` become worldline Fourier modes `n/R_A` with holonomy shift after T-duality; `N` represents the positive string oscillator excitation above a given mixed ground level, with spin-structure-specific level spacing. The relative Wilson line satisfies `a=(LA_y)/(2π)=y/(2πR_B)` modulo integer shifts, using `y=2πα′A_y`. The n=0 light sector has h~√g_B, hence mass ~g_B^(1/4)/l_s. The semiclassical zero-dimensional light regime with the first Fourier mode and first string oscillator parametrically heavier requires

```
g_B^(1/4) ≪ ρ;  g_B^(1/4) ≪ 1.
```

To retain genuine nonzero low-energy 0–4 Fourier dynamics below the string scale one additionally wants `ρ ≪ 1`. The full IIB decompactification, however, is `ρ → ∞`. The dual circumference tends to zero; even n=±1 then lies **above** the oscillator scale. Weak g_A alone does not make the wrapped worldline action a UV-complete response. It does make the D0 classical instanton action large. Thus reduced QM and a long-circle adiabatic expansion can be used for calibration/controlled regimes, but extrapolating their higher-order terms to ρ→∞ is not justified solely by T-duality. Full string theory is the quantity T-duality maps. The charge-one half-order must be computed at fixed physical α′, with full mode completion, before using a limiting dual theory. No claim that T-duality itself fails.

M-theory radius along the eleventh direction `R₁₁=g_A l_s`; Planck length `l_p³=g_A l_s³` in these asymptotic units. Then `R_A/R₁₁=1/g_B`, and `R_A R₁₁/l_p²=g_B^(1/3) ρ^(−4/3)`. The target torus shrinks in Planck units, not decompactifies. These ratios are necessary consistency checks for transferring the protected proper-time lattice calculation. The fact the protected bulk coefficients are reproduced after this limit does not guarantee the unprotected worldvolume derivative coefficient, which can receive UV-sensitive terms. Compagnin et al. explicitly propose extending to higher derivative/higher-loop computations in their conclusion, rather than claiming this term.

## 3. Exact compact mixed-ground constant-flux determinant

Take the **stable separated** Gaussian block whose ground bosons split into eigenvalues `h±J` in the small angle calibrated by D311/D345 (the corresponding fermions have h). The noncompact n=0 source determinant of D345 is `C₀=log[h²/(h²−J²)]`. In compactification the same quadratic light-spectrum response has `M_n=u+ρ²(n+a)²`. For `|J|<min_n M_n` define

```
C_ρ=∑_{n∈Z} −log(1−J²/M_n²)
    =2 log D(u)−log D(u+J)−log D(u−J),
D(U)=cosh(2π√U/ρ)−cos(2πa).
```

This follows from Euler's sine product (or differentiate the standard partial-fraction cotangent expansion and integrate). Constants in the determinant cancel; convergence of the displayed relative product is absolute (`n^-4`). For `u−J<0` with stable shifted eigenvalues D can be analytically continued; the numerical checks use u>|J|. This is a *ground-state-spectrum* formula including every compact KK label, not the massive open oscillator or fully marked annulus.

Subtract `C₀` for the retained light Gaussian, avoiding double counting. In the a=0 chart and `J=jh`, fixed |j|<1,

```
C_ρ−C₀ = J² Σ_{n≠0}(h+ρ² n²)^−2 + O(J⁴ ρ^−8)
        = 2 ζ(4) j² h²/ρ⁴ + O(h³/ρ⁶)
        = (π⁴/45) j² h²/ρ⁴ + O(h³/ρ⁶).
```

For |a|≤1/2 choose |J|≤h≤ρ²/16, so for n≠0, `M_n≥ρ² n²/4` and `J²/M_n²≤1/(16 n⁴)`. Apply `−log(1−x)≤x/(1−x)` to each positive argument; the same `O(h²/ρ⁴)` bound holds uniformly in the holonomy chart. In the near-coincidence core v=O(√h), n and −n cancel the odd v correction. There is **no relative linear h contribution from these nonzero Fourier modes in this restricted constant-flux generating block at fixed radius**; h=O(√g_B), so the first such bound is order g_B. It is not a statement about the full lifted θ/λ insertion, β³ source derivative, finite contact, or actual hard four-photon row. At ρ≫1 the ground modes with n≠0 are above string scale; isolating them makes sense as a subset of the exact spectrum, not as a complete low-energy EFT.

A useful falsifier of a naive interchange of limits: set `h=√g_B`, `ρ=g_B^(1/8)`, `J=jh`. Then h/ρ²=g_B^(1/4)→0 and the same *exact* determinant now gives

```
(C_ρ−C₀)/√g_B → (π⁴/45) j² ≠ 0.
```

Despite there being no relative half-order at each fixed radius, this joint radius path generates one. This path is specifically **not** the physical ρ→∞ decompactification; the example proves only that radius scaling cannot silently be replaced by a coupling expansion. At fixed ρ bounded below, the tail estimate is uniform and excludes this spurious effect. Other source structures may have other radius scalings; the example is not a bound on the total amplitude.

## 4. An actual restricted all-oscillator check transfers: D345's scalar connected eight-source function

Use D345 ANNULUS §3, whose premise is a single geometric boundary-state orbit (zero flux and full eight-source connected top). Its scalar numerator is independent of closed momentum direction, so compact **DD** periodicization acts on the six-dimensional heat kernel, not the oscillator factor:

```
O(t)=Σ_{n,m≥1} n² m³ (1−(−1)^m) e^(−2πtnm)
I(h)=∫₀∞ dt/t³ exp(−2πh/t) O(t),
I(h)=A h^(-6) + analytic at h=0, A=15/(128π⁸); no h^(-5).
```

Here h is the same dimensionless mass-square separation calibrated by the exponent, t closed proper time; O(t)∼(16π²t⁴)^−1 at zero and exponentially decays at infinity. Normalizing the compact momentum sum by the circle volume, Poisson periodizes the position heat kernel. The analogue for this precise scalar connected orbit is

```
I_ρ(u,v)=Σ_{n∈Z} I(u+(v+nρ)²)
        = I(h)+Σ_{n≠0} I(u+(v+nρ)²).
```

In T-dual NN closed channel the same sum is carried by windings. For fixed ρ>0 and |v|≤ρ/2, nonzero images have positive mass gap. Near (u,v)=(0,0), allow sufficiently small complex u and v; `Re[u+(v+nρ)²]≥cρ² n²`. Dominate the compact image sum and all its complex derivatives on a neighbourhood by integrable heat weights. In detail summing `exp(−cρ² n²/t)` gives an exponentially small bound as t→0 and `O(√t/ρ)` as t→∞, which is harmless against O(t)'s exponential decay; polynomial derivative factors do not alter this. The image remainder is analytic and bounded uniformly for ρ≥ρ_min>0 on a core of fixed radius. Thus `h^-6` and the absent `h^-5` remain exactly unchanged in this sector at fixed radius, and nonzero image terms tend to zero at fixed h as ρ→∞. The argument explicitly does **not** cover all finite-angle spin/tensor components (with angular momentum or contact terms), source-coordinate transport, disconnected non-scalar pieces, or the full worldsheet/BV measure.

A separate numerical representation of the D345 integral follows from each positive termwise Bessel integral (`s=-2`):

```
I(h)=(4/h) Σ_{k≥1} k³ σ_odd(k) K₂(4π√(kh)),
σ_odd(k)=Σ_{d|k,d odd}d.
```

For h>0 convergence follows from positivity and exponential Bessel decay. This neither repeats the E₂ proof nor needs its numerical integrator. At h=0.02,0.04,0.08 it gives `I h^6/A=1.000000136,1.000005926,1.000179009`. For the n≠0 compact image sum at u=1e-5, v=0, radii .2,.5,1 it yields approximately `6022.9716,0.101744806,1.18796106e-5`; they approach finite (but very radius-dependent) values at u→0. This confirms the analytic control of the stated scalar, not a full string instanton amplitude.

The same scalar image sum furnishes another rigorous radius-path caveat. Since O(t)≤C t^-4 globally (its small-t asymptotic and large-t decay), `I(x)≤C' x^-6`. For `h/ρ²→0` and ρ→0, dominated convergence using Σ n^-12 gives

```
(I_ρ(h,0)−I(h)) / (Aρ^-12) → 2ζ(12).
```

Relative to the leading `Ah^-6`, this is `2ζ(12)(h/ρ²)^6`. E.g. with h=√g_B, ρ=g_B^(5/24), the ratio is order √g_B although the fixed-radius analytic correction is order h^6. Again this is the wrong compactification limit for the physical target. It is a clean explanation of why a family of lower-dimensional limits cannot prove suppression by itself.

## 5. What a successful new particle computation would need

For a fixed local finite polynomial massive-particle kernel of the ordinary Schwinger form, the winding-one proper-time integral is

```
J_ν =∫₀∞ dT T^(ν−1) exp(−M₀² T−L²/(4T))
    =2 (L/(2M₀))^ν K_ν(LM₀),
LM₀ = 2π/g_B.
```

For fixed ν and radius the standard Bessel asymptotic is `K_ν(z)≃√(π/2z)e^(−z)[1+(4ν²−1)/(8z)+…]`. Every term following a given leading power differs by an integer power of g_B. This supplies a tractable selection test for any verified local point-particle response. With a finite combination of such kernels whose ν differ by integers and whose coefficients have integer coupling powers relative to common normalization, integer relative steps follow, barring additional sectors with different leading scaling. It does NOT constrain interaction-induced continuum, degenerating saddle families, or coupling-dependent vertices with fractional powers. No ordinary index or Bessel representation has been shown for SWY's unprotected mixed-source response. Its light quartic action already has an intrinsically g_B^(1/4) core; D295 and D356 identify actual allowed finite source/threshold ambiguities that are not supplied by a point-particle kernel.

**Smallest new calculation:** construct the worldline/compact D4 response to four physical uncompactified photons by T-dualizing the actual mixed disk (including spin and momentum-dependent terms), map the goldstino source and external field normalization before eliminating any 0–4 states, and reproduce SWY charge-one (3.16). Then check the first candidate higher local source term against the two mixed photon helicities of D345 and the complete marked annulus. The labels `a,ρ` must be physical Wilson line and circle radius; demonstrate that the remainder bound holds uniformly in h~√g_B and ρ≥ρ_min including ρ→∞, or calculate it explicitly. Until an independent vertex prescription or protectedness theorem is found, calculating more Schwinger integrals with arbitrary local vertices will not decide the coefficient.

Related literature actually opened/searched: Simón hep-th/9812095, Tseytlin hep-th/9705139, Dorey–Hollowood–Khoze hep-th/0011247, D0/D4 sigma-model hep-th/0008092 §2, Kim et al. 1110.2175 §2.1, wrapped-M5 2612.27028 §6; SWY (2.24–27,3.1–16,A.34–35). Search phrases D0/D4 worldline four-derivative photon response, compact D0/D4 instanton source, D0/D4 Q-exact index, T-dual D-brane tensions. Existing protected/index results must be credited; no claim of priority for standard determinants, Poisson or Bessel transformations. The limited search does not establish absence of prior compact marked-annulus result. Nothing here predicts an experimental observable.

Run `python check_d358_d0.py` (sympy, mpmath, numpy, scipy). The script checks exact normalisations, direct lattice/product agreement, fixed-radius and varying-radius limits, direct quadrature of rescaled proper-time integral for five ν, and a termwise Bessel evaluation and radius convergence of the D345 periodized scalar. Numerical checks supplement analytic derivations; no independent specialist check.

## 6. Additional follow-up: why the formal M5 bubble gives the divisor sum without an index

A source-specific supersymmetric sewing that leaves a loop-momentum-independent numerator multiplying a scalar four-dimensional bubble would give

```
B=Σ_{n,m}∫ d⁴ℓ/(2π)^4 [ℓ²+(n/R11)²+((m+nC0)/R_A)²]⁻²
 =(16π²)⁻¹ Σ_{n,m}∫₀∞ dT/T exp(−T[(n/R11)²+((m+nC0)/R_A)²]).
```

This is a **formal bubble with constant sewn numerator**, not derived here from the actual D0 photon response. Its proper-time weight follows from two scalar propagators (`1/A²=∫ T e^-TA dT`) and the four-momentum Gaussian `1/(16π² T²)`. The four-dimensional divergence is in the zero-winding/perturbative sector; fixed nonzero n,d below is finite.

Poisson summing m gives `R_A√(π/T) Σ_d exp(-π²R_A²d²/T+2π i d n C0)`. For nonzero n,d,

```
R_A√π ∫₀∞ T^(-3/2) e^[-(n/R11)²T−π² R_A²d²/T] dT
 = (1/|d|) e^(−2π |n d| R_A/R11).
```

In the M5 master-formula convention supplied by the companion calculation (`T_M=2T`, `y=τ₂`, `v0=(2π)²R_A R₁₁` for a rectangular torus before the shear), `R₁₁²=v0/(4π²y)`, `R_A²=v0 y/(4π²)`. Its prefactor becomes `√(v0 y/(2π))` in the `T_M^-3/2 dT_M` integral; its exponents are exactly `2π²y n² T_M/v0` and `v0 y d²/(2T_M)`. The common scalar factor `1/(16π²)` comes from the Gaussian4 loop, not an instanton measure convention. This is the `K_{1/2}` exact integral, not an approximation. Since `R_A/R11=1/g_B`, charge k=n d has coefficient `Σ_{d|k}1/d` (up to a common factor from sign pairs), with no further relative powers. The `1/d` is **kinematic**: it comes from the scalar bubble's exact winding integral and a common n-independent tensor/species weight. It is not by itself a computation of the DHK bulk index. The equality of arithmetic with a protected index is a consistency check; it doesn't convert an unprotected response into an index.

For general worldline sources the sewn weight can depend on n, on T (higher derivative vertices), on circle holonomy, on internal state energies and matrix elements, or on the two Feynman parameters before making the local limit. Replacing a constant numerator by `v_n` yields `Σ_{d|k} v_{k/d}/d`; if `v_n` depends on winding or source marks even this simple weight fails. In a first-quantized particle description the winding trace involves the charge-n sector and a *marked* object of the form `Str (e^{-L d H_n} V_1…V_4)` with proper-time evolution between insertions, not the unmarked index `Tr [(−1)^F e^{-LdH_n}]` (equivalently `Str e^{-LdH_n}`; notation Str includes the statistics sign). Its actual operator product and integration measure must reproduce the bubble numerator, not be set equal to the index by definition.

A non-BPS state of mass `M_n+E` has winding suppression relative to the BPS sector `exp(−L|d|E)`, not `exp(−L|d|M_n)`. As physical IIB decompactification sends `ρ→∞`, `L=2πl_s/ρ→0`. Even excitation energy of order the string scale above the heavy D0 rest mass is **not exponentially suppressed** in this limit, since `LdE→0`. This does not show that such excitations contribute: paired states can cancel in the relevant traced numerator. It shows that absence of thermally excited low-energy particle states or a unique BPS ground state cannot alone exclude them. The D0/D4 relative-motion continuum at the small-instanton/Coulomb-branch boundary is explicit in DHK §1 (1.12), so unprotected insertions already need nontrivial spectral/threshold control. Massive string excitations beyond the 0–4 ground multiplet, higher derivative corrections to the source vertices, and finite bulk/D4 interactions can change weights; classifying their actual contribution is the missing physical problem. For a hypothetical state with fixed squared-mass increment `Δ²`, `M_n' =√[(nM₀)²+Δ²]`, the extra suppression at fixed radius is `L|d|Δ²/(2|n|M₀)+O(M₀^-3)`, i.e. order g_B for Δ and radius fixed—not a universal rule for internal energies or thresholds depending on coupling.

The mathematical Poisson/bubble reduction is reproducible using the same Schwinger `K_ν` identity in the code; a simple independent check explicitly integrates each n,d factor and sums signed divisor pairs. This explains why agreement of the formal M5 loop with the leading SWY coefficient is expected once the sewn virtual states and leading tensor are correctly calibrated. It does not prove that a one-loop free particle model exhausts the four-photon half-order. The core obstacle is the actual source matrix element of the complete wrapped system; a scalar bubble result is not evidence that all non-BPS/continuum vertices cancel.
