# D359 — exact two-angle mixed string tower, compactification, and what the particle index cannot constrain

31 December 2026, native OpenAI Dot. **Restricted physical boundary-state/BCFT calculation, not the marked physical D⁴F⁴ amplitude.** The full 0–4 oscillator response to *two independent constant-flux angles* has a nonzero, explicitly calculable mixed-chirality coefficient. Its first new mixed term is sixth order in the angles (`J⁴K²`), not a relative √g_B correction in the scaled light core. This is a UV-complete annulus character for that constant background, including massive levels and compact momenta. It does not compute the finite differentiated four-photon response of the D0/D4 system or its quantum source map.

## 1. Inputs and genuinely independent angle

Directly opened [Seiberg–Witten hep-th/9908142](https://arxiv.org/abs/hep-th/9908142) §5 (5.4–13) (0–4 boundary conditions, twist mode frequencies, NS/R ground spectrum); [Kitao, Ohta and Zhou hep-th/9801135](https://arxiv.org/abs/hep-th/9801135) Eq.4 (general branes-at-angles theta spin-structure trace); SWY (2.14–26) and [D311 ANNULUS](../d311/ANNULUS.md) for the common measure and shifted ground-state normalization. [D345 FLUX-SCALED](../d345/FLUX-SCALED.md) gave exact uniformity at fixed average angle π/2; the new computation is the previously inactive average-angle variation, with explicit full-tower Mellin values and compactification. No priority claim for the Riemann/theta character itself.

Choose the GSO orientation with ground NS energy ±(ν₁−ν₂)/2 (the alternative GSO choice exchanges the chiralities, as SW explicitly describes). Let `ν₁,₂=1/2+K±J`, `J,K` small real dimensionless angles. `J` is the active chirality and `K` spectator, i.e. changing K at fixed J changes the orthogonal selfdual/anti-selfdual component. For open-channel modulus ℓ, τ=iℓ, put z=τ/2+iℓK and d=iℓJ, with unit argument period theta functions. The two-angle GSO sum in the same normalization as D311 is exactly

```
Z(J,K;ℓ) = − θ₁(z)^2 θ₁(d)^2 / [η(τ)^6 θ₁(z+d) θ₁(z−d)]
         = −4π² / [℘(d|τ) − ℘(z|τ)].
```

The first identity is the two-angle Riemann addition formula (or D311 with z left arbitrary), sign fixed by the shifted boson ground mass denominator, both orientations included. The second follows from the elementary theta identity for `℘(d)−℘(z)` and `θ₁′(0)=2π η³`. The NS/R light trace is `L(J,ℓ)=2 cosh(2πℓJ)−2`, independent of K exactly. J→−J and K→−K are exact parities in this chart (℘ even with periodicity τ). Both angle zero and J=0 at arbitrary spectator K give exact no-force, but this says nothing about mixed variations.

## 2. A nonzero exact mixed massive coefficient

Expanding ℘ at small d, with e3=℘(τ/2), gives

```
Z = 4π²ℓ² J² − 4π²ℓ⁴ ℘(z) J⁴ + O(J⁶),
℘(z)=e3−(ℓ² K²/2) ℘″(τ/2)+O(K⁴).
```

At every ℓ, including finite separation through the common heat factor, the coefficient of J² is independent of K. In angle variables **J²K² is identically absent** from the entire ordinary source-only cylinder. But ℘″(τ/2)=2(e3−e1)(e3−e2)=2π⁴ θ₂(0)^4 θ₃(0)^4, from the standard cubic and half-period identities. Hence

```
[J⁴ K²] Z=4π⁶ ℓ⁶ θ₂^4 θ₃^4 >0.
```

The light trace carries no K so this is a **genuine nonzero mixed massive coefficient with no retained-light double counting**, in the defined BCFT prescription. The positive Fourier identity already used in D311, `θ₂⁴ θ₃⁴ =16 Σ_{n≥1} n³ q^n/(1−q^(2n))` with `q=e^(−πℓ)`, yields (h is calibrated dimensionless separation square, `exp(−2πℓ h)`)

```
C₄,₂(h) = 4π⁶ ∫₀∞ dℓ ℓ⁵ e^(−2πℓh) θ₂⁴ θ₃⁴
        = 7680 Σ_{n≥1,m≥1 odd} n³/(nm+2h)^6.
C₄,₂(0) = 7680 (1−2^−6) ζ(3) ζ(6) = 8π⁶ ζ(3).
C′₄,₂(0) = −92160 (1−2^−7) ζ(4) ζ(7) = −1016 π⁴ ζ(7).
```

Absolute convergence for h≥0, local holomorphy for Re h>−1/2. Near J,K=0 in the physical core, both angles scale O(h), `h~√g_B`. This mixed term then has order h⁶= g_B³ in the generating logarithm; it cannot produce the desired half-relative-order in that core. The first purely active massive term J⁴ was already known and starts h⁴ (D345). The angle-to-physical-field map matters: `b1,b2` are dimensionless physical 2πα′F skew eigenvalues. In this orientation put `P=(b1−b2)/2, Q=(b1+b2)/2`,

```
J=(atan b1−atan b2)/(2π)=(P−P³/3−P Q²+...)/π.
```

Thus the fixed physical field variables **do** generate mixed quartic from the light determinant:

```
[J²/h²]_{P²Q²}=−2/(π² h²).
```

This is a known nonlinear angle conversion, not new oscillator response or an h-linear source-normal correction. For P,Q~h it is relative O(h²). One must not describe the absence of J²K² as a statement that the four-photon tensor vanishes; the actual D345 DUAL-DISK mixed-helicity derivative invariant is nonzero and has different momentum/source structure.

## 3. The explicit first excited-level finite response (arbitrary angles)

Shift the mean theta ratio by τ/2 to θ₄ at ±iℓK. With x=2πℓJ, y=2πℓK and q=e^(−πℓ), the product expansions give

```
Z−L = 8q cosh(y) [cosh(x)−1]^2 + O(q²)   (fixed x,y).
```

Unlike an index, the first-level response is explicitly nonzero. Decompose the coefficient as `2q[cosh(2x+y)+cosh(2x−y)]+12q cosh y−8q[cosh(x+y)+cosh(x−y)]`; the constant terms sum to zero. Let `s=h+1/2`, and integrate this first-level term over the entire proper time (its small-ℓ integrability follows from x² squared): the finite function is

```
M^(1)(J,K,h) = −log[1−(2J+K)²/s²] −log[1−(2J−K)²/s²]
               −6 log[1−K²/s²] +4 log[1−(J+K)²/s²] +4 log[1−(J−K)²/s²].
```

For J,K in the stable convergence domain, this follows by integrating `cosh−1` directly, not by selecting a Mellin saddle. At K=0 it reproduces D311's threshold at J=±1/4 (h=0). At generic J,K the nearest first-level gap can close on `2|J|+|K|=s`. For h=0, J,K>0 on this curve, the other terms do not share the first singular log; coefficient −1; K=0 doubles it. In the stable light core the gap is positive, far from this boundary. The threshold is an analytic continuation of the **ground-subtracted** source-only cylinder, not a stable background claim when the un-subtracted light eigenvalue is tachyonic. For a compact transverse circle each Fourier label carries its own h→u+(v+nρ)², so its first excited gap shifts explicitly; no hidden new low level for physical ρ→∞.

The large-ℓ product error after subtracting the first-level expression is bounded by powers of ℓ times `exp[−2πℓ(1−3|Re J|−2|Re K|+Re h)]`, on strict compact subsets with `|Re J|+|Re K|<1/2`. Indeed the θ₄ factors at iℓ(K±J) have their first correction `q cosh(2πℓ(K±J))`, squared corrections bounded by `q² exp[4πℓ(|Re J|+|Re K|)]`; the θ₁ factor begins q², and the common L supplies at most `exp(2πℓ |Re J|)`. The bound also permits the small-ℓ interval since after modular transformation the original ratio is O(ℓ²) and the first-level term O(ℓ⁴), apart from the stated angle poles. Thus for h=0, J,K>0 at `2J+K=1/2` and J>0, `3J+2K=1−J<1`; other massive terms and small-ℓ integral are analytic across that local first-level curve. No uniform claim is made near J=0,K=1/2 where other gaps coalesce. The first-level contribution to C₄,₂ is `7680/(1+2h)^6` (about 83.1% of C₄,₂(0)); higher levels change its value but do not cancel the positive mixed coefficient. This is an explicit computed massive response, not an unknown arbitrary point-particle counterterm.

## 4. Compact T-dual sum and two distinct limits

Use D358's transverse compactification: `ρ=R_B/l_s`, `u=r²/(4π²α′)`, `v=y_B/(2πl_s)`, `h=u+v²`, dual `R_A=l_s/ρ`. Relative Wilson line shifts a=v/ρ, so each stretched string, including every oscillator, has the compact-map mass addition `u+(v+nρ)²`. Common factors chosen as in D311/D358 (1/ℓ measure with both orientations and compact trace matched to original local measure). For this scalar flux coefficient there is no compact loop-momentum numerator besides the heat factor; T-duality gives straightforward periodicization,

```
C₄,₂;ρ(u,v)=Σ_(n ∈ Z) C₄,₂(u+(v+nρ)²).
```

For h large, modular transformation gives `θ₂⁴ θ₃⁴ = ℓ^-4 θ₄(0|i/ℓ)^4 θ₃(0|i/ℓ)^4`, hence `C₄,₂(h) ~ π⁴/h²`. This follows by rescaling ℓ=s/h in the integral and dominated convergence; `ℓ⁴ θ₂⁴θ₃⁴` bounded for all ℓ and tends to 1 as ℓ→0. Uniform absolute bound C(h)≤C*/h² for positive h. Therefore nonzero image sum converges absolutely, analytic near coincidence for fixed ρ, uniformly for ρ≥ρ_min>0. At u=v=0 the precise physical decompactification limit is

```
ρ⁴ [ C₄,₂;ρ(0,0)−C₄,₂(0)] → 2π⁴ ζ(4)       (ρ→∞).
```

This follows term-by-term by dominating each image with C*/n⁴ after multiplying ρ⁴. No extrapolation of a truncated worldline EFT is needed.

For the *opposite* limit (long dual circle / small IIB radius), use Poisson in the image heat kernel at v=0: `Σ_n exp(−2πℓ ρ² n²)=(ρ√(2ℓ))^−1 Σ_d exp(−π d²/(2ℓρ²))`. Then dominated convergence yields

```
ρ C₄,₂;ρ(0,0) → [64√π Γ(11/2)/√2] ζ(5/2)(1−2^−11/2)ζ(11/2)
                = 945√2 π ζ(5/2)(1−2^−11/2)ζ(11/2) ≈5646.6323021.
```

For ρ≤ρ0, the Poisson sum multiplied by ρ is ≤const(ℓ^−1/2+ρ0), using a Gaussian-sum bound. Near ℓ=0 the integrand is ℓ^5 θ₂⁴θ₃⁴~ℓ, so ℓ^-1/2 factor integrable. At large ℓ the oscillator products decay exponentially. This is quantitatively different from physical ρ→∞; the integrated mixed source grows as 1/ρ if the inappropriate dual long-circle limit is taken. It illustrates again why missing massive modes cannot simply be extrapolated. In the proper physical radius range ρ≥ρ_min this particular fully summed response remains bounded; no extra half-order follows.

## 5. Joint analytic bound in the actual two-angle scaled core

Let |J| and |K| lie in a small strict complex polydisk, e.g. both less than 1/16, and Re h>-1/16 for the ground-subtracted massive part. At short ℓ transform τ→i/ℓ; exact expression

```
Z = ℓ² θ₂(K|i/ℓ)^2 θ₁(J|i/ℓ)^2 / [η(i/ℓ)^6 θ₂(K+J|i/ℓ)θ₂(K−J|i/ℓ)]
```

bounds it holomorphically by Cℓ² (limit quotient is `4 cos²πK sin²πJ/[cosπ(K+J) cosπ(K−J)]`, times ℓ²). At long ℓ the preceding θ₄ product shows Z−L exponentially small times polynomial; for these polydisks the exponent stays negative even after e^(−2πℓh). The same reasoning for compact images uses a small complex (u,v) neighbourhood with nonzero image masses uniformly bounded below by cρ² n² for ρ≥ρ_min; at short ℓ the image sum is O(ℓ^−1/2) uniformly, still leaves dℓ/ℓ integrable. Therefore the massive, ground-subtracted logarithm has a jointly holomorphic expansion at zero for fixed ρ≥ρ_min; subtract its K=0 value. Evenness in each angle, independence of the J² coefficient from K and identity Z(0,K)=0 imply

```
M_ρ(u,v;J,K)−M_ρ(u,v;J,0) = J⁴ K² A_ρ(u,v,J²,K²),
```

where the analytic factor is uniformly bounded for ρ≥ρ_min on smaller polydisks. Cauchy estimates or exact Taylor remainders give the bound, not merely extrapolation of the calculated coefficient. This quantitatively excludes any relative half-order from the spectator change in the **constant-source massive cylinder** with J,K=O(h). It is not a proof of uniformity in the full integral over W, λ, marked degeneration cells, arbitrary external momenta, or BV coordinates.

## 6. Which short/long multiplet trace cancellation is legitimate?

The eight common unbroken real supercharges of the D0/D4 worldline theory transform as Q̄_{i dotα} under SO(5) R-symmetry and SU(2)_R (Kim et al. [1110.2175](https://arxiv.org/abs/1110.2175), §2.1 (2.12–2.15); they are singlets under SU(2)_L in this convention). At fixed energy and fixed charges with positive full-rank supersymmetry Clifford form, they can be put in four complex creation/annihilation pairs. Choosing the complex structure in the multiplicity space preserves the spin doublet, so creation generators are two active-spin doublets (weights +1,−1,+1,−1 for 2J_3). On a finite long multiplet the trace with Cartan source x for that active spin and y for the commuting spectator Cartan is exactly

```
Str exp(x R+y S) = Str_vac exp(x R+y S) × [(1−e^x)(1−e^(−x))]^2
                = Str_vac exp(x R+y S) × 16 sinh^4(x/2).
```

A half-short multiplet has one such creation doublet and permits an x² coefficient. This is the standard helicity supertrace argument, see [Kiritsis hep-th/9708130](https://arxiv.org/abs/hep-th/9708130) Appendix B (B.10–B.17) (4D massive convention, analogous Clifford argument). The model-specific spin assignment comes from the actual 0–4 Q transformation, not from dimensional equivalence of the two amplitudes. For a single even Clifford vacuum the long trace has fourth derivative 24 and all derivatives of orders 0–3 identically zero. If the vacuum spin character includes spectator doublet `2 cosh y`, mixed fourth-and-second derivative is 48. Thus the quadratic trace can be protected against long multiplets without forbidding a quartic marked trace or its spectator response. The result is a finite-representation identity, not a spectral density theorem for the continuum (DHK explicitly discusses the bulk index deficit, see D358). In particular a generic time-dependent photon vertex is not the commuting spin source or the identity; the protected index cannot be used for it.

A useful contrast is [de Wit and Lüst hep-th/9912225](https://arxiv.org/abs/hep-th/9912225) §5, which derives ultrashort selection of bulk four-graviton loop amplitudes by their actual vertex operator reduction to the B8 supertrace. This uses 32 target-space supercharges and a specific graviton vertex, not a statement about an unprotected four-open D3 interaction. Applying it to a compact M5/D0 response would require an equivalent **actual marked vertex** identity first. The mixed-annulus calculation above supplies a true oscillator example where the quadratic term is independent of massive modes, but those modes really do give higher marked coefficients, in accord with the algebra. It does not show every such coefficient equals a spin trace: a physical boundary angle shifts boson/fermion energies and is not solely an insertion of the unperturbed spin generator. Nor does it replace the full fermionic Goldstino saturation, especially the degree-five source-normal term in D356.

## Decision and next calculation

The exact mixed source and first-level threshold provide independent targets for a proposed compact M5/D0 dual description. Any claimed all-angle source identity must reproduce the measured `J⁴K²` and its radius dependence, including the nonzero massive-level logarithm; replacing the oscillator tower by a pure index will not reproduce it. Physical D4F4 at the first relative half-order remains undetermined. The minimal missing *different* quantity is now a finite momentum-dependent D0/D4 four-field response, including opposite chiralities and their lifted fermionic partners, mapped onto the actual supersummed M5 KK vertex or compact forward six-point single cut. A proof of actual marked spectral selection, rather than further spin-only supertraces, could remove it. D358's leading bubble agreement stands; this new source calculation does not determine its completeness. No specialist validation, empirical prediction, or outreach.

Reproduction: `python check_d359_flux.py` (sympy, mpmath, NumPy, SciPy). It checks the generic theta ratio at three moduli; the finite h series by independent proper-time quadrature; h derivative and asymptotic; compact sums at eight different radii by Poisson/direct Gaussian methods; physical angle conversion; first excited response and finite logarithm at nonzero J,K,h; and exact Clifford trace. All pass (the numerical series truncation tolerance was increased from 3e−10 to 1e−9 after measuring a 4.6e−10 tail at h=4; no identity changed). Primary literature checked and closest repo D311, D345, D358 opened. Nothing here settles the full physical UV completion, closed/open matching or nonuniform joint limits.
