# D364 · Independent audit of the canonical double-top soft Hessian

**Result:** the twice same-chirality covariant soft derivative is an exact algebraic filter of a weight-zero Fourier coefficient, annihilating both y⁰ and y⁻¹ constant terms and retaining y⁻¹/². Its interpretation as a *physical* mixed six-point finite source is conditional on common hard subtraction and covariant asymptotic state normalization; it does not provide a Ward zero or settle D356.

## 1. Modular and physical normalization

Let τ=x+iy, q=e^{2πiτ}, f(τ,τbar) the neutral D⁴F⁴ coefficient with external canonically normalized photons in a fixed Einstein metric. Under γ=(a b;c d), a weight (−n,n) function obeys F(γτ)=j^-n jbar^n F(τ), j=cτ+d. Define

```
B_n = −i y ∂barτ + n/2 .
```

Under γ, y'=y/(j jbar) and ∂barτ'=jbar²∂barτ. Differentiating the weight factor produces −iny c/jbar. The shifted connection term gives (n/2)j/jbar=n/2+iny c/jbar, so it cancels. Thus B_n maps (−n,n) to (−n−1,n+1), confirming the sign in the question. With ∂barτ=(∂x+i∂y)/2 and ∂barτ y=i/2,

```
B_1 B_0 f = − y² ∂barτ² f − i y ∂barτ f.
```

The physical normalization independently follows directly from canonical axion-dilaton sigma metric ds²=(dx²+dy²)/(b²y²), b=√2 κ10 at fixed Einstein metric. Around τ0 let φ,a be local canonical linear coordinates with y_field=y exp(−bφ), x_field=x+b y a; the scalar kinetic metric is dφ²+exp(2bφ) da². The nonzero Christoffels at origin are Γ^φ_aa=−b, Γ^a_aφ=Γ^a_φa=b. Riemann normal tangent scalars Φ,A therefore give φ=Φ+b A²/2+O(3), a=A−bΦA+O(3). Introduce independent complex canonical tangents T=(A+iΦ)/√2, B=(A−iΦ)/√2; this T is the tangent sourcing δbarτ (the positive-charge instanton bottom τ source is the opposite chirality). Direct expansion gives

```
δbarτ = √2 b y T + i b² y T² + O(3),
δτ    = √2 b y B − i b² y B² + O(3).
```

Consequently the coefficient of T² in the expansion of f is exactly

```
[T²] f = b²(y² ∂barτ² f + i y ∂barτ f) = −b² B_1 B_0 f.
```

The amputated two-identical-scalar coefficient (two differentiation operations) is **−2 b² B_1 B_0 f** times the same neutral four-photon local tensor and overall fixed constants. Equivalently Γ^barτ_barτbarτ=−i/y, so B1B0 is −y² times the covariant (0,2) scalar Hessian. The same-chirality connection is not a discretionary convention. The exact relation using the physical canonical tangent is tensorial under modular changes.

Primary convention sources: LSWY [1503.02077v3](https://arxiv.org/pdf/1503.02077v3) §§2.1,2.5,3.1–3.2, in particular (2.9)–(2.12) bulk multiplet Grassmann degree 0 and 8 states, canonical F rescaling in discussion after §3.1, and explicit mixed vertices (3.4)–(3.11); Gubser–Klebanov–Tseytlin [hep-th/9703040](https://arxiv.org/pdf/hep-th/9703040) §3 for canonically normalized axion/dilaton D3 couplings. SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (3.16) has leading e^{2πiτ} times y-independent coefficient in common Planck units, whereas at fixed α' string metric it includes g_B². The physical scalar variation is at fixed Einstein metric, κ10, and canonically normalized asymptotic photons, not differentiation of the explicit string-frame g_B² prefactor. The latter would make even the leading Fourier term look like r=2, giving a spurious nonzero Hessian. To compare in string metric, the metric Weyl factor and external-state rescalings must be transported as well. This audit operates on f after the SWY leading normalization is stripped; the target relative half-order coefficient in f is unchanged by that conversion.

## 2. Exact filter including logarithms

For arbitrary smooth A(y), B0(q A)=q y A'/2 and B1B0(q A)=q[(y∂y)^2+y∂y]A/4. Let L=log y and write A=y^-r P(L). Then

```
B1B0[q y^-r P(L)] = q y^-r/4 × [P''+(1−2r)P'+r(r−1)P].
```

For a pure power P=1, r=0 and r=1 are annihilated; r=1/2 is multiplied by −1/16. If f_+=q a0[1+c_half y^-1/2+c1 y^-1+…], its double-top local Hessian therefore begins at (a0 b²/8) q c_half y^-1/2, up to terms of other orders/logs. A half-order log survives: P=L,r=1/2 gives −L/16 with no constant admixture. For P=L,r=0 a 1/4 term survives; r=1 gives −y^-1/4. Higher log powers produce the lower-degree P' and P'' terms shown. Since y^-1/2 log y = −2√g_B log√g_B, a separate physical threshold/log analysis is needed before reading a constant half coefficient. These are exact complex Fourier statements at fixed τ, not just asymptotic power counting.

## 3. Which physical observable could read the filter?

Use the neutral helicity four-open tensor K(s²+t²+u²) with two additional on-shell bulk **top axion-dilaton scalars δbarτ**, and evaluate the local part of the mixed six-point amplitude with generic non-collinear photon momenta. After fixing displaced sources/metric/LSZ in the same canonical scheme, subtract massless propagation at finite momenta, retain the finite local pieces from cancelled inverse propagators, and take both scalar momenta to zero in the same subtraction. The coefficient multiplying the original neutral tensor is then the covariant soft Hessian above *if* the local matched effective action is genuinely obtained by varying the same scalar background. Each scalar is top relative to the bottom instanton charge. The two-leg soft limit is not a literal setting k=0 before constructing the completed amplitude. This is not the LSWY protected R² two-scalar Ward zero: there are four additional photons here. Nor is it the two-graviton finite-transfer comparison of D356 unless one establishes their common supersymmetric completion on the physical source and performs the matched soft limit. D347 CALIBRATIONS §6 and SWY §5 explicitly allow an independent mixed D-term at this derivative order. Hence linear Ward identities do not force the two-top six-point coefficient to vanish; a nonzero response could be permitted. The Hessian is a useful filter *to measure*, not an equation determining f from known low-order data.

There are important pitfalls: massless open external emissions through the ordinary δτ F² source can carry 1/(k_i+q)^2 but numerator proportional to this invariant, yielding a finite soft term. Brane-bulk closed exchange (integrated over transverse momentum), external helicity phases and scalar wavefunction geometry must be transported together. The actual cancellation in CUTS.md for two same-helicity photons and two scalars explicitly exhibits finite contact terms from cancelled photon denominators. LSWY §2.5's massless-open-1PI convention integrates certain closed joins already and requires disc-type massless poles sewn back. D356's hard subtraction makes the same demand, but its physical implementation and nonuniform remainder are open. The normal-coordinate Hessian is an identity of the canonical local action; it is not proven equivalent to a chosen incomplete hard instanton source, a two-disk truncation or its finite boundary cap. A log threshold with axion-independent leading coefficients may disappear in charge projection, but no general charge-dependent soft threshold exclusion follows from B operators alone.

**Decision:** a properly matched double-top finite local source could isolate the half-order without tracking the leading and ordinary constant Fourier terms. To use it for D356 would require the physical canonical six-point source identity and a controlled simultaneous soft/hard remainder, not merely the algebraic derivative or an independent separated Ward equation. No vanishing or physical half-order proof claimed.

Run `python check_soft_hessian.py` (SymPy): modular weight sign, exact geodesic complex expansion and Taylor Hessian, 16 pure-power/log Fourier tests all passed. AI audit only; no specialist validation.
