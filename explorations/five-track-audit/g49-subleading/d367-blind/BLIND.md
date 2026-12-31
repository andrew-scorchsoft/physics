# Blind calculation: the reduced one-instanton superintegral with constant D3 flux

31 December 2026. Done without opening `../d367` or its history. Read beforehand: `../d309/README.md` (sections 1 to 4 and the start of 5), `../DIRECT.md`, and Sen–Wang–Yin (SWY) arXiv:2602.21281v1, eqs (2.14)–(3.16).
Check: `python check_blind.py` (numpy, scipy, sympy; about 15 s, one thread, nonzero exit on failure).

**Status.** These are exact statements about the finite-dimensional light-mode integral. They are not a computation of the string coefficient: whether the string vertices belong to this class, and keep the shifted symmetry of section 3 at relative order sqrt(g), is not derived here. Nothing here has met the repo's bar. No literature search was made and no specialist has checked it.

Notation: r=|W|, j=|J|, x=j²/4, Z0=∫exp(-r²+J·W)d³W=π^{3/2}e^{x}, P(n)=p0+p1 n+p2 n², phi=Z1/Z0, m2=16/(5√π).

## 1. Finite flux (task a). PROVED

Summing the D309 moments gives Z1=π^{3/2} Σ_n P(n) x^n/Γ(n+3/2), hence

    phi(J) = (2/j)[P(-1/2) + p1 j²/4 + p2 j⁴/16] erf(j/2) + (e^{-j²/4}/√π)[p1 - p2/2 + p2 j²/4].

Large j: **exactly three power terms**, then exponentially small terms:

    phi = k0 j³ + k1 j + k_{-1}/j + E,
    k0 = p2/8,   k1 = p1/2,   k_{-1} = 2P(-1/2) = 2p0 - p1 + p2/2,
    E ~ -e^{-j²/4} Σ_{n≥1} P(-n) (4/j²)^n / Γ(3/2-n) = -4P(-1) e^{-j²/4}/(√π j²) + ...

The map (p0,p1,p2)→(k0,k1,k_{-1}) is triangular with |det|=1/8, so it is **invertible**. The first three saddle orders therefore carry all the information in the class, including the four-source number P(2)/3.

Why it stops: phi=e^{∇²/4}f at W=J/2, with J inside f held fixed. Every term of f is polyharmonic away from W=0 (∇⁴r, ∇⁶r³ and ∇²(1/r) are delta functions). All loops beyond two vanish, and E is what those delta functions at W=0 give.

Powers of g. With W=√a W_phys, J=J_phys/√a, a=g/(16π³), the leading exponent is j²/4=4π³J_phys²/g, and √g·phi contains

| term | g and flux dependence | order about W=J/2 | in terms of the vertices |
|---|---|---|---|
| √g k0 j³ | (16π³)^{3/2}(p2/8) \|J_phys\|³ / g | classical (disk) | (B+2C+4E)/8 |
| √g k1 j | 2π^{3/2} p1 \|J_phys\| g⁰ | one loop | (A+3B+2C+2D+2E)/2 |
| √g k_{-1}/j | k_{-1} g / (4π^{3/2}\|J_phys\|) | two loops | A+3B/2-C-2D+2F |
| √g E | e^{-4π³J_phys²/g} × g^{3/2}/J_phys² at leading order | not in the saddle series; region W=0 | P(-1)=F-2D+2E first |

J_phys is normalised by the exponent -aW_phys²+J_phys·W_phys. A geometric (Dirac–Born–Infeld) flux held fixed as g→0 corresponds to fixed J_phys; each canonically normalised photon carries √g.

## 2. What termination and smoothness prove (task b)

**FALSE as stated.** phi is a power series in J², so it is always smooth in the vector J in this class; smoothness adds nothing. "No inverse powers" is the single condition P(-1/2)=0. Counterexample: f=r-1/(2r) has p0=1/2, p1=1, p2=0 and

    phi = (j/2) erf(j/2) + e^{-j²/4}/√π,   δM_2/M_2 = (5/6) m2 ≠ 0.

It is smooth and has only the |J| term up to exponentials. The exponentials repair the cusp of |J|.

**PROVED (corrected statement).** If phi=k0j³+k1j *exactly* (E≡0) and phi is smooth in the vector J, then k0=k1=0 and phi=0, because a smooth rotation-invariant function has only even powers of j. This does not need the polynomial class. Inside the class E≡0 alone suffices: it forces P(-n)=0 for all n≥1, so P=0.

**What E can be.** Near J=0, E must equal (smooth even function) - k0j³ - k1j; nothing else is fixed. So E cannot vanish if (k0,k1)≠0, and any smooth even decaying E is allowed if k0=k1=0. Examples:

- E=cJ⁴e^{-J²/4}: here Z1=π^{3/2}cJ⁴, a contact term from ∇⁴δ³(W). It gives δM_2/M_2=32c with every loop coefficient zero.
- f=e^{-r²}: E=2^{-3/2}e^{-J²/8}, an ordinary density with a second saddle at W=J/4.

**PROVED (classification).** Let ρ1 be the rotation-invariant first-order density: a finite-order distribution near W=0, bounded by a Gaussian at large r. Suppose Z1=Z0(k0j³+k1j)+C(j) with C polynomially bounded for real j→∞. Then Z1 is the class result with p2=8k0, p1=2k1, p0=k1-2k0, plus a polynomial in J². If ρ1 is locally integrable (no delta function at W=0), the polynomial is absent.
Proof: subtract the class density. The difference G(j) is entire and even, polynomially bounded on the real and imaginary axes, with |G|≤C(1+|j|)^N exp[(Re j)²/4b]. For arg j=π/2-δ compare with exp[(tanδ/8b)Im(j²)] and apply Phragmén–Lindelöf in the sector 0≤arg j≤π/2-δ, whose opening is below π/2; then δ→0. So G is polynomially bounded everywhere and is a polynomial. Its density is supported at W=0. ∎

So the missing hypothesis is control of W=0 *and* k0=k1=0, or an exact identity that gives E≡0 (section 3).

**Meaning of E.** Terms e^{-J²/4}×powers of 1/J come from W≈0, where the leading weight is 1 instead of e^{J²/4}. This is where the Higgs branch meets the Coulomb branch: the instanton is not dissolved in the flux. There w=0, chi is unlifted, and the mixing w·lambda·mu no longer lifts the 8 lambda, so a true contact term at W=0 has to absorb lambda⁸ by other vertices. No perturbative order about the flux saddle sees it.

## 3. The superintegral and its eight supersymmetries (task c)

Let Δ=D-F and

    S_h = χ² w̄w + 2iχ_a μ̄Σ^aμ + i(μ̄^A λ^α_A w_α + μ^A λ^α_A w̃_α) - iΔ·W,    w̃_α=ε_{αβ}w̄^β,
    Z(F) = ∫ d³D e^{-D²/4} I(D-F),    I(Δ)=∫ d⁶χ d⁸λ d⁴w d⁸μ e^{-S_h}.

The D integral gives e^{-W²-iF·W}, so J=-iF: a real J is an imaginary shift of the D contour.

**Transformations.** Linear supersymmetry gives δλ=Dσξ and δΛ=Fσξ. A common shift of (λ,Λ) by -Fσξ, which is the supersymmetry broken by both branes, leaves Λ=0 fixed. Up to rescaling ξ, with ξ_{αA}=ε_{αβ}ξ^β_A:

    δw_α = ξ_{αA}μ^A,                 δw̃_α = ξ_{αA}μ̄^A,
    δμ^A = -(i/2)χ_aΣ̄_a^{AB}ξ^α_B w_α,   δμ̄^A = +(i/2)χ_aΣ̄_a^{AB}ξ^α_B w̃_α,
    δχ_a = (1/4)ξ_{αA}Σ̄_a^{AB}λ^α_B,     δλ^α_A = -(D-F)_c (σ_c)_β^α ξ^β_A,   δD=0.

**PROVED (exact component algebra).** δS_h=0 term by term in a Grassmann polynomial algebra for all eight ξ and arbitrary Δ, and the covariant ansatz has no other solution. δD=0, so D²/4 is invariant. No component varies into itself, so the divergence is zero. δ²χ=δ²λ=0, and δ² acts on w, w̃ as the U(1) rotation with parameter ∝ξξΣ̄·χ. (Closure on μ was not needed or checked.) The unshifted δλ=Dσξ fails when F≠0.

**Fixed points** (generic ξ, real χ): D=F and χ²|w|²=0. Hence either χ=0 with any w, or w=0 with any χ.

**PROVED: I(Δ)=8π⁷ δ³(D-F)** in SWY's measure.

- The λ,μ integral is (w̄w)⁴, independent of χ. With u=χ² and d⁶χ→(π³/2)u²du,
  I(Δ)=(π³/2)∫₀^∞ du u² ∂_u⁴[4π²/(u²+Δ²)].
- For Δ≠0 the integrand is ∂_u(u²g'''-2ug''+2g'), g=4π²/(u²+Δ²), which vanishes at u=0 and ∞. So I=0.
- For real J the pole is at u=|Δ|. The integrand is still a total derivative, so the residue is zero and any contour round the pole gives 0.
- Equivalently ∂_u⁴g=∇_Δ⁴g. Integrating u² first with a cutoff leaves -(π/4)|Δ|·4π²·π³ plus a constant, and ∇⁴|Δ|=-8πδ³ gives 8π⁷δ³. Smearing with exp(-tΔ²) confirms 8π⁷ at two widths.
- The support is at χ→0, w→∞ (Higgs branch); the surface term at χ→∞ is zero.

Therefore Z(F)=8π⁷e^{-F²/4}=8π⁷e^{J²/4}, the full leading answer.

**Ward derivation (PROVED).** Apply δ to λ^α_A h(D)e^{-S}: the total derivative gives ∫(D-F)_c h(D) e^{-S}=0 for every h. So any deformation that keeps a divergence-free odd symmetry with δD=0 and δλ=(D-F)σξ (up to an invertible factor depending on D and F), and has no surface term, still has I'=c'(F)δ³(D-F) and Z'(F)=c'(F)·(D-only weight at D=F). There is then no exponentially small remainder at all.
S_h is invariant under the scaling w→s^{1/2}w, χ→s^{-1/2}χ, (D,F)→(D,F)/s with matching weights for the fermions; only D²/4 is not. The six terms of f all have odd weight under W→sW, J→J/s. If the vertices before the D integral also have odd weight (an assumption about how f is lifted), c'(F) and any D-only term at D=F contribute only odd powers of |F| at first order. Smoothness in the vector F then kills them. This is the hypothesis missing in section 2. **Conditional consequence:** if the string light-mode action and measure keep such a symmetry at relative order √g, with analytic D and F dependence and no W=0 surface or contact term, the half-order response in the class vanishes. That premise is the open part (CONJECTURE).

## 4. Three kinds of deformation (task d). PROVED in the class, checked numerically

δM_n/M_n is obtained by quadrature of Z1 on a circle in complex |J|, independently of P(n).

| deformation | symmetry | δM_0/M_0 | δM_2/M_2 |
|---|---|---|---|
| Taub-NUT, V=1/r+c, D and J coupled to the moment map, full multiplet | deformed δ kept at F≠0 (KNOWN gauged hyperkähler model) | 0 | **0**, also at finite c (V·V⁻⁴·V³=1) |
| redefinition of w in action, measure and source, (4,-2,1,0,0,0) | conjugate of δ | 0 | **0** |
| same redefinition, source left linear, (4,-2,0,0,0,0) | conjugated linear one at F=0 only | 0 | -4 m2 = -7.2216 |
| nonlinear source r J·W alone, (0,0,1,0,0,0) | undeformed linear one at F=0 only | 0 | +4 m2 = +7.2216 |
| mass term A r | none | A·2/√π | A m2 = 1.8054 A |
| Taub-NUT without its fermion partner | broken | nonzero | 4c m2 |

Only deformations with a symmetry that survives at nonzero flux give zero. Supersymmetry at zero flux fixes just one of three numbers, p0=0. The third and fourth rows cancel each other, so it is the match between source and action vertices that decides the answer.

## 5. What would decide the physical question

1. k0 (disk) and k1 (annulus plus one-loop vertices) in constant finite flux: are the cubic |F|³/g and one-loop |F| terms zero? If both vanish, phi=(2p0/j)erf(j/2) and δM_2/M_2=p0 m2/3, so one number, the two-loop one, remains. No calculation about the saddle at these two orders can fix it.
2. Does the shifted transformation δλ=(D-F)σξ extend to the string vertices at relative order √g with the right source terms? A single vertex pair tests it: a sextic B with no matching C of ratio B:C=-2:1 (modulo the other redundancies) breaks it.
3. Is there a light-mode contact term at W=0 that absorbs lambda⁸? Loop expansions about W=J/2 cannot exclude it, although it enters the four-source amplitude directly.
