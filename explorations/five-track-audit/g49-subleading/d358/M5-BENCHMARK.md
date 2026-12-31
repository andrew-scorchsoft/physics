# D358: the wrapped-M5 protected benchmark and its domain

31 December 2026. Native OpenAI Dot calculation. **Known protected result reproduced; a conditional diagnostic, not a calculation of the unprotected four-photon instanton correction.** These derivations have not been reviewed by a specialist. Four-photon source matching and contributions from outside the one-loop polynomial-moment class remain missing.

## 1. Starting from the geometry, not the divisor sum

I opened the original TeX for [Compagnin, Kim, Schachner and Schreyer, arXiv:2612.27028v1](https://arxiv.org/html/2612.27028v1), specifically §§2.3–2.4, 3.1–3.3, 4.1, 6 and Appendices C–D. In the first derivation I used their lattice Gaussian and no G49 prediction. Only after deriving the Fourier coefficients did I inspect [G49](../../../../papers/gravity/gravity-49/README.md), the all-k proof and [D345's dual-disk benchmark](../d345/DUAL-DISK.md).

In the paper's unit-period torus conventions, write the complex structure as x+iy, y>0, and v=v0. The torus metric is v/y times the matrix [[|tau|²,x],[x,1]]. Its inverse gives the squared KK mass 4π²|m−tau n|²/(vy). The M5 projection leaves eight fermionic zero modes and four continuous non-compact Euclidean loop momenta. In the R² example each of the two graviton vertices uses two spin bilinears containing four fermions in total, with no loop momentum, so the eight modes are saturated. The two integrated vertex positions give T², the Gaussian over the four continuous momenta gives 1/(4π²T²), and the overall proper-time measure is dT/T. Thus the scalar multiplying their tensor K is precisely the protected integral, (2.66), (3.18)–(3.19),

    I00 = ∫_0^∞ dT/T S(T),
    S(T) = Σ_(m,n) exp[−2π² T |m−tau n|²/(vy)].

The source defines K_R²=(1/4096) t8 R² in this convention. This derivation calibrates the scalar lattice factor, and takes the cited K_R² identity as input; it does not duplicate the full gamma-matrix tensor calculation.

Poisson-transform in **one** lattice coordinate m, not both. The real square in the original Gaussian is (m−nx)², and the remainder is n²y². The result, with a dummy-index sign chosen to give the positive Fourier phase, is

    S(T)=√(vy/(2πT)) Σ_(d,n) exp[−a_n T−b_d/T] e^(2πi nd x),
    a_n=2π² y n²/v,   b_d=vy d²/2.

For any fixed nonzero Fourier charge k, the divisors d and n satisfying nd=k form a finite set; no UV or IR regulator is required in the integral for this charge. For n,d nonzero, use

    ∫_0^∞ T^(−3/2) exp(−aT−b/T) dT = √(π/b) exp(−2√(ab)).
    2√(a_n b_d) = 2π y |nd|.

The square root of the measure cancels √b_d, leaving precisely 1/|d|. For each divisor d>0 of |k|, the sign-paired possibilities (d,n) and (−d,−n) give equal contributions. Consequently

    [e^(2πikx)] I00 = 2 σ_(−1)(|k|) exp(−2π|k|y)    (k≠0)
    σ_(−1)(k)=Σ_(d|k,d>0) 1/d.

The completed finite coefficient E0 is I00/2 after the known neutral scheme-independent log and local subtraction are distinguished. Its coefficient on q^k (k>0) is exactly σ_(−1)(k): 1, 3/2, 4/3, 7/4, 6/5, 2 at k=1,...,6. There are **no inverse-y corrections of any power** to the protected nonzero-mode function itself, because K_(1/2)(2πky) is exactly the exponential times the leading square root. Any overall external-frame factor must be stripped in making this statement. This agrees with equations (3.22)–(3.24), not inferred from the G49 result.

## 2. Zero charge and absolute normalisation

For comparison with the paper's equation (3.22), one may insert T^ε as an analytic regulator after separating the two singly Poisson-resummed nonzero zero-charge sectors. The d=n=0 term in the single-resummed description is scaleless and must be handled separately from the finite terms, consistent with isolating the local UV zero winding by the double-resummed prescription. The two meromorphic pieces are

    n≠0,d=0:
      2√(vy/(2π)) Γ(ε−1/2) (2π²y/v)^(1/2−ε) ζ(2ε−1)
      → πy/3,

    n=0,d≠0:
      (2/√π)(vy/2)^ε Γ(1/2−ε) ζ(1−2ε)
      = −1/ε + γ_E − log 2 − log(vy) + O(ε).

Each meromorphic piece is computed in its domain of integral/sum convergence and then analytically continued; there is no claim of a common convergent unregulated sum. The first uses ζ(−1)=−1/12 and Γ(−1/2)=−2√π. The second uses ψ(1/2)=−γ_E−2log 2. After the prescribed pole and tau-independent constants are removed, the result is

    E0(τ) = π y/6 − (1/2)log y + Σ_(k≥1) σ_(−1)(k)(q^k + qbar^k)
          = −(1/2)log(y |η(τ)|⁴),

where qbar here denotes exp(−2πi conjugate(τ)). This is modular: the logarithm is the neutral light-threshold effect of the 1PI coupling, distinct from the local UV subtraction at zero dual winding.

Appendix C, using the paper's t8 Ricci-flat identity, matches the scalar factor on the disk: N_Γ * 32768/(24576π)=−π²/48, giving N_Γ=−π³/64. This reproduces the paper's algebra and its resulting protected normalisation, **not** an independent derivation of the path integral measure or of that t8 tensor. The one-loop scalar determinant and protected benchmark are now pinned in both normalised and absolute conventions.

## 3. What neutral one-loop polynomial KK moments can and cannot do

This algebra gives a useful way to screen an attempted four-photon extrapolation. Let a torus-neutral moment have L=M=r≥0 and an even number N of continuous loop momenta, after the relevant normalised external field factors have been stripped. Put P for the number of integrated worldline vertices and define p=P−2−N/2 plus any *integer* shift from a Taylor expansion in worldline separations (T scales with a dimensionless time fraction). Set s=p−r. Removing the potentially massless zero momentum separately, in a convergent domain Re(s)>1, the corresponding proper-time Mellin moment is

    J_(r,p) = ∫_0^∞ dT T^(p−1) Σ' (p_z p_zbar)^r e^(−2T p_z p_zbar),
    p_z p_zbar = π² |m−τn|²/(vy),

    J_(r,p) = 2^(−p) Γ(p) (v/π²)^s E(s,τ),
    E(s,τ) = Σ' (y/|m−τn|²)^s.

With the paper's completed convention E*(s)=Γ(s) E(s)/(2π^s), this becomes the concise exact formula

    J_(r,p)=2^(1−r) (v/(2π))^s Γ(r+s)/Γ(s) E*(s).

Continue meromorphically, performing the massless and local UV subtractions appropriate to the chosen observable before using any finite term. For the protected homogeneous relation P=2+N/2+r (paper App. D), p=r+ε and s=ε. Then E*(ε)=E*(1−ε)=−1/(2ε)+O(1). For r=0 this is the R² scalar factor above. For every r≥1,

    Γ(r+ε)/Γ(ε) = ε(1+ε)...(r−1+ε),
    finite J_(r,r) = −(r−1)!/2^r.

Equivalently subtract the zero-winding term from the ordinary heat trace, F(T)=S(T)−v/(2πT). At T→0 all nonzero dual windings are exponentially small, F(0)=0; at T→∞ F(∞)=1 and T^j F^(j)(T)→0 for j≥1. Since each conjugate pair is (−1/2)∂_T on the heat kernel,

    J_(r,r) = (−1/2)^r ∫ T^(r−1) F^(r)(T) dT
            = −(r−1)!/2^r.

The published r=1 and r=2 constants, −1/2 and −1/4, are special cases. This elementary all-r extension is a test for calculations, not a claim that any new physical higher derivative vertex obeys this grading. In particular, no neutral conjugate-pair moment of this protected homogeneous type can supply any nonzero Fourier contribution.

More generally, applying Poisson plus a Mellin integral gives the nonzero Fourier coefficient of the completed series (paper §3.3):

    E*_k(s,y) = 2 σ_(2s−1)(|k|) |k|^(1/2−s) √y K_(s−1/2)(2π|k|y).

Under large-y asymptotics K_ν(z) ∼ √(π/(2z)) e^(−z) Σ_(j≥0) b_j(ν) z^(−j) with the usual coefficient
b_j = Π_(l=1,...,j)(4ν²−(2l−1)²)/(j!8^j). The factor √y cancels z^(−1/2): **each such term has an ordinary integer inverse-y expansion after the instanton exponential.** For positive integer s the Bessel polynomial terminates; at other integer s one can use the functional equation or K symmetry. For fixed noninteger s the integer-power asymptotic series still exists, though generally not finite.

Conditional conclusion: a *finite* combination of these neutral one-loop polynomial moments and integer-spaced external y-prefactors (relative to one common leading factor), with limits and subtractions controlled in the nonzero Fourier sector, cannot make a relative y^(−1/2)=√g_B contribution. This parity statement is about a precisely restricted one-loop ansatz. It does not imply the four-photon coupling is given by such an ansatz, and arbitrary noninteger explicit y-prefactors or nonuniform/infinite resummation can defeat the argument. Meromorphic continuation in one variable is not evidence that the physical threshold expansion interchanges with torus collapse.

## 4. Proper-time support diagnostic: why EFT control matters

The Poisson representation supplies a particularly transparent independent test of UV control. For fixed k≠0, write T=v u and define a=2π² y n², b=y d²/2 for one divisor pair nd=k. The rescaled positive amplitude factor is proportional to

    u^(−3/2) exp(−a u − b/u).

The saddle of the exponent is u*=√(b/a)=|d/n|/(2π) (the u^(−3/2) weight shifts the precise peak, not this scale). Therefore a physical lower proper-time cut T_cut with L=T_cut/v gives a fractional remaining contribution bounded by

    f_(T≥T_cut) ≤ [√b/(√π a)] L^(−3/2) exp(−aL + 2√(ab)),

simply because u^(−3/2)≤L^(−3/2) and exp(−b/u)≤1 in the tail while the whole integral is √(π/b)exp(−2√(ab)). This is also valid for each sign-paired divisor and for any finite fixed charge by positive summation.

Accordingly at fixed tau as v/ℓ_P²→0, all of the nonzero-charge coefficient of this point-particle expression lies **below** the fixed lower proper-time cut T_cut=ℓ_P² (using common eleven-dimensional units). Equivalently for any bounded smooth high-energy suppression factor that tends to zero at T/ℓ_P²→0, dominated convergence in each u integral eliminates the fixed-charge coefficient. The factor v used to convert the M5 density to the D3 coefficient cancels from the fraction.

The omitted finite nonzero-winding contribution is not the zero-winding local UV divergence discarded in §4.1. The paper's no-fractional-perturbative-IIA-power argument for a *local* Planck-scale counterterm doesn't establish absence of this finite sector or give its higher-derivative vertex. The protected answer agrees because the protected prescription yields the full lattice integral and has an independent known string benchmark. The diagnostic does **not** deny that an exact BPS or UV-complete calculation can determine finite short proper-time effects. It identifies the need for such input when applying low-energy M5 worldvolume EFT to an unprotected coupling. This estimate was proposed independently by the root Dot agent and derived and numerically checked here.

## 5. How to attempt the actual unprotected four-field problem

The companion [arXiv:2612.31208v1](https://arxiv.org/abs/2612.31208v1) equation (3.21) and D345 identify the opposite-helicity derivative quartic target, nonzero only when the four photon factors have mixed chirality; curvature/three-form bulk vertices from the protected calculation are **not** its external field insertions. Matching just their tensor contraction or a pure chirality background cannot fix its coefficient. SWY §5 explicitly gives the independent local six-point D-term that removes the usual protected modular equation. G49's conditional leading all-k divisor sum, while numerically matching E0 Fourier ratios, does not supply that missing higher-order vertex.

A concrete route is to build the response to the compactified M5 chiral worldvolume tensor with both torus components (the D3 Maxwell external sources, tied by self-duality), derive the corresponding KK-state response vertices before imposing the protected zero-mode truncation, then check whether the appropriate eight-derivative neutral four-field amplitude can be treated as a finite combination of moments of the form in §3. The torus-to-IIB limit, physical source map, analytic 1PI subtraction, higher interactions and the full weighted tower must be independently established. Normalisation and mixed-polarisation tests belong before any extrapolation. §§2.4, 3.1 and 6 of the wrapped-M5 paper explicitly compute induced background-*bulk* couplings, retain only the leading plane-wave term at the protected order and discuss higher derivatives/higher loop computations as future work. They do not supply this worldvolume response action.

The UV support diagnostic shows why simply calculating additional terms from the massless M5/dimensionally reduced quadratic action at large proper time is not independently controlled at fixed charge in the shrinking-torus limit. Any proposal must reproduce the protected nonzero coefficient despite this support and then demonstrate an analogous control or complete finite source construction for D⁴F⁴. A worldline calculation must also justify uniformity for its higher momentum expansion and sums. Absence of a half-power in one Bessel block is not absence in the full amplitude. The first needed independent input is the actual normalised four-field unprotected KK-state form factor or a protection theorem for the nonzero-winding short-proper-time contributions, not another protected lattice computation. If no such input can be found, do not assign a physical correction from this route.

## Reproducibility

Run:

    python check_d358_m5_benchmark.py

using NumPy, SciPy, mpmath and SymPy. It compares 54 fixed-charge one-Poisson integrals in a variable centred at the saddle with exact rational divisors, performs a separate 48-angle DFT of the difference of the original and double-resummed heat traces with zero modes removed (4 positive Fourier coefficients, no use of the single-resummed divisor sum in the numerical integral), checks four modular S cases, two high-precision regulated zero-mode limits, the protected normalisation algebra, eight diagonal limits, 21 exact half-integer-Bessel polynomial cases and two noninteger asymptotic cases, and checks 36 scaled proper-time tail integrals. Both methods agree for the nonzero protected modes. The nonzero Fourier difference is finite before subtraction; numerical agreement does not prove any of the unprotected assumptions.

**Status labels:** Protected R² result and first two diagonal moment identities: KNOWN, confirmed. General Mellin screening formula and conditional integer-power diagnostic: exact mathematics under the stated assumptions; elementary use of known Eisenstein/Bessel identities, no novelty claim. Proper-time support/tail bound: exact for this lattice block; no assertion that an actual string term is omitted. Full D⁴F⁴ value and the physical selection rule: UNDETERMINED.
