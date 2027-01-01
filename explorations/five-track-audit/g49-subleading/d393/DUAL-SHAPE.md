# D393 — fixed-Planck physical dilaton as a torus shape mark and a compact flux test

1 January 2027. Native Dot work complementary to D390's actual open–closed marked gluing. **No full physical source identity, E=0 result, or specialist review.** This supplies exact kinematic/normalisation checks and an actual calibrated long-tube identity, and rules out two tempting shortcuts to physical protection. The usefulness is to narrow the independent radius route to the genuinely dynamical source contacts and the appropriate light tower; it does not substitute an arbitrary modular ansatz or a supergravity truncation for the D3 amplitude.

## 1. Fixed-Planck IIB dilaton is exactly an area-preserving shape tangent

Use the asymptotic common physical units of SWY and D391 TARGET-SCALE, ignoring their inessential fixed numerical Planck normalisation. Let `l_B=M^-1`, `l_s²=α′=√y l_B²`, `y=e^(-Φ_B)`. Compactify a **transverse** spatial direction orthogonal to hard and soft momenta, with physical radius `R_B=ρ l_B` fixed during both marks. Its dimensionless string radius is `r_B=R_B/l_s=ρ y^-1/4`. With α′ held as a conventional constant instead, the same dimensionless relation follows from the change of the string metric at fixed Einstein metric. Do not set the *dimensionless string radius* fixed when varying `y` at fixed physical radius.

Buscher T-duality gives `r_A=1/r_B`, `g_A=g_B/r_B=ρ^-1 y^-3/4`. In M-theory Planck units the two lift radii at zero axion are

    R9/l_p = r_A g_A^-1/3 = ρ^-2/3 y^(1/2),
    R11/l_p = g_A^(2/3) = ρ^-2/3 y^(-1/2),
    v := R9 R11/l_p² = ρ^-4/3,
    R9/R11 = y.

This follows independently from Schwarz [1307.5795v1](https://arxiv.org/pdf/1307.5795v1) equations (1), (3), (6)–(8): `l_B^4=l_p^6/A`, `l_p^3=l_B^4/R_B`, `(A/l_p²)^3=(l_B/R_B)^4`, where the torus physical area is `(2π)^2A`. Green–Gutperle–Vanhove (GGV) [hep-th/9706175v2](https://arxiv.org/pdf/hep-th/9706175v2) (13) gives the same relation in the sigma-model radius. The earlier [D358 D0-DUAL](../d358/D0-DUAL.md) gives the fixed string-unit radius relation, the D0 wrapping phase and matched D4-to-D3 canonical gauge coupling. Our point is to keep the *physical* IIB radius and the gravitational scale fixed, as the dynamical source comparison requires. Then all of `l_B,l_p,R_B` and the nine-dimensional Planck scale are fixed under the shape tangent, and the wrapped M5 tension `(2π)^2 A T_M5=T_D3` is independent of the shape. There is no extra radion/volume derivative at first order.

At general axion `x`, choose the dimensionless metric

    H(x,y;v) = (v/y) [[1,x],[x,x²+y²]],   det H=v².

For an appropriate integer basis of momenta the compact mass is proportional to `[(m−n x)^2+n² y²]/(v y)`. Direct differentiation confirms that the Einstein-reduced shape kinetic metric is the standard hyperbolic one: `(1/4)tr[(H^-1 dH)^2]=(dx²+dy²)/(2y²)` at fixed `v`. Real dilaton tangent `D=y∂_y` is a unit orthonormal direction for the metric `(dx²+dy²)/y²`, and along `y(t)=y exp(t)` it is a geodesic at fixed `x`. The shape tangent has trace zero in the internal orthonormal frame and no lower-dimensional graviton trace. Physical canonical wave normalisations remain the factors fixed by the common Einstein kinetic action; we use dimensionless marks `D` and the canonical external four-photon normalisation. The compact IIA Wilson line is the shear `x`, as D358 and D389 already checked.

### Nonlinear contact required even for a traceless metric wave

At `x=0`, a finite **geodesic** radius variation is `G_g=diag(G11 exp(-t), G99 exp(t))`. In contrast the superficially area-preserving *linear* path `G_l=diag(G11 (1−t),G99 (1+t))` satisfies

    v_l=v sqrt(1−t²),   log(y_l/y)=atanh(t).

Thus for any smooth scalar coefficient `F(v,y)` in one common lower-dimensional frame,

    F_g′(0)=F_l′(0)=D F,
    F_g″(0)=D² F,
    F_l″(0)=D² F−∂_log(v) F.

Omitting the `G_g″(0)=G_0` contact adds an independent volume derivative to the real double-minus-single diagnostic even though the linear tangent and its trace are correct. The formula compares already consistently normalised coefficients; if one changes the lower metric or external fields when varying volume their derivatives must also be transported. At fixed `l_9`, `l_9^7=l_B^8/R_B` up to constants, so `v=(R_B/l_9)^(-7/6)`, and the missing volume derivative is `−(6/7) ∂_log(R_B/l_9)` on that family. The relation is exact, not an assertion of vanishing for the physical charged term as `R_B→∞`. As a known adjacent benchmark GGV (2),(12) has `h=v^-1/2 f_{3/2}(τ)+(2π²/3)v` in their 11D transverse-metric frame; the volume derivative in that coefficient is visibly nonzero. No transfer of its absolute lower-dimensional Weyl factors to the brane amplitude is claimed.

The same point can be seen without M-theory. In standard string variables Buscher gives `Φ_A=Φ_B−log r_B` and the common reduced string dilaton `Φ_9=Φ_B−log(r_B)/2=Φ_A−log(r_A)/2`. Along the physical shape geodesic, relative variations are `δΦ_B=−t`, `δlog r_B=−t/4`, `δΦ_A=−3t/4`, `δlog r_A=t/4`, and `δΦ_9=−7t/8`. All of these log coordinates are affine. A linear string metric perturbation `Gzz/Gzz0=1−t/2` without its geodesic seagull `+t²/8` instead gives `δlog r_B=−t/4−t²/16+...`, `δΦ_A=−3t/4+t²/16+...`. The physical coupling shift is then wrong at second order. This is a **coordinate/source calibration**, not the SFT physical dilaton theorem. D393's independent literature scout found a related actual bosonic torus-SFT phenomenon in Maccaferri–Ruffino–Vošmera [2408.00658](https://arxiv.org/abs/2408.00658) §2.3; the string-theory coupling inferred from a pure matter deformation can change at second order. Its detailed derivation is in the parallel source report; we do not import bosonic SFT into type II.

## 2. Actual free compact mass vertices, second source contact, and the missing light tower

For one torus KK field in a fixed compact-coordinate basis, write its squared mass `b=(u+v0)` at a base `x,y` with `u` proportional to `y n²/v`, `v0` proportional to `(m−nx)²/(v y)`. Use `v0` here for a mass contribution, not the area. The geodesic mass is **exactly** `b(t)=u exp(t)+v0 exp(-t)`, so `b′=u−v0`, `b″=b`. This follows directly from the kinetic term in a shape-metric zero-mode background with fixed determinant and lower Einstein metric. The actual action gives a one-shape squared-mass vertex `b′` and a two-shape local seagull `b`; the Wick factors for labelled insertions are obtained by differentiating the quadratic action. With Euclidean denominator `P=p²+b` the zero-tangent-momentum marked propagator and double mark are therefore

    D(P^-1) = −b′/P²,
    D²(P^-1) = 2 (b′)²/P³ − b/P²,
    (D²−D)(P^-1) = 2 (u−v0)²/P³ − 2 v0/P².

Both orderings and the actual contact are necessary. For instance at `u=v0>0` one-mark vertices vanish but the two-mark seagull is nonzero; a prescription computing only two separate one-soft attachments fails even in this entirely regular block. This applies to the free scalar kinetic denominator, and to any ordinary covariantly transported KK state denominator with that mass, not to the complete spinning/tensor numerator or physical open–closed quartic multiplet vertex. For a finite regulator, a local common action and no exceptional field transport, repeated ordinary variations on **all** vertices, lines and measure reproduce the zero-momentum derivative by differentiation. For gapped KK modes at fixed positive area, with a fixed proper-time UV cutoff, the whole massive lattice sum is smooth in sufficiently small Euclidean external momenta (locally uniformly bounded inverse eigenvalues, Gaussian large-momentum suppression), so its internally marked zero-wave limit agrees with this derivative. The lower-dimensional zero modes, external emissions/recoil, UV cutoff removal and spin/source matching are separate.

Crucially the full M/IIB theory contains another light tower. De Wit, Lüst et al. [hep-th/9908169](https://arxiv.org/pdf/hep-th/9908169) eqs (16),(17) give the BPS mass in the compactified theory (with T_M2 and area convention as stated there):

    m_BPS = (v y)^(-1/2) |q1−τ q2| + v T_M2 |p|

in 11D Planck units, with common fixed-Einstein scale factors independent of shape. The first term is the torus momentum doublet (IIB string winding), the second the full-torus M2 wrapping singlet (IIB momentum). See also Schwarz (6)–(8), and the same paper's BPS-multiplet discussion: in the IIB description KKB are momentum and KKA winding. In absolute common units at fixed `l_B`, `l_p=l_B ρ^-1/3`, the rectangular radii are `R9=l_B ρ^-1 y^1/2`, `R11=l_B ρ^-1 y^-1/2`; the wrapped membrane mass is `A/l_p³=1/R_B`. Therefore the nonzero torus-**momentum** KK modes of the formal M5 bubble grow heavy as `ρ→∞` at fixed `y`, while the **wrapped M2** singlet tower becomes a light continuum. A fixed-area gapped KK loop proof cannot bound the latter or the UV part of the first tower. On the BPS mass formula alone the pure wrapped tower is strictly independent of both `x,y` at fixed area: `(D, D²) m_BPS=0` for `q1=q2=0`, so it has **no direct shape-mass vertex/seagull**, despite its gap closing. Equivalently all IIB free momentum propagator masses `n²/R_B²` remain invariant under the D393 shape marks at fixed physical circle and Planck scale. This does not exclude spin connections, interactions or independent shape-dependent local vertices of that tower, or other non-BPS states. It only removes the changing *free mass* mechanism and identifies the continuum that a complete calculation must transport. This is a genuine physical distinction, not merely the M5 heat-kernel estimate.

## 3. Why a higher-dimensional gravitational soft Ward does not close the marks

A locally constant traceless torus deformation can be generated on the cover by `ξ^a=(1/2)h^a_b z^b`, but this vector field is not periodic unless its linear part vanishes (discrete modular transformations are not infinitesimal gauge variations). Thus a constant shape-modulus zero mode is not BRST-exact as a globally allowed diffeomorphism. The torus-neutral graviton is a lower-dimensional scalar, not an ordinary pure-gauge longitudinal external graviton. Marotta–Verma [1911.05099v2](https://arxiv.org/pdf/1911.05099v2), §§1,3.2, discusses compactification of the subleading gravitational soft theorem, and explicitly notes in §1 that all soft scalar operators can receive loop corrections; their scalar result (1.4) has compact-momentum derivatives. It does not calculate this wrapped-brane instanton source or give an all-loop fixed-charge, fixed-area scalar Ward in the shape channel. We can make the particular danger explicit using actual known compactified physics rather than a hypothetical unrelated local EFT:

* If one naively treats the universal *uncompactified* 11D graviton soft operator (S^{(-1)},S^{(0)}) as a complete compact scalar operator, choose a traceless pure internal polarisation ε_ab and four hard tangent gravitons with **all** compact momenta zero. Each leading factor has ε_ab p_i^a p_i^b; each subleading factor has ε_ab p_i^a q_ρ J_i^{bρ}. Both are identically zero, including the spin part. The soft shape graviton has q_a=0 and is a physical transverse state. The same naive argument would predict no order-q^0 local mark.
* Yet the actual **protected** compactified bulk R⁴ coefficient has nontrivial shape dependence, as calculated by GGV (12). In one common fixed-area transverse-metric chart its shape part is the nonconstant sum `f=Σ′ y^(3/2)/|m+nτ|³` up to their fixed normalisation, with leading cusp dependence `2ζ(3)y^(3/2)`, and a nonzero single shape derivative. This coefficient yields a genuine local scalar mark in the effective action (not a claim about generic loop tensor amplitudes). At y≫1 the derivative of the leading term already contradicts the naive absence of a mark. The torus-dependent part cannot be removed by a local 11D volume-only counterterm. Local zero-mode scalar kinetic and lower metric at fixed area do not introduce a compulsory tangent graviton pole cancelling the coefficient derivative. See also [D358](../d358/README.md) protected-vs-unprotected warning.

This is a check on an illicit *extension* of the soft theorem, not a contradiction of the cited compactification paper or of diffeomorphism invariance. Compactified torus shape changes labelled lattice masses and interactions also in loops: integer KK labels do not supply unrestricted derivatives with respect to continuous internal momenta. A suitable exact quantum background-source identity for the full compactified physical M5 amplitude could prove that the finite-wave mark is the shape derivative, but one cannot use the uncompactified soft operator alone to establish that identity. Also the finite-R D3 has less transverse rotational symmetry; D379's ten-dimensional supervertex classification must not be silently imported unchanged into the intermediate compact problem. We need a physical transport statement and controlled decompactification before combining either with D379.

## 4. Exact compact cylinder monopole and a uniform regular multi-tube flux bound

This is an independent extension of D391 ASYMPTOTIC-FLUX to the actual finite transverse-circle chart, with the known [D381 CHANNEL](../d381/CHANNEL.md) quadratic closed cylinder and the [D358 D0-DUAL](../d358/D0-DUAL.md) compact heat-kernel periodicisation. Let `L=2πR_B` and `r=|x_N|` be the length in the five noncompact normal directions; `z` is the compact normal direction. The full massless kernel of the known calibrated tube in six noncompact normals is `G6(R)=1/(4π³ R⁴)`. On `R⁵ × S¹_L`, use the actual sum of images

    G_L(r,z) = Σ_(j∈Z) 1/[4π³ (r²+(z+j L)²)²].

The two derivative components follow by differentiating the absolutely convergent image series for `r>0`. The unmarked compact zero-mode hard-source experiment integrates the entire circle. Hence for **every finite L** and `r>0`

    ∫_0^L G_L(r,z) dz = ∫_R G6(sqrt(r²+z²)) dz = 1/(8π² r³),
    Ω4 r⁴ ∫_0^L ∂_r G_L(r,z) dz = −1,      Ω4=8π²/3.

There is no volume factor missing: if using canonically normalised KK mode components in the reduced field convention, their `1/L` kernel and the matching circle integration give this same identity. The Fourier representation is

    G_L(r,z) = (1/L) Σ_n exp(2π i n z/L) (1+|2πn/L| r) exp(−|2πn/L| r)/(8π² r³).

For this calibrated cylinder, compact and noncompact transverse descriptions therefore carry *exactly the same* integrated massless pole flux. The IIB KK masses `2π|n|/L` in this representation are independent of `y` at fixed physical circle and M as §2 requires. Changing from a full tower to a truncated one can otherwise change the pointwise profile. The integrated monopole for a unit source is independent of L; if the source is a momentum-dependent recoil family, its total charge/density must be transported too. No claim that all hard source families are this unit periodic image.

### Periodicised short/long split of the known tube

For common proper-time upper cutoff `S>0`, periodicise the genuine short kernel

    G6_short(R;S) = ∫_0^S (4π s)^(-3) exp(−R²/(4s)) ds.

This is D381's actual cutoff `W=(1+R²/(4S))exp(−R²/(4S))` multiplying `G6`, with `S=π α′/(2δ)` in their open modulus convention. Integrating the compact coordinate first reduces to a 5D heat kernel exactly. Its area-weighted radial derivative at fixed S is

    Φ_short(r;S) := Ω4 r⁴ ∂_r ∫_0^L G_L_short dz
                 = −Γ(5/2, z_c)/Γ(5/2),   z_c=r²/(4S).
    Φ_long = −1−Φ_short.

Thus at fixed S the entire far monopole resides in the long complement; no unexplained new compact flux. If the cutoff is specified as a fixed dimensionless δ in D381's string units, then `D S=S/2` at fixed M (`α′∝√y`) and `D z_c=−z_c/2` at fixed physical r. The exact normalized cutoff-mark consequences are

    D Φ_short = − z_c^(5/2) exp(−z_c)/(2 Γ(5/2)),
    D² Φ_short = (5/2−z_c) z_c^(5/2) exp(−z_c)/(4 Γ(5/2)),
    (D²−D) Φ_short = (9/2−z_c) z_c^(5/2) exp(−z_c)/(4 Γ(5/2)).

All corresponding long derivatives have the opposite sign; they cancel identically before any large-radius or decompactification limit. If S is held as a physical fixed cutoff the derivatives of the normalized split profile instead vanish separately. The known cylinder coefficient itself has its own source marks; the equations are the explicit normalised Green-profile part which must multiply that coefficient with the product-rule contacts, not a numerical evaluation of the unknown scalar source. This is a real transport check at finite compact radius and nonzero separation, independent of six-BCC gluing. In particular taking the far limit of just the retained short part and declaring charge zero misses an entire physical monopole, regardless of compactification.

### Uniform bound as L grows for the regular product class

For `z` in a fundamental interval centred on the source, monotonicity in `|z+jL|`, isolating the nearest image and comparing the rest with the one-dimensional integral, gives an absolute constant C such that

    0<G_L(r,z) ≤ C [r^-4 + L^-1 r^-3].

One simple proof uses `|z+jL|≥(|j|−1/2)L` for `j≠0`, bounds the first of the positive terms by `r^-4`, and bounds the remaining decreasing series by `L^-1∫_0∞(r²+s²)^-2 ds`. Also `−∂_r G_L≥0`. For each integer `m≥2`, in the same-centre regular complete product class,

    |Ω4 r⁴ ∫_0^L G_L^(m−1) ∂_r G_L dz|
        ≤ sup_z (G_L^(m−1)) × Ω4 r⁴ ∫_0^L (−∂_r G_L) dz
        ≤ C_m (r^-4 + L^-1 r^-3)^(m−1).

It vanishes at noncompact normal infinity **uniformly for all L≥L0>0**, including decompactification. The same proof bounds derivatives on a short/long heat profile if both terms are kept in the physical decomposition, by positivity. For compactly supported displacements of centres, a far sphere of radius `r≫bound` can similarly be estimated with radial distances between `r−bound` and `r+bound`; general collective integration still requires the actual measure/tail assumptions of D391. This is the finite-circle analogue of its safe regular multi-tube asymptotic class. With `m=1` the normalized flux is exactly −1: replacing a decaying factor by an external plane wave or losing a compensating source contribution defeats the estimate. A q-dependent phase is bounded on real Euclidean normals, not automatically on a complex timelike continuation. This calculation excludes neither exceptional microscopic terms nor a mismatch of the full rotated scalar source; it demonstrates that periodicisation itself cannot generate extra monopole flux from these complete regular products. Conversely the compact sphere/torus topology does not eliminate the known single-pole flux.

## Scope and checks

Open issues are the actual interacting source transport through the compact UV/wrapped-state completion, the double mark metric and coupling contacts in the same physical Einstein family, and proof that the matched finite-wave limit and decompactification commute for the exceptional/microscopic sectors. Neither the geometric shape modulus, canonical free KK marks nor this exact periodicised cylinder establishes D389's averaged real-dilaton equality (or its real-axion Ward). Do not claim c_(1/2)=0 from them. The positive utility is to remove a spurious radion direction, exhibit the required second metric/Buscher contacts, distinguish the genuine light wrapped-M2 tower from the heavy formal momentum bubble, and show regulator conventions and compact normal flux are separately testable. This is scoped use of earlier and published mathematics/physics, not a priority or unification claim. No lab prediction.

Related repository searches for T-dual radius and torus area Einstein returned no exact text hit, and the nearest positive bridges were D358 D0-DUAL, D389 DUAL-CUT and D391 TARGET-SCALE/ASYMPTOTIC-FLUX. Primary PDFs consulted: Schwarz 1307.5795v1, Marotta–Verma 1911.05099v2, GGV hep-th/9706175v2, Abou-Zeid–de Wit–Lüst–Nicolai hep-th/9908169v3, and prior D358 citations. The independent D393 prior-source scout is screening wider literature. Reproducer `python -B check_dual_shape.py` checks the Buscher and BPS radius powers, torus metric and second-source identities, exact periodic Green normalization and flux, and numerical independent image versus KK kernel and cutoff integration. All physical caveats above are external to the finite mathematical tests.
