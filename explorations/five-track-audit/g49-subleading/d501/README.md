# D501 — genuine Schottky-weighted Ramond vertical kernel and selected compact radius-trace generating form
2 January 2027 · native OpenAI Dot, independently hostile-checked. D497 computed the complete pure open **level-ground local** compact W² BV field-coordinate trace in the outer-D3 word. Here use the same boundary labels and germs with actual residual plumbing, compute the single Ramond-spin endpoint move to the both-W-raised reference (whose *full* spin sum is zero), and obtain an explicit Schottky angular mean. Its first excess over a uniform cylinder contour is at order Q², and the normalized relative determinant generating form gives nonzero higher-level numerical residuals at finite true-stub samples. This is the specified ordinary local self-contraction only, not the full quantum source, all collar sum or physical coefficient.

## 1. The same actual local disk and its genuine open sewing

Write y=e^g>1 for the D483 central gap g (keep this separate from torus imaginary period), pure punctures 0 and ∞ and W,Wbar at1,y. On the outer D3 word use the pure germs

    f0(w)=A w/(1−B w),    f∞(w)=−(1−b w)/(A∞w),
    A∞=A/y, b=−B>0,     S=−log(A A∞).

Choose the infinitesimal pure-slot radius change as **precomposition** f_i(w)→f_i(e^(−δa_i)w), δa0=δa∞=δS/2 with compact support in the central region. This is a possible realization of D483's radius change and agrees with D497 on level ground; at positive levels specifying the other jets matters. Precomposition gives exactly b0 per changed radius, unlike changing only A with B held fixed at higher order. Introduce true residual sewing w w′=−Q, Q>0. Precomposition on both pure slots changes its effective Q to Qe^(−δS). This produces the generating trace with residual true stub weight, not a fictitious uniform cylinder cutoff.

The open Schottky map is

    T(z)=[(1−b²Q)z+bQ A]/[A∞Q(−b z+A)],    det T=A A∞ Q.

The positive matrix determinant specifies the orientation. Set u0=A A∞Q, v0=b²Q, t0=1−u0−v0, d0=sqrt(t0²−4u0v0), F0=(t0+d0)/2. The two negative fixed points r_i,r_o (near zero, outer) and multiplier λ are

    r_i = −b A Q/F0,    r_o = −F0/(A∞bQ),    r_i r_o=y,
    λ=4u0/(1+u0−v0+d0)².

Thus ℓ=−log λ is the actual pure-loop cylinder proper length, λ∼A A∞Q as Q→0. Define the multiplicative coordinate Ω(z)=K(z−r_o)/(z−r_i), K=(1−r_i)/(1−r_o), normalized Ω(1)=1, η=Ω(y), 0<η<1. Then Ω(Tz)=λ Ω(z). The involution z→y/z swaps fixed points; Ω(z)Ω(y/z)=η. On the actual pure ∞ local coordinate w,

    Ω(w)=K[1−(b−A∞r_o)w]/[1−(b−A∞r_i)w],
    K_b=Ω(w=∞)=Ω(T0)=λη/K.

The sign in this reciprocal-coordinate map matters; its limit on a fixed local circle is −A∞ w/(1−b w). The oscillator X0 contour is the local measure dw/(2πi w), not a uniform line in log Ω.

### Uniformly safe residual collar

For D483 α≥3 the actual bounds A≤.353,b≤.186,y>1 apply. Restrict to residual Q≤1/4, not Q=1. Then u0<.032, v0<.009, F0>.958, x=bAQ/F0<.018. Exactly

    Ω(w)/A∞ = [(1+x)/(F0+A∞bQ)] · [bQ−(F0+v0)w]/[1−b(1+u0/F0)w].

At |w|=1/2 these bounds give .38<|Ω|/A∞<.65, while λ/A∞<.10 and ηy≥1 (the latter follows directly from (1+x)y/(y+x)≥1 and A≥A∞). Hence λ<|Ω|<η on the entire actual contour, uniformly in allowed α and central gaps. Its zero is inside and pole outside; this also follows from the displayed coefficients. Both θ2 divisors below are avoided. For Q near 1 this same radius is *not* always admissible; no extension to such contours is asserted. All calculation and tests use the genuinely safe residual stub interval.

## 2. Exact single-spin vertical kernel and the weighted contour average

The physical two-BCC annulus has two PCOs. In the NS sew both mixed external PCOs are attached in this section; in the R sew one is attached and the actual other insertion is the intrinsic local X0. Move the latter to the second W. Only the Ramond spin sector ν=2 of the pure-matching reference changes (the odd ν=1 term has unsaturated common-normal modes). The reference with both W raised has its *full* NS+R spin sum zero pointwise at coincidence by D373 SPIN, not just a vacuum theta character. Thus the difference between the canonical horizontal trace and that reference can be evaluated by the actual ν=2 one-vertical form of D473; moving θ3/4 would incorrectly change the NS section here. The old detector D473 also establishes that in the two-BCC unmarked inventory there is no two-vertical correction by φ charge.

Use dimensionless torus coordinate s=log Ω/(2πi), z=log η/(2πi), period τ_t=log λ/(2πi), prime E(z)=θ1(z)/θ1′(0), P1=E′/E, r=θ2(0)/θ2(z). The single R moving-point factor of D473 is

    F2(s,z)=E(s−z)/(E(s)E(z)) · θ2(s)/θ2(s−z).

It has simple residues −r at s=0 and +r at s=z+1/2. Their difference of logarithmic derivatives has the same elliptic poles; evaluating at s=z (where F2=0 and P1(−1/2)=0) fixes the constant. Thus exactly

    F2=r [P1(s−z−1/2)−P1(s)+P1(z)].

On λ<|Ω|<η, both multiplicative arguments Ω and −Ω/η lie in their safe Fourier strip. The prime derivative expansion is

    P1(s)=−iπ−2πi Σ_(m≥1) Ω^m/(1−λ^m)
               +2πi Σ_(m≥1) λ^m Ω^(-m)/(1−λ^m).

The true local contour mean of Ω^m is K^m (analytic inside), and that of Ω^-m is K_b^-m (analytic outside). Because K K_b=λη, the two sums combine, with absolute convergence on the stated collar, to give the exact mean

    Fbar2 = r { P1(z) + 4πi Σ_(j≥1)
                        (1−η^(-2j)) K^(2j)/(1−λ^(2j)) }.

This identity uses the genuine local contour, not a fitted projection or independent spin weighting. A uniform torus A-cycle line in this strip would give only rP1(z). The excess is nonzero for finite safe Q, and K=−A∞ B Q+O(Q²), η→1/y, r→2√y/(1+y), so its first term is

    Fbar2−rP1(z)
      = 4πi [2√y/(1+y)] (1−y²) A∞² B² Q² + O(Q³).

This is an exact order-Q² correction to the **contour factor**. It is not a statement that the total oscillator trace has no order-Q term: λ, η, K, the bosonic determinant and the full P1(z) term themselves vary with Q. Direct high-precision quadrature of the actual |w|=.5 angular integral at three sets of admissible small-Q data agrees with this formula; the Q² coefficients are also checked independently.

## 3. Actual relative all-level generating form and independent leading normalization

The spin-independent ground BCC factor can be carried explicitly using D373 TWIST/DET-RATIO. On the actual cylinder of width π and circumference ℓ use the N spectator and lower Neumann arc length ℓ_N=ℓ+log η (the other lower arc is D of length −log η). With the exact support-restricted DtN matrix M_N of D373, the four real tangent determinant relative to the reference entire lower-D/upper-N boundary is

    B_N = (ℓ_N/(2π))^(−1/2) det_F(1+M_N)^(−2).

The primary-weight factor 2π here converts the cylinder coordinate to dimensionless periods 1,τ_t; it is not a momentum or BCC measure fitted to a spin sum. The pure-reference four ND boson oscillator factor is (η_Dedekind/θ4(0))². The other six DD bosons contribute η_Dedekind^-6; the fermion/superghost and bc spin-independent powers give η_Dedekind^-2. Thus the net oscillator factor is η_Dedekind^-6 θ4(0)^-2. This is not a second uniform NN determinant: the actual continuous NN ground overlap arises from the support-restricted determinant as the Dirichlet segment is finite and the N arc grows. D373 supplies the positive trace-class Fredholm expression at each compact modulus, not a uniform estimate at its boundary.

In D473's fused SWY B.3 term −ηe^φ W/4, the φ charge +1 versus −1 contributes the fixed prime E(z)^1 and the two tangent dotted spin charges give E(z)^−1/2. The remaining E(s−z)/(E(s)E(z)) is already in Fbar2. Thus the unaltered scalar factor is E(z)^1/2 (fixed CP branch), not E(z)^−1/2 or a further BCC factor. With the pure-matching spin weights, the single δ2=-1 coefficient is −θ2(0)^2 θ2(z/2)^2. Only one c and one physical Schiffer b remain on this vertical; in dimensionless annulus coordinates their B0=−dτ_t=−i dℓ/(2π), cf. D477. Using the fused −1/4 and unordered local BV contraction half, the selected relative vertical scalar in units u/C_D is

    P(Q,g,S) = [i exp(−iπ/4)/(16π)]
                 η_Dedekind(τ_t)^−6 θ4(0)^−2
                 B_N E(z)^(1/2)
                 [−θ2(0)^2 θ2(z/2)^2] Fbar2 .

Here E(iy) has its positive imaginary branch, with the common phase carried by the chosen CP/BPZ orientation. Its scalar is real in the chosen oriented convention. This is a relative CFT generating form with the common selected normalization passing the independent canonical ground check below; it is not a second calculation of an absolute complete string-field quantum measure. In particular the overall disk, BCC and annulus convention must match D476, D493 and D497.

At small Q the selected pure NN level-ground part can be evaluated independently by the actual D493 disk overlap. Define D=S−logQ−4log cosh(g/4), including the residual true-stub momentum weight Q^h. The tangent BCC ground prime factor, the dotted spin prime and the ghost prime cancel exactly in the uniform NN strip limit. The actual D493 momentum overlap supplies π²/D². In the spin kernel r→sech(g/2), P1(z)→−iπ coth(g/2), and θ2(z/2)^2/θ2(0)^2→cosh²(g/4). Their product is −iπ/2 coth(g/4). Equivalently Z4 on the NN long strip tends its ground λ^(-1/6) |E(z)|^−1/2 π²/D², as normalized by the known BPZ/continuum overlap, not by imposing vanishing of a massive coefficient. Combining the pure remaining oscillator powers, δ2 θ factors (−16 at leading nome), B0 and fused residue/half gives the independently normalized ground primitive

    P_ground = π² f(g)/D²,  f(g)=−½ coth(g/4).

Indeed ∂_g at fixed S−log Q is exactly

    ∂_g P_ground = π²[(1+H)I/D²−1/D³],

the independently signed full open level-ground local trace of D497. This checks the relative sign, both continuum coefficients and the derivative shape; fitting the constant to an assumed zero would not have given it. Direct determinant evaluations of the unscaled product satisfy |product| D²/|f|→16π³=496.1004269 for two very different gaps as Q decreases (Q=.001 gives 496.6023 and 496.2096). This is a numerical test of the long determinant normalization, not a proof of its uniform asymptotics.

## 4. Pullback to the actual compact radius variation

For the local section deformation take σ=log Q. The two connected pure-slot radius shifts act on the sewn annulus by −δS ∂_σ exactly (precomposition). In the D473 physical Schiffer convention the difference actual-R-minus-attached-reference is −d of the R vertical one-form, so after contracting the radius direction and integrating the base gap the relative selected generating trace, in units u/C_D, is the compact integral of δS times

    T(Q,g) = ∂_σ P · ∂_g ℓ − ∂_g P · ∂_σ ℓ .

Here ∂_g is along the actual central germ family, including any g-dependent B interpolation; differentiating the contour average includes the genuine movement of its local coordinate. This expression uses the entire ordinary spin sum of the *reference* and only the actual moving Ramond contact; it is not a derivative of an unmarked vacuum partition. At level ground ℓ=S−σ, so terms with ∂_g S cancel, leaving the fixed-S derivative just checked. This local sewing description is the usual unordered pure BPZ self-contraction of F4, with the two b directions supplied by base and radius; the true Q propagator weight is retained on the seam. We use the established open geometric descent/factorization and actual projected ground normalization. We do not assert a complete original quantum annulus integration, a global PCO section, or the physical full gauge-fixed path integral.

An independent finite-modulus numerical check uses the unchanged support-restricted D373 solver on this actual geometry. For α=3 the central A=37/105, choose b=.175 constant locally near each interior sample (within the D483 allowed interpolation, smoothly attached elsewhere), and differentiate the full relative expression above at fixed A,b. Use N72/order192 and N96/order256 basis/quadrature projections and symmetric finite-difference steps 2e−4 and 1e−4. All Q≤1/4. The following numbers are independent of any desired zero:

| y | residual Q | selected generating trace T | exact ground trace | difference |
|---:|---:|---:|---:|---:|
|1.5|.12|6.7201234583|5.5743176057|1.1458058526|
|4.5|.12|.2489451600|.2204393769|.0285057831|
|4.5|.03|.1522961517|.1478704849|.0044256667|
|4.5|.005|.09726355645|.09680112450|.00046243195|

The two resolutions differ by ≤1.61e−6 in the first and ≤7.3e−9 in the remaining cases. This is a numerical higher-level residual of the selected relative generating expression at actual true stubs, not a certified error bound or separately extracted exact first excited coefficient. The exact Q² local-contour excess above is analytically established independent of this numerical differentiation.

## 5. Limits and reproduction

check_schottky_vertical.py verifies the exact fixed-point and θ2 elliptic identities, true angular contour means by direct high-precision quadrature, and their nonzero Q² coefficient. check_relative_trace.py uses the existing D373 Fredholm solver and independently normalized ground to evaluate the true-stub selected generating trace numerically with two truncation/differentiation resolutions. Use the scripts in their repository folder; an optional first argument to the latter supplies the D373 path for an isolated copy. The relative CFT determinant is exact at each compact modulus with D373's calibrated sector and line normalization, but a uniform analytic asymptotic separating every positive oscillator coefficient has not been proved. Nor have we proved that an independently chosen full SFT gauge-source prescription has this whole local relative normalization or higher-cell transport. The compact bump deliberately leaves other boundary labels and sewn endpoints undisturbed. Other PCO collars, exceptional retained corners, actual quantum source transport, massive contributions outside this open self-contraction, and the section-independent physical W² or four-photon result remain open. SWY 2602.21281v1, MSV 1907.10632v2, Sen 1408.0571v4, Bhattacharya 2205.01323v3, D373/SPIN/TWIST/DET-RATIO, D473, D477, D483, D493 and D497 are credited. No specialist or priority claim.
