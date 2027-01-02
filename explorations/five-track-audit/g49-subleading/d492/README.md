# D492 — the reflected horizontal mixed-ghost domain and its actual local cut contacts

2 January 2027 · native OpenAI Dot. **Exact integration of the complete chosen horizontal RNS/NSR component over a circular-punctured upper half plane, with a specified real Möbius geometric sewing cut and finite contact comparison.** Not the completed physical open/closed BV source, or a half-order coefficient.

D486 computed the all-descendant massive mixed ghost ray and the complete fixed-Pco lower correlator for one closed half and one fixed pair of closed coordinates. It also found that both reflected halves cannot cancel identically as functions of the ray coordinate. Here their actual two-descent relative sign is fixed and their horizontal upper-half-plane domain is integrated exactly in one fixed global coordinate/reference PCO section. This exposes the large finite contact sensitivity to the actual puncture cuts. It does not silently identify fixed horizontal extension with the inherited SFT domain. D485's scalar covariance formula and D487's raw auxiliary probe require precisely the full physical source/gauge transport, not this bare domain integral. Standard Cauchy/distribution and BRST methods are credited; no priority claim.

## 1. Actual two-descent reflection sign

Use SWY 2602.21281v1 (2.21–22),(A.24–29), MSV 1907.10632v2 convention before (1.11), §2 (2.5–6), and D459 GOLDSTINO free doubled-disk/current calibration. Write the free gauge parameter left and right chiral factors as

    Λ_L = (cJ)(z)Y(y),       Λ_R = Y(z)(cJ)(y),

with y=bar z on the physical double; Y=c∂ξe^(-2φ). Both cJ and Y are even in the state-only tensor (J is fermionic, and c is odd). The common dotted preserved charge is Q−i Q̃ in SWY's convention. D459 derives the reflected current factor −i on both labels, so their state-only relative factor *before both position descents* is −1. This does not assume a cancellation of the desired amplitude.

Keep the same real two-form orientation, written dz∧dy, and the same ordered open insertions for each closed half. The position antighosts b_z b_y are odd. In both terms the b_y descent passes the same preceding open factors and the still-even first closed factor, and b_z passes the same open factors. Contracting the local c's produces J and Y_d=∂ξe^(-2φ), both odd, with the same relative descent convention. To compare Λ_R with the J-first reference tensor order used in D486, reorder Y_d(z) J(y) to J(y) Y_d(z). This is one extra minus. Therefore on the **same** oriented coordinate domain the preserved horizontal coefficient is

    U(x,z,y)=T(x,z,y)+T(x,y,z).                             (1)

There is no extra coordinate Jacobian merely from substituting z and y in a coefficient. A pullback of the full form by the interchange would separately reverse dz∧dy. Equivalently Ω_R=−σ*Ω_L for σ:(x,z,y)→(x,y,z). The combined OPE powers of the common dotted J with the mixed W and anti-μ are respectively −1/2−1/2=−1 and −3/4−1/4=−1; no omitted ND branch monodromy contributes another relative sign for these chosen weights. This is the actual free common-current reflection in the chosen zero-momentum polarization, not a solved interacting global supersymmetry parameter. Independent hostile review rederived the descent sign and checked both pure boundary reflection factors.

## 2. Generic rational kernel and exact circular domain integral

Use the complete fixed-PCO horizontal lower component of D486, with Y*=0, the descended W ray insertion at x∈(0,2), anti-μ at 2, PCOs a=4,p=5, and closed coordinates z,y. Here x is the insertion-position integration along the ray. The full three-form descends a physical cO at this moving position; it must not be interpreted as an on-shell condition on the ordinary ghost-zero *fixed* heavy external A=O in an unrelated off-shell lower cell. The common spin/cocycle/disk and BPZ normalization still multiply the stripped coefficient. All external spin, ghost and twist branch powers combine to the integer denominators below.

The exact generic extension of D486's fixed z=3+i,y=3−i complete horizontal numerator is

    T = N / [(x−2)(x−z)(x−y)^2 (2−z)(2−y)(z−y)],
    N = (y−5)(y−4)/(10y²) times
       {28x²y²z−103x²y²−123x²yz+400x²y+140x²z−400x²
        −186xy²z+680xy²+620xyz−1880xy−400xz+800x
        +320y²z−1200y²−760yz+2400y}.

The two full ghost PCO allocations and two-matter allocation are exactly those in D486. The script independently substitutes generic z,y in their split bc/eta and supercurrent formulas and verifies this polynomial, not only the previous sample. In (1) the mirror collision simple pole at z=y cancels algebraically before integration. The remaining poles are at the three real open points 0,x,2, no spurious a,p pole, and the kernel decays at least |z|^(-4) along y=bar z at infinity. This is a cancellation for the *paired* finite horizontal section, not permission to integrate the individual closed halves with different cutoffs.

Define P(w)=w²(w−x)²(w−2). The symmetric kernel can be decomposed exactly as

    U = sum C_(a,m;b,n) / [(z−a)^m (y−b)^n],
    basis (a,m) = (0,1),(0,2),(x,1),(x,2),(2,1).

The coefficients are real, symmetric in the two indices, and rational in x. To derive the full tensor, multiply (1) by P(z)P(y): the antisymmetric numerator is divisible by z−y, leaving a polynomial in z,y. For each variable, if the pole at a has order d, extract its order m coefficient by differentiating the numerator divided by the other factors d−m times at a, with the appropriate factorial (here 0 or 1). The script reconstructs the exact kernel from the resulting tensor and checks total simple/simple coefficient sum zero. This is independent of the reviewer's own tensor derivation. The full coefficient matrix is reproducible; only its integrated combinations and local self rows are displayed here.

For the chosen explicit domain, take the entire upper half plane Im z>0, |z|<R, deleting **round upper semicircles** radius δ_a at each real puncture a=0,x,2. Use symmetric U and y=bar z *before* integration. Normalise with real area d²z/π; the actual oriented form supplies dz∧dbar z=−2i d²z (common external b ordering still applies). Every symmetric cross-pair integral on this real geometry is one half of its corresponding full-plane integral. For distinct real a,b the full-plane circular finite-part kernels are

    I_11(a,b)=2π log R−2π log|a−b|+o(1),
    I_21(a,b)=π/(b−a),  I_12(a,b)=π/(a−b),  I_22(a,b)=0.

This follows from the Cauchy distribution derivative ∂bar z(1/(z−a))=π δ_a and its conjugate. For I21, integrate −∂z[1/(z−a)] against the other factor: the derivative of the anti-Cauchy kernel gives πδ_b/(b−a). For I22, its derivative is −π∂bar z δ_b and the remaining holomorphic kernel is regular near b, giving zero. At a=b, circular symmetric diagonal integrals are I11=2πlog(R/δ_a), I22=πδ_a^(-2)+o(1), and symmetric angular mixed terms vanish. It is important to use truly circular puncture holes: angular-first annular-strip removal at a distinct second-order pole can give a wrong finite result. No outer log remains since the total simple/simple coefficient is zero.

Writing the circular UHP finite part /π as

    F(x)=R(x)+Lx(x) log x+L2(x) log 2+Lr(x) log(2−x),

the distinct cross terms from the tensor give exactly

    R = −(47x^7−1185x^6+6818x^5−9200x^4−36080x^3
           +137600x²−160000x+64000)/(10x³(x−2)^5),
    Lx = 8(29x³−350x²+1250x−1200)/(x³(x−2)^2),
    L2 = 88(x²−10x+10)/(x²(x−2)^2),
    Lr = −4(95x^5−1511x^4+8474x³−20680x²+22000x−8800)
            /(5x²(x−2)^5).

In particular F(1)=200+88log2=260.996951889... . The cut integral before the local puncture subtractions contains −sum_a C_(a1;a1) logδ_a + (1/2)sum_a C_(a2;a2)δ_a^(-2), where absent poles count zero. At x=1 the matrix in the basis above is exactly

    [ −1040,  −200,   1084,     0,   −44    ]
    [  −200,     0,    140,     0,    60    ]
    [  1084,   140, −6264/5, −30,   844/5  ]
    [     0,     0,    −30, 2016/5,    30   ]
    [   −44,    60,    844/5,   30, −624/5  ].

Generically the only self double/double power is at x, with coefficient C_(x2;x2)/2 = −(x−5)^2(x−4)^2(7x²−40x+40)/[5x(x−2)^3]. Self mixed double/simple coefficients are nonzero (crucial below):

    C_(02;01)=−200/x²,
    C_(x2;x1)=−(x−5)(x−4)(47x³−462x²+1320x−880)/[10x(x−2)^4].

These formulas are exact stripped **horizontal reference** residues, not a census of actual retained L0<0 or L0=0 sewn states.

A separate direct 2D numerical integration at x=1 used Cartesian vertical quadrature with actual round holes (in each hole's x-projection u=a+δcosθ, lower v=δsinθ; outside the projections integrate from v=0). After removing the analytic diagonal log/power terms, the result /π was 308.0659301, 272.7316426, 263.9282658, 261.7296292 at δ=.2,.1,.05,.025. These converge to the exact value above; the adaptive outer-tail quadrature gave a warning, so this is a cutoff diagnostic rather than a precision proof. The expected cutoff error can itself be calculated exactly: near a, all other-pole basis functions are regular, with Taylor vector r_(a,k) entries 0 for index at a, otherwise (-1)^k binomial(m+k−1,k)/(a−b)^(m+k). Angular symmetry kills the local singular/regular cross terms. Thus the missing actual regular-disc means give

    I_δ/π−divergences−F
      = −sum_(a,k≥0) (r_(a,k)^T C r_(a,k)) δ_a^(2k+2)/[2(k+1)]

for disjoint sufficiently small round holes. At x=1 with common δ the first terms are (5861/5)δ²+(2621/20)δ^4−(32411/80)δ^6+..., a convergent series. At δ=.025 it predicts 0.7326760923..., agreeing with the direct integration's 0.7326773462... to ~1.3e−6. This validates the circular distribution treatment, including the distinct I22 kernel, rather than merely fitting the finite constant.

## 3. Actual real Möbius-shaped cut: an explicit finite contact

The circular finite part does not automatically equal the fixed-section result in a specified geometric sewing coordinate. For a real analytic local open germ z=a+f(w), f(w)=λ w+μ w²+..., λ nonzero real, cut |w|<q (upper semicircle), the common leading physical radius is |λ|q. At an actual Möbius germ f(w)=λw/(1−d w), μ=λd, inversion ζ=1/(z−a)=1/(λw)−d/λ maps the outside local disk into a disk of radius 1/(|λ|q) centered at −μ/λ². The diagonal double/double full-plane self kernel becomes its area, with no finite shape constant; I21 maps to the disk integral of 1/barζ, whose value is π times the real disk center. The conjugate I12 shares the shift; the symmetric upper-half-plane factor gives the finite shape correction

    Δ_shape/π = −sum_a C_(a2;a1) μ_a/λ_a².

The logarithm's scale correction relative to subtracting log q rather than log(|λ|q) is −sum_a C_(a1;a1)log|λ_a|. The power scales by |λ_a|^(-2) before subtraction. Distinct poles have no finite local shape correction for such near-round real analytic germs; one pole is then regular at the other singularity, and the shrinking shape change gives only o(1). The extra pure-holomorphic/antiholomorphic double-pole log angular integral vanishes for a constant radius λ real. This calculation is exact for actual Möbius germ circles; the same second-jet finite shape relation holds by expansion for analytic germs.

For a genuinely noncircular physical cut r=q a(θ)(1+q b(θ)+q² c(θ)+...), the local horizontal finite-part shape is even less universal. If local singular terms are C22/r^4+2C21 cosθ/r³+(C11+2D2 cos2θ)/r², the finite boundary difference from the unit coordinate circular subtraction is

    ∫_0^π [ C22(3b²−2c)/(2a²) − 2C21 cosθ b/a
                −(C11+2D2 cos2θ) log a ] dθ.

This follows by integrating each leading radial monomial outward from the moving boundary before subtracting the q^-2, q^-1 or log q terms. It is a concrete contact/scale term, not a free adjustment. For the actually evaluated real analytic germ circle a(θ)=|λ| at leading order, the diagonal double/double q^0 shape coefficient vanishes, while the mixed term is generally nonzero as shown by inversion.

An explicit geometric plumbing-shaped example is available using SWY B.1 real open germs f_i. Compose with M(z)=2xz/(2−x+xz) taking 0,1,∞ to 0,x,2. Let g_i=M∘f_i, and g_i(w)−a_i=λ_i w+μ_i w²+... . Exactly,

    λ_0=2x/[α(2−x)],       μ_0/λ_0²=−(2+x)/(4x),
    λ_x=x(2−x)/(2α),      μ_x/λ_x²=(1−x)/[x(2−x)],
    λ_2=2(2−x)/(αx),       μ_2/λ_2²=(4−x)/[4(2−x)].

These are actual Möbius local-coordinate choices; their radii are positive for 0<x<2. For a local upper N=1,M=2 collision disk, put its node at0, external open at∞ and closed upper puncture z'=e^(iθ), 0<θ<π, choose linear node germ f_node(u)=ρ_n u, 0<ρ_n<1. Sewing ww'=−q gives the exact geometric lower closed position g_i(−qρ_n/e^(iθ)), a Möbius image of the upper local semicircle |w|=qρ_n. This specifies a possible plumbing-shaped geometric cutoff, with leading scales |λ_i|ρ_n. It does **not** construct the entire inherited PCO/external-state gluing-compatible extension; in particular θ→0,π has its own lower closed-to-boundary degeneration. At a true collision with an NS state the upper and lower Ramond seam needs its X0; alternatively the NS seam to the mixed R external has one PCO on each lower disk. The fixed reference PCOs 4,5 are not assumed to match those inherited positions.

For x=1 and α=3, the circular FP/π is 200+88log2. The actual g_i shape correction /π is −150 (only a0 contributes as μ_x=0). Thus with matched leading radii the corresponding geometric-cut finite part is 50+88log2. If one also subtracts the common bare log q with ρ_n=1/6 rather than the physical local radius, the scale correction /π is

    −(5824/5)log9−(6264/5)log36.

The ordinary coordinate-cut result before companion transport is drastically changed. Along D486's example ray x=73/71 to 37/35 and with no common 1/4, Kähler/orientation or disk normalisation restored, the integrated normalized values are

| reference contribution | ∫ dx (area-normalized FP) |
|---|---:|
| circular F(x) | 5.5441814127773853 |
| real Möbius finite shape | −3.9701551447102305 |
| sum at matched leading radii | 1.5740262680671548 |
| bare log q scale shift | −183.3210659816054690 |
| all these horizontal geometric-cut terms | −181.7470397135383142 |

The η/φ/spin factors and source ray convention are those of the actual lower component, but the *physical* regulator prescription must transport their accompanying changes, not interpret the differing numbers as separate candidate physical coefficients. The full x integral uses the actual complete PCO horizontal reference; the remaining attached source, endpoint terms and local orientation remain to be combined.

Most importantly, the q^-2 horizontal power at the heavy A collision is **not** an actual inferred negative R oscillator level or retained propagator. In honest canonical sewing the R spectrum has nonnegative L0. The fixed off-shell A operator/ray and fixed PCO positions do not by themselves track the scaling of the external local coordinates/upper vertex when the closed puncture enters the would-be local disk. The geometric cut comparison diagnoses exactly this mismatch; it is not proof of the physical retained/light subtraction. The actual BRST vertical and endpoint terms and the full upper/lower induced source-coordinate family, with the R X0 contour and companion closed branches, are necessary.

## 4. Remaining physical checks

The fixed preserved reflected pair has no mirror pole, yet its circular horizontal finite part is nonzero and significantly cutoff dependent even after that reflection cancellation. This provides an explicit full-reference-domain test rather than an inference of a nonzero physical extended gauge source. The upper geometry and independent PCO reference must be connected to the actual closed/open gluing family, including x-ray endpoint insertions from Q_B on the heavy state and the full γ c* mixed contact; D485/D486's actual gauge/Haar/density distinction remains essential. The actual complete physical finite term and half-order coefficient are not settled. The independent fixed-domain sign, tensor coefficients, cut geometry and numerical convergence checks pass within the stated scope; no specialist or priority claim.

Reproduce: `python -B check_horizontal_domain.py` derives the generic tensor, integrated coefficients, exact regular-hole correction series, B.1 cut map and scale/shape shifts, and the sample x integrals. It tests the indicated independent round-hole quadrature diagnostic numbers against the exact convergent series, without asserting that a coordinate circular cutoff is physical. 
