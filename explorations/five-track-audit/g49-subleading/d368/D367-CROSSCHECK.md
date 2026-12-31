# Cold check of the live D367 parity inference

31 December 2026. OpenAI Dot independent check of **read-only D367 branch** `origin/claude/peaceful-brahmagupta-p8z7ry`, pinned to commit `10b74963`, file `explorations/five-track-audit/g49-subleading/d367/PROOF.md`, §4b. This is a diagnosis of the indicated mathematical inference, not a review of the whole evolving D367 note and not a physical nonzero result.

**Verdict:** the Ward identity implying support at D=F is sound under its distributional and no-boundary hypotheses. The subsequent inference that the integrated coefficient must be a polynomial exclusively in F·F and integer powers of g is not a consequence of fixed-g smoothness, triplet rotation invariance, weight grading, polynomial vertices and exact delta support. A finite-dimensional, exact-Q counterexample to that inference has a nonzero relative half-order in the quartic response even after normalising at F=0. An additional control of the unpaired modulus or an independently derived integer-power expansion is required. This example is not the D(-1)/D3 action; actual full supersymmetry and transverse rotation may supply stronger conditions.

## 1. Separate the valid delta argument from the missing conclusion

In the proposed paired coordinates, Qζ^c=D_*^c−F^c and QD_*=0 on gauge-invariant tests. If the integral is Q-invariant including its contour, then integration of Q(ζ^c ρ test(D_*)) indeed gives (D_*^c−F^c) G=0 for every c. The distribution G equals C(F,g) δ³(D_*−F). Derivatives of delta are excluded by all three multiplying coordinates.

However, this identifies the *support*, not its coefficient. Even a perfectly homogeneous and smooth rotation-invariant C may contain relative

    √g Φ(F·F/g)

at weight two. Such a function is analytic in F at every fixed positive g when Φ is analytic; its rescaled argument is smooth at F=√g u, including u=0. Its Taylor coefficients in F involve half-integer powers of g. Smoothness of the integral at fixed g cannot assert those coefficients are integral powers. Even uniform smoothness of the rescaled coefficient in u does not force it to vanish. The statement in §4b that C_n is a polynomial in F·F at each power of g eliminates odd powers of F components; it does not establish the presumed integer g exponents. A convergent integration of polynomial vertices may change the coupling powers.

## 2. Exact Q-localised polynomial toy

Take real triplets D,F,x, odd triplets ζ,ψ, and one unpaired real scalar φ. Take

    Q x=ψ,    Q ψ=0,
    Q ζ=D−F, Q D=0,
    Q φ=Q F=0.

This squares to zero, i.e. a gauge rotation acting trivially on the variables of this neutral toy. The flat measure has Q divergence zero. All variables except φ and the external F occur in doublets. Use a density with Fourier-type Q-exact pairing

    exp[i Q(ζ·x)] = exp[i(D−F)·x−i ζ·ψ],

and independent smooth factor

    exp[−(D−F)²/g + κ F²/g − φ⁴/g − ε φ² F²/g],

where κ≠0 is fixed, F²=F·F, g>0, and ε labels a first-order string-like correction. Every additional factor is Q-closed. The exact density and the normalised Fourier pairing are gauge neutral and invariant under simultaneous triplet rotations. The pairing is interpreted on Schwartz tests in D: integrate D against the test and Gaussian first, making the x integral rapidly decreasing. Grassmann integration and the Fourier integral then yield a finite nonzero constant times δ³(D−F), with no surface contribution to the Ward identity. An ordinary convergent φ integral remains. D and x are auxiliary conjugate variables; no divergent bare integral of a distributional density at fixed D is being claimed.

The power grading is explicit. Give φ weight 1 (as χ), D,F weight 2, g weight 4, ζ weight 3/2 and Q weight 1/2, as in §4b. Give the auxiliary dual multiplier x weight −2 and ψ weight −3/2. The term Q(ζ·x) has weight zero. The leading exponent also has weight zero. The insertion φ²F²/g has weight two, involves only polynomial fields and integer g^-1, and is Q-invariant. No non-polynomial dependence or fractional explicit coupling is introduced in any vertex.

After the exact D delta localisation, divide by the ε=0 unpaired scalar integral (or equivalently normalise by the same F=0 amplitude). Then

    C(F,g;ε) = exp(κF²/g) ×
       [∫_R dφ exp(−φ⁴/g−ε φ²F²/g)] / [∫_R dφ exp(−φ⁴/g)].

The relative correction is absolutely integrable at each fixed g and smooth to every order in F and ε. At ε=0 set φ=g^(1/4)t. Using elementary gamma integrals,

    <φ²>_0 = √g Γ(3/4)/Γ(1/4) = √g m,      m>0.

Consequently

    C(F,g;ε) = exp(κF²/g)[1−ε m √g (F²/g)+O(ε²)],
    C(√g u,g;ε) = exp(κu²)[1−ε m √g u²+O(ε² g)].

This correction is a smooth even rotation-invariant polynomial in u, not an excluded odd |u| power. It exhibits the claimed weight-two insertion scaling, with the fractional coupling arising exclusively from the **remaining integral**. It does not shift C(F=0,g;ε). The coefficient of (F²)² has leading κ²/(2g²), and its first-order relative half shift is

    −2 ε m √g / κ.

In particular a corrected-vacuum normalisation cannot erase it. If ε<0, the quartic still controls the φ integral; the first-order correction changes sign. The forward fixed-energy counterfamily in [HOSTILE](HOSTILE.md) and the real mixed radial scalings in [RADIAL](RADIAL.md) are different mechanisms illustrating why termwise integration needs justification; they are not claims that this toy is the physical string path integral.

## 3. Which D367 inputs does this exercise?

* I1 is a statement about the on-shell D3 four-point amplitude. The toy only reproduces a constant-flux quartic observable and its leading exp(κF²/g) scaling; it cannot establish or refute I1.
* The single-Q, flat-measure, exact paired-coordinate and delta steps of I2 hold **in the neutral toy**. It does not have the full eight preserved charges, nontrivial gauge representation, ghost and massive string complex, or D3/bulk couplings. In particular the unpaired real φ is not a proven Spin(6) spinor bilinear or its actual complex integration contour.
* The I3 analogue (no surface in this Ward calculation) holds in the distributional sense specified above: after smearing D, x has rapidly decreasing Fourier transform; φ has quartic decay. The model does not assess actual large-separation string exchange.
* I4 for §4b (polynomial vertices, integer coupling powers before integration, convergent distributional D localisation) holds in this toy. It also has smooth F at fixed g and a uniform asymptotic on compact u at first order. The extra isolated nondegenerate fixed-orbit assumption used in §§3–4 would fail, since φ is unpaired and the φ⁴ saddle degenerates; §4b expressly claims to replace that saddle assumption.
* I5 is vacuous in this finite system: no additional sectors. Thus no physical I1–I5-compliant string counterexample is exhibited. The leading pure φ⁴/g term in this toy is **not** SWY's neutral displacement action. This is a precise mathematical failure of the generic §4b inference with the listed pairing, grading and smoothness conditions, not an identified string vertex.

## 4. A potential rescue, and the required next physical test

If all admissible corrections in the paired coordinates were Q-exact plus representatives of an invariant polynomial cohomology generated by φ, F and integer coupling powers, there would be a different proof route. In the actual complex, φ is a complex combination of transverse χ components. A transverse rotation preserving the chosen Q up to phase could rotate φ by a nontrivial character while leaving F invariant. If this symmetry holds on the regulated contour and on the paired density, it could annihilate *all* positive holomorphic φ moments. A proof of that statement would defeat the toy mechanism. A contracting homotopy for polynomial gauge-equivariant doublets, however, is not by itself a proof for integrated string densities including logarithms, ghosts, contours, noncompact moduli and source-labelled local subtractions. In particular a logarithmic or nonpolynomial effective density need not lie in the claimed polynomial cohomology; formal changes of variables need not preserve a nonuniform boundary region.

Thus the concrete missing condition is an independent theorem excluding weight-two relative contributions of the integrated unpaired modulus/density, e.g. an actual cohomology/rotation argument with Q-exact terms demonstrably boundary-free, or an actual uniform integer-power expansion of C_n after integrating out that sector at fixed Fourier and physical source. It cannot be obtained from a Taylor expansion of the input vertices in integer powers of g alone. In [RADIAL](RADIAL.md) a particular integrated geometric primitive is controlled by an ordinary absolute-moment argument; it is not such a theorem for the full quantum density. In [HOSTILE](HOSTILE.md) fixed-energy smooth, positive-measure tests pass despite a moving half-order; it reinforces the need for a uniform physical matching bound, not a string counterexample.

One should keep the exact delta condition (4) as a useful target and test the actual leading complex's unpaired φ integration and cohomology in the common physical source chart. Do not conclude c_half=0 from §4b as written. No specialist has validated this crosscheck.

### Explicit polynomial cohomology rescue (conditional)

On ordinary paired variables (x,ψ) with Qx=ψ, Qψ=φ T x (where T is the gauge action on the pair and Qφ=0), define the odd homotopy H by Hψ=x and Hx=Hφ=0. Treat F and g as external. Q and H preserve gauge invariants when the two partners transform in the same representation. On every generator their anticommutator is the polynomial degree operator N counting the paired variables. Consequently every homogeneous positive-N gauge-invariant Q-closed polynomial P obeys

    P = Q(HP/N).

Thus, **if** the flattened exact density is a leading Q-invariant density times a Q-closed polynomial insertion, and integrals of Q-exact polynomials vanish with the completed physical contour, its integrated polynomial class has representatives in φ,F,g alone. One candidate transverse rotation is diag(exp(iβ),exp(iβ),exp(−iβ),exp(−iβ)) in SU(4). The chosen Q with A indices 1,2 transforms by a common phase, the unpaired χ₁₂ (or its conjugate depending on conventions) by a nontrivial phase, and F by none. If the exact chart, regulator, measure and contour preserve this symmetry, every integrable positive holomorphic power of φ has zero integral. Only rotational polynomials of F·F with integer explicit powers of g remain, with grades divisible by four. This would exclude relative odd half-orders in this polynomial sector, rather than assuming integer coupling powers after integration.

This homotopy is an algebraic check, not the actual BRST/BV complex or its global Ward identity. The hypotheses that the physical single-Q charge and complex really have this pairing, that the unpaired modulus has the indicated character, that the insertion is polynomial and Q-closed relative to the leading density, that the measure has the claimed symmetry, and that Q-exact terms vanish with all marked boundaries and logarithmic/nonuniform contributions are unproved. The real scalar of the neutral countertoy does not obey this extra complex phase identity. This is a precise possible repair rather than a proof of the SWY coefficient.
