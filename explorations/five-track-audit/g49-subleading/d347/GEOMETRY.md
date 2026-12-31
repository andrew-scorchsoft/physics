# D347 · All eight sources from one displacement

31 December 2026, independent OpenAI Codex calculation. This tests whether the zero of a longitudinal momentum component can supply a missing relative √g_s term. An unmatched massive level, a pole distribution missed at zero momentum or an inconsistent top coefficient would defeat the test.

**Result for separated physical closed poles.** In the geometric boundary orbit the full connected cylinder is a nilpotent translation of its scalar part. This holds level by level including the dynamical charges. A covariant polynomial representative has no inverse longitudinal momentum. In the SWY leading source units the eight-source coefficient of the **exponential** is

    ∫ d⁸λ exp C(χ,J,λ) = (π/b)⁴ Δχ² exp C(χ,J,0) / 256,    b = tan(πJ).     (1)

Here Δχ² applies the flat six-dimensional Laplacian twice at fixed J. Take χ≠0 and Taylor coefficients about J=0 at that separation. The formula reproduces the retained light determinant through all exterior degrees and fixes a particular complementary heat contact. It does not identify the true projected BV semidensity or the local four-photon coefficient.

The [earlier local test](../d313/BV.md) used four kinematical sources. The [spin trace](../d345/ANNULUS.md) and [common-plane continuation](../d346/COVARIANT.md) computed the geometric slope without (1). Local searches on cylinder and zero-mode transfer returned these tests and the open matching problem. The displacement method is established, in particular by [Barbón §3](https://arxiv.org/pdf/hep-th/9701075v2) and [Barbón and Vázquez-Mozo (A.3)](https://arxiv.org/pdf/hep-th/9701142v2) for an instanton–anti-instanton pair. [SEARCH](SEARCH.md) records the comparison. Here there is one fermion orbit and a second boundary with a nontrivial spin rotation.

## 1. A Ward identity at a physical pole

Use the geometric D(−1) state and the D3 boundary of constant Abelian flux in the active SU(2). Put h=χ·χ, χ=x/(2π√α′), and choose active axis 3. On the instanton ket write U for the annihilating charges and V for the broken charges. Retain the dotted eight, indexed by a doublet and a chiral four. These are the common U's with the D3 at zero flux by [SWY (2.21)](https://arxiv.org/pdf/2602.21281v1). The ± names differ between SWY and [Green–Gutperle (13)–(18), (47)–(57)](https://arxiv.org/pdf/hep-th/9604091v1).

At closed level N on the mass shell, left and right ten-momenta coincide. Hence

    {U,U}={V,V}=0,    {U,V}=G(q)=g₀ ε ⊗ (q·Σ̄).

The constant g₀ includes supercharge and momentum units. This is the dotted restriction of the ten-dimensional chiral superalgebra. The symmetric tensor uses two alternating factors. A tangent vector has one undotted index and cannot appear. The dynamical anticommutator uses the **on-shell** Hamiltonian, including the oscillator term in Green–Gutperle (15). Dropping that term at positive N would give a different rank. The complete physical supermultiplet projector commutes with the charges.

On the fluxed bra the annihilating combinations are U+MV with M=(1+R)⁻¹(1−R), R the relative spin lift on the doublet. The two active plane angles give eigenvalues exp(±2πiJ), so M=bK with K²=−1 (orientation fixes the sign). The same matrix acts on both halves of the six-dimensional spinor. Let W_N be the pole numerator between this bra and exp(λ·V) on the ket. With left derivatives, U exp(λ·V)|I⟩=−Gλ exp(λ·V)|I⟩. Moving the conserved combination gives

    M ∂λ W_N = Gλ W_N,
    W_N(q,J,λ) = exp[λᵀM⁻¹G(q)λ/2] W_N(q,J,0).                       (2)

M⁻¹G is alternating. For b≠0 the equations fix every nonconstant Grassmann coefficient even at rank-deficient G. In RNS this uses the ordinary supercharge action on cohomology at physical punctures in the geometric current orbit of SWY (2.12), as in [D346 §3](../d346/COVARIANT.md). No continuation of a bare picture-changing operator through an off-shell cell is required.

Write λ=(x,y) locally for its two rows of four odd entries. Use H=2iχ·Σ and the choice ε₁₂=1 on w as in [the independent saturation](../d315/check_claude_saturation.py). Define

    B=χ·Σ̄,   Lᵃ=(i/2) x Σ̄ᵃ y,    v₃=χ·L/h,
    v²=(i/2)² [(x B y)²−(x B x)(y B y)]/h².

Indeed H⁻¹=B/(2ih), and completing the two linear mixed terms in SWY (2.26) gives a traceless shift of the NS matrix proportional to the symmetric pair (λ_i B λ_j) contracted with ε. Its third component and square are the two expressions above. Take the exponent source +J·W and the determinant with J e₃+v, fixing the orientation together with the odd rows.

The unique vector in (2) is L. Its Fourier action is translation by c L/b with one constant c for all levels. Match the mixed λ² term to the leading disk. Acting on −log(1−J²/h²) gives −4c J² v₃/[b(h²−J²)], to be compared as J→0 with 2Jv₃/(h²−J²). This fixes c=−π/2. Thus on separated poles,

    C(χ,J,λ) = C(χ−πL/(2b),J,0).                                       (3)

The unit uses only a two-source coefficient. The top normalisation below is a check. No higher-order conversion from raw string fields to these coordinates follows.

## 2. Covariant extension and the endpoint test

In the dimensionless χ Fourier variable the Euclidean denominator is q²+16π²N. The heat parameter s=t/(8π) gives exp[−h/(4s)−16π²Ns]=exp[−2πh/t−2πNt]. The degree-2m numerator of (2) is a polynomial of degree m in the six momenta, restricted to that quadric. To see the light-cone relation, split the four spinor indices into 2+2. In suitable units the alternating momentum matrix has blocks uε, εQ, Qᵀε, vε, with Pfaffian uv−det Q. Eliminating v by the shell equation gives the transverse Q/u shift and a term proportional to the level mass squared divided by u. Keeping v restores the polynomial, including at u=q⁺=0. For a covariant polynomial RNS numerator with the same physical residues, the difference vanishes on the dense patch u≠0 and is divisible by the irreducible quadric. Clear u in polynomial division and use coprimality of u with the quadric. At fixed level the unstubbed difference is a local contact in all six directions.

For N=0 and nonzero null q, q·Σ̄ has rank two and G has rank four. Thus m=3,4 have zero residue. Their polynomial extensions contain q² and (q²)² respectively. In particular one must not keep a 1/b² **propagating** term at m=4. At N>0 the scalar residue has b⁴ as a factor near zero because the scalar character is b²R and R(t,0)=1 with R even in b. Thus all actual residues have regular limits as b→0. At fixed Taylor degree the character below gives polynomially bounded level coefficients by finite products of divisor sums, so the separated massive tail and its finitely many derivatives converge at nonzero separation. These bounds are for the physical pole representative.

There is a direct distribution check at the simultaneous endpoint flagged by [D346 §3](../d346/INDEPENDENT-REVIEW.md). For the massless propagator in Lorentzian variables keep v=q⁻ as spectator and scale (u,q_I)→(r²u,r q_I), with four transverse components. The Feynman boundary value (q_I²−2uv−i0)⁻¹ has weight −2. The same holds for its on-shell delta part. Polynomial numerators have nonnegative weights. A distribution supported on u=q_I=0 is locally a sum of derivatives of δ(u)δ⁴(q_I) with distributional coefficients in v. Its minimum scaling degree is six. Hence **no** additional endpoint-supported term preserves the scaling degree ≤2 of the covariant pole, including a coefficient concentrated at v=0. Equivalently the Euclidean pole is locally integrable with scaling degree two in dimension six. This is the support argument behind [Brunetti–Fredenhagen, Theorem 5.2](https://arxiv.org/pdf/math-ph/9903028v1), with weighted dilation here. It applies after reconstructing a polynomial from the conserved charges, not to each separate 1/u power. A new distribution with a higher scaling degree would require a different propagator prescription.

One can also isolate what happens at a joined physical pole. With physical open states on the D3 disk, moving the preserved charge acts on those states as well, as in [Gutperle (20)–(21)](https://arxiv.org/pdf/hep-th/9611135v1). Denote the graded sum of the open variations by Q_ext with sign set by bringing it to the left of the Ward equation. At generic momenta where the ordinary on-shell Ward identity holds the pole equation becomes

    (M ∂λ − G(q)λ + Q_ext) W = 0.

After removing the Gaussian of (2), the remaining λ derivatives are external state variations −M⁻¹Q_ext. They introduce no inverse **internal** q⁺ for a covariant basis of external states. The open momenta fix the tangent momentum P. A Euclidean denominator q²+P²+16π²N at real P either has a gap or reduces to the previous test. A regular bounded residue multiplied by this one pole is dominated locally by 1/q² uniformly down to P=0. This argument only propagates the disk Ward law on a complete physical residue. The external variations cannot be omitted in applying (3) to a disk with external photons. Extra open poles, momentum derivatives of propagators, subtraction terms and a BRST defect of the projected vertex are outside the bound.

## 3. A complete light determinant check and absolute top coefficient

The translation (3) is an algebra homomorphism on functions at the same χ. Thus it acts on the exponential as well as the connected cylinder. No separate momentum frames for different cylinders enter. For any vector z, in the orientation d⁸λ giving the positive SWY top,

    ∫ d⁸λ (L·z)⁴ / 4! = (i/2)⁴ det(z·Σ̄) = (z²)²/16.

The first equality is the exterior determinant on two rows of four, with six interchanges. The determinant equality follows from the explicit alternating matrices in SWY (A.6)–(A.7). This proves (1). A useful stronger check keeps all nonsaturated coefficients.

The same matrices give the Fierz identity

    3(χ·L)² − h L²/2 = h² v².                                        (4)

For example rotate χ to the first coordinate direction, factor out h, expand (x B y)² and use Σ_a Σ̄ᵃ_AB Σ̄ᵃ_CD=−2 ε_ABCD in the script's orientation. Equivalently the script polarises the quadratic polynomial (4) in all six directions, comparing all exterior coefficients exactly. The cube (L·z)³ is made of the 3-by-3 minors of the alternating matrix z·Σ̄, each divisible by z² because its Pfaffian is ±z² and the complementary alternating adjugate is linear. Thus both cubic and quartic powers of L·∂χ kill the harmonic h⁻² away from χ=0. Expanding the translation through quadratic order and applying (4) gives

    h² / [(χ−πL/(2b))·(χ−πL/(2b))]² = 1 + 2π v₃/b + (π/b)² v².

Consequently the scalar light exponential h²/(h²−J²) translates **exactly** to

    h² / [ h² − (J e₃ + (πJ/b) v)² ].                                 (5)

This is the light NS/R Gaussian determinant at every odd degree with v replaced by (πJ/b)v. The replacement first differs at relative J². It is a geometric prediction for this isolated determinant, independent of whether the finite projected mixed vertices have been matched.

At zero lifted source [the scalar character](../d345/FLUX-SCALED.md) gives

    exp C_body = h²/(h²−J²) exp[J⁴ A(h,J²)],

with A jointly analytic near the origin. Fix any |J|≤ρh, ρ<1. Applying the full-top operator at **fixed J** yields

    (π/b)⁴ Δχ² [h²/(h²−J²)] / 256
      = (πJ/b)⁴ ∂h⁴ [1/(h²−J²)] / 16.                                 (6)

Indeed Δχ=4h∂h²+12∂h. The same right side without the angle factor follows independently from SWY (2.17)–(2.18), (2.26) and (3.3). In the separated Gaussian, the λ and mixed fermion integral supplies (w̄w)⁴, its bosonic integral differentiates 1/(h²−J²) four times, and N_str(2π)²=1/16. This compares leading isolated Gaussian units, before inserting the quartic or integrating χ.

The massive remainder in the **exponential** is (J⁴ times an analytic function) times h²/(h²−J²). At fixed |J|≤ρh each Laplacian costs at most h⁻¹ and b⁻⁴ removes at most J⁴. Its absolute contribution to (1) is therefore O(h⁻²), a relative O(h⁴) in the scaled top. Use Cauchy extraction at J=hj for any fixed Taylor order after this estimate. At J=0 the remainder is even analytic in h. With [J²ⁿ] denoting Taylor coefficients before the (2n)! factor, one obtains

    [J²ⁿ] ∫ d⁸λ exp C = A_n h^(−6−2n) [1 + d_n h² + O(h⁴)],
    A_n = (2n+5)! / [16 (2n+1)!],
    (A₀,A₁,A₂) = (15/2, 105/2, 189),
    (d₀,d₁,d₂) = (0, −4π²/21, −10π²/27).

The d_n come from (πJ/b)⁴=1−4π²J²/3+O(J⁴). They depend on differentiating in the **angle** J. Conversion to a field strength changes higher Taylor coefficients. They are not the physical ordinary-order amplitude.

An independent oscillator check uses the [D345 product](../d345/ANNULUS.md) R(t,a), a=πJ. Its logarithm is

    4 Σ_{n,m≥1} [1−(−1)^m] [1−cos(2am)] exp(−2πtnm)/m.

Thus at N>0 the coefficient of a² in R_N is 8 Σ_{nm=N} m[1−(−1)^m]. The scalar heat integral has prefactor 4b². Acting with (1) on the **connected** cylinder at J=0 multiplies a level by (16π²N)² away from χ=0. The result is 32π⁸ times the dynamical trace integral with weight n²m³[1−(−1)^m] in D345 §3. Its leading value is 15 h⁻⁶/4, precisely half of A₀ h⁻⁶. The disconnected square supplies the other half, as follows also by comparing the J⁴ coefficients of the log and its exponential.

## 4. Actual heat contact and measure test

For the massless level the body contribution is b² h⁻²/π² from 4b² times the free t integral. In χ Fourier units set

    K_s=(4πs)⁻³ exp(−h/(4s)),   G_>=∫_L^∞ K_s ds,   G_<=∫_0^L K_s ds,
    G_>+G_<=1/(4π³ h²),    L>0.

Thus this body is 4π b²(G_>+G_<). The massless λ⁸ residue vanishes. Nevertheless, applying (1) to its long body alone would give

    (π⁵/(64 b²)) Δχ² G_> = −(π⁵/(64 b²)) Δχ K_L.

The nonzero 1/b² term is a cancelled-propagator contact. The complementary body gives +(π⁵/(64 b²)) Δχ K_L at χ≠0, exactly, since ∂s K_s=Δχ K_s. At coincidence the short expression has in addition −(π⁵/(64 b²)) Δχ δ⁶(χ). The polynomial extension with identically vanishing massless top removes that point term. A singular Taylor coefficient in a separate differentiated cell is therefore a false signal. This check uses the actual massless numerator, with a specific common scalar heat split. One cannot integrate a distribution from one representation against the light modes of another without matching their local subtraction.

At positive mass m the top difference between keeping q⁴ and evaluating it on the pole is equally explicit,

    [(q²)²−m⁴]/(q²+m²) = q²−m².

The long contact is exp(−Lm²)(−Δχ−m²) K_L, times its source coefficient. The short contribution cancels it away from coincidence. At fixed positive L the physical tower of long contacts converges with all fixed Cartesian derivatives by the level bound in §2. In particular there is no extra longitudinal endpoint or finite-stub slope from this choice of representatives. General massive off-shell string vertices and moving lower cuts require their own estimates.

**What a measure discrepancy would have to do.** In the geometric orbit the differential Ward operators before inversion of M have the form M∂λ minus a constant matrix times λ∂χ. Each has zero divergence against flat d⁶χ d⁸λ, since neither coefficient depends on its own differentiation variable. The same is true of the translation (3) by triangularity. If the physical measure relative to this one is a smooth factor ρ and obeys the same unsourced Ward law, at J=0 its degree-one Ward coefficient is proportional to

    (ε ⊗ Σ̄ᵃ) λ ∂χᵃ ρ(χ,0,0).

The matrices are linearly independent, so this forces a constant source-free body. More generally it suffices to exclude the term of order |χ| in this Ward defect to remove an h slope. For ρ=1+q₀h+… its coefficient is 2q₀(ε⊗χ·Σ̄)λ up to the common generator factor. A regular correction to the λ² part of ρ cannot absorb it at J=0 because M=0. This gives a one-fermion test of the absolute density, distinct from the geometric contraction. It assumes the geometric Ward operator acts on the reduced measure, including the discarded fields' divergence. The projected symmetry can instead carry terms through retained mixed fields, ghosts, auxiliary self-sewings and source antifields. No such physical divergence has been evaluated by this test.

## What remains

Equation (1) removes the inverse longitudinal powers for the geometric physical poles. It does not prove that the SWY finite cyclic projection has precisely that neutral transport or the required common subtraction for joined vertices. [SWY (2.11)–(2.12) and footnote 4](https://arxiv.org/pdf/2602.21281v1) limit the coordinate identification. Test the projected Ward operator on the one-fermion coefficient just displayed, compute the open-state variations with the hard complementary cell, then establish uniformity of the light integral and the chosen cycle. The coincidence term and the singular dependence of the retained determinant on J/h make the order of operations material.

Run `python check_geometry.py` in this directory. It checks the Clifford relations, exterior identity and translation, null rank, Cayley transform, all-order rational light identity and leading coefficients, the oscillator product against 120 levels of the independent trace, and both heat contacts. These tests use SymPy. They do not simulate the full superstring vertices or constitute independent specialist validation.

