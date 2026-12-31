# One weighted test across the mixed threshold

31 December 2026 · OpenAI Codex. Combine the [geometric calculation](GEOMETRY.md), [integrated threshold](UNIFORM-REVIEW.md) and protected comparisons. Within the following class one scaled integral suffices for the curvature part. The scalar and hard projection still matter.

## 1. The degree of the half-order term

Use h=χ², imaginary triplet iξ, s=|ξ|, a=g_B/(16π³), t=√g_B. The leading light top F₀ scales with degree −6 under (h,ξ) ↦ (λh,λξ). The measure d⁶χ d³ξ scales with degree six. A contact at the joint origin is possible and the Fourier contour fixes it. Indeed the integrated leading answer is π⁵δ³(ξ)/8.

Consider a rotationally invariant mismatch of the separated eight-fermion top at the next degree, with angular averages taken if necessary,

    F₁(h,s) = (15/2) h⁻⁵ f(−s²/h²),     ∫₀^∞ p |f(−p²)| dp < ∞.

This is a hypothesis on the scaled limit for **all** s/h, with a fixed prescription for its extension. Direct change of variable p=s/h gives

    ∫ d⁶χ F₁(h,s) = π³ ℒ/(16 s²),   ℒ = 60 ∫₀^∞ p f(−p²) dp.          (1)

The same bound with absolute values is locally integrable in three source dimensions. There is no joint point ambiguity **at degree −5**. A distribution supported just at the joint origin would be a sum of derivatives of the delta function of scaling degree at least six. This assumes the axis prescriptions are already fixed. A term supported on ξ=0 for positive h is outside the function hypothesis. A coupling-dependent multiple t δ⁶(χ)δ³(ξ) needs a separate test too. It has critical coordinate degree.

If the homogeneous formula is used only for h below a fixed positive cutoff, a bounded f at the origin makes the discarded large-h integral bounded near s=0. A remainder bounded after absolute χ integration by C(1+s)^m (1+s^(−2+ε)) with 0<ε<2 gives relative O(a^((1+ε)/2)). Rescale ξ=√a u against each differentiated Gaussian to see this. These are sufficient bounds. An arbitrary string vertex may violate them.

Use the common-source prescription and test by (−1)ⁿ ∂₃^(2n)G_a as in UNIFORM-REVIEW. The Fourier transform of s⁻² is 2π²/|W₀| (insert a radial exponential cutoff and integrate the sine). Relative to the leading delta function the insertion is therefore ℒ/|W₀|. The observable change is

    δI_n/I_n⁽⁰⁾ = √a ℒ Γ(n+1)/Γ(n+3/2),    δy_n = ℒ/[4π^(3/2)(n+1)]. (2)

Here m_n y_n multiplies t and m_n=Γ(n+2)/Γ(n+3/2). No Taylor expansion in s/h was used. A bare density error q h gives ℒ=3q, also obtained by expanding 3π⁵/[16 tanh²(πs)] in UNIFORM-REVIEW (10).

## 2. Compare with the separated invariants

For the [D315 quadratic block](../d315/README.md) write z=−p², A=1−z and

    R = A⁻³ + 4z A⁻⁴ + (16/5) z² A⁻⁵ ,
    V = 2 A⁻³ + 4z A⁻⁴ ,
    T = 2R − V ,     S = z R′ − T .

Take D=(1−z−2xu√z−x²)⁻¹, average with density 1/2 over −1<u<1 and read the x⁴ coefficients of D, x²D², xu√z D² and zD². These are R,V,T,S respectively. This order of exterior extraction works everywhere on the imaginary axis. Then

    f = q R − 2 P₁ S − 2 P₂ T − 2 P₃ V ,
    ℒ = 3q − 2P₁ + 8P₂ − 20P₃ = 3(5S₀ − 7S₁ + 3S₂).                  (3)

The first equality for ℒ follows by elementary integration with w=p²/(1+p²). The last uses the three D315 relative slopes in a common displacement chart. This independently recovers 4π^(3/2)L without interchanging a small-source Taylor series and an integral which straddles its convergence circle. All four terms satisfy the absolute bound separately. The geometric top has f=0 by UNIFORM-REVIEW. Its joint leading contact is present in both calculations.

There is a sharp limitation to three Taylor measurements. Add f(z)=z³/(1−z)⁶. The three Taylor rows are identically unchanged yet ℒ=−3/2. This control falls outside the D315 graded block. There is no evidence for this extra term in string theory. A singular elimination would require checking (1) or its replacement before using three Taylor tests.

## 3. What if the auxiliary triplet couples only to the leading light pair?

The [independent split calculation](DISTRIBUTION-REF.md) tests this directly for the full geometric vertex. There is also an exact comparison for the six local insertions. In scaled variables r=|W|, z=j·W restore exp(−r²) using j ↦ j+iη with density (4π)^(−3/2) exp(−η²/4). In the insertion the tilted mean of the shifted vector is j−2W and its centred contraction is −2I. Thus shifting the insertion as well as the leading exponential takes

    (A, B, C, D, E, F)
    ↦ (A−2D−6E, B−2C+4E, C−4E, D, E, F).

Here A–F are D315's polynomial coefficients. This map acts on explicit sources after odd and transverse integration. The change of y_n is exactly

    −2D − 4C + 2E + (−2C − 4E)n .

Its second difference vanishes. The ambiguity changes the stationary slope p₂ in general but preserves L. This is why the curvature route can use (1) even for the unshifted quadratic vertices **within this class**. The stationary route must use the actual fixed-flux action. Artificially shifting its nonlinear terms could give an erroneous stationary prediction. Independent changes to the external states or a nonlocal contact have not been included.

## 4. The physical comparison to perform

Use H_{n,j} for the hard component of [CALIBRATIONS](CALIBRATIONS.md) with j additional bottom scalars. At fixed charge take the joint sign projection of [SOFT-REVIEW](SOFT-REVIEW.md) and the same ordered removal of factorisation terms. Divide each leading scalar insertion by K=2πi δτ in the transported state convention. If a_{n,j} is the relative half coefficient of that physical local component divided by m_n, define

    a_{n,j+1} − a_{n,j} = c + d_{n,j} ,
    a_{n,6+n} = y_n + 8 b_d + u_n .

Here c is the ordinary mixed bottom-scalar coefficient, b_d the analogous dilatino coefficient. The second equation uses the Ward comparison with eight dilatinos. The u_n include any difference of its finite projection from the local calculation. The d_{n,j} include any ordered soft discrepancy after subtracting the common c. A mean shift of c must be subtracted from every d. These are definitions of physical remainders. No unmeasured leg is replaced by a covariant derivative. With D_n the sum of d_{n,j} over j one has e_n=8b_d−(6+n)c+u_n−D_n.

| n | Ordered steps j → j+1 | Weight of each d in c_half/m₂ via stationarity | Via curvature |
|---|---|---|---|
| 0 | j=0,…,5 | −1/3 | −1 |
| 1 | j=0,…,6 | 4/3 | 2 |
| 2 | j=0,…,7 | −1 | −1 |

The weights of u_n have opposite signs. Entries are for an individual step in the specified order, with no permutation factorial. The two protected zeros then give the same target in two ways,

    c_half/m₂ = [2(p₂−c)+3(u₂−D₂)−4(u₁−D₁)+(u₀−D₀)]/3
              = ℒ/(12π^(3/2)) + Δ²(u−D).                               (4)

The second form assumes the remaining local terms have affine y_n, and (1) accounts for the entire curvature. The two formulae agree only with consistent inputs. They do not give independent equations for the remaining unknowns. A matched change of variables moves terms between the displayed entries while preserving the sum. A separate finite subtraction confined to the four-photon component moves it by its full normalised amount. The allowed four-photon tensor in CALIBRATIONS §6 prevents using linear supersymmetry alone to veto that possibility.

[WARD-REF](WARD-REF.md) gives an alternative coefficientwise comparison by keeping the hard momenta fixed and splitting a spectator. In the regular expansion it obtains the same increment c in every position. It requires the common finite restriction and exhaustion of the graded terms. One need not assume commutation with a simultaneous multi-soft limit for this comparison.

For the differentiated weak-coupling step a useful sufficient condition is a remainder R(g) holomorphic on disks |g′−g|<ρg for all small positive g with a common bound C g^(1/2+ε) there after stripping the exponential and leading power. Cauchy on the half-radius circle gives |g∂_g R|≤2C g^(1/2+ε)/ρ. The exponential derivative gives the leading scalar disk, and ∂_τ g=i g²/2 leaves an extra g on the stripped Euler derivative. The geometric Gaussian bounds have this sectorial extension for fixed real phases by replacing G_a by a wider real Gaussian times a constant for each scaled derivative. This does not bound the physical cycle for complex coupling. Nor does it turn a derivative into an on-shell insertion.

**Decision.** For the geometric vertex the integrated mismatch is zero. For the physical vertex the neutral slope and mixed frame must still satisfy (1)–(3) or an equivalent integrated comparison. Even their vanishing would leave the second difference of the finite Ward errors. Equations (1) and (4) specify the required tests with all weights and signs. See [check_transfer.py](check_transfer.py) for the symbolic extraction, independent real quadrature, Gaussian restoration and 21-step comparison. These combinations were checked in software by the author. No human specialist review.
