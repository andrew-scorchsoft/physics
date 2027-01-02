# D295: first subleading single-instanton D4F4 correction

**Current research status and reading order:** use [START-HERE.md](START-HERE.md) and the relevant [ROUTES.md](ROUTES.md) row. The D295 text below is the preserved historical starting point, not the current proof status.

31 December 2026. Five native OpenAI Dot investigations, followed by fresh independent reviewers of the modular deformation, power counting, radial response and metric-cancellation proof. Starts from merged [#157](https://github.com/andrew-scorchsoft/physics/pull/157). No human specialist check, no physical coefficient claimed. The reason to do this is to test a genuinely independent prediction of Green–Gutperle rather than to repeat the leading-order boundary calculation.

## Decision

**The actual first subleading coefficient is not calculated.** We found a meaningful exact cancellation *within a specified class*, a stronger modular ambiguity surviving all the leading-instanton data, and a reduced concrete matching problem. Neither symmetry nor leading coefficients can force the conjectured vanishing. This is an actionable intermediate result, not a completed NLO string amplitude.

### Exact target

In SWY's (3.16), (4.24) and (5.5) normalization, after isolating the analytic local eight-derivative term and stripping its displayed one-instanton prefactor, define R(g_s). Green–Gutperle gives R(g_s)=1, no relative algebraic fluctuations. The formal expansion allows

    R(g_s) = 1 + c_{1/2} sqrt(g_s) + c_1 g_s + ...,

with possible nonanalytic/threshold terms treated separately. Neither existence of a physical fractional-power correction nor vanishing of c_{1/2} is assumed. Start with c_{1/2}; only if it cancels does c_1 become the next decisive target. Both a verified nonzero correction and a rigorously complete zero would add information; the latter still would not prove the whole modular function. See [prior work and normalization](PRIOR-ART.md).

### 1. A real partial cancellation theorem

Within a *standard gauged two-derivative hyperkähler model* with a single full four-real-dimensional hypermultiplet, fixed tri-holomorphic U(1) gauge volume, and complete moment map R, the Gibbons–Hawking metric takes the local form

    ds² = V(R) dR² + V(R)^(-1) (dψ + A)².

The fibre-volume weight, six-real χ Gaussian and saturated eight-odd λμ determinant give V × V³ × V^(-4) = 1 pointwise. With a field-independent auxiliary quadratic term the potential is a|R|², a=g_s/(16π³) in the SWY variables, and photon insertions exclusively linear in R with no additional source-contact or measure terms. Thus the four-source moment is the same full three-dimensional Gaussian for all admissible V. The cancellation covers **all metric-induced corrections within this class**, including nonlinear coordinate maps. A full FI shift would add a source-only contact and make the generating function constant, so its physical identification with the photon sources is not assumed. Fresh reviewer verified the volume, determinant, SWY measure factor and source distinction. [Proof and radial response](DIRECT.md).

The *physical* OSFT action need not reduce completely to this model at the next order. Vacuum four-Ramond, χ-dependent fermion mixing, higher string/auxiliary interactions, vertex-specific and finite matching terms can escape the theorem. The independent cross-review explicitly found a four-Ramond contraction that survives simple saturation. The exact scalar matching identity is therefore a diagnostic for specified monomials, not a complete coefficient.

### 2. Even all leading coefficients do not fix the next term

Let τ=x+iy, r>0, Δ=η²⁴, E₄ the holomorphic weight-four Eisenstein series, and E^{nh}_{12+r} the normalized positive weight-zero nonholomorphic Eisenstein series. Define

    H_r(τ) = y^12 [Δ overline(E₄³) + c.c.] / E^{nh}_{12+r}(τ).

It is smooth, real analytic, modular invariant and CP even. Each fixed nonzero charge has coefficient O(y^(-r)e^(-2π|k|y)); the exact leading term there is y^(-r) τ_Ram(|k|) e^(-2π|k|y), where τ_Ram is Ramanujan's tau function. Zero charge is O(y^(-r)e^(-4πy)), so no algebraic or logarithmic perturbative coefficient changes. A weighted Fourier convolution estimate proves the denominator cannot change this conclusion. Adding εH_r preserves **every leading instanton coefficient**, with arbitrary shifts at relative g_s for r=1 or sqrt(g_s) for r=1/2. It is stronger than generic Maass cusp ambiguity, not a claim that such a function is physically realised.

An explicit polynomial mixed axion-dilaton six-point local D-term vertex is nonzero; its exact exterior-algebra test is 96+576+96=768. This accords with the independent D-term freedom described in SWY §5. It does not imply a full nonlinear IIB supersymmetric completion; it demonstrates why a derivation based on those known linearized Ward identities and modularity alone cannot settle the physical answer. [Proof](SYMMETRY.md). Independent review and numerical Fourier checks pass.

### 3. Formal half-order inventory and narrowed matching target

The rescaling of lifted modes gives physical insertion weights 1/4 for bosons and 3/8 for odd variables. The first possible nonleading power is sqrt(g_s); charge and saturation preclude intermediate quarter-power terms in the formal expansion. The finite inventory includes source merging, source corrections, an inserted annulus and the disk vacuum corrections. Zero-lifted one-photon annulus is ruled out by Lorentz structure. Under an exact, regulator-compatible Goldstino Ward pull, corrected single-photon disks reduce to W⁴, W²χ² and Wμλ classes. All surviving *formal polynomial* radial integrals converge, but this does not control nonpolynomial or bulk massless contributions.

For the scalar sector parameterized in [DIRECT.md](DIRECT.md), the exact first response is

    c_{1/2}^{scalar}=(64π/5)(Σ j_i + 8h − 3e − f + q − 4d)
                         + (4/(5π²)) Σ ℓ_i.

The coordinate-change direction B=8b,D=2b cancels by the exact identity a⟨r³⟩=4⟨r⟩. A four-Ramond toy contraction demonstrates why one cannot drop all omitted λ insertions. The mixed single-photon λμw orientations must be matched; equal coefficients cancel, unequal ones survive. The conformal mass in an abelian constant F background has odd rather than quadratic F dependence, but this is a canonical mass-coordinate statement, not proof that a fixed-coordinate OSFT merged two-photon vertex is absent. See [power counting and cross-review](POWER-COUNT.md), [direct matching](DIRECT.md).

The remaining physical matching must include corrected one-/two-photon vertices, W⁶ and the other half-order vacuum classes including mixed four-Ramond W-independent terms, the gauge/collective coordinate Jacobians, ghost and auxiliary relaxation, and contact/propagator subtractions in the same scheme. Do not assume the scalar class formula is the full answer.

### 4. IR scope

The abelian four-dimensional isolated open-sector F⁴–instanton D⁴F⁴ two-particle cut starts at p¹² log p, not p⁸, since there is no instanton F⁴ term. Bulk six-transverse-momentum propagation can instead generate a p⁸ log from sufficiently low-derivative sources; its instanton charge and order need actual matching. Discrete L₀=0 strip pole replacement, bulk/open factorisation and finite analytic matching are different infrared questions. Closed-string R⁴ NLO work is useful method, not transferable cancellation. [IR and measure report](IR-MEASURE.md).

## Reproduction

    python explorations/five-track-audit/g49-subleading/check.py

Independent finite checks: modular S/T via lattice sum, Fourier coefficients approach 1,−24,252 after rescaling, exact radial moments and field-redefinition cancellation, metric/Gaussian powers and source-only contact distinction, 25 mixed determinant orientation checks, D-term Grassmann coefficient, and nonzero toy invariant four-Ramond contraction −20/r in a stated mixing convention. These are checks of the algebra, not actual worldsheet vertices or physical proof. No human review or external contact.

## Next audit

Try to falsify the modular and conditional metric arguments. Then either match **all remaining** order-sqrt(g_s) terms in one consistent OSFT/BV/IR scheme, or prove they reduce to the protected metric class with no independent source terms, or show a nonzero complete coefficient. Only after resolving this order attack the ordinary g_s correction. Do not present an isolated surviving term as the physical amplitude. [Detailed Claude handoff](CLAUDE-AUDIT.md).

## Follow-up after independent Pro

The [D313 test](d313/README.md) reduced the half-order to a three-pole and second-difference comparison. The [D314 native follow-on](d314/README.md) uses the full boundary soft identity, explicit projected mixed block, neutral-source and uniformity tests. These narrow the unresolved physical matching rather than computing the complete coefficient. The leading results and their global contour qualification remain unchanged.
