# D365 — actual zero-momentum two-top scalar contact and SWY collective-source cumulants

31 December 2026. Independent direct-IIB follow-up to D364, separate from D363's M5 ultraviolet route. **Decision:** actual low-energy closed scalar sewing gives a nonzero finite same-chirality contact despite a zero massless residue. It exactly cancels a spurious double-top variation of the holomorphic bare D(-1) phase. The physical displaced mixed quadratic masses likewise have nonzero covariant two-top background Hessians, but their full free NS/R partition response cancels. The leading SWY saturated four-photon collective density has exactly cancelling double-top contact/product cumulants; an independent raw auxiliary-ξ gauge calculation gives the same result. None of these establishes the unknown interacting half-order mark: its regular cumulants retain rather than eliminate its coefficient. No specialist review or new physical D4F4 value.

## 1. Actual soft-sector cubic and its finite cancelled pole

Use the IIB axion/dilaton scalar kinetic metric in a fixed Einstein background, as in [Gubser–Klebanov–Tseytlin hep-th/9703040 §3](https://arxiv.org/pdf/hep-th/9703040) and [Lin–Shao–Wang–Yin 1503.02077v3](https://arxiv.org/pdf/1503.02077v3). In old linear canonical tangents a,φ, `τ=x+b y a+i y exp(−bφ)`, `b=√2 κ10`. The Euclidean two-derivative scalar action is

```
L2=½[(∂a)²+(∂φ)²],    L3=b φ(∂a)²,
T=(a+iφ)/√2, B=(a−iφ)/√2,
L2=∂T·∂B,   L3=−ib/(2√2)(T−B)(∂T+∂B)².
```

Here T is *top*, anti-holomorphic tangent at positive instanton charge. In particular the scalar propagator pairs T and B, not T and T. Both actual external top waves are on shell `q1²=q2²=0`; K=q1+q2 is generic nonzero before taking the soft limit. From the displayed cubic action, with all incoming labels, derivative Fourier signs `∂→ip`, and the third (internal) momentum −K, exact third functional derivatives are

```
V(T,T,T)=−ib K²/(2√2),
V(T,T,B)=−3ib K²/(2√2).
```

E.g. for TTT, the three possible differentiated pairs sum to `−K²/2` and each occurs twice; for TTB, the differentiated T–B pairs sum to `−K²` and the T–T pair is `K²/2`. In Euclidean connected effective action matching, if there is a source J at the other end, the first-order cross term from stationary elimination is `−V J/K²`; equivalently use the propagator and vertex signs in the expansion of `exp(−S)`. With the T/B cross propagator, the two physical sewings therefore add

`+ib J_B/(2√2)+3ib J_T/(2√2)`.

These contributions have **zero pole residue** as K²→0, but are finite and nonzero. This is a direct two-derivative IIB calculation, not construction of an arbitrary finite contact. For two same-chirality T fields the linear graviton coupling from the quadratic scalar stress tensor (`∂T ∂B`) is zero. Other two-derivative IIB form-field kinetic terms contain pairs of the corresponding form strengths and do not supply an additional two-top/one-form cubic about the stipulated flat zero-flux scalar background. Higher-derivative pure-soft closed cubic operators cost extra powers of K or q and do not change this finite contribution in a regular soft subtraction. This statement does not address diagrams with other hard legs and soft poles elsewhere on the hard source.

For any reduced local source `f(τ,τbar)` with the neutral hard four-photon tensor held fixed, the direct old-coordinate TT derivative follows from the actual scalar parametrization, not an arbitrary coefficient:

```
[T²]δτ=−ib² y/4, [T²]δbarτ=+ib² y/4,
J_T=√2 b y f_barτ, J_B=√2 b y f_τ,
D_TT=2b² y² f_barτbarτ+(ib² y/2)(f_barτ−f_τ).
```

Add the finite soft scalar sew above. It gives `(ib²y/2) f_τ+(3ib²y/2) f_barτ`; the sum is

`D_TT+sew=2b²(y² f_barτbarτ+i y f_barτ)`.

This is precisely the covariant (0,2) Hessian `−2b² B1 B0 f` of D364 SOFT-HESSIAN. Here the important advance is the **actual graph** yielding the connection term, not a repeat of the derivative filter. The graph must be included exactly once: if Riemann-normal scalar tangent sources are already used, this exchange's local analytic contribution is already represented by that field-change contact. The sign is checked by the inverse transformation to normal tangents, `a=A−bΦA`, `φ=Φ+b A²/2`; along pure top tangent this gives old T shifted by `+3 ib T²/(4√2)`, old B by `+ib T²/(4√2)`, the exact two derivatives above.

For the physical **bare D(-1) charge-one action multiplier** `f=e^(2πiτ)` (SWY §2 and isolated RNS/GS boundary-state convention; constant RR potential source is exceptional in [Moosavian–Sen–Verma 1907.10632](https://arxiv.org/pdf/1907.10632)), the direct old-coordinate TT vertex is `+π b² y f`. The cancelled propagator contributes `−π b² y f`. Hence the same-chirality top pair is zero after the matched soft-sector sum. More generally a geodesic in the complexified scalar metric whose initial direction has δτ=0 has τ constant: the τ geodesic equation contains only `Γ^τ_{ττ}(dτ/dλ)²`, so its solution with zero initial derivative stays constant. Thus classical holomorphic factor undergoes no top variation in covariantly transported scalar tangents. It does **not** follow that the interacting measured D(-1)/D3 coefficient multiplying the phase is holomorphic. This is a true charge-source result, not a statement about a symmetric-picture RR field-strength vertex at zero momentum. The exceptional axion one-point and the ordinary finite scalar sew are logically different ingredients.

## 2. Actual displaced stretched-string quadratic source

[SWY 2602.21281v1](https://arxiv.org/pdf/2602.21281v1), (2.14)–(2.19), fixes the free mixed NS/R partition measure by matching the vanishing annulus. In their dimensionless kinetic variables, write `R=wbar w`, `h=(δx_string)²/(4π²α')`, `M=g_AB` with `M²=−4h` in the stated spinor convention, and action `h R+μbar M μ`. The two complex mixed NS fields give inverse determinant ∝ h^-2; four Grassmann pairs give det M∝h². The normalizing constant is independent of h and y, and the free mixed product is exactly one for positive h. Fix **Einstein-frame physical displacement** and orientation; since g_string=y^-1/2 g_E, h=y^-1/2 h_E, M=y^-1/4 M_E. In canonically transported mixed fields these are actual stretched-string kinetic eigenvalues (normalization fixed by SWY's free integral), not an assumed arbitrary soft mass term. Their covariant two-top background Hessians are nonzero:

```
∇TT h = +b² h/8,
∇TT M = +3 b² M/32.
```

The single top variations are respectively `−ib h/(2√2)`, `−ib M/(4√2)`. This follows by varying the known physical stretched threshold and including the scalar-sector finite connection in §1; it is not a literal computation of a full RNS disk with both closed insertions at finite momentum. At coincidence these derivatives of the free mass vanish, but at displaced branes they cannot be dropped before the mixed integral. In the free partition function the two-mark logarithm is `−<S_TT>+<S_T S_T>_c` under the matched background variation. Exact Gaussian moments are `<hR>=2`, covariance 2; for the Grassmann pairs `<μbar M μ>=−4`, connected square −4. Thus

| free block | direct two-mark `−<S_TT>` | two-single-mark connected | sum |
|--|--:|--:|--:|
| mixed NS | −b²/4 | −b²/4 | −b²/2 |
| mixed R | +3b²/8 | +b²/8 | +b²/2 |
| total | +b²/8 | −b²/8 | 0 |

The direct two-top mark alone in the complete free NS/R block does **not** vanish, even with equal numbers of physical states; only the complete determinant variation does. This prevents another possible source-counting shortcut. This identity concerns the free annulus matching; the interacting quartic, Yukawa saturation, marked determinant and transport of hard ordinary states are separate.

## 3. Actual leading SWY saturated four-photon density

In (2.25)–(2.27), (3.3)–(3.16) SWY, the leading bosonic exponential is `exp(−a R²−hR)` with `a=g_B/(16π³)=1/(16π³ y)`. Integrate the lifted λ and mixed μ modes by saturating all eight of each: the leading Yukawas give `R⁴` (after the Grassmann determinant), and each of the four photon disks contributes one bilinear W, hence after angular integration another R⁴. The θ top saturation and known physical kinematic tensor are factored out; only the radial integral is at issue. The four-real-NS measure gives R dR, so the radial power is R⁹ before χ integration. The leading coefficient in Einstein units is y-independent times q=e^(2πiτ); SWY's explicitly normalized measure `(2.26)` and prefactors in `(3.16)` implement this. Holding χ_S dimensionless, the radial density is proportional to

`y^(-7/2) R⁹ dR d⁶χ_S exp(−aR²−χ_S² R)`.

Indeed integrating χ first produces R^-3, the remaining `R^6 dR` integral scales as y^(7/2), hence the prefactor (independently consistency with the full leading physical normalization). At fixed Einstein displacement `χ_S²=y^-1/2 χ_E²` in our dimensionless reference units, `d⁶χ_S=y^-3/2 d⁶χ_E`. The actual saturated density before χ elimination is therefore

`y^-5 R⁹ dR d⁶χ_E exp(−X−Z)`, `X=a R²`, `Z=y^-1/2 χ_E² R`.

The variables X,Z are independent Gamma(7/2,1), Gamma(3,1) under this normalized leading density. Work at finite area of the integration variables or with convergent Gaussian/Gamma integrals in this leading exact model; do not infer the uniform soft transport of the full action. On positive charge, with the phase stripped, write `D=y∂y` at fixed χ_E and R. Then its one-mark logarithm and covariant two-mark insertion (the B1B0 filter in normalized units) are

```
M1 = D log(density) = X + Z/2 −5,
B1 B0(density)/density = ¼[M1² + D M1 + M1]
                      = ¼[(X+Z/2−5)² −5 + Z/4].
```

These are actual derivatives of the explicit leading SWY collective integral in a specified physical displacement chart. Direct two-mark contact `(D+1)M1/4` averages `−17/16`; product of one-mark insertions `M1²/4` averages `+17/16`, because variance X=7/2, variance Z=3. The sum is zero. In the separate χ-integrated chart, the one-mark logarithm is `X−7/2`, direct and product are −7/8 and +7/8, also cancel. **Do not interpret the contact pieces as unique invariant physical amplitudes; their values move under measure and field transformations.**

This directly agrees with d0_dual's independent raw-ξ calculation (communicated during this run): in pre-auxiliary variables the gauge weight is `y^-3 exp(−C b_aux²/4+i b_aux R/4)`, and fixed χ_E adds Jacobian y^-3/2. Their generator is `Q=−9/2−Z_b+Z/2`, with `(D+1)Q=−9/2−2 Z_b+Z/4`. The conditional raw auxiliary Gaussian has `<Z_b>=1/2−X` and variance `1/2−2X`; these reproduce precisely our post-auxiliary insertion above. In that chart direct/product are `+9/16,−9/16` before this elimination. Thus dropping auxiliary or ordinary measure derivatives can even reverse the sign of the apparent local mark. This cross-check reflects the actual leading SWY ξ-induced quartic, not a new assumption of equality of arbitrary regulators.

For a regular half-order insertion in this same collective chart, let the fully saturated monomial be `t^ν r^p H^j` with `t=y^-1/2`, `r∝R/√y`, `H∝χ_E²`, so `Z∝rH`, fixed proportionality as in D349. The shifted gamma shapes are `k_X=7/2+(p−j)/2`, `k_Z=3+j`. Assume the resulting moments exist (`k_X,k_Z>0`); possible angular coefficients or source labels are held fixed and must be transported separately if not scalar. Then the actual modified generator is `M1−(ν+p)/2`, its mean is −ν/2, and the variance exactly cancels `<D M1>` in the second marked cumulant. Consequently its integral's two-mark response divided by the monomial's own integral is

`ν(ν−2)/16`.

In particular ν=1 gives −1/16, **not zero**. This demonstrates within the explicit SWY collective calculation why the leading determinant cancellation does not extend to arbitrary interacting half-order terms merely by using the opposite-chirality source. It verifies the D364 detector using actual moduli rather than just differentiating an assumed final coefficient. It is not a value for the missing half-order term. Source-dependent Jacobian, additional primitive soft couplings, exceptional sectors and nonuniform chart remainder need their own computation.

## 4. Euler grading and why no simple odd selection proves more

SWY's disk constant `C_D²=π³ y` and `(2.14)` normalization give factors `y^-1/2` for the mixed string-field W and μ. Rescale the inner variables on `(2.26)` so the leading action remains finite: `w∝y^1/4`, `χ_S∝y^-1/4`, `μ∝y^1/8`, `λ∝y^-3/8` (each exponent follows from making `aR²`, `χ²R`, `χ μbarμ` and `λ μw` order one). Thus the actual mixed NS string insertion has weight y^-1/4, the mixed R y^-3/8, the displacement y^-1/4 and the lifted neutral R y^-3/8. The exact eight undotted θ are not scaled in this count. A connected vertex with Euler index `τ_E=2 handles+boundaries−2`, ordinary open/closed canonical counts p,c, mixed NS/displacement counts b_w,d, and R counts M,L has string-frame power of g_B in eighths

`s=8τ_E+4p+8c+2(b_w+d)+3(M+L)`.

This agrees with D349 GRADES, with no assumption that the NS/R parity of a world-sheet trace projects out every s=4 term. The ordinary closed canonical insertion pays g_B (t²), but at fixed Einstein κ10 it is a field derivative accompanied by the metric/state conversion. The bare top variation of the DD action is zero after the scalar sew of §1; writing a zero-momentum ordinary RR field-strength operator for the exceptional phase would instead miss the needed contact. A remaining background derivative acting on a world-sheet Euler factor or transported state norm changes its **coefficient**, not its parity or the weight after stripping the known canonical soft factors. Two extra top soft marks on a hard relative Q=1 power of t appear at Q=5 in the string-normalised soft amplitude (two factors t²), after the lower holomorphic-source terms cancel. A naive standalone joined DD double-top vertex starts already at t² because its action derivative contains y, but §1 identifies its compensating finite scalar exchange explicitly.

For n=2 hard photon pairs the D349 fixed-separation estimate `Q+D≥3+2n=7` still implies D≥2 for Q≤5 in its regular monomial/Taylor class, so every such term extends to the full leading radial chart without an exterior promotion at those orders. This is a useful conditional bound on the new soft grade, not a proof of the full six-point marked soft/hard matching at arbitrarily high topology. The eight undotted θ are already saturated by the leading two-minus photons. However, a constant top scalar variation of a mixed disk mass/coupling, including the finite scalar sew, is an even background source: there is no valid rule requiring every such variation to carry eight additional undotted θ. That rule pertains to an isolated top bulk descendant on the pure D(-1) orbit at nonzero momenta, not to the mixed quantum source. The displaced Hessians above show this explicitly.

Even allowing the two protected lower moments to vanish and imposing radial parity does not set a grade-four insertion to zero. For instance a regular local grading test `t(6r³−8r²H+r H²)` consists of even charged/displacement monomials (`b_w+d=6`, disk weight −8+12=4). Its normalized n-pair expectation divided by `m_n` is `6(n+2)−24+12/(n+1)`, zero at n=0,1 and four at n=2. This is **not a proposed physical SWY counterterm**: the `W² χ⁴` component in particular is excluded by the unmodified known free mixed quadratic mass in a true displacement chart, unless accompanied by a field change with its measure. It refutes only the inference from Euler power, rotational parity and two protected zeros without further dynamical equations. The two-ordinary-photon mixed disk has p=2,b_w=2,τ_E=−1, also s=4 and even; D356 actually treats its marked helicity/contact completion. A world-sheet Clifford/oscillator parity in D345 excludes a specific secondary power of the separated geometric trace but not every such hard contact of distinct marks. The two-top mark exercise cannot convert that restricted parity into a statement about the whole hard insertion.

**Remaining physical requirement:** construct a common finite marked six-point subtraction at the required grade, including nonconstant mixed-field couplings, both R/NS scalar sources, closed and open soft external transport and exceptional quotient, retaining the finite sigma-model sew just demonstrated. Equate that calculation to a covariant background derivative of the same complete physical hard action with uniform soft and coupling remainder. The leading examples here supply nontrivial checks (including the exact nonzero finite contact of an actual physical graph) but do not determine the interacting relative half coefficient. No independent explicit RNS mixed disk with two finite-momentum top scalar waves and completed vertical cells has been computed. No external communication or publication warranted by this diagnostic alone.

**Reproduction**: `python check_top_source.py` verifies exact cubic vertices by all permutations, pole-cancelling sew and classical instanton phase cancellation, displaced mixed NS/R Gaussian cumulants, actual leading SWY moments, arbitrary shifted gamma moment formula, and the grading/parity counterexample. Independent raw-ξ agreement as above; no specialist review.
