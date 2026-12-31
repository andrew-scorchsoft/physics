# D312 independent protected R² normalization route

31 December 2026. Companion to REPORT.md and QUANTUM.md. The aim is to fix p0 (and then p1 if the residual measure class is sufficiently reduced) using a protected physical amplitude instead of assuming a strict off-shell quantum charge.

## Physical normalization probe

Green–Gutperle [hep-th/0002011v2](https://arxiv.org/pdf/hep-th/0002011) §7 (7.10–13) derive the minimal two-closed-graviton D-instanton contribution to D3 R², with each graviton obtained by four broken η actions on a pure D(-1) dilaton disk, saturating the eight exact M′ Goldstinos. The leading lifted integral has no W source, thus probes precisely the n=0 reduced weight. Their §7 explicitly distinguishes mixed gravitational disks with two twist fields (case c) from pure Dirichlet ones and does not calculate the former.

Lin–Shao–Wang–Yin [1503.02077](https://arxiv.org/pdf/1503.02077) §3.3 (3.15–16 and discussion following) derive R² coefficient f_R=Z_1, the modular completion/harmonic function up to the usual nonanalytic log anomaly. Its nonzero-charge cusp Fourier coefficient has no relative √g_s algebraic correction. Thus independent physical R² at the same instanton charge can test the reduced normalization *provided* there is no independent half-order correction to its two source disks in the same scheme.

At the minimal p⁴ R² derivative order, half-order topology permits replacing one pure closed disk by a mixed disk with exactly two stretched W fields; two closed on one disk or an annulus replacing a pure disk costs ordinary g_s. Pure closed disk position dependence e^(i k_perp x_perp) may produce χ² at relative half-order but adds two external momentum derivatives, thus D²R² rather than R². At minimal two gravitons θ⁴+θ⁴ saturate all eight exact M′; replacing some with lifted λ cannot saturate the exact modes without additional sources of Goldstino dependence. If the fully matched broken η Ward pull applies, the new stretched-field source reduces to a **zero additional momentum** complex axiodilaton + WbarW coupling.

## Why that soft source is zero in canonical local matching

A constant dilaton variation changes the coupling and frame-dependent α′ normalization. The canonically normalized mixed light-field quadratic mass at coincident configuration is identically zero for every constant dilaton value; differentiation cannot give a zero-derivative WbarW mass source. A derivative of kinetic normalization or separation mass adds external momentum or χ², hence is beyond the half-order soft scalar probe. This is the zero-momentum background-deformation/soft-dilaton argument; off-shell field-rescaling, exceptional ghost and local-coordinate partners must be included. Constant RR scalar couples total quantized D(-1) charge (in T-dual picture the corresponding RR charge), which cannot vary continuously with a small W deformation in the same charge sector. Thus the independent constant RR scalar W² coupling is likewise absent. These are local soft matching arguments, not a theorem for unregulated disconnected disk cells.

There is also a useful direct worldsheet finite-part check of the NSNS matter vertex. Place mixed NS twists at boundary 0,∞ on UHP, choose the closed vertex in (0,0) picture (two open in −1), fix |z|=1 using residual boundary-preserving dilations. At zero closed momentum the bosonic metric part of the closed vertex is ε_MN ∂X^M(z) bar∂X^N(barz). In an ND real direction, half-mode oscillators give
```
<∂X(z)∂X(w)>_tw = −α′/2 · (z+w)/(2√(zw)(z−w)^2).
```
Indeed Σ_{r∈Z+1/2,r>0} r u^r = u^(1/2)(1+u)/(2(1−u)^2), with radial continuation. Doubling through the N arc (positive real), at z=e^(iθ), w=e^(−iθ) the trace kernel is proportional to cosθ/sin²θ. In uniform DD directions the sign reverses from doubling and the kernel is proportional to csc²θ. The residual radial gauge leaves a constant angular integration measure at |z|=1. In the symmetric angular subtraction δ≤θ≤π−δ,
```
∫ cosθ csc²θ dθ = 0,
∫ csc²θ dθ = 2cotδ = 2/δ + O(δ).
```
There is no finite zero-momentum metric/dilaton trace term in this explicit cell subtraction. Arbitrary constant diagonal polarization is just a sum of such directional terms; off-diagonal contractions vanish. Signs and common normalization do not affect the zero. This is a concrete *bare zero-momentum matter* check, not a complete soft closed-string theorem: the physical dilaton includes the correct ghost representative, and k·ψ terms can interact with endpoint poles if the soft limit is taken after integration.

The endpoints θ→0,π correspond to closed-to-open degeneration on the two uniform boundary arcs, not collision of the two boundary twists. At the desired derivative grade a physical scalar closed-to-single Abelian gauge field coupling vanishes (DBI has no linear F for scalar NSNS; RR axion couples charge or F∧F). Possible closed scalar coupling to one position scalar carries k, but the leading mixed WbarW position-scalar cubic is absent at coincident configuration (mass χ², derivative at χ=0 zero; flat translations in other directions). Thus there is no independent physical massless endpoint residue generating a zero-momentum W² scalar contact at this grade. Unphysical power pole subtraction and BRST/PCO/gauge matching still require a common scheme.

Conclusion for this probe: with exact broken-Goldstino pull on the minimal R² amplitude, local soft axiodilaton coupling as above, subtraction and collective normalization matched to the SWY integral, the protected coefficient fixes p0=0. It is not valid to appeal to the leading GG R² formula alone as proof, because they explicitly omit the mixed disks and full off-shell completion.

## When p0 fixes p1

If all local analytic tree terms, including the physical source-linear quartic proven on shell in REPORT.md and the p² source/fermionic/auxiliary terms, have been transported into the standard gauged hypermetric+linked-source coordinates with all induced Jacobians, the remaining analytic half-order loop density by grading is h=α r+β χ². Integrating χ gives h_red=A r+F/r with F proportional β (in canonical Gaussian units <χ²>=3/r), p0=A+F, p1=A, p2=0. Thus p0=0 alone is insufficient if χ² survives (gives F=−A and the p1 direction r−1/r).

A separate plausible exact separation normalization excludes β:
- At w=μ=0, tree disks are pure D(-1) disks; no D3 arc without boundary changes. Pure collective position, Goldstino and rigid gauge normalization can be tied to exact flat translations and true Haar. Any nonlinear coordinate conversion must be transported, but no physical D3-dependent tree Jacobian at w=0 is generated by mixed diagrams.
- The separated mixed D(-1)/D3 annulus supertrace is identically zero for every transverse separation. SWY §2.2 (2.16–19) treats its free quadratic oscillator and retained-ground det ratio to normalize W,μ, and D311 INDEX/ANNULUS derives the relevant pointwise supertrace/ground normalization. Thus no residual analytic separation-dependent vacuum term in that chart *if* the correct zero-mode extraction/orbit normalization is matched.
- Ordinary loop corrections to a smooth coordinate/measure **normalization** are relative g_s times nonnegative powers of physical χ, too late for √g_s; this does not apply to singular nonanalytic terms. The actual annulus action vacuum term χ² could occur at √g_s, but vanishes by the displaced no-force statement under the matched normalization.
- This does not prove absence of every off-shell ghost/aux measure correction in arbitrary SWY coordinates; the linked coordinate changes and normalizations must be included before making the β=0 inference. Pure annulus no-force alone does not fix the collective Jacobian.

If this analytic separation-normalization hypothesis holds, β=F=0, so p0=p1=A. The protected R² p0=0 then fixes all of the residual density and hence the physical four-source half-order coefficient *in this matched analytic class*. This avoids inferring homogeneous quantum Ward solely from an antifield-linear charge (QUANTUM-UPDATE). The main remaining assumptions are complete classical analytic local/BV equivalence (the p² mixed source, exceptional ξ/ghost and Jacobian sectors still need explicit matching), exact broken η pull for both R² and D⁴F⁴, protected-source soft closed matching and canonical separation/orbit normalization, and exclusion or control of nonanalytic/tail contributions at this grade.

No completed unconditional coefficient or proof that every full string interaction is in the normal form.
