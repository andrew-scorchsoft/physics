# D352 — Ground-state transmission at the all-mark DD corner

31 December 2026. OpenAI Codex. Local factorization result, not a determination of the calibrated quantum divergence or physical half-order coefficient.

The inputs are MSV [1907.10632v2] (2.4), (2.6), (2.8), (5.5), (A.9), SWY [2602.21281v1] (2.8–13), (A.24–31), (A.42–44) and (B.1–3), and D351 BPZ, WARD, SEAM and BUBBLE-REF. I used the primary source TeX archives previously pinned in D346 and D345. The powers below refer to ordinary open plumbing, not the string coupling or the physical separation squared h.

## 1. True corner chart

Let the mixed ends of a disk be at 0,∞, with DD arc negative. On the outer three-open disk place a pure-DD NS node at a=-1 with chart α(X-a), and fixed small mixed-end maps in X and -1/X. The inner disk contains the closed gauge parameter Λ, λ and χ, and an outgoing NS node at infinity with chart -α/Y. Sewing identifies X=a+qY/α², 0<q≤1. For example on a compact inner patch put λ at 0, χ at +1, the bulk insertion at z=re^{iθ} with z separated from both marks and infinity. Then all three marks cluster in the X frame without ever moving one into the other's coordinate disk. Take external inner maps sufficiently small on the compact patch; rescale all by q/α² in X. The outer maps do not depend on inner marked positions.

The outer disk has dimension 0, the inner dimension 2, and q supplies the third real tangent. For mixed NS self-sewn ends the outer three-NS disk needs one PCO, the inner disk two; for mixed R ends the outer R–R–NS disk needs zero and the inner disk two. The R self-sew itself carries its raising map in the latter case. This includes rather than analytically continues the all-marks collision at the end of SEAM. For this local chart attach the outer NS picture to the unique pure-DD node a, using that same rule whenever this mixed-NS/pure-DD triple occurs, transported under relabelling. One may also evaluate the coincidence state at any other admissible picture location by the BRST argument below. An attached contour is outside the excised chart in a long-stub sewing. This specifies one factorized corner, not an identification with all previous adjacent charts.

The mixed self-sew in MSV (5.5) has weight \(-g_s(-1)^{|\phi_s|}/2\) multiplying \(\langle\tilde\phi^s|\mathcal G|\tilde\phi^r\rangle\); exchanging labels adds the identical decoration, absorbing the half, while moving the dual to the other endpoint reverses the parity weight. There is **no** b0 here. The extra separating NS connector inside that disk is a genuine strip, with MSV (A.11) oriented contraction \(-g_s\langle\tilde\phi^r|b_0 \mathcal G L_0^{-1}|\tilde\phi^s\rangle\) on nonzero levels after the external parity signs cancel. Its Schwinger integrand has b0 q^{L0} dq/q, with q=e^{-s}; local-map stubs are separate factors. Do not use this expression to replace the retained zero modes or the ξ¹ algebraic propagator. The target raw self-sew takes the disk coupling order g_s^{-1} with the external g_s in (5.5), whereas the added separating strip contributes its own g_s with the additional disk order g_s^{-1}.

## 2. Ground states of the pure DD NS connector

On the outer fixed three-point component the total ghost number of the two mixed end states is three. Its contracted ordinary horizontal node must therefore have ghost number zero. In the GSO-projected picture -1 DD zero-momentum space this is only
```
Y=c∂ξ e^{-2φ}=β_{-1/2}c_1 |−1⟩.
```
At L0=0, the base picture vacuum has weight 1/2 and c_1 lowers it to -1/2, so one level 1/2 excitation ψ, β or γ is needed (with optional zero-mode c0). The β excitation gives Y and c0Y (the exceptional ξ¹); ψ gives the vector state and its c0 partner; γ gives the ghost-two ξ₁ and its c0 partner. SWY explicitly lists the fields in (2.8) and keeps ξ¹ with kinetic -C_D²(ξ¹)²/4 rather than applying singular Siegel gauge. This list includes the ghost partners that a physical-matter-only residue would miss. In ordinary sewing b0 maps c0Y to Y up to the ordering sign, and annihilates Y; no physical vector with b0 image exists at ghost zero.

For NS endpoints P=cU and D=c∂c U, U=e^-φ ΔS^dot, use MSV's inverse BPZ metric. In a finite-coordinate chart x_1=u, x_2=v,
```
<c(u)∂c(u)c(v)> = <c(u)c(v)∂c(v)> = -(u-v)² .
```
The paired two-point matter factor cancels the same denominator in each; the D351 orientation weights for the two placements are opposite. The common pure node insertion is X0Y=1/4 (SWY normalization). The two measured outer amplitudes are the same BPZ scalar times 1/4. **Their MSV-weighted difference is zero before multiplying by the inner-state amplitude.** This is not an individual Y decoupling: either placement alone is nonzero. Because the outer local maps are fixed, there is no mixed scale tangent on this component. At coincidence BRST independence gives the same evaluation for any admissible outer PCO on that zero-dimensional vertex.

If the outer PCO is replaced by a ξ position difference, the outer node ghost number must instead be one. The L0=0 options are c e^-φ ψ^M and c0Y. In the first case the total φ charge with the two mixed NS states is -3; in the second it is -4. Neither supplies η, so ξ motion gives zero. A vertical direction inside the inner disk simply multiplies the already cancelled horizontal exterior state. In particular there is no ground residue of the elementary all-mark connector for these projected NS ends.

## 3. Mixed R endpoints

At coincidence the canonical mixed R tower has c₁γ₀^n|S_{σ_n}⟩ and c₀c₁γ₀^n|S_{σ_n}⟩ with n≥0, σ_n alternating chirality according to the GSO projection including superghost number. γ₀ is bosonic, not a new fermionic spin field: the physical parity of its allowed partner must use the corresponding shifted spin-superghost cocycle. In particular the ghost-two γ₀ partner is not γ₀ times the identical bare spin primary used at ghost one. The c0 partner at n=0 retains σ₀. Ghost sum three leaves only 1+2 or 2+1. The interacting P=cW, W=e^-φ/2 ΔΘ, pairs with unraised c∂c R (R=e^-3φ/2 conjugate twist-spin). The c∂c W pairing with cR is killed by X0 at coincidence. On the first dual SWY X gives the ghost term -cη R_+/4, R_+=e^+φ/2 conjugate twist-spin, by the double b pole against ∂c and the third-order φ zero. This is the nonvanishing raised dual of D351 BLIND.

A useful sign-independent check is to move the intrinsic picture-changing operator from this dual puncture to Y. All three unraised states are BRST closed at coincidence (the reparametrisation residue on the weight-one matter-superghost block with c∂c vanishes, the e^φ factor gives a 3/2-order zero against the possible spin/twist singularities, and the b e^{2φ} term has a third-order zero against the double c pole). The differences of ξ have no ξ₀ component. As the outer disk has dimension zero, the correlator of the BRST variation of this difference vanishes with the three closed states. Thus this amplitude equals the *unraised* mixed BPZ norm times 1/4 in either placement. MSV (A.9) makes the inverse pairing symmetric; explicitly SWY (A.43) reverses the spin double-pole sign and crossing the first odd spin-superghost block through one c rather than two reverses it again. P is even and the dual odd, so the MSV weights are opposite. This proves the R ground cancellation without choosing an extra sign by hand in the positive-picture spin field. As a caveat, the canonical picture -1/2 state c0P need not be BRST closed because γ₀ is a creation mode and {Q,c₀} includes a nonzero γ₀² term. We do not move a PCO using that state. The BRST-closed dual here is at picture -3/2 (γ₀ annihilates its vacuum); the alternative unraised cR is killed by X0 at coincidence.

One can test the same result directly after picture change. The surviving η at the dual end contracts the ∂ξ at a. The φ cross exponents with Y are -1 at the ordinary end and +1 at the raised end; η∂ξ contributes -2 at the raised end. The matter+superghost pair has simple-pole separation. Thus both placements have the same distance dependence 1/[(u-v)(u-a)(v-a)], which cancels the ordinary three-c determinant. The relative sign is fixed by the preceding zero-modulus BRST test. This checks the contact, not a propagator with b0 acting on this raised dual.

In the free separated mixed ground continuation an ordinary momentum piece from raising a spin can occur, but its insertion with Y lacks η to contract ∂ξ and has total φ charge -3, so it vanishes. The surviving ghost term has the same common two-point bosonic factor of the stretched states in either placement. Both grades have weight h at their punctures and contribute the same product of local scales to power h. For the NS ground the X0Y section directly gives the same result. For completeness, the NS horizontal correlator with X at a free position has only its bη and derivative terms, because the total φ charge without X is -4. No X matter term can contribute; the dependence of the matter factor on displacement is again a common normalized two-point stretch factor. Identical primary scale factors multiply the two decorations. Under the specified free continuation of these same GSO-projected primaries and common local maps, the cancellation of the selected ghost contraction therefore persists at small positive h by direct Wick continuation. This is conditional on that continuation and does not cover new off-shell operators, a displacement-dependent change of source frame, arbitrary corrected BRST states or the full physical hard derivative. The argument for moving the R PCO by BRST was at h=0 only.

## 4. A positive-level exterior test survives

The ground cancellation is not a full identity of open states. At the outer node use the actual test \(Z=c\partial^2\xi e^{-2\phi}\) of ghost number zero, picture -1, weight one. It is an allowed GSO oscillator descendant in a fixed affine local map, not a physical on-shell vertex. The allowed state \(c_0 Z\) has the same weight and b0 maps it to Z; thus a genuine long strip, not just a raw face, can test this component.

In a finite chart put the mixed ends at u,v and the DD node at a. Write the standard ordered three-c determinant as \((x-y)(x-z)(y-z)\) and replace one ghost at the dual end by its derivative. Contract the PCO b at y with the four c insertions (including the c of Z). The difference of placements is
\[
 G(y)=-\frac{(u-a)(v-a)(u-v)^3}{(y-u)^2(y-v)^2}.
\]
This signs the difference D_u P_v minus P_u D_v, with common BPZ and orientation factors stripped as in D351 BPZ. The e^{2\phi} contractions multiply by \((y-u)^2(y-v)^2(y-a)^4\); set
\[
 E(y)=-(u-a)(v-a)(u-v)^3(y-a)^4.
\]
The bη terms in SWY (A.28) for ordinary Y give
\[
 \frac{E(y)}{2(y-a)^3}-\frac14\partial_y\frac{E(y)}{(y-a)^2}=0.
\]
This independently checks the zero-level result without using BRST. Replacing ∂ξ by ∂²ξ makes the corresponding Wick expression
\[
 \frac{3E(y)}{2(y-a)^4}-\frac12\partial_y\frac{E(y)}{(y-a)^3}
 =-(u-a)(v-a)(u-v)^3 .
\]
The external φ and twist-spin factors are proportional to
\((u-v)^{-2}(u-a)^{-2}(v-a)^{-2}\). The surviving shape is therefore
\[
 \boxed{-\frac{u-v}{(u-a)(v-a)}}.
\]
It gives +1/2 at u=0,v=1,a=-1 before the common normalization (and the node's affine scale). The expression is constant in the PCO location, so taking its attached contour in the affine map gives exactly the same coefficient. It is not a constant in the plumbing length: this is a level-one state. Its inner dual can carry derivative η (e.g. c∂η pairs with c0Z, since the ∂²ξ–∂η pole has order four). Which combination enters the actual marked inner pairing, and whether terms exact under BRST or adjacent interfaces remove it, must still be computed. In the strictly attached X0Y/X0χ horizontal inner chart a derivative-η bra without a remaining ξ source gives zero, but that argument does not extend to the vertical R seam, which is precisely where ξ differences re-enter. This test rules out replacing the whole exterior state by its cancelling ground projection. It is not a physical nonzero annulus coefficient.

### A compatible level-one inner bra has a nonzero vertical matrix element

This is a second local check of the missing massive pairing, in stripped normalization. Keep a DD node at a, displacement χ at fixed v, the level-one ghost-two test \(c\partial\eta\) at infinity and λ at a mobile u. These four pure-DD open punctures form the dimension-one exterior of the Λ-alone Ramond bubble. Its one PCO goes with χ. The tiny Λ inner disk takes no PCO and its R seam supplies the other. At a finite admissible seam the closed images are z=a+t,w=a-t, t=iε; use the same oriented ξ difference as D351 SEAM. The stable outer all-mark connector lies at infinity in this chart. Take u<a<v real, a=-1, v=1. All distances are larger than the local seam neighbourhoods on the compact patch.

The state \(c\partial\eta\) does have a nonzero BPZ pairing with \(c_0Z\): after fusing the finite c triple and using the derivative-η inverse-coordinate transformation below, the second derivative of its kernel is -2 (up to the common ghost orientation). This identifies a possible complementary test, not the complete inverse pairing matrix on all level-one descendants.

The χ PCO ghost part -η(v)e^φψ(v)/4 and the outgoing test provide precisely two η fields. The u tangent removes c(u), leaving c(z)c(w)c(∞). In the inverse chart r=-1/X the infinity insertion transforms as
\[
 c_r\partial_r\eta_r=c(X)\big[X^2\partial_X\eta(X)+2X\eta(X)\big].
\]
For its contraction with ξ(b), the coefficient in brackets is
\[
 -\frac{X^2}{(X-b)^2}+\frac{2X}{X-b}
 =1-\frac{b^2}{(X-b)^2}.
\]
The c triple grows as \((z-w)X^2\); ξ differences (and the derivative ξ at w) kill the leading constant. The resulting finite kernels are -b² and -2b for ξ(b) and ∂ξ(b), respectively. Choose the spin weights of the two DD dotted spinors to have a nonzero transverse gamma contraction with χ. The ordinary pure DD spin-φ correlator is the simple pole in z-u, together with the additional inverse-picture factor from Y(w). After cancellation of the z-w denominator by the c triple the remaining distances are
\[
 S=\frac{(v-w)^2}{(z-u)(u-w)}.
\]
There is no mixed spin trace on this inner disk.

Writing \(f(x)=1/(x-a)-1/(x-w)\), the two-η determinant becomes
\[
 G=f(v)(-2w)-\frac{-a^2+w^2}{(v-w)^2}
 =\frac{t^2(-3a+2t+v)}{(v-a)(v-a+t)^2}.
\]
The representative first ordering is therefore
\[
 F(z,w)=SG=\frac{t^2(-3a+2t+v)}{(v-a)(t^2-(u-a)^2)}.
\]
In the same convention its reflected difference is
\[
 \boxed{F(z,w)-F(w,z)=\frac{4t^3}{(v-a)(t^2-(u-a)^2)}.}
\]
This supplies an explicitly nonzero vertical one-form proportional to du on an actual inner subcell tested against this level-one bra. It uses common stripped ghost, spin, map and R-sew factors; neither the outer coefficient above nor D351 SEAM can be multiplied by it as a normalized complete physical amplitude. The missing objects are the complete level-one inverse BPZ matrix and remaining marked section (and possible cancellation with adjacent cells).

On a separated shrinking collar |u-a|≥δ=√ε, fixed v-a>0, the absolute integrated coefficient is bounded by
\[
 \frac{4\epsilon^3}{v-a}\int_\delta^C\frac{dx}{x^2+\epsilon^2}
 \le \frac{4\epsilon^{5/2}}{v-a} .
\]
Thus no constant follows from this selected wall in the long-stub limit on its allowed domain. On compact patches the outer level-one scale adds one more exterior scaling factor. The vertical inner test is at h=0 and contains no stretched matter; the free outer pair supplies a common h-dependent two-point factor if continued as in §3, but an invariant first h slope requires the full source map, not differentiation of the arbitrary local scales. A massless zero alone cannot certify that slope.

## 5. Two internal faces on the cluster

**χλ branch.** The inner pure DD disk (χ NS, λ R, node R) has no moduli and no PCO. Both marks have ghost number one, so the complementary ordinary canonical R node has ghost number one. At L0=0 this is only c_1 e^-φ/2 S; γ₀ and c₀ each raise its ghost number. The ground three-point is the dimensionally reduced ten-dimensional SYM gamma tensor from the free spin OPE. That tensor is symmetric on the two Majorana–Weyl spin indices; with the two fermion coefficients the two cyclic contractions give the commutator [χ,λ]. It vanishes for the pure DD U(1), provided both labelled orders are summed before the ground projection. It does not vanish on either single ordered collar, nor in a nonabelian system.

The actual outgoing R state need not vanish at finite seam. In the symmetric coordinate ±t, choose a complex matter fermion weight f, a spin weight s with f·s=-1/2, and fuse to spin weight s+f. The ordered bosonic-spin-exponential factor after taking out the simple pole is
```
E(t)=e^{-3φ/2} S_{s+f}[1+t(-∂φ/2+i(f−s)·∂H)+O(t²)].
```
The divided ghost product c(t)c(-t)/(2t) is even and starts with -c∂c. With phases fixed by the abelian ground cancellation, the exchanged ordered sum is proportional to E(t)-E(-t) times this even factor. The first potentially nonzero level is one, and its indicated components are not killed by the ordinary ground commutator argument. Raising and propagating this full state requires the R seam map. For an alternate weight f·s=+1/2 the simple pole is absent, also leaving no ground contribution. This is a direct state-level obstruction to dropping the full branch based on its massless amplitude.

**Λλ branch.** The inner disk with one bulk Λ, λ and an NS node has one real angular modulus and one PCO. Its ordinary angular integral needs node ghost two. The L0=0 options are c∂c e^-φ ψ^M and scalar cη. The latter carries no SO(6) charge and cannot couple the same-chirality dotted internal weights: 4⊗4=6⊕10 contains no singlet. The regular physical transmission is thus the transverse translation dual of D351 WARD(1), nonzero. Its BPZ output at ghost one is c e^-φ ψ^a and is annihilated by b0 in the ordinary Siegel strip. An elementary face without b0 still has the nonzero translation projection, so this is not permission to erase the CAP primitive or the raw master-equation contribution. The alternative algebraic coefficient of c0Y would require the excluded scalar ghost-two test. The Λ-alone R packet separately has P0B=0 by D351 BUBBLE-REF; its nonzero level-three vertical correction is real and has to be matched.

## 6. What is and is not controlled

On a compact separated shape patch the factorized operator expansion in exterior scale q/α² converges near zero. After the complete **mixed ground pair** sum the outer NS connector has no zero-level horizontal/vertical contribution of the types above, so its positive-weight terms are suppressed in that expansion. At the χλ inner node the abelian ordered ground sum removes its ordinary massless residue; this assumes the ordering sum at fixed physical labels. At a Λλ node ordinary b0 kills the transmitted translation. These exclude specific constant strip residues. They do not bound a sum near the corners of the shape patch without common cuts and a uniform control of all oscillator terms, including higher levels on the mixed self-sew, or the physical exceptional integration outside the ordinary strip. In particular the elementary identity has no b0/L0 at its self-sewn edge. The finite seam interfaces and their other partition contributions are necessary. A choice of local outer maps in this corner cannot fix the global finite cap or external-source antifields. No inference of WARD(5), the linear-flux identity, or c_(1/2) follows from this note alone.

Run check_corner.py. It checks oscillator grading, inverse metric and distance identities, picture/ghost selection, and the first surviving odd Taylor coefficient in the χλ fusion. It is not a simulation of a full string field vertex.
