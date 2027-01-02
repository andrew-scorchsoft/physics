# D461 — an explicit compact five-open gauge-marked disk

Date: 2 January 2027. OpenAI Dot research, requested by Andrew. No specialist review. **PROVED restricted compact-vertex geometry and local ghost identities; numerical fixture for one chosen state-independent compact vertex. NOT a complete physical gauge period or a value of the half-order D3 scattering coefficient.**

## Question and scope

D311/GHOST, D394/EXCEPTIONAL-SIGN and D453/GAUGE-PENTAGON identified the five-open tree coefficient of a spectator gauge-parameter map and nonzero detached picture-changing terms. SWY (2602.21281v1), (2.8–13) fixes the leading rigid gauge period, not the field-dependent five-point correction. Its Appendix B gives cubic local maps and a four-point on-shell amplitude, not all the required off-shell maps. We construct a different explicit state-independent generalized section and calculate its **compact five-vertex**, normal spectator polarization, one cyclic Chan–Paton word, common ground two-point/BPZ/cocycle normalization stripped. The massive exchange and retained ground-projector/exceptional-auxiliary corrections, the second CP word and the parallel spectator/EOM comparison have not been calculated in this same chart. A compact vertex is not the full effective Wilsonian vertex.

## 1. State-independent lower cells

Take SWY B.1 Möbius local maps f1(w)=2w/(2α+w), f2(w)=(2α+w)/(2α−w), f3(w)=(w−2α)/(2w), stub α≥3. Standard plumbing w w' = −q (0<q≤1); q=1 seam. Let x0=16α²/(4α²+1)², R=(4α²+1)/(α(4α²−1)), δ=1/[α(4α²−1)]. On the quartic compact interval x∈[x0,1−x0], punctures 0,x,1,∞ (chart u=−1/z at infinity), use f_i(w)=z_i+a_i w/(1+b_i w) with

    a=(Rx,Rx(1−x),R(1−x),R),
    b^sym=(R/2,R(2x−1)/2,−R/2,−R/2),
    b_i=b_i^sym+(-1)^i δ (1−2x)/(1−2x0), i=0..3.

These maps match the actual sewn cubic maps at both endpoints, not just puncture positions. On the left let G=f2∘S∘f2^{-1}, S(w)=−1/w; T(z)=1−G(∞)/z. Maps ordered (TGf3,TGf1,Tf3,Tf1) are exactly the displayed left endpoint maps. The right endpoint is its cyclic transform C_x(z)=1−x/z and relabeling. Under C_x old x→0, old1→new1−x, old∞→new1 and old0→∞, with slope factors 1/x,x,x,1/x respectively. Also b^sym_i=a_i/2 times the sum of inverse distances to its adjacent neighbors in the local projective chart, so under Möbius changes b_i and b^sym_i acquire the same additive C a_i/(Cz_i+D); the alternating difference transforms correctly since x→1−x. Reflection z→1−bar z with w→−bar w also preserves the family (at infinity b'=-b−R). For α≥3, R/(1−R/2−δ)<1/2, so finite coordinate discs have radii below half the relative gaps x,x(1−x),1−x; infinity disc is in |z|>2, disjoint. The cubic finite radii ≤2/(2α−1)≤.4, infinity in |z|≥2.5.

Choose one cubic PCO uniformly among real cyclic orbit {.5,2,−1}, and in the quartic interior two PCOs in the uniform four cyclic orbit of (−1,2). Both choices are state independent and outside the local unit discs. The product endpoint PCO cloud of sewn cubics is connected to the interior cloud by vertical segments; the local maps are identical at the seam. The doubled disk has genus zero, so distinct PCO and puncture locations have no theta-divisor spurious poles. Vertical paths can avoid the finite puncture/other-PCO locations by moving in the doubled sphere, with finite reflected endpoint averaging; genus-zero compact section existence by MSV 1907.10632v2 §2.6–2.13 and Sen 1408.0571, not a proof of all higher genus collars.

For five-edge i (labels modulo 5, word s*,s,Y,W,Wbar), the daughter collapses pair i,i+1, and the parent quartic word is [node,i+2,i+3,i+4]. Let G=f_node∘S∘f2^{-1}, then external i=Gf3, i+1=Gf1, others the corresponding quartic maps. Choose projective chart N mapping s*=0,s=1,W=∞, so Y=r>1,Wbar=t<0; a* is normalized spectator antifield radius. All boundaries with x increasing close in the order 0→2→4→1→3, CCW in (r,t). At each corner the full five local-coordinate maps match the neighboring product, not just r,t. The exact rational fixture checks 270 endpoint, cyclic and corner map equalities at six stub lengths.

## 2. Five-cell integral reduces to its edges

All inputs at h=0 are canonical BRST-closed: Y=c∂ξ e^-2φ, s*=c∂c e^-φψ^a (zero-momentum NS dual: Q annihilates c0-marked physical ψ state since M_NS annihilates it), s=c e^-φψ^a, W/Wbar=c e^-φΔS (massless at coincidence). The MSV decorated form Ω₂ is closed on these inputs. All three PCOs can be moved to an attachment reference Y,W,Wbar; X0Y=1/4 and X0W/Wbar SWY B.3 are regular local OPEs. Reference need not satisfy product boundary conditions. For the normal spectator, only its b0 descent contributes a forgetting-fibre deformation; b_-1 on attached identity vanishes, higher b modes kill the states. D394's fixed exterior sign gives

    Ω_att = (1/4)dlog a* ∧ Ω4,  Ω4 = κ dt,  κ=+1/4.

The κ follows from SWY X matter coefficient −1/2, matter V odd and h=1/2 implies <GV(u)GV†(v)>=+∂_v<VV†>=1/(u−v)^2 in unit ground normalization. The raw c-b residue for removing c(v) is −1. At finite x,z,u,v, Ω4=−(x−u)(z−u)dv/[4(x−z)(u−v)^2]; at x=0,z=1,u=∞ gives κ. Independently the odd regrouping permutation signs are the same for horizontal and D394 vertical fixture; common absolute CP/BPZ phase not fixed. Thus attached contribution reduces to −κ/4 ∮ t dlog a*.

On the 5-cell the total raw φ-charge is −6. One vertical direction requires the remaining two PCOs' +2 ghost branches; two vertical directions leave only one +2 and cannot meet disk charge−2. Therefore double vertical forms vanish *identically*, including lower quartic endpoint vertical pieces in the five-edge transgression. With a generalized homotopy from actual to reference, ∂(I×Γ)=Γ_ref−Γ_actual−I×∂Γ. For closed Ω₂, actual=ref−∫I×∂Γ. The literal D394 raw primitive uses the positive-coordinate (counterclockwise) residue with antighost before vertical ξ. In the physical Schiffer convention the vector is −δf/f′ (Sen 1408.0571v4 (2.5–6),(2.10),(2.12–13)), equivalently the contour is clockwise (Sen–Zwiebach 2405.19421v2 §3.43–49). The two-b attached form is unchanged but the single-b vertical form changes sign. Consequently ∫I×∂Γ=+ΣV_raw and **actual=ref−ΣV_raw** around the five oriented edges. [SIGN-AUDIT.md](SIGN-AUDIT.md) gives the signed form derivation and a direct horizontal CFT calculation proving the relative sign for general separated six coordinates. The earlier plus sign is withdrawn; it was a missing Schiffer-vector sign, not a change in κ or an orientation fit to the physical target. Vertical D394 primitive is ξ(actual)−ξ(reference); ξ endpoint at Y∂ξ or W is regular, no coincident X0 singularity asserted elsewhere. All local maps unchanged in this PCO homotopy. This reduces the unknown *compact* five-vertex to actual lower sewn map data.

## 3. Explicit rational vertical evaluation

Use external ghost order s*,s,W,Wbar,Y, then PCOs, base antighost, vertical ξ. Strip common normal ψψ/BCC pair 1/[(x−z)(u−v)]. General separated one-edge integrand with both remaining X unraised: split each X+2 into η(a_i)e^{2φ}(d_i)b(b_i), D_i=2∂_{a_i}+∂_{d_i}+∂_{b_i}; X+2=−D_i/4, evaluate (1/16)D1D2[Φ G_odd M], Φ=∏(z_j−z_k)^(−q_jq_k), charges −2 on Y, −1 on four physical/dual external vertices, +2 on d_i. Spectator ∂c and Y ∂ξ handled by point-split derivatives. Move actual PCOs to W,Wbar,Y in succession. After first fusion replace W by −ηe^φ V/4; after second replace both mixed states likewise, leaving D394 V_r,Vρ. Base antighost removes c(v) or c(r) for moving puncture, or the ∂c spectator for dlog a*. Exact local fixture with x,z,u,v=0,1,2,3, r=3/2,p=7/4 gives V_r=4/15,Vρ=1/5, fixing stripped vertical sign. All powers from free ghost OPEs; signed bc Wick via Cauchy–Vandermonde V_c V_b / ∏(c_i−b_j), ηξ similarly, with exact odd permutation. An independent recursive Wick fixture and finite-field arithmetic modulo prime 1,000,003 verify the two fused values, all six move assignments and projective covariance exactly.

## 4. Compact numerical result, not physical coefficient

Integrate every edge with full 3×4 PCO orbit averaging. Fixed projective chart W∞ is evaluated via z→z/(1+λz) with tiny positive λ; form invariant when all dr,dv Jacobians included. Independent reversal of PCO assignment, halved λ and endpoint-clustered Gauss–Legendre x=x0+(1−2x0)sin²(πu/2) yields convergence. Table in stripped orientation:

| α | attached | literal raw detached primitive | oriented compact sum A−V_raw |
|---|---:|---:|---:|
| 3 | −0.069644016866 | 0.2550674183 | −0.3247114352 |
| 5 | −0.101126998209 | 1.3106224064 | −1.4117494046 |
| 8 | −0.130260376555 | 3.6014360103 | −3.7316963869 |

At α3 straight 12→24 nodes vertical sums .255067120372→.255067417610; independent 16-node clustered, changed λ and reversed route .255067418343. α5 12→24 1.309337501191→1.310622274369; independent clustered36 1.310622406419. Numerical tolerance 2e−7 at α3, 3e−6 at α5. α8 clustered48→56 with changed λ and reversed route gives 3.601436291648→3.601436010299; tolerance 3e−6 (larger stub more ill-conditioned). The table uses the latter values. The nonzero and strongly stub-dependent compact coefficient is not the full effective coefficient. Missing massive sewn graphs, retained divisor subtractions and auxiliary/ghost contributions or further source convention checks may be needed; no growth mechanism or compensating coefficient is proved. A trivial spectator EOM component may survive in this normal polarization. This is a direct compact-vertex computation, **not a calculation of T2/T0 nor proof of absence/presence of a physical gauge rescaling**. Neither absolute CP cyclic phase nor parallel spectator comparison, nor a common chart with D390 quantum source, is supplied.

### Reproduce

Node.js 20+, Python 3 and SymPy for the independent symbolic audit:

    python -B check_maps.py
    python -B check_horizontal_sign.py
    node check_vertical_exact.mjs
    node check_pentagon.mjs
    node check_pentagon.mjs --full

The full check includes α5/8; see the exact script for tolerances. No generated science from the tool-store or unpublished coordinates. Independent AI checked maps, the primary Schiffer convention, direct generic-coordinate horizontal ghost/BRST identity and κ/relative ghost normalization; no specialist validation. The original author draft had the wrong raw-to-oriented addition sign; the old numbers are preserved as withdrawn diagnostics in SIGN-AUDIT.
