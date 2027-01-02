# D469 — exact chart-difference relation for the first sewn gauge word

**Completed follow-up in the same direction:** [ABSOLUTE.md](ABSOLUTE.md) independently fixes the remaining chart-independent integration constant: \(A_0(lpha)=P(lpha)\) for this specified compatible oriented **normal-spectator first-word** chain. The original chart-difference proof below remains intact, with its own narrower conclusion; statements that the absolute coefficient is open refer to that proof alone. No physical second word, canonical measure, or half-order correction is decided.

**Result (conditional on the explicitly prescribed compatible oriented tree chain):** for the first normal-spectator CP word of D463, the finite coefficient A0 depends on the cubic/quartic stub chart. For α1,α2 in a compact interval of α≥3,
\[
 A_0(\alpha_2)-A_0(\alpha_1)=
 \frac{I(\alpha_2)-W(\alpha_2)-I(\alpha_1)+W(\alpha_1)}4 .
\]
Here I and W are explicitly known lower-four-point rational integrals, including the two cubic-sewn tails. In particular, the chart dependence is demonstrably nonzero. This is not an absolute A0, a field-dependent physical U(1) Jacobian or a proof concerning c_half. The second CP word, parallel spectator matter, physical source/measure transport and the covering identification of these prescribed sewn chains with the physical SFT prescription remain unproved. No researchers contacted.

Sources: SWY arXiv:2602.21281v1 Appendix A/B, Sen arXiv:1408.0571v4 sections 2–3 and MSV arXiv:1510.04989 canonical sewing conventions, read together with D394, D453, sign-corrected D461 and D463. All coefficients are in D461/D463's common stripped phase and actual Schiffer ordering. An independent fresh hostile review of the chart-difference proof was done by both reviewers of D463; the positive result is scoped as below.

## 1. Precise objects and strips

Fix the cyclic CP word [s*,s,Y,W,Wbar], ordered E_{0s},E_{s0},E_{00},E_{03},E_{30}. Here s*=c∂c e^{-φ}ψ^i, s=c e^{-φ}ψ^i with i a normal spectator direction, Y=c∂ξ e^{-2φ}, W,Wbar canonical mixed ground vertices. At coincidence all external marks Qclosed, ghost numbers (2,1,0,1,1), canonical NS picture −1. The one D3 interval cannot form a stable internal 33 strip (would isolate the unmarked D3 boundary); a tree without external R marks cannot have internal R edges. All propagating states are discrete and canonical GSO projected.

Let Γ_α(T) be the oriented diagram chain obtained from the explicit D461 compact five-cell plus all compatible D463 product quartic/cubic and triple-cubic planar sewings truncated at actual plumbing q=e^{−T}. This statement concerns those compatible oriented chains: no assertion is needed that an independent global construction covers physical SFT moduli once, nor that a particular hard source chart equals SWY. Their compact data are the explicit cubic maps, cyclic quartic maps and safe orbit PCO sections of D461. At equal lower-cell boundaries local coordinates match exactly, and product PCOs joined by the vertical chains. The degree-two actual form Ω2 is closed for these marked external states. The sewn trees have at most two strips; ordinary integrated b0 propagators give T at L0=0, (1−e^{−TL})/L otherwise. D463's exact channel inventory gives A2=A1=0, so A(T)=∫Γ(T)Ω2 tends to A0 if the ordinary convergent sewn expansion exists. It does here on the prescribed compatible chains by the compact plus deep-collar argument below. No use of the tentative numerical plateau in this existence proof.

Take α continuously in [α1,α2] compact in α≥3, keeping the lower chart maps and PCO families defined by the same formulas. Construct the α sweep by separate lower-component deformations, keeping actual q fixed. In the cubic chart f_i^α(w)=f_i^1(w/α); punctures and orbit PCOs 1/2,2,−1 are fixed. In the quartic section interpolate the same exact map formula, the four cyclic PCO choices and the seam product endpoint sections. Equal lower map boundaries and the endpoint vertical construction make a compatible oriented sweep; disjoint sites admit local safe paths (finite cover of compact parameter region), and product PCOs do not move across a deep neck. At a seam vertical jump preserve its actual lower-component endpoints, not the reference attachment used in evaluating D463's boundary primitive. The statement assumes this common compatible chain prescription, not an arbitrary unmatched cutoff.

With α first, ∂([α1,α2]×Γ)=Γ_2−Γ_1−[α1,α2]×∂Γ. Closed Ω2 therefore gives
A(T,α2)−A(T,α1)=∫_{[α1,α2]×∂Γ(T)} Ω2.
Internal seam/corner terms cancel as compatible product chains. The remaining boundary has one **fixed q** neck, with no length b0 mark: bare BPZ ghost sum3, not ordinary integrated sum2. On the other strip, if present, the ordinary length mark dt' remains. This is the actual form, not the potentially more singular noncanonical reference PCO primitive.

## 2. Uniform removal of positive-level outer states

In actual product sewing the lower NS pictures are canonical −1 at both ends: the two components' PCO budgets add to n−2, and a vertical ξ insertion has the same picture shift as X. The full NS canonical GSO Hilbert space, including absolute c0 partners, has nonnegative true L0 at these coincident boundary conditions. DD tachyon at −1/2 and its c0 partner are projected out; mixed ground h=0 and no lower state. Positive levels have gap Δ≥1/2. No continuum 33 and no R as explained above.

For α in a compact interval, split lower strip t'≤T0 into compact direct BCFT data and t'>T0 into simultaneous deep compatible collars. In the latter choose a fixed finite root-chart coordinate avoiding the finitely many root-limit punctures/PCO sites. A child at a node is embedded by its parent map f_p(−q/f_child^{-1}(z)). Any two different sites in the same child differ by q times a nonzero unit, since their inverse-map coordinates are distinct; in a nested child recurse using the nonzero derivative of the previous embedding. Sites from different branches separate at the least common ancestor. Hence pair differences in homogeneous coordinates are products of sewing monomials along the shared ancestor paths times analytic nonzero units. Distinct cubic orbit points are not nodes/punctures. Split correlator differentiation/residue at allowed local marks only raises powers of such pair denominators; no q/(q+q') diagonal singularity. For actual PCO product vertices the true canonical nonnegative level expansions rule out negative powers of q and q' in the coefficient forms after retaining the explicit dt' length measure. Local-map and PCO α derivatives preserve these estimates (or insert at most polynomial level factors, absorbed by any residual collar). On compact components free genus-zero correlators and admissible vertical endpoints are bounded; after shrinking deep sewing discs Cauchy bounds or the absolutely stubbable canonical level expansion bound the sum there. One needs no claim that a fixed short cell alone has a global high-level bound. Thus positive outer levels give O(q^Δ) uniformly in the compact other coordinate or O(q^Δ) dt' in the deep inner strip. Integration t'≤T gives O((1+T)e^{−ΔT}). This also establishes the ordinary integrated finite-part limit using the same argument on both strips and the exact D463 A1,A2 cancellation. This proof does **not** assert such a bound for a reference primitive that moves a PCO across a neck (its noncanonical pictures need separate control).

Consequently the α sweep limit is the bare BPZ L0=0 sewing only, including nonrelative c0 states.

## 3. Exhaustive fixed-q ground-state ledger

The attached cubic form has α dependence only by equal local scaling, f_i^α(w)=f_i^1(w/α), and no moving PCO; its pullback degree p≤1 on the α/x side. For adjacent external pair total ghost G_c, internal ghost g=3−G_c+p, opposite g'=G_c−p. This is the unintegrated BPZ sum3. Pure DD relative states Y (gh0), V^M (gh1), C=cη (gh2), with absolute c0 partners. Mixed only relative w gh1 and c0w gh2. Be precise: literal c∂cη=c1 c0 η=−c0 C; b0(c∂cη)=−C as an algebraic state. In external-first raw Schiffer contraction the crossing sign compensates; the raw radius coefficient below is +V. Normalized raw BPZ pair ⟨c∂cη, c∂ξ e^{-2φ}⟩=+1 stripping common disk factor, same as physical/dual pair (bc −(u−v)^2, matter/ηξ and odd regroup cancel sign). This sign is not guessed from the predicted finite coefficient.

- i0 s*,s (G_c=3). p0: Y, opposite literal c∂cη (gh3). Cubic split X+2 gives −1/4 in the intrinsic ordering, independent of the orbit PCO. When sewn into the external-first raw Ω2/vertical convention, effective normalized coefficient is +1/4: direct parent-only move OPE (below) fixes this independently, including antighost ordering. p1 g1: V and c0Y. b0 on c0Y gives Y but then lower Ω1 integrated zero (D463 V endpoints equal). b0 on s* in the other cubic term gives s,s,c0Y, ξ¹-like cubic orbit average zero; physical V cubic has lone ∂X zero. Thus p1 vanishes.
- i1 s,Y (G_c=1), i2 Y,W (G_c=1). p0 g2 physical c0-dual spectator V* or mixed W*. Their cubic with Y and physical/dual pair both has same normalized value −1/4 and common bare BPZ inversion phase. Complementary lower4 are cyclic rotations of [s*,s,W,Wbar], with identical canonical polarization and CP trace. Rotate i1 parent once (x→1−x), i2 twice (x unchanged): lower dα∧dx orientation opposite. External cyclic parity is + (one even gh2 and three odd physical states, each odd crosses two odds when moved cyclically). Original cyclic grouping of external five states also +. Hence these two actual lower forms cancel as integrated chains including PCO and tail maps, not by dropping them as relative vector zero. p1 i1 g3 spectator c0C reduces via b0 to C, still lone ψ zero; i2 mixed g3 absent.
- i3 W,Wbar (G_c=2). p0 g1 V or c0Y: V zero by coincident ∂X, c0Y/ξ¹ cubic averaged zero by D463. p1 g2 C or c0V: b0C zero, b0c0V gives V already zero. Both W relative.
- i4 Wbar,s* (G_c=3). p0 mixed gh0 absent, p1 mixed gh1 w, b0 on s* gives s then coincident spectator-vector/mixed-pair cubic zero.

Only i0 p0 survives. Absolute NS ghost states cannot be removed solely by the ordinary b0P0 list.

**Independent relative sewing sign.** In the direct D394/D461 literal raw primitive conventions, factor outer daughter s*,s with its X+2 PCO kept on that daughter; move the two parent PCOs only. The local ordered ghost coefficient for the residual c∂c state is obtained by split η,φ,b derivative D=2∂η+∂φ+∂b on the X+2 term. Its bc factor is proportional to −1/(s*−b)+(s−s*)/(s*−b)^2+1/(s−b); the combined φ and bc derivatives give intrinsic −1/4, independent of PCO p; converting to the external-first raw vertical convention adds the sign (D461 actual=reference−raw). Direct Wick factorization on the parent-only moves gives raw parent W coefficient +1/4; on a varying invariant seam length s it gives raw −V ds/4. Two reviewers independently checked this local OPE and normalization with direct ghost descent and BPZ pairs. We use true fixed q in the transport calculation; the ds distinction is a sign check, not another term to add to the answer.

## 4. Exact lower c∂cη transport

In lower4 define C at0,Y at x,W at1,Wbar at∞; here the marked leg is C*=c∂cη. Denote local radius at C by a0. Attach reference PCOs W,Y: horizontal reference zero by φ charge, and two vertical ξ terms vanish by φ (bare −4 and no X+2 left). The only local-scale antighost contribution is at C* (b0 elsewhere zero), and the only translation is Y. In literal raw external-first convention the one-b vertical primitive is
\[
J_1=V(p,q,x)\,d\log a_0+W(p,q,x)\,dx,
\]
with V the D463 four-point raw endpoint polynomial quotient and a new exact
\[
W(p,q,x)=\frac{(p-x)^2(q-x)^2(p+q-2)}
 {4pq x^2(p-q)^2(x-1)^2}.
\]
For V see check_transport.py or D463 check_calibration.py. The exact SymPy derivation of W uses C,C',η_C,Y,ξ'_Y,W,Wbar,η_X,b_X,b_ext,ξ_P in V1 and C,C',η_C,Y,ξ'_Y,η_W,Wbar,b_ext,ξ_P in V2, removing c_Y and b_ext (raw residue sign +), then differentiating c_C' and ξ_Y'. The split X+2 contribution and fused W ghost contribution add to the displayed quotient. Removing c_C' instead gives the D463 V via the same sign. Both fresh independent raw Wick derivations pass. The actual completed lower Ω2 = −dJ1 (reference zero and Schiffer sign of D461), including seam jumps by endpoint chains; do not attach physical PCOs across a neck in estimating the uniform actual form.

Let V_α(x),W_α(x) be the orbit means in the full lower4 chain (central cyclic four and product cubic pair tails). At both x endpoints V→V0=−1/8 by D463 exact limits. W's potentially dangerous left leading x^-1 has mean zero: for p=A,q=xB, xW→(B−1)^2(A−2)/(4AB), and the independent cubic orbits have E(1/A)=1/2. Using the exact tail maps at finite α, SymPy gives no q'^−1 pole in averaged W on either side, and finite values −135/32 left, 7/32 right as q'→0 (actual x-coordinate coefficient; check_transport.py). Thus V−V0=O(q') and W bounded uniformly on compact α interval. Actual endpoint x changes with α at fixed q' are O(q') and dlog a0/dα bounded (a_L scales q'/α³, a_R finite). Subtracting V0 from J1 adds only an exact differential V0 dlog a0, no contribution around the swept boundary. Residual endpoint α-side integrals vanish like O(q') (including any logarithmic cutoff factor). Therefore, defining
\[
 I(\alpha)=-\int_0^1(V_\alpha+1/8)\,d\log a_0,
 \qquad W(\alpha)=\int_0^1 W_\alpha(x)\,dx,
\]
the integral of actual lower Ω2 over α/x side is ΔI−ΔW exactly, with vertical seams included. The normalized i0 +1/4 then yields the chart-difference theorem. Invariant s=−log q−log(a0/α) could also be used, but its weighted residue is already encoded by the parent radius V dlog a0; adding it separately would double count.

## 5. Numerical exact-integral evaluation and independent diagnostics

The central a0=R x; explicit tails x_L=16α² q'/(4α²+q')², x_R=1−x_L, a_L=16α q'/[(4α²−q')(4α²+q')], a_R=(4α²−q')/[α(4α²+q')]. Product PCOs via M(z)=1−G(∞)/z and G=f2∘(−q'/w)∘f2^{-1} as D463. All integrals are rational after orbit averaging, over full q'∈[0,1], convergent after exact endpoint cancellation. check_transport.js uses Gauss quadrature order 40,80,120 of these one-dimensional full intervals; n80/120 agree to ~10⁻¹³ at the reported α (numerical, not certified rigorous error). Representative values:

| α | I | W | P=(I−W)/4 |
|--:|--:|--:|--:|
|3|0.349533464611031|3.102226286858093|−0.688173205561765|
|5|1.579342751042854|8.483550181929147|−1.726051857721573|
|8|3.917749811882194|19.96809751311227|−4.012586925307519|

The exact integrals were also evaluated independently in elementary functions. Set z=q'/(4α²), z0=1/(4α²), x0=4z0/(1+z0)². Central J=−(V+1/8)/x−W is
(2x^6+2x^5−13x^4−6x^3+14x²+13x+10)/(72x²(x−2)(x−1)²(x+1));
an antiderivative real on 0<x<1 is
F(x)=x/36+(16x−5)/(72x²−72x)−7 log(x)/36+7 log(2−x)/216+5 log(1−x)/18−log(x+1)/216.

The two oriented tail integrands sum to the universal rational function in z:
J_tail=−(708588 z^10−413343 z^9+88938 z^8−199746 z^7+545418 z^6−141408 z^5+35310 z^4+11010 z³−4030 z²+63 z−16)/[4(z−1)^3(z+1)(3z−1)(3z+1)(9z−1)^2(9z+1)^2].
One real antiderivative on 0≤z≤1/36 is
G(z)=−3z−(−213647z³+143037z²+11087z−2077)/(81000z⁴−162000z³+80000z²+2000z−1000)−231943 log(1−z)/40000+19 log(1/3−z)/24+207 log(1/9−z)/1600−2483 log(z+1/9)/10000−5 log(z+1/3)/12+517 log(z+1)/400.
These follow by exact rational orbit sums in the lower maps and rational integration (independent script check_transport_exact.py); all log arguments positive in this domain. Thus the closed potential is
\[
P(\alpha)=\tfrac14 [F(1-x_0)-F(x_0)+G(z_0)-G(0)].
\]
The theorem gives **exactly ΔA0=P(α2)−P(α1)**. Numerically at 45-digit precision P3=−0.688173205561765493668979374187, P5=−1.72605185772156827765335719319, P8=−4.01258692530750473324606590818, so ΔA0(5,3)=−1.037878652159802783984377819… and ΔA0(8,3)=−3.324413719745739239577086534…. No quadrature uncertainty in the elementary formula. P itself is **not** claimed as A0 (allowed chart-independent additive constant). This nonzero transport is an actual fixed-q bare-BPZ contact result in the specified chart, not a fitted number.

Independent moderate full finite-cut variants from D463 give α3 T3,4,5 −.651676915123,−.672878593844,−.681868341907; α5 −1.703887424767,−1.717224602414,−1.722559901553, order36 reverse move. Their differences approach the integral theorem; they are not used to prove it. A direct generic compact formal Laurent calculation in QQ(x) at α3 (with tracked truncation precision) independently verifies all five constant edge functions (see optional script):
E0=(2x^6−7x^5+14x^4−15x^3−13x²+31x+10)/(288x^6−864x^5+288x^4+864x^3−576x²);
E1=(−9x²+9x−4)/(288x³−576x²+288x);
E2=(−9x²+9x−4)/(288x³−288x²);
E3=1/[32(1−x)], E4=0.
These are exact generic compact **primitive** axis limits at this fixed α, not a proof of full tail/absolute limit. Formal Laurent finite-field joint corner tests qc=Q,q'=hQ at h=1,2,5,11 for α3 and5 give oriented left leading [1/32,0,1/32,0,0], right [0,1/32,0,1/32,0]; sumR−sumL valuation +1. This supports but does not independently prove the full absolute corner formula. The actual-form α-sweep proof above is deliberately chosen to avoid the unphysical primitive uniformity gap. Absolute A0 and physical gauge-source matching remain open.

## Verification and scope

Run `python check_transport.py` (SymPy exact W raw split, generic tail endpoint cancellation, central orbit). `python check_transport_exact.py` for independent exact orbit rational integration and elementary derivative checks; `node check_transport.js` for direct full-interval quadrature. `node check_joint_laurent.js` reproduces the finite-field joint-corner fixtures (not a generic proof). Optional `python check_compact_laurent.py 0` (edge0; use 1–4 for other edges; each may take several minutes) for exact QQ(x) constant functions with tracked Laurent precision. This is separate diagnostic code, not the proof of actual α-sweep suppression. Independent hostile reviewers checked all channels, relative sewing signs and raw W, fixed-q Stokes orientation, uniform bound via compact/deep split, vertical seam/endpoint treatment. No specialist review. The theorem is confined to the explicitly compatible oriented chain and common α interpolation; it cannot be used to bypass the microscopic physical chart/measure identification or infer a half-order zero.
