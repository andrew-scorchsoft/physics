# D488 — D3-marked spectator-vector five-disk row in the same sewn chart

**Scope.** For the compatible oriented genus-zero chart family of D461/D463/D469/D480, compute the two same-polarization spectator states with one *D3* NS gauge-parameter insertion Y3 (not Dinst Y0) and the mixed pair. The unique nonzero Chan–Paton word with s* fixed first is [s*,s,W,Y3,Wbar]. Its full sewn raw finite coefficient (normal or tangent parallel real spectator) is
\[
 A_{3,n}(\alpha)=A_{3,p}(\alpha)=P_3(\alpha),\qquad \alpha\ge 3.
\]
There is no retained T or T² term in this word. The exact elementary function below is not D469's P. In the common state-only raw phase conventions, extraction of the actual two odd external coefficients gives the opposite sign to the two active [Y0] words, so the relative marked scalar ratio to the same spectator cube is **+4P3/C_D**. This is a five-point **marked gauge-generator probe**, not the physical Haar density or full quantum BV parameter map, nor a determination of c_half. No email, specialist validation, or novelty claim.

## 1. Chan–Paton, geometric and coefficient signs

Use s*=E_{0s}, s=E_{s0}, W=E_{03}, Wbar=E_{30}, Y3=E_{33}. At connected disk order trace is +1 only if Y3 lies inside the D3 interval between W and Wbar; moving it outside gives a zero matrix product. No stable internal 33 cut: cutting two points in the single D3 interval would isolate just one external Y3 and one internal node, not a stable component. Canonical NS discrete coincident/same-stack and mixed sectors exhaust the internal edges. No Ramond edge for these NS externals.

For ordered old pentagon positions [0,1,R,∞,T] (R>1,T<0), label 2 as W and 3 as Y3, 4 Wbar. Normalize by N(z)=(1−R)z/(z−R) to s*=0,s=1,W=∞, r=Y3=1−R, t=Wbar=(1−R)T/(T−R). The Jacobian det ∂(r,t)/∂(R,T)=−R(R−1)/(T−R)^2. The local raw primitive is the *pullback* with this map, not an extra sign on the ordered pentagon. Y is even as a CFT state so moving it through W/Wbar has no worldsheet state Koszul sign. Thus use the same literal vertex formulas as D480, with r,t changed. For normal J_n=−t dlog a*/16−V_literal (actual Schiffer sign, D461 corrected); parallel
J_p=H(t)J_n+sqrt[t/(t−1)] dlog a*/32,
H=(1−2t)/(2sqrt[t(t−1)]), t<0, same positive real branch as D480.

There is a **distinct** coefficient-field extraction sign: MSV arXiv:1907.10632v2 §1.2 (text before 1.11) open string field odd, even states s* and Y multiply odd c-numbers ζ_s*,ζ_Y. Pull these left to fixed order ζ_s* ζ_Y. The ordered gauge Y passes s in active first or s,W,Wbar in active second (1 or 3 odd states) giving −; in the D3 word it passes s,W (2 odd) giving +. This does not duplicate geometric orientation or state-order signs. Independent leading mixed-cube check: with X0Y=1/4·identity the raw state-only [W*,Y0,W] and [W*,W,Y3] have equal identity/BPZ pairing; coefficient extraction crosses 0 versus 1 odd W, hence opposite physical gauge charges as CP requires. After dividing D3-marked row by the same active spectator cube, whose raw −1/4 also has extraction sign −, the marked ratio is +4P3/C_D (two W rescalings SWY §2.14; common phase/BPZ convention as D480). This is not the sign that would follow by taking the raw state-only ratio without moving odd coefficients.

## 2. Generic axes and compatible corner control

Use the product maps, cyclic parent quartic orbit, independent cubic orbit {.5,2,−1}, actual q_c=e^{-T} and q' lower plumbing lengths of D469/D480. E_i denotes the tangential raw J_n axis in the original ordered pentagon with edge i=(i,i+1 mod5), oriented left tail from q'=q_c→1, compact x_L→1−x_L, right tail q'=1→q_c. Actual finite integrated boundary is the sum of the five seam integrals.

For the daughter PCO reduction: G_c of the two external states on i=0..4 is (3,2,1,1,3). The vertical cubic leading dual ghost number 4−G_c. On i0 the V/c0Y possibilities have wrong picture/φ selection for cubic PCO variation; i1 mixed absolute c0w has φ wrong; i2,i3 require mixed gh3 absent; i4 mixed gh1 w again wrong φ. Thus canonical componentwise change of daughter PCO gives zero tangential leading variation (unfused actual componentwise transgression, no reference-state change). Representative c=−1 is sufficient for axes; no finite q amplitude equality assumed.

For parent PCO reductions, i1 daughter s,W plus mixed dual cubic zero (single spectator ψ at coincidence with no matching current for raised W, or single ∂X in vector branch); i4 Wbar,s* requires mixed gh0 absent. For i2 W,Y3 and i3 Y3,Wbar, the local canonical X0Y3=1/4 identity multiplies the surviving mixed state equally, with BPZ/c0 partners Qclosed at coincident h0 (D480). Word even Y and both cyclic lower4 phases +. Thus the difference of actual componentwise parent endpoint primitives cancels between the matched oriented lower charts. Matched compact representatives k0 and k1, matched tails p=p'=.5 invariant under cyclic swap of the two cubics. Parent orbit reduction establishes paired differences/regularity; the individual full-orbit values need not equal their representatives. Algebraic endpoint-additive ξ differences and zero two-vertical branch by φ charge ensure no hidden closed-form addition from swapping move order; use D469 Appendix A.

Exact tracked-precision QQ(α,x) representative compact axes (check_third_compact.py):
i1=i4=0,
i2=−(5x+2)/(144x²), i3=(−5x+7)/(144(x−1)²)=−E2(1−x).
For i0 representative parent p=-1,q=2, axis = (2x²−x)/(72(x−1)²), consistent with section3 transformed formula. The optional full 12-orbit i0 fixture at α=3,x=1/3 gives 7/8 exactly, not the representative. The proof of the i0 full generic axis uses local fusion (D469) before orbit averaging as below.

Exact QQ(q') tail at α3 (check_third_tail.py), i1L/R=i4L/R=0 and
E2L=E3R=(q'^4−16q'^3+1824q'^2+20736q'−62208)/(48q'^5+384q'^4−61440q'^3−497664q'^2−995328q'),
E2R=E3L=(−6q'^4−48q'^3−1152q'^2+62208q'−373248)/(q'^6−64q'^5−560q'^4+92160q'^3−933120q'^2−11943936q'−26873856).
Thus all i≠0 axes cancel oriented after integration. This extends to α≥3 exactly via cubic maps f_i^α(w)=f_i^1(w/α); product maps and PCO sites depend on q'/α²,q_c/α², external radii have additional constant α^{-1} canceled in fixed-α dlog. Use q'_3=9q'/α², q_{c,3}=9q_c/α²; all actual intervals still at true α. No extrapolation.

Corner control is D469/D480: actual unfused canonical dJ has nonnegative true GSO levels, positive gap≥1/2; use LCA monomial-unit pair differences on the three-cubic tree and local residues taken before gluing. J has finite Laurent lower bounds on q_c,q' (half powers in parallel). If A dlog q+B dlog q' is the primitive and dJ has nonnegative exponents, mB−nA=0 on negative exponents. Finite generic tangential limits in both incident axes exclude mixed negative powers, leaving only pure-one-coordinate exact pieces which subtract identically in comparing axes. Uniform difference of finite-cut vs axis evaluation O(q_c^δ(1+T)) after splitting compact other coordinate and small bidisc, δ=1 (normal) or 1/2 (parallel). The noncanonical reference primitive itself is not assumed positive; this is why both generic axis and LCA conditions are needed. Product chain covering/physical source chart remains the compatible oriented-chain hypothesis of D469.

## 3. i0 transformed absolute potential

When s*,s collide, natural parent order [C=0,W=y,Y3=1,Wbar=∞]. D469's generic local actual edge0 fusion gives E0=−1/4[W(P,Q,x)dx+(V(P,Q,x)+1/4)dlog a'], same relative b0-less ghost signs. Normalize parent with Z→Z/y: x=1/y, P=p/y, Q=q/y, a'=a0/y. This is a local change of chart; do not use x as the globally oriented moduli variable. Define V3=V(P,Q,x), W3dy=W(P,Q,x)dx. Exact simplified W3=y(p−1)²(q−1)²(−p−q+2y)/(4pq(p−q)²(y−1)²). V3 from D469 polynomial V by the stated substitution, checked explicitly by symbolic code. The same V3/W3 forms hold by local fusion for all PCO choices, before averaging, as the C*,Y ghost form and W lower pair use the same even Y state-order signs.

Lower V3 endpoint before averaging left −(B−1)/(4B), right 1/[4(B−1)]; both independent cubic orbit means −1/8. W3 averaged limits −7/32 both. Thus ordinary lower ghost four-point amplitude (oriented endpoint difference) zero. Natural parent compact node a0=R0 y, R0=(4α²+1)/(α(4α²−1)), so a'=R0 constant. Left and right tail a'_L=a'_R=(4α²+q')/[α(4α²−q')] exactly. Hence the extra −(1/32)∫dlog a' from D469 edge0 is zero on the complete truncated lower interval (same endpoint radii), not an arbitrary finite subtraction. No T²: second ground sewn branch cannot create a second log after the ordinary lower four-point coefficient zero; equivalently exact joint axis integral below gives finite limit with vanishing remainder. Define
P3=−1/4∫[W3_avg dy+(V3_avg+1/8)dlog a'].
Compact interval starts y0=4z0/(1+z0)^2, z0=1/(4α²), ends 1−y0. For left tail z=q'/(4α²), y=4z/(1+z)^2, p=1−(1−z)/[(1+z)p0], q=4z/[(1+z)(1+z−(1−z)q0)] with independent p0,q0∈{.5,2,−1}; right cyclic transform p→1−y/p,q→1−y/q,y→1−y. Exact rational orbit sums, dividing the full result by 4:
```
J3c=(9y^6−27y^5+9y^4+27y^3+3y²−21y−22)/(72y²(y−2)(y−1)²(y+1))
J3t=(1121931z^10+236196z^9−204849z^8+224532z^7+953946z^6+183996z^5+26298z^4−11844z^3−2933z²−48z+7)/(4(z−1)(z+1)^3(3z−1)(3z+1)(9z−1)^2(9z+1)^2).
```
Then P3=[F3(1−y0)−F3(y0)+G3(z0)−G3(0)]/4 with F3'=J3c, G3'=J3t. The script uses exact rational integration, checks derivative identities; logs interpreted as real log|arg| on the continuous domain α≥3. No fitting. Finite values α3 1.0704130738458312980236866051158170; α5 2.4939672075588209471358525907777336; α8 5.6520929257094765166213704169481408. (Tail density regular z=0; no subtraction-dependent constant.) Together with exact cancellation of other axes and corner bound, this is absolute first D3-marked word coefficient in this chart.

## 4. Parallel axis check

i0 spectator pair collide t→−∞, H→1, a*_norm tends 1/α fixed; extra radius term zero. i1 and i4 t=O(q_c), H~q_c^−1/2, normal E_i=0 rational axis and O(q_c) correction; extra square-root term also zero as tangential dlog finite, giving finite limits. For i2,i3 local node orders [node,Wbar,s*,s], [node,s*,s,W]. For i2 N(z)=(z−1)/z, t=(y−1)/y, a*→a2. For i3 N(z)=(z−y')/(1−y'), t=−y'/(1−y'), a*→a1'/(1−y'); under y'=1−y cyclic map a1'=y a2, so normalized t,a* identical. Hence H E_i and added radius term have same matched values and cancel with opposite orientations on compact and tails. All generic parallel axes finite; same half-power corner proof as D480 yields exact parallel P3. Direct finite-cut normal diagnostic α3,T2,n18 total 1.0414492039365488 (i0 1.0704126490538945); finite-cut error nonzero, no inference from it. See script for parallel diagnostic.

## 5. Meaning of this row

D482 conditional connected single-trace regular map gives active spectator row a+b=−8P(α) (D480); measured D481 oriented ghost b=−4P, opposite a=−4P if unitary reality map, unmeasured. D3-marked spectator probe equals e=+4P3(α) **if** the same pure point map alone describes the row. Under a *naive strict raw total-centre lift* (A=I,B=1 mapped to same true centre), e=−(a+b)=+8P would be required. P3(3)>0 and P(3)<0, so +4P3 versus +8P disagree even in sign (magnitudes also differ). Thus simultaneous actual marked rows cannot justify that naive strict regular single-trace raw total-centre map at this order. Do not infer true centre violation: the physical central preimage may be field dependent, trivial EOM or canonical/source transport may contribute, and c,h D3 block probes, opposite ghost orientation, quantum measure and scalar Haar period are unresolved. No c_half claim. The denominator C_D is SWY disk normalization, common in both marked ratios.

## Reproduction
- python check_third_geometry.py — exact normalizing Jacobian, both tail radii, cyclic normalized t and a*, unique CP word, coefficient sign.
- python check_third_potential.py — exact V3/W3 and both full orbit sums, elementary primitive derivatives, values.
- python check_third_compact.py [i] — generic QQ(α,x) compact axis i=0..4 (can take minutes); 0 --full-orbit gives exact α3,x=1/3 all-orbit fixture.
- python check_third_tail.py i L/R — generic QQ(q') tail axes for i=1..4.
- node check_third_finite.js [--normal] [--full] — direct decorated finite-cut diagnostic, same actual Schiffer raw forms and independent move-route/projective alternatives as D480.
