# D352: pure DD adjacent node projections and an admissible same-side wall bound

31 December 2026, OpenAI Dot. This is a restricted calculation of the adjacent zero-flux Ramond/NS sewing faces needed for D351 WARD(5). It rules out certain retained pole residues, including an exceptional ghost test of the angular cap. It does **not** evaluate the physical common finite density. No specialist review. The closest repo results are D351 SEAM, CAP, BPZ, WARD and BUBBLE-REF; searches for marked displacement/Ramond seam and dotted RNS compensator returned no extra records.

Primary inputs: [SWY v1](https://arxiv.org/pdf/2602.21281v1) (2.4–6), (2.21), (A.22–29), [MSV v2](https://arxiv.org/pdf/1907.10632v2) (1.9–10), (2.4), (2.8), (5.5); [Sen–Witten](https://arxiv.org/pdf/1504.00609v2) §2 for vertical sections. Work at charge one, pure DD zero momentum, zero angle, the common preserved dotted combination whose two image currents have relative minus, and an explicit χ displacement mark (not derivative of a finite subtracted hard amplitude). Ghost number and canonical picture restrictions are essential.

## 1. The bulk+λ cap: complete retained NS test space at this ghost number

The inner cap has one closed gauge parameter G1, one open λ G1, one output test of G2 (one b modulus). It needs one PCO. Picture −1 NS L0=0 tests of G2 at zero DD momentum are the vector dual c∂c e^(−φ)ψ^M and the ghost dual cη. To check this list: start from the matter and picture −1 vacuum of total conformal weight 1/2. At least c1 is required to offset positive weight. The lowest matter and βγ excitations add 1/2; the only weight-zero bc creator is c0. Thus the candidates of G2 are c0c1ψ_-1/2|−1> and c1γ_-1/2|−1>; c0c1β_-1/2 is G1, not G2 (the exceptional algebraic SWY ξ^1). There is no additional positive-level oscillator of weight zero. This does not list all fields at other ghost numbers.

For a vector test D351 WARD(1) evaluates the oriented integral of the two halves on the cap with a PCO on Y:
```
  T^M ∫(dz/z − d zbar/zbar) = 2π i T^M.
```
On each angular interval [θ1,θ2], it is 2i(θ2−θ1)T^M, not a width times a diverging coefficient. The dual scale tangent is identical for the halves and cancels. The vector test is BRST closed; no vertical ξ jump can pair because the external φ charge before PCO is −4. This reproduces the projection-level independence of the R seams at the two endpoints in WARD(1), not off-shell state equality. For generic normalisation the angular sum over [0,a], [a,π−b], [π−b,π] returns exactly 2πiT^M. The physical retained output is thus the translation vector.

For cη the external φ charge is −3: −1/2−2 from cJ·Y, −1/2 from λ, zero from the test. Only the e^φG^m part of X can reach −2. Its ∂X has no momentum or other ∂X in this inner disk, so the whole horizontal correlator vanishes, for either reflected order, regardless of placement of the PCO, the antighost or local scales. The remaining X terms have φ charges 0 or 2, not +1, and a vertical ξ difference has charge 0. Both also vanish. This is a full pointwise zero in this particular test, not inferred from the vacuum. In the BPZ pairing the ghost dual detects the G1 algebraic state c0c1β_-1/2; its vanishing excludes the algebraic-mode projection of the bulk+λ cap in this component.

Consequently the inner cap **retained G1 output** is exhausted by the vector translation, with the above angular normalization and with zero ghost contribution. This says the omitted angular endpoint transfers in the *retained projection* integrate precisely the missing angular lengths. The formal E0(CAP) logarithm still cannot be added to T^M without the actual outer coupling and common signs. The positive-level cap output is not fixed by this calculation.

## 2. Bulk+χ and χ+λ

The neighboring inner cap bulk+χ has the same number of moduli, one PCO, but now an R test G2 in picture −1/2. The two possible ghost structures at L0=0 are c0c1 times the spin vacuum and c1γ0 times the opposite spin parity, represented by c∂c e^(−φ/2)S and cη e^(φ/2)S'. At this canonical picture γ0 is a creator and β0 annihilates the vacuum; higher γ0 powers would overshoot G2. The ordinary dual gives the same angular primitive as above with tensor from the ψ–spin OPE, since the net J(z)χ(0) pole is z^(−1/2−1/2)=z^−1. This angular value is for the attached-Y section only. The G2 R spin dual in picture −1/2 need **not** be BRST closed: the b e^(2φ)η∂η term has possible simple pole from z^1 times z^−2 on ∂c (the γ0² action). Although the vertical ξ correlator itself has φ charge −4 and is zero on this test, that does not establish PCO-section independence when Q on the test is nonzero. Indeed repeating WARD(1)'s pointwise ghost numerator with χ at 0 instead of λ replaces E by
```
 E=(y-t)^4(y-v)y² p/[y(y-p)].
```
For the two angular b contractions (here v,t are the two images and p the remaining simple c location), its ghost operation E/[2(y-t)^3]−∂_y(E/(y-t)^2)/4 gives t[−y²+2ty−tv]/4 for p=t and −v(y−t)²/4 for p=v. At attachment y=t this returns t²(t−v)/4 and zero respectively; the remaining external factor is proportional to 1/[v(v−t)t²]. Away from attachment the individual factors change, unlike the bulk+λ translation bra. This does not alter the raised-output zero below. The second test has φ total −3; its only permitted PCO is again e^φG^m with an unpaired ∂X. Thus it also vanishes identically. This checks the entire zero-level G2 test space on this cap. The resulting unraised G1 R bracket is the spin ground c1 e^(−3φ/2)S; its putative ghost partner c0c1β0|−3/2> is annihilated by the separate zero test. At zero DD momentum X0 of the ordinary unraised spin ground is zero: matter requires momentum, c∂ξ repeats c at coincident insertion, and e^(2φ) terms vanish (φ factor z^3, b–c at most z^-1, one derivative cannot supply a constant). Hence the **raised retained bulk+χ output has zero projection**. This is the translation-invariant pure DD case, not the displaced mixed-string spectrum.

The pure χ+λ collision has a cubic inner disk with two R and one NS spin state, zero PCOs, no moduli. Output of the two marks is G2 picture −3/2, whose canonically pictured DD L0=0 component is c0c1 e^(−3φ/2)S (β0 creators lower ghost number; no γ0 creator in this picture). Direct SWY A.28 gives an η c e^(φ/2)S component after X0, but the momentum term is zero. Since b0 of the raised state is zero, the glued propagation has
```
   b0 X0 P0 [χ,λ] = 0
```
even before combining the two physical CP orderings. Equivalently [b0,X0]=0 and X0 on the unraised b0 dual is zero. The full pure U(1) physical cubic also has no adjoint commutator. Do not use the latter as a statement about unprojected ghost vertices. No logarithmic dq'/q' pole from this collision survives in a genuine propagation on the stated inputs. A raw MSV self-sew term in (5.5) lacks b0/L0 and can still be nonzero.

## 3. Admissible nested chart and suppression on its compact outer patch

With mixed punctures 0 and ∞, take two distinct pure DD R nodes a,b in a compact negative interval, separated by d>0 from each other and the mixed ends. Use outer node coordinates γ_a(X−a) and γ_b(X−b), and inner infinity coordinates −γ_a'/Y and −γ_b'/Z. The first inner disk has the unmarked bulk at i; the second carries λ at 0 and χ at −1. Plumbing gives
```
 X=a+q_a Y/(γ_a γ_a'),     X=b+q_b Z/(γ_b γ_b').
```
Choose all patches with radius <d/8 and transport the affine contours with the local frames. The two inner disks take zero PCOs, the outer disk with two NS mixed ends and two R nodes takes one PCO, and the two R seam X0's supply the total three. A compact collar with q_a,q_b∈[0,1] is thus genuinely admissible, including its nested limit. The R seam joining the unmarked closed bubble has P0B=0 and V=O((q_a/(γ_aγ_a'))³) by D351 BUBBLE-REF. The χλ R seam lacks a propagated ground residue as shown in §2. On compact outer moduli the free CFT correlators of these local states have convergent power series in the two small product sewing radii, because no other puncture or contour pole is within a fixed distance. A finite polynomial truncation cannot replace this bound, but Cauchy estimates on a slightly larger bidisk bound its tail. Expansion of a vertical state then gives O(r_a³ r_b) after both genuine b-propagators and integrations, where r_i=1/(γ_iγ_i'); this is an upper bound for the indicated horizontal/vertical variation propagated through that compact product collar. A raw seam face with absent b does not admit that argument.

Positive levels can contribute finite h-linear terms at fixed cut. If a node were mixed with weight n+h (n>0), its collar integral would be r^(n+h)/(n+h), and the derivative at h=0 equals r^n[(log r)/n−1/n²]. For pure DD nodes the positive-level weights themselves are independent of separation, but the outer amplitudes and local scales can depend on h. Thus even massive sewing contributes at order h at finite cuts; on compact patches where the coefficients and derivatives are uniformly bounded the positive-level tail goes to zero in the long-stub limit. If the outer nodes also approach one another or a mixed puncture, neither uniform coefficient bound nor differentiation under the full integral follows. A retained exchange proportional to 1/h can invalidate the naive estimate. The physical derivative of WARD(5) requires that matched subtraction and possible nonanalytic contribution.

## 4. Same-side extension of the allowed SEAM bound

A separate explicit check uses D351 SEAM(1) with affine chart a<0 fixed, t=iδ². For either same-side ordered patch set u=a±δ x, v=a±δ y and require x,y≥2, |x−y|≥2, |u−a|,|v−a|≤c with c<|a|/2. This makes the two open marks clear the node and each other's neighborhoods; all contour radii can be smaller than δ/4. The Wick expression follows by the same meromorphic continuation *within an ordered real patch*, with the appropriate common ordering phase. The φ/spin exponents in the rational kernel are integral; no value at a collision is used. For either orientation and in absolute magnitude, its pullback divided by δ³ obeys
```
 |δ^(-3) F(u,v) du dv| ≤ C dx dy/[x³ y |x−y|],
```
since (u−a)²+δ⁴≥δ²x², a²+δ⁴≥a², and the remaining numerator is bounded on the chart. The constant is independent of δ. The tail integral over x,y≥2 and |x−y|≥2 is finite:
```
 I_hi=∫_2^∞ dx log((x+2)/2)/x⁴=(2 log 2−1/2)/24,
 I_lo=2∫_4^∞ dx log((x−2)/2)/x⁴=log 2/12−5/96,
 I_abs=log 2/6−7/96.
```
The limiting absolute coefficient for the chosen D351 strip units is 4 I_abs (one may keep separate signs on each ordered cell); the integrated wall is O(δ³). In a same-side ordered region with smaller uniform collision exclusion |u−v|≥δ^p for fixed p>1, the symmetric bound instead grows at most logarithmically and gives O(δ³(1+|log δ|)). This statement is only for admissible local coordinate circles that shrink with those marks. It does not apply to the nonuniform continuation through u−a or v−a of order δ². In a true nested χλ cell the b0 X0 ground calculation above—not an extrapolated rational pole—controls the inner logarithm.

## Decision

The two marked cap projections and the retained χλ propagator are now controlled at zero DD momentum: translation only, raised zero, and no propagated ground pole respectively. This complements WARD(1) by including the available exceptional NS/R ghost tests. These provide necessary boundary checks and rule out one additional class of pole-residue explanations. The absolute complementary contact constant is not obtained. In particular the paired positive-level term on the outer mixed disk, companion open/closed partitions in WARD(3), exceptional quantum BV/source terms and physical subtraction across simultaneous outer degenerations are missing. The exact unresolved equality remains WARD(5), the h derivative of the fixed-external-mark hard/completed log semidensity ratio; a value at coincidence or a projected angular length alone does not compute it. Reproduce algebraic checks with check_seam.py.
