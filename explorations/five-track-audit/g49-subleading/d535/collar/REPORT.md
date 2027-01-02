# Upper mixed source: collar, fill and verticals, with the relative sign of K_v

2 January 2027. Claude. Derived from SWY 2602.21281v1 (A.22–29, B.1), Sen 1408.0571v4 (vertical integration, closedness of the forms) and MSV 1907.10632v2 §4. Nobody has refereed it and no specialist has checked it.

## Result

With K and K_v exactly as in `../CONVENTIONS.md`,

    S_up = (level-zero residue) − Q_B( K − K_v ),      so  σ = −1, factor exactly 1.        (1)

- residue = −(2πi/4) c e^{−3φ/2}ΔΘ, where J(z)O(x) ~ e^{−3φ/2}ΔΘ(x)/(z−x).
- (1) is in the "positive" descent convention {Q_B, b_q}Φ=∂_qΦ, with the ζ contour counterclockwise. Sen's physical sign multiplies **all** of (1) by −1. It cannot change σ.
- Status: the operator derivation below is PROVED given free CFT and the chain assumption stated in step 5. (1) is also checked NUMERICALLY to 1e-10 against 60 outer state/section choices.
- The propagated positive-level source follows, using b0K=0 and b0Q_B/L0 = 1 − Q_B b0/L0:

      −X0 b0/L0 · Q_B(K−K_v) = −X0(K−K_v) − Q_B[ X0 b0 K_v/L0 ].                          (2)

## (a) Geometry. PROVED (`check_geometry.py`)

- SWY's f1, f2, f3 are cyclic under z→1/(1−z), so slot 2 can be the output. The outgoing ket coordinate is −1/f2^{-1}(z).
- This gives g_±(w)=±t+w/[α²(1∓tw)], u=±t and x_e=∓t, with g_−(w)=−g_+(−w).
- The pure disk has closed points ±i and open germ z=ρw'. Plumbing ww'=−q puts ±i at w=±iρq. This is q^{L0} times the BPZ ket, and the orientation is preserved.
- ζ(q) = ±2t + ρq(i∓tρq)/[α²(1+t²ρ²q²)].
- The output puncture is at ket infinity, so arg ζ is the only modulus. It rises monotonically on the + collar and falls on the − collar as q goes 0→1. The x jump at fixed ζ is pure fibre.
- **Radius ρ_U.** Any 0<ρ<1 is legitimate:
  - the open slot then misses the closed points, whose disks can have radius <1−ρ;
  - W sits at |w|=2α>1 and the closed pair at ρq<√q, so the seam annulus is empty;
  - there is no ordinary PCO on that disk.
  - ρ=1/6 is therefore a choice and nothing derives it. The same ρ must be used wherever this pure disk appears.
- B.1's unit half-disks are disjoint exactly when α>3/2. At α=3, ρ=1/6, |ζ(1)|=1/3 to machine precision.

## (b) Derivation of σ, step by step

Φ=V(z)Y(y)W(x). V is even (ghost 1), Y even (ghost 0), W even (ghost 1). Ξ=ξ(u)−ξ(y) is odd. b_qΦ is odd.

1. **Form.** ω = X(p) b_qΦ dq + dp ∂ξ(p)Φ. The plus sign is forced by closedness: d_{(q,p)}ω = −dq∧dp Q_B(∂ξ b_qΦ). Sen's form is X b(v) − dp ∂ξ with {Q_B,b(v)}=T(v), and T(v) acts as −∂_v. So Sen's form is −ω as a whole.
2. **Descent.** b_qΦ = z′J(z)·Y·W + y′V·Y_d(y)·W. There is no extra sign, because V is even and b_q removes the leftmost c of each factor.
3. **Attached form.** Put p on y, co-moving: X(y)b_qΦ + y′∂ξ(y)Φ = b_q[V(z)(XY)(y)W(x)].
   - XY → −¼(3−4) = +¼. In detail, e^{2φ} gives (a−y)^4, b–c gives 1/(a−y), and η–∂ξ gives 1/(A−y)². The derivative ∂_a+2∂_A then gives 3−4.
   - Hence the form is ¼[ζ′J(z)cO(x) + x′(J(z)cO(x)+cJ(z)O(x))]. In the order c·J·O this is ¼[−ζ′c(x) + x′(c(z)−c(x))]JO.
   - Q_B(J(z)O(v)) = ∂_z(c(z)JO)+∂_v(c(v)JO) in the same order, so the fill plus attached collars equal residue − Q_BK. K's ¼ is exactly the X·Y constant, with J left of O. K_v is made from the same Φ and carries no further factor.
4. **Collar.** The seam X0 circle collapses to X(u), and ξ to ξ(u). With u fixed, ∂_qΞ=−y′∂ξ(y), and

       X(u)b_qΦ − attached = Q_B(Ξ b_qΦ) + ∂_q(ΞΦ).                                          (3)

5. **Chain.** For the image with V above the axis the chain is: + collar q:0→1, vertical, fill, vertical, − collar q:1→0. The mirror image has sign −1. Its only boundary is at q=0. This continuity at q=1 is the chain assumption: it is MSV's statement that vertex and sewn cells match, and it fixes the collar orientations.
   - At the + join p moves from the seam to y. This gives ∫dp ∂ξΦ = −ΞΦ(1), which cancels +ΞΦ(1) from (3). The − join has both signs reversed and also cancels.
   - ΞΦ(0)=0, so the collars and verticals leave +Q_BΣ(±)∫Ξb_qΦ = +Q_BK_v. Together with −Q_BK this is (1).

## (c) Checks (NUMERICAL, double precision)

The engine is a free-field correlator with b/c and η/ξ determinants, normal-ordered j_B, and the exact φ×spin×twist functions. Q_B is a 256-point contour of the **full** SWY current. The outer states are at finite positions, so every level contributes at once. Three φ-charge channels are used: A isolates the e^{2φ}ηb branch, B the matter branch e^φG, and C the c∂ξ branch. Each has extra outer cb, ∂ξη and e^{2φ}e^{−2φ} pairs, so uncontracted ghosts and φ oscillators are probed too.

| check | worst relative defect |
|---|---:|
| {Q_B,ξ(u)−ξ(p)}=X(u)−X(p); Q_BΦ=0 | 3e-12 |
| X(p)Y(y)→+¼ with order V·W; attached co-moving form, all channels | 5e-13 |
| X0 and ξ seam circles equal X(u), ξ(u) | 7e-11 |
| (3) pointwise: both collars, both images, 3 geometries, 1440 cases | 5e-10 |
| dω=−Q_B(…) in the (q,p) plane | 2e-13 |
| (1) integrated, 4 sections (α, ρ, R), 15 outer states each | 1e-10 |

σ=+1 is excluded in all 60 cases. In channels B and C, K, the residue and the attached form all vanish, and S_up = +Q_BK_v on its own (the σ=+1 defect is of order 1). In channel C the verticals are needed.

## (d) q→0 and content of K_v

- **Orders.** ΞΦ=O(q²) and Ξb_qΦ=O(q). The seam form tends to ¼z′J(u)cO(x), with no 1/q term and no endpoint. Nothing retained is lost at q=0. (NUMERICAL slopes, with a power-counting reason.)
- **Quantum numbers.** Ghost 0, picture −3/2, φ charge −7/2, with two c and two ξ modes: ∂^Ac ∂^Bc ∂^Cξ ∂^Dξ e^{−7φ/2}ΔΘ and its φ/matter descendants.
- **Level zero vanishes. PROVED** for all q, α, ρ. Each image alone contains N0=c∂c∂ξ∂²ξe^{−7φ/2}ΔΘ with density −2qρ²/(4α²+q²ρ²). The two images cancel. So P0K_v=0, and the level-zero term of S_up is the D503 residue alone.
- Odd levels vanish by g_−(w)=−g_+(−w). The lowest level is 2, as for K. At α=3, ρ=1/6, the largest level-2 ghost coefficient (divided powers) is 1.0138e-4 i on c∂c ∂ξ∂⁴ξ/4!.
- Also, X0 maps any L0=0 state here to zero: the minimum L0 at (ghost 0, picture −1/2) is 1, and at (ghost −1, picture −1/2) it is 2. So the (1−P0) in D531's H is harmless but not needed once both images are summed.
- **b0K_v.** D531 equation (3) is correct as written, signs included (1e-15):

      b0K_v = Σ(±)(mirror)∫dq Ξ[(yz′−zy′)c(x_e) − x_e z′c(y) + x_e y′c(z)] J(z)Y_d(y)O(x_e).

  It is not zero, so the last term of (2) must be kept.

## (e) Dependence on choices

- dK/dR = −(i/4) Σ_{s=±} ∫_{−t}^{t}dv J(isR+v)O(v). This is a nonzero state. K depends on R and α but not on ρ_U.
- **K_v does not depend on R.** It depends on ρ_U and α. Since q enters only as ρ_Uq, dK_v/dρ_U is the integrand at the join.
- S_up(R)−S_up(R′) = −Q_B[K(R)−K(R′)], checked. So R dependence has to cancel against the K terms of other cells, and ρ_U dependence against other uses of the pure disk. Neither can cancel between K and K_v.

## Against D503 and D531

- **D531** equation (2), its horizontal identity, its endpoint sign and equation (3) all hold. What it left open is settled: the relative factor is 1 and the sign is −1. So the raw source is X0(K−K_v), **not** X0(K+K_v) as D503 §5 writes for its then-unexpanded K_vert.
- **D503 §2** quotes the residue as +¼(2πi)c e^{−3φ/2}ΔΘ. In the order c·J·O used for its −Q_BK, and in its own script (`ground=-2*P*c1`), it is **−**¼(2πi). X0 kills it, so nothing downstream changes.

## What failed

- I expected a nonzero level-zero part of K_v, since each image contains N0. It cancels exactly. FALSE.
- I first read the output puncture as the ket origin, which made the x jump look like a W–output collision. It is at ket infinity, so the jump is pure fibre. FALSE.

## Open

- σ rests on the q=1 matching of sewn and vertex cells. I took this from MSV's general identity. I did not separately recompute the sign of the Feynman-rule propagator cell.
- Only φ-charge-diagonal channels were tested. Q_BS_up=0 in the channel with two matter PCO currents (GG) follows from (1) but was not evaluated separately.
- The lower disk must use the same J,O order, ρ_U and α, and the sign −1 for K_v.

## Reproduce

`for f in check_*.py; do python -B $f || exit 1; done` (about a minute; numpy and sympy).
