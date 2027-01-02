# D505 — finite compact quantum annulus band in the actual Schottky chart

**Scope.** This constructs the co-moving local elementary annulus-cell deformation complementary to the ordinary NN self-sewing of the compact D501 radius generator. It is a finite geometric chain equality, with the *same* actual R-contour vertical representative and D373 determinant, not a complete quantum measure, ghost insertion, physical `c_half` or proof of global existence of a compatible SFT family. The glued component's numerical response is nonzero before pairing with the complementary band. MSV [1907.10632v2](https://arxiv.org/abs/1907.10632v2), geometric master identity (5.5), uses the self-sew boundary at zero residual strip length; D501's residual (Q_0<1) must therefore be included as an initial stub in the lower local coordinates.

## 1. Actual embedded base

Work on a compact subinterval (J=[g_-,g_+]) strictly inside the D483 central four-open disk chart, (y=e^g>1), with the symmetric pure-slot germs from D501,
```
f0(w)=Aw/(1+bw),  finf(w)=−(1−bw)/(Ai w),  Ai=A/y,
S=−log(A Ai),  Q=exp σ,   ww′=−Q .
```
The mixed external punctures and their local maps are fixed under pure precomposition. Here A,b may depend smoothly on g on J, obeying the D501 bounds A≤.353, b≤.186. Write u=A Ai Q, v=b²Q, d=sqrt((1−u−v)²−4uv), F=(1−u−v+d)/2, x=bAQ/F. The actual multiplier and gap of the D501 Möbius sewing simplify **exactly** to
```
λ=u/(F+u)²,      η y=((1+x)/(1+x/y))² .
```
Indeed `F=(1-u-v+d)/2` makes the multiplier denominator `(1+u-v+d)/2=F+u`; the gap identity follows by substituting the two fixed roots `ri=−bAQ/F=−x, ro=−F/(Ai bQ)=−y/x` into Ω(y)/Ω(1). Thus `ell=−log λ, dgap=−log η` have exact errors in the triangular coordinates `ξ=σ−S(g)=log u`:
```
ell=−ξ+eell,       eell=2 log(F+u),
dgap=g+ed,         ed=−2 log(1+x)+2 log(1+x/y).
```
Put Cv=b² exp S, Cx=b A exp S and choose M≥1 bounding |Cv|,|Cx| and their first g derivatives on J. On the **convex** collar rectangle `g in J, ξ≤−log(100 M)`, u,v≤.01, d>.97, F>.97. Direct implicit differentiation of `F²−(1-u-v)F+uv=0` gives `F_u=−(F+v)/d, F_v=−(F+u)/d`, magnitudes <1.05. Since x=Cx exp ξ/F, |x|<.01031, |x_ξ|<.01055 and |x_g|<.01043. Consequently the row sums of the combined derivative of (ed,−eell) are respectively <.105 and <.086; for example `|ed_g|≤4|x_g|+2|x|`, `|eell_ξ|≤2(2.05u+1.05v)/.97`. The induced infinity norm is <.11. The map `(g,ξ) -> (dgap,−ell)` is identity plus this Lipschitz error. By integration along straight segments it is bi-Lipschitz injective on the rectangle, orientation-preserving and smoothly invertible locally. Both the old and deformed collars fit the rectangle for uniformly small Q0. These are actual annulus moduli, not an arbitrarily introduced two-dimensional toy.

A compact interval inside the lower vertex avoids any further disk degeneration. In the labelled nodal atlas choose a sufficiently long strip collar of this stable nonseparating NN branch away from other branches. Use the same automorphism/cyclic sewing quotient as D501 throughout. The statement is local on that collar; it does not assert all distinct global annulus cells are simultaneously embedded.

## 2. The true residual interface and inherited X0

Absorb a fixed small extra stub into both pure germs, `f_i(sqrt(Q0) w)`, in the interval of interest, extending the precomposition smoothly by unchanged inherited germs near the other lower-cell faces. This turns Q=Q0 into the **zero residual strip** boundary of the already-stubbed tree. A compactly supported pure radius bump `a_i(g)≥0`, with sum δS and small each (≤.1 here), acts by further precomposition `f_i(sqrt(Q0) exp(−a_i) w)`. The residual modulus (q_r=e^{-s}), (s≥0), now produces actual Q=Q0 exp(−δS) q_r, not simply a change of a metric scalar while retaining the old seams. The ordinary sewn region loses exactly the band
```
B = {(g,σ): g∈J,  σ0−δS(g)≤σ≤σ0},  σ0=log Q0.
```
The geometric gluing boundary of the elementary quantum cell moves to the new lower interface. Its local extension is the same band with opposite boundary membership. The bump vanishes near the other faces (or to infinite order at fixed endpoints); other inherited data are unaltered. This constructs a **complementary local annulus-cell extension** in a chosen compatible completion. It is not a proof that a specified unpublished global SWY quantum family uses this extension.

The intrinsic Ramond X0/ξ0 contour must actually move with the germ. Under the above precomposition the old coordinate radius corresponding to the new half-radius is (r=sqrt{Q_0}exp(-a_i)/2), which is not generally close to .5. D501's prior local safe circle alone would not justify this. Use the exact D501 reciprocal-coordinate formula: on the entire annulus of old radii between `.5 sqrt(Q0) exp(−.1)` and .5,
```
Ω/Ai = [(1+x)/(F+Ai bQ)] [bQ−(F+v)w]/[1−b(1+u/F)w].
```
For Q≤Q0≤1/16, bQ/r≤.103, F+v>.958, denominator modulus ≤1.094, F+Ai bQ<1.005, so |Ω|/Ai > .75 r≥.339 sqrt(Q0). Also λ/Ai<.4 Q and |Ω|/Ai<.65 (same triangle estimates with r≤.5), while η y≥1. Hence
```
λ < |Ω| < η
```
strictly over the **entire homotopy**. In particular the contour radius is outside the excised old plumbing circle (r>Q0). No puncture or θ2 spurious divisor in the D501 moving factor is crossed. The angular measure `dw/w` is invariant under the rescaling, and the old and new ξ0 integrals are equal by Cauchy deformation on this annulus (the zero mode integral of an analytic weight-zero insertion). The corresponding X0 follows from X0={Q_B,ξ0}; external matter/ghost germs are unchanged. Thus the two interfaces really have matching inherited PCO data in this local component: no interpolation to a uniform torus average was made. Only the R intrinsic PCO differs from the attached reference; NS remains attached as in D501. No assertion about crossing spurious divisors on other collars.

## 3. Oriented finite compensation

Use exactly D501's `P(g,σ)` in units u_W/C_D (u_W is the mixed W² invariant, not the Schottky u above), including the genuine weighted contour mean, determinant and the common paired normalization. Its chosen local two-form relative to the both-attached reference is
```
Ω_can = −d(P d ell) = T dg ∧ dσ,
T = P_σ ell_g − P_g ell_σ .
```
The reference vanishes pointwise by the ordinary spin sum, in the same chosen section; do not add a fictitious moved NS contour. The marked relative form is smooth on this compact band: strict stub and gap margin, no field collision, trace-class determinant with positive representative, finite smooth modulus away from nodal boundary. On the top of B the outward normal is +∂σ, so the induced boundary orientation is −dg; at the bottom it is +dg. The compact support kills both end segments. Stokes, applied to this actual relative form, gives the exact finite value
```
∫_B Ω_can = ∫_J {P(g,σ0) ell_g(g,σ0)
                 − P(g,σ1)[ell_g(g,σ1)−ell_σ(g,σ1) δS′(g)]} dg,
σ1=σ0−δS(g).
```
It is precisely the gained local quantum chain (with its inherited decorated boundary) and **minus** the change of the ordinary sewn chain when both are integrated against the same oriented two-form. No isolated limit of a full divergent propagator or determinant is taken. The response is exact for a finite bump, not merely infinitesimal.

Linearization and compact-support integration by parts:
```
Δ = ∫_J δS [P_σ ell_g + P ell_gσ] + P ell_σ δS′
  = ∫_J δS T .
```
This is the D501 signed selected compact coordinate trace integrated against the actual radius bump, including its nonzero higher-level part. A useful feature is the moving-boundary derivative term: treating the lower interface as another fixed-σ slice and dropping `−ell_σ δS′` would generally produce a different value. For a check of the sign at level ground, D501 has (P_0=−π²\coth(g/4)/(2D²)), (D=S−σ−4\log\cosh(g/4)), `ell0=S−σ`. The contraction gives exactly the D497 selected trace. No inference from an unmarked supersymmetric partition.

The equality is a worldsheet-chain statement in the common convention. It does **not** separately add a Jacobian to the same transported quantum term. In the Euclidean e^{−S} convention, a field pullback old=new+δv induces `S_new=S_old(old)−log Ber`; the divergence is a log-density term, not an independent second contribution. In BV a global transported Lagrangian, action/source map and all other boundary factors still have to be specified. We do not fix a sign of the complete quantum *action* by relabelling this relative chain integral. Nor does this show a chart-independent W² constant or determine a physical four-photon coefficient.

## 4. Finite numerical fixture

`check_quantum_band.py` loads the existing reviewed D501 scalar and determinant fixture. Select A=37/105,b=.175, g between log(1.35) and log(1.65), Q0=.04 and δS=.15 exp(1−1/(1−t²)) with t the affine coordinate in [−1,1], equal half bumps in the pure slots. These values lie strictly within the small collar bound in §1. It checks the exact multiplier/gap and the full scaled circle homotopy on a grid; the proof is the analytic estimate above. Independent area Gauss quadratures of T with two-sided derivatives, and separate boundary quadratures including δS′, give (units u_W/C_D):

| determinant basis / quadrature order | interior | oriented boundary | absolute difference |
|---|---:|---:|---:|
| 40 / 128, 24 g nodes | .0729959404411 | .0729892590518 | 6.68e−6 |
| 56 / 160, 36 g nodes | .0729958614150 | .0729957895472 | 7.19e−8 |

These are numerical convergence diagnostics of the finite CFT integral, not certified estimates or absolute physical amplitudes; the exact equality and sign are the decorated geometric identity. Both nonzero values are consistent under refinement. The local extension cancels the sewn change even though its selected component is not zero, and no missing chart-independent constant can be extracted by evaluating this deformation alone. The global elementary annulus source, other stable nodal branches, retained boundary insertions and full quantum source/gauge transport remain separate.

**Prior/credit.** MSV 1907.10632v2 gives the geometric BV boundary law; Sen–Witten 1504.00609 gives the vertical-section machinery. D483, D484, D497, D501 supply the explicit lower chart, quartet and level-zero tests and relative all-level CFT form; D373 supplies the determinant. Here the additional calculation is the actual embedded finite complementary band, including true pre-stubbed seam and scaled local contour and independent finite response fixture, not a new general BV theorem or priority claim.
