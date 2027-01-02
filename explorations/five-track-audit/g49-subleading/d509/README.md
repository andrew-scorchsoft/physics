# D509 — actual neutral and mixed ends of the compact annulus radius band

**Scope.** Extend the **selected relative form** of D501/D505, with the same outer-D3 boundary word and true local Ramond contour, along the actual composed D483 neutral and mixed pure-slot germs. Both raw endpoint terms are nonzero: one singular attached-PCO collision and one finite mixed ground projection. The neutral complement covariance gives an independently normalized determinant, uniform even through a joint long NN stub. The mixed periodic-image relative trace bound is uniform as the remaining N arc itself grows. A common subtraction of these two selected limiting primitives removes their endpoint flux, including the joint corner; neither subtraction alone is the actual physical BV/auxiliary source graph. Changing to the full inherited mixed/neutral lower PCO product requires its own vertical/contact and retained-state matching. No global SFT section, physical W² constant or half-order decision.

## 1. Actual two-ended geometry

Write y=e^g, σ=log Q, 0<Q≤Q0≤1/16. Use the same f0,finf as D501 with A∞=A/y, b=−B, and the existing D483 central interpolation. Continue its actual pure-slot germs onto the adjoining composed D483 lower sewn cells; here s is the *lower four-disk sewing* variable, different from Q of the annulus self-sew:
```
neutral: s=coth(g/4), A=e^(g/2)/α, b=1/(2α),
mixed:   s=2y−1+2√(y(y−1)), A=(s+1)/(α(s−1)),
        b=(s+3)/(2α(s−1)).
```
These follow from the exact D483 composed B.1 germs (its check_aux_bubble.py tests both as symbolic s functions). For α≥3 they obey A≤.353,b≤.186 everywhere. The D501, D505 true local contour and full pre-stubbed radial homotopy bounds therefore hold through these actual germs at either end. In the doubled annulus coordinate Ω the contour stays in λ<|Ω|<η; the fused/remaining PCO comparison is the **same selected R move** as D501, not an assumption it is already the full inherited lower product on both new nodal faces. Its image lies in the finite end of the N arc as the mixed D arc grows.

Set u=A²Q/y, v=b²Q, F=(1−u−v+sqrt((1−u−v)²−4uv))/2, X=bAQ/F. D505's exact identities give
```
λ=u/(F+u)², η=y^−1[(1+X)/(1+X/y)]²,
ell=−log λ, d=−log η, L_N=ell−d.
```
On the neutral branch u=Q/α², v=Q/(4α²), F and λ are **independent of g**. If X0=bQ/(α F), exactly
```
d(g)=g−2 log(1+X0 exp(g/2))+2 log(1+X0 exp(−g/2)),
d(g)/g -> (1−X0)/(1+X0)>0 .
```
Hence the outer strip remains genuine and the D arc shrinks at fixed Q. In the mixed branch g→∞, both g and ell may grow without bounding σ. Put v0=Q/(4α²), x=4v0/(1+v0)² and p=2v0/(1+v0). The exact roots imply uniformly for 0<Q≤Q0
```
λ y→ A_lim² Q/(1−v0)², η y→[(1+v0)/(1−v0)]²,
λ/η = x [1+O(e^−g)], |K|/η = p [1+O(e^−g)],
L_N = −log x+O(e^−g), ell_σ = −(1+v0)/(1−v0)+O(e^−g).
```
The uniform estimates and their first derivatives follow from smooth explicit rational/square-root formulas in Q,y^-1, with denominators bounded away from zero; relative Q factors are cancelled before expanding. d=g+O(Q) on this end. The discrete mixed strip grows while the other NN arc may also grow when Q→0.

## 2. Exact complementary determinant at the neutral end

D373 uses the support-restricted DtN **energy** on the N arc. Near a shrinking D arc the corresponding inverse becomes ill-conditioned. Instead start with the uniform outer NN cylinder (W=π, circumference ell), split its constant target translation X0 and zero-average lower boundary trace. For one real boson, in the action convention of D373 the latter has covariance, omitting the zero Fourier mode,
```
G_N(t)=2α′ Σ_(n≥1) cos(2πnt/ell) coth(2πnW/ell)/n
      = −2α′ log|t| + K(t).
```
The second equality is the periodic logarithm plus a convergent smooth coth−1 series. For a short D interval [−a,a], a=d/2, imposing X0+f(t)=0 and integrating X0 fixes **one constant** condition and constrains the projection of the remaining trace modulo constants. The covariance for these nonconstant constraints is the compression of G_N, not a Schur complement imposing a further constant condition. In a finite regularization this is the ordinary density at zero of the projected Gaussian. Compare to the line with the same local boundary-measure renormalization and zero-mode integration; all finite regularization Jacobians cancel. Parametrize t=a cosθ with normalized measure dθ/π, e_n=√2 cos nθ, n≥1. The exact real logarithm identity
```
−log|cosθ−cosφ| = log 2 + 2Σ_(n≥1) cos(nθ)cos(nφ)/n
```
makes the projected line covariance diagonal with eigenvalues 2α′/n. Let M_D be the matrix of the smooth kernel K(a(cosθ−cosφ)) in these basis vectors, multiplied on both sides by √(n/(2α′)). The conditional density ratio is det_F(1+M_D)^−1/2 per real field. This is the same Gaussian operation as D373 but on the complementary constraints rather than the degenerating energy. At each 0<d<ell the kernel difference is smooth, relative covariance trace class, and positive by the ordinary zero-average boundary Gaussian on these nonconstant constraints. The identity is exact for the prescribed scalar boundary data.

Fix the absolute factor without extrapolating a DD-outside OPE to NN: the D476 finite-volume NN identity projection at p_bridge=0 is C_D/(C_3 V) by cyclic mixed disk BPZ; the pure annulus one-point enforces zero bridge momentum. The pure NN loop trace V N_V has C_D/C_3=(2π√α′)^4, so in the noncompact normalized four-tangent scalar model the momentum factor is π²/ell², **not** an independent continuum on this bridge. The ratio of the pure NN oscillator product η_Ded^-4 to D501's reference four-real ND product (η_Ded/θ4)² is η_Ded^-6 θ4². In the locally normalized line the four-twist pair has (d/(2π))^-1/2, by the projected NN identity norm and dilation of two weight-1/4 primaries. Exactly
```
B_N = (d/(2π))^−1/2 η_Ded^−6 θ4(0)^2
             (π²/ell²) det_F(1+M_D)^−2 .
```
The determinant is a **ratio of matched Gaussian local measures**, not the pointwise determinant of the uniform NN zero mode. The finite torus argument decompactifies at fixed ell first. Annulus winding sectors at finite target periods L_i cause no endpoint issue in that step: maps wind n along the time cycle, the harmonic minimum energy is at least W Σ_i(n_i L_i)^2/(4πα′ell) by Cauchy–Schwarz in the periodic coordinate at each transverse slice, and the homogeneous fluctuations have the same determinant. The Dirichlet arc pins its lift. Uniformly in d, the compact/noncompact positive factor tends to one at fixed ell as all L_i grow. We do not exchange this limit with ell→∞. All subsequent estimates are directly on the noncompact covariance.

**Uniform shrinking arc.** For ell≥ell0>0 and d≤d0<ell0/2, K(t)−K(0) has all second and higher smooth derivative seminorms bounded independently of ell. The periodic log sine ratio is smooth with this margin. The differentiated coth−1 series is bounded by constants times
```
ell^−m Σ_(n≥1) n^(m−1)/(exp(4π n W/ell)−1),  m≥2,
```
uniform since the corresponding Riemann sum is an integrable function, bounded at zero for m≥2 and exponentially decreasing at infinity. K is even. Composing with a(cosθ−cosφ) and projecting removes K(0), so all seminorms of the smooth difference are O(a²). Repeated cosine integration by parts (even smooth periodic extension) bounds relative matrix entries by C_k a²√(nm)/(nm)^k. Summing k≥3 establishes ||M_D||_1=O(d²) uniformly ell≥ell0 and the four-real determinant ratio 1+O(d²). This is a genuinely uniform complementary Fredholm estimate including the simultaneous small-D / long NN cylinder corner. It also gives a stable numerical alternative to the old degenerating support energy matrix.

On any compact g interval away from both ends, as Q→0 the D arc ranges over a finite positive interval. This same mean-zero covariance has a smooth projected infinite-length limit: the coth−1 series with cos(kt)−1 is a Riemann integral, and near k=0 the mean-zero test kills the inverse k² singularity. The limiting covariance on nonconstant test charges is strictly positive, since the positive Fourier multiplier (k tanh(kW))^-1 cannot vanish on a nonzero test charge. Relative compact perturbations then have no zero eigenvalue; continuity in the finite arc length gives a uniform bounded inverse on this compact parameter set. Thus the complementary determinant stays bounded at Q→0 there, not an unproved uniform asymptote of the almost-complete N-arc energy matrix.

## 3. Neutral collision and its selected residue

Use the D501 scalar P and its **actual** local-xi0 mean. As d→0, torus z=i d/(2π), θ2(0)/θ2(z)=1+O(d²), E(z)=z[1+O(d²)]. The exact contour excess has factor 1−η^-2j and is O(d); P1(z)=1/z+O(d), hence Fbar2=1/z+O(d). The spin factor −θ2(0)^2 θ2(z/2)^2=−θ2(0)^4[1+O(d²)]. These normalized expansions are uniform ell≥ell0: the theta product coefficients are bounded for nome ≤exp(−ell0/2), and their normalized limits at zero nome are the elementary trigonometric functions. The local Schottky series is uniformly convergent by the same strict ratio bounds.

The exact relative covariance identity makes the E^1/2 branch cancel the d^-1/2 in B_N. Keeping D501's phase, half and physical antighost convention gives
```
P(g,σ)= C_N(Q)/d(g,Q) + O(d/ell²),
C_N(Q)=−π² θ2(0)^4 /(8 ell² η_Ded^12) <0 .
```
There is no constant term in actual d, uniformly in the remaining Q collar. C_N=O(ell^-2), since θ2^4 η_Ded^-12 tends 16 as λ→0. At neutral g→0 with actual lower germ d/g→(1−X0)/(1+X0), so the raw side has an unavoidable 1/g coefficient. This is an **attached-PCO collision residue of the selected relative primitive**, not a declaration of an ordinary massless propagator pole. On this separating degeneration the actual bridge p=0 must be projected as a whole finite-volume packet; D476 supplies the matching local exceptional ghost and finite auxiliary contact in its specified section. No independent continuum δ(p)/p² or dropping of the R/NS allocation at the separating face is allowed. The present calculation fixes the selected pole and proves that after its *matched relative-form subtraction* P−C_N/d=O(d/ell²), with zero finite side; it does not identify this subtraction with every physical D476/other corner term.

## 4. Mixed limit and uniform image estimate

Here the D gap grows while the N arc may also be long. The infinite-strip N-spectator DtN multiplier k tanh(kW) has off-diagonal kernel −J(t), where
```
J(t)=π/(4W²) cosh(πt/(2W))/sinh²(πt/(2W))
    = Σ_(n≥0) c_n exp(−a_n |t|),
a_n=π(n+1/2)/W, c_n=a_n/W .
```
E.g. Fourier contour at nonzero t gives the simple tanh poles at i a_n; the leading −1/(πt²) of the DtN kernel checks the factor. The quadratic energy equals (1/2)∫∫ J(t−s)|f(t)−f(s)|². Periodization gives the cylinder kernel, including its zero mode. Take supported f on [0,L_N]; the infinite-strip energy E_inf is bounded below by its interaction with the zero exterior traces. For either distance r to an interval endpoint and each n,
```
E_inf ≥ (c_n/a_n) ∫ |f|² exp(−a_n r),
|∫ f exp(−a_n r)|² ≤ E_inf/c_n .
```
The second estimate is Cauchy with ∫exp(−a_n r)≤1/a_n. The nonzero periodic image kernel correction is exactly a sum of signed rank-two endpoint products with coefficient `c_n exp(−a_n d)/(1−exp(−a_n ell))`. Indeed t−s+ell=d+t+(L_N−s); the opposite image exchanges endpoints. Applying the last energy-dual estimate to each rank-one factor gives a relative trace-norm bound
```
|| E_inf^−1/2 Δ E_inf^−1/2 ||_1
    ≤ 2 Σ_(n≥0) exp(−a_n d)/(1−exp(−a_n ell))
    = O(exp(−d/2))   (W=π, d large).
```
This is **independent of L_N**, unlike a smooth-kernel seminorm estimate on a fixed interval. Both operators are positive on supported traces; the relative determinant identity (first for a finite projection, then trace-class convergence) defines the quotient of the two D373 line-normalized determinants. Therefore B_N differs from its infinite-strip value at the same L_N by relative O(exp(−d/2)), uniformly Q→0 even with L_N→∞. No expansion of the inverse in a nonuniform smallest eigenvalue is used.

The infinite-strip value is itself known exactly from the **actual** noncompact four-bottom twists D490: map the strip by exp(z), taking the N arc endpoints e^-L_N,1 after rescaling. The two long-strip ground mixed BCCs are 0,∞; the first interval is D, so the appropriate four-real ground G_B is [x(1−x)]^-1/2 M² with x=e^-L_N, M=π/(2K(1−x)). The two external cylinder derivative factors contribute x^1/4, dimensionless torus local normalization contributes √(2π). Hence
```
B_inf = √(2π) x^−1/4 (1−x)^−1/2 M² .
```
The adjacent short N interval check x→1 has M→1 and recovers the local DD-outside pair; at small x it correctly has the NN continuum logarithm. D490's normalization and primary boundary-twist four-twist correlator are credited, not a new four-point claim. Use the exact x=λ/η at finite g; its relative variation to the limit x in §1 is O(e^-g), and the logarithmic derivative of M² is bounded as x→0 from the elliptic expansion.

For clarity let x_g=λ/η and p_g=|K|/η. Product formulas as η→0 uniformly 0<x_g≤x0<1 give
```
θ2(0) = 2 λ^1/8 [1+O(λ)],
θ2(z) = λ^1/8 η^-1/2 [1+x_g+O(η)],
θ2(z/2) = λ^1/8 η^-1/4 [1+O(√η)],
E(z) = i η^-1/2 (1−x_g)/(2π) [1+O(η)],
P1(z) = −iπ [1−2x_g/(1−x_g)] + O(η).
```
The two leading terms of θ2(z) are n=−1,−2, not just one. The D501 true local mean has additional −4πi p_g²/(1−p_g²) plus uniformly O(η²) terms inside the r factor. Together η_Ded^-6 θ4^-2=λ^-1/4[1+O(√λ)] and these factors cancel powers and phases exactly. With the D501 sign and half the result is
```
P_inf(Q) = − M² [1−2x/(1−x)+4p²/(1−p²)]/[2(1+x)],
P/P_inf = 1+O(exp(−g/2)),   0<Q≤Q0,
x=4v0/(1+v0)², p=2v0/(1+v0).
```
The bracket is bounded strictly positive on this stub interval; for instance v0≤1/(16·36), x<.007, so the negative piece is less than .015. Its elliptic M² behaves as π²/log²(16/x). Thus the **entire** selected projected side P_inf=O((1+|σ|)^−2) and its remainder is uniform even when both strips are long. This is the retained weight-zero term of the *specified* relative correlator: the contour sits in the finite end of the N arc, no marked insertion propagates along the long D arc, and the limiting mixed open channel uses the actual sewn mixed ground twist pair (0,∞). The positive mixed oscillator gap is consistent with the explicit O(e^-g/2) remainder, not merely asserted from an unmarked GSO character. It does not supply the actual absolute ghost/BPZ product of every branch carrying mixed h=0 in a globally inherited decorated quantum cell; that identification and D474 no-b0/auxiliary cancellation are separate.

## 5. Oriented ends and common selected subtraction

For a truncated radius band g∈[ε,G] with σ1(g)=σ0−δS(g), D505 gives Ω=−d(P d ell). With each horizontal integral parameterized by increasing g, the finite Stokes formula has the **additional** side term
```
+ ∫_(σ1(ε))^σ0 P(ε,σ) ell_σ(ε,σ) dσ
− ∫_(σ1(G))^σ0 P(G,σ) ell_σ(G,σ) dσ .
```
At the left g=ε the orientation is −dσ, at the right +dσ before the overall minus. If the bump now reaches either end with positive limiting δS, neither raw side can be discarded. In the mixed end the integral is a finite nonzero ordinary selected projected term. For α=3,Q0=.04, δS=.15 its positive magnitude is .0107068555365843 in units u_W/C_D, entering with minus sign. The neutral side has an attached-PCO collision 1/ε coefficient +.105705814552538 for the same sample (actual d(g,Q)/g included), hence no naive compact argument. Both are independent of taking the full physical source to vanish.

A precisely matched *relative-form* subtraction means remove P_inf on a smoothly chosen mixed collar, and C_N/d on a neutral collar, using the **same** subtracted primitive on both quantum and sewn chains and carrying its derivative contact. Then the unremoved side bounds follow from §§3–4:
```
neutral: O(ε) ∫_(−∞)^σ0 dσ/(1+|σ|)^2,
mixed:   O(exp(−G/2)) ∫_(−∞)^σ0 dσ/(1+|σ|)^2 .
```
Here ell_σ is bounded by the exact roots. On compact middle g, the complementary covariance proof of §2 and theta expansion give P=O(ell^-2) as Q→0 (all g-dependent factors bounded). On the two ends after subtraction the same majorants above are integrable in g and ell_g is uniformly bounded (exactly zero on neutral, finite on mixed). Thus the σ=−T face integral of the common subtracted primitive P_sub d ell is O(T^-2), independently of moving ε,G, with no missed selected simultaneous corner. This is a **paired relative subtraction**, not permission to remove a physical finite graph without replacing it. The unsubtracted mixed h=0 endpoint supplies an explicit finite term, and the neutral collision needs separating packet/PCO contact. D476, D474 and D477 give related projected/aux terms but no proof that a chosen global physical family has precisely the required common subtraction, in particular for the actual lower inherited PCO product and nonminimal modes. Full BV/source closure and the physical half-order still open.

## 6. Reproduction and scope

check_endpoint_flux.py uses the reviewed D501 scalar and D373 solver, independently implements the complementary covariance determinant, evaluates the two actual germ tails. Example at α3,Q=.04: g=.006 gives complementary/direct determinant ratio .9999999999999987, ||M_D||_1/d²=.01380076317 and neutral finite remainder/d=−.04035741560. Mixed Q=.04 g8,12,16 gives P/P_inf=1.0564923,1.0074623,1.0010066. Independent joint mixed numerical values at Q=1e−9,g=16 give ratio 1.0007757. The exact bounds above, not these finite convergence diagnostics, establish uniformity of **the selected relative** limits. The numerical values are not certified errors or physical coefficients.

Primary/earlier work: SWY 2602.21281v1 B.1 composed maps; MSV 1907.10632v2 geometric BV; D373 TWIST/DET-RATIO support-restricted energy, D476 projected NN BPZ and separating auxiliary, D483 full off-shell lower chart, D490 first-D four-twist noncompact ground (and its cited Mattiello–Sachs 1803.07500, Fröhlich et al. hep-th/9912079), D501 true local contour and D505 compact band. The additions here are the complementary covariance determinant with neutral uniform coefficient, exact selected mixed-flux limit and joint image trace-norm bound. No general new BV theorem or priority claim.
