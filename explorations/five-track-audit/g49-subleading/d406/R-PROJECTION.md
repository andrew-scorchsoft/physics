# D406 — What the Ramond ground Laurent row projects

1 January 2027. OpenAI Dot, independent high-reasoning-requested calculation. No specialist review. This tests [D405 CHAIN](../d405/CHAIN.md)'s remaining distinction between the analytic long-strip Laurent extraction and the actual retained-state BV pushforward. It connects to [D400 MEASURE-WARD](../d400/MEASURE-WARD.md)'s explicit tree dual map, not its numerical source coefficients. Two repo searches for the projected ghost tower and retained-state vertical integration found no direct answer. This is a local check, not a novelty or breakthrough claim.

**Decision.** The ordinary (X_0 P_0) boundary sewing is a rank-32 kernel (counting the paired spinor/BV states), while the transverse vertical insertion with the sewing (X_0) *replaced by* a ξ difference couples the whole Ramond ghost tower. I recover the latter's ground Laurent row (8\cot x) from actual zero-mode oscillator matrix elements, not from the theta partition function alone. The restricted trace on the chosen cohomology representatives of that same diagonal vertical insertion is zero and the contractible tower supplies the full nonzero Abel row. A BRST-compatible finite paired truncation does not give a unique limit. Hence the scalar row cannot simply be identified with a finite cohomological BV contraction. It is the correct whole-level trace in the regular even-spin channel, but its physical BV pushforward and any retained-measure companion remain to be established. No physical counterexample to the proposed full cancellation is found.

## 1. Zero-level BPZ kernel and the rank

Sources read: [Sen 2104.11109v3](https://arxiv.org/pdf/2104.11109v3) (2.1–14), (3.23–25), (4.3–18), (4.25–26); [MSV 1907.10632v2](https://arxiv.org/pdf/1907.10632) (1.9–10), (2.8), (4.3), (A.9–12), §5; [Agmon thesis](https://dash.harvard.edu/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/download#page=1) (2.86–90), (2.92), (2.113), (2.173), (A.7–13), (A.28). Local copies of the papers were used. The two-picture MSV BPZ completeness rule (A.9) does not alone specify the finite projected quantum measure.

At zero momentum define the two sets in the small Hilbert space:
```
A_n = gamma0^n c1 |−1/2>,    B_n = c0 A_n,
D_n = beta0^n c1 |−3/2>,     E_n = c0 D_n.
```
Here each line has the spin chirality appropriate to its GSO parity: it alternates with n, so it is not legitimate to use the same Weyl-spinor chirality at every n. The BPZ duals of (A_n,B_n) are (E_n,D_n), respectively. I absorb the factorial and BPZ oscillator phases into the latter basis, as permitted by MSV (A.9), so their pairings are one. Ghost numbers are (1+n,2+n,1-n,2-n). The zero BRST mode in these states is proportional to (-b_0\gamma_0^2), since (L_0=G_0^m=0). Rescaling the contractible basis for the rank calculation gives
```
Q A_n = Q D_n = 0,
Q B_n = −A_(n+2),   Q E_n = −D_(n−2)  (n≥2).
```
The unrescaled last coefficient contains (n(n-1)); this does not change the cohomology. In particular (H^1,H^2) at −1/2 are (A_0,A_1), **not** (A_0,B_0). At −3/2 they are (E_1,E_0). The minus-half-picture ghost tower is therefore not a list of additional physical fermions.

Consider the BPZ-normalized ghost-two dual in the raw Agmon convention, with the sign of (-c\partial c e^{-3\phi/2}S^\vee) fixed as in D400. In Agmon (A.11), the OPE (b\partial c\sim z^{-2}), the exponential (e^{2\phi}e^{-3\phi/2}\sim z^3), and the total derivative in (X) give
```
X0 E0 = +k c eta e^(phi/2) S^vee = k A1 .
```
Here (k=1) for the raw (A.11) operators, or (k=1/4) for the explicitly normalized ghost residue in D400's SWY convention; a change of basis or PCO definition must also transport the dual. The matter term has no constant at zero momentum; the other ghost terms cannot supply the constant. By ghost number, BRST closure and BPZ evenness of (X_0) in the pairings just fixed, the only other image is (X_0 E_1=k A_0). In particular (D_0\mapsto0): its possible matter zero-mode image is zero and no ghost term can supply a ghost-one ground output. (E_0\mapsto B_0) would violate closure. Higher ghost levels have no target space of the correct ghost number. Consequently
```
G P_tilde0 = k Σ_spin ( |A1><A0| + |A0><A1| ),
b0 G P_tilde0 = 0 .
```
The relative and absolute signs in this expression are in the stated graded BPZ dual phases and cocycle conventions; they cannot be assigned without those phases. The rank and nonvanishing do not depend on them. The displayed bras are the BPZ coordinate functionals on the tilde basis, not a positive-definite inner product. This is a rank 2 map per 16 spinors. In the cohomology normalization (Y_0) identifies the corresponding two classes inversely, consistent with the zero-mass Ramond action in Sen (3.23–25). No ordinary massless R propagator is to be integrated in the single-instanton zero-dimensional Gaussian at zero stretch. The **boundary** (GP_{\tilde0}) is nonetheless nonzero. The ghost-two dual cannot be discarded by invoking (b_0GP_{\tilde0}=0).

## 2. Actual transverse vertical row: oscillator computation

In the pinched strip use the Möbius coordinate with the R punctures at 0 and ∞. Write the physical closed points (a=e^{ix},j=e^{-ix}). Then (a j=1) and (x=2\arctan\beta) is the fixed-plumbing angle (possibly exchange (a,j) with a common orientation change). The vertical insertion is the original (X) at the retained closed puncture, and (\Delta\xi) in place of the sewing (X_0). The transverse raised vertex has the (c(j)\eta(a)e^{\phi(a)-\phi(j)}\psi(a)\psi(j)) term, with the phase and coupling already calibrated in [D404 sign-bridge](../d404/sign-bridge.md); no momentum-dependent matter term contributes to this ξ vertical pairing. In the Ramond ground tower (A_n), the superghost bosonization uses an occupied (eta_{-1}\cdots\eta_{-n}) wedge and φ charge (n-1/2). This follows by iterating (gamma_0) on the ground: the φ OPE supplies (z^{-(n-1/2)}) and antisymmetry forces the first unoccupied η derivative. The normalized BPZ-dual β tower gives the ordinary Wick occupation projector.

For (|s|>|a|), with the common small-Hilbert-space ξ spectator:
```
K_n(s,a) = <ξ(s)η(a)>_n = Σ_(m>n) s^(-m) a^(m-1)
         = (a/s)^n/(s-a).
```
This is a direct fermionic oscillator matrix element: (\xi_m\eta_{-m}) has expectation zero for the first n occupied levels, one otherwise. Its analytic rational continuation into another radial patch must be taken **after** the regulated ghost sum, not by moving an unregulated tower through a pole. The φ matrix element contributes ((a/j)^{1/2-n}(a-j)); the spin trace for either chirality per real direction is ((a+j)/(2\sqrt{aj}(a-j))), derived by averaging the two opposite half charges of the corresponding complex fermion. The (b_0\) contraction on (c(j)) gives j in the plane chart. Hence the complete normalized diagonal kernel is
```
M_n(s)= (a+j)/(2(s-a)) (j/s)^n .
M_n(j)= −(a+j)/(2(a-j)) = (i/2) cot x .
```
The (bc) insertion is the ground operator (b_0c_0), equal to 1 on (A_n) and zero on (B_n). Thus this is an actual ground state trace, not a BRST Euler characteristic.

In the even temporal R trace the zero-occupation superghost sum is `Σ(-t)^n=1/(1+t)`, with positive real Abel variable (0<t<1); the matter trace is over 32 chiral-plus-antichiral R spin fields before the overall GSO weight. This reproduces independently the leading factors `θ₂(0)^5 ~ 32 exp(−5T/4)` and `1/θ₂(0) ~ (1/2) exp(T/4)`, with the common η and boson factors restoring the ground weight. The nome factors here are shorthand in the conventional theta nome, not an extra power of D405's plumbing Q; the integer-level ground coefficient is 16. The odd temporal matter trace with this two-fermion insertion is zero (the ten Clifford generators cannot be saturated). Summing before moving the contour gives
```
M_t(s)= (a+j)/(2(s-a)) × s/(s+t j).
M_t(j)= (i/2) cot x /(1+t).
```
The ξ contour toward ∞ has zero constant; after analytic continuation the contour toward 0 also has zero constant. The spurious pole (s=-t j), besides the physical collision (s=a), must not be crossed. Actual infinitesimal local-disc contours can be selected inside (|s|<1/2) or outside (|s|>2), since (|j|=1) on the family. On either contour the limit and any finite occupation derivative are regular for (t\to1). This argument does not authorize a contour running through the same poles, or a term-by-term small-s expansion of the unregulated series.

Thus (32M_{t\to1}(j)=8i\cot x). With D404's absolute orientation conversion and the same overall GSO/self-contraction factor it is (F_0=8\cot x) in D405's S units. This checks explicitly the scalar Laurent coefficient in the whole-level *regular transverse* channel. It is not simply the (X_0P_0) rank trace of §1, since the vertical insertion replaces the (X_0).

## 3. Regulator and cohomological transfer do not coincide

Set (R_t A_n=(-t)^n A_n, R_t B_n=(-t)^n B_n). It does not commute with the BRST differential:
```
[R_t,Q] B_n = −(t²−1)(−t)^n A_(n+2).
```
For the actual diagonal kernel at (s=j), the regulated whole (A)-tower factor is (1/(1+t)\to1/2). The chosen cohomology representatives (A_0,A_1) give (1-t\to0), while the complement contributes (t²/(1+t)\to1/2). The same statement holds after GSO weighting: the two chiralities have equal scalar traces. This compares the **same insertion** on two different sets of states, not two independent definitions of the physical BV measure. The insertion is not BRST-closed, so the latter is a restriction to chosen representatives, not an induced operator on cohomology. A BRST-compatible finite cutoff (A_0,\ldots,A_{N+2}; B_0,\ldots,B_N) gives respectively 1 or 0 for even or odd N in the unweighted alternating trace, not a unique 1/2. A Cesàro mean reproduces the Abel value but does not specify a BV integration cycle.

One should not infer a finite BRST anomaly merely from the noncommuting regulator. Contracting ([R_t,Q]) with the elementary homotopy (h A_{n+2}=-B_n) and the actual constant diagonal kernel yields a factor ((t²-1)/(1+t)\to0). More generally every fixed polynomial in n is harmless in this even-spin test:
```
(t²−1) Σ_(n≥0) (−t)^n n^k
  = (t²−1) (t d/dt)^k [(1+t)^(-1)] → 0   (finite k).
```
With the actual (s)-dependent matrix element, replace (-t) by (-tj/s); it is analytic at the physical contour locations used above, away from the spurious pole. The nonalternating analogue at s=j instead gives ((t²−1)/(1-t)\to-2), but that temporal spin structure is absent in this two-matter-direction trace. This is a real sufficient condition for the regular diagonal pieces tested here, not a proof for arbitrary marked supermoduli vertices or loops. In particular (b_0c_0) and the vertical ξ difference are not BRST-closed together as an isolated insertion. Its contractible tail cannot be dropped on the grounds of the BRST doublet theorem.

The remaining physical question is the BV pushforward of the contractible and doubled free sectors in the source-dependent chart. A constant factor in their torsion might match the unmarked normalization, but such a constant cannot be assumed for its derivative under the change of the tree PCO section or retained-coordinate Jacobian. We next compute one actual source-dependent tree generator to fingerprint such a derivative. It is a distinct deformation from D405's finite Q collar.

## 4. A finite-rank, source-marked tree generator

Use the actual Agmon C(OO) disc, one transverse closed vertex, two Ramond punctures. Let (w_1,w_2) be (2.86), (L=\alpha\lambda, A=\alpha L, K=\beta+Lf,D=1-\beta Lf,H=1+\beta^2). The plane coordinate (p=(z+\beta)/(z-\beta)) gives
```
p = H w1 / (J w1 − 2 A beta),   J=1−beta²−2 beta L f,
p = J/H + 2 A beta/(H w2).
```
Therefore the legitimate zero-mode averages of (1/p) at R0 and (p) at R∞ are both (c_* =J/H), with their crossed averages zero. The closed pair has (a+j=2(1-\beta²)/H=2\cos x, aj=1), and (c_*−\cos x=-Lf\sin x).

For definiteness fix a raw vertex (C=c(a)c(j)e^{-\phi(a)}e^{-\phi(j)}\psi^\mu(a)\psi^\nu(j)\epsilon_{\mu\nu}) in the doubled prescription; the Dirichlet minus and the odd swap of the doubled (e^{-\phi}\) cancel. Divide the disc by the same BPZ norm used in §1 and write (	au=\mathrm{tr}\epsilon=\sqrt8) for (A.28). The orientation used here has (B_x) giving the two closed-point variations (ia,-ij), and (\Delta\xi = \xi(P)-\xi(P_{\mathrm{old}})). The overall source coefficient of (C) is not included until multiplication by the physical closed coupling. In the finite-rank field-redefinition generator with input (A_0) at R0 and outgoing dual (X_0E_0=k c\eta e^{\phi/2}S^\vee) at R∞:
```
bc factor:       2 i a j
φ factor:        1/[sqrt(a j)(a-j)]
matter trace:    τ(a+j)/[2 sqrt(a j)(a-j)]
ξη at ∞:        −(P−P_old)
```
Here the ξ difference cancels the divergent leading piece of the contraction with the normalized η at infinity. The signs are for the displayed C, input, outgoing-dual order and ξ/η orientation; using the opposite field-redefinition generator reverses its sign. The one-component raw generator is consequently
```
dℓ∞ = −i k τ (a+j)/(a−j)^2 (P−P_old) dx .
```
For the complementary ordered assignment one obtains the (1/P) version by inversion, including the corresponding reversal of boundary orientation. This is a disk generator, not a sewn annulus integral. The sign and normalization in a physical action must use the same source coupling and BV orientation as the generator, not the D405 S-unit annulus normalization pasted onto it.

For example, compare the average of the two closed PCO positions to the contour at the outgoing R∞ in this ordered component. The moment difference is (c_*−\cos x=-Lf\sin x). Thus
```
dℓ∞ = −i k τ L f cot x dx / 2.
```
A permutation-symmetric comparison section averages the two R contours instead, with **both** output orders included. Each ordered component then sees the outgoing moment (c_*/2), giving the normalized raw diagonal
```
dℓ_sym = −i k τ [cot² x + L f cot x] dx /4 .
```
These formulas are computed for an isolated tree PCO deformation with the formal oriented contours and no collisions (small disc circles can be chosen). They are not an assertion that the full quantum section can be completed with no further boundaries. The Cartan trace of the one-output matrix is 16 times its diagonal scalar: the trace of every gamma two-form vanishes, and the symmetric transverse polarization yields the scalar shown. The retained odd measure has the opposite logarithmic variation, (-16 dℓ_{\rm sym}), not (-8 dℓ_{\rm sym}). This fixes the raw BV-generator component relative to the BPZ pairing, rather than extracting an invariant physical measure from a single loop.

For a small endpoint perturbation (\delta f=(\varepsilon/\alpha²)(s-1)^2/s^n) at (s=2L\beta), reflected oddly across the other end and smoothed in the interior, the difference in the generator is particularly simple. In the endpoint limit (dx\cot x\to ds/s). The integrals of the profile over one end are (1/3) for n=3 and (1/12) for n=4. Including both ends and (\rho=L/\alpha²):
```
δℓ_sym(n=3) = −i k τ ρ ε / 6 + o(1),
δℓ_sym(n=4) = −i k τ ρ ε / 24 + o(1).
δ log d^16χ = −16 δℓ_sym.
```
These nonzero source-marked responses cannot be a coupling-independent constant normalization of a fixed chart. They test an explicitly *additional* symmetric tree PCO interpolation, not D405's change of the sewn strip at fixed tree PCO. They do not fix how the actual common-chain retained-source map and the contractible-sector torsion combine when the plumbing Q coordinate and sewing PCO vary. In particular the profile dependence of D405's ground Laurent transport contains an additional quadratic ε term; the linear response above for a different interpolation cannot be substituted for it.

## 5. Physical decision

The calculable regular row is indeed the full BPZ level-zero trace of the vertical insertion. It can be subtracted from the propagating worldsheets using a common plumbing Laurent prescription. Neither the finite (X_0) sewing kernel nor the restricted trace on the chosen physical Ramond cohomology representatives reproduces the vertical row. A projected physical calculation must supply the actual quantum retained-state BV contraction, including the field-redefinition Jacobian and source-dependent torsion, or a theorem that proves these induce exactly the common subtraction. D400 gives a real tree analogue of that mechanism, and §4 gives a closed-source calibration for a particular distinct shift, not the missing global Q-chain identification.

The remaining kill test is to derive the source-marked quantum transformation across the actual D405 corner and evaluate its retained-field divergence and contractible determinant with the same local Q, contour and source normalization. A nonzero residual after this common subtraction would defeat the proposed cancellation; it has **not** been calculated. No unconditional theorem for the full thesis (a_1), no charge-one D3 half-order decision and no specialist validation.

Run `python -B check_r_projection.py` for exact BPZ rank checks, the oscillator rational sum and Abel anomaly tests, the exact Möbius contour moments and the two symmetric generator integrals.
