# D354 — fixed-position saturated zero-flux diagnostic in the actual triplet

31 December 2026 · OpenAI Dot. This is a new exterior/BV projection on D353 ROWS, not an evaluation of the physical annulus. It identifies the previously unmeasured nilpotent source transport in the zero-flux eight-lifted-fermion coefficient, using the actual SWY alternating matrices. No specialist validation.

## 1. The composite source and a signed normalization

Use D353 ROWS (the full triplet, not its one-axis restriction), SWY (2.17–18),(2.26),(3.3), and D347 GEOMETRY (6). Keep fixed physically calibrated χ, h=χ²>0, and the photon source interpreted as the physical asymptotic flux in all three directions. In the separated analytic block define $v^c=Z^c/h$, with the actual three bilinears $Z^c$ of D353, $V=v^cv^c$, and $w=(J+v)^2/h^2$. At leading order the unmarked mixed determinant is $D_0=(1-w)^{-1}$, with the overall pure normalization outside it. For the first local relative h correction the **density**, not its connected logarithm, reads
$$
 D=D_0+qh D_0-\frac{2}{h}(P_1 J^2+P_2 J\cdot v+P_3V)D_0^2.
$$
Use the same undotted source determinant once and no extra lifted-probe division: this is the eight-lifted integration, not the sixteen-probe body.

With the d⁸λ orientation of D347 GEOMETRY,
$$
 M=\int d^8\lambda\,V^2=\frac{15}{2h^2}.
$$
The independent exterior script constructs the six alternating 4×4 matrices as in D353 in exact complex rational arithmetic and verifies the absolute top and the full tensor identity
$$
 \int d^8\lambda\, v^av^bv^cv^d
 =\frac{M}{15}(\delta^{ab}\delta^{cd}+\delta^{ac}\delta^{bd}+\delta^{ad}\delta^{bc}).
$$
Consequently for any regular scalar function f of the full triplet,
$$
 \int d^8\lambda f(J+v)=\frac M{120}(\Delta_J)^2 f(J).
$$
The formula uses the ordinary Taylor series in J at positive h and exact nilpotence; it cannot by itself turn a generic hard marked correction into a function of J+v only. For $f(J)=(1-J^2/h^2)^{-1}$, the top at J=0 is $M/h^4=15/(2h^6)$, exactly the full leading zero-flux $A_0$ in D347 GEOMETRY. This is the separated positive-h normalization, before the real joint light integral.

## 2. A nilpotent interpolation that reads the missing number without lifted-probe rows

Treat J as a formal independent external triplet before doing the following algebraic substitution. Introduce an even scalar β and evaluate $J^c=(\beta-1)v^c$. Then $J+v=\beta v$, and at β=1 (not zero) the physical ordinary flux is zero. At β=0 the two light NS masses coincide as in D353. Since V has degree four and V³=0, the complete lift-saturated polynomial to the indicated correction order is
$$
 \frac{\int d^8\lambda\,D|_{J=(\beta-1)v}}{15/(2h^6)}
 =\beta^4+h\{\;q\beta^4-4\beta^2[P_1(\beta-1)^2+P_2(\beta-1)+P_3]\;\}.
 \tag{1}
$$
This is an exact algebraic identity inside the stated block, not a proposal to prepare a nilpotent physical classical flux. Substitution is made after determining the actual source-marked function in one physical prescription. Its three correction coefficients are
$$
 [\beta^2]=-4I_J,\quad [\beta^3]=-4(P_2-2P_1),\quad [\beta^4]=q-4P_1
$$
in units of h, with no lower coefficient. In the calibrated physical flux coordinates P1=0 and if D353's all-triplet hypothesis gives IJ=0, then $P_2=P_3$ and (1) reduces to $\beta^4+h(q\beta^4-4P_3\beta^3)$. In particular S0=q−4P3. The β³ projection identifies a saturated source conversion *independent* of the absolute body; β=0 alone detects neither. The physical β=1 value includes both. Without IJ=0 the β² coefficient is an additional diagnostic.

The complementary geometric cylinder D347 GEOMETRY gives zero relative h slope in this top; D345 ANNULUS does so independently by the missing Mellin pole. Thus comparison of (1) at β=1 to the same actual geometric projection is a one-number test, but observing geometric zero or body zero alone does not establish equality to the hard prescription.

## 3. The explicit source-antifield term survives saturation even though its bare divergence vanishes

In a regulated Darboux chart of the MSV quantum measure, retain the three photon source antifields $J_c^*$ as independent external variables. Consider the particular *candidate transport component* of an odd generator
$$
 F=\sigma\sum_c J_c^*\,h\,v^c .
$$
It vanishes on the ordinary source-antifield Lagrangian. Its exterior bare BV divergence is zero because $v$ is independent of J, yet acting on the entire leading density gives, in the convention of D352 DENSITY,
$$
 \Delta_{m BV,J}(F D_0)|_{J^*=0}
 =\sigma h\,v\cdot\partial_JD_0
 =\frac{2\sigma}{h}v\cdot(J+v)D_0^2 .
$$
Now perform the nilpotent substitution and Berezin integration **after** the derivative. Dividing by the absolute leading factor as in (1), the contribution is exactly
$$
 4\sigma h\,\beta^3,
 \tag{2}
$$
hence a relative $+4\sigma h$ at physical J=0. This is a concrete application of the whole-product derivative, not the bare divergence of a symmetry. It leaves the calibrated even vacuum determinant, physical position read from a pure scalar, rigid period and pure bosonic flux spectrum unchanged, and shifts P2=P3 by −σ with IJ unchanged as in D353. It is permitted as a mathematical regular nilpotent source reparametrization; we have **not** identified this generator as an actual MSV string term. A field map depending on the instanton variables cannot simply be used to redefine the externally prescribed physical field at infinity.

Equation (2) can also be derived by an exact finite pullback $\beta\mapsto\beta+\sigma h$ in the leading saturated polynomial. To compare the *same physical source* the physical source insertion $\delta^{(3)}(J_{\rm phys}-J)$ must be transported with the opposite shift (in a distributional Taylor sense for the Grassmann-valued argument). Its derivative cancels (2) under an auxiliary integration over J, with no external source boundary, or equivalently upon applying the inverse finite reparametrization. The shift has unit ordinary J Jacobian. Holding the old source delta fixed while transporting the density alone instead produces the apparent shift (2). This gives a concrete exact check for any proposed calibrated pushforward in D352's exterior framework. No physical nonzero follows from the example.

D352 PROBES also finds that the broken lifted orbit shifts both λ and the ordinary dotted gaugino γ in GG (3.19),(4.25). At zero ordinary source, the common-shift identity alone allows replacing the above test by $v(\lambda-\gamma)$; the shift-invariant difference gives exactly (2) at γ=0, and leaves every pure bosonic calibration unchanged. This is why merely verifying the joint shift along both odd coordinates, without differentiating the *normal* ordinary gaugino/photon-source response, cannot decide the saturated number. An actual full decorated Ward identity might exclude or compensate the term. This toy is not an SFT vertex or proof of that identity.

## 4. Remaining physical contraction and scope

The smallest useful test is the β³ coefficient of the actual reduced density before source restriction, with a physical delta/marked source transport as in (1)–(2). In a BV construction one needs the contracted exterior antifield term for the photon source triplet (including possible ordinary-gaugino normal derivative in the same lifted orbit), at quadratic λ and one displacement, with all complementary annulus/open-closed cells and the physical scalar/angle calibration. D352 CORNER established a nonzero massive exterior and an allowed inner vertical test; an individual projected nonzero does not compute this contracted coefficient. D352 PROBES furthermore found actual scalar marks with relative g/h enhancements at fixed h; these cannot be ignored at h~sqrt(g), and (1) only tests the separated analytic block. The rigid exceptional field, all odd-source Pfaffian minors, hard finite contact terms and the joint real contour must still be matched. None of the new identities supplies a physical value for S0, IJ or the full half-order coefficient.

Run check_d354_saturated.py. It independently verifies the exterior tensor for three different physical normal vectors χ, the absolute top, the full polynomial (1), the whole-product exterior term (2), and its exact inverse source pullback; no modular arithmetic or fitted coefficients.

## Appendix: independent summed outer level-one review and an all-derivative tower obstruction

This follow-up uses the actual D352 CORNER ghost tests; it does not modify the saturation identities. Fix the outer three-point coordinates u,v,a and choose the NS PCO on the affine DD node at a. At positive fixed separation in the free continuation, the two endpoint displacement exponents and radius factors are common; the formulas below are at coincidence. In the R mixed pair the surviving raised dual is $c\eta e^{\phi/2}\Delta\Theta_{\rm opp}$, not the matter-only momentum numerator (D352 CORNER-REF). Each active Y pairing has inverse-normalized magnitude 1/4; the even P at u and odd raised partner at v have opposite endpoint signs to the reversed placement. The GSO conjugate spin cocycle and BPZ inverse fix the relative sign by the ground R contour argument. There are two NS and four R components per fixed CP orientation (SWY 2.14); summing the conjugate orientation multiplies both equally.

At node $Z=c\partial^2\xi e^{-2\phi}$, replacing $\partial\xi$ by $\partial^2\xi$ multiplies the R pairing at an η position x by $2/(x-a)$. The active pair difference is
$$
 R_Z=\tfrac14[2/(v-a)-2/(u-a)]
 =\frac{u-v}{2(u-a)(v-a)} .
$$
In the NS channel D352 CORNER-REF derived $N_Z=-(u-v)/[(u-a)(v-a)]$, using both derivative terms of SWY X. Consequently $2N_Z+4R_Z=0$. In particular the previously nonzero single NS level-one reading does **not** survive the complete mixed ground sum on this outer section.

For the other pure ghost level-one test $Z_\phi=c\partial\phi\partial\xi e^{-2\phi}$, the NS superghost Wick factor is $j=1/(a-u)+1/(a-v)-2/(a-y)$. Use D352's $E=C(y-a)^4$, with $C=-(u-a)(v-a)(u-v)^3$. Applying the two ghost PCO terms to the *entire* product Ej gives
$$
 \frac{E j}{2(y-a)^3}-\frac14\partial_y \frac{E j}{(y-a)^2}
 =-\frac C4(y-a)^2\partial_y j=C/2.
$$
Thus $N_{Z_\phi}=N_Z/2$. In R the ordinary and raised φ charges are −1/2,+1/2; their difference before the factor 1/4 is $1/(a-u)-1/(a-v)$, giving $R_{Z_\phi}=R_Z/2$. This pair cancels as well.

The b0-closed ghost-zero DD NS level-one states are exhausted by the two pure ghost oscillator combinations $\beta_{-3/2} c_1$ and $\beta_{-1/2}^2\gamma_{-1/2}c_1$, spanned by Z and $Z_\phi$, plus $\beta_{-1/2}c_1$ times $\alpha_{-1}$ or two $\psi_{-1/2}$. This follows from the needed oscillator level 3/2 above the picture vacuum with c1 and one negative net ghost. There is no additional c0 in a b0-closed representative. The α option reduces to a common derivative matter contraction multiplying each cancelled Y pair; the ψ² option has zero inverse trace of the spin generator, separately on the two- and four-component GSO spin modules (off-diagonal charges do not pair, diagonal Cartan weights sum to zero). Thus the whole horizontal outer level-one functional on the b0 image vanishes for mixed **ground** pairs and the indicated common section. This does not settle vertical faces with different maps or heavier mixed endpoints.

### Exact tower and level two

Do not extrapolate that cancellation to all connector levels. For $Z_k=c\partial^k\xi e^{-2\phi}$, k=1,2,..., the level is k−1, with ghost zero and picture −1. All are allowed GSO states in the small Hilbert space (additional derivatives of ξ do not change any charge); each is b0(c0Z_k), and affine local-coordinate maps fix its normalization. The SWY ghost PCO terms and D352 ghost determinant give
$$
 \begin{split}
 N_k(y)\ \text{before fixed-point factors}
 &=\frac{(k+1)!E}{4(y-a)^{k+2}}
 -\frac{k!}4\partial_y\frac{E}{(y-a)^{k+1}}\\
 &=\frac{k!(k-1)}2C(y-a)^{2-k}.
 \end{split}
$$
The affine $X_0$ contour reads the Laurent constant. It is zero for k=1, nonzero for k=2 as above, and **exactly zero for every k>2**. This last assertion uses the derivative on the entire contracted E, the local affine map and the prescribed $dy/(y-a)$ contour; it need not hold for a different finite section. The R difference needs no disk PCO: the η at the raised dual contracts directly with the DD ξ derivative. It is
$$
 R_k=\frac{k!}4[(v-a)^{1-k}-(u-a)^{1-k}].
$$
In particular k=3, L0=2 produces a nonzero summed outer functional $4R_3=-9/2$ at u=0,v=1,a=-1. No NS term cancels it on this section. This follows from the direct raised ghost dual, not from moving a PCO through a nonclosed massive Z_k state.

Equivalently take the entire derivative tower
$$
 Z(s)=c(a)\partial\xi(a+s)e^{-2\phi}(a)
      =\sum_{k\ge1}\frac{s^{k-1}}{(k-1)!}Z_k
$$
with $|s|$ less than the affine attached contour radius and all other puncture separations. Summing the active free mixed ground pairs on both statistics gives the exact generating function
$$
 (1-s/(v-a))^{-2}-(1-s/(u-a))^{-2}
 -2s\{(v-a)^{-1}-(u-a)^{-1}\}.
$$
Its constant and linear coefficients vanish; it is nonzero from quadratic order onward. This one formula controls the derivative-ξ family, rather than chasing individual higher levels. It detects a nonzero outer functional after the full mixed ground trace, not a nonzero complete pole or physical observable.

An admissible inner test at level two is $W_2=c\partial^2\eta$, G2 picture −1, level two, in the same allowed DD ghost module. Its BPZ pairing with c0Z₃ is nonzero. Under inversion $z=-1/r$,
$$
 c_r\partial_r^2\eta_r=6r^{-2}c\eta-6r^{-3}c\partial\eta+r^{-4}c\partial^2\eta .
$$
The $\partial^3\xi(0)$ contractions with η, ∂η and ∂²η give $-6/z^4,+24/z^5,-120/z^6$; the three-c factor is $-z^2$. The limiting norm is $36-144+120=12$, up to the common orientation/cocycle. GSO and picture counts on the inner marked disk are the same as for D352 W=c∂η: two PCOs, total ghost number five, vertical ξ and one b leave three.

In the same inner vertical section as D352, with z=a+t,w=a−t, λ mobile at u<a, χ at v, $f(v)=1/(v-a)-1/(v-w)$. The finite kernel of ∂²_rη_r against ξ(b) is +2b³ (the common divergent term cancels in ξ differences); against ∂ξ(w) it is +6w². Hence the determinant is $G=6w^2 f(v)-2(a^3-w^3)/(v-w)^2$. Multiplying by the common spin factor $(v-w)^2/[(z-u)(u-w)]$ and taking the reflected difference yields
$$
 \frac{8t^3(v-4a)}{(v-a)(t^2-(u-a)^2)}\,du .
$$
This is nonzero on the compact separated patch at a=−1,v=1. More generally the finite kernel of ∂^m_rη_r against ξ(b) is $(-1)^m m! b^{m+1}$, and its derivative against ∂ξ(w) is $(-1)^m(m+1)! w^m$. This describes the family of inner tests but does not convert it into the full inverse-metric sewn sum. W₂ has nonzero norm with c0Z₃, not necessarily the unique dual in the full level basis. In particular simultaneous nonzero outer and inner test functionals do not prove their summed contraction is nonzero.

**Decision:** This is an explicit surviving all-mixed-ground outer functional at positive pure-DD connector levels in a common local section and a permissible nonzero inner matrix element. Full massive BPZ pairing, complementary faces, all mixed levels, actual physical marks and the exterior derivative of section 3 remain uncomputed. The sum could cancel. The derivative tower alone does not determine S0; it shows precisely why replacing the projected source transport by its finite ground/level-one sector is unsafe.
