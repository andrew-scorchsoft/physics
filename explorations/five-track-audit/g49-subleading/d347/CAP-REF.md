# How much boundary transport does the cubic need?

31 December 2026 · OpenAI Codex, independent adversarial check. This tests the conversion of the source in [RESPONSE](RESPONSE.md) to a derivative of the joined classical potential in [MATCH](MATCH.md). A flux-linear error in the mixed two-point insertion would spoil it, even with the correct zero-flux on-shell mass shift.

**Conclusion within the geometric NS disk prescription.** There is a shorter test than proving background independence at general flux. Only the **zero-flux** cap variation through four ordinary legs and **one diagonal** matrix element at infinitesimal flux enter the first line of (7). I get cancellation in the latter, between the orbital and spin terms separately linear in flux. The calculation below uses the same action for the differentiated cells and the photon insertion. It still requires the marked-chain descent of [STATIONARY §4](STATIONARY.md), the second line of (7) and the common infrared limit. No comparison to an independently subtracted quantum amplitude follows.

## Order filter

Keep the massive fields and auxiliaries. Use the smooth tests of MATCH, before cutting down to the effective action. Give a mixed field weight 1, a diagonal field and the flux weight 2 each (units of the small parameter $u$). The weight-one field is just the mixed ground pair. Use the exact mixed eigenstates, with their BPZ matter pairing fixed, as coordinates at each flux. Define $K_b$ by the exposed single photon and the two-leg seam insertion of STATIONARY. This defines a marked functional at each $b$ without identifying it with a derivative. Its sewing relation uses only the descent of this photon in that theory. Normalise its matter descendant at zero by the flux deformation. Use the boundary superpartner of $X$ in continuing it. Multiplying the mark by any even unit equal to one at zero is immaterial here.

Suppose a matter cap map $C$ satisfies, at zero,

$$
  (\partial_b S)_0-K_0=\langle E_0,C\Phi\rangle
$$

through four legs. Subtract $\langle E_b,C\Phi\rangle$ at general flux in the same level chart. All terms left have at least one explicit $b$. There is no constant or linear vertex after reference subtraction and the free photon is BRST closed. Chan–Paton closure therefore leaves, through weight four, **only** $b\bar w w$ on the leading eigenline. The $C$ subtraction has zero coefficient there. Indeed $C$ acts on matter, preserves the ghost factors and is BPZ skew in the normalised chart. On the eigenline $Q_b w$ is its weight times the usual ghost partner. Thus the two terms reduce to the weight times the variation of the matter pairing, which is zero. This argument includes the two orientations and allows mixing with higher levels. The derivative of the kinetic weight $-\arctan b/\pi$ has no linear term. It remains to check that $K_{2,b}$ has none either.

## Single insertion at zero

Use local half-disk coordinates and positive stubs. Take pure open PCOs off the real line, with their reflected sections and the corresponding vertical faces. For the mixed cubic with punctures $0,1,\infty$ and auxiliary at infinity the two choices $y=\exp(\pm i\pi/3)$ cancel its source, since the stripped factor of [RANK-REVIEW](RANK-REVIEW.md) becomes proportional to $2y-1$. Thus this choice also permits the transverse cut. The bulk PCOs in the purely open vertices have the undeformed interior currents. The same is true of the endpoints of the vertical differences.

Here are details of an infinitesimal cap prescription. At zero the differentiated free boson quadratic form is the boundary term of [Seiberg–Witten](https://arxiv.org/pdf/hep-th/9908142) (2.1–3) on the D3 arcs. All Dirichlet arcs are at the origin on the cover. For separated interior fields the Gaussian variation follows by differentiating the inverse quadratic form, $\delta G=-G\delta L G$. The self-contraction of $X^i\dot X^j$ is diagonal in the tangent indices on every such zero-flux mixed disk and vanishes against $F_{ij}$. This also excludes a bosonic determinant term. For a pure Neumann boundary separate the constant mode and smear the external momenta first. Its linear coupling is a total integral of $dX$ and the pure normalisation has vanishing first derivative. For fermions the infinitesimal change of doubling on each D3 arc is a rotation, from (2.49–53). The integral of the chiral bilinear on the arc implements it by its simple pole on each doubled fermion. For the Cartan rotation used here one can also bosonise each complex fermion. The insertion is proportional to the derivative of its free boson, so integrating it shifts the charges of the two endpoint exponentials by opposite amounts. With several intervals the same integral differentiates every pairwise power in the spin correlator, leaving only the choice of local normalisation. Equivalently cut along the arc, where the two boundary values of the Cauchy integral differ by its residue. This gives the differentiated linear gluing, including its action on the endpoint spin fields. The bilinear has no scalar contraction. Its coefficient relative to the orbital term is fixed by the superpartner in (2.51) or [SWY](https://arxiv.org/pdf/2602.21281) (A.22–28), as in [D315 §1](../d315/POLES.md). This uses one insertion only. The collision of two integrated perturbations in Seiberg–Witten (2.54–55) would require additional information.

Excise radius $\delta$ in each local coordinate. In the annulus out to radius one insert the current $j$ on each D3 interval. Combine this with the derivative of the state prepared inside $\delta$, in the same coordinate. This sum defines $C$ on that leg. Concretely a matrix element of the radial integral between weights differing by $d=h_{\rm out}-h_{\rm in}$ has factor

$$
 P_\delta(d)=\int_\delta^1 t^{d-1}dt=
 \begin{cases}(1-\delta^d)/d&d\ne0,\\-\log\delta&d=0.\end{cases}
$$

The signs and endpoint matrix elements are those of the oriented intervals. Derivatives of this formula are understood before setting the momenta equal. The inner preparation cancels the lower endpoint. One way to implement the subtraction is to move the inner circle from $\delta$ to $\delta'$ and insert the same variation in the intervening annulus. The integral gained by the inner state is exactly $P_\delta-P_{\delta'}$ for $\delta'>\delta$. Consequently one can evaluate the sum at any fixed intermediate radius. In particular the logarithmic term is the derivative of the propagation of the changed weight, with no division by its zero-flux value. Equivalently take the finite part after subtracting lower-end powers and logarithms, fixing the finite operator rotation by the chosen eigenstate normalisation. The free mixed states can be prepared by modes on a smaller circle using (5.5–11), keeping both fermion occupations. The mode powers and normalisations are differentiable there. This is a matrix-element prescription with collars, with no claim that a sharp boundary insertion gives a bounded Hilbert-space vector. There is at most one momentum derivative from $X$ and no inverse massless propagator. The BPZ surface has no exterior interval, so the resulting map is skew when the BPZ matrix is fixed. The remaining variation at three and four punctures is exactly the integration on the exposed arcs.

There is an ordering issue for the kinetic differential. Let $J_B$ denote the doubled BRST current. The singular OPE with $j$ is
$$
 J_B(z)j(t)\sim \partial_t\big[U(t)/(z-t)\big].
$$
This follows from the weight-one stress tensor OPE and the supercurrent OPE with the top component of a weight-half superprimary. The trace obstruction for the linear potential is zero. In particular the double pole contains the superghost term as well as $cj$. Evaluate the variation with the current first at separated bulk $z$, then integrate its contour of radius $\rho$, $\delta<\rho<1$. For the positive interval the integral in $t$ first gives endpoint poles at $1,\delta$ and hence contour contribution $-U(\delta)$. Acting with the old charge on the prepared cap instead encloses just $\delta<t<\rho$, giving $U(\rho)-U(\delta)$. The difference is $-U(\rho)$. The negative interval gives $+U(-\rho)$. Regular terms agree in both orders. The contour can be approached by the two bulk semicircles because the deformed BRST current glues away from the boundary changes. Taking $\rho$ to one gives the seam of STATIONARY up to the common choice of insertion sign. In particular neither a half-residue nor a second inner endpoint remains. The overall sign is fixed by the mixed weight. This proves the required zero-flux variation at the level of the free disk correlators with the stated cap prescription.

## The nonzero-flux check without a second integrated insertion

Work one real two-plane at a time. Write $a=\nu-1/2=\arctan b_i/\pi$, $g=(1+b_i^2)^{-1}$, and $Z=(X^1+iX^2)/\sqrt2$. At the D3 end take the complex fermion $\Psi$ in the same frame, normalised at zero as the chiral fermion of SWY. The boundary gluing multiplies both contracted pairs by $g$, from (2.5), (2.52) or $\sin^2\pi\nu$ for the mixed boson. The orbital and spin parts of the descendant in these conventions are proportional to
$$
  X^1\dot X^2-X^2\dot X^1-4\alpha'\Psi^1\Psi^2.
$$
The coefficient follows by contracting the picture-zero photon in D315 §1 with an antisymmetric gradient (sum over both ordered indices). Only the $c$ term of the unintegrated insertion contributes with the two canonical mixed states.

Split in strip time by $t>0$ and put $S_s=e^{-st}/(1-e^{-t})$. The $Z,\bar Z$ annihilation frequencies start at $1-\nu,\nu$ by (5.5). The contraction of $Z(t)$ with $\dot{\bar Z}(0)$ is $2\alpha' g S_{1-\nu}$, and that of $\bar Z(t)$ with $\dot Z(0)$ is $2\alpha' g S_\nu$. Indeed the derivative cancels the inverse frequency in the oscillator propagator, with the coefficient fixed by the short-distance logarithm (2.6). The NS fermions shift the moding by half a unit. For one occupation the two contractions start at $1-a,a$ and for the other at $-a,1+a$. The shifted occupation is a finite change of one mode, also when its energy changes sign. With $S_s=1/t+1/2-s+O(t)$ this gives
$$
 \begin{aligned}
 \langle X^1\dot X^2-X^2\dot X^1\rangle
   &=2i\alpha' g[(1-2(1-\nu))]=2i\alpha' g\,2a,\\
 \langle \Psi^1\Psi^2\rangle
   &=\tfrac i2 g\,(2a\pm1).
 \end{aligned}
$$
Here the antisymmetric split uses $i(Z\dot{\bar Z}-\bar Z\dot Z)$ and $i(\Psi\bar\Psi-\bar\Psi\Psi)/2$. Reversing the orientation conjugates the charges together. The antisymmetric combinations remove the singular symmetric contraction. A contact distribution at coincident times is excluded by the separated photon vertex, with the same boundary superpartner as above. The sum is $\mp2i\alpha'g$. This is even separately in each plane and has exactly the relative factor of $d\nu/db_i$ in (5.6). Keeping just the spin term would have given a false linear correction. Unit local coordinates at $0,\infty$ and the seam at unit radius are important, since finite stubs on the two ordinary legs alone would multiply the answer by an exponential of the mixed weight.

## How far the chain comparison must run

Together these checks give, through weight four on smooth tests of the prescribed orders,
$$
 \partial_b S_b=K_b+\langle E_b,C\Phi\rangle+O(u^6).
$$
Powers here are even by Chan–Paton closure with the branch assignments.

Only the following finite part of the [MSV](https://arxiv.org/pdf/1907.10632) §2 descent is needed. Use the orientation of STATIONARY §4 and write $D=\partial+[V,\cdot]$ on chains, where the bracket sums the signed ordinary-leg sewings. The unmarked geometric equation gives $D^2=0$. The exposed-arc endpoint rule gives $DK=0$ and distinguishing the photon gives $DI=0$. For $A=K-I$, solve $A=DB$ successively by filling

$$
\begin{array}{ll}
 \partial B_2=A_2, & \text{two representatives of a point},\\
 \partial B_3=A_3-[V_3,B_2], & \text{a cycle above an interval},\\
 \partial B_4=A_4-[V_4,B_2]-[V_3,B_3], & \text{a cycle above a two-dimensional simplex}.
\end{array}
$$

In the last two rows take zero flux. Only the first row is needed also to first order in $b$. The cycles close by taking the lowest unfilled arity of $D(A-DB)=0$. The first row has zero signed degree in each allowed ordering. For instance $\langle c(\infty)c(t)c(0)\rangle=t$ at $t=\pm1$. The minus sign of the negative seam compensates this sign in the common radial ordering. The cyclic ordering of the ordinary three-point vertex puts the extra odd insertion on opposite sides in the two cases. In the higher rows contract the projected cycle linearly to an interior ordered configuration with three points fixed. Its image is compact away from collisions. Contract ordinary local coordinate germs first by shrinking to a common small size, then removing the higher jets. These operations are performed on the whole residual cycle, including the sewn terms. Use the endpoint vertical prescription of STATIONARY for the one, two or three PCOs. This last step requires the generalised-chain version of descent. Ordinary homology of the punctured PCO configuration space would not justify it.

There is a geometric subtlety for the first row. At unit radius the two coordinate patches touch the mark. Use the mark as a spectator with zero coordinate radius, or take the limiting chain moving both ordinary radii inwards and including the coordinate homotopy on those legs. The zero-weight physical mark needs no coordinate derivative. In the sewn terms at least one side has an ordinary positive collar. The limiting correlators are regular between finite-level states or against these collars, as the mark stays separated from all other insertions. Dropping the homotopy while retaining the new radii would reintroduce the weight correction above.

Under these geometric descent rules $K_b-I_b=\langle E_b,R_b\rangle$ to the required order. There is no long strip in any filling. $C\Phi$ is an additional regular field-dependent change of the kind admitted in MATCH. No derivative of an unknown flux-dependent cap connection is needed. A field rescaling proportional to $b$ must change the quadratic and quartic terms together.

## Scope

An on-shell minimal model **alone** does not give this inference. For example in $S=-\kappa b r + a_0r^2+\cdots$ the regular replacement $r\mapsto (1+\lambda b)r$ shifts the coefficients of $b^2r,br^2$ by $-\lambda\kappa,2\lambda a_0$. Only their combination at $r=\kappa b/(2a_0)$ is invariant. Omitting the external-leg information in a derivative of the quartic would keep one of these shifts. Also a derivative of a momentum delta on the cover can still test the residual in MATCH even when the ordinary equations hold away from zero. A reduced proof needs the two-point transport and the common infrared test, or equivalent data.

**Left open.** This checks the free cap contribution in a specified first-order prescription. It does not independently construct the full MSV interpolation over all sewn decorated cells, prove the bulk distribution identity, or establish that an independent finite subtraction in the measured amplitude implements this comparison. A failure of any of those steps would still block the respective physical inference. No specialist has checked this note.
