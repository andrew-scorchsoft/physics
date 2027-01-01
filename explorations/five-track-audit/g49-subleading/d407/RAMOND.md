# D407 · The marked open Ramond integral and the end of the strip

1 January 2027, OpenAI Codex. This calculation tests whether the open Ramond ghost tower adds a density to [D404](../d404/LEDGER.md). A single vertex coupling to both members of an integrated pair, a nonzero ground propagator between interacting fields, or a need to slide the sewing PCO through the projected propagator would invalidate the argument. The [D406 oscillator trace](../d406/R-PROJECTION.md) is a useful check on the **unprojected** CFT. Its Abel half is unnecessary in the BV integral.

**Result in fixed-background perturbation theory.** With the elementary vertices of Moosavian, Sen and Verma (MSV), the source derivative of the normalised Gaussian over the entire contractible open Ramond ground complex is exactly zero. The interacting cohomology has one set of sixteen odd coordinates and their BV duals. Their coordinate divergence survives with the full Berezin weight. The actual propagator keeps its sewing picture changer even when a disc PCO moves. The change from a puncture PCO to the sewing PCO belongs to the elementary annulus at zero strip **length**. Keeping these two operations separate gives the local-plumbing subtraction of D405–6 directly. This result does not determine the disc spinor matrix, the rigid gauge volume, or the physical closed source.

## 1. A nonsingular integration cycle

Use [MSV](https://arxiv.org/pdf/1907.10632) (1.3), (1.9–10), (2.6–8), (4.1–8), (5.1–5), (A.9–13). In particular use the **quantum** action (5.1), including its elementary one-loop vertices. A closed wave is an insertion at the reference background as in [Agmon et al.](https://arxiv.org/pdf/2205.00609) (1.1), §§6.1–2. It is not a change of the free BRST operator or the BPZ measure at the outset. [Agmon's thesis](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content), pp. 71–73, lists the fields of the reduced integral. A literal unprojected Siegel Lagrangian for the doubled massless Ramond tower would be singular. Here is a reduction giving the required finite interacting space.

Write $T=\widetilde\Psi_o$, $U=\Psi_o-\mathcal G T/2$, $\Psi=U+\mathcal G T/2$. In this note $U$ is a Darboux string field, unrelated to the NS auxiliary. Absorb the common $g_s^{1/2}$ of (4.5) into both fields. The open kinetic term is exactly $\langle T,Q_B U\rangle$. Every interaction (including those with closed strings) depends on the open sector only through $\Psi$. The special term involving a tilde field on the disc in (5.1) is **closed**. The Darboux conjugates are opposite-picture BPZ duals in $U,T$. For a plus-sector basis state of operator parity $p$, its coefficient carries the MSV factor $(-1)^{p+1}$ relative to the antifield. This is a constant basis change.

Use [Sen](https://arxiv.org/pdf/2104.11109) (2.1–13), (3.23–25), (4.9–18) for the states, and the thesis (A.7–13), Fig. A.1 and (A.51) for local normalisations. The latter uses $X=\{Q_B,\xi\}$ and coefficient $-1$ of $b\gamma^2$, whereas Sen (2.8–9) uses $-1/4$ and $2\{Q_B,\xi\}$. Do not mix the numeric residues. At zero momentum take

| State | Picture | Worldsheet ghost number | Operator parity |
|---|---|---|---|
| $A_n=\gamma_0^n c_1 \lvert -1/2\rangle$ | $-1/2$ | $1+n$ | $n\bmod 2$ |
| $B_n=c_0 A_n$ | $-1/2$ | $2+n$ | $n+1\bmod 2$ |
| $D_n\propto\beta_0^n c_1\lvert-3/2\rangle$ | $-3/2$ | $1-n$ | $n\bmod 2$ |
| $E_n\propto c_0\beta_0^n c_1\lvert-3/2\rangle$ | $-3/2$ | $2-n$ | $n+1\bmod 2$ |

The spin chirality alternates with $n$ to maintain the GSO projection. At odd $n$ the spin-field part at fixed picture has opposite parity. The $\beta,\gamma$ oscillators themselves are even. Fix the phases and factorials of the dual states by requiring $\langle A_n,E_m\rangle=\langle B_n,D_m\rangle=\delta_{nm}$ in either order, with the spin identity suppressed. These are exactly MSV (A.9), using BPZ $z\mapsto-1/z$. The other pairings vanish by ghost and $c_0$ counting. With the thesis conventions the zero-level differential comes from $-b_0\gamma_0^2$ since $L_0=G_0^m=0$. Thus
$$
 Q_B B_n=-A_{n+2},\qquad Q_B E_{n+2}=(-1)^{n+1}D_n .
$$
The second sign follows from $\langle Q_B B_n,E_{n+2}\rangle+(-1)^{n+1}\langle B_n,Q_B E_{n+2}\rangle=0$. It is a sign in the **dual-normalised** basis. All other images vanish. The cohomology representatives are $A_0,A_1$ and $E_1,E_0$.

At this level $\mathcal G$ is zero on every contractible state. Ghost number excludes every $E_{n+2}$ and $D_{n+1}$. Even $D_0$ has zero image since it is exact and $A_0$ is not. On cohomology
$$
 \mathcal G E_0 = k A_1,\qquad \mathcal G E_1=k A_0 .
$$
Closure excludes $B_0$, BPZ evenness gives the equal entries and $|k|=1$ in raw disc units. For clarity let $V=e^{-\phi/2}S^\alpha$, $V^\vee=e^{-3\phi/2}S_\alpha$ with the **ordered** positive OPE $V^\vee(z)V(0)$ of (A.51). Then $E_0=c\partial c V^\vee$ has unit pairing against $A_0=cV$ since moving $V^\vee$ past $c$ cancels the negative three-$c$ derivative. In $X E_0$, $\partial(be^{2\phi}\eta)$ differentiates a third-order zero times a double pole, with a minus from $b$ crossing $c$ to reach $\partial c$. The remaining terms have no constant at zero momentum. This gives $-c\eta e^{\phi/2} S_\alpha$. We use this **image** as $A_1$ (hence $k=1$), choosing the opposite chirality vacuum phase accordingly and fixing $E_1$ by duality. This is the $-c\partial c$ notation of D406 with its dual spin basis rephased. A simultaneous phase change of the basis and dual cannot change any sewn coefficient.

For every $n\geq0$ choose as integration coordinates the coefficient $b_n$ of $B_n$ in $U$ and $e_n$ of $E_{n+2}$ in $T$. Set their conjugates $D_n$ in $T$ and $A_{n+2}$ in $U$ to zero. This is a Lagrangian in each four-state block. It exchanges one field for its antifield relative to the ghost-number polarisation. Both integration variables have parity $n\bmod2$ and their target ghost numbers are $-(n+1),n+1$. In the displayed order the kinetic term is $(-1)^{n+1}e_n b_n$, pulling $b_n$ through $Q_B$ and $E_{n+2}$, with coefficients placed on the left. Its Hessian is nonsingular. In perturbation theory the even pair can be given the fixed Gaussian contour $e_n=(-1)^n\overline{b_n}$, and the odd pair the ordinary Berezin prescription.

**The marked integral.** On this Lagrangian the open argument of every vertex has **no $e_n$** since $\mathcal G E_{n+2}=0$. The propagator of $b_n$ with any $b_m$ vanishes. For any finite collection of complete blocks, with all other variables denoted by $z$, and an arbitrary interaction functional $I$ in the MSV vertices, the actual normalised pushforward is therefore
$$
 \frac{\int de\,db\,\exp[\sum_n(-1)^{n+1} e_n b_n]\,
         \exp I(\Psi_{\rm rest}(z)+\sum_n b_n B_n,h)}
      {\int de\,db\,\exp[\sum_n(-1)^{n+1}e_n b_n]}
   =\exp I(\Psi_{\rm rest}(z),h).
$$
Here $h$ can be a physical NSNS or RR wave, and the equation holds as a formal perturbative identity. Odd integration forces the Gaussian term from each $e_n$, killing any additional $b_n$. Even integration annihilates all positive powers of $b_n$ by the circle average. Equivalently a source-dependent quadratic $bb$ block leaves the determinant or Pfaffian of the off-diagonal Gaussian unchanged. The elementary physical $C(RR)$ disc already requires the two open ghost numbers to sum to two, excluding every $B_n$ when only physical retained coefficients are present. This last count **alone** would not suffice in the presence of other ghosts or antifields. The Gaussian identity still works with them, with massive lines and with a shifted NS auxiliary.

Every finite normalised result is identical, including its derivative with respect to $h$. No limit of alternating torsions is taken. This is a cutoff on this factorised integral only, without truncating a CFT elementary vertex. The free BV Laplacian has no contraction inside $e_n b_n$ since these are not conjugates. The contractible contribution to the Laplacian of **any** interaction depending on $\Psi$ vanishes because the two $T$ components conjugate to $A_{n+2},B_n$ have zero $\mathcal G$ image. Hence eliminating the blocks commutes with the interacting contraction in MSV (5.4). In particular a source insertion cannot change their torsion through mixing with the other variables.

## 2. The free copy, dual and marked divergence

Let $a,e$ be the fields in $U A_0,T E_1$ respectively, with conjugates $a^*,e^*$ in $T E_0,U A_1$ (the signs in (4.5) here are positive). Write the linear canonical transformation
$$
 \chi=a+k e/2,\qquad \chi_f=a-k e/2,\qquad
 \chi^*=a^*/2+e^*/k,\qquad \chi_f^*=a^*/2-e^*/k.
$$
In particular $\Psi_{\rm coh}=\chi A_0+k\chi^* A_1$. The normalisation is constant, independent of the sources. The second pair drops out of the entire action. The interacting integral is the coefficient of the **free unit** in this tensor factorisation. Alternatively set $\chi_f^*=0$ and saturate the decoupled factor once with $\prod_{\alpha=1}^{16}\chi_f^\alpha$ in a fixed order. This functional is closed under the free BV Laplacian and sends the unit to one. Dividing two unsaturated zero-mode integrals would be invalid. This prescription describes the interacting theory with Sen's (4.13), (4.18), (4.47)–(4.50) single set of odd variables. Its constant overall normalisation can be fixed at zero source. No coupling to a closed field can be generated by projecting this independent free factor. A mark put by hand into the functional would itself be another closed vertex, absent in (5.1).

For a reparametrisation $\chi\mapsto(1+hM)\chi$, the logarithmic variation of $d^{16}\chi$ is $-h\,\mathrm{tr}_{16}M$. For example with the MSV derivative order, $F=-h\chi^*M\chi$ has $(F,\chi)=hM\chi$ and $\Delta F=-h\,\mathrm{tr}M$. The two conjugate contractions in $a,e$ each supply a half. This is the same weight as the two orders in the open self-sewing term of MSV (5.4) with its $1/2$, using the parity sign and graded exchange. A single order with the half kept, or a second independent integral over the interacting dual, is incorrect. In a change of integration variable the determinant multiplying sixteen saturated probe couplings supplies the opposite trace. A fixed local $\chi$ measure still requires the separately determined matrix relating this variable to the physical probe.

### Nonzero tree calibration

As a check displace the **disc** PCO, leaving $\mathcal G$ fixed on the sewing. Use the oriented ordered component of D406 §4, $a=e^{ix},j=e^{-ix}$ in the two-spinor plane, $A_0$ at 0, $\mathcal G E_0$ at infinity, $B_x[\xi(P)-\xi(P_{\rm old})]$ in that order and $c(a)c(j)$ in the closed factor. Relabelling the doubled points or reversing the generator requires the corresponding sign change. The $\eta$ at large $W$ gives $-(P-P_{\rm old})/W^2$, $B_x$ on the two closed $c$'s gives $2iaj W^2$, and the normalised exponential and spin factors give $\tau(a+j)/(2aj(a-j)^2)$ with $\tau=\sqrt8$. In this product the sign of $\mathcal G E_0$ is included. One can see the sign by taking $V(0)e^{\phi/2}S_\alpha(W)$ in that order, using (A.51) and the two factors $(a-W)^{1/2}(j-W)^{1/2}\sim-W$ from the closed exponentials. The trace uses the average of opposite fermion half charges. The plane wave is harmless at one null momentum. This gives the raw diagonal
$$
 -i\tau\frac{a+j}{(a-j)^2}\,\delta\langle P\rangle\,dx.
$$
The opposite puncture sees $\delta\langle1/P\rangle$ by inversion. Take equal weights on $e^{\pm ix}$ and move them to $e^{\pm i(x+\delta x)}$ with $\delta x=\varepsilon\sin x\cos x\,g(x)$, $g(x)=\sin x(1-4\cos^2 x)^2$ for $|\cos x|\le1/2$ and zero outside. This piecewise smooth deformation is away from the end collars. Both moments vary by $-\varepsilon\sin^2x\cos x\,g(x)$. One can first take small circles and use the zero modes. The disc ghost contraction with the dual has no singularity at either selected closed point. On the sewn long collar the other PCO is at the neck, separated from the Ramond spurious divisors (as in [D404](../d404/second-vertex.md)). No motion across a pole is used.

With the NS component $i/\sqrt2$ of (A.25) the integrated diagonal, stripped of the common closed coupling, is
$$
 \varepsilon\int_{-1/2}^{1/2}v^2(1-4v^2)^2\,dv=2\varepsilon/105,\qquad v=\cos x .
$$
For the generator with this positive diagonal the measure gives $-32\varepsilon/105$ in the same stripped units. The common extra $COO$ disc factor relative to the kinetic pairing is $\gamma\eta_c=-i g_c$ in [D404 §2](../d404/sign-bridge.md). Reversing the pullback reverses both variations. This is a deliberately separate calibration of a nonzero divergence. There is **no** such disc interpolation to add to the absolute answer when the tree section is held fixed.


## 3. Which level-zero term is actually projected?

Fix the disc charts (2.86) and define $q=q_2$ by $w_1w_2=-q$ as in (2.90). Use $\mathcal G=(X_0+\bar X_0)/2$ in the open R loop, the single doubled contour of (2.173). Leave it there throughout the propagator. For $q\in(0,1)$ one has the Schwinger form of MSV (A.11–13), with open-line factor $-g_s$ before stripping, and the self-sewing quotient from (5.4). The homotopy stripped of these constants is
$$
 H=b_0\mathcal G(1-P_0)\int_0^1q^{L_0}\frac{dq}{q},\qquad
 \{Q_B,H\}=\mathcal G-\mathcal G P_0 .
$$
Here $P_0$ projects the whole zero level, in the appropriate picture. The interacting sewing already satisfies $b_0\mathcal G P_0=0$. By §§1–2 the **boundary** kernel $\mathcal G P_0$ is exactly the interacting $\chi,\chi^*$ contraction. Nothing in it requires a sum over the omitted contractible blocks. At positive levels the $\mathcal G$ insertion cuts off ghost degeneracy at each fixed level, as explained by [Sen and Zwiebach](https://arxiv.org/pdf/2405.19421), p. 120. Changing the disc PCO as in the calibration would insert the elementary disc generator into this identity. Its upper endpoint pairs with the elementary-vertex boundary and its retained endpoint is the divergence in §2. Holding the disc PCO fixed leaves no additional generator term.

The interpolation from a second **closed puncture** PCO in the annulus interior to the **sewing** PCO of the R loop is different. Put the interpolation on the boundary of the elementary vertex at $q=1$, as allowed by MSV §2 and (5.1–5). It is an unprojected CFT evaluation including the full $\xi$ difference. The spin structure, reflection quotient and sign are those in [D404](../d404/README.md). No physical propagator ever carries $b_0\Delta\xi$ in place of $b_0\mathcal G$ in this choice. In particular a cutoff on $A_n$ in that elementary vertex is not a cutoff on the integrated Gaussian. The D406 half cannot represent an additional field determinant.

There is a simple way to derive the **horizontal** subtraction without continuing a regulated ghost trace to the boundary. Write $V$ for both PCOs at the closed insertion, $P$ for the sewn prescription. Use the same symbols with spin suffixes for their horizontal two-forms. In D404 real one-mark units and orientation $dt\wedge du$, at positive $q$ the BRST descent and spin sum give
$$
 P_R-V_R=d B_R,\quad P_{NS}=V_{NS},\quad V_{NS}+V_R=0.
$$
Indeed $B_R=F_t\,dt+F_u\,du$ with the order $B_{\parallel}(\xi_{\rm closed}-\Xi_R)$, so $d B_R=(\partial_t F_u-\partial_u F_t)\,dt\wedge du$. The comparison primitive at $q<1$ here is just a device for evaluating ordinary CFT forms. Its value at $q=1$ really is included as the wall.

For the transverse insertion the spin sum is (2.92–93). For the trace plus ghosts of (A.27), choose the local $X_0$ circles in the puncture coordinates with Schiffer contours outside them, so the two antighosts act on the raised states. These contours incorporate the change of coordinates of the circles. At one closed null momentum, every momentum dependence of this scalar trace contracts into $p^2$ because all ten directions are Dirichlet with no separation. In the trace part the only surviving term with two $c$'s at $p=0$ uses $\partial X$ on each side and is spin independent apart from the partition function. For a ghost pair put $B=c e^{-2\phi}\partial\xi$, $C=c\eta$ on the two sides. At $p=0$, $X_0 B=1$ in this order. The two $b$ terms in (A.11) give $+2$ and $-1$, respectively. The matter term $e^\phi G_m$ has a double zero with no compensating pole. An earlier draft wrongly supplied an extra $\eta$ from the BRST current here. The $c\partial\xi$ term has no constant either. On $C$ the only net two-$c$ term comes from $c\partial\xi$ and gives $c$ descendants by the $\partial\xi\,\eta$ pole. Its disc constant at $a$ with image $d$ is $c\partial c/(a-d)-c\partial^2c/2$. Thus only the identity times $c$ descendants can survive, also spin independent. The argument works in either ordering, including a local-coordinate admixture of $c\partial c$ from a pole. The odd spin has unsaturated matter zero modes. Jacobi's identity kills the remaining even-spin sum. This argument uses the regular coincident prescription, with separated unequal local radii before taking residues. It does not assert pointwise spin cancellation in the sewn section.

At fixed pre-sewing $\beta$ let $[\,]_0$ extract the constant in the coefficients in the basis $d\beta,dq/q$. In the NS channel this is precisely the spectral zero-level contraction since $(dq/q)q^{L_0}$ is the propagator dependence and the tree data are fixed. The same is true of the R **sewn** channel, where $[P_R]_0=0$. No Laurent expansion for an open R propagator with a different picture assignment has been assumed. It follows that
$$
 [P_{NS}]_0=[dB_R]_0,\qquad
 P_R+P_{NS}-[P_{NS}]_0=d(B_R-B_{R,0}) .
$$
The second equality uses the ordinary long-cylinder expansion of the **CFT** comparison primitive and $[dB_R]_0=d[B_R]_0$. For the regular contours of D404–6 these are power series at fixed finite stubs without logarithms in the coefficients in the indicated basis. In particular a change to geometric $u,T=\pi t$ before the projection is unsafe. The right side has no added boundary subtraction at $q=1$.

To make this explicit, with $x=2\arctan\beta$ the two actual Laurent one-forms from [D405](../d405/CHAIN.md) and [D406](../d406/SECOND-CHAIN.md) are
$$
 B_{R,0}=c\,\cot x\,(\cot x\,dx-\tfrac12\,dq/q)+j\,dx,\qquad
 (c,j)=(8,0),\ (12,4).
$$
They imply $[P_{NS}]_0=(c/2)\csc^2x\,dx\wedge dq/q$, in agreement with the physical eight net NS directions and the $3/2$ change of the two-open disc residue in [D391](../d391/VERTEX-2.md). The term $4\,dx$ has zero curl and survives on the elementary wall. Assigning it a second time to the lower endpoint would give a spurious constant. Integrating $d(B_R-B_{R,0})$ down to $q=0$ at finite stubs gives zero lower tangential remainder. At $q=1$ the outward orientation runs towards decreasing $\beta$ and cancels the $B_R-B_{R,0}$ part of the actual wall. The two matched sides must still be included.

At the $q_1=1$ join the R prescriptions on the two sides agree. The jump is a **disc NS** PCO transition, with the NS self-sewing untouched, so its $dq/q$ coefficient has the ordinary NS level projection. On the double-sewn side the same argument applies with $B_R+B_{NS}$ for the change from $V$ to the side prescription, holding $q_1$ fixed. Projection on the separating NS leg acts independently. At its exceptional auxiliary endpoint the R **loop** kernel still obeys $b_0\mathcal G P_0=0$ for any external state. This agrees with [D406's direct auxiliary calculation](../d406/EXCEPTIONAL.md). For the regular charts and shapes tested there and in D405–6 the lateral integrals cancel the enhanced endpoint terms of the central region. One may take the long-strip limit at fixed stubs before removing the stubs along either of those paths. No extra R transition is needed at the shared side, and no second subtraction on the unprojected wall.

## Limits

The result is specific to the single, coincident D(−1) open ground complex in fixed-source perturbation theory. It also applies to ordinary insertions with other external states in that complex because the Gaussian identity did not restrict $I$. A stretched line with $G_0^m\ne0$, a different interacting picture space, or changing the background operator before inserting the source requires a fresh argument. A freely added closed countervertex would evade these kernel tests but is not part of the fixed MSV vertices. Neither the physical field redefinition of the retained sixteen coordinates nor its common finite scalar follows from this calculation. See [the decision](README.md) for what remains. No specialist has checked the argument.

Run [check_ramond.py](check_ramond.py) for the finite graded complexes, Gaussian, residual transformation, compact tree calibration and Laurent orientation checks. These verify the algebra. The identification of the elementary and propagating cells is the analytic argument above.
