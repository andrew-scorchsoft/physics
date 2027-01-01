# D407 · The subtracted translation, rigid gauge and auxiliary discs

1 January 2027, OpenAI Codex. I computed these residues with the proposed answers visible. There is no fit to a soft amplitude. The question is whether the marked NS field integrals hide a finite scalar in the two-closed, one-open (CCO) subtraction. [D404](../d404/LEDGER.md) used numerical displacement densities, [D406](../d406/BOSON-MEASURE.md) tested individual source jets. Here I reduce the full CCO **minus** the current on the full CC to a dual insertion and evaluate the two ghost completions analytically. The tests that could kill this reduction are a residual current at the lower cut, a non-integrable double end or a nonzero spectator term away from the cut.

Use [Agmon et al.](https://arxiv.org/pdf/2205.00609) §§6.1–3 and Appendix C, [Agmon's thesis](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content) (2.1–22), (2.69–90), §§2.5–6 and (A.7–13,26–28), [Sen](https://arxiv.org/pdf/2104.11109) §4 and [Barman et al.](https://arxiv.org/pdf/2606.06596) §6.8 for the gauge-parameter method. The last paper has different matter and PCO normalisation. [MSV](https://arxiv.org/pdf/1907.10632) §2 supplies the gluing and descent. All signs below use the [D404 phase and surface calibration](../d404/sign-bridge.md) and its real insertion units $S$. The $-1$-picture translation is $W=c e^{-\phi}\psi$, the auxiliary is $U=c\partial c e^{-2\phi}\partial\xi$, the gauge state and its dual are $\Lambda=c e^{-2\phi}\partial\xi$ and $K=c\partial c\eta$.

## 1. Which derivative to take

Write $W_0=A s(X+\varphi)$ for the leading action with physical closed wave $s$ and translation normalised by (2.18). A translation of $X$ has the same action as a translation of $\varphi$. Thus for the convention $d\varphi=f\,dX$ of the change of integration variables at the origin we require

$$
 f_1{}^\mu{}_\nu\,\partial_{\varphi^\mu} W_0
 = \partial_{X^\nu}W_1-\partial_{\varphi^\nu} W_1
 \quad(\varphi=0).
$$

This is (2.15–16) of the thesis. The plus in (C.10) and the subtraction in (C.11) in the 2022 article cannot both implement (C.12) with $f_0=1$. Use the thesis sign throughout. Differentiate against **labelled** waves at $p,k$. The scalar $s\partial_\nu s$ gives $i(p+k)_\nu$ once. In general a transverse tensor in (2.19) has to be kept, even for a scalar. The $p^\mu p_\nu$ term has vanishing trace. We compute the coefficient of first degree in $p,k$ together, keeping the transverse projectors fixed (scale their reference vectors inversely). Do this **after** cancelling the full two-point amplitude, including its massless closed pole, initially at generic invariants by analytic continuation. All remaining open-end contractions at this degree are regular in the momenta. An axion at the marked end in its canonical $(-1/2,-1/2)$ picture contains a momentum already and gives no such trace. The leg testing the map can be an NS scalar or the canonical axion, since only its on-shell one-open coupling enters.

## 2. Cut before changing picture

Take a symmetric average over the two sides in each CO, independently. In the doubled plane retain the disc-circle zero mode, with distinct small radii. The CO coupling to $U$ is side-odd and zero after averaging, for both NS scalars (directly the $\eta$ term in (2.76), or reflection exchanging the two raised halves of the symmetric ghost-completed state). A canonical RR CO has no spare PCO and no $\eta$ for this purpose. At the ordinary NS puncture the only remaining CO coupling at level zero is to $W$, proportional to momentum. This is a statement about the **linear functional**, so it also holds inside a factorisation. It does not set an averaged *ratio* of ghost couplings to zero.

At fixed $L=\alpha\lambda$ and finite $\alpha$ cut each open sewing at its own $q=\epsilon$. Take the constant part as $\epsilon\downarrow0$ in these local parameters. A propagating $q^n dq/q$ gives $1/n$ for $n>0$ and zero for $n=0$. With two cuts apply this separately. This implements the positive-level propagator and leaves the exceptional inverse of $U$ to be added separately. In CCO such an exchange always meets CO and vanishes in this average. For the spectator, an isolated cubic with two spectator states has ghost numbers $0+0$ or $0+3$ and cannot couple to a propagating $U$. Other such exchanges meet CO. This also explains why averaging **after** combining mismatched one-sided graphs would be wrong.

On the whole cut CCO disc move the extra PCO to $W$, retaining one on each NS closed state. Use this as a comparison section including inside the propagating cells. Its horizontal form is the translation current of (2.158–61) multiplying the two-closed form. At each fixed $y$ integration along the entire real boundary gives $\sqrt2\pi i(p+k)$ for $W'=-W$. Indeed the current has poles at $i,iy$ with residues $p/\sqrt2,k/\sqrt2$ and opposite residues at the images. The antighost on $W$ kills the term without $c$. Keep the complete other tangent, including any motion of closed local coordinates. This step also transports a closed degeneration, since the same closed pair and its local coordinates appear on both sides. Use the same analytic continuation at $y=1$ as for CC. At this end no PCO change between CCO and the current section is necessary.

The actual cuts depend on the position of $W$. At fixed stubs, the omitted part projects to $y=O(\epsilon)$ or smaller, by the separating plumbing maps (in the double collar $y$ is proportional to the product of the parameters up to bounded factors). The integral of the absolute value of each current kernel $y/(x^2+y^2)$ or $1/(1+x^2)$ is $\pi$. At degree zero in the momenta, the CC density is regular at $y=0$. In the single-CO sewing it has no negative level and the $dq/q$ term is proportional to $p\cdot k$. Thus replacing the cut boundary integration by the full one gives no constant error at first degree. The difference between $\lambda^{-2}$ in CC and $L^{-2}$ in a leading CCO chart cannot shift this term. Logs multiplied by $p\cdot k$ enter at higher degree. This argument does not discard a closed pole by taking its zero-momentum numerator separately.

For the difference between the actual and comparison sections use $X=\{Q_B,\xi\}$ on the cut surface. The Ward identity gives the boundary integral of a single $\xi$ difference with the remaining tangent. Internal interfaces cancel against the assigned vertical segments. In this disc calculation a pure two-vertical corner vanishes. CCO starts with five $c$'s and has at most one remaining $b$ from a PCO. That leaves at least four on the sphere. No PCO needs to cross another insertion to define the difference. On this genus-zero double the small endpoint circles and the separated cubic points avoid the collision divisors. One must include the exterior at $q=\epsilon$ before removing any state. Equivalently, for a component proportional to $q^n$, the radial derivative integrates to $1-\epsilon^n$ times its coefficient, cancelling the change at $q=1$ exactly for every positive level. This includes the weight-one states and their BPZ duals, irrespective of their separate first jets. The CFT expansion at the cut converges for fixed stubs. No estimate that discards positive levels at the *upper* seam has been made.

At the lower cut the isolated CO keeps its PCO. Its only nonzero projection is the physical $W$ coupling computed above. There is no $b_0$ on the line whose normal tangent was replaced by the vertical displacement. The other disc therefore contains the **dual**
$W^*=c\partial c e^{-\phi}\psi$ and the original $W$. This is the difference between the two derivatives sought in Appendix C. In particular, simply putting two Siegel states on the surviving disc would not even have the right ghost number. The remaining disc is COO, including its own cubic collars. In either ordering the surviving source on it is evaluated at degree zero, since the CO partner already supplies a momentum.

## 3. The actual paired residues

Rotate the COO punctures $-\beta,+\beta$ by $z\mapsto(z+\beta)/(1-\beta z)$, so that the dual is at zero and the field at $x=\tan u$, $u=2\arctan\beta$. The closed punctures are $a=i,d=-i$. Rotations change the phase of the disc circle, leaving its zero mode unchanged. The dual's coordinate radius in (2.86) becomes constant, independent of $f(\beta)$. The small constant rescaling to join the cubic chart exactly can be taken throughout, as in [D405](../d405/CUTOFF.md) §3. The second radius is proportional to $1+x^2$. We use the real projective line through infinity.

Take $X(y)$ about $a$ and the insertion $\xi(x)-\xi(t)$, with $t$ averaged about $d$. Write $Q(h)=1/(x-h)-1/(t-h)$ for the contraction with $\eta(h)$, unrelated to the BRST charge. The only contributing PCO terms are $b e^{2\phi}\partial\eta+\partial(b e^{2\phi}\eta)$ by $c$ counting. They act by $\mathcal D=\partial_y+2\partial_h$ before setting $h=y$. With $B_x$ acting on the field, the $bc$ factor for either dual pair is

$$
 K_0(y)=-\frac{(a-d)a^2d^2}{(y-a)(y-d)y^2}.
$$

Here the pair labels are $(W^*,W)$ or $(K,\Lambda)$. Strip off the overall sign from ordering the open states, restored below. Put $E=\langle e^{2\phi(y)}\prod_j e^{q_j\phi(z_j)}\rangle$, i.e. multiply all differences to minus the product of charges. The closed matter term has charges $-1,-1$ at $a,d$. Each closed ghost term has $-2$ at $z$ and $\partial\xi(z)\eta(w)$, with $(z,w)=(a,d),(d,a)$. The open charges are $(-1,-1)$ or $(0,-2)$ respectively. The disc residues of $\mathcal D(K_0 E R)$ use the following $R$ factors:

| Pair | Matter | Closed ghost |
|---|---|---|
| $W^*,W$ | $Q(h)$ | $-Q(h)/(z-w)^2+Q(w)/(z-h)^2$ |
| $K,\Lambda$ | $Q(h)/x^2-Q(0)/(x-h)^2$ | $-\det[v(h),v(w),v(0)]$ |

Here $v(h)=(Q(h),-(z-h)^{-2},-(x-h)^{-2})^T$. These are the ordered $\xi,\eta$ Pfaffians. Include the closed matter contraction $1/(a-d)$ in the gauge entry. For the translations leave the matter fermions separate. The second ghost term has a simple $bc$ pole. Writing its pre-derivative expression as $k(y)R(h)/(y-a)$ with $R(a)=0$, the answer is

$$
 k(a)\left[\tfrac32 R''(a)-R'(a)/(a-d)\right]+2k'(a)R'(a).
$$

The subtraction follows because $1/(y-a)$ has constant $-1/(a-d)$ in the disc coordinate $(y-a)/(y-d)$. Likewise $Q(d)=1/(x-d)+1/(d-a)$. Omitting either changes the answer. With the usual $1/\sqrt8$ kept outside, the residues are

| Pair | Matter factor | Ghost at $a$ | Ghost at $d$ |
|---|---:|---:|---:|
| $W^*,W$ | $1/x$ | $i(x-i)/[2x(x+i)]$ | $i(x+i)/[2x(x-i)]$ |
| $K,\Lambda$ | $i/(2x^2)$ | $(-3ix-1)/[2x^2(x+i)]$ | $(-3ix+1)/[2x^2(x-i)]$ |

For the translations, the four-fermion Pfaffian with symmetric tensor $P$ is
$i\operatorname{tr}P\,I/(2x)-2ixP/(1+x^2)$. Each ghost term multiplies $-I/x$ from the two open fermions. For A.28 use $P=\sqrt8 e$ with trace eight and no ghosts. For A.27 use $P=I$ with trace ten and both ghosts. The opposite PCO choice gives the same entries after summing the ghosts.

The translation conversion is $-2/(8i)$ on these stripped factors. In detail the closed NS coefficient $i/\sqrt2$ and polarisation $1/\sqrt8$ give $i/4$. With the tangent running along increasing $x$ this multiplies the displayed product for the **inverse** coordinate response $d\varphi/dX$. Equivalently, the lower cut has the opposite orientation to the $q=1$ edge and (2.16) subtracts the open derivative. The CO partner coefficient cancels on dividing by the same $\partial_\varphi W_0$. The $W$ kinetic residue is $+1$ in raw units, $\langle W|c_0|W\rangle=-1$. A check on the sign in the original upper chart is (2.163)'s coefficient of the power divergence for two NS legs and (2.164)'s for the two mixed assignments. Their sum is $-4\sqrt2 L i(p+k)$, divided by $2\sqrt2$ for the single-labelled response. This check uses only the power term. The finite term here comes from the paired computation. Thus in $S$ units the matrix densities per $dx$ are
$$
 F_{28}=-I/x^2+P/[2(1+x^2)],\qquad
 F_{27}=-3I/(2x^2)+I/(1+x^2).
$$

## 4. Rigid gauge factor

Use the coincident spectator prescription, (2.6–9), (2.133–43), with the order $\Lambda_{12},K_{21},\Lambda_{11}$. The gauge-angle derivative divides the gauge volume with a **plus** correction because the physical angle has fixed period and the integration variable is the string-field angle. In the reference section put one $X$ on each $\Lambda$ and the remaining one on the closed insertion. $X_0\Lambda$ is the identity up to the convention for $\partial\xi c$ versus $c\partial\xi$. In the ratio to the cubic this convention cancels. The reference horizontal form vanishes even for A.27. Fix the closed point and $K$ by projective symmetry. Both moving identity sites have zero derivative, and the only surviving local-coordinate change on $K$ is proportional to $b_0$. Two such changes vanish. This argument avoids assuming that a ghost-completed closed operator has no $\xi$.

Use the same cut comparison as in §2. Pure double vertical terms now have six original $c$'s. The CO–OOOO end vanishes since at zero momentum the averaged CO has zero ground-state functional. On each COO–OOO end move the cubic PCO onto a $\Lambda$ in the pair first. Its vertical term vanishes on projection: with a $(K,\Lambda)$ pair the third ghost number must be one, and both $W$ and $U$ leave too many $c$'s without a $b$ on that cubic. For two $\Lambda$'s ghost number four is absent at level zero. This leaves the identity on one member of the pair. The other survives as a primary at the node. If both were $\Lambda$'s, the remaining $\xi$ at that site has regular OPE with $\Lambda$, so its endpoint also tends to the node. Thus the second move gives exactly the $(K,\Lambda)$ row of §3. The two possibilities with $K$ in the cluster put the external $\Lambda$ at $-\tan u$ after rotating $K$ to zero. The third puts it at $+\tan u$. The oriented multiplicities are $-1,-1,+1$, with no extra Koszul sign from the even $\Lambda$. This is the cyclic sum of (2.140–42) in a cut where each shifted PCO is accounted for.

Normalising to the bare ordered cubic, the gauge contribution has the opposite sign to the stripped translation response. For the ordering $B_x(\xi(x)-\xi(t))X(y)V$ followed by the two open states, moving $B_x$ through $K$ instead of $W^*$ gives one minus ($K$ odd, $W^*$ even). This is offset by the odd exponential interchange in the $W$ pair. To fix the global sign use the three orientations above and the denominator $-1$ in the ordering of (2.50). In particular the raw transverse integral has sign $-1$ times $\int dx/x^2$ as in (2.140–43), hence the ratio is positive. The two densities per $dx$ are therefore
$$
 Y_{28}=1/x^2,\qquad Y_{27}=3/(2x^2)-1/(1+x^2).
$$
No integration over propagating rigid ghosts has been added to this. The exceptional $CO$–OOOO exchange is absent in the symmetric choice. Its positive-radius logarithm is separately zero by [D404](../d404/review-ledger.md).

## 5. The cubic ends and the auxiliary Gaussian

The remaining check is uniformity when the paired open points approach one another. In the cubic chart (2.81–85) the other PCO is at $t=(\beta+i\sqrt3\beta)/(1-i\sqrt3\beta^2)$ in the rotated frame, or its reflection. Thus $t=O(x)$ with $t/x$ finite and nonzero as $x\to0$. The dual radius is proportional to $2\beta/(1+\beta^2)$, giving $\partial_x\log\rho=1/[x(1+x^2)]$. The $b_0$ term of the tangent on the dual **must** be retained. Replacing the fixed double $c$ by the two single $c$'s at zero and $x$ multiplies the $bc$ block by $x(1+x^2)y/(y-x)$. Consequently the full block is

$$
 K_0(y)\left(1-\partial_x\log\rho\;x(1+x^2)y/(y-x)\right)
 = -K_0(y)x/(y-x).
$$

On fixed small circles about $a$, this supplies $O(x)$, including after differentiating in $y$. In §3 now $Q(h)=O(x)$ near $a,d$, and $Q(0)=O(1/x)$. For translations the exponentials give at worst $1/x$, the fermions $1/x$ and the Pfaffian $O(x)$. For the gauge pair the exponential block is bounded, the matter Pfaffian is $O(1/x)$, and the ghost determinant is $O(1/x)$ by expansion in its last column (the $1/x^2$ entry multiplies an $O(x)$ minor). The density is bounded in both cases. This proves that the remaining cubic collar contributes $O(1/L)$ and no double logarithm or constant. The same estimate holds at the reflected end. In a double cut any positive powers of the first parameter multiplying a possible simple log in the second disappear under the iterated finite part. One can take the cuts in either order with the labelled degeneration faces kept separate. This is why a single descendant of [D406](../d406/BOSON-MEASURE.md) cannot be counted as an additional determinant here.

For completeness, in the $U,U$ vertex $B_x$ produces $(\partial c-2xc/(1+x^2))(x)$ next to $c\partial c(0)$. With $X_0$ on both closed halves the matter result per trace is $m=2i/[x^2(1+x^2)]$. It is the product of $-2x/(1+x^2)$, $(ad(a-x)(d-x))^2/[(a-d)^2x^4]$ and $a^{-2}(d-x)^{-2}-(a-x)^{-2}d^{-2}$. For the ghost terms one half collapses to the identity. For $w=a,d$ apply the residue formula of §3 with $a$ replaced by $w$ and
$$
 k(y)=\left(\partial_x-\frac{2x}{1+x^2}\right)
 \left[-\frac{(w-x)w^2x^2}{y^2(y-x)}\right]\frac{y^4(y-x)^4}{x^4},
 \quad R(h)=\frac1{h^2(w-x)^2}-\frac1{(h-x)^2w^2}.
$$
This gives $g_a=-2i(1+2x^2)/[x^2(1+x^2)]$ and $g_d=-g_a$. The relative sign in $10m-g_a+g_d$ uses $-\Lambda_a(c\eta)_d+(c\eta)_a\Lambda_d$ and the odd interchange of $\eta$ with $c$. The common multiplier is $1/(16i)$ including $P_U=-1/2$, the self-contraction quotient and the surface phase of D404. Thus
$$
 U_{28}=1/[x^2(1+x^2)],\qquad U_{27}=U_{28}+1/(2x^2).
$$
The auxiliary self-contraction on the adjoining cubic uses CO averaged at zero momentum, so that its degree-zero source begins at positive level. In the $x$ coordinate the cubic data, including logarithmic radius derivatives, are independent of the stub scale. Its possible $dx/x$ term is precisely the absent CO ground functional. The integral there is $O(1/L)$. A pure vertical $U,U$ move cannot saturate the six $c$'s. The three-$U$ cubic also vanishes. With a single side choice the CO shift times the auxiliary tadpole must be combined with the opposite side interface as in [D406](../d406/EXCEPTIONAL.md). For a Gaussian $-(K_0+s k)U^2/2+(T+s p)U$ and density $1+s j$ the logarithmic derivative is $j-k/(2K_0)+Tp/K_0$. A shift or rescaling of $U$ therefore cannot be counted a second time. Here $p=0$ in the independent symmetric average.

## Decision

On $u_0<u<\pi-u_0$, $u_0=2\arctan(1/(2L))$, the two integrals of $dx/x^2$ and $dx/(1+x^2)$ are $2L-1/(2L)$ and $\pi-2u_0$. Through constant order the results in $S$ are

| Mark | $\operatorname{tr} f_1$ | Rigid | Auxiliary |
|---|---:|---:|---:|
| Transverse | $-20L+4\pi$ | $2L$ | $2L-\pi$ |
| Normalised A.27 | $-30L+10\pi$ | $3L-\pi$ | $3L-\pi$ |

These are the NS rows of D404 obtained by a cut-disc subtraction. As a local check add the projected Ramond wall densities in [RAMOND](RAMOND.md) using $dx=(1+x^2)du$. Before integration the four terms sum to $-5\,du$ for A.28 and zero for A.27. The odd coordinate integral and pair terms remain separate. They use the actual cohomology duals with the local positive-level prescription, the symmetric CO average and the spectator definition. The residue calculation is insensitive to the tested $f$ profiles and applies before choosing an ordered or joint large-stub path. [Executable checks](check_boson.py) verify the Pfaffian residues, cubic antighost, auxiliary determinant and trace arithmetic. No specialist review.

What remains open here is the global replacement of an integrated retained-field density by its local translation Jacobian. Equation (C.7) assumes such transport. [D404 BLOCKS](../d404/BLOCKS.md) gives sufficient hypotheses for using the local derivative in the multiplicity increment instead. The calculation determines that derivative and the two additional NS factors, without proving a general quantum background-independence theorem. It says nothing by itself about a Ramond measure anomaly or the physical D3 half-order.
