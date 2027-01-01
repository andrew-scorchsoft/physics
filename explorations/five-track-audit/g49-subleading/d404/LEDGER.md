# What survives in the one-insertion sum

1 January 2027 · OpenAI Codex. [Exact checks](check_ledger.py), [normalisation](sign-bridge.md), [residues](RESIDUES.md). I use [Agmon's printed equation numbers](https://nrs.harvard.edu/URN-3:HUL.INSTREPOS:37375763) and the [pinned D392 comparison](https://github.com/andrew-scorchsoft/physics/tree/46e3c360de93284358267e924c78ec9a4e1216db/explorations/five-track-audit/g49-subleading/d392). I distinguish calculations in this review from rerunning a previous contraction engine. Neither is specialist validation.

## Spectator determinant

**Four open insertions, (2.124–131), (2.145–153).** Use $d\log R$ in (2.151), $R=g_2g_4/(1-x)^2$. A real conformal map from an upper half-disc into the upper half-plane at a finite real puncture has a strictly positive derivative. Use $-1/z$ at infinity. The printed transition functions cannot all be valid. In particular (2.128) on p. 129 lacks the collision-distance factors required by the order $\alpha^{-3}$ in (2.131). The first $g_4(\alpha^2)$ in (2.131) should label $g_2$. The contour uses $(z-1)$ near puncture 1 in (2.146–147), instead of the printed $(z-x)$ there, by differentiating (2.130) at a fixed puncture.

Set $r=(4\alpha^2-q)/(4\alpha^2+q)$. Equations (2.82),(2.124) give $z'=(r z''-1)/(z''-r)$ and (2.125) gives $z=1-r/z'=y/(1-rz'')$, with $y=1-r^2$. Thus $y=q/\alpha^2-q^2/(2\alpha^4)+\cdots$, different from (2.126) beyond leading order. For the opposite ordering exchange $0,y$ by using $(z-y)/(1-y)$, so $x=-y/(1-y)$. A negative plumbing parameter is unnecessary.

Differentiating gives the radii in the first channel in order $0,1,\infty,x$, in units of $1/\alpha$,

$$
 (|x|/\sqrt{1-x},\ \sqrt{1-x},\ 1/\sqrt{1-x},\ |x|\sqrt{1-x}).
$$

Apply $z\mapsto1/(1-z)$ and its square, transforming the radii as tangent vectors. With $x$ the new position each time,

| Channel | $\alpha g_2$ | $\alpha g_4$ | $\alpha^2R$ |
|---|---|---|---|
| s | $\sqrt{1-x}$ | $\lvert x\rvert\sqrt{1-x}$ | $\lvert x\rvert/(1-x)$ |
| t | $\lvert1-x\rvert/\sqrt{x}$ | $\lvert1-x\rvert\sqrt{x}$ | $1$ |
| u | $\sqrt{(x-1)/x}$ | $\sqrt{x^2-x}$ | $1/\lvert1-x\rvert$ |

At $q=1$ the three intervals run from $u_-$ to $s_-$, $s_+$ to $t_-$ and $t_+$ to $u_+$. Here $s_+=y$, $s_-=-y/(1-y)$, $t_-=1-y$, $t_+=1/(1-y)$, $u_-=1-1/y$, $u_+=1/y$. Thus $R(u_-)=R(s_-)$, $R(u_+)=R(s_+)$ and $R(t_-)=R(t_+)$. The product of endpoint ratios is **one**, exactly. Any nonsingular positive interpolation has integral zero. This checks (2.151) under compatible real local radii. It does not construct the rest of the superstring cycle.

Separate principal logs of two negative derivatives at the lower $t_+$ endpoint instead contribute $-2\pi i$. This reproduces (2.152) but cannot be the integral of the smooth real differential. The $CO$ auxiliary coupling also reverses with the side chosen. Neither the $-2\pi$ of (2.153) nor the $-\pi$ implicit in (2.155) survives these tests.

**Remaining spectator vertex.** The three signs $-,+,-$ in (2.140–143) give raw $-\tfrac12\int(1+\beta^2)\,d\beta/\beta^2=-2L+1/(2L)$. After the external ordering in (2.50) this gives $Y=2L+o(1)$. The two parts of a PCO path can redistribute a term proportional to $L f'$. Their sum is the diagnostic. See [independent finite-chart test](check_spectator.py). For (A.27) I retain the D391 VERTEX-2 and D392 BLIND-XMAP contraction $\tfrac32\csc^2u-1$ per unit $du$, checked by rerun. That last input has numerical support, without a general exact derivation here.

The script sets $\rho=1/(2\alpha^2 L)$, $c=\beta+L f$, $c'=1+L f'$. In the chart with spectator at $-\beta$, the other two open positions are $\beta\pm\rho(1+\beta^2)/(1\mp\rho c)$. It differentiates the exact local germs before taking $\rho$ small. The $bc$ polynomial comes from the velocity times $b_{-1}$ and logarithmic derivative times $b_0$ on each state in (2.139). The $\eta,\xi$ determinant takes its first row from the endpoint difference and the other rows from $-1/(x-y)^2$. The two moves are explicitly ordered. In the second cyclic assignment they give $-(1+\beta^2)/(2\beta^2)-(c'-1)$ and $c'-1$ at the tested points. This does not justify discarding one move uniformly.

## Bosonic change of variables

The one-$\phi$ current is specified in [the phase check](sign-bridge.md). Write $P=i(p+k)$ and $E^\mu=i[e^{\mu\nu}(p) k_\nu+e^{\mu\nu}(k)p_\nu]$. Differentiate (2.19) against two labelled waves. The cross derivative of $(a+b)(ma+nb)$ is $m+n$, so (2.56) counts the two terms twice. In (2.20) the unit-trace tensor is $e/(2\sqrt2)$, not the unit-norm $e$ of (A.28). With a full disc subtraction $R=a_{CCO}-\sqrt2\pi P D_2$, the map is $R/(2\sqrt2)$ in real units before tracing. For the transverse vertex the common-side computation gives

$$
 R=-4\sqrt2 L P+4\pi E,\qquad
 \operatorname{tr} f_1=-20L+4\pi.
$$

Here the crucial input is the absence of a further constant times $P$. This goes beyond literal (2.55),(2.172). In the D391 BLIND-MAPS calculation with two real dilatons, the two possible wall constants are $\mp4\sqrt2\pi P$. The two-point vertex minus the full disc gives $\pm4$ in those units, multiplying $\sqrt2\pi P$. With a real axion partner the side-odd wall and the auxiliary exchange cancel instead. Switching sides in only one of these pieces creates a false constant. Adding (2.161),(2.163),(2.164) also cannot produce the asymmetric extra term in (2.165). Thus the frozen audit's two alternatives retaining a $\pi$ or $\pi/2$ offset were tests of printed inputs, not corrected map coefficients.

A separate reconstruction from the subtracted displacement densities of D392 BLIND-XMAP uses $x$ real outside $(-1/L,1/L)$. The wall coefficient acting on a test momentum is $-1/x^2$ times the identity plus $\Pi_p/[2(1+x^2)]$ for $\Pi_p=\sqrt8 e(p)$, and $-3/(2x^2)+1/(1+x^2)$ times the identity for (A.27). The two integrals of $1/x^2$ and $1/(1+x^2)$ are $2L$ and $\pi+O(1/L)$, and the traces are ten and eight for the identity and $\Pi_p$. This gives the second answer $-30L+10\pi$. The input densities are supported by prior numerical Wick contractions rerun here. The traces and integrations are elementary. At distribution level $\int iP_\nu x^\mu e^{iP x}\,d^{10}x=-(2\pi)^{10}\delta^\mu_\nu\delta(P)$ checks the sign. This test assumes further derivatives of momentum delta functions cancel. [A separate argument](BLOCKS.md) proves the restricted increment claim without a polynomial truncation and states the necessary regularity assumptions. In D392 PHI-RULE the two-$\phi$ check first missed an endpoint, then included a separately evaluated neck segment. Its remaining finite-cut residual and assumptions are recorded in [the run log](REPLAY.md).

## Fermionic change of variables and the pole

For $\theta=(1+h_1)\hat\theta$, (2.24) gives $1-\operatorname{tr}h_1$ at first order. The sign in (2.31) is wrong for the map of (2.27–30). Equations (2.33–34) also drop the factor of sixteen present in (2.65–66). Equivalently integrate the sixteen Grassmann sources with a correction $1+r$ in each coupling. The coefficient is $\det(1+r)=1+\operatorname{tr}r+\cdots$ since $h_1=-r$. This checks the Berezin sign independently of the value being matched. One cannot flip (2.31) in isolation. The opposite signs used in (2.57) and (2.64) compensate the determinant sign in the reported row. As D392 REVIEW-CLOSURE notes, the half-factor in (2.60),(2.62) must be distinguished from the matrix printed in (2.64). The factor of two in matching the closed disc also matters. In real phase units $|A|=2/\pi$, so (2.62–64) cannot use $1/A=\pi$. The $4I$ in (2.181) is compatible with half the two-point normalisation. Neither the literal (2.174) leading positive $i\pi u^\alpha L^2$ nor its sum with the logarithmic (2.176) gives the negative sign of (2.177). The repair uses the combined bulk, vertical and exchange calculation.

The physical polarisation for a dilatino with momentum $k$ is $u_\mu=\gamma_\mu\lambda-k_\mu\not{\ell}_k\lambda$, $\not k\lambda=0$, $\ell_k\cdot k=1$. The bare (A.34) fails (A.31) by $2 k_\mu\lambda$. Gamma contraction gives eight instead of ten. The script checks this in a complex Euclidean Clifford basis with a null vector, the projection onto a 16-dimensional chirality and the rank of the pole matrix. D392 BLIND-RWALL's withdrawn dilatino calculation is excluded. The same issue has no bearing on its NSNS wall.

In the units of D392 PHYSICAL-DISC §§2–3 the physical half-disc with a transverse source has finite matrix
$-3/2-\ell_p\cdot k+\not{\ell}_p\not p/4-\not p\not{\ell}_k/4$ at the small-invariant extraction. The second vertex and axion give $-3/2-\not p\not{\ell}_k/4$. A checked example of the former scalar part has bulk $L^2-5/2$, vertical $-L^2$ and exchange $+1$. Moving one PCO instead gives $-1/2,0,-1$ in the corresponding other-side arrangement. Both have scalar $-3/2$.

Subtract the matching two-point term, keeping the physical closed-channel pole. The $\ell_k$ dependence cannot be a local diagonal response to the source at $p$. By the Clifford relation its sum with the two-point $\ell_k\cdot p$ term is the displacement term. In the $N$-leg sum $\sum_{p\ne k}\not p\not{\ell}_k\lambda=-2\lambda$, precisely the part already in the pair term. Independently, the closed ghost-completed dilatino drops this dependence in the rerun. In contrast $\not{\ell}_p\not p$ belongs to the source leg itself. A common field redefinition in both terms of (2.27) cancels out. Removing the pole only in the first calculation would be a change of subtraction.

The resulting inputs in this convention are $(\pi/4)\operatorname{tr}_{16}(2I+\not{\ell}_p\not p)$, $(\pi/4)\operatorname{tr}_{16}(2I)$ and $(\pi/4)\operatorname{tr}_{16}(2I)$ respectively. The script obtains pole rank eight and trace sixteen. Thus the dilaton entries are $12\pi,8\pi$ and the canonical axion contributes $8\pi$. The scalar $2I$ needs the full spin-field amplitude. I verified the earlier engines and the linear algebra, without an independent analytic reconstruction of every spin-field integral. A common constant shift could evade all representative comparisons.

## The axion control

The closed canonical RR representative $D_+$ at $(-1/2,-1/2)$ has a single PCO. Replacing it by a vertical $\xi$ leaves two $c$'s for one $b$, with no $\eta$ source. The one-point annulus face vanishes. This conclusion is **picture dependent**. In D392 AXION-TWO-WAYS the potential representative starts at $(-3/2,-1/2)$, and $D_-$ raises the other half. The independently checked trigonometric sum of the two *imported* spin densities is

$$
 -16\cos^4(u/2)-16\sin^4(u/2)=-8(1+\cos^2 u).
$$

It integrates to $-12\pi$ and the fermionic map rises from $8\pi$ to $20\pi$. The side piece pairs with the auxiliary tadpole. The other three entries and $c$ are zero in this comparison. Keeping only spin 2 would shift the total by $6\pi$. There is no general odd-spin zero for the RR test. The rerun checks a redistribution, including its shape, with two methods sharing a neck engine, some calibrations from dilatons, and (2.168) used in common. It does not fix their shared constant. The $D_-$ choice requires a compensating return at the closed degeneration, treated by analytic continuation in that calculation. No global off-shell $D_-$ chain was tested. Only $D_+$ enters the table below.

## Interface inventory

* The spin sum kills the ordinary coincident on-shell annulus density with both PCOs on the transverse state. The same conclusion for the second state uses the matching horizontal prescription, tested in the earlier calculations. The open propagator prescription for $L_0=0$ omits the propagating translations and their fermionic partners. The NS residue used to set the scale precedes this deletion. It is **not** an extra row. The self-contracted $U$ survives separately. The three-$U$ disc (2.99–100) has six $c$'s and at most one $b$ from the single PCO, so the double-propagator term in (2.116) is zero. The neutral brane has no charged open modes. The rigid $\zeta^2$ gauge factor enters through the spectator, as on p. 75. The empty surfaces and a field-independent normalisation affect the constant term only. Another closed leg on the annulus or a third on the disc raises the perturbative order.
* On the $CO$–$(O)$ side use $J_s=\int dt\sum_{\nu=2}^4(-1)^\nu P_\nu\partial_{p_o}\log\vartheta_\nu(p_o)$ as in the frozen §08. In raw ordering the two edges give $+2\pi J_s$, the opposite of (2.98). The $-1/(2u)$ pole cancels by the spin sum. The printed (2.109) has the wrong parity. The corrected left side uses $-E^2$ in place of $E$ with the right side unchanged. With $a_{CO,U}=-2i$, the auxiliary tadpole supplies the opposite edge after translating the open annulus and disc factors together (sign bridge §§2,5). This test is on the matched side parametrisation. It is a cancellation of different graphs, not a second copy of the central curve.
* At $q_1=1$ between $C(RR)$ and $CO$–$O(RR)$ the cubic NSRR disc has picture sum $-2$. No extra PCO belongs to it. The same closed puncture and self-sewing contour can be used on both sides. At the outer $q_2=1$ interface of $CO$–$(O)$ with $CO$–$O(OO)$ the compatible Möbius chart keeps $t$ fixed, so only $B_u$ pulls back. The reduced open description has $c\partial c$ with no $b$ on a pure vertical move. This argument does not set $dt$ to zero on the central curve.
* With a shared PCO the successive $\xi$ differences telescope, also under a linear contour average. A pure two-vertical NSNS corner has two $c$ and no $b$ on the double. The [spectator review](review-ledger.md) gives analogous counts for the discs. These counts assume separated insertions and regular charts. They do not kill an interface with one genuine base tangent. In fact the MAP-RULE replay found an order-one dependence $16/(\pi c_*)^2$ at $|x|=c_*\sqrt{y_0}$ when going straight across a corner. A comoving assignment with one changer per component removed that residual in the sampled limit.
* The one-sided displacement tested in D392 ONE-SIDED leaves an axion residual $\mp i(1+13\cot^2u)$ times the displacement. Exchanging identical open legs requires the displacement to be odd under $u\mapsto\pi-u$ in that parametrisation. The symmetric integral vanishes. The nonzero result from an even displacement breaks this matching. A side average alone need not suffice.
* Sen [2104.11109](https://arxiv.org/abs/2104.11109v3) (4.9–18) gives no canonical ghost-number-zero analogue of the NS gauge parameter on the massless R ground states. The sixteen fermions enter the measure. A zero-mode subtraction at the long end of the propagator cannot by itself remove a surface at plumbing parameter one. This is **not** a proof that an unprojected Ramond BV tower or a singular compensating transition cannot contribute. In particular a vertical interface can lose a propagator $b_0$. See Barman et al. §6.8.4 and [literature review](LITERATURE.md).

## Sum and attempts to break it

Define $S$ by the correction $i g_c S$. Use complex disc coefficient $2i/\pi$ and pair weight $-1/256$ as derived in [the sign bridge](sign-bridge.md). The dependence $c(\ell_i\cdot p_j+\ell_j\cdot p_i)$ in a pair contributes $-cN$ after summing over unordered pairs since $\sum_{j\ne i}p_j=-p_i$. Each leg has unit reference contraction. For the transverse vertex the two terms both carry 2. The second 2 is missing on the left of (2.39) on p. 89. The scalar constant is $10+(-2i)^2/2=8$ by (2.36–38). The scalar product terms drop by masslessness and total momentum conservation. For (A.27) the reference dependence is absent. The $U,U$ row for the second state uses the change of raw disc density from $-16i\cot^2 u$ to $-16i\cot^2u-8i\csc^2u$ in D391 VERTEX-2's own basis. The absolute multiplier is fixed by the first state in the sign bridge. The extra half-integral of $\csc^2 u$ is $L+o(1)$. The resulting rule, including (2.39), is

$$
 128 a_1 = c/2+ S/\pi.
$$

Use the symmetric disc circles with $L=\widetilde\lambda$ in the ordered limit of [REPLAY](REPLAY.md). All rows omit $o(1)$. In this split the common canonical axion piece is shown separately.

| Term | (A.28) | (A.27) normalised | Evidence |
|---|---:|---:|---|
| Horizontal, side plus tadpole | 0 | 0 | matched charts, shared inputs |
| Ramond sewing wall | $16L-8\pi$ | $24L-8\pi$ | direct local calculation, two residue methods |
| Auxiliary self-loop | $2L-\pi$ | $3L-\pi$ | first direct, second D391 VERTEX-2 |
| Spectator $Y$ | $2L$ | $3L-\pi$ | positive-chart exchange zero, second vertex partly imported |
| Ten translations | $-20L+4\pi$ | $-30L+10\pi$ | labelled derivative, D391–2 displacement rule |
| Sixteen fermions, dilaton | $12\pi$ | $8\pi$ | physical spinors, disc subtraction and trace |
| Sixteen fermions, axion | $8\pi$ | $8\pi$ | common canonical RR disc |
| $S$ | $15\pi$ | $16\pi$ | sum |
| $c$ | 2 | 0 | two-point term |
| $a_1$ | $1/8$ | $1/8$ | **conditional** |

The apparent one-unit difference before (2.39) is required by the different pair terms. With the printed $S=16\pi-6L$ and $c=2$ one recovers (2.68), $17/128-6L/(128\pi)$. Using (2.155) for $Y$ in that printed ledger instead gives $S=15\pi-6L$. The frozen report is retained as a record. Its mixed-sign subtotals are withdrawn.

**Distinguishing tests.** Flipping only the R wall in the corrected table gives $1/4-L/(4\pi)$ or $1/4-3L/(8\pi)$ respectively. Dropping $B_u$ in the second wall loses $4\pi$ there. In the supported collar deformation of [the second calculation](second-vertex.md) the second wall moves by $-3\pi$. With D392's tested transition densities the compensations are $-3\pi/8$ in each of the auxiliary and spectator entries, $+15\pi/4$ in the translations and zero in the fermionic entry. The coefficient vector $(-2,-1/4,-1/4,5/2,0)$ multiplies $\int\sin^2(2u)\cot^2u\,du\to3\pi/2$. The direct test here is the first component and the moment. The full compensation uses the prior calculations. Adding an undetected common constant $C$ to either shared measure input in both columns shifts both $a_1$ by $C/(128\pi)$. Representative independence would not see it.

**Only now compare** (1.97). Expanding $3/256-(N-4)(N-5)/64$ after removing $-N(N-1)/64$ gives linear coefficient $1/8$. The agreement is a check after assembly. The prior calculations knew this number and the present review was unblinded. There is no statistical independence claim.

## What remains open

Can one exhibit the full cycle with the projected propagator, matching auxiliary and collective-coordinate measure, and a uniform comparison near every join at finite stub length? This would decide whether the table contains all finite terms. No inference about the empty-surface coefficient, the D3-brane half-order or a measurable shift follows from this local calculation.
