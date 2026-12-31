# D351 · Both placements of the NS dual in the dotted disk

31 December 2026 · OpenAI Codex, independent sign calculation. The question for the annulus Ward identity is whether the nonzero [D350 component](../d350/ANNULUS.md) survives the BPZ sum even on a single smooth patch. A sign reversal in either the dual norm or the relabelling of the sewn punctures would change the answer. I checked these first, before comparing with the main calculation.

**Local answer.** The two placements have opposite sewing weights and equal constant-radius terms. For the specified NS pair their sum depends on the differential of the log of the product of the two map slopes. This holds for a mobile third PCO as well as for the attached one at λ. It is a statement about a form on a patch. The patch and its oriented boundary still need to be matched to the other cells.

## Which two signs to compare

Use the notation of [MSV v2](https://arxiv.org/pdf/1907.10632v2), (1.2–5), the parity prescription on pp. 5–6, the external operator order before (2.6), (5.5) and (A.9). Work at coincidence in the canonical mixed NS ground sector of [SWY v1](https://arxiv.org/pdf/2602.21281v1), (2.4), (2.14–16), (A.22–31), (A.37–40). Fix the Chan–Paton assignments at 0 and infinity, with λ at u and χ at v on the negative arc. Write

$$
U=e^{-\phi}\Delta S^{\dot\alpha},\qquad
o=cU,\qquad D=c\partial c\,U
$$

and use the conjugate twist and spin pairing at the opposite end. The twist and spin together have weight 1/2, so U has weight one and is even. The field o is odd and the dual D even. The picture −1 NS vacuum, with the mixed matter ground state, needs the weight −1 from the single available c₁. The extra zero-weight choice is c₀. Positive-level excitations cannot enter this weight-zero pair. The two dotted ground weights include the projected matter zero modes. There is no Ramond picture operator on this NS sewing.

1. **Relabelling one and the same decoration.** Set the closed test state to standard even parity and both background open states to standard odd parity with their coefficients. Dress D by an odd scalar ε. The integrated MSV vertex F obeys F(εD,o) = F(o,εD) under relabelling, including the relabelled oriented patch. Moving ε out on the left gives F(D,o) = −F(o,D). The inverse pairing is symmetric on this conjugate pair by (A.9). The factor $(-1)^{|\phi_s|}$ in (5.5) also changes sign. Hence the two choices of dummy labels for a fixed decoration add, absorbing the 1/2. On a single representative one must compare the same physical patch after the permutation. There is no extra symmetry operation on u and v.
2. **Changing where D sits.** Always put slot s at 0. The weights for $D_0 o_\infty$ and $o_0 D_\infty$ are now +1 and −1, stripping the common $-g_s$. Changing the decoration keeps the Chan–Paton order fixed. It transfers a c₀ between endpoints, leaving their matter and superghost two-point pairing unchanged. In particular, exchanging the two spin indices of an epsilon tensor by hand would be incorrect.

Check the bc part using the actual open BPZ inversion. In the infinity chart $r=-1/x$, $c_r(r)=r^2c(-1/r)$ and $c_r\partial_r c_r=r^2 c\partial_x c$. At the origin in the respective charts, (A.31) gives

$$
\langle c(0)\partial c(0)c_r(0)\rangle
=\langle c(0)c_r(0)\partial_r c_r(0)\rangle=-1.
$$

Both follow by differentiating $x_{12}x_{13}x_{23}$ and multiplying by $r^2$ before the limit. Moving the two-ghost block past a single c costs no sign. Thus the inverse norms introduce no relative minus. This argument uses the same ordered matter pair in both norms and works before tracing the two dotted weights.

## The position and scale antighost insertions

Let the endpoint uniformisers be $x=a_0 w_0+O(w_0^2)$ and $r=a_\infty w_\infty+O(w_\infty^2)$ with positive slopes. Set $s_i=\log a_i$. Only the derivative ghost in D detects $ds_i$ via the double pole of b with $\partial c$. Equivalently $b_0 c_1 c_0|U\rangle=-c_1|U\rangle$. The inhomogeneous part of a coordinate change on $\partial c$ drops out against c. Higher jets pair with no higher poles here. Use one common sign for moving a puncture and moving a PCO, stripping a common minus per tangent if needed.

For a simple c at x, its row on the three conformal Killing fields and on the antighost tangents is $(1,x,x^2\mid dx)$. The fixed rows are

| ghost | Killing fields | tangent |
| --- | --- | --- |
| $c(0)$ | $(1,0,0)$ | 0 |
| $\partial c(0)$ | $(0,1,0)$ | $ds_0$ |
| $c_r(0)$ | $(0,0,1)$ | 0 |
| $\partial_r c_r(0)$ | $(0,-1,0)$ | $ds_\infty$ |

Indeed $r^2(1,-1/r,1/r^2)=(r^2,-r,1)$. Use z, the three endpoint ghosts in CP order, u and the last ghost as the six rows. The determinant expands by contracting three b's and evaluating the remaining c triple. Each ordered endpoint block has Killing determinant +1. Eliminating the first three columns in the moving rows gives, respectively,

$$
D_0:\quad dx-x\,ds_0,\qquad
D_\infty:\quad dx+x\,ds_\infty.
$$

An independent geometrical check uses a real dilation. In the first case use $x/a_0$ to freeze the scale at 0. In the second use $a_\infty x$ to freeze the scale at infinity. Both change the moving coordinates by exactly these differentials up to a common scale. Freezing one scale works separately for each decoration. Dropping both scale corrections in the same original chart would only work for special choices of slopes.

## Why the mobile PCO has a relative minus

Use the free chiral parameter with $X_0Y=1/4$ attached as in [D350](../d350/PARAMETER.md). Strip this common factor. The remaining closed insertion is $cJ_A(z)$, the open fermion is $cJ_B(u)$, and the displacement at v carries an attached picture change. Allow the last PCO to move at y in a doubled chart. Use the DD polarisation of D350. Put $K^a=e^\phi\psi^a$ and $k=i/\sqrt{2\alpha'}$. With the displacement ordered as $c e^{-\phi}\psi^b$ (a common choice of phase), (A.22–29) give

$$
X_0(c e^{-\phi}\psi^b)(v)
=k c(v)\partial X^b(v)-\tfrac14\eta(v) K^b(v),\qquad
X(y)=-k K^a(y)\partial X_a(y)+c(y)\partial\xi(y)+\cdots.
$$

For the first equality, crossing the supercurrent fermion through $e^{-\phi}$ changes the sign of the matter term. The $e^{2\phi}$ contraction supplies two powers of the separation, the b–c contraction removes one, and the total derivative in X removes the last one. This leaves the displayed η term. The $c\partial\xi$ term in the attached displacement vanishes by $c^2=0$. The omitted terms in the separate X have an unpaired η or its derivative. The same two structures follow with the opposite common sign if the displacement is written with ψ before $e^{-\phi}$.

* Contracting the normal derivatives gives $(-k^2)(-\alpha'/2)=-1/4$ multiplying $K^b(y)c(v)/(y-v)^2$.
* In the other product $\eta(v)K^b(v)c(y)\partial\xi(y)$, K is even. Moving c past η costs a minus and $\langle\eta(v)\partial\xi(y)\rangle=(v-y)^{-2}$. Hence the coefficient is $+1/4$ multiplying $K^b(v)c(y)/(y-v)^2$.

The last c row in the second calculation uses **dy**. This includes actual PCO motion. In the convention with $-dx\,b_{-1}$ at a moving puncture, the PCO contributes $-dy\,\partial\xi$ alongside X. Since $[b_{-1},X]=\partial\xi$, this has precisely the effect of giving $c(y)\partial\xi(y)$ the same tangent rule as a puncture c. Adding another dy term after doing this would double count. See [Sen v4](https://arxiv.org/pdf/1408.0571v4), (3.13), (3.19), (3.24) and the explicit coincident check (7.11–18). Those formulae give the local sign check, not an open-disk integration cycle.

For clarity, take twice the spin charges to be $(+,-,+,+,-)$ at z and $(-,+,+,-,+)$ at u. K flips the common third charge. At a position w of K the net powers of $z-w,u-w$ vanish, since the fermion and superghost exponents are opposite. The net $z-u$ exponent is $-3/4-1/4=-1$. For endpoint weight $p=\pm(1,-1,0,0,0)/2$ the remaining factor is $w z^{A\cdot p-1/2}u^{-A\cdot p-1/2}$. The pair is diagonal in the normalised BPZ trace. The neutral internal charges sum to zero and the two endpoint cocycles cancel against their BPZ norm. Thus the common traced factor is

$$
\frac{w}{zu} M,\qquad M=\frac{z+u}{z-u}.
$$

In the matter contraction w is y and in the ghost contraction w is v. With $D_s x=dx-x\,ds$, their third slots combine to $yD_s v-vD_s y=y\,dv-v\,dy$. In particular, in a chart with the dual scale frozen, the undifferentiated $c\partial\xi$ term has no third puncture b available, but the motion term survives when y moves independently. At $y=u$ the motion row coincides with the λ row and vanishes in the determinant.

## The difference and its scope

Write $d\ell=dz/z$, $dt=du/u$ and $G=v/(y-v)$. With common constants stripped and normalising the first fixed-scale matter term positively, the unsigned forms are

$$
\Omega(s)=M(d\ell-ds)\wedge(dt-ds)\wedge dG,
\qquad \Omega_0=\Omega(s_0),\quad\Omega_\infty=\Omega(-s_\infty).
$$

When $y=u$ and the slopes are constant each gives $(1+u/z)\,dz\wedge du\wedge dv/[(z-u)(u-v)^2]$. This recovers the individual nonzero component without imposing a sign on the second placement. With the MSV weights the answer is

$$
\Omega_0-\Omega_\infty
=d\log(a_0a_\infty)\wedge
d\log\!\left(\frac{(z-u)^2}{zu}\right)\wedge dG .
$$

There is no term independent of both radii. The product is invariant under a common change of dilation frame. Even a varying scale at one end cancels if the other varies reciprocally. The form is locally exact with primitive $\log(a_0a_\infty)\,d\log((z-u)^2/(zu))\wedge dG$. No branch of the second logarithm is needed for its differential.

The independent calculation fixed the relative BPZ sign and constant-radius conclusion before comparison. I then checked the proposed mobile-y extension by the two Wick contractions above. [check_bpz.py](check_bpz.py) checks the ghost triples, recursively contracts the three b insertions on all 20 triples of tangent directions per placement, compares with the reduced form and pulls back to $y=u$. It tests the algebra given the physical sign and operator conventions. It does not derive the sewing prescription or verify a global section.

**Left open.** The primitive has collision poles. Its integral needs actual sew-compatible slopes, PCO changes and oriented corner terms, including any cells where the two attached insertions must be moved. This calculation does not determine the other mixed sectors, the full quantum parameter or a physical annulus coefficient.
