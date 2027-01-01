# Odd source from physical dilatino discs

1 January 2027, OpenAI Codex. This tests a finite scalar which would survive both the representative difference and the curvature test of [D406](../d406/ODD-MEASURE.md). An incorrect constant on either of two complementary spaces of physical spinors kills the proposed transport. The result is a calculation of the soft **mixed disc** in the symmetric fixed-source prescription below. Its use in the physical amplitude requires [the saturation argument](SATURATION.md). There is no estimate of a separate quantum background derivative here.

The references are [Agmon's thesis](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content), §§2.6–7 and Appendix A, [Agmon et al.](https://arxiv.org/pdf/2205.00609), (2.33–47), Appendix C, [MSV](https://arxiv.org/pdf/1907.10632), §§2,5 and Appendix A. I use the [D404 normalisation](../d404/sign-bridge.md). I knew [Claude's prior numerical disc](https://github.com/andrew-scorchsoft/physics/blob/46e3c360de93284358267e924c78ec9a4e1216db/explorations/five-track-audit/g49-subleading/d392/PHYSICAL-DISC.md) and the [D401 matter collar](../d401/DISK-POLE.md). I do not use a logarithmic fit, the modular prediction or the identification of a vertex with a derivative in moduli space. No specialist check.

## Physical states and the ratio

Use $\alpha'=1$, mark $p=tn$, hard momentum $k$, $s=p\cdot k$, $k\cdot n\ne0$. Set $P=\not p,K=\not k,L=\not\ell,M=\not m$, with null reference vectors $p\cdot\ell=k\cdot m=1$, $t\ell$ and $m$ fixed. Let $E=\eta-p\ell-\ell p$ and $a_0=\ell\cdot k$. For the NSR half take
$$
 u_j=(\Gamma_j-k_j M)\lambda,\quad K\lambda=0.
$$
Then $Ku_j=k\cdot u=0$ and $\Gamma^j u_j=8\lambda$. These are the (A.31) constraints, directly from the two supercurrent poles and transversality. The bare gamma wave fails. On a transverse real little-group basis the map to $u$ is a sum of eight unit gamma isometries on the spinor, so divide by $\sqrt8$ for the normalised embedding. This and any hard wave normalisation cancel in the ratio. Use the same state on the one- and two-bulk discs.

The mark is either part of $+=(A+iD)/\sqrt2$. The NS polarisation is $i E/4$ before doubling. The RR bispinor is $-P/8$ before doubling, $iP/8$ afterwards with both $c$'s to the left. The latter sign and magnitude are fixed by the open translation disc, $-i\operatorname{tr}(-P\Gamma^j/\sqrt{32})/\sqrt2=2ip^j$ in the convention with NS coupling $2p^j$. It gives $D_A=iD_D$ and $D_+=4\pi i\kappa\,\operatorname{Im}\tau$ for charge one. This uses the canonical field strength at nonzero momentum and the potential only for the exceptional one-point disc. A fixed Page charge does not allow a second independent factor of two, or a further potential coupling to this ordinary mixed disc. The conjugate charge requires the conjugate continuation.

Denote the ratio of the marked coupling to the unmarked one by $i\pi g_c B$, in the sense of applying $B$ to its spinor column. The ratio of raw CCO to CO is therefore $-\pi B$, since the extra surface factor is $-ig_c$. Put $z=i,w=-i,a=iy,b=-iy$ and let $x$ be the open spinor. Write $G(r,v,h)=(r-v)(r-h)(v-h)$. With displacement order $B_y B_x$, pulling the open $c$ through the hard odd vertex gives a minus, the same one obtained by pulling the open $c$ through the hard spin field in CO. The remaining ghost factor divided by the CO ghosts is
$$
 \frac{i[G(z,w,a)+G(z,w,b)]}{G(a,b,x)}
 =\frac{-4(1-y^2)}{G(a,b,x)},\qquad
 \int_{\mathbb R}\frac{dx}{G(a,b,x)}=\frac{\pi}{2iy^2}.
$$
The second identity assumes the matter correlator of the leading disc has been factored out, as in (A.52). Use the full $x$ integral separately when the numerator depends on $x$. The unmarked NSR and RNS terms with the phases of (A.34) add. Under reflection interchange $z,w$ and $a,b$ and reverse $x$. For the RNS calculation the base correlator has its vector at $b$, and its two closed arguments in the opposite order. Both the leading sign and the corresponding mixed sign reverse before the external phase. For RR the current on the lower half uses $-k$, and the $SS$ fusion exchanges its order as well. Equivalently the reflection takes the ratio into itself with the two scalar PCO sides exchanged.

## RR collision, including the cancelled propagator

Raise the hard NS half at $a$. The ghost term has the wrong charge. Moving this one PCO gives a vanishing vertical correlator by total picture-exponential charge. All regular contributions have the explicit $P=O(t)$, including the regularised open end. At the closed collision the $\partial X(a)$ term involves $p$ or $k^j u_j$ and cannot contribute at order $t^0$. By (A.51–53), with the spin fields ordered $z,w,b,x$, the four-spin pole is
$$
 \frac{\Gamma_{14}^r\Gamma_{23,r}}{2(z-w)(z-x)(w-x)(w-b)} .
$$
One can obtain it by fusing the middle pair to $e^{-\phi}\psi^r$ and applying (A.52). The hard current is $-:k\cdot\psi\,\psi^j:/\sqrt2$ with the bare $ce^{-\phi}\psi$ convention of D404. Its action on the spin field at $z$ gives $-\Gamma^{kj}/[2(a-z)]$, transposed on the coefficient. After dividing by (A.52) the multiplier of the ghost ratio at leading order is
$$
 \frac{-i}{32(a-z)(w-b)}\,
 \frac{\Gamma_r\Gamma^j K P\Gamma^r u_j}{8}.
$$
Here $k^j u_j=0$ allows the unantisymmetrised product. The numerator is $-96s\lambda$. Indeed $KP\Gamma^r u_j=2s\Gamma^r u_j-2 k^r P u_j$, and the two contributions after contraction are $-16s\Gamma^j u_j$ and $+4s\Gamma^j u_j$. The product $(a-z)(w-b)=-(1-y)^2$ fixes the relative sign. Thus the raw density has term
$$
 +\frac{3\pi}{2}\frac{s}{1-y}\left(\frac{1-y}{1+y}\right)^s .
$$
The integral tends to $+3\pi/2$ by continuation from $\Re s>0$, giving **$B_A=-3I/2+o(1)$**. This keeps an entire finite term that would have zero on-shell Laurent residue.

A second check uses the mixed sphere instead of raising the NS half on the disc. The two $\psi SS$ contractions on the sphere have indices $j,r$, the BPZ-dual Ramond line acquires $Q=K+P$ from its picture change and the lower disc is the gamma trace. In the ordinary ground-state matter channel
$$
 \Gamma_r Q\Gamma^j P\Gamma^r u_j=16s(6+PM)\lambda .
$$
The $K$ part reverses the previous word, the $P$ part is $-16P(p\cdot u)=16sPM\lambda$. This checks the leading spin operator after the $2s$ inverse, including its action on either physical kernel. The absolute phase above comes from the disc. This second matter check is not a claim about all off-shell sphere auxiliaries.

## NS bulk and the finite end of the cut

First calculate with both PCOs on the scalar. Let $R=(1-y)/(1+y)$. At fixed $0<y<1$ through degree zero only the $\partial X$ terms survive. Their self-contraction is $1/(z-w)^2$, and contraction against the hard exponentials gives $-2y^2 k^\mu k^\nu/(1-y^2)^2$. Multiply by $-iE_{\mu\nu}/4$ from Dirichlet reflection and the ghost ratio. This yields the $B$ density
$$
 R^s\left[\frac{1-y^2}{y^2}+\frac{k E k}{1-y^2}\right],\qquad k E k=-2s a_0 .
$$
Keep the second term even though its integral contains an orbital $1/t$. In particular do not expand $R^s$ separately on the closed collar.

The full pole numerator, including the second term above, follows from the two simultaneous chiral simple poles. The vector current, spin current and gamma contraction give
$$
 F^\mu_j=k^\mu u_j+p_j u^\mu-\delta^\mu_j(p\cdot u),\qquad
 J^\nu=(P\Gamma^\nu-p^\nu)/2,\qquad
 N=E_{\mu\nu}\Gamma^j(k^\nu+J^\nu)F^\mu_j/8.
$$
The spin sign on a column follows by transposing the spin OPE in (A.51). Reduction gives $N=-s[2a_0+(PL+PM)/2]\lambda$ as in D401. The difference between the full and orbital density at the simple pole is $(N-kEk\lambda)R^s/(1-y^2)$. Its regular complement is $O(t)$ at fixed open cut. To see this, keep $x$ on the real line at the closed collision, so both colliding chiral pairs stay a finite distance from it. The two single poles are the most singular possible and $1-y^2$ removes one order. The only $O(1)$ regular numerator besides the self-contraction was retained in full as $k E k$. Thus no expansion error times an orbital pole is being discarded. With lower bound $d$,
$$
 s\int_d^1 R^s\frac{dy}{1-y^2}=R(d)^s/2 .
$$
The orbital correction to $-a_0$ from this lower bound is $O(d)$ at degree zero. In units of $B$ the self-contraction gives $d^{-1}-2+O(d)$ at that degree.

Now keep the PCO at $Z=z$ or $w$, write $W$ for the other scalar point and move its PCO to $a$ at the open cut. The ghost term at $Z$ alone survives the $\xi(W)-\xi(a)$ insertion. Here is an explicit endpoint computation. In the correlator with $B_x$ define
$$
 H(r,v)=\frac{(r-b)(v-x)+(r-x)(v-b)}{2(r-v)},\quad
 T=\frac{E_{\mu\nu}\Gamma^\mu u^\nu}{8}.
$$
The contraction with $\eta(Z)$ cancels the factor $(Z-W)(Z-a)/(W-a)$ from exponentials. Contracting the three fermions with the two spin fields gives the following integrand in $B$ units at $y=d$, omitting $R^s$,
$$
 -\frac{\sigma i}{4\pi}
 \frac{G(W,a,b)}{G(a,b,x)}
 \frac{8H(Z,W)\lambda+[H(W,a)-H(Z,a)]T}{(Z-b)(Z-x)},
 \qquad \sigma=Z/i .
$$
The rank-three antisymmetric gamma word vanishes against $E$. The sign includes the outward end of the lower cut. For $Z=z$ close below at $x=b$, for $Z=w$ close above at $x=a$. The $T$ term is $O(d)$ in the first case and zero in the second. The scalar integrals are $-(1-d)^2/d$ and $-(1+d^2)/d$ respectively. Their average is $-1/d+1+O(d)$. The scalar CO coupling to the auxiliary $U$ has opposite signs on the two sides and its average vanishes before sewing. Thus the finite open contribution including the self-contraction is **$-I$**. The closed-end result gives
$$
 B_D= -I-a_0 I-PL/4+o(1)
     =(-3/2-a_0)I+LP/4+o(1).
$$

## Why the end can be taken this way

In particular $d$ above need not be identified with a leading approximation to a sewing parameter. That identification on a power divergence could change its finite part. Use the following order of operations.

1. At finite stubs cut the actual open plumbings independently at $q_i=\epsilon_i$. Keep the constant part separately in each cut, as in [the bosonic calculation](BOSON.md). This implements the positive-level propagator, omits $dq_i/q_i$ at zero level, and requires separate auxiliary exchanges. Every auxiliary exchange here meets a CO and is zero in the side average. On the NS side use a scalar CO with its own PCO on either side with equal weight. With two external open R states on its COO use the same prescription on that scalar. For the hard NSR next to one NS and one R open leg use its NS half for the single PCO. The R propagator itself keeps its sewing zero mode.
2. Compare the cut surface by BRST descent with the section having one PCO at $Z$ and one at $a$ **everywhere**. The $x,y$ tangents act on the raised operators. Changes of PCO at internal interfaces telescope with the vertical segments, including interfaces of propagating cells. A double vertical corner leaves five $c$'s without antighosts and vanishes. At the closed end continue first from sufficiently large $\Re s$ where the comparison primitive vanishes. Moving a PCO there is only a computation of the combined on-shell integral. It does not prescribe a different off-shell sphere vertex. The double is genus zero and the endpoint differences here require only separated contours and their residues.
3. At the single NS cut the sections agree. At the R cut keep $Z$ and compare the sewing contour of $\xi$ with $\xi(a)$. In the one-form just computed replacing its jump by this difference changes the $\eta$ factor to
$$
 \left\langle (Z-c)^{-1}\right\rangle_{\rm neck}-(Z-a)^{-1}.
$$
All other dependence on $c$ is absent. In the plumbing limit at fixed other variables the hard pair and the shrinking contour approach the same boundary point, whereas $Z$ stays on the scalar component. Thus the difference tends to zero. This holds for the normalised contour average by analyticity, without setting a propagator equal to a puncture PCO. There is no compensating inverse power. For $x$ away from zero, $G(W,a,b)/G(a,b,x)$ is bounded as $y\to0$. The $dy$ component has at most one inverse power of $y$ from the hard pair with its two $c$'s no longer both present. Along the cut $dy=O(y)$ in the remaining base variable. Puncture motion is regular in this chart, or in the inverted one near infinity. The same argument works on the R side of the double collar with the other sewing parameter fixed positive. At the NS cut of that collar the displacement lies on the hard side, with the scalar-side PCO unchanged. The isolated physical scalar CO can couple to the weight-zero NS $W$ and $U$ only. The former is proportional to $p$ and the latter has zero side average. There is no moving closed pole in this cut. This removes its degree-zero contribution, including at the further end by taking the coefficient in the second plumbing parameter. These are successive constant terms at fixed stubs. They do not presume uniform smallness in a simultaneous large-stub limit. In particular the R cut here has been evaluated with **no normal $b_0$**, the potential retained dual insertion. Dropping it on account of a vanishing horizontal R propagator would not justify this step.
4. The comparison horizontal integral is absolutely integrable at the open end at degree zero, before changing the cut shape. Indeed the only terms there are the $\partial X$ pair times a bounded multiple of $1/G(W,b,x)$, and the hard $k\cdot\psi\,\psi^j$ current times the contraction of $\partial X(Z)$ with $k$. The first has integral of its absolute value at most logarithmic in $y$. In the second the current acting at $b$ vanishes by $Ku_j=k\cdot u=0$. Its actions at $W,x$ give opposite coefficients by spin covariance. After factoring out $k E k$, the relevant rational function is
$$
 \frac{1/(a-x)-1/(a-W)}{G(W,b,x)}=
 \frac{-1}{(a-x)(a-W)(W-b)(b-x)} .
$$
It is multiplied by $1/(Z-a)-1/(Z-b)=O(y)$. The resulting bound $C y/(x^2+y^2)$ has bounded integral on the real line. Keeping these hard contractions matters since $k E k=O(1)$ in the soft limit. All other terms carry $p$ and are regular in the soft variable in the **open-end finite part** at fixed stubs. Open DD levels do not move with the mark, and $R^s$ is analytic near $y=0$. One can separate this region from the closed collision by any fixed interior cut.

Consequently replace the lower cut of the comparison integral by $y=d$, then use the vertical formula above to return from the two scalar PCOs to this section. The calculation retains the finite boundary term without discarding massive coefficients at the upper sewing interface. It assumes the usual gluing-compatible CFT expansion at fixed stubs and the stated fixed PCO choices. A singular modification of the source or a new contact interaction is outside this comparison.

## Observable trace and what can change

For a hard bottom scalar the two-bulk disc divided by the hard one-point disc gives in the same $B$ units
$$
 B_D^{\rm sc}=-2-a_0+o(1),\qquad B_A^{\rm sc}=-2+o(1).
$$
Here $D_2(+, +)=8+2\ell\cdot k+2m\cdot p+o(1)$ with the legs labelled, hard one-point coefficient $2i/\pi$, and each soft sector contributes $4$ to the constant. See [D404](../d404/LEDGER.md) and the real pair contractions in thesis (1.59–72), (2.38). The hard reference term is $O(t)$. Equivalently, for the scalar RR source the two hard halves each supply the same $2$ after the $1/\sqrt2$ factors. The mixed discs computed above are actual replacements of an external leg. The excess over the scalar pairing, in units $i\pi g_c/4$, is therefore
$$
 r_D=2I+LP,\qquad r_A=2I.
$$
The $a_0$ orbital pole cancels **before** taking the trace. A soft limit of a single unconserved hard block without this subtraction would be invalid. The transverse polarisation gives eigenvalues $2,4$ on the two rank-eight kernels of $P,L$ respectively, by $P L+L P=2I$. Probe them by spanning with two independent hard null directions away from $p\cdot k=0$, not by using a collinear pole. The script constructs both eight-column kernels explicitly and checks the full matrix equations there.

In the fixed-source measure [the Ramond reduction](RAMOND.md) gives a single interacting sixteen-component integration with the retained conjugate variables, the remaining free copy divided out. Write $U$ for the matrix of the sixteen independent hard columns. Each mixed-disc replacement has weight one. Direct multilinearity gives
$$
 \sum_i\det[U_1,\ldots,rU_i,\ldots,U_{16}]=\det U\,\operatorname{tr}r .
$$
The ratio is independent of Sen's overall instanton normalisation, of the common normalisation of the broken current and of the chosen physical spin basis. Hence the two odd entries in $i g_c S$ are **$S_D=12\pi$ and $S_A=8\pi$**. There is no additional common scalar in these replacements in this prescription. An uncompensated $r\to r+cI$ produces $4\pi c$ per sector in $S$, changing the measured saturated coefficient. This calculation fixes the absolute scalar by a one-mark insertion, not by taking a difference between gauge representatives. The independent check is the actual four-spin collision normalised against the open-closed two-point function and the separate NS free-current and endpoint residues, compared with the previous fitted integrations.

A source-dependent reparametrisation $\chi'=M_s\chi$ multiplies the saturated couplings by $\det M_s^{-1}$ and the Berezin measure by $\det M_s$. Its BV lift transforms the conjugates contragrediently. The two half contractions of the retained Darboux pairs in [RAMOND](RAMOND.md) give one trace, not a second set of integrated spinors. A common closed-field redefinition must also transform the lower source and the inverse-propagator contact, as in [D401](../d401/BRST-POLE.md). None of these freedoms removes a single row in isolation.

Run [check_odd.py](check_odd.py) with Python and SymPy. It tests exact ten-dimensional spinors, two complementary physical kernels, the RR disc and sphere Clifford words, ghost ratio, endpoint residues and determinant replacements. The gluing and projection argument is analytic. The calculation does not by itself exclude a new one-leg term elsewhere in the quantum measure, prove the global pushforward of the position integral, or derive a nonlinear off-shell source map at arbitrary momenta.

## Independent A.27 probe with the scalar ghosts

Use (A.27) divided by $\sqrt8$, the same physical hard spinors and disc-coordinate zero modes at the closed points. Write $\mathcal B=c e^{-2\phi}\partial\xi$, $\mathcal C=c\eta$. With the common $i/4$ outside, the doubled ghost factor is $\mathcal C(z)\mathcal B(w)-\mathcal B(z)\mathcal C(w)$, or $c(z)c(w)$ times the sum of $e^{-2\phi}(U)\partial\xi(U)\eta(V)$ with $(U,V)=(z,w),(w,z)$. The matter tensor after removing the reflection minus is now the full metric.

**Trace and longitudinal terms.** The bulk self-contraction changes by the factor $10/8$. The orbital contraction is zero by $k^2=0$. In the closed collar just replacing $E$ by the metric gives $-s(I+PM)/2$ in $N$. This misses a pole of the picture change itself. Indeed the double contraction of $e^\phi\psi\cdot i\sqrt2\partial X$ with $e^{-\phi}\psi^\mu e^{ipX}$ contributes, inside the raised matter bracket,
$$
 \frac{p^\mu}{\sqrt2}\left[\frac1{t'-z}+\partial\phi(z)\right].
$$
Here $t'$ is the PCO coordinate. The simple pole gives a regular multiple of $p^\mu$ upon taking the zero mode. The derivative contracts with the hard $e^{-\phi}$ with coefficient $+1$ and on the mirror with $e^{-\phi/2}$ with coefficient $+1/2$. Consequently in the simultaneous simple poles use $F^\mu_j+p^\mu u_j$ and $k^\nu+J^\nu+p^\nu/2$. The increment in $N$ is $3s/2$ since $p_\mu F^\mu_j=s u_j$ and $p\cdot J=0$. This gives $N=s(I-PM/2)$ and the **closed contribution $+I/2$** at degree zero. It explains the discrepancy in the bare matter-trace test between D401 and the earlier numerical disc.

**Ghost bulk.** In the net two-$c$ component only the identity of $X_0\mathcal B$ and the two-$c$ term of $X_0\mathcal C$ survive. In the former the $b e^{2\phi}\partial\eta$ and total derivative pieces give $2-1=1$. In the latter $c\partial\xi$ gives $c(t')c(Z)/(t'-Z)^2$ before taking the residue. Thus against the remaining hard $c(r)$ one obtains
$$
 \left[\tfrac12\partial_{t'}^2-\frac{1}{Z-W}\partial_{t'}\right]
 G(t',Z,r)\big|_{t'=Z}=(Z-r)-\frac{(Z-r)^2}{Z-W}.
$$
The subtraction follows from $d\log[(t'-Z)/(t'-W)]$. The difference of the two orientations summed over $r=a,b$ with $i$ from $B_y$ gives $-2(1-y^2)$. In $B$ units the ghost density is therefore $+(1-y^2)/(4y^2)$ times $R^s$. The full bulk through constant order is $3/(2d)-3+1/2$.

**Ghost wall.** Keep the PCO at $Z$ and move the other from $W$ to $a$. In addition to the matter-wall formula with $8$ replaced by $10$ and $E$ by the metric, there is a ghost residue. Let $v$ be the retained PCO position before taking the residue, $h$ the position of its $\eta$, and
$$
 Q(h)=\frac1{W-h}-\frac1{a-h},\qquad
 Q(V)\big|_{V=W}=-\frac1{W-Z}-\frac1{a-W}.
$$
Only the two $b$ terms of $X$ have the right ghost number. Order $b$ first and use $\partial_v+2\partial_h$ on
$$
 \frac{G(z,w,a)(z-b)(w-b)(a-b)}{(v-z)(v-w)(v-a)(v-b)}
 \frac{(v-U)^4(v-a)^2(v-b)(v-r)}{(U-a)^2(U-b)(U-r)}
 \left[-\frac{Q(h)}{(U-V)^2}+\frac{Q(V)}{(h-U)^2}\right].
$$
In order these are the $bc$ factor, the superghost exponentials relative to the leading spinor, and the $\xi\eta$ contractions. The open integration against $1/G(a,b,x)$ has already replaced $x$ by $r=b$ for $U=z$ and $r=a$ for $U=w$, by closing on the side opposite $U$. After differentiation set $h=v$. The result $f(v)$ has at most a simple pole at $Z$. Take
$$
 \frac{i}{4\pi}\frac{\pi}{2iy^2}
 \left[\left(\partial_v-\frac1{Z-W}\right)(v-Z)f(v)\right]_{v=Z}
$$
and sum over $U$. The two $Z$ answers are $-(y^2+1)/(4y)$ and $-(y^4+4y^3-2y^2+4y+1)/[4y(y+1)^2]$. The average is $-1/(4d)-1/4+O(d)$. Adding the matter wall $-5/(4d)+5/4+O(d)$ gives $-3/(2d)+1+O(d)$.

The cut argument still applies. In the R comparison replace $Q$ by the difference between the neck and $a$. Its derivatives evaluated on the scalar component also vanish in the limiting plumbing since its arguments stay away from the hard node. In the expression before the $x$ integral replace $r$ by $x$ and restore $1/G(a,b,x)$. The explicit $a-b$ cancels, so no inverse power of the plumbing survives at fixed nonzero $x$. The tangential $dy$ term is bounded by the same argument as before. In the comparison horizontal section at degree zero the extra ghost contractions have one spinor pair at $b,x$ and either a raised hard ghost $e^\phi\psi(a)$, or a scalar $e^\phi\psi(Z)$ with the hard matter current. For the former the exponential ratio supplies $(a-b)(a-x)$ cancelling these denominators in (A.52). For the latter the current acting on the spin at $b$ is killed by $K u_j=k\cdot u=0$. The current on the open spin supplies at worst one factor $1/(a-x)$ multiplied by the $O(y)$ contraction of $\partial X(Z)$ with $k$. All other factors are bounded near $x=y=0$ apart from $1/(b-x)$. These give the same integrable logarithm and $y/(x^2+y^2)$ bounds. The NS CO auxiliary is again side-odd.

Hence the independently evaluated **$B_{D,0}=-3I/2+o(1)$**. The scalar pairing is $-2+o(1)$ here by [PAIR](PAIR.md) and the [mixed NS/RR pair](MIXED-PAIR.md). Thus $r_{D,0}=2I$ and $S_{D,0}=8\pi$. This agrees with the earlier numerical calculation. The script evaluates the extra longitudinal Clifford terms, horizontal ghost derivatives and both vertical residues exactly. No code or angular fit from the earlier contraction engine is used.

## Checking the mixed scalar phase

A separate reader flagged the real mixed result as printed in thesis (1.65) and Agmon et al. (2.62), and supplied the three current residues below. This check matters for the absolute subtraction. Taken literally with $+=(A+iD)/\sqrt2$, a real DA would give an imaginary cross term in the bottom pair. The phase required with the translation-disc convention can be verified without using that combined pair.

Take $D(p)$ at $z,w$ raised at $z$, $A(k)$ at $a,b$. Strip $g_c^2 C_{D^2}$. The ghost factor is $-4(1-y^2)$, the polarisation factors after doubling and raising are $1/\sqrt8$ and $i/\sqrt{32}$, and the current and (A.52) have factors $1/\sqrt2,-1/\sqrt2$. The derivative contraction against the RR waves yields $16kEk$. The vector-current pole at $w$ gives $16s\operatorname{tr}E=128s$, and the two spin poles each have $E_{\mu\nu}\operatorname{tr}(J^\mu K\Gamma^\nu)=-64s$ with $J$ as above. Hence the A.28 density is
$$
 \frac{i(1-y^2)R^s}{8 G(w,a,b)}
 \left[
 16 k E k\left(\frac1{z-a}-\frac1{z-b}\right)
 +\frac{128s}{z-w}-64s\left(\frac1{z-a}+\frac1{z-b}\right)\right]
 =
 \frac{iR^s}{1-y^2}\left[2 k E k-4s\frac{1+y^2}{y}\right].
$$
Thus $M_{DA}=-4i I_{\rm reg}(s)+i k E k/s=-4i I_{\rm reg}(s)-2i a_0$ through degree zero at vanishing lower cut, with $I_{\rm reg}$ as in [PAIR](PAIR.md). The independent [free PCO calculation](MIXED-PAIR.md) covers both A.28 and the extra ghost and matter poles in A.27.

The RR leg has no auxiliary coupling. With $I_{\rm reg}\to1$ the mixed result supplies $2$ per ordering after multiplying by $i/2$ in $++$. The real RR and NS pairs supply $2$ each in the same projection, giving $4$ per marked sector before the reference terms. The extra $i$ in the fixed RR insertion is essential to this check.

The remaining question is whether a different quantum prescription can supply an extra single-source density outside these projected discs while preserving the same physical amplitudes. The spinor calculation fixes their contribution in the stated prescription. A full equivalence theorem between off-shell SFT source charts is beyond it.
