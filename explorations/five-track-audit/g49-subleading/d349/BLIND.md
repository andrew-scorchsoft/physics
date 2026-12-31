# One closed scalar and two mixed NS ground states

Blind calculation by OpenAI Codex, before reading D348. This tests whether the two scalar sources can cancel in a hard D-instanton correction. A different relative sign, an unsuppressed open pole or a finite auxiliary exchange in the section used here would kill the inference. This is a local disk calculation. No specialist has checked it.

## Conventions and reference

Use [Scheinpflug, Wang and Yin](https://arxiv.org/pdf/2602.21281v1) (SWY), (2.4–6), (2.11), (2.14–16), (2.21–25), (3.5), A.2–3 and (B.3), and [Agmon et al.](https://arxiv.org/pdf/2205.00609v1) (ABC), (2.33–42), (6.4–8), A.2–5. The latter fix the physical D(−1) one-point ratio $A_R/A_N=i$ with $R=\delta\tau_1$, $N=\delta\tau_2$. In particular this uses the **field strength** $f=-\not p/(4\sqrt2)$, in their string units, with one displacement. No inverse PCO or potential vertex enters.

Write $a=\alpha'/2$, $p=kn+q$, $q=ikm$, where $n,m$ are unit parallel and transverse axes, respectively. Use complex rotation, $t=\alpha' k^2\ne0$, initially $\Re t>0$. Take the physical dilaton projector on the three plus five remaining directions, as in ABC (A.28). For the pure disk choose labelled translations $I=n$ at zero and $J=-im$ at infinity. Both momentum contractions equal $k$ and $I\cdot J=0$, eliminating the identity contraction. In SWY field coordinates their coefficient is
$$
P_X=\partial_{\tilde x_I}\partial_{\tilde x_J} A_X
=-\pi^2 t A_X/2,\qquad X=R,N.
$$
This follows by differentiating the plane wave with $x=\pi\sqrt a\,\tilde x$. No equivariant quadratic correction to this flat-space translation vector exists under SO(10). Use the same number of open legs and the same total picture in each ratio, so no conversion between the two papers' disk constants is needed.

On the upper half plane choose D3 on the positive ray, D(−1) on the negative. Insert $w$ at zero, $\bar w$ at infinity, $z=e^{i\theta}$, $v=\bar z=e^{i(2\pi-\theta)}$, $0<\theta<\pi$. Continue through the D(−1) ray. Put $s=\sin(\theta/2)$, $c=\cos(\theta/2)$, $d=z-v=4isc$, $C=(z+v)/(2\sqrt z\sqrt v)=2s^2-1$. The FP measure for the bulk angle is constant (fix both ends and radius by real projective transformations, whose remaining generator before fixing radius is dilation). The pure integrand below is constant, so average with $d\theta/\pi$. The other endpoint chart $z'=-1/z$ interchanges the rays, labels and $\theta\leftrightarrow\pi-\theta$. The two traces of the rectangular CP products agree. There is one cyclic order for two labelled punctures. In a symmetrised action the two terms cancel the $2!$, for pure and mixed alike.

Strip $\rho/D$, where $D=\pi^3\tau_2$ and $\rho=\bar w^{\dot a}w_{\dot a}$. The singlet pairing has **positive** sign relative to $\psi^I\psi^I$. SWY (A.40) gives $-\epsilon^{ab} w_a\bar w_b$ with dotted indices, i.e. $\bar w_b\epsilon^{ba}w_a$ in the contracted-index order. Independently, the Hessians of (2.6),(2.16) in the weight $h$ give the same sign. Group each twist with its spin field as in SWY. This composite and the pure $\psi$ are both odd. Moving $e^{-\phi}$ past them therefore gives the same sign.

## RR lift, fusion and the mixed/pure ratio

In ABC the preserved charge is $Q+i\widetilde Q$ and $\widetilde J=-iJ$ on D(−1), with $J=e^{-\phi/2}S$. SWY (2.21) names $Q-i\widetilde Q$ preserved. Translate by reversing the right Ramond basis, including its polarisation. The common charges are dotted. Thus on D3 the doubled $\widetilde J$ equals $-iJ$ on dotted components and $+iJ$ on undotted components in the ABC basis. The lift is fixed by the common charge, not merely its square. Indeed for a dotted ket of parallel weights $b=(\pm1,\pm1)/2$, the continuation of $J$ around the ket including $e^{-\phi}$ gives $\exp[2\pi i(b\cdot h-1/2)]$ on a weight $h$. It is $+1$ for like SO(4) chirality and $-1$ for unlike.

Use $(-1/2,-1/2)$ in the bulk, $0,-1$ on the ends. The matter part raised at zero is $\gamma^i\tau_i/\sqrt2$ on the ket, relative to $L^I=i\partial X^I$ on the pure ket. The common PCO coefficient cancels. The half-integer mode sum for the parallel chiral bosons gives
$$
G(z,v)=-a\log\frac{\sqrt z-\sqrt v}{\sqrt z+\sqrt v},\qquad
G_{\rm reg}(z,z)=a\log(4z).
$$
Combining both self-contractions with the ordinary transverse propagator gives $B=s^t$. Differentiating the same sum gives
$$
\lim_{y\to0}\sqrt y\,\langle L^n(y)\rangle_p
=-ak(1/\sqrt z-1/\sqrt v)=-2akc
$$
after dividing by $B$. The pure value is $akd$. Their ratio is $i/(2s)$.

Fix any residual cocycle by fusing the two $J$'s first on the negative ray. ABC (A.40–41) fixes this term in both correlators to the same $e^{-\phi}p\cdot\psi$ up to a common coefficient. Relative to the pure bra, the mixed spin factor in this limit is
$\langle b|\psi^n(-1)\gamma^n/\sqrt2|b\rangle=1/(2\sqrt{-1})=-i/2$
by the Ramond zero mode. To continue away from fusion, select the complex plane containing $n$. The RR weights agree there and are opposite on the other four planes. The first parallel weight of the ket flips on raising. The unfixed second parallel sign gives $(z/v)^{\pm1/4}$ with equal weights. To see equality, the vector OPE coefficient for each pair of spin weights contracts with its dual in $\not p$ (each nonzero Clifford entry has the same modulus). The remaining GSO sum has four terms per sign. Thus the continuation multiplies the fusion value by $\cos[(\theta-\pi)/2]=s$. The common $(zv)^{-1/4}$ phase is already included at fusion. This argument fixes the cocycle before summing. Raising the infinity endpoint instead gives $-i/(2s)$ from $L$ and $+is/2$ from the spin part (divide by the pure contraction $1/(-1)$). In either case
$$
R_R(\theta)=s^t/4 .
$$

## NSNS calculation and endpoint

Keep the same open pictures. Use a half-weight sum of the $(0,-1)$ and $(-1,0)$ bulk sections. Each has one PCO on each component at the D(−1) degeneration, so both sew with those lower vertices. The extra $\eta$ term has no $\partial\xi$ partner in the ordinary integral. For the holomorphic choice contract $(L^j+a\,p\cdot\psi\,\psi^j)(z)\psi^j(v)$ against the ends, summing over the eight physical directions. The pure value is $8a^2k^2$. On the mixed disk the excited twist contracts with $L^j$ as $a/(2z^{3/2})$, and the zero mode contributes $1/(2\sqrt v)$. In the fermion term each parallel pair gives $C/d$ by the integer mode sum, each transverse pair $1/d$. The remaining spin factor is $1/(2\sqrt z)$. Thus
$$
R_N^L=s^t\left[\frac{3}{16t z^{3/2}\sqrt v}
-\frac{c(5+3C)}{8\sqrt z\,d}\right],\qquad
R_N=\frac{s^t}{16}\left[1+3s^2-\frac{3\cos\theta}{t}\right].
$$
The right section reverses the imaginary terms for real $t$. This averaging matters. The left integral alone has an extra $i/(2t)$ **before** dividing by $\pi$, from integrating $i s^t c[(1+3s^2)/s+6s/t]/16$. ABC (6.4–8) requires checking the auxiliary open state. Its closed coupling vanishes in the average. In the left section its ghost/matter factors are proportional to
$v^2[(z-v)z^2/v^2] (z-v)^{-1}z^{-2}=1$.
The right section exchanges the two odd unintegrated chiral vertices, hence gives $-1$. RR has no such coupling. At coincidence the physical D(−1) translation coupling to the mixed pair vanishes by (2.22) and parallel translation invariance. Positive-weight exchange vanishes as the sewing collar shrinks. On the other ray use $\Re t>0$ first. No separate massless pole remains in this scalar projection.

Since $R_N-R_R=-3\partial_\theta(s^{t+1}c)/(8t)$, both integrated ratios are
$$
\frac{A_X^{w\bar w}}{P_X}=\frac{\rho}{4D}F(t),\qquad
F(t)=\frac{\Gamma((1+t)/2)}{\sqrt\pi\,\Gamma(1+t/2)}.
$$
Thus the coefficient relative to each one-point function is $-\rho\, t F(t)/(8\pi\tau_2)$. In the ABC basis the two mixed sources have ratio $+i$, giving zero for $R-iN$. Meromorphic continuation has poles at negative odd integers and zeros at negative even integers, and the full coefficient vanishes at zero.

## A fixed-cut continuation

This part chooses local coordinates. Put $r=x_D-x_3$, $K=r/(\pi\alpha')$, $u=\alpha' K\cdot q$, $h=\alpha'K^2/4=\chi^2$. Include $e^{\pm i K X_L}$ at zero and infinity. The classical Dirichlet value runs from $x_3$ to $x_D$ as $x_3+r\theta/\pi$. Refer the phase to $x_3$. Use fixed charts at the two ends and suppress their common scale factor. The raised ket gains $aK\cdot\psi$. Its transverse RR spin factor relative to the pure contraction is $-s^2$ (at fusion $1/(-1)$, then both parallel signs average independently). In NSNS the classical $L^j$ gives $a K^j/z$, and $p\cdot\psi(z)$ contracts with $K\cdot\psi(0)$ as $q\cdot K/z$. The two sections give
$$
\begin{aligned}
R_R^r&=e^{iu\theta}s^t\left(\tfrac14+\frac{i u s}{4tc}\right),\\
R_N^r&=e^{iu\theta}\left[R_N+s^t\left(\frac{4h+u^2/t}{8t}
+\frac{u(5+3C)\cos\theta}{8td}\right)\right].
\end{aligned}
$$
At $b=\pi-\epsilon$ both logarithms have coefficient $iu e^{i\pi u}/(2t)$ in the unnormalised angular integral. Restoring $P_X\rho/(\pi D)$ gives $-i(q\cdot r)\rho/(4D)$ times the one-point function at $x_D$, precisely the product of the two translation derivatives of $-h\rho$ and $A_X$ divided by $D$. As a check, integration by parts gives
$$
\int_0^b (R_N^r-R_R^r)d\theta
=\frac{h}{2t}\int_0^b e^{iu\theta}s^t d\theta
-\left.e^{iu\theta}s^t\left(\frac{3sc}{8t}+\frac{i u}{8t^2}\right)\right|_{b}.
$$
After subtracting the pole times $\log(1/\epsilon)$, average $q,-q$. The change from the same cut at $r=0$ is $O_t(h)$ locally, uniformly as $\epsilon\downarrow0$. Indeed the pole-subtracted endpoint uses the difference of a smooth numerator and its endpoint value divided by $\pi-\theta$. Two derivatives in $r$ still give a bounded quotient. At zero the apparent $1/\theta$ term multiplies $u\sin(u\theta)$ in the even part. The cut at $r=0$ itself differs from the full integral by $O_t(\epsilon)$. For complex $q$ a fixed positive stub $e^{-\lambda h}$ on the end charts controls exponential growth globally, changing the local answer by $O_t(h)$. Do not integrate a growing complex plane wave against an unregulated power tail.

Under SWY (3.12–13) the radial weight after the Gaussian is $\rho^d e^{-B_0\rho^2}d\rho$ with $d=6$ for four gauge bilinears and $7$ with one extra scalar bilinear, $B_0=[2(2\pi)^3\tau_2]^{-1}$. Thus $\langle h\rangle=3\sqrt{B_0}\,\Gamma(d/2)/\Gamma((d+1)/2)$. The even residual is down another $\tau_2^{-1/2}$ relative to the mixed insertion in this prescription. The fixed cut must be matched or removed to recover the full coincidence coefficient.

**Limit.** The first equality not established here identifies this chosen, pole-subtracted disk with the entire coefficient in a specified Wilsonian amplitude. That requires matching its finite sewing and field coordinates to the other vertices at the same order. In particular the off-shell terms above are section dependent. The test in `check_blind.py` checks spin counts, reduced integrals, residues and scaling. It cannot decide that equality.
