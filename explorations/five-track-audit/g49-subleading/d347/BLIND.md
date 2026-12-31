# D347 · Blind calculation from the single-instanton measure

**Purpose.** Test whether a constant flux and two simpler D3 amplitudes could settle the first correction to the four-photon contact term. A failure of either simpler amplitude to sample the same measure would obstruct that route.

**Test that could kill the proposal.** Allow an independent correction to the zero-source observable, keeping the other calibration and the tree saddle fixed. If the four-source answer then moves, the physical matching of that observable matters even for a vanishing tree cubic. Also check the angular factor of the two-source disk. Ignoring it can spoil a cancellation.

I worked from Scheinpflug, Wang and Yin (SWY), [arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1), especially (2.14), (2.23)–(2.27), (3.3), (3.6)–(3.13), (3.16) and (B.11), and the question about the three moments, with the previous AI derivations withheld. The project lead handled the repository search and claim separately. This calculation treats matching to physical amplitudes as a hypothesis.

## What the leading paper supplies

Let $\epsilon=\sqrt{g_B}$, $b=\alpha' g_{\rm YM}^{(-1)}=\epsilon/(2\pi)^{3/2}$,
$X^c=b\,\bar w\tau^c w$ and $r=|X|=b\,\bar w w$.
The quartic action is $r^2/2$. Its coefficient $b^2/2=g_B/(16\pi^3)$ agrees with the independently written $1/(16 C_{D^2})$ in (B.11). At fixed $w$ the leading Berezin integral gives $W_0^4$, the six-dimensional Gaussian gives $\pi^3 W_0^{-3}$, and the Hopf measure is proportional to $d^3W/W_0$, where $W_0=\bar w w$. The reduced leading density is therefore constant times $d^3X\exp(-r^2/2)$. As a normalisation check, restoring the factor $\pi$ from the Hopf measure, its fourth tensor moment before the $\pi^3$ from the transverse integral gives $2^{3/2}\pi^{5/2} b^{-7}$ per pairing as in (3.13).

Each of the four disks in (3.9) contributes one copy of the same triplet, after routing the eight chiral modes into the two negative helicities. I encode such insertions by $\exp(J\cdot X)$, with all external normalisations absorbed into $J$. The scalar moments are derivatives of the **unnormalised** integral along one real axis at $J=0$, divided individually by their own leading values. They are not derivatives of the logarithm or of a coupling-dependent, unit-normalised density. The real source is a formal probe of a symmetric tensor. A constant Euclidean background need not itself be an on-shell photon.

SWY only give (2.27) to leading order. In particular, (3.3) uses no external insertions containing $\lambda,\mu$. Equation (2.12) notes a picture-changing subtlety for off-shell insertions. Neither equation supplies a subleading Ward identity or a rule for replacing the two missing triplets by bulk probes.

Throughout, the dimensionless coupling is $g_B=\tau_2^{-1}$. SWY (A.35) use $g_s=16\pi^{5/2}\alpha'^2 g_B$. The factor $g_s^2\tau_2^{-7/2}b^{-7}$ from (3.9), (3.13) becomes proportional to $\alpha'^4\tau_2^{-2}$ as in (3.14)–(3.16). If one quotes the coefficient of SWY's dimensionful $\sqrt{g_s}$, divide the coefficient of $\epsilon$ by $4\pi^{5/4}\alpha'$.

## Which vertices the reduced model admits

Assume a local Taylor expansion with the disk and annulus weights of the source, no independent scale in the integrals over the light fields, and no residual pure D(−1) disk potential for an isolated brane's collective coordinates. Factor out the eight chiral modes as at leading order. This last restriction selects the component under test. It could fail in a physical matrix element.

Balancing the terms of (2.26) gives
$w\sim\epsilon^{-1/2}$, $\chi\sim\epsilon^{1/2}$, $\mu\sim\epsilon^{-1/4}$, $\lambda\sim\epsilon^{3/4}$.
Include the factors $C_{D^2}^{-1/2}$ in (2.14) for the stretched strings, and the open coupling in (3.1). In powers of $\epsilon$ the insertion weights on a disk are then $1/2,1/2,3/4,3/4,1$ for $w,\chi,\mu,\lambda,J$, with conjugates counted identically. The disk contributes $-2$ and the annulus $0$. At fixed radius the rescalings
$w\propto r^{1/2}$, $\chi\propto r^{-1/2}$, $\mu\propto r^{1/4}$, $\lambda\propto r^{-3/4}$
preserve the two leading fermion couplings and the transverse Gaussian. After factoring the leading measure, a monomial thus contributes a power
$p=(N_w-N_\chi)/2+(N_\mu-3N_\lambda)/4$.
The correction requires total insertion weight three on a disk or one on an annulus.

| Source degree | Disk representatives before contraction | Allowed radial powers, including all indices of the triplet |
|---|---|---|
| 0 | $w^6,w^4\chi^2,w^2\chi^4$ and allowed terms with fermions | $3,1,-1$ |
| 1 | $Jw^4,Jw^2\chi^2,Jw\mu\lambda$ | $2,0$ |
| 2 | $J^2w^2$ | $1$ |

Here counts suppress conjugation and contractions. For two fermions the remaining boson count is $3-2N_J$. The charged fields occur in pairs, so $N_w+N_\mu$ is even, with at least two stretched fields on a mixed disk. Four fermions require zero sources and at least two $\mu$ fields. These restrictions reproduce the listed powers even before imposing every spin selection rule. The annulus can add $w^2$ or $\chi^2$ to the scalar row. A lone triplet cannot be a scalar. Disks with no boundary on the instanton have been stripped. This counting concerns the stated regular vertices only. In particular it does not bound a term from a separate region of a moduli integral by dimensional analysis alone.

## Moment identity

Write the first correction to the **exponent** (including the log of the density) as $+\epsilon P$ with

$$
P=A r^3+B r+C/r+(D r+E/r)J\cdot X+F r J^2.
$$

At the last vertex one pair of stretched bosons supplies a scalar or a triplet, whereas the symmetric square of the source is a scalar plus a spin-two tensor. Only the scalar can couple. Even allowing a separate effective $G(J\cdot X)^2/r$ after reduction leaves the result below intact. Take $G=0$ for the regular polynomial disk.

For even $n\geq 0$ let $R_n$ be the coefficient of $\epsilon$ relative to the leading $n$-source moment. Define $I_m=\int_0^\infty r^m e^{-r^2/2}dr$ and $\rho_n=I_{n+1}/I_{n+2}$. For a single axis the angular mean of $\cos^n\vartheta$ is $1/(n+1)$. Thus $F$ receives $n(n-1)(n+1)/(n-1)=n(n+1)$ for $n\geq2$, while $G$ receives $n(n-1)$, and both vanish for $n=0$. Integrating by parts gives $I_{m+2}=(m+1)I_m$. Consequently

$$
\frac{R_n}{\rho_n}
=A(n+4)(n+2)+B(n+2)+C+n[D(n+2)+E]
+Fn(n+1)+Gn(n-1).
$$

The coefficient of $n^2$ is $K=A+D+F+G$. It has a direct interpretation. The leading exponent $-X^2/2+J\cdot X$ is stationary at $X=J$. Substituting that value in the tree terms of total degree three in $(X,J)$ gives $K|J|^3$. The leading exponent has no first variation there. If the cubic is quoted for the **action**, its sign is opposite. This identification does not require the full integral to localise at the stationary point.

The second difference at $0,2,4$ is $8K$. Since $(\rho_0,\rho_2,\rho_4)=\sqrt{2/\pi}\,(1,2/3,8/15)$, this gives

$$
R_4=\frac85 R_2-\frac8{15}R_0+\frac{64}{15}\sqrt{\frac2\pi}\,K.
$$

If the physical relative coefficients in the same units are $H_n=R_n+\delta_n$, the corresponding formula is

$$
H_4=\frac85 H_2-\frac8{15}H_0+
\frac{64}{15}\sqrt{\frac2\pi}\,K+
\delta_4-\frac85\delta_2+\frac8{15}\delta_0 .
$$

Suppose both protected observables have zero relative half-power and the tree cubic vanishes. A unit extra contribution to the physical zero-source observable can still leave $H_4=8/15$ with $\delta_2=\delta_4=0$. For example choose $A=D=F=G=C=0$, $B=-1/(2\rho_0)$ and $E=1/\rho_0$. These give $R_0=-1$, $R_2=0$. This example only tests inference from protection. It does not assign string theory a nonzero coefficient.

**Status at freeze.** PROVED for the stated reduced model. Neither the tree value nor physical matching follows from this calculation. SWY §5 specifically allow an independent D-term for the four-photon interaction. The open question is which physical terms enter the three discrepancies in one subtraction and field convention.

*OpenAI Codex, blind derivation. This file was frozen before reading the earlier project reports.*
