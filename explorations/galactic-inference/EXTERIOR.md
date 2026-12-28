# Can the unobserved exterior support a high circular speed?

D164, 28 December 2026. This test asks whether an independently capped total
mass can rule out the use of radial pressure to explain an orbit, even if the
outer stress profile is unknown.

**Ways to kill it.** Check whether an existing compactness or orbit bound
gives the same comparison. Then try an arbitrarily slow tail of radial
pressure, a sharply varying mass profile and a lapse tending to a constant
without any derivative fall-off. Any regular example violating the proposed
bound with non-negative tangential pressure would kill it.

## Prior comparisons

* [Karageorgis and Stalker](https://arxiv.org/pdf/0707.3632), Lemma 4.5 and (5.1)–(5.3), have the central variable and its differential identity. In their variables $x=2m/r$, $y=8\pi r^2p_r$, their $w_1=(2-x+y)^2/(1-x)$ is exactly $4A^2$ below. They differentiate with respect to $2\log r$. Their Theorem 4.1(2), for example, gives $w_1\le36$ for an isotropic sphere with non-negative density and pressures. We need a bound tending to 4 on the positive branch at infinity, and retain the sign of $A$ throughout.
* [Andréasson](https://arxiv.org/pdf/gr-qc/0702137), (1.1)–(1.7) and Theorem 1, bounds $2m/r$ above under $p_r+2p_t\le\Omega\rho$ and non-negative radial pressure and density. At $\Omega=1$ this gives $8/9$. See also [Guven and Ó Murchadha](https://arxiv.org/pdf/gr-qc/9903067), abstract and §I, on density variation and stress ordering, and [Martin and Visser](https://arxiv.org/pdf/gr-qc/0306038), Theorems 4–6, on comparisons with a constant-density fluid. These start from interior information. We only use radii from the measurement outwards.
* [Yang and Lü](https://arxiv.org/pdf/2001.00027), §2.1, (2.5)–(2.10), compare the optical potential with Schwarzschild outside the outermost photon sphere using weak and strong energy conditions and asymptotic decay. The lapse comparison below overlaps their conclusion there. Our target is the local derivative with an explicit factor of the enclosed mass. The photon radius consequence also overlaps [Hod](https://arxiv.org/pdf/1701.06587), §III, (27)–(35), for the innermost black-hole photon orbit under his density, radial pressure and trace assumptions.
* Searched the indexed web and arXiv, including full-text search, before the calculation and again for the resulting comparison. Terms covered anisotropic Buchdahl bounds, radial pressure, exterior mass, circular speed, redshift, lapse gradient, Einstein–Vlasov estimates, photon orbits and Riccati comparisons. Checked references around the first two papers, including [the charged case](https://arxiv.org/pdf/0804.1882), proof of Theorem 1, and [higher dimensions](https://arxiv.org/pdf/1506.02858), §3. Indexed GitHub, Zenodo and recent-month searches had limited coverage. The full text of [2610.40843](https://arxiv.org/abs/2610.40843) could not be opened. I found no earlier example of this precise exterior derivative comparison in that screen. The method is close to the known identity, and the search cannot establish priority.

## PROVED under the stated exterior assumptions

Use the [static spherical metric and notation](PRESSURE.md) with zero cosmological constant. Take a measurement radius $r_0>2M$ and assume on $[r_0,\infty)$

$$
 0\le m(r)\le M,\qquad p_t(r)\ge0,\qquad \Phi(\infty)=0.
$$

Here $\Phi$ is the **logarithm** of the positive lapse. The metric must be regular enough for the angular Einstein equation, e.g. $m,\Phi'$ locally absolutely continuous with the equations holding almost everywhere. No shell distributions. No assumed sign of $p_r$ or $m'$, regular centre, density ordering, exterior vacuum or decay rate for $\Phi'$ is needed. If $m$ increases to an ADM mass it supplies the cap $M$. The hypotheses alone need no limit of $m$.

Let a dot denote $r\,d/dr$, $q=\dot\Phi$ and set
$$
 a=\sqrt{1-2m/r},\quad A=a(1+q),\qquad
 b=\sqrt{1-2M/r},\quad Q=\dot{\log b}=\frac{M}{r-2M},\quad
 B=b(1+Q)=\frac{1-M/r}{b}.
$$

Then **$A\le B$** at every such radius. Equality at one radius requires the Schwarzschild solution of mass $M$ from there to infinity.

The angular Einstein equation (Andréasson (1.3) with $\mu=\Phi$, $\lambda=-\log a$) gives
$$
 8\pi r^2p_t=a^2(\dot q+q^2)+a\dot a(1+q),\qquad
 \dot A=\frac{8\pi r^2p_t}{a}-\frac{(A-a)^2}{a}.
$$
In vacuum $\dot B=-(B-b)^2/b$. Subtract, writing $H=A-B$, to get
$$
 \dot H+\left(q+\frac{B}{a}-1\right)H
 =\frac{8\pi r^2p_t}{a}+(a-b)\left(\frac{B^2}{ab}-1\right)\ge0 .
$$
Indeed $0<b\le a\le1\le B$, since $B=(b+1/b)/2$.

If $H$ is positive anywhere, a positive integrating factor on each finite interval keeps it positive thereafter. As $B/a-1\le Q$, it follows on this tail that
$$
 \frac{d}{dr}\big(e^\Phi b H\big)\ge0.
$$
Since $e^\Phi b\to1$, $H$ stays bounded away from zero. But $q=(H+B)/a-1\ge H$ there, forcing $\Phi$ to grow at least logarithmically. This contradiction proves the comparison without assuming $q\to0$.

If $H=0$ anywhere, the same finite-interval argument forces $H\ge0$ thereafter, hence $H=0$. Both terms on the right must vanish. If $a>b$ then $ab<1$, making the second term positive. Thus $a=b$, $q=Q$ and the normalisation gives $\Phi=\log b$ on the tail. Conversely this vacuum exterior gives equality.

## Checks and interpretation

An algebraic cross-check used $S=a^2q-(1-a^2)/2$, $a\dot a=(1-a^2)/2-D$ and $\dot S=2P-q(D+S)$ from radial stress balance. Substitution cancels $D$ and gives $\dot A=2P/a-aq^2$. Symbolic simplification also checked the subtraction and vacuum derivative. A steep smooth mass transition cannot defeat the comparison by itself.

Two tests identify what excludes the pressure tail.

* With $m=0$ and $e^\Phi=C\log(r/\ell)$ on $r\ge r_0>\ell$, $C>0$, one has $q=1/\log(r/\ell)$, $p_t=0$ and $A>1=B$ for $M=0$. This is the [Gallo and Moreschi](https://arxiv.org/pdf/1111.0327) solution (9)–(13) continued outwards. The lapse diverges even though $q\to0$.
* With $m=M=0$ and $\Phi=-k/r$ for $0<k<r_0$, the lapse tends to one, yet $q=k/r>0$ and $8\pi r^2p_t=q^2-q<0$. Allowing tangential tension removes the guarantee.

In particular $q\le Q$. An observed circular geodesic with $0<q<1$ needs $M\ge rq/(1+2q)$. A null circular orbit ($q=1$) needs $r\le3M$. Integrating $q\le Q$ outwards yields $e^\Phi\ge b$. Given a separate cap $M$ and $q>0$, the stronger local statement is
$$
 \frac{m(r)}r\ge\frac12\left[1-\frac{1+(M/r)^2/(1-2M/r)}{(1+q)^2}\right].
$$
For $q\ll1$ and $M/r=O(q)$ this gives $m/r\ge q-O(q^2)$. A loose global cap can make the right side negative. The total mass bound alone does not identify the mass inside the orbit.

**Left open.** This comparison uses a sign condition all the way out. It cannot establish that sign from a finite rotation curve, nor does it supply the independent mass cap.
