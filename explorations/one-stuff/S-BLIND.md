# S-BLIND: what $\alpha_2$ can a settling medium have?

D263 · 29 December 2026 · Claude Code agent, blind solver. No specialist has checked this.
Scripts: `s_blind_core.py`, `s_blind_test_aether.py`, `s_blind_media.py`. No prior-art search was made.

**Answer.** With trace-only stress, $\alpha_2\ge\langle c^2/u^2\rangle>0$. It reaches zero only as $u\to\infty$. Longitudinal stress, a non-symmetric $\pi_{ij}$, or a vector coupled to momentum each break the bound. Each then allows $\alpha_2=0$ at finite $u$, by one tuning.

## Method and test

Set $c=1$. Two bodies with constant velocities and $k\cdot v_1=k\cdot v_2=\omega$ exchange one quantum. The source is exactly conserved, so the result does not depend on gauge. Will's metric (arXiv:1403.7377, PPN box) gives

$$\frac{k^2L_{12}}{4\pi G}=1+(\gamma+\tfrac12)(v_1^2+v_2^2)-(2\gamma+2+\tfrac{\alpha_1}2)v_1\!\cdot v_2+(1+\alpha_2)\,\omega^2/k^2 .$$

| Published theory, 4 random points each | Agreement |
|---|---|
| Einstein-aether, Foster & Jacobson gr-qc/0509083 | $\alpha_1,\alpha_2$ to about $2\times10^{-5}$; $\gamma=1$; their $G_N$ |
| Khronometric, Blas & Sanctuary arXiv:1105.5149 | same |

The remaining error is the $O(v^4)$ term.

## Assumptions

- $H$ is quadratic, local, isotropic, time-reversal even, and non-negative for each $k$.
- Matter feels $h_{ij}+D_{ij}$. Here $h_{ij}$ is conjugate to $\pi_{ij}$, and $D_{ij}$ is linear in the other fields $q$.
- The constraint is $2\partial_j\pi_{ij}=-P_i$. This is the question's constraint, rescaled.
- $\rho$ couples to $g\cdot q$. All fields respond quasi-statically: bodies move slower than the waves.
- $q$ has stiffness $k^2K$ and inverse mass $N$, so $u^2$ are the eigenvalues of $NK$. Let $x=K^{-1}g$ and $S=g\cdot x$ (Newton's force is $S/k^2$).
- $\langle1/u^2\rangle=x^TN^{-1}x/S$. This is the average of $1/u^2$ over scalar modes, weighted by each mode's share of the force. The weights are positive.

## (a) Trace-only stress: PROVED under these assumptions

$D_{ij}=\delta_{ij}\,d\cdot q$. The general kinetic energy is $A(\pi_{ij}^2-\lambda\pi^2)+\pi\,c\cdot p+\tfrac12pNp$, where $\pi$ is the trace.

1. The constraint fixes the transverse part of $\pi_{ij}k_j$. Its energy gives the $v_1\cdot v_2$ term, so $\gamma=1,\alpha_1=0$ force $A=4S$.
2. It also fixes $\pi_{LL}\propto\omega\rho/k^2$, by mass conservation. The scalars' motion is $\dot q\propto\omega x\rho/k^2$, the same form.
3. The rest is a maximum over the free momenta $p$ and $\pi=t$. At $p=t=0$ the traceless tensor costs $\tfrac32A\pi_{LL}^2$. This gives $-3\omega^2/k^2$, while $\gamma=1$, $\alpha_1=0$ give $-4+1=-3$ for longitudinal motion. So this point alone gives exactly $\alpha_2=0$.
4. Therefore
$$\alpha_2=\tfrac2S\max_{p,t}\Big[p\cdot x-t\,c\cdot p-\tfrac12pNp-A(\tfrac12-\lambda)t^2-\tfrac A2t\Big]$$
$$=\Big\langle\frac1{u^2}\Big\rangle+\frac2S\,\frac{(c^TN^{-1}x+A/2)^2}{4A(\frac12-\lambda)-2c^TN^{-1}c}.$$

Positive energy makes the last denominator positive. Hence $\alpha_2\ge\langle1/u^2\rangle\ge1/u_{\max}^2$.

The bound is tight. The extra term vanishes if $\lambda\to-\infty$ (trace costs infinite energy), or if $c^TN^{-1}x=-A/2$. With $c=0$ it is $1/(1-2\lambda)$, between 0 and 3. Any $\alpha_2$ from $\langle1/u^2\rangle$ to $\langle1/u^2\rangle+3$ can therefore occur.

**FALSE:** "tuning the trace modulus can cancel the retardation." It only adds.

## (b) Longitudinal stress: bound fails

Let the static response be $D_{ij}\propto\delta_{ij}+b\,\hat k_i\hat k_j$. Conservation turns $\hat k_i\hat k_jT_{ij}$ into $\omega^2\rho/k^2$. So $\alpha_2$ gains $2b$:

$$\alpha_2=\langle1/u^2\rangle+2b+(\text{extra}\ge0).$$

Positivity does not fix the sign of $b$, because it is a cross-response. An ungauged tensor $s_{ij}$ with local elastic terms supplies it. Zero needs $2b=-\langle1/u^2\rangle-$extra. A kinetic mixing $\pi_{ij}p^s_{ij}$ with such a tensor is this same case after a change of variables.

## (c) Antisymmetric part

If $\pi_{ij}$ is non-symmetric, let its antisymmetric modulus be $B$. The transverse part can then relax, but the longitudinal part cannot. With infinite trace cost,

$$\alpha_2=\langle1/u^2\rangle-3A/B .$$

Zero needs $A/B=\langle1/u^2\rangle/3$. The bound returns as $B\to\infty$. A separate antisymmetric field outside the constraint changes nothing: at parity-even linear order it has no scalar part to mix with $\rho$ or $\pi_{LL}$.

## (d) Vector coupled to momentum

This drops "nothing else couples to momentum". Let the coupling be $g_ww\cdot P$, with transverse and longitudinal stiffness $c_T^2,c_L^2$, and $g_{T,L}=g_w^2/(c_{T,L}^2S)$. With infinite trace cost,

$$\alpha_2=\langle1/u^2\rangle+g_L-\tfrac34g_T .$$

Zero needs $c_T^2<\tfrac34c_L^2$ and one tuned strength. Vectors that couple to neither momentum nor longitudinal stress stay in (a).

## Numerical check (full 3D response, $H\ge0$ to rounding)

| Medium | $\langle1/u^2\rangle$ | $\alpha_2$ found | formula |
|---|---|---|---|
| (a) 8 random | 0.027 to 1.26 | 0.207 to 2.089 | agree to $10^{-5}$ |
| (b) untuned / tuned | 0.138 / 0.124 | −0.30242 / 0.00000 | same |
| (c) $A/B=0.3$ / 0.129 | 0.388 | −0.51235 / 0.00000 | same |
| (d) untuned / tuned | 0.388 | 0.26265 / 0.00000 | same |

All have $\gamma=1$ and $|\alpha_1|\lesssim10^{-6}$. A search of 200,000 positive parameter sets found no negative extra term.

## Limits on $u$

| Source | Limit | Case (a) |
|---|---|---|
| Two solitary pulsars, Shao et al. arXiv:1307.2552 (95%) | $1.6\times10^{-9}$ | $u>25{,}000\,c$ |
| Sun's spin, Nordtvedt 1987, as quoted by Shao et al. | $2.4\times10^{-7}$ | $u>2{,}041\,c$ |

Here $u$ means $\langle1/u^2\rangle^{-1/2}$, so at least one force-carrying mode must be this fast. I did not open Nordtvedt's paper. The pulsar limit is on the strong-field $\hat\alpha_2$, so using it here is an assumption. Both assume the CMB frame.

In (b) to (d) no speed limit follows. For $u\sim c$ the cancellation must hold to about $10^{-9}$. I found no symmetry in the assumptions that enforces it.

## A problem with the premises

For symmetric $\pi_{ij}$, the only local $k^2$ stiffness for $h_{ij}$ that respects the constraint is $a\,k^2(|h_{TT}|^2-2\zeta^2)$, where $\zeta$ is the transverse trace. **PROVED:** locality needs the $\hat k^4$ terms to cancel, which fixes the $-2$. It is indefinite, so positivity forces $a=0$, and mixing cannot rescue it. Only $k^4$ stiffness remains. Those waves slow down at long range, and the first post-Newtonian form fails once they are slower than the bodies (NUMERICAL). So (a) holds only below some distance. A non-symmetric $\pi_{ij}$ allows positive $k^2$ stiffness, but that is case (c), where the bound fails.

## Verdict

**Alive**, as a conditional no-go. Chance a further round gives something specialists would use: 30/100.

**Next calculation:** does case (c), with its healthy $k^2$ stiffness, have any symmetry that fixes $A/B$?

**What would change my mind:** a published version of this bound, or a positive local medium in case (a) with $\alpha_2<\langle1/u^2\rangle$.
