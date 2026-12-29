# Frame dragging and preferred frames around a screened body

D263 · 29 December 2026 · Claude Code agent, blind solver. No specialist has checked this.

**Setup.** $X=-\tfrac12(\partial\phi)^2$, $L=fR+\sum A_iL_i+P+Q\Box\phi$, matter minimally coupled, $\phi=t+\psi$. $M^2=2(f+2XA_1)$. $c_T=1$ at every $X$ gives $A_1=0$, $\alpha_V=-\alpha_H$. Write $a=\alpha_H$, $b=\beta_1$. Fields are weak, quasi-static and deep inside the Vainshtein radius. Scripts: `x_blind_rotation.py`, `x_blind_boost.py`, `x_blind_limits.py`.

## 1. Lense-Thirring

**Rotation equation (PROVED, symbolic).** Put $\omega(r)$ into the action. At order $\omega^2$, $R$ gives $k=r^2\sin^2\theta\,\omega'^2/(2N^2B^2)$, with $N^2=-g_{tt}$ and $B^2=g_{rr}$. $L_1$ gives $2Xk$. $L_{2..5}$ give nothing. So
$$\big(r^4 M^2\omega'/(NB)\big)'=\text{matter source},\qquad \omega=\frac{2J}{8\pi M^2r^3}.$$
This agrees with Anson & Babichev (2005.05990), eqs. 15-17. The flux is the conserved matter $J$. The scalar carries none.

**Newton's constant (PROVED for the generic branch, $a+2b\ne0$).** I re-solved the spherical equations. Outside, $X$ is constant, $\psi_0'^2=2G_NM/r$, $\Phi=\Psi$ and $8\pi M^2G_N=1/(1-a-3b)$. My interior $\gamma_1$ matches Dima & Vernizzi. Hence

$$\boxed{\mu\equiv\frac{\Omega_{LT}}{\Omega_{LT}^{GR}}=\frac{1}{8\pi M^2G_N}=1+\alpha_V-3\beta_1=1-\alpha_H-3\beta_1}$$

In functions: $\mu=1-(Xf_X+3X^2A_3)/f$.

**Interior.** It does not matter at leading order. $M^2(X)$ varies only by $O(\Phi)\sim10^{-9}$. Broken screening changes $\Phi$ inside, not the flux $J$. The predicted rate needs only $GM$ from orbits and $C/MR^2$. The latter comes from $J_2$ and the precession constant. An interior change to $J_2$ should cancel, because the torque on Earth equals the reaction from the same exterior field (argument, not computed).

**Close to known.** Anson & Babichev already find two unequal constants, $G_*\neq\tilde G$. They absorb the difference into an unknown density profile. Earth's $J$ is known, so it becomes observable.

**Tests.** GR gives 1. Massless Brans-Dicke gives $(2\omega+3)/(2\omega+4)$, equal to the PPN factor $(1+\gamma)/2$.

**No-decay class ($a=-2b$).** The generic branch fails. Hirano et al. (1903.08399) find $G_{N,out}=1/[16\pi f(1-b)]$, so $\mu=1-b$, but only after a tuning. Without it, $\Phi\neq\Psi$ outside. The abstract of Crisostomi et al. then quotes $\beta_1\lesssim10^{-5}$ from Cassini.

## 2. Preferred frame

In the body's frame the cosmological field is $\phi=t+\mathbf v\cdot\mathbf x+\psi_0$. The boosted static solution has no $\mathbf v\cdot\mathbf x$, so it is a different solution. Are the two equivalent locally?

**(a) Newtonian order (PROVED in the exterior, exact in $v$).** A solution is $\psi=\psi_0+\mathbf v\cdot\mathbf x$ with
$$\Phi=-\frac{G_NM}{r}-K\left(\mathbf v\cdot\nabla\psi_0+\tfrac12v^2\right),\qquad K=\frac{\alpha_H+\beta_1}{1+\alpha_H+\beta_1}.$$
The extra term is a dipole $\propto v\sqrt{2G_NM/r}\cos\theta$. It is first order in $v$ and is not a PPN term. It vanishes only if $\alpha_H=-\beta_1$.

**(b) Matching to the star (NUMERICAL, first order in $v$).** For $K\neq0$ the interior sources a second mode, $\delta\psi\propto r\ln r\cos\theta$. The local scalar gradient then runs with the logarithm of radius, so (a) is not the full answer. For $K=0$ the shift $\mathbf v\cdot\mathbf x$ is exact through the star.

**(c) Order $v\,G_NM/r$ in $g_{0i}$ (PROVED given the uniform gradient).** The scalar momentum density is conserved and falls as $r^{-3}$. Solving for $g_{0i}$, up to a gradient:
$$\alpha_1=-\frac{16(\alpha_H+2\beta_1)}{1+\alpha_H+\beta_1},\qquad \mu-1=\frac{\alpha_1}{8}+K\mu.$$

- If $K=0$: $\alpha_1=-16\beta_1$ and $\mu-1=-2\beta_1=\alpha_1/8$. This is exactly the PPN relation $\mu=(1+\gamma+\alpha_1/4)/2$ with $\gamma=1$. It is an independent check, since (1) and (c) were derived separately.
- If $K\ne0$: $\alpha_1$ is not tied to $\mu$ alone, the PPN form fails, and $\alpha_1$ runs through (b).

**Verdict on boosts.** Not restored at first order in $v$ unless $\alpha_H=\beta_1=0$. $\alpha_2$ needs $g_{00}$ at order $v^2G_NM/r$. I did not compute it.

I also did not derive $\alpha_1$ for quartic Horndeski with $c_T\neq1$.

## 3. Limits

| Data | $\mu-1=-(\alpha_H+3\beta_1)$ | Status |
|---|---|---|
| LARES 2 | $0.001\pm0.0022$; 95%: $[-0.0034,0.0054]$ | errors in quadrature |
| Hulse-Taylor, Dima & Vernizzi | $[-0.0075,0.0025]$, $2\sigma$ | assumes no scalar radiation |
| Double pulsar, Kramer et al. (2112.06795), $\dot P/\dot P_{GR}=0.999963(63)$ | $(-0.4\pm1.2)\times10^{-4}$, 95% | my conversion, same assumptions |
| Lunar laser ranging, $\alpha_1=(-0.7\pm1.8)\times10^{-4}$, 95% | $(-0.9\pm2.3)\times10^{-5}$, so $\beta_1=(0.4\pm1.1)\times10^{-5}$ | only if $K=0$ and $v$ is near the CMB velocity |

- **LARES 2.** The Nature page was paywalled. I opened its abstract, which says only "one-part-in-a-thousand level". The numbers $1.001\pm0.001\pm0.002$ are from the brief.
- **Lunar value.** Taken from Shao & Wex (1209.4503), who cite Müller et al. I did not open Müller et al.
- **Current best on this combination.** The double pulsar, about 35 times tighter than LARES 2, if the Hulse-Taylor argument carries over to its strong-field bodies. LARES 2 matches Hulse-Taylor. Its value is that it is weak-field and needs no radiation model.
- **Dipole (CONJECTURE).** At the Moon the uniform-gradient dipole is about $1.4K$ m/s². The acceleration at the $\alpha_1$ limit is about $10^{-15}$ m/s². This suggests $|K|\lesssim10^{-15}$, loosened by the logarithm, perhaps ten to a hundred times. For Earth, $v$ exceeds the local $\psi_0'$, so the first-order matching in (b) is not valid there. If this survives, it forces $\alpha_H=-\beta_1$ almost exactly.

**Source notes.** The arXiv number 1909.00881 in the brief is "The Speed of Gravity". The Crisostomi, Lewandowski & Vernizzi paper is 1903.11591. Dima & Vernizzi's eq. 16 defines $\gamma_0=\alpha_V-3\beta_1$, but their later text uses $\gamma_0=1+\alpha_V-3\beta_1$. One quick search found no moving-body treatment. That is not a novelty check.

## Leaves open

- Is the $K$ dipole real when $v\gg\psi_0'$?
- What are $\alpha_2$, and $\alpha_1$ in the no-decay class?

**Verdict: alive.** Section 1 is a short step from known results, and LARES 2 is not the best limit. The dipole is the live part. Chance that a further round gives something specialists would use: 50 out of 100.

**Best next calculation:** the full nonlinear axisymmetric solution through a star at $v/\psi_0'\sim30$, matched at the Vainshtein radius.

**What would change my mind:** a nonlinear solution in which the exterior dipole vanishes, or a paper that already has it.
