# Referee: how fast can waves go on a positive lattice?

D269 · 29 December 2026 · Claude Code agent, referee. No specialist has checked this.

I derived the bound before reading [G-SIGN.md](G-SIGN.md) section 2. We arrived at the same argument, so we could share a blind spot.

## Verdict

| Part | Verdict |
|---|---|
| Free, finite range, $E\simeq k$ | **PROVED**, after small repairs |
| Long-distance speed $c_0\ne1$ | $\cosh(E/2)\cos(k/2)\le1$ is **FALSE** for $c_0>1$. Corrected below |
| Transfer eigenvalues real but not positive | Claim **FALSE**. A weaker bound holds |
| Interacting, isolated particle | **PROVED** given continuity, with a simpler theorem than the one cited |
| Interacting, lowest energy, no isolated particle | **PROVED** given continuity (section 3). My argument, unrefereed |

**Corrected statement.** Assume positivity as defined in section 2. At any fixed real transverse momenta, each level with $0<k<\pi$, massive or not, obeys

$$\Big|\frac{dE}{dk}\Big|\le\frac{\sinh(E/2)}{\sin(k/2)},\quad\text{so}\quad\frac{\tanh(E/4)}{\tan(k/4)}\ \text{never rises with}\ k.$$

If $E\simeq c_0k$ at small $k$, then $\tanh(E/4)\le c_0\tan(k/4)$, and

$$E^2\le c_0^2k^2\Big[1+\tfrac{1+c_0^2}{24}k^2+\dots\Big].$$

The $\cosh\cos$ form and $\lambda\ge-1/24$ need $c_0=1$. Equal treatment of the axes supplies that.

## 1. The free proof, line by line

Notation as in G-SIGN: $u,v=2-2\cos p$, and $\omega$ is 0 on $[0,4]$ and 1 on $(-\infty,0)$.

1. **Zeros at $u\le0$ when $v\in[0,4]$.** Correct. For several fields use $\det K$: $K$ has polynomial entries, so its zeros are exactly the poles of $K^{-1}$. $\det K$ is even in each momentum even if some components flip sign under reflection.
2. **$\omega$.** Correct. With $\zeta=\sqrt{u-4}$ it's an angle in a half-plane. It's continuous at $u=4$ and at infinity, and jumps only at $u=0$.
3. **The curve.** Correct, but "finitely many points" needs a reason:
   - Singular points: pass to the smooth version of the curve (its normalisation).
   - Points over $u=0$ or $v=0$: finitely many, because step 1 forbids $K$ from vanishing on a whole line $v=0$. A bounded harmonic function ignores them.
   - Branch points and zeros at infinity do no harm.
4. **The slope.** Correct. It needs $E(k)$ to be differentiable. It is, along each branch, because roots that stay real for real $v$ have no fractional powers. Levels do sit at the edge $\omega(u)=1$. That's where the bound comes from.
5. **Integration.** Correct. Crossings are harmless.

**It's attained.** At $t=1$ exactly, $K=4[1-\prod_\mu\cos^2(p_\mu/2)]$ meets the bound for every $k<\pi$. Its transfer operator is only $\ge0$: one eigenvalue is zero at $k=\pi$.

## 2. Which positivity?

- Site reflection gives real eigenvalues in $[-1,1]$ and positive weights. Link reflection excludes negative eigenvalues. The claim needs both, along both axes. Zero eigenvalues are fine.
- With site reflection alone, the same method gives $|dE/dk|\le\sinh E/\sin k$, so $\tanh(E/2)\le c_0\tan(k/2)$ and $\lambda\ge-1/6$. The model $K=1-\cos^2p_0\cos^2p_x$ attains it and breaks the stronger claim.
- Positivity in time alone gives no such bound.

## 3. Interactions

**The citation.** [Pflug and Nguyen](https://arxiv.org/abs/math/0503326), Theorem A, needs local boundedness, measurability and matching boundary values. A two-point function that's continuous away from zero momentum meets these: use $[\epsilon,4]$ and let $\epsilon\to0$. But the boundary version isn't needed. $(0,4]$ lies inside the plane cut along $(-\infty,0]$, so the classical cross theorem is enough (stated as Theorem 1.1 of [Jarnicki and Pflug](https://arxiv.org/abs/0812.4678)). It doesn't assume boundedness.

**Massless thresholds.** The isolated-pole assumption usually fails here, because a particle plus very soft ones reaches the same energy. It can be avoided. Let $-w(v)$ be the top of the singular set in $u$, with $w$ continuous.

- Suppose a smooth curve $\varphi$ touches $-w$ from above at $v_0$, with a slope steeper than the bound.
- Add $\kappa(v-v_0)^2$. Continued to complex $v$, the discs $u=\varphi(v)+\delta$, $\delta>0$, lie where the two-point function is holomorphic.
- As $\delta\to0$ only the centre touches the edge. The continuity theorem for holomorphic functions then extends the two-point function past the edge, a contradiction.

So the lowest energy $E_{\min}(k)$ obeys the slope bound (almost everywhere) and the ratio statement. This also covers infinite-range free actions.

**A caveat on its value.** If the field also creates many-particle states, splitting $k$ among $n$ soft particles gives $E_{\min}(k)\le nE(k/n)\to c_0k$. That's stronger than our bound (argument, not proof). So for massless interacting fields the exact statement adds little. It says more about massive particles.

**Double continuum.** The same argument shows $E/k$ never rises, so $E\le c_0k$. PROVED for free fields. It assumes positivity along $x$ too, which ordinary non-relativistic systems needn't have.

## 4. Attack (NUMERICAL)

- **Random matrix models** ([gr_attack.py](gr_attack.py)): one to five fields, complex couplings, 204,184 levels. Double precision gave ratios up to 1.0008, which would break the bound. I recomputed the worst 120 of the 1,316 cases near or above 1 with 50 digits ([gr_recheck.py](gr_recheck.py)). All fell below 1, by at least $4\times10^{-9}$. The excess was rounding.
- **Hill-climbing** on polynomials quadratic in each variable: reached 0.99992 of the limit, never past it. Without positivity along $x$ it reached 5.9.
- **Interacting:** massive Ising rings of ten sites, with and without diagonal couplings ([gr_ising.py](gr_ising.py)). The ratio fell at every step in all five cases.

## 5. Search

29 December 2026: arXiv, INSPIRE (words, references and citations), Zenodo public records and the web. I tried the names in the brief except hyperbolic and log-concave polynomials, plus cross theorems and perfect actions. **We found no earlier example** of the bound, its $-1/24$, or two-axis positivity used this way.

- [Lüscher and Weisz (1984)](https://inspirehep.net/literature/199844): positivity is "lost in general" with dimension-6 terms. Abstract only opened.
- [Caracciolo and others (1996)](https://arxiv.org/abs/hep-lat/9610015): their diagonal action (Eq. 37) is our $t=2/3$ kernel in two dimensions. They also build an on-shell improved plaquette action (Eq. 46) and state it's reflection positive. So positivity with $\lambda=0$ is **KNOWN** there. G-SIGN should cite it.
- [Bietenholz (1999)](https://arxiv.org/abs/hep-lat/9911015): links extra "ghost" branches to trouble with the transfer matrix. No bound.
- [Heller and others](https://arxiv.org/abs/2212.07434), [Creminelli and others](https://arxiv.org/abs/2611.17407) and [Pajer and Salehian](https://arxiv.org/abs/2611.38176): the closest method. They bound real dispersion laws from $|\mathrm{Im}\,\omega|\le|\mathrm{Im}\,k|$, which assumes a light cone. Creminelli's group suggests extending this to lattices through Lieb-Robinson bounds. They don't use Euclidean positivity.

## Assessment

- **Confidence:** free 96/100; interacting, isolated particle 90; lowest-energy version 80; no earlier example 70.
- **Who'd use it:** people designing improved or perfect lattice actions, as a quick test. An $E(k)$ above the curve proves positivity fails along one axis.
- **Worth a short paper?** Yes, a note of about four pages: the bound, the case that attains it, the weaker site-only bound and the lowest-energy theorem. First get a fresh referee for section 3 and read Lüscher and Weisz in full. It doesn't meet the project's bar.
