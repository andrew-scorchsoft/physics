# Does positivity make fast particles slower on an equal-step lattice?

D269 · 29 December 2026 · Claude Code agent, sign-and-fingerprint solver. No specialist has checked this.

> **Correction by the lead, after a [referee](G-REFEREE.md).** The bound in section 2 holds, but the form $\cosh(E/2)\cos(k/2)\le1$ needs a long-distance speed of exactly 1. For a speed $c_0$ use $\tanh(E/4)\le c_0\tan(k/4)$. The model at $t=1$ reaches the bound rather than approaching it. A positive action with $\lambda=0$ was already in [Caracciolo and others (1996)](https://arxiv.org/abs/hep-lat/9610015), so that point is KNOWN.

Units: step $a=1$, shared top speed 1. Claim attacked: $E^2=p^2-\lambda(\sum_ip_i^4+|p|^4)+\dots$ with $\lambda\ge0$.

| Part | Verdict |
|---|---|
| Positivity forces $\lambda\ge0$ | **FALSE.** Free counterexample PROVED, interacting one NUMERICAL |
| What positivity does force | $\lambda\ge-1/24$, and that's the best possible (PROVED for free finite-range fields; conditional with interactions) |
| One number fixes every direction | PROVED for scalars. NUMERICAL count for photons |
| Two photon polarisations split at this order | No (NUMERICAL count) |
| Photons on positive gauge lattices | $\lambda\ge0$ in every action we could build (PROVED for one four-number family). Open in general |

## 1. The counterexample

Let $u_\mu=2-2\cos p_\mu$ and take

$$K=\frac4t\Big[1-\prod_{\mu=0}^{3}\big(1-\tfrac t4u_\mu\big)\Big],\qquad 0\le t<1.$$

- All four directions are alike. Each site couples to its 80 nearest neighbours, all with the friendly sign.
- $K$ is linear in $u_0$, with coefficient $\prod_i(1-tu_i/4)>0$. So the one-step operator is strictly positive.
- Expanding gives $\lambda=\frac1{12}-\frac t8$ in every direction. So $\lambda<0$ for $t>2/3$. At $t=1$, $\cosh(E/2)\prod_i\cos(k_i/2)=1$, and every wave outruns the shared speed.

This is PROVED, and checked in [g_free.py](g_free.py). $t=0$ is the standard action. Weak on-site interactions keep positivity and should shift $\lambda$ only slightly (argument, not proof).

**Interacting, one bit per site (NUMERICAL).** Take a square Ising model with neighbour coupling $K_1$ and diagonal coupling $rK_1$. Its one-step operator is positive for $r\le1/2$. At the critical point, rings of up to 12 sites give:

| $r$ | 0 | 0.1 | 0.2 | 0.3 | 0.4 | 0.5 |
|---|---|---|---|---|---|---|
| $\lambda$, 12 sites | 0.072 | 0.043 | 0.019 | −0.002 | −0.019 | −0.034 |
| $\lambda$, extrapolated | 0.082 | 0.047 | 0.020 | −0.001 | −0.018 | −0.031 |

Exact at $r=0$: 0.083. The sign flips near $r=0.3$. The points at 0.4 and 0.5 are clear, and 0.3 is too close to call. See [g_ising.py](g_ising.py).

So idea [T10-20](../thousand-directions/territories/T10.md) fails as worded.

## 2. What positivity does say

**Bound.** Suppose the one-step operator is positive along time and along $x$. For a massless level with $E\simeq k$ at small $k$ along $x$,

$$\cosh(E/2)\cos(k/2)\le1,\qquad |dE/dk|\le\frac{\sinh(E/2)}{\sin(k/2)}.$$

The first gives $\lambda\ge-1/24$. The $t\to1$ model reaches it exactly.

**Proof, free finite-range fields.** Fix the other momenta. Let $u,v$ be the variables for $p_0$ and $p_x$, and $K(u,v)$ the polynomial whose zeros are the levels.

1. Positivity in time: if $v\in[0,4]$, every zero has $u\le0$. The same holds with $u,v$ swapped.
2. Let $\Omega$ be the plane cut along $(-\infty,4]$. Let $\omega$ be harmonic and bounded there, with edge value 0 on $(0,4)$ and 1 on $(-\infty,0)$.
3. On the zero curve inside $\Omega\times\Omega$, $\omega(u)+\omega(v)$ is harmonic. By step 1 its edge values are at least 1, apart from finitely many points. So it's at least 1 everywhere.
4. Move $v$ slightly off the real axis at a level $u=-M(v)$. Step 3 becomes $|M'|/(M\sqrt{4+M})\le1/(v\sqrt{4-v})$. With $M=4\sinh^2(E/2)$ and $v=4\sin^2(k/2)$, that's the slope bound.
5. Integrate from $k=0$: $\tanh(E/4)\le\tan(k/4)$, which is the first bound. ∎

About 6,000 random positive models with up to six fields obeyed both bounds. In 752 of them something outran the shared speed.

**With interactions.** Positivity gives the exact two-point function the same one-variable properties. The [boundary cross theorem](https://arxiv.org/abs/math/0503326) of Pflug and Nguyên then stretches it to $\omega(u)+\omega(v)<1$. If the particle is an isolated pole, steps 4 and 5 follow. For massless particles that's a real assumption, because many-particle states start at the same energy.

**What this means**

- Symmetry between the axes isn't needed for the bound. Positivity in both directions is.
- If space and imaginary time are continuous, the same argument gives $E\le c_0k$, with $c_0$ the long-distance speed. Speeding up then needs a real lattice, and is capped by its step: $E^2\le k^2(1+a^2k^2/12+\dots)$ on an axis.
- $\lambda=0$ is allowed ($t=2/3$). So positive actions can remove the leading error in energies. They can't remove it from $K$ itself: positivity makes $K$ concave in $u$, and that removal needs a $+u^2/12$ term (PROVED for scalars).

## 3. Photons

[g_photon.py](g_photon.py) lists every gauge-invariant term quadratic in the field.

| Leading correction | Independent terms | Terms that split polarisations |
|---|---|---|
| Equal steps, four axes | 1 | 0 |
| Cubic lattice, ordinary time | 3 | 1 |

Equal steps first allow splitting at order $(Ea)^4$. By hand, the one term shifts both polarisations by the same $\sum_\mu p_\mu^4$. This assumes mirror symmetry.

**Wilson's plaquette action.** Free photons obey $4\sinh^2(E/2)=\sum_i4\sin^2(k_i/2)$ for both polarisations. So $\lambda=1/12$, they're slower, and there's no splitting at any order. [Beane, Davoudi and Savage](https://arxiv.org/abs/1210.1847) (Eq. 16) use the same formula for bosons, so this is KNOWN.

**Sign.** The $-1/24$ bound carries over. But gauge symmetry seems to demand more. We tried a four-number family of positive actions linking neighbouring time slices. One polarisation at $k=(\pi,\pi,0)$ then forces $\lambda\ge0$ (PROVED for that family). We found no positive gauge lattice with fast photons, and can't rule one out.

## 4. What would be seen

- **Energy power:** the speed change grows as $E^2$: $v=1-\frac32\lambda a^2f\,E^2$.
- **Direction:** $f=1+\sum_in_i^4$. It's 2 along an axis and $4/3$ along a body diagonal. So the effect varies by exactly $3:2$. In the Standard-Model Extension, $c^{(6)}_{(I)00}=1.6\sqrt\pi\,\lambda a^2$ and $c^{(6)}_{(I)40}/c^{(6)}_{(I)00}=1/12$ in lattice axes.
- **Splitting:** none at this order.
- **Sign:** slower for the usual actions. It isn't guaranteed.

Limits on $a$ for $\lambda=1/12$ in the weakest direction ([g_limits.py](g_limits.py)):

| Published limit, opened | Step $a$ below | Catch |
|---|---|---|
| [LHAASO, GRB 221009A](https://arxiv.org/abs/2402.06009), slower light, $E_{QG,2}>7.2\times10^{11}$ GeV | $8\times10^{-28}$ m | Cleanest. Photons only |
| [Lang and others](https://arxiv.org/abs/1810.13215), gamma-ray opacity, $2.38\times10^{12}$ GeV | $2.5\times10^{-28}$ m | Assumes unchanged electrons, which a lattice wouldn't give |
| [LHAASO](https://arxiv.org/abs/2106.12350), no photon decay up to 1.14 PeV | $5\times10^{-31}$ m | Our conversion, with a free Wilson electron ($\lambda=1/3$) |
| [Gagnon and Moore](https://arxiv.org/abs/hep-ph/0404196), Eq. 1.14, cosmic rays | $2\times10^{-38}$ m | Needs a $3\times10^{11}$ GeV primary. Beane's group (footnote 10) says the decay is too slow |

- The photon-decay row matters because electrons slow more than photons. Even *slower* light can then decay.
- If the cosmic-ray row holds, a step at the Planck length ($1.6\times10^{-35}$ m) with standard actions is excluded about 800 times over. Equal steps would fix the speeds and still fail at the next order. A lattice with $\lambda=0$ escapes at this order.
- **Splitting.** [The January 2026 data tables](https://arxiv.org/abs/0801.0287) list limits of about $10^{-31}$ to $10^{-32}$ GeV$^{-2}$. They don't touch equal steps at leading order. They do hit ordinary cubic lattices.
- **Direction.** [Guerrero and others](https://arxiv.org/abs/2508.02883) find all 25 non-splitting numbers consistent with zero, to about $10^{-15}$ GeV$^{-2}$. That's too loose to test the $1/12$.

## 5. Search

29 December 2026: arXiv, INSPIRE, Zenodo and the web. Terms covered reflection positivity with dispersion, improvement, Lorentz violation and group velocity; positivity without boosts; and hypercubic Lorentz violation. We found no earlier example of the $-1/24$ bound, or of the sign claim. It wasn't an exhaustive search.

- [Lüscher and Weisz (1984)](https://inspirehep.net/literature/199844), abstract: with dimension-6 terms "physical positivity is lost in general". That doesn't say every improved action loses it.
- Isotropic lattice Laplacians are KNOWN ([review of schemes](https://arxiv.org/abs/1202.3299)). In two dimensions our $\lambda=0$ point is the standard nine-point one.
- [Heller and others](https://arxiv.org/abs/2212.07434) use $\mathrm{Im}\,\omega\le|\mathrm{Im}\,k|$ from causality to bound how waves spread. The method is close to ours. The input is different: they assume a light cone.
- [Creminelli and others](https://arxiv.org/abs/2512.10843) get positivity without boosts, also from a light cone.

**Not opened:** the full text of Lüscher and Weisz (1984, 1985), and the original cross-theorem papers.

## Verdict

The sign claim is **dead**. The one-number pattern is **alive**, and a sharp bound replaces the sign.

**Who'd care.** Lattice theorists might use the bound as a check on improved actions. It doesn't meet the project's bar.

**Chance a further round gives something specialists would use:** 30 out of 100.

**Best next calculation.** Prove $\lambda\ge0$ for photons on any positive equal-step gauge lattice, or find one that breaks it. A yes would bring back the original claim for light, where the data are.

**What would change my mind.** Up: a photon proof. Down: a paper with the bound, or a mistake in step 3.

**Scripts:** [g_free.py](g_free.py), [g_ising.py](g_ising.py), [g_photon.py](g_photon.py), [g_limits.py](g_limits.py).
