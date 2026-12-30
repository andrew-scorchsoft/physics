# Referee's report on WAVE-DRAG

D263 · 29 December 2026 · Claude Code agent, fresh referee. No specialist has checked this.

Scripts: `wd_ref_aether.py`, `wd_ref_tests.py`.

**Result.** The inequality survives. I found no fatal error. One table row is wrong, and some assumptions need sharper wording.

## Item by item

| Item | Verdict |
|---|---|
| (a) Smooth at $k=0$, one tensor | Fine, but the argument is missing |
| (b) Poles, signs | Fine; poles aren't needed |
| (c) $F_1(0)=-2\mu$ | Fine |
| (d) $P_T$ formula | Fine **only** for the same motion |
| (e) My own test theories | Agree |
| (f) Table and assumptions | One row **wrong**; assumption 5 too narrow |
| (g) Data | Wording |
| Saito–Yao–Kobayashi | Equations right; credit too thin |

**(a)** Any compact $T_{ij}(t,x)$ gives a compact conserved source, by integrating $T_{0i}$ and $T_{00}$ in time. So the kernel $K_{ijkl}$ between two such sources vanishes outside the cone. Its transform is then analytic near $k=0$ for every $\mathrm{Im}\,\omega>0$.

- Smoothness belongs to the *kernel*, so long-range field stress in the real source doesn't matter.
- $\rho\rho$ and similar terms are already inside $K_{ijkl}$, through $\rho=k_ik_jT_{ij}/\omega^2$.
- At $k=0$ only two invariants exist, neither parity-odd. Elsewhere each helicity depends on $n^2$ only, so it is even in $k$ and the parity-odd part vanishes.
- Scale-freedom gives $\omega^{-2}$, and one $Z$ for static and wave regimes.

**(b)** A tidier proof covers poles, cuts and absorption together. Put $s=n^2$. Positive absorption makes $F_1(s)$ analytic off $0\le s\le V^2$, with positive imaginary part above the cut. So it increases along negative $s$, and $F_1(0)\ge F_1(-\infty)$, which is $-2\mu\ge-2Z$. Double poles break positivity, unstable modes break the cone, polynomials in $n^2$ are singular at $k=0$, and assumption 5 removes $c_a=0$. The sign of $w_a$ is right.

**(c)** Will's $g_{0i}$ ([1403.7377](https://arxiv.org/abs/1403.7377)) has two potentials, $V_i$ and $W_i$, which differ by a gradient. So the transverse part is $-\tfrac12(4\gamma+4+\alpha_1)V_i=-4\mu V_i$, for any $\gamma$. This needs one metric for all matter, and for light if $\gamma$ comes from light.

**(d)** Power per pole is $\propto z\int k^2\,\delta(c^2k^2-\omega^2)\,dk\propto z/c^3$. Right.

- "Same orbit" must mean the same $I_{ij}(t)$.
- If it means the same masses and period, Kepler's law adds a factor $(G_{AB}/G_N)^{4/3}$ at leading order. Pulsar timing and chirp masses use that reading. Under assumption 4 the factor is 1, up to $v^2/c^2$.
- Field stress matters at leading order. A tensor field that hears only the matter's stress radiates **1/4** of the power on a circular orbit.

**(e)** *Einstein–aether*, expanded from the action: $Z=(1-c_{14}/2)/(1-c_{13})$ comes out of both spins. $\mu$ matches the published $\alpha_1$. The gap is $w/2c_V^2$ exactly, with
$$w=\frac{c_{13}^2(2-c_{14})}{2c_{14}(1-c_{13})^2}.$$
Positive for $0<c_{14}<2$.

*Einstein plus a free field $q_{ij}$ coupled to $T_{ij}$* (two tensor waves): $Z$ agrees between spins, and the floor held in three cases.

*A vector constraint with no time-derivative term and the opposite sign of gradient energy*: $\mu=1.18$, $P_T=1$. The floor **fails**, and the kernel depends on direction as $k\to0$. With $c_T=1$ and no ghost wave, it breaks assumption 2 more cleanly than Isenberg's.

**(f)** The bigravity row is right. Otherwise:

- **The scalar-charge row is wrong as written.** Tensor waves couple to the total conserved stress. In scalar–tensor theory, equality still holds for the same $I_{ij}(t)$, whatever the charges. It fails only at fixed masses and period: scalar coupling 0.3 and two uncharged bodies give $0.818<\mu=0.917$. So the row should name $G_{AB}\ne G_N$ and that reading.
- **Isenberg** (I didn't open the source): with no tensor wave, $c_T$ is undefined. If infinite, the floor is trivially zero.
- **Assumption 5 must include spin 2.** A slower tensor wave counts in $Z$, but the quadrupole formula fails for it.
- **Assumption 1** must also cover the distance where $\mu$ and $G_N$ are measured, here 12,000 km, and $V/\omega$ if $V>c$.
- **Missing**: one metric for all matter; a stable, steady, uniform background; arbitrary conserved sources.
- **Linearity** is needed, so theories screened on these scales aren't covered.

**(g)** The arithmetic is right: $-0.0010\pm0.0022$, and about 35 times sharper from $\gamma$ and $\alpha_1$. Four changes:

- GW170817 timed the wave it detected. Say "if there is only one tensor wave".
- The pulsar number is total power, so it tests one side.
- Its masses assume Einstein's theory, a bias of the same order as $1-\mu$.
- LARES 2 needs a link; I couldn't open its source. I confirmed $0.999963(63)$.

**[Saito, Yao and Kobayashi](https://arxiv.org/abs/2402.10459).** Eqs. 56, 58 and 63 give $c^2G_{GW}/G_N=(1+\alpha_H)^2/(1+\alpha_T)-\beta_3/2=\mu$. Eq. 7's footnote then gives $P_T/P_E=\mu/c^3$. I agree they don't state it as frame dragging, or as an inequality. But:

- They need $\alpha_L\ne0$ and a timelike scalar gradient, so Brans–Dicke needs its own source.
- They already tabulate the binary bound on $G_{GW}/(G_Nc_{GW})$, and call it weaker than those on $\gamma$ and $\alpha_1$. Credit that.

## The statement I would sign

> Take a stable, uniform, steady background with a rest frame, in which gravity acts on arbitrary conserved sources as a linear, isotropic response, through one metric shared by all matter. Suppose it has no built-in length or time from the scale where $\mu$ and $G_N$ are measured up to the wavelength; it vanishes outside some finite cone; it can only absorb positive energy; it couples universally to total conserved stress, field stress included; and no spin-1 or spin-2 wave is as slow as the sources. Then, at leading order in $v/c$ and for the same $I_{ij}(t)$, $P_T/P_E\ge\mu/c_T^3$. Equality needs no spin-1 wave coupled to matter and one common tensor speed.

Probability this is right: **93%**. As now worded, about 60%.

## Close

**Verdict:** alive, as a small, sound result. **Chance a further round gives something specialists would use:** 20 out of 100. Limits on $\gamma$ and $\alpha_1$ already say more.

**Best next calculation:** drop scale-freedom and find what floor bigravity does obey.

**What would change my mind:** a healthy local theory with $Z_2\ne Z_1$, or an earlier paper with the sum rule. I did no priority search.
