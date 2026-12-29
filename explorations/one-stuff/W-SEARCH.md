# W-SEARCH: has anyone published the floor on gravitational-wave power, and who would use it?

D263 · 29 December 2026 · Claude Code agent, priority searcher and assessor of use. No specialist has checked this.

## Short answer

- **The inequality** $P/P_{GR}\ge\mu=\frac12(1+\gamma+\alpha_1/4)$ for a whole class: **no earlier example found**.
- **Its equality case is already in print, in pieces.** Saito, Yao and Kobayashi (2024) give every formula needed. Combining two of them gives $c_T^2G_{gw}/G_N=\mu$ exactly, for a wide family of scalar-tensor theories. They also say that $\gamma$ and $\alpha_1$ limit those parameters better than pulsar decay does. This must be cited, and it shrinks our claim.
- **The method is known.** Causality tying the helicity parts together at $k\to0$ is published for currents.
- What's left is the step from "these theories satisfy an equality" to "no causal, positive theory can go below it".

$G_{gw}$ is the coupling of matter to tensor waves, and $c_T$ is their speed with $c=1$.

## The closest paper

[2402.10459](https://arxiv.org/abs/2402.10459), "PPN meets EFT of dark energy". Scope: scalar-tensor theories whose scalar has a timelike gradient, including khronometric gravity and theories with only two tensor modes. It assumes $\alpha_L\ne0$, so that screening can be ignored. It has:

- eq. (7): $M^{-2}=8\pi G_{GW}c_{GW}^2$
- eq. (58): $G_N=\dfrac{2(1+\alpha_T)^2}{2(1+\alpha_H)^2-(1+\alpha_T)\beta_3}\,G_{GW}$
- eq. (63): $\alpha_1=4\left[\dfrac{2(1+\alpha_H)^2}{1+\alpha_T}-\dfrac{1+\alpha_H}{1+\alpha_T}-1-\beta_3\right]$, with $\gamma=\dfrac{1+\alpha_H}{1+\alpha_T}$ from eq. (56)

Eliminate $\alpha_H$ and $\beta_3$ (sympy, difference exactly zero):

$$c_{GW}^2\,\frac{G_{GW}}{G_N}=\frac12\left(1+\gamma+\frac{\alpha_1}{4}\right).$$

Their eqs. (60) and (62) already say this in one line: the shift equation carries the same $M^2$ as the waves. They don't write the combined relation, and they claim no bound. But they do say of the pulsar limit on $G_{GW}/G_N$: "This bound is weaker than those on $\gamma^{PPN}$ and $\alpha_1^{PPN}$". So the main practical use is in print for this family. INSPIRE lists six papers citing it. I opened four and saw no such relation in a text search.

## The published theories all fit (algebra checked here)

| Theory | Source for the formulas | Result |
|---|---|---|
| Brans-Dicke | standard textbook forms, not re-opened | $G_{gw}/G_N=(1+\gamma)/2$. Equality |
| Khronometric, two-tensor-mode theories | 2402.10459, sec. V | Equality |
| Einstein-aether with $c_T=1$ | [1311.7144](https://arxiv.org/abs/1311.7144) eq. (3); [2104.04596](https://arxiv.org/abs/2104.04596) eqs. (10)-(14) | $G_{gw}/G_N=1+\alpha_1/8$. Equality |
| Einstein-aether, any $c_T$ | same | **Strict inequality**, below |

For aether the excess has a closed form:

$$c_T^2\frac{G_{gw}}{G_N}-\left(1+\frac{\alpha_1}{8}\right)=\left(1-\frac{c_{14}}2\right)\frac{c_{13}^2\,c_T^2}{2c_1-c_1^2+c_3^2}.$$

This is non-negative when the spin-1 waves carry positive energy, by the sign rule in Jacobson's review (below), with $c_T^2>0$ and $c_{14}<2$. I didn't find it written anywhere. It's the cleanest worked example of the general claim: *the excess is the vector waves' share*.

**So after GW170817 the usual single-field Lorentz-violating theories sit on the floor, not above it.** The inequality only does extra work when several tensor or vector fields act, or in media nobody has written down.

## Other close work

| Paper | What it has | What it lacks |
|---|---|---|
| Creminelli and others, [2405.09614](https://arxiv.org/abs/2405.09614), sec. 6 | Same method for light in media: microcausality and positivity give $\varepsilon(0)\ge1/\mu(0)$, so only diamagnetism is limited | No gravity |
| Creminelli and others, [2512.10843](https://arxiv.org/abs/2512.10843), sec. 3 | "The various helicity contributions must be compatible in the limit $k\to0$", for currents and the stress tensor | No exchange, no binary, no PPN |
| Jacobson, [0801.1547](https://arxiv.org/abs/0801.1547), sec. 4 | With $\alpha_{1,2}=0$, "energy positivity ... requires mode speeds greater than unity" | One theory. No statement about power |
| Beltrán Jiménez, Piazza and Velten, [1507.05047](https://arxiv.org/abs/1507.05047), eq. (4) | $P=G_{gw}\dddot Q^2/(5c_T)$, with $G_{gw}$ free | No floor |
| Santos de Jesus, Velten and Piazza, [2211.10736](https://arxiv.org/abs/2211.10736) | $G_{gw}/G_N$ to $10^{-4}$. Both signs allowed | No floor |
| Dima and Vernizzi, [1712.04731](https://arxiv.org/abs/1712.04731) | Screened theories: $\gamma_0=1-\alpha_H-3\beta_1$ for the same ratio, with parameters of either sign | Nonlinear, so outside our assumptions |
| Sawicki and others, [1612.02002](https://arxiv.org/abs/1612.02002) | Changed wave propagation implies gravitational slip, class by class | Not emission or frame dragging |
| Carlip, [gr-qc/9909087](https://arxiv.org/abs/gr-qc/9909087) | Conservation laws and quadrupole radiation force aberration to cancel in "any causal theory" | Scaling only, no size |
| Will, [astro-ph/0301145](https://arxiv.org/abs/astro-ph/0301145), eq. (8) | $g_{0i}=-2(1+\gamma+\alpha_1/4)V_i$, confirming $\mu$ | No radiation |
| Guo, [2607.21621](https://arxiv.org/abs/2607.21621) | Spectral positivity for emergent tensor exchange | Lorentz covariant |

**Will 1977.** I read the abstract only. It covers dipole radiation in Brans-Dicke, Rosen, Ni and Lightman-Lee theories. A related abstract (*Gen. Rel. Grav.*, doi 10.1007/BF00766292) says the last three "predict an orbital period increase". That's consistent with our positivity assumption failing there, but I didn't check the mode energies.

## The related claim, $\alpha_2\ge\langle c^2/u^2\rangle$

No earlier example found for the weighted inequality. The idea that $\alpha_2$ measures the speed of gravity is **KNOWN**. In Rosen's theory $\alpha_2=c_0/c_1-1$ and $c_g=\sqrt{c_1/c_0}$ ([gr-qc/0310101](https://arxiv.org/abs/gr-qc/0310101)), so $\alpha_2=c^2/c_g^2-1$. Will's review table ([gr-qc/0103036](https://arxiv.org/abs/gr-qc/0103036)) also has $c_0/c_1-1$. The review 1106.2476 prints $v_g^2/c^2-1$, which looks inverted. Our version has no $-1$. Explain that difference, or a reader will think it's a slip.

## What I searched

arXiv API (40 queries), INSPIRE (title and full-text queries), Zenodo public records (11 queries) and the web (9 queries). By title, I scanned the INSPIRE papers citing Will 1977, Foster, Blas-Sanctuary, Yagi, 1507.05047, Hertzberg's 2005.01744, 2207.14224, 2312.08440 and 2405.09614. INSPIRE lists no citations for 2211.10736, and Semantic Scholar refused the request. Not covered: Will's full 1977 paper, his textbook, Lee-Lightman-Ni, Nutku, and tensor-multi-scalar papers. A textbook remark could still exist.

## Who would use it?

**Pulsar tests: modestly.** Cassini gives $\gamma-1=(2.1\pm2.3)\times10^{-5}$. Lunar ranging gives $\alpha_1=(-0.7\pm0.9)\times10^{-4}$, as quoted in 2104.04596. Together $\mu-1=(0.2\pm1.6)\times10^{-5}$. The double pulsar gives $0.999963(63)$ ([2112.06795](https://arxiv.org/abs/2112.06795)). So the floor is about four times tighter than the data, on the low side only. It uses weak-field values, and neutron stars need strong-field ones. A real use is interpretation: a confirmed deficit would point to a failed assumption, not to an ordinary extra field.

**Theory builders: yes, as a quick check.** Compute the frame dragging and you know the least radiation.

**Siren distances: no.** A constant $G_{gw}$ multiplies both the signal and the frequency drift, so it cancels in the distance. Only extra wave types, or a coupling that changes over time, would show. Drop this selling point.

**Interesting or trivial?** Both reactions are likely. The proof is short, and the known theories only reach equality. But linking two separately measured numbers without choosing a theory is appealing. It's a good short note, not a breakthrough. It doesn't meet the bar.

**Best single sentence:** *If gravity is causal, isotropic and universal, and its waves carry positive energy no faster than light, then the frame dragging we measure near Earth sets the least power a slow binary can radiate; the familiar single-field theories sit exactly on that limit.*

## Verdict

- Inequality: **no earlier example found**. Equality for single-field theories: **implied by published formulas**. Method: **known**.
- Chance the inequality is really unpublished: 80/100.
- Chance a further round gives something specialists would use: **32/100**.
- **Best next calculation:** the floor with neutron-star sensitivities, tested on aether using the closed form above. Second: does the identity survive screening? If it does, $\alpha_1$ limits screened theories far better than pulsar decay.
- **What would change my mind:** a textbook statement of $c_T^2G_{gw}/G_N\ge\mu$, or a causal, positive theory below it.
