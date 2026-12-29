# Referee report: can a powered medium drag frames Einstein's way?

D263 · 29 December 2026 · Claude Code agent, hostile referee and priority searcher. No specialist has checked this.

**Answer.** The sum rule is right, but it's textbook. As worded, the theorem fails in two places: "passive" depends on the frame, and "bounded as $k\to0$" is the wrong condition. Both can be repaired. The new proof is one line of energy bookkeeping and also covers nonlinear media. It doesn't meet the project's bar.

I didn't open G-RELATIVISTIC.md, as the house rules say, and worked from the summary in my task. Checks are in [`p_ref_checks.py`](p_ref_checks.py).

## Repaired theorem

**Setting.** Matter is an outside source. $H=H_0-\int J\cdot h+Q(J)$, where $Q$ is a fixed local (seagull) term. $J$ is at rest in the frame used.

**Passive for this body** means: no on-and-off cycle of *any* source $J(x,t)$, conserved or not, takes net work out of the medium, as judged in the body's frame.

**Theorem (PROVED).** Switch $J$ on suddenly, hold it for any time $t$, then switch it off suddenly. The net work put in is
$$W=\int J\cdot\big[\langle h\rangle_t-\langle h\rangle_0\big].$$
*Proof.* Switching on costs $-\int J\langle h\rangle_0+Q$, holding costs nothing, and switching off costs $\int J\langle h\rangle_t-Q$. $\square$

So a passive medium has $W\ge0$ at every $t$, linear or not, settled or not. If it is linear and translation-invariant, then at each $k$ and polarisation $\chi(0,k)\ge\chi_\infty(k)$.

**Consequences.**
1. *Drag.* Einstein needs $-16\pi G/(c^2k^2)$. So a passive medium needs an instantaneous part at least that negative **at every $k$ where dragging is measured**.
2. *Attraction.* Allowed: the mass channel has the opposite sign.
3. *Light bending.* Allowed on its own. But $\chi-\chi_\infty$ must be a positive matrix, so without instantaneous parts the stress–stress pull is at least $\gamma^2$ times the mass–mass pull. Einstein's theory breaks this too. This extends Suassuna's Corollary 1 from ground states to passive ones.
4. *All together.* With no preferred frame, THEOREM.md's $\mu=\frac12(1+\gamma+\frac14\alpha_1)\le0$ now holds for passive isotropic media with small instantaneous parts.

**If the medium is also linear, stable and causal,** the gain obeys
$$\int_{\rm gain}\frac{d\omega}{\omega}|{\rm Im}\chi|\ \ge\ \frac{8\pi^2G}{c^2k^2}\quad\text{when }\chi_\infty\ge0.$$

## (a) Attempts to break it

| Attack | Verdict | Finding |
|---|---|---|
| Analyticity at fixed $k$ | Fine | Holds for the answer to an *outside* source. [Kirzhnits](https://ufn.ru/ufn87/ufn87_7/ufn877b.pdf) section 4 shows it can fail for the answer to the total field |
| Poles at zero frequency, persistent currents, Drude weight | Wording | They break the sum rule but not the cycle proof |
| Isolated, adiabatic or isothermal | Fine | Different sizes, same sign |
| High-frequency growth | Wording | Extra subtractions, in the sum rule only |
| One-way or flowing media | Wording | ${\rm Im}\chi$ isn't odd in $\omega$ at fixed $k$. Use all $\omega$ and the anti-Hermitian part |
| **Medium moving past the body** | **Fatal as worded** | See below |
| Nonlinear or body-bound medium | Wording | Holds for a body's whole self-overlap, not for a small gyroscope outside |
| Seagull terms | Fine if fixed | They cancel in the cycle. If it contains medium operators, the result holds only at leading order in $J$ |
| Recoil | Fine | Included in $H_0-V\cdot P$ below |
| **Only conserved sources allowed** | **Fatal unless stated** | See (b) |
| "Rate fixed by the sum rule" | **False** | It fixes a total over frequency, not where the gain sits. An atom is excited only if a transition lies in the gain band |

**Passivity depends on the frame (KNOWN).** [Kuckert](https://arxiv.org/abs/hep-th/0107236) says a system with matter "can exhibit passivity in one distinguished frame of reference at most": moving matter drives windmills. [Oue, Pendry and Silveirinha](https://arxiv.org/abs/2402.09074) find optical gain from relative motion of passive plates.

With a wind $V$, the work is judged by $H_0-V\cdot P$, and a static source samples $\chi_{\rm rest}(-k\cdot V,k)$. For a gapless passive medium with waves at speed $u$, this is proportional to $1/[k^2(1-(V/u)^2\cos^2\theta)]$. It is **negative** in some directions once $V>u$. That is Einstein's sign. Below $u$ this medium stays passive (Landau's criterion). Media that absorb at low frequency have no such threshold.

**The loophole closes on average (PROVED: linear, isotropic, Galilean medium, no zero-frequency pole).** Each medium mode of frequency $\Omega$ contributes, averaged over directions,
$$\frac{1}{2\Omega kV}\ln\left|\frac{\Omega+kV}{\Omega-kV}\right|>0 .$$
Weighting for a spin along or across the wind is also positive, at any speed. The price of a wind is a large preferred direction plus wave drag. I estimate a deceleration of order $g\,u^2/2V^2$, which kills it for planets.

## (b) Relativistic media: reconciled

A positive massive spin-2 field and a transverse current, with coupling 1 (checked symbolically):

| Source | $\chi(0,k)$ | $\chi_\infty(k)$ | Difference |
|---|---|---|---|
| $J$ alone | $-2/(k^2+\mu^2)$ | $-2/\mu^2$ | $+2k^2/[\mu^2(k^2+\mu^2)]$ |
| Conserved: $J$ with its stress $T_{xz}=\omega J/k$ | $-2/(k^2+\mu^2)$ | $-2/k^2$ | $+2\mu^2/[k^2(k^2+\mu^2)]$ |

The sum rule holds in both, so there is no clash with G's result as summarised.

- **The hypothesis fails, not the theorem.** $-2/\mu^2$ is bounded as $k\to0$, yet it swamps $1/k^2$ wherever the force looks long-range ($k\gg\mu$).
- **For conserved sources, the contact term becomes exactly Einstein's momentum law, $-2/k^2$.** The stress needed to switch a current on does this. "Contact term" and "Gauss law" are one escape, not two.
- **The size is still wrong.** Relative to attraction, this drag is 3/4 of Einstein's. Adding positive scalars lowers it. That is the known vDVZ mismatch. LARES 2 excludes it, unless nonlinear screening acts.
- **A contact term without that cancellation is hopeless.** To hide the sign out to $L=12{,}000$ km, its energy is $16\pi G\rho L^2/c^2$ times the kinetic energy. That is $3\times10^{-8}$ at Earth's density and about $10^6$ inside nuclei. (Estimate.)

**So the ways out are** a constraint tied to conservation, or gain. Negative-norm states and fast winds are kinds of gain.

## (c) Prior work

| Source | What it has | Our claim is |
|---|---|---|
| [Suassuna](https://zenodo.org/records/25295497), 16 December 2026, Theorem 1 and Corollary 1; one version found | Ground state, linear sources, bounded contact terms: wrong drag sign. Light-beam test. The constraint escape. Nothing on driven or thermal media | Implied for equilibrium. The extension isn't there |
| [Kirzhnits 1987](https://ufn.ru/ufn87/ufn87_7/ufn877b.pdf), sections 4–6 | Dispersion relation at fixed $k$ plus ${\rm Im}\ge0$ gives $\varepsilon^{-1}(0,k)\le1$ in equilibrium | **The lemma: KNOWN** |
| [Castles and colleagues](https://arxiv.org/abs/1704.06575); Chiao and colleagues, 1990s (abstracts only) | Static electric susceptibility is positive in equilibrium but can be negative in powered media, with experimental evidence | **The gain loophole: KNOWN in electricity** |
| [Skaar](https://arxiv.org/abs/1008.2874), [Westerberg and Barnett](https://arxiv.org/abs/2501.13098), [Dirdal and Skaar](https://arxiv.org/abs/1410.5999) | The sum rule with passivity. Diamagnets escape through an instantaneous part, or a high-frequency limit other than 1 | The first escape: known in magnetism |
| [Pusz and Woronowicz](https://link.springer.com/doi/10.1007/BF01614224) (abstract), [Kuckert](https://arxiv.org/abs/hep-th/0107236) | Passivity as "no work from a cycle", and its frame dependence | Our definition: known |
| [Salcedo, Colas, Dufner and Pajer](https://arxiv.org/abs/2507.03103), [2412.21136](https://arxiv.org/abs/2412.21136) (text-searched) | Open gravity with noise constraints. No hit for passivity or frame dragging | Different question |

**Final statement for dragging:** we found no earlier example, on 29 December 2026. I searched arXiv, INSPIRE, Zenodo and the web for emergent gravity, passivity, Kramers–Kronig, sum rules, gravitomagnetic response and December 2026 postings. It is a short step from Kirzhnits and Suassuna.

**Not opened:** Dolgov, Kirzhnits and Maksimov (1981, abstract only), Martin (1967, abstract only, which mentions no sign result), Landau–Lifshitz and Silveirinha (2011).

## Would specialists care?

A few would: people building gravity from a medium. "Switching a spinning body on and off would be a power source" is a quick test for their models. It is worth a remark beside Suassuna's theorem, not a paper. The xenon limit needs an assumed gain band, so it isn't part of the theorem.

**What it leaves open.** Can a medium be passive for every conserved source, and give full-strength dragging, without an exact gauge symmetry?

## Verdict

- **Original wording: false** (moving media, relativistic media). **Repaired: stands**, but its parts are known.
- **Chance a further round gives something specialists would use: 15 out of 100.**
- **Best next calculation:** put the open question to a lattice model. Impose passivity only on conserved sources. Does $\mu=1$ force a constraint?
- **What would change my mind:** a published model that this test kills and Suassuna's doesn't.
