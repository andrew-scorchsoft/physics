# An outsider's list: could making matter also make the field that sets how fast time runs?

D263 · 29 December 2026 · Claude Code agent, outsider role. No specialist has checked this.

## Part 1. My own list (written before opening START.md)

"Settles" means the medium minimises its energy around the matter. $J$ is momentum density.
Checks marked [K] are in `i_kills.py`. The list had 17 entries. I later cut two for length: a consistency bootstrap (known, assumes the massless field) and flux ties from flat 2+1 dimensions (no such flux in 3D). Verdicts are unchanged. The orbit limit in row 6 uses a round figure of $10^{-13}$ a year, not a sourced one.

| # | Idea | Kill test | Result |
|---|---|---|---|
| 1 | Matter is a defect in an ordered medium | Is the defect charge proportional to energy? | DEAD. Topological charge is a whole number, energy is not. |
| 2 | Fracton-type constraint $\partial_i\partial_jE_{ij}=\rho$ | Force law, sign | DEAD. $E\sim1/r$, so field energy grows with box size, and like charges repel. |
| 3 | Elastic medium with a constraint on **momentum**: $\partial_i\pi_{ij}=J_j$ | Sign of the force between parallel momenta | SURVIVES. Energy is $+2J_\perp^2/k^2$ in units of the stiffness: they repel, Einstein's sign, with positive energy [K]. |
| 4 | Error-correcting code: clock rate is the logical clock | Does it need gravity put in? | DEAD here. The 1/r law has to be put in with the code's geometry. |
| 5 | Continuous monitoring of energy slows clocks | Mean force from watching $f(x)$ | DEAD. $-\frac12[f,[f,p]]=0$ exactly: watching heats but never pulls. Feedback can pull, but then the law is put in by hand. |
| 6 | Matter emits "ticks" at rate $E/\hbar$, which diffuse | Lag of a moving source, $vr/2D$ | DEAD. Gives $1/r$ and same-energy-same-field for free, but steady orbits need a free path of about 90 kpc at light speed [K]. |
| 7 | Driven, powered medium (not at an energy minimum) | Can it have both Einstein signs and be stable? | SURVIVES the sign test. The rule that a settled medium drags backwards needs passivity. |
| 8 | Size of a hidden dimension sets the clock | What is input? | DEAD here. Needs gravity in the bigger space. |
| 9 | Superfluid phase is the clock | Rate in a steady state | DEAD. A steady phase turns at one rate everywhere. |
| 10 | Coupled clocks pull each other into step | Same | DEAD. The rate difference is wiped out: centre and edge both end at $-0.0080$ [K]. Only a ratio of a local clock to a shared one can vary. |
| 11 | Local change of scale (renormalisation flow) sets the clock | Light bending | DEAD. A pure change of scale leaves light paths alone. |
| 12 | Statistical (fluctuation) force | Range, adding up | DEAD. Falls faster than $1/r$ for small neutral bodies, and is not proportional to energy. |
| 13 | Fixed computing budget: matter uses it up | Is there any effect outside the body? | DEAD. Purely local. Let the budget spread out and it becomes a settled medium, with backward drag. |
| 14 | Gauge the clock rate like electric charge, charge = energy | Sign | DEAD. Like charges repel. Flip the sign and radiation carries negative energy. |
| 15 | Matter is a sink of a flowing fluid | Light bending at first order in mass | DEAD. $\int v\cdot dl=0$ for a radial flow [K]. Sinks do attract. |

Sort each channel by *how* the medium answers.

| Channel | Settled field | Gauss-law field | Einstein | Electromagnetism |
|---|---|---|---|---|
| Density | attract | repel | attract | repel (Gauss) |
| Steady current | attract | repel | repel | attract (settled) |

In this sense gravity is electromagnetism with the two jobs swapped. A passive medium can do the mass half.
The drag half needs something else, such as a Gauss law on momentum (3) or a powered medium (7).

## Part 2. After reading START.md

Raw idea 3 overlaps routes A and G. I kept only the version that isn't there: a momentum law with **no** energy law.
Idea 7 overlaps nothing.

### Survivor one: drag first, attraction second (idea 3)

Give space a stretch $h_{ij}$ and demand one thing: momentum is the source of a flux, $G_{0i}=8\pi GT_{0i}/c^4$.
There is no separate clock-rate field. `i_momentum.py` checks the identity $\partial_tG_{00}=\partial_iG_{0i}$, up to sign convention.
With energy conservation it gives $\partial_t(G_{00}-8\pi G\rho)=0$.
So if the mismatch starts at zero, any lump formed later carries the Einstein field of its energy, whatever is inside it.
Attraction and light bending then follow from the drag law, energy conservation and the usual evolution equation.

This is **KNOWN**.

- [Mukohyama](https://arxiv.org/abs/0905.3563) dropped the local energy law and found that the leftover acts as pressureless dust.
- [Kaplan, Melia and Rajendran](https://arxiv.org/abs/2305.01798) get the same leftover by relaxing the energy and momentum laws. They note it can have either sign.
- [Khoury, Miller and Tolley](https://arxiv.org/abs/1405.5219) argue that Einstein's theory is the only spatially covariant theory of two-polarisation gravitons.
- [Arbona](https://zenodo.org/records/25415946) (Zenodo, 19 December 2026) builds a medium whose momentum law is postulated, not derived.

It also needs one number put in by hand. If the trace weight $\lambda$ is not exactly 1, an extra wave appears.
It has negative energy for $1/3<\lambda<1$ and runs away outside that range.

### Survivor two: a powered medium (idea 7)

[Suassuna](https://zenodo.org/records/25295497) (16 December 2026) proves that a system in its **ground state** can't give the Einstein drag sign.
The proof assumes linear coupling, contact terms only and states that don't depend on the source. A driven medium escapes it.
Here is what that costs.

> **Correction by the lead, after a [referee's report](P-REFEREE.md).** The claim below is **FALSE** as worded, and the text is kept as first written.
>
> - *Passive* depends on who is looking. A passive medium flowing past a body faster than its own waves can show Einstein's sign in some directions.
> - "Bounded as $k\to0$" isn't enough to rule out a contact term.
> - The sum rule fixes the total gain, not where it sits, so the rate at which atoms are excited isn't fixed.
> - A repaired version stands in the referee's report: if no cycle of the source can take work out of the medium, in the body's own frame, the drag has the wrong sign. The only exception is an instantaneous part at least as strong as Einstein's. The core lemma is **KNOWN** (Kirzhnits 1987).

**Claim (PROVED, short; checked numerically, no referee yet).** Let the medium be linear, stable, causal and steady, with no singular answer at zero frequency. It need not be in its ground state.
Let $\chi(\omega,k)$ be its answer to transverse momentum, with $L_{\rm eff}=\frac12J\chi J$.
Suppose its instantaneous part $\chi_\infty(k)$ is local, so bounded as $k\to0$. Causality (the Kramers–Kronig relation) gives

$$\int_0^\infty\frac{d\omega}{\omega}\,{\rm Im}\chi(\omega,k)=\frac{\pi}{2}\,[\chi(0,k)-\chi_\infty(k)].$$

Einstein's sign is $\chi(0,k)=-16\pi G/(c^2k^2)$. So at small $k$ the right side is negative, and the medium must **amplify** at some frequency.
Now let $S(\omega)$ and $S(-\omega)$ be the medium's power to absorb and to give out energy $\hbar\omega$.
Then ${\rm Im}\chi=[S(\omega)-S(-\omega)]/2\hbar$. If probabilities are positive, both are non-negative.
Hence $S(-\omega)\ge2\hbar|{\rm Im}\chi|$ where there is gain: matter in its ground state gets excited, and the medium pays. $\square$

That leaves three ways to get Einstein's drag sign from a linear, steady medium.

| Way | Price |
|---|---|
| Instantaneous long-range part (Gauss law on momentum) | Momentum must be a boundary flux, as in Einstein's theory |
| States of negative probability | Allowed only if a gauge symmetry hides them |
| Gain | Ground-state matter is spontaneously excited |

> **Correction by the lead, after a [follow-up](P-GAIN.md).** The 10 keV cutoff below assumes the noise in each channel is independent. Noise that is matched between the drag channel and the stress channel escapes it. So this limits simple gain, not every driven medium.

**Deciding calculation (NUMERICAL, `i_gain.py`).** Suppose the gain sits on the light cone, as a medium that looks relativistic would need.
Averaged over directions, the excitation rate through the drag channel **equals** the rate at which the same transition run backwards would emit gravitons. The ratio is exactly 1 for quadrupole transitions.
As a check, my graviton formula gives $5.70\times10^{-40}$ per second for hydrogen 3d to 1s. [Boughn and Rothman](https://arxiv.org/abs/gr-qc/0605052) give $5.7\times10^{-40}$.

That is tiny per atom, but a tonne of xenon has $4.6\times10^{27}$ of them. I used hydrogen-like inner electrons, so trust the powers of ten only.

| Xenon electrons | Energy released | Predicted, per tonne, year and keV |
|---|---|---|
| 2s | 9 keV | $3\times10^2$ |
| 2s | 26 keV | $1\times10^6$ |
| 1s | 59 keV | $3\times10^7$ |

[XENONnT](https://arxiv.org/abs/2207.11330) measured $15.8\pm1.3$ in these units between 1 and 30 keV, from all causes.
So the light-cone gain must stop below about **10 keV**, or lengths of about $2\times10^{-11}$ m. No drag measurement comes near that length, so this limits the loophole but doesn't shut it.

- [Cline, Jeon and Moore](https://arxiv.org/abs/hep-ph/0311312) found 3 MeV for ghosts that feel only gravity, made in pairs with photons. A [later paper](https://arxiv.org/abs/2401.02958) has 18 MeV. That is a different and more general case.
- If the gain wave moves at speed $u$, the rate scales as $(c/u)^3$ (estimate). Xenon then needs $u$ above roughly $40c$. The limit $u\to\infty$ is the Gauss law, so the two routes are ends of one line.
- One escape: gain at a single low frequency for every $k$. Xenon can't see it. At long range it acts faster than light.

**Does it pass the common test?** Only by hand. A set of ten damped wave fields, each with its sign chosen, copies weak-field Einstein gravity.
But every coupling is an input. Energy as the only source, light bending, equal wave speeds and no preferred frame are all put in. Nothing is explained.

## Part 3. What surprised me

1. **Frame dragging is gravity's diamagnetism.** Westerberg and Barnett ([2501.13098](https://arxiv.org/abs/2501.13098)) describe a puzzle nearly a century old: causality plus passivity seems to forbid diamagnets. It is the same sign problem. Local diamagnetic terms can't help here, because they have no $1/k^2$ part.
2. **The rates match exactly.** I expected an untidy factor, not 1. It follows because a conserved source shares its strength evenly between helicities.
3. **Dark matter detectors can limit media for gravity.** I expected orbits to do that.
4. **Numerical relativity already has a medium that settles into Einstein's laws.** [Gundlach and colleagues](https://arxiv.org/abs/gr-qc/0504114) add damping $\kappa$ so that violations fade. If nature did that, the leftover "dust" above would fade at $c^2k^2/2\kappa$ for fast damping. To be dark matter on 10 kpc scales it would need $\kappa>2\times10^{-7}$ per second, or slower than the Hubble rate. (CONJECTURE, linear and flat-space.)

**Search.** arXiv API, INSPIRE, web and Zenodo (public records), 29 December 2026. Terms covered gain, passivity, Kramers–Kronig, ghosts exciting atoms, relaxed constraints and constraint damping.
We found no earlier example of the gain statement for frame dragging, or of the xenon limit. Some queries were refused, so this isn't a full search. I didn't open Dolgov, Kirzhnits and Maksimov on the sign of static response, which may hold the general lemma.

**What it leaves open.** Can a medium with only low-frequency gain still look relativistic to moving bodies? Does the other wrong-sign channel, a scalar one, give a stricter limit?

## Verdict

- **As an explanation of gravity: dead.** Neither survivor derives the inputs.
- **Momentum law first: known.**
- **Powered medium: alive only as a limit on a class.** It closes a loophole in a recent no-go down to a stated price.
- **Chance that a further round gives a result specialists would use: 20 out of 100.** It would be a short no-go note for people building emergent gravity. It doesn't meet the project's bar.
- **Best next calculation:** take the low-frequency escape. The sum rule fixes how much gain it needs. Combine that with frame dragging around moving bodies, preferred-frame limits and heating of quiet mechanical detectors, and see if a window is left.
- **What would change my mind:** a real driven medium where the signs and equal couplings come out unasked, or an earlier paper with the sum rule.
