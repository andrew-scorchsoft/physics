# Referee report on C3 (route C, section 4)

D263 · 29 December 2026 · Claude Code agent, hostile referee and priority searcher. No specialist has checked this.

**Short answer.** The proof works, once $\Delta\langle K\rangle$ is also assumed finite. But C3 does not close Jacobson's gap as claimed. Premise 3 is stronger than "the vacuum has maximal entropy", and coherent states are exactly where that bites. A repair is below. The conclusion is already implied, from a different premise, by Jensen, Sorce and Speranza (2023).

## 1. The proof

| Step | Finding |
|---|---|
| Donald's identity | Fine for any von Neumann algebra ([Moriya](https://arxiv.org/abs/2510.05823), section 7.3). Every term is finite: $S(\omega\Vert\omega_\epsilon)\le\ln(1/\epsilon)$ and $S(\omega_0\Vert\omega_\epsilon)\le-\ln(1-\epsilon)$ |
| Lower semicontinuity | Fine. $\omega_\epsilon\to\omega_0$ in norm ([Hollands and Sanders](https://arxiv.org/abs/1702.04924), property h2) |
| $S(\omega_\epsilon\Vert\omega_0)/\epsilon\to0$ | **PROVED** |
| "Every state with finite $S_{\rm rel}$" | **FALSE as worded** |
| $\Delta S$ in type III | Must be *defined* as $\Delta\langle K\rangle-S_{\rm rel}$. C3 should say so |

**Counterexample to the wording. PROVED.** Take infinitely many identical qubits, each with excitation probability $p\neq\tfrac12$. Shift the $n$th to $p+0.1/n$. Then $S_{\rm rel}$ behaves like $\sum1/n^2$ and converges, while $\Delta\langle K\rangle$ behaves like $\sum1/n$ and diverges. Fix: assume finite $\Delta\langle K\rangle$ too.

**A tiny window.** Donald's identity also gives
$$S(\omega_\epsilon\Vert\omega_0)/\epsilon\;\ge\;S_{\rm rel}-\ln(1/\epsilon)-1 .$$
So the first-order regime needs roughly $\epsilon\lesssim e^{-S_{\rm rel}}$. For C-STATE's coherent kilogram that is about $e^{-10^{43}}$. No logical flaw, but say so.

**Outside check.** [Lashkari and others](https://arxiv.org/abs/2612.02581) compute the reverse-order quantity $S(\omega_0\Vert\omega_\epsilon)$ for some conformal states. It falls faster than $\epsilon$ in their exact case, as Donald's identity also requires.

## 2. One-sided stationarity: the real problem

Mixtures leave the vacuum in one direction only. At a maximum, a one-sided slope need only be $\le0$. So maximality gives
$$F(\omega)\le-4G\hbar\,\Delta\langle K\rangle,$$
an area loss of *at least* Einstein's. Equality is what premise 3 adds.

Jacobson says this himself (section VI). For coherent states the Einstein equation makes entropy fall "by more than it needs to in order to satisfy the hypothesis". So C3 strengthens the hypothesis.

**When is the variation two-sided?** If $\omega\le\lambda\omega_0$ for some finite $\lambda$, then $(1+\delta)\omega_0-\delta\omega$ is also a state for small $\delta$. We can step both ways, so maximality gives equality.

**Coherent states never qualify. PROVED.** If the mean field in the ball isn't zero, a smeared field has a shifted Gaussian distribution of the same width. The ratio of the two is unbounded, so no $\lambda$ exists.

**Repair. PROVED given its premises; not refereed.** Let premise 2 cover mixtures of any two states. Replace premise 3 with:

- 3a. The vacuum *maximises* total entropy.
- 3b. If dominated states $\omega_n$ tend to $\omega$ with $\Delta\langle K\rangle$ converging, then $F(\omega_n)\to F(\omega)$.

Equality holds for each $\omega_n$ with finite $\Delta\langle K\rangle$, by the two-sided step, and passes to the limit. In a single thermal mode, number-truncated displaced states are such a sequence (checked). For a field in a ball, a sequence with converging $\Delta\langle K\rangle$ still has to be built.

## 3. Is it trivial?

Nearly. By premise 2, $F(\omega_\epsilon)=\epsilon F(\omega)$, so $F$'s slope towards $\omega$ *is* $F(\omega)$. Jacobson's first-order argument then gives the answer at once.

Premise 2 does the work. It amounts to "area is a linear operator", as in [Almheiri, Dong and Swingle](https://arxiv.org/abs/1606.04537). That is reasonable for weak fields, but already makes the source linear in the state. Premises 2 and 3 together contain the conclusion in one step.

## 4. Coherent states

Consistent. A unitary inside the ball gives $\Delta S=0$ and $S_{\rm rel}=\Delta\langle K\rangle$. The *mixture* isn't a unitary excitation, and its entropy does rise by $\epsilon\Delta\langle K\rangle$. `c3_checks.py` confirms this for a displaced thermal mode: at $\Delta\langle K\rangle=1$ the ratio is 0.81, 0.97 and 0.997 for $\epsilon=10^{-1},10^{-2},10^{-3}$.

## 5. The Dorau–Much claim

[They](https://arxiv.org/abs/2510.24491) do "expect this derivation to also extend to possibly noncoherent states". C-STATE's reply is slightly too strong.

- **PROVED:** mix a coherent state into the vacuum with weight $\epsilon$. Energy scales as $\epsilon$; relative entropy is $o(\epsilon)$. So area proportional to relative entropy alone can't give a source equal to mean energy for all states.
- **But** it does extend to any state made by a local unitary, coherent or not, since then $\Delta S=0$. [Basso](https://arxiv.org/abs/2611.33384) already treats unitary perturbations. Say "can't extend to states whose entropy changes".
- [Mohan and Thorlacius](https://arxiv.org/abs/2606.10924), eq. (2.28), do keep the entropy term. KNOWN in substance. (0.47 not rechecked.)

## 6. Who got there first?

| Source | What it has |
|---|---|
| [Jensen, Sorce and Speranza](https://arxiv.org/abs/2306.01837), eq. (5.46), sections 5.4 and 6.1 | **Closest.** Entropy is minus relative entropy (plus an observer term) for the states they treat. Assuming that equals generalised entropy "would yield a derivation of the local subregion constraints". That implies C3's conclusion for finite states, coherent ones included, from a stronger premise |
| [Dias](https://arxiv.org/abs/2506.00265) | Full equation for finite changes, from a different hypothesis |
| [Varadarajan](https://arxiv.org/abs/1602.00106); [Casini and others](https://arxiv.org/abs/1601.00528), section 3; [Speranza](https://arxiv.org/abs/1602.01380), section 5.1; [Bueno and others](https://arxiv.org/abs/1612.04374) | State the coherent-state puzzle; don't solve it |

C-STATE should cite the first two.

We found no earlier example of the mixture argument. Searched 29 December 2026: arXiv; INSPIRE citations of Jacobson (latest 250 of 364), Varadarajan (9), Dorau–Much (24), Casini (46), Speranza (32), Jacobson–Visser (124), Jensen (197) and Parikh–Svesko (30), mostly by title; INSPIRE full text; Longo's and Lashkari's recent papers; the web; Zenodo. Not opened: Donald 1986, Ohya–Petz, Kastikainen's thesis.

## Verdict

**Needs wording**, not fatal. Priority: **conclusion implied; no earlier example found of the argument.** It doesn't meet the project's bar.

**Would a specialist care?** Mildly; most would call it a corollary of linearity.

**Chance a further round gives something specialists would use: 12 out of 100.**

**Best next calculation.** Build the approximating sequence for a coherent state of a free field in a ball, then referee the repair.

**What would change my mind.** A derivation of premise 2 from something weaker, or a proof that maximality alone forces equality.
