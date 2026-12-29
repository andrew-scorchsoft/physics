# Route E: is falling just growing complexity?

D263 · 29 December 2026 · Claude Code agent, route E (falling as growing complexity). No specialist has checked this.

**Short answer.** In some special quantum systems the inner dynamics really does decide whether anything falls. Change the inner rules at fixed energy and the pull changes, even to exactly zero. Ordinary gravity counts only energy, so this can't explain it. The link between falling and complexity that does reach Newton's regime is one of Einstein's equations rewritten. Nothing here meets the bar.

## The idea and what it needs

Drop a particle by acting with a simple operator. Under time evolution the operator involves more and more of the system's parts. Its *size* is the average number of parts. [Susskind](https://arxiv.org/abs/1802.01198) proposed that size stands for inward momentum. The later form is $P\approx dC/dt$, so force is $d^2C/dt^2$ ([Complexity and Newton's Laws](https://arxiv.org/abs/1904.12819), eqs 6.1 to 6.3). I call the second time derivative of size, $\ddot S$, the "pull".

[Lin, Maldacena and Zhao](https://arxiv.org/abs/1904.12820) (section 6.2) give the firm version for the SYK model, a set of $N$ fermions with random couplings. Size is $k(E-B)$, where $E$ and $B$ are generators of an approximate symmetry of the near-horizon region. The algebra then requires, for every probe,

$$\ddot S=\lambda^2S+\mu\,\varepsilon,\qquad \lambda=2\pi/\beta .$$

Here $\varepsilon$ is the energy the probe adds, $\beta$ is inverse temperature, and $\lambda$ and $\mu$ are shared by all probes. That sharing is this system's equivalence principle, and $2\pi/\beta$ is "the Einstein value".

## Equal energy, different insides

**Quadratic Hamiltonians never pull. PROVED.** Let $H=\tfrac i2\sum h_{jk}\chi_j\chi_k$. Evolution rotates the $\chi_j$ on both copies of the system by the same orthogonal matrix. The size operator $\sum_j i\chi_j^l\chi_j^r$ (plus a constant) doesn't change under such a rotation. So size is constant for every probe, temperature and energy.

**The first pull counts frequencies, not energy. PROVED.** At infinite temperature let $H=\sum_a H_a$, where $H_a$ collects the products of $q_a$ fermions. A single fermion becomes operators of size $q_a-1$ under $[H_a,\cdot]$. So $\ddot S(0)=2\sum_a(q_a-2)\,b_a^2$, where $b_a^2$ is the mean squared transition frequency due to $H_a$. The probe's added energy is zero there. Whether the terms commute never enters, so the first pull can't tell chaos from order.

**Exact numbers. NUMERICAL**, 14 fermions, 10 random draws. I tuned coupling and temperature so that both the system's energy above its ground state (1.00) and the probe's added energy (1.50) agree.

| Inner dynamics | Pull $\ddot S(0)/S(0)$ |
|---|---|
| SYK, four-body, chaotic | $17.2\pm0.3$ |
| Half four-body, half two-body | $8.0\pm0.2$ |
| Four-body, all terms commuting ([Gao's](https://arxiv.org/abs/2306.14988) kind of model, "not holographic") | $9.4\pm1.2$ |
| Two-body, free | $0$ |

**There is no energy-only law.** Even one model breaks it. Take [Qi and Streicher's](https://arxiv.org/abs/1810.11958) result for large $q$ (eq. 5.7), $S=1+2(J/\alpha)^2\sinh^2\alpha t$, and the probe energy that follows from their two-point function. A little algebra gives

$$\ddot S=(2\alpha)^2S+(q\varepsilon)^2 .$$

This is PROVED given their solution, and checked with sympy. In a hot system $\varepsilon\to0$ and only the first, chaos-rate term is left. In a cold one the energy term dominates the early fall.

**Does that break the equivalence principle?** No. Changing $H$ changes the theory, including its version of $G$ and the shape of its space. The equivalence principle compares different probes in *one* system. That is the next test.

## Which systems pass?

I fitted the two-constant law to 18 probes at $t=0$: one, two and three fermions, a commutator, and three smearings. $\beta=2$. Misfit is the rms error over the rms pull. NUMERICAL, with only two draws at $N=18$.

| System | Misfit, $N=10,14,18$ | $\lambda\beta/2\pi$ at $N=18$ |
|---|---|---|
| SYK four-body | 0.40, 0.19, 0.13 | 0.73 |
| Four- plus two-body | 0.32, 0.19, 0.12 | 0.46 |
| Commuting, random couplings | 0.60, 0.56, 0.54 | not determined |
| Commuting, equal couplings | 0.58, 0.50, 0.52 | not determined |

Two readings, both cautious. A shared law gets better with $N$ in the chaotic models and doesn't in the commuting one. But it holds just as well at 0.46 as at 0.73, so passing it doesn't show Einstein's value. Part of the agreement is also automatic: for a product of a few fermions in a large system, size, pull and energy all add up. At these sizes no model reaches $\lambda=2\pi/\beta$, which needs $N\gg\beta J\gg1$.

From the literature:

| System | What happens | Source |
|---|---|---|
| Cold SYK, large $N$ | Full law with $2\pi/\beta$ | Lin, Maldacena, Zhao |
| Free and solvable conformal theories | "Krylov" size grows exponentially, with no chaos | [Dymarsky and Smolkin](https://arxiv.org/abs/2104.09514) |
| Free particle in flat space | Spread complexity grows while the particle's centre stays still | [Li and Tian](https://arxiv.org/abs/2607.18024), version of 21 December 2026 |
| Systems with short-range links | Size spreads at a steady speed, not exponentially | Qi and Streicher, section 1 |

So Krylov growth is a poor test for gravity: it passes systems where nothing falls. [Jeong](https://arxiv.org/abs/2602.11627) also shows that smooth Krylov data can't hold the falling particle's mass locally.

Growth isn't special to gravity either. [Susskind](https://arxiv.org/abs/2012.12326) gets electric forces "through the same mechanisms". Those depend on charge.

## Without a black hole or anti-de Sitter space?

**Yes, but Einstein's equations go in.** [Barbón, Martín-García and Sasieta](https://arxiv.org/abs/2006.06607) take complexity to be the volume of a slice of space. They show that $dC/dt=P_{\rm infall}$ is "essentially the Momentum Constraint of General Relativity". Their [sequel](https://arxiv.org/abs/2012.02603) allows other boundaries and gives the Newtonian limit (eqs 5 to 7): $C=C_0-\frac1{2\ell}\sum_i m_ix_i^2$, with $\ell$ a chosen length.

One more derivative, which is mine and elementary, gives

$$\ddot C=-\frac1\ell\Big(2K+\sum_i\mathbf x_i\cdot\mathbf F_i\Big).$$

$K$ is the kinetic energy. PROVED from their formula. Three consequences:

1. A free gas in flat space spreads out, and $\ddot C<0$. Growth isn't a tendency that pulls things together.
2. Opposite charges falling together count just like masses. The formula records the force and doesn't supply it.
3. A settled body gives zero on average. Its inner frequencies drop out, as in D259, because Einstein's equation was put in.

The formal version of "gravity is computation" is by [Pedraza and others](https://arxiv.org/abs/2205.05705) and [Carrasco and others](https://arxiv.org/abs/2306.08503). It recovers linearised Einstein equations for theories that already have a gravity dual, assuming complexity equals volume.

## Can it give Newton's $1/r$?

**Not in any version I found.**

- **No distance in the model.** Susskind writes $mMG/r^2$, but with $r$ fixed at the horizon radius. His footnote 7 says $r$ isn't generally the distance to the mass. SYK has no $r$ to vary.
- **The rate is wrong by about $10^{22}$.** Ordinary matter at 300 K has a limiting chaos rate $2\pi k_BT/\hbar=2.5\times10^{14}$ per second. A uniform field at Earth's strength needs $g/c=3.3\times10^{-8}$ per second. Matching them takes $4\times10^{-20}$ K. Earth's pull isn't set by how fast its insides scramble.
- **Cold bodies pull.** Susskind raises this himself (section 8). His cold example is empty anti-de Sitter space, where complexity oscillates and the pull comes from vacuum energy.
- **Weak gravity has a different origin even in holography.** [Fitzpatrick, Kaplan and Walters](https://arxiv.org/abs/1403.6829) get long-distance Newtonian gravity in anti-de Sitter space from conformal symmetry and the stress tensor, for any such theory in three or more dimensions. Chaos and temperature aren't used. The strength depends on each body's total energy and one constant of the theory. That passes the equal-energy test, for a reason unrelated to growth.

**On Andrew's question.** Growth does track clocks here. In Susskind's throat each step of growth takes longer in outside time the deeper the particle is (eqs 4.15 and 4.16). That is fewer steps per outside second near the horizon, not more work slowing the clock. It is the known redshift.

| Input | Derived |
|---|---|
| Random many-body coupling, large $N$, low temperature; or Einstein's momentum constraint | Near-horizon fall, a shared law for probes, $2\pi/\beta$ |
| Not addressed | $1/r$, light bending, frame dragging, tensor waves, lunar limits on composition |

## Limits

I opened every paper linked here, but read only the parts I needed. I searched arXiv and INSPIRE's citation lists for Susskind's two papers on 29 December 2026. Zenodo and GitHub weren't searched. I found no earlier statement of the rewritten large-$q$ law or the misfit-against-$N$ test, but the first is a rewriting and the second a small check. The numerics cover early times in small systems. A finite-difference check confirmed the pull formula.

Scripts: `e_growth.py` (shared code), `e_run1.py`, `e_run2.py`, `e_run3.py` (set `NMAJ` to 10, 14 or 18).

## Verdict

**Dead** as an explanation of ordinary gravity. **Known** as a description of falling near horizons.

**What it rules out.** "Things fall because complexity grows" can't be the cause of weak gravity. Either growth depends on inner dynamics and fails the equal-energy test, or it obeys the test because Einstein's constraint was assumed.

**What it points to.** The energy-only law came from the stress tensor's symmetry, not from chaos. Look for reasons why matter's energy must couple to a massless field.

**Chance a further round gives something specialists would use: 7 out of 100.**

**Best next calculation.** Solve the large-$N$ equations for SYK plus a two-body term. Find whether all probes keep sharing one law, and at what $\lambda$, as the two-body term takes over at low temperature. That would show where falling switches off.

**What would change my mind.** A many-body system with no assumed gravity dual, where size growth near a *cold* lump gives a force that falls with distance and depends only on the lump's energy.
