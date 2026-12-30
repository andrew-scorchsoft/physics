# Can we kill it? A counterexample with two speeds

D268 · 29 December 2026 · Claude Code agent, breaker (route K). No specialist has checked this.

> **Correction by the lead, 29 December 2026.** This page says we found no earlier example with two *matter* speeds. A [fuller search](S-SEARCH.md) did. De Felice and Mukohyama ([2011.04188](https://arxiv.org/abs/2011.04188), eqs. 40 and 41) have an action with two graviton modes and two matter light cones. So the counterexample is KNOWN, though we found no remark there that the speeds differ.

**Answer.** As worded, the question fails. Two graviton modes, two matter speeds and Newton's law can live together in a classical theory with a local action. What forces one speed is not the number of modes. It is freedom to relabel time point by point. The surviving question is about the clock that marks preferred time. Checks are in [k_checks.py](k_checks.py).

## 1. The counterexample

Take ordinary space-relabelling symmetry and a preferred time, with

$$S=\frac{M^2}{2}\int\! N\sqrt h\,\big[K_{ij}K^{ij}-\tfrac13K^2+R\big]+S_A[N,N^i,h]+S_B[c_BN,N^i,h].$$

- The gravity part is KNOWN: Hořava gravity at the "kinetic-conformal" point. [Bellorín, Restuccia and Sotomayor](https://arxiv.org/abs/1302.1357) show it has two modes and matches linear general relativity in vacuum.
- Species B sees a lapse $c_BN$, so its top speed is $c_B$ and A's is 1.

**Why it is consistent (PROVED here for matter without derivative couplings, given a solvable elliptic equation).**

1. The $1/3$ makes the momentum trace vanish: $\pi=0$.
2. The energy constraint is $C=H_g+H_A+c_BH_B$. Two copies of it fail to close by $(c_B^2-1)$ times B's momentum density.
3. Fatal in general relativity. Here $C$ and $\pi$ are already a second-class pair. The leftover only sets the multiplier of $\pi$, by an elliptic equation.
4. Count: 12 phase-space variables, minus 6 for space relabelling, minus 2, leaves two modes. $c_B$ never enters the count.

The recipe is also KNOWN. [Aoki and others](https://arxiv.org/abs/1810.01047) (section III) add a gauge condition before adding matter, and say the constraints "remain second class after introducing the matter field". [Aoki, Di Filippo and Mukohyama](https://arxiv.org/abs/2103.15044) (section IV B) define a class where light and gravitational waves travel at different speeds with two modes. We found no earlier example with two *matter* speeds, but it's a small step.

**Newton's law holds.** The linear solution exists for any energy flux $S$ and momentum density $J$, has no extra pole, and gives the right static attraction.

**What it costs:**

| Cost | Size, with $\delta=c_B^2-1$ |
|---|---|
| B falls faster: acceleration $c_B^2$ times A's | $\delta$ times the difference in B content. [MICROSCOPE](https://arxiv.org/abs/2209.15487) found nothing at about $10^{-15}$. Letting B's mass depend on $N$ might tune this away (unchecked) |
| Moving B matter drags frames too little | factor $1/c_B^2$ |
| The multiplier acts instantly across space | $\propto G\delta\,\nabla^{-2}\partial\!\cdot\! J_B$ |
| Cosmology | $\pi=0$ forbids ordinary expansion. Requiring only that $\pi/\sqrt h$ is uniform should allow it (compare [Bellorín 2019](https://arxiv.org/abs/1905.02546)) |
| Quantum corrections | **Disputed: is the $1/3$ protected?** |

The last cost matters most. Bellorín and others say the constraint $\pi=0$ protects the $1/3$, but their argument has no matter in it. We doubt it survives matter (argued, not calculated). Matter loops add $K_{ij}K^{ij}-K^2$, which depends on the trace. With positive weight that moves $1/3$ up towards $1$, a range where [Blas, Pujolàs and Sibiryakov](https://arxiv.org/abs/1007.3503) (eq. 5.2) have a ghost. [Carballo-Rubio and others](https://arxiv.org/abs/1802.02537) worry about protection in a related class.

**FALSE:** "two graviton modes imply one matter speed".

With $1$ in place of $1/3$ it does fail: at linear order it needs $\partial\!\cdot(S-J)=0$, which would stop B from clumping.

## 2. Is gravity too weak to help?

**As a force, yes.** Graviton loops change a speed gap by about $GE^2$ of itself. At 1 TeV that is $10^{-32}$, so gravity can't wear a mismatch away. For breaks in gravity itself, [Knorr](https://arxiv.org/abs/1810.07971) (abstract) finds quantum effects make them slightly larger.

**As a constraint, strength doesn't matter.** The clearest model:

1. Each particle sources $h_{\mu\nu}$ with a symmetric $\Gamma^{\mu\nu}$. Let time and space relabelling both be exact at linear order.
2. In a collision, each term $k_\mu\Gamma_i^{\mu\nu}/(k\!\cdot\! v_i)$ has its own pole. All poles must cancel, so $\Gamma_i^{\mu\nu}=v_i^\mu Q_i^\nu$.
3. Symmetry gives $Q_i^\nu=q_iv_i^\nu$. Then $\sum q_i$ and $\sum q_iv_i$ must be conserved in every collision.
4. If energy and momentum are the only such quantities, $q_i=aE_i$ and $q_iv_i=bp_i$, with the same $a,b$ for all.
5. So $dE/dp=(b/a)p/E$, giving $E^2=(b/a)p^2+\text{const}$. Every species has top speed $\sqrt{b/a}$.

PROVED at linear classical level under those assumptions. It follows Weinberg's soft-graviton idea without assuming relativity (his paper not opened), so expect it in print. [Pajer and others](https://arxiv.org/abs/2007.00027) reach related results, but assume equal speeds at the start.

**So is a speed like a charge?** No. Electric charge is a free label, because $q_i$ need only be conserved. Gravity's "charge" is energy itself, and its flow must match momentum. The speed is forced, but only if step 1 includes time. Section 1 drops it, and nothing is forced.

## 3. A small mismatch

- **No graviton mass.** Space relabelling is intact, so the two tensor modes stay massless.
- **An extra mode.** Restoring time relabelling needs a clock field $\chi$, with stiffness $\epsilon$ (Hořava gravity's $\lambda-1$) and inertia $\alpha$. Its exchange goes as $\delta^2(\partial\!\cdot\! J)^2/[M^2k^2(\epsilon k^2-\alpha\omega^2)]$. This is KNOWN (Blas, eq. 5.23).

**If the clock has its own stiffness,** the effect is about $\delta^2v^2/\epsilon$. It fades with $\delta$, so nothing is forced.

**If matter loops alone supply the stiffness,** something odder follows.

1. At first order in $\delta$, the only two-derivative term is $R_{ab}u^au^b$. That shifts gravity's speed but gives $\alpha=\epsilon=0$. (PROVED for matter loops on a smooth background.)
2. So $\alpha,\epsilon\sim\kappa\delta^2$, where $\kappa\sim g^2\Lambda^2/(16\pi^2M^2)$ and $g$ couples A to B. (Estimate.)
3. The clock becomes strongly coupled near $M\sqrt\alpha\sim g\,\delta\,\Lambda/4\pi$. For $\delta=10^{-15}$, $\Lambda=M$ and $g=1$ that is about 200 GeV. For $10^{-20}$ it is about 2 MeV. The clock theory fails above this. That alone contradicts no experiment.
4. In linear theory $\delta$ then cancels, so a tiny mismatch need not mean a tiny effect.
5. But matter also pins the clock to its own rest frame, as [Blas, Ivanov and Sibiryakov](https://arxiv.org/abs/1209.0464) showed for dark matter (section 3.1). For $\delta>0$ this caps the energy involved at about $\delta\rho v^2$, so the effect does fade.
6. For $\delta<0$ the pinning has the wrong sign. The clock runs away at a rate $\sqrt{8\pi G\rho|\delta|/\alpha}$. In rock that is about $10^6$ per second for $\delta=-10^{-15}$.

**A pincer (CONJECTURE).** Point 6 says matter that dominates the density can't be slower than gravity. [Moore and Nelson](https://arxiv.org/abs/hep-ph/0106220) say it can't be faster by more than $2\times10^{-15}$, or cosmic rays would lose energy to gravitational waves. Together they'd squeeze its speed onto gravity's. It needs a clock with no stiffness of its own, covers only the start of the runaway, and says nothing about light species.

## Does the question survive?

This version does:

> In a theory with a finite shortest distance and a slight speed mismatch, does exact freedom to relabel time return at long distances? If not, how stiff is the clock that replaces it, and what sets that stiffness?

The test is not "two graviton modes". It is $S=J$ species by species, or a measured clock stiffness.

## Search and limits

Searched arXiv, INSPIRE citation lists for six papers, the web and Zenodo on 29 December 2026: minimally modified gravity, kinetic-conformal, cuscuton, khronon, shape dynamics, limiting speeds. Zenodo gave nothing relevant. The paper that introduced the matter recipe (1804.03902) was only searched for mentions of speeds. We did not check the full nonlinear solution of the elliptic equation, any loop coefficient, or bodies made of both species.

**Verdict.** Dead as worded: the kill condition in START.md is met, classically and mostly by known work. Alive as the clock question.
**Chance a further round gives something specialists would use:** 15 in 100.
**Best next calculation.** Compute $\alpha$ and $\epsilon$ at order $\delta^2$ from one A–B interaction, with signs. If they come out positive, follow the $\delta<0$ runaway past its start.
**What would change our mind.** If the $1/3$ is protected with two-speed matter, the counterexample holds with quantum effects too. A first-order term in $\alpha$ or $\epsilon$ would kill the pincer.
