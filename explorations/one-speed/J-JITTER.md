# Can a hidden state of rest hide by jittering at the network's own spacing?

D29 · 29 December 2026 · Claude Code agent, jitter route. No specialist has checked this, and no second agent has either.

**Answer: no, in the model we could solve.** Jitter at the network's own spacing changes the leak by less than a factor of two. It needs to fall by $10^{13}$ or more. The leak has a floor that jitter can't pass, unless the cutoff is an odd shape. This doesn't meet the bar.

Scripts: `j_jitter.py` (16 s) and `j_check.py` (8 s).

## 1. Why nothing protects the speeds

**Turning isn't boosting.** Random lattices average over directions in imaginary time. Those form a closed sphere, so an even spread exists and the leak cancels. Real frames sit on an endless hyperboloid, where no even spread with positive probabilities exists. Bombelli, Henson and Sorkin prove this inside Theorem 1 of [gr-qc/0605006](https://arxiv.org/abs/gr-qc/0605006) (KNOWN). So any random law for frames picks an average state of rest, and no symmetry sets the leak to zero.

**A quantum frame does no better** (PROVED). If $u^\mu$ is a unit time direction, then $u^0\ge1$, so $\langle u^0\rangle\ge1$ in every state. A relativistic state needs $\langle u^\mu\rangle=0$, so it can't exist.

## 2. A model we can solve

A massless fermion and a massless scalar, both exactly relativistic when free. They meet through $g\,\phi(x)\,\bar\Psi_{u}\Psi_{u}(x)$. Here $\Psi_u$ is the fermion smeared by $\sqrt{f(D/\Lambda)}$, with $D=k\gamma(1-\mathbf v\cdot\hat{\mathbf k})$ its energy in the local frame $u(\mathbf x)$. Two points share a frame with probability $c(r)$, of range $l$. Otherwise their frames are independent.

The Hamiltonian is Hermitian and all probabilities are positive. The frames are random in space and frozen in time. At order $g^2$ the average over frames is exact, however strong the jitter.

Leak: $v_{\rm scalar}-1=X\,g^2/24\pi^2$ and $v_{\rm fermion}-1=Z\,g^2/24\pi^2$. For $f=e^{-D^2/\Lambda^2}$ and one resting frame, $X=2$, as in [Collins et al.](https://arxiv.org/abs/gr-qc/0403053), and $Z=-\tfrac12$.

**The two ends** (PROVED for this model, unrefereed). A pair with no total momentum has legs $D_\pm=k\gamma(1\mp\mathbf v\cdot\hat{\mathbf k})$. Doing the momentum derivatives by hand gives

- one frame over all space: $X=1+2\int k\,dk\,\langle f'(D_+)f'(D_-)\rangle$, which is $2/(1+v^2)$ here
- independent frames, $l\to0$: $X=1+\int k\,w'^2dk+4\int k\,w\,\langle h'(D_+)h'(D_-)\rangle dk$, with $h=\sqrt f$ and $w=\langle h(D_+)h(D_-)\rangle$.

The step that makes this work is $\nabla D_+\cdot\nabla D_-=\gamma^2(1-v^2)=1$. If the cutoff only ever falls, every term is positive, so **$X\ge1$ at both ends**, for any even spread of directions and any strength of jitter.

**In between** (NUMERICAL, Gaussian cutoff, all frames at rapidity 1, so $v=0.76$):

| $l\Lambda$ | $X$ scalar | $Z$ fermion | $X-Z$ |
|---|---|---|---|
| no jitter | 2 | −0.50 | 2.50 |
| → 0 | 1.62 | −0.50 | 2.12 |
| 0.3 | 1.62 | −0.52 | 2.14 |
| 1 | 1.61 | −0.56 | 2.17 |
| 2 | 1.57 | −0.54 | 2.11 |
| 5 | 1.40 | −0.51 | 1.91 |
| → ∞ | 1.27 | −0.50 | 1.77 |

Jitter at the spacing helps *less* than jitter over larger regions. The best this model reaches is $X\to1$, half the starting leak, for near-light-speed jitter over huge regions.

**Checks.** A separate calculation in position space and imaginary time gives the small-jitter coefficient to about 0.2%. Finite differences with a small mass approach $2/(1+v^2)$ and $Z=-\tfrac12$. The correlated part lands on the exact $l\to\infty$ value. A second shape, $c=e^{-r/l}$, behaves the same way.

## 3. What this means

- **Size.** With $g^2/4\pi=1/137$, the floor is a scalar speed shift of $4\times10^{-4}$. The limits used in [our earlier report](../blurry-network/leak/REPORT.md) are $4\times10^{-19}$ and $8\times10^{-17}$. Jitter gains a factor of 2 where $10^{13}$ to $10^{15}$ is needed.
- **Tuning.** A bumpy cutoff escapes the proof, but the five bumpy or smooth shapes we tried all stayed above 1. A zero would need one part in $10^{13}$. It would also have to be found separately for each species, because the scalar's leak grows with the number of fermion types and the fermion's doesn't.
- **Frames that also change in time.** They fill empty space with energy at a rate $\kappa g^2\langle v^2\rangle\Lambda^5$, with $\kappa$ between $4\times10^{-9}$ and $7\times10^{-5}$ for $l\Lambda$ between 0.1 and 3 (NUMERICAL). To stay below the universe's critical density needs $\Lambda$ under about $10^{-7}$ eV.

**A surprise that limits an earlier result.** [R98](../../RESULTS.md#r98) says that averaging over large regions multiplies the leak by $1+\tfrac43\langle\sinh^2\eta\rangle$, never below 1. Our large-region limit goes *down* instead. Both hold. R98 lets each region run on its own clock. Ours uses one clock everywhere, and tilts only the smearing. So "averaging makes it worse" depends on how the model is drawn. "Averaging doesn't remove it" holds in both. R98's scope should say so.

## 4. The search

Searched on 29 December 2026: the arXiv interface (32 queries on random lattices, random or stochastic frames, disorder, average symmetry, reflection positivity and causal sets), INSPIRE (the 350 papers citing Collins et al., by keywords in titles), six web searches, and Zenodo public records. We found no earlier example of a loop calculation with a frame that varies at random at the cutoff scale. Closest, opened unless marked:

| Paper | What it has |
|---|---|
| Bernadotte and Klinkhamer, [hep-ph/0610216](https://arxiv.org/abs/hep-ph/0610216), section I and appendix B | Random frozen defects. Photons and Dirac particles get "unequal quadratic coefficients", so different top speeds, **before any loops**. |
| Klinkhamer and Rupp, [hep-th/0312032](https://arxiv.org/abs/hep-th/0312032) | A photon in a frozen random background. No second species in a loop with a random frame |
| Göklü and Lämmerzahl, [0801.4553](https://arxiv.org/abs/0801.4553) | Random metrics shift inertial mass by particle type |
| Basu and Mattingly, [astro-ph/0501425](https://arxiv.org/abs/astro-ph/0501425) | Frames random in time create particles |
| Cortés and López-Sarrión, [1607.00744](https://arxiv.org/abs/1607.00744), eq. 26 | The scalar-fermion tuning condition for one fixed frame |
| Henson, [gr-qc/0604040](https://arxiv.org/abs/gr-qc/0604040) (abstract) | Argues histories that are bad in some frames must break relativity |
| Pollard, [Zenodo 25127369](https://zenodo.org/records/25127369) (abstract) | Averaging spatial directions leaves a boost residue |
| Christ, Friedberg and Lee, [1982](https://doi.org/10.1016/0550-3213(82)90222-X) (abstract, search summary) | Averages over random lattices are rotationally symmetric. We couldn't open the paper |

**Kill condition: half met.** At this scale it is an ordinary random medium, with nothing special protecting it. The numbers depend on how it's drawn.

## 5. What it leaves open

1. **Points instead of frames.** Randomly scattered points in spacetime can be relativistic on average, because they carry no frame. Interacting loops there remain the real question.
2. **A gap in the usual argument.** Collins, Perez and Sudarsky ([hep-th/0603002](https://arxiv.org/abs/hep-th/0603002)) say of lattice gauge theory that the regulated theory isn't "a normal quantum mechanical model". Yet Lüscher ([1977](https://projecteuclid.org/journals/communications-in-mathematical-physics/volume-54/issue-3/Construction-of-a-selfadjoint-strictly-positive-transfer-matrix-for-euclidean/cmp/1103900872.full), abstract and introduction) shows that Wilson's lattice has positive probabilities and a Hamiltonian with real eigenvalues. An equal-step lattice also has a symmetry that forbids the leak. So $H=-\ln T/a$, with $T$ the one-step operator, looks like a spatial network with positive probabilities and one shared speed. CONJECTURE: the price is that $H$ isn't strictly local. Gantumur ([2512.22072](https://arxiv.org/abs/2512.22072), abstract and section 4) claims positivity for a jittering version too.

**Limits.** One loop. Gaussian cutoff for the numbers between the ends. A frame with its own dynamics is covered only by section 1.

## Verdict

- **Dead** as a way to hide a state of rest. D29's answer is "it stays".
- **Chance that a further round on jitter gives something specialists would use:** 5 in 100.
- **Best next calculation:** not jitter. Take two coupled species on an equal-step lattice, build $H=-\ln T/a$, and measure how fast its terms fall with distance once the species interact. If they fall exponentially, "finite links must leak without tuning" is too strong.
- **What would change our mind:** a positive-probability model with a falling cutoff and $X$ well below 1, or a symmetry that forces $X=0$ for frames that do carry a state of rest.
