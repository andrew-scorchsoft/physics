# Has anyone already said that equal steps protect relativity in a real quantum system?

D269 · 29 December 2026 · Claude Code agent, searcher. No specialist has checked this.

**Answer: yes, for the core of it.** The argument, aimed at Collins et al., was published on 21 December 2026. Its parts have been standard in lattice field theory since 1977–84. We found no earlier example of three pieces: the version with finitely many states per site, a direct answer to Polchinski, or a proof that $H=-\ln T/a$ is local once particles interact. This doesn't meet the bar.

## 1. Who has it

| Paper (opened unless marked) | What it has | What it lacks |
|---|---|---|
| Kulkarni, [Symmetry 18, 2162](https://www.mdpi.com/2073-8994/18/12/2162), 21 December 2026 ([preprint](https://zenodo.org/records/24390681), 20 November), sections 4, 7 and conclusions | Cites Collins et al. A shared symmetry, "already the hypercubic", "forces a common limiting speed to all orders". Reflection positivity gives $T=e^{-aH}$ and "real-time evolution is $e^{-iHt}$" | Positivity is proved sector by sector: this "does not by itself make the interacting theory positive". Its fields have infinitely many states per site. We found nothing on Polchinski or on the locality of $H$ |
| Thrussell, [preprint](https://zenodo.org/records/25730763), November–December 2026, proposition 3.4 | Collins et al., a symmetric lattice, positive $T$, $H=-\ln T/2\varepsilon$, "one universal speed of light" | The same gaps. Not peer reviewed, as far as we can tell |
| Beane, Davoudi and Savage, [1210.1847](https://arxiv.org/abs/1210.1847), footnote 3 | A universe on a lattice: "the underlying hyper-cubic symmetry protects Lorentz invariance breaking in dimension four operators" | One footnote, with nothing on unitarity |
| Zhou et al., [2111.13780](https://arxiv.org/abs/2111.13780), introduction | "Space-time symmetric" lattices with a finite Hilbert space per site. Their example is the Ising model, with two states | Nothing on several species or on Collins et al. |
| Kanwar and Wagman, [2103.02602](https://arxiv.org/abs/2103.02602), abstract | The Wilson action "defines a positive-definite transfer matrix that corresponds to a unitary lattice gauge theory time-evolution operator" | Nothing on speeds |

**The standard parts (KNOWN).**

- Lüscher ([1977](https://doi.org/10.1007/BF01614090), abstract): Wilson's lattice has non-negative probabilities and a Hamiltonian with "real eigenvalues only". Osterwalder and Seiler ([1978](https://doi.org/10.1016/0003-4916(78)90039-8), abstract) also prove positivity.
- Lüscher and Weisz ([1984](https://doi.org/10.1016/0550-3213(84)90270-0), abstract): adding dimension-6 terms loses positivity "in general", and "complex eigenvalues may occur".
- Shigemitsu and Kogut ([1981](https://doi.org/10.1016/0550-3213(81)90567-8), abstract): Hamiltonian lattices need a "finite renormalization of the speed of light". A 2025 quantum-computing paper ([2506.16559](https://arxiv.org/abs/2506.16559), section III) tunes that speed too. So this field treats the effect as routine.
- Fröhlich and Spencer ([1982](https://doi.org/10.1007/BF01213610), abstract): in four dimensions, $\mathbb Z_N$ gauge theory with $N$ large has a massless "QED phase". That is finitely many states per link with a photon.

## 2. What the three sides say

**Collins, Perez and Sudarsky**, [hep-th/0603002](https://arxiv.org/abs/hep-th/0603002), "Cutoffs in QFT and the physical regularization problem". They grant the symmetry: exchanges of axes "are enough to restrict counterterms". But of all the normal methods they say "in none of them is the regulated theory a normal quantum mechanical model", and "The regulated theory on a lattice is a purely Euclidean construct." They then ask "whether there exists a physical regularization of QFT in which LI is preserved naturally". The 2004 letter, [gr-qc/0403053](https://arxiv.org/abs/gr-qc/0403053), says less.

**Gambini, Rastgoo and Pullin**, [1106.1417](https://arxiv.org/abs/1106.1417) (no section numbers). With equal spacing "the integral vanishes by symmetry reasons". They concede "that we worked in the Euclidean theory", and never mention a positive $T$.

**Polchinski**, [1106.6346](https://arxiv.org/abs/1106.6346), fifth paragraph: "One might try to define the Lorentzian theory by continuation from the Euclidean lattice theory, and so benefit from the symmetry of the latter. However, a lattice propagator has an analytic structure not consistent with unitarity." No reference or calculation follows. Later: "Supersymmetry is the one known example" of another symmetry that protects.

**There is a reply**, [CQG 29, 088002](https://doi.org/10.1088/0264-9381/29/8/088002) (2012). It's one page and paywalled, and INSPIRE lists no citations. We found no free copy, so we don't know if it makes this point. Someone should read it before we claim a gap.

## 3. Is Polchinski's sentence wrong?

**Too strong as a general statement, right in narrower senses, and partly a matter of definition.**

*Where it fails* (PROVED, one line, unrefereed). Take the usual scalar propagator $1/(W+4\sin^2(k_0/2))$, with $W>0$ the mass and spatial part, and $a=1$. Over imaginary time $t$ it gives $e^{-E|t|}/(2\sinh E)$, with $\cosh E=1+W/2$. That is one real energy with positive weight, for every momentum. Wilson's gauge theory passes too, by Lüscher's proof.

*Where it holds*

- **If steps are made real instead of imaginary.** The same scalar then obeys $\sin^2(\omega/2)=m^2/4+\sum_i\sin^2(k_i/2)$. In three dimensions the right side can exceed 1, so frequencies turn complex. For gauge fields, Kanwar and Wagman credit Hoshina, Fujii and Kikukawa with showing this route isn't unitary.
- **For many other lattice actions**, as Lüscher and Weisz show.
- **For one step of the Gambini propagator.** Its $\sin^2k_0$ form gives zero at odd times, so the one-step $T$ has eigenvalues of both signs. Two steps are fine. The price is a doubled particle.

*Where it's definition.* $-\ln T/a$ gives one quantum system in continuous time. It matches the lattice only at whole steps of imaginary time. The space-time swap is a symmetry of the sum over histories, not of $H$. If "the Lorentzian theory" must itself have the symmetry, this doesn't qualify. If it only needs positive probabilities, real energies and one speed at long distances, it does.

His wider framework survives, because he allows for a protecting symmetry. The list of examples was one short.

## 4. Why the gravity side may not know

Lattice theorists would find this obvious. Three gravity reviews raise the symmetry and then drop it:

- Mattingly's 2005 review, [gr-qc/0502097](https://arxiv.org/abs/gr-qc/0502097): hypercubic symmetry suffices for rotations, but "No physically meaningful equivalent construction exists for the full Lorentz group". [Jacobson, Liberati and Mattingly](https://arxiv.org/abs/hep-ph/0407370) explain that a Minkowski lattice needs infinitely many neighbours.
- Carlip, [1207.2504](https://arxiv.org/abs/1207.2504): "It is not clear that a similar procedure exists for Lorentz invariance".
- Perez, [1205.2019](https://arxiv.org/abs/1205.2019): the Euclidean example "does not provide an answer to the question for the physical Lorentzian theory", citing Polchinski.

None of these passages mentions a positive $T$.

## 5. Neighbouring fields

- **Automata.** A real-time step has no such symmetry. Pollard ([Zenodo](https://zenodo.org/records/24845592), section 7) says fixed real-time steps bring the Collins shifts back. 't Hooft ([1405.1548](https://arxiv.org/abs/1405.1548), section 5.6.1) finds the logarithm of an automaton's step converges "too slow" to be local. That is a unitary step, not a positive $T$.
- **D-theory** ([hep-lat/9709120](https://arxiv.org/abs/hep-lat/9709120)). Quarks and gluons should differ in speed along the fifth direction, for lack of a symmetry.
- **Triangulations.** Ambjørn, Jurkiewicz and Loll ([hep-th/0105267](https://arxiv.org/abs/hep-th/0105267), section 6) prove positivity over two steps. Their layers single out time, so this symmetry doesn't protect it.
- **Chiral matter is a real obstacle.** The overlap Weyl fermion "is not reflection positive" ([2611.20084](https://arxiv.org/abs/2611.20084), November 2026, abstract).

## 6. Known and open

**KNOWN:** positive $T$ gives a unitary system; equal steps forbid different top speeds; the two together answer Collins et al.; a finite-state lattice can have a photon.

**Open, as far as we found:**

1. Is $-\ln T/a$ local, with exponentially falling terms, for an interacting lattice? We found no theorem. A nearby statement about quasi-local Hamiltonians is posed only as a conjecture ([1709.07691](https://arxiv.org/abs/1709.07691), conjecture 26).
2. Is it natural? The symmetry can't be seen in $H$. Among all local Hamiltonians, this one looks tuned.
3. Can it hold chiral matter?

**What might surprise a specialist.** Nothing here would surprise a lattice theorist. A quantum-gravity theorist might be surprised that the "Euclidean only" objection was answered in 1977.

**Searched, 29 December 2026.** Titles and abstracts of the 381 papers citing Collins et al. (both papers), Gambini et al. or Polchinski, by keyword; INSPIRE full text, about 35 queries; arXiv, about 60; Zenodo, 12; web, 10. **Read only as abstracts:** the 1977–84 papers. **Not opened:** the 2012 reply; Hoshina et al.; Moore's lattice lectures; a GitHub discussion (prabhatg/no-time-physics, 625) whose search summary suggests the same symmetry. Spin foams were searched only lightly.

## Verdict

- **Known**, in its main claim. Kill condition 3 is met. Only locality and the gravity-side explanation are alive.
- **Chance that a further round gives something specialists would use:** 15 in 100.
- **Best next calculation:** two coupled species with finitely many states per site. Compute $-\ln T$ and measure how fast its terms fall with distance, near the point where both become light.
- **What would change our mind:** a proof of locality for a whole class of interacting lattices (up), or the 2012 reply already saying this (down).
