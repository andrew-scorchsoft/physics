# Does any data bear on Wolfram's picture?

26 December 2026. No specialist has checked this. It doesn't meet the bar. Numbers marked "ours" come from `claim_c.py`.

**Verdict.** We found nothing in data that favours Wolfram, and no entry in `ANOMALIES.md` connects. His estimated spacing, 10⁻⁹³ m, puts most effects far out of reach. Narrower versions are ruled out or in trouble.

## What they say, and what's measured

| Their statement | Best number we opened | What it means |
| --- | --- | --- |
| Dimension can vary with place and time ([2021 update](https://writings.stephenwolfram.com/2021/04/the-wolfram-physics-project-a-one-year-update/)). No size given | Orbits: dimension within 1.7×10⁻⁹ of 3 (Mercury), 1.5×10⁻⁹ (binary pulsar), [abstract only](https://doi.org/10.1209/0295-5075/1/2/002). Hydrogen: about [4×10⁻¹¹](https://arxiv.org/abs/1903.00587). Microwave sky: about [10⁻⁵](https://arxiv.org/abs/0806.2675). Gravitational waves: [4.02 +0.07 −0.10](https://arxiv.org/abs/1801.08160) spacetime dimensions | Rules out a steady, uniform shift that size. Small patches or brief fluctuations aren't covered |
| Spacing about 10⁻⁹³ m ([paper, section 8.20](https://arxiv.org/abs/2004.08210)), which he calls unreliable | Photon speed changing with energy: scale above [10 Planck energies](https://arxiv.org/abs/2402.06009) (linear), 6×10⁻⁸ (quadratic) | Bites near Planck spacing, not at 10⁻⁹³ m |
| Top entanglement speed ζ ≈ 10⁵ Suns a second | Brightest measured merger we checked: [200 Suns a second](https://arxiv.org/abs/1602.03837) | No test. In these units ζ is just the Planck power, whatever the spacing (ours) |
| Light "oligons", a few times 10⁻³⁰ eV, could be dark matter | Under [5% of dark matter](https://arxiv.org/abs/1410.2896) between 10⁻³² and 10⁻²⁵·⁵ eV | All dark matter: ruled out, if they act like axions |
| Dark matter as ["spacetime heat"](https://writings.stephenwolfram.com/2024/08/five-most-productive-years-what-happened-and-whats-next/) | None | No prediction to test |
| Quantum computers gain nothing: P = BQP, after coarse-graining ([Gorard 2020](https://doi.org/10.25088/ComplexSystems.29.2.537)) | [67 qubits](https://arxiv.org/abs/2304.11119) and [103 qubits](https://arxiv.org/abs/2506.10191), both claimed beyond known classical methods. 12 qubits did a job [provably needing 62 classical bits](https://arxiv.org/abs/2509.07255) | Strains it, doesn't refute it. Hardness is unproven, and Gorard allows exceptions |
| Discreteness changes black hole accretion ([Gorard 2024](https://arxiv.org/abs/2402.02331)) | None | "Tentative" by his own account |

## Claim C

**PROVED, one line.** Average over all observers in the rapidity ball. Each link serves observers filling at most a ball of radius d, so links ≥ c × V(h)/V(d), with V = π(sinh 2h − 2h). V checks numerically. Links exactly at light speed have no rapidity and count for nothing.

Boosts below are relative to the microwave background, with c = d = 1:

| Particle | Boost factor | Rapidity | Links per event |
| --- | --- | --- | --- |
| [Crab electron](https://arxiv.org/abs/2204.02956), 2.3 PeV, inferred from its light | 4.5×10⁹ | 22.9 | 2.5×10¹⁹ |
| Cosmic ray, 10²⁰ eV, if a proton | 1.1×10¹¹ | 26.1 | 1.4×10²² |
| [Neutrino](https://arxiv.org/abs/2502.12070), 220 PeV, mass [below 0.45 eV](https://arxiv.org/abs/2406.13516) | over 5×10¹⁷ | over 41.4 | 3×10³⁵ |

**It isn't a physical limit yet.** It assumes that matter needs a link near its own motion, that all directions matter equally, and that the network's frame is the microwave background's. The first is very weak: ordinary waves cross lattices without such links. Taken literally, four links per event would cap boosts at a factor of 2.3, which any accelerator refutes.

**Blocks rescue small valence.** With four links per event:
- By counting alone, the proton needs blocks of 3.5×10²¹ events and the neutrino 7×10³⁴. At Planck spacing that's at most 3×10⁻²⁸ m and 7×10⁻²⁴ m across. Nothing we found excludes either.
- Counting is optimistic. On a cubic lattice, the wait for a pair of points near your motion grows like the boost factor, or its square along an axis (NUMERICAL, factors up to 74).

What's left is the old rule: waves must be much longer than the spacing. For a cubic lattice, [Auger's photon limit](https://arxiv.org/abs/2112.06773) would mean spacing below about 0.4 Planck lengths (ours). That needs some protons among the highest-energy cosmic rays.

## The stronger argument: frame effects leak

[Collins et al.](https://arxiv.org/abs/gr-qc/0403053) find that a Planck-scale preferred frame gives different particles top speeds differing by 0.1% to 10%, however small the spacing. So 10⁻⁹³ m doesn't help.

Measured gaps:
- Electron faster than light: under [5×10⁻²¹](https://arxiv.org/abs/1306.6095).
- Electron slower: under 4×10⁻¹⁹ (ours, from [LHAASO's 1.14 PeV limit](https://arxiv.org/abs/2106.12350)).
- Gravity against light: [−3×10⁻¹⁵ to +7×10⁻¹⁶](https://arxiv.org/abs/1710.05834).
- Direction tests in the lab: about [10⁻¹⁸](https://arxiv.org/abs/1412.6954) for light, [10⁻²¹](https://arxiv.org/abs/1809.10742) for electrons.

The estimate misses by 15 to 19 powers of ten.

Published escapes:
- **Supersymmetry:** [forbids the dangerous terms](https://arxiv.org/abs/hep-ph/0404271).
- **Speeds that converge:** [usually too slowly](https://arxiv.org/abs/1102.0789), but [faster with strong forces](https://arxiv.org/abs/1305.0011).
- **A hidden sector:** the violation [reaches matter only through gravity](https://arxiv.org/abs/1010.5249).
- **Loop gravity:** [claimed](https://arxiv.org/abs/1106.1417), [disputed by Polchinski](https://arxiv.org/abs/1106.6346).
- **No preferred frame:** random causal sets, which Collins et al. cite.

A lattice with a discrete Lorentz symmetry might also escape. [Jacobson, Liberati and Mattingly](https://arxiv.org/abs/gr-qc/0404067) (2004, section 2.3) raised this, and noted that each point then has infinitely many neighbours. **That is earlier work on Claim B and needs crediting.**

## Status

- Uniform dimension shift above about 10⁻⁹, if gravity follows the dimension: FALSE.
- Oligons near 10⁻³⁰ eV as all dark matter: FALSE, if axion-like.
- Fixed network with a preferred frame and no protection: disfavoured by 15 or more powers of ten (KNOWN).
- Wolfram's own reply is that [causal invariance gives Lorentz symmetry](https://www.wolframphysics.org/questions/spacetime-relativity/how-can-your-models-be-lorentz-invariant/). If so, this data can't touch him.

## The most telling observation

An error-corrected quantum computer factoring numbers far beyond classical reach. Gorard made that prediction himself. Success would sink "P = BQP" in practice, though not the whole framework. An unexplained failure to scale would be a hint in its favour. Error correction already [improves with size](https://arxiv.org/abs/2408.13687), by 2.14 times per step.
