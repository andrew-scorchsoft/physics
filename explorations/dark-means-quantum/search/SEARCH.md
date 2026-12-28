# Has anyone shown that a dark gravity must be a quantum one?

Literature search for D196, 28 December 2026. The question and the definitions are in [`../QUESTION.md`](../QUESTION.md). This search was done without reading the counterexample, blind or referee folders.

It builds on, and doesn't repeat, four earlier searches: [`quiet-principle/SEARCH.md`](../../quiet-principle/SEARCH.md), [`quiet-vacuum/PRIOR-WORK.md`](../../quiet-vacuum/PRIOR-WORK.md), [`no-entangling/SEARCH-FINAL.md`](../../joining-up/no-entangling/SEARCH-FINAL.md) and [`glow/SEARCH-FINAL.md`](../../joining-up/glow/SEARCH-FINAL.md).

## Verdict

**Partly KNOWN. For the full claim we found no earlier example, and no published counterexample either.**

**What is KNOWN**

1. **Once the mediator is assumed to couple linearly, the noise step is known, joint noise included.** The noise can't be less than the size of the dissipation. The two are equal exactly when the surroundings never push the system upwards in energy, which means zero temperature. This is an inequality between matrices, so noise shared between two objects is covered. See Fleming, Hu and Roura (2010), and Miki and others (November 2026) for gravity.
2. **The nearest relativistic version is ten weeks old.** Matsui (October 2026, in Physics Letters B) takes any Lorentz-invariant Gaussian mediator of the total stress-energy. He shows that three conditions together leave only ordinary fields with positive weights, in their vacuum. One of the conditions says that decoherence equals radiation, and he shows it is the same as "positive frequencies only".
3. **The physical idea is old.** Dalibard, Dupont-Roc and Cohen-Tannoudji wrote in 1982 that an atom's ground state would collapse if the field's pull-back were there without its quantum vacuum noise. They credit Fain and Senitzky, in the 1960s.

**What we didn't find**

- A proof that starts from a general linear first-order map, with any kick operators allowed, including kicks on two kinds of matter that aren't just "linear in T1 + T2".
- A proof that starts from matter states staying dark. The near results either assume a quantum bath, or impose the noise condition directly.
- A dark joint-kick law that isn't graviton exchange.

Carney (2021) names the wider problem as open: whether gravity could be an open system in some other way. He says either a model or a no-go "would be extremely valuable".

**What this means for the claim.** If our proof first reduces the law to a coupling that is linear in T, and then uses darkness, the second half is known. Whatever is ours lies in the first half: ruling out all other joint kicks. That is where a proof or a counterexample has to do its work.

## Closest papers

"Opened" means we read the parts we rely on. "Abstract" means only that.

| Paper | What it has | What's missing for our question | Read |
|---|---|---|---|
| H. Matsui, *Interferometric trilemma for ultraviolet-softened gravity*, [2610.25994](https://arxiv.org/abs/2610.25994) v2, 12 December 2026, accepted by Phys. Lett. B | Influence functional (eq. 2) acting on the total conserved source, so cross terms are in. Assumes noise and commutator are sums over masses with weights ν and ε (eq. 5). P: visibility never exceeds one, so ν ≥ 0. D: decoherence equals radiation for all closed histories, which holds if and only if ν = ε, the "zero-temperature fluctuation–dissipation relation" (Lemma D, App. B.5). C: causality ties response to commutator, up to contact terms (App. B.6). Theorem (sec. III, eqs 7 and 8, App. B.8): P + D + C give a static force at least as strong as Newton's | Gaussian mediator coupled linearly to T is assumed, as is the form (5). D is imposed, not derived from matter staying dark. No general kick operators. Tree level. The conclusion is about the static force. It doesn't say the mediator must be a graviton | Opened, main text and Apps A.4 to B.9, G |
| Miki, Li, Ma, Liu, Chen, *Linear monitoring-feedback model for linearized gravity*, [2611.17642](https://arxiv.org/abs/2611.17642), 13 November 2026 | Sec. VI.B, eqs 79 to 89: the force-noise matrix obeys S ± 2 Im G ⪰ 0 for any number of masses, cross-object noise included. Quantum gravity's vacuum saturates it. A measurement-and-feedback device with entangled probes can saturate it too, and then matches linearised quantum gravity's noise and commutators (eq. 89) | Never says that darkness forces saturation. Slow masses, linear in position, Gaussian. Authors: "it does not assert equivalence to the full nonlinear or ultraviolet theory" | Opened, sec. VI |
| Fleming, Hu, Roura, *Non-equilibrium fluctuation-dissipation inequality*, [1012.0681](https://arxiv.org/abs/1012.0681), 2010 | Eqs 34 to 37: for any environment, to second order in the coupling and for several system operators at once, noise ≥ ± frequency × damping, as matrices. "The lower bound ... is exactly satisfied by (zero-temperature) quantum noise" | Environment is assumed quantum and coupled linearly. No relativity, no gravity, not stated as "dark means vacuum mediator" | Opened |
| Dalibard, Dupont-Roc, Cohen-Tannoudji, [J. Physique 43, 1617 (1982)](https://pro.college-de-france.fr/jean.dalibard/publi2/jphys_82.pdf) | Sec. 5.3.2: "the ground state cannot be stable in absence of vacuum fluctuations which exactly balance the energy loss due to self reaction". Treating one side as quantum and the other semi-classically "leads to inconsistencies" | One atom, electromagnetism, inside a model. Not a uniqueness theorem | Opened |
| Carney, *Newton, entanglement, and the graviton*, [2108.06320](https://arxiv.org/abs/2108.06320), 2021 | Sec. 2 assumes unitary scattering and Lorentz invariance. If Newton's force entangles, there must be massless bosons, but "They can however have any integer spin" | Assumes unitarity, which is what we want to drop. Intro: a precise statement for open systems is "a difficult problem left to future work". Conclusions: "Construction of or no-go statements about such a model would be extremely valuable" | Opened, except Apps B and C |
| Layton and Panella, *Entanglement on a plate, served by classical gravity*, [2612.39828](https://arxiv.org/abs/2612.39828), 23 December 2026 | Newtonian, memoryless. Noise can't fall below 4πG/k² (eq. 2), yet Diósi-Penrose gravity can still entangle interleaved plates (eq. 12). App. F: non-local noise can be made with local operations and entangled probes, and that route can also give "a noise free two-body Newtonian interaction" | Always noisy, so never dark. Nothing on the vacuum or on relativity: "understanding the generalisations of these results to relativistic classical-quantum theories ... provides an interesting direction for future work" | Opened |
| Unruh and Wald, [hep-th/9503024](https://arxiv.org/abs/hep-th/9503024), 1995 | Appendix, eqs 27 to 30: a field theory whose coupling is a random constant is causal, Lorentz covariant, conserves energy and momentum exactly, and still loses coherence | Not a counterexample at first order, where only the average coupling shows. It does show that dark plus causal **isn't enough beyond first order** | Opened |
| Diósi, [2206.05701](https://arxiv.org/abs/2206.05701), 2022 | Poulin's vacuum-stable law (eqs 6 and 7) is a coupling to very local white quantum noise. It isn't Lorentz invariant, and Diósi argues that exact relativistic dynamics "cannot be Markovian" | One kind of matter, no force, no joint kicks | Opened |

## Traps these papers point to

- **Vacuum noise alone proves nothing.** Matsui, [2610.35253](https://arxiv.org/abs/2610.35253), Theorem 1: for sources on fixed paths, a classical random field can copy every loss of coherence, vacuum noise included, if the graviton state has a non-negative Wigner function. What gives a classical field away is how matter heats or reacts, or a commutator phase between two interferometers. So darkness has to cover matter that can move and be excited.
- **"Must be quantum" can only mean "same law on matter".** Feedback with entangled probes can reproduce that law (Miki and others, sec. VI.B; Layton and Panella, App. F). Hotta, Murk and Terno, [2506.15291](https://arxiv.org/abs/2506.15291) (abstract and introduction read), say that any completely positive classical-quantum gravity fits inside a larger quantum theory. So "has a quantum model" is cheap. The strong claim is that the model is the graviton vacuum.
- **First order only.** A random G passes every darkness test (Unruh and Wald).
- **Positive weights and commutators are separate.** For kernels of Matsui's type, positivity gives only ν ≥ |ε|. Darkness must supply equality.

## The same theorem under other names

| Name | What we found | Status |
|---|---|---|
| Zero-temperature fluctuation-dissipation, quantum-limited detectors | Fleming, Hu and Roura above. Clerk and others, [0810.4729](https://arxiv.org/abs/0810.4729), eq. 4.11: a noise constraint that an ideal detector meets with equality. Tameshtit, [1309.5397](https://arxiv.org/abs/1309.5397): time-domain version for quadratic systems | KNOWN for linear coupling |
| Quantum Langevin equations | Ford, Lewis and O'Connell, Phys. Rev. A 37, 4419 (1988), abstract: a passive heat bath gives a positive-real memory function, and independent oscillators can realise the most general case. Senitzky, Phys. Rev. 119, 670 (1960), abstract: damping needs a quantum driving term | KNOWN for one particle, linear |
| Passivity, KMS, detailed balance | Pusz and Woronowicz (1978), Kossakowski, Frigerio, Gorini and Verri (1977), Frigerio and Gorini (1984). Finite-temperature relatives: which reservoirs or dilations go with detailed balance. **Not opened**: the publisher's site refused us | Relevant, contents unchecked |
| Spectrum condition | Kuckert and Landau are covered in the earlier searches. No paper found that applies it to a noisy map with joint kicks | Partly KNOWN |
| Stochastic gravity | Hu and Verdaguer, [0802.0658](https://arxiv.org/abs/0802.0658), searched for the relevant passages: noise and dissipation kernels are linked, for a given quantum field. No converse found | Not our claim |
| Open effective field theory | Salcedo, Colas, Dufner and Pajer, [2507.03103](https://arxiv.org/abs/2507.03103) and Amoretti and Brattan, [2609.12050](https://arxiv.org/abs/2609.12050), abstracts; lectures [2607.14351](https://arxiv.org/abs/2607.14351), searched for "purification", "dilation" and "zero temperature". General noise terms and positivity. No uniqueness claim from a dark vacuum found | Not our claim |
| Non-unitary field theory | Oppenheim and Reznik, [0902.2361](https://arxiv.org/abs/0902.2361), searched for vacuum statements: without energy conservation the vacuum is unstable. No joint-noise classification found | Not our claim |
| Relativistic open scattering | Kashiwagi and Matsumura, [2412.08154](https://arxiv.org/abs/2412.08154): a vacuum environment gives Poincaré-symmetric Lindblad laws. This is the forward direction. The converse isn't there | Forward direction KNOWN |
| Classical-quantum gravity | Carney and Matsumura, [2412.04839](https://arxiv.org/abs/2412.04839), partly read: the classical field "does not have a vacuum state". Fabiano and others, [2603.26075](https://arxiv.org/abs/2603.26075): slow-matter classification of the least noise for a law that doesn't entangle. Tomizuka and Takeda, [2604.06891](https://arxiv.org/abs/2604.06891), abstract: noisy quantum mediators can look classical | Not our claim |
| Entropic gravity | Carney and others, [2502.17575](https://arxiv.org/abs/2502.17575), searched: Newton's law with joint noise and no gravitons, but always with "anomalous heating" | Not dark |
| "The field must be quantum" arguments | Baym and Ozawa, [PNAS 2009](https://doi.org/10.1073/pnas.0813239106), abstract: Bohr's argument forces the electromagnetic field to be quantum but not the gravitational one. Belenchia, Mari, Danielson, Marletto-Vedral and Galley arguments are in the earlier searches. They use entanglement and causality, not darkness | Different premise |

## Side claim C: an extra short-range force can only strengthen gravity

**KNOWN, with conditions.** Don't log this as ours.

- Dvali, Folkerts and Germani, [1006.0984](https://arxiv.org/abs/1006.0984), sec. III, eqs 13 to 15: without ghosts, "Einsteinian gravity is the weakest among all possible gravities" with the same long-distance G. They build on earlier work by Brustein, Dvali and Veneziano.
- Matsui [2610.25994](https://arxiv.org/abs/2610.25994), eqs 7 and 8, gets it for the force too, from P + D + C.
- Banks and McCullough, [2009.12399](https://arxiv.org/abs/2009.12399), and Cembranos and others, [1706.07818](https://arxiv.org/abs/1706.07818), give related results for scalars and massive even spins.
- Ways out: vector forces coupled to something like baryon number repel, and so do ghosts. Screening and broken Lorentz symmetry also escape. A measured weakening would therefore not by itself disprove a dark mediator.

## Last few weeks

- **One to watch, not opened.** N. Quatela, Zenodo record [25700089](https://zenodo.org/records/25700089), dated 27 December 2026: data and code for an article titled "A kernel-independent floor on the vacuum particle-creation rate in linearised continuous classical–quantum gravity, and a 58.4 eV upper bound on a preferred-frame cutoff". From the title, it says that this class of classical gravity can never be dark. That bears directly on Stage 2, track A, and on our own glow results. We found no copy of the article itself on arXiv or the web. The record holds only a zip file, which we didn't download, because this search was limited to Zenodo's record search. **Someone should read it before track A starts.**
- M. Gallagher, Zenodo record [25579681](https://zenodo.org/records/25579681), 23 December 2026, "Gravity Must Be Quantum Given the State as Source". Abstract only. It assumes reversible evolution and that the state's stress operator sources the field. We assume neither, so it isn't our claim.
- Braccini and others, [2611.38148](https://arxiv.org/abs/2611.38148), 27 November 2026, abstract: when memoryless classical gravity can and can't entangle. Not about darkness.
- M. Caponi's December notes on Zenodo ([25084934](https://zenodo.org/records/25084934), [25095781](https://zenodo.org/records/25095781), [24754079](https://zenodo.org/records/24754079)), abstracts: vacuum glow and pair creation in particular collapse models. No converse claimed.

- P. Vourc'h ([25386203](https://zenodo.org/records/25386203)), A. Athri ([25252693](https://zenodo.org/records/25252693)) and I. Haq ([25513294](https://zenodo.org/records/25513294)), all December 2026, abstracts or parts of them: which joint dynamics don't entangle, irreversibility, and correlation limits in classical-quantum gravity. None starts from darkness.

## Citing papers checked

We read titles, and opened anything that looked close. None states our claim.

| Paper cited | INSPIRE count | Notes |
|---|---|---|
| Carney 2108.06320 | 114 | List read |
| Layton and Panella 2612.39828 | 0 | Five days old |
| Matsui 2610.25994 | 0 | Semantic Scholar lists one, "CRM VIb. What Can a Spin-Two Pole Tell Us?", on quadratic gravity. We couldn't find a copy to open |
| Miki and others 2611.17642 | 3 | Semantic Scholar lists five. Two are Zenodo notes on two-branch entanglement |
| Fleming, Hu, Roura 1012.0681 | 13 | |
| Diósi 2206.05701 | 19 | |
| Unruh and Wald hep-th/9503024 | 143 | Newest 100 read |
| Fabiano and others 2603.26075 | 10 | |
| Myrvold 1709.03219 | 19 | |
| Carney and others 2502.17575 | 10 | |
| Carney and Matsumura 2412.04839 | 11 | |
| Diósi 2404.07723 | 14 | |
| Kashiwagi and Matsumura 2312.04069 | 3 | |
| Dvali and others 1006.0984 | 101 | Newest 60 read |

## Queries run

All on 28 December 2026.

- **arXiv API**, about 40. Combinations of spectrum condition, passivity, KMS, vacuum-preserving, complete positivity, dilation, influence functional, Schwinger-Keldysh, positivity, Lindblad, Lorentz, collapse and gravity. Also five date-limited lists for November and December 2026 (October onwards for influence functionals and spectral representations). Four of the five were read whole. The last matched 174 papers, mostly off topic, and we read only the newest 50.
- **INSPIRE**, about 14 topic searches plus the citing lists.
- **OpenAlex**, about 20 topic searches and 13 title look-ups.
- **Semantic Scholar**, citing lists for eight papers, and four topic searches that gave nothing useful. See below.
- **Zenodo**, public record search, 17 queries.
- **GitHub**, 11 repository, 3 code and 2 issue searches. Nothing relevant in the titles. Two files in `Findeton/isp` have titles about joint laws and classical-quantum kernels. We couldn't open them.
- **Web**, 17 searches, ten of them in depth.

**What failed**

- Semantic Scholar refused the first four attempts (error 429). It worked later for citing lists, but still refused at least two of the four topic searches.
- Project Euclid served a robot check, so the three detailed-balance and passivity papers weren't opened.
- INSPIRE's `refersto:arxiv:` search returned unrelated results. We used record numbers instead.
- Fain (1966) and Senitzky (1968), cited by Dalibard and others, weren't opened.

## How sure we are

- **Fairly sure** that the linear-coupling half is known, and that the side claim is known.
- **Less sure** that the general-kick half is absent. It could sit in the mathematical literature on dilations with positive energy, or in 1970s papers on reservoirs, which use other words. The unopened papers are the likeliest place.
- Search again once the claim has its final form. If the proof ends up needing T-linear coupling as an assumption, compare it line by line with Matsui 2610.25994 before calling any of it ours.
