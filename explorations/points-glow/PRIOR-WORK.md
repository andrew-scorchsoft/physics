# Has anyone already done this?

*27 December 2026. One AI agent, who was told our answer. No specialist has checked this.*

## Verdict

**PARTLY KNOWN. Kill test 1 isn't met.**

| Piece | Status |
| --- | --- |
| Interacting fields on a causal set can make particles from nothing | **KNOWN.** Zalel, July 2026, one sentence |
| In a relativistic theory, a steady vacuum glow per volume is zero or infinite | **KNOWN.** Pearle 1999, Myrvold 2017, and Piccione, October 2026. Piccione uses random spacetime points, with an ordinary smooth field |
| A rate, a bound or a scaling for a field that lives *on* the points | **We found no earlier example** |
| W(x,x), the field's average square at a point, against region size at fixed density in 4D | **We found no earlier example.** Two published results do limit it. See "What the literature already implies" |
| "The glow is unphysical" | **Not said about interacting fields on a causal set.** But the idea of a particle in this vacuum was attacked in print in 2012, and Sorkin noted in 2017 that a finite region leaves the state slightly excited |

So don't present "zero or infinite" as ours. What's left is the rate on the points themselves, and whether those quanta mean anything.

## The closest papers

All were opened. Quotes come from the papers themselves. "Read" means the relevant sections. "Searched" means a keyword search of the full text, then the passages it found.

| Paper | What it has | What it lacks |
| --- | --- | --- |
| **Zalel**, [2607.04980](https://arxiv.org/abs/2607.04980), section 2, after eq (6). Read | The overlap of a pair of particle states "is always non-vanishing since there are no spacetime symmetries to dictate transition rules (for instance, no analogue of momentum conservation). Therefore, particle production can come about in the interacting (but not in the free) theory" | Any size. Doesn't call it a problem |
| **Piccione**, [2610.10980](https://arxiv.org/abs/2610.10980), sections I and IV. Searched | A field coupled at Poisson-sprinkled points. The density of particles from the vacuum "in a relativistically invariant theory is either zero or infinite". Cures it by subtracting the vacuum's part, which costs positivity on ordinary states | The field is an ordinary smooth one. No causal-set field, no Sorkin–Johnston state |
| **Myrvold**, [1709.03219](https://arxiv.org/abs/1709.03219), section on a stable vacuum. Read | "if there is any particle production from the vacuum at all, it cannot be kept finite", because every boost must be equally likely | Collapse models with ordinary fields. It needs a vacuum that looks the same to everyone. A finite region doesn't give one |
| **Pearle**, [quant-ph/9902046](https://arxiv.org/abs/quant-ph/9902046). Searched | White relativistic noise makes "particles with all energies out of the vacuum (amounting to infinite energy/sec-vol)" | Same |
| **Albertini, Dowker, Nasiri and Zalel**, [2402.08555](https://arxiv.org/abs/2402.08555), sections 5.3, 6 and 7. Read | The S-matrix we use. ⟨S⟩ is "the sum of vacuum bubble diagrams". They ask for the mean and spread of diagrams over sprinklings | They don't evaluate ⟨S⟩ |
| **Hawkins, Rejzner and Zalel**, [2611.38386](https://arxiv.org/abs/2611.38386), sections 1, 2.1 and 6. Read | They don't normal order: "The coincidence limits W_xx = Δ^F_xx are finite, so V(φ̂_x) is a well-defined operator and no renormalisation is needed" | True for each finite set. Nothing on growth with the region |
| **Jubb**, [2306.12484](https://arxiv.org/abs/2306.12484), the arXiv version of the handbook chapter. Sections II.A and V read | On a finite causal set you can't let time run to infinity, so "It is not clear, then, how one can recover the ground state of the interacting theory". Lists scattering amplitudes and renormalisation as future work | No rate |
| **Johnston's thesis**, [1010.5514](https://arxiv.org/abs/1010.5514), chapter 5. Read | The first version of this S-matrix, eq (5.43), with vacuum diagrams drawn (figure 5.1). Notes there's no Poincaré transformation on a causal set (5.8.2) | Its discussion never raises momentum conservation, or the vacuum emitting |
| **Sorkin**, [1703.00610](https://arxiv.org/abs/1703.00610), section 4. Read | In a finite region the Sorkin–Johnston state isn't the lowest-energy one. In 4D the "net occupation number" diverges (footnote, page 23) | Smooth spacetime, free field |
| **Fewster and Verch**, [1206.1562](https://arxiv.org/abs/1206.1562), sections 1 and 4.4. Read in part | "there is no way to base a particle interpretation, and estimates related to cosmological particle production, on using S-J states as reference states" | Smooth slabs of finite duration, free field |
| **Hossenfelder**, [1309.0314](https://arxiv.org/abs/1309.0314), sections 4, 5 and 7. Read in part | Random points that break momentum conservation. Works out light decaying and electrons radiating. The momentum change "can become arbitrarily large due to Lorentz-invariance", but is limited by the width of the incoming particle | Never asks what happens with nothing coming in, where no width limits it |
| **Schreck, Sorba and Thambyahpillai**, [1211.0084](https://arxiv.org/abs/1211.0084), eqs (3.13) to (3.21). Read in part | Randomly sprinkled point defects with random signs. Averaging over them inside an amplitude gives a "translation invariant theory that clearly obeys the property of momentum conservation" | Our text search found nothing on emission from the vacuum |

Also useful:

- **Mattingly**, [0709.0539](https://arxiv.org/abs/0709.0539): field theory on causal sets "is not well developed enough to know what the swerve effect might do to virtual states". Footnote 3 sets particle creation aside.
- **Bedingham**, [1612.09470](https://arxiv.org/abs/1612.09470), after eq (28): hopes that spacing makes collapse heating finite.

## What the team needs to know

### 1. Is leaving this vacuum "particle creation"?

**The authors who build the theory say yes, by definition.**

- [2402.08555](https://arxiv.org/abs/2402.08555), section 6: in-states and out-states are eigenstates of a number operator at the first and last point, with no interactions in a "past" and a "future" region. They rely on the match with the usual vacuum when spacetime has a time symmetry, which "one can show formally".
- [2607.04980](https://arxiv.org/abs/2607.04980): |0⟩out = S†|0⟩. The eigenvalues of iΔ "play the role of positive frequencies".
- They restrict it. A number operator at a point in the middle is "problematic", because it depends on the labelling.
- Johnston's thesis, section 5.8.1, is more careful. It asks "in what sense do vectors in H represent states of the particles?" and only *suggests* momentum states.

**Others say no, or not quite.**

- Sorkin (1703.00610) works out one oscillator watched for a time T. The state is off by about 1/(ωT): "The oscillator will be slightly excited." In 4D the total over modes diverges. His cure is a soft edge to the region.
- Fewster and Verch show that, for a three-sphere watched for different lengths of time, the states "induce incompatible notions of 'vacuum' and 'particles'" (their words are for the generic case).
- The papers that define the state call it "ground state" and "vacuum" too. [1205.1296](https://arxiv.org/abs/1205.1296), section 3, says it does "depend on the region with which one begins".

**So kill test 3 matters most.** The free state already differs from the ordinary vacuum in a finite region. A run needs to show an excess that the free theory lacks. A second field used as a detector should be tried with a soft edge, and compared with the interaction off.

### 2. Is there a rule for amplitudes over many sprinklings?

**We found none for turning amplitudes into probabilities.** What's in print:

| Rule | Where | What it means here |
| --- | --- | --- |
| Work out a quantity on each sprinkling, then average it | 2402.08555, "Discrete/continuum correspondence" and section 7 | If the quantity is a probability, you square first. The glow survives |
| Average the propagator | [Johnston 0806.3083](https://arxiv.org/abs/0806.3083), section 3.3; [Shuman 2307.08864](https://arxiv.org/abs/2307.08864), section on averaging | Meant for comparing with smooth spacetime. No rule for squares |
| Put the averaged propagator into ordinary field theory | Johnston's thesis, section 5.9 | Calls it a "phenomenological model". Momentum is conserved again, so I'd expect no glow |
| Put the causal set itself in the double sum over histories | [Sorkin 1107.0698](https://arxiv.org/abs/1107.0698), section 5: "Really the causet itself needs to be included in the decoherence functional" | An aim. No formula given |
| Average over random points *inside* an amplitude | Schreck and others, 1211.0084, eqs (3.13) to (3.21), for defects in smooth spacetime | The nearest thing to "add first". It restores momentum conservation. Not a causal-set rule, and they don't justify it for probabilities as far as we saw |
| Average physical quantities over random lattices | Christ, Friedberg and Lee, [1982](https://doi.org/10.1016/0550-3213(82)90222-X). **Abstract only** | Averages "can therefore be translationally and rotationally symmetric". Their points are scattered in space, and we didn't see their rule for transitions |

For causal sets, "add amplitudes first, then square" would be **our own proposal**, not a published rule. Say so if we test it.

### What the literature already implies

*My inference, from published pieces. Nobody has checked it.*

**The average of W(x,x) over the region can't grow faster than T, for the massless link rule in 4D.**

1. iΔ = i a (L − Lᵀ), with a = √ρ/(2π√6). So the squares of its positive eigenvalues add up to a² × (number of links).
2. At most half of the N eigenvalues are positive. So the average of W(x,x) is at most a √(links / 2N).
3. [Glaser and Surya, 1309.3403](https://arxiv.org/abs/1309.3403), give links ~ N^(2−2/d), so N^(3/2) in 4D. That makes the ceiling grow as N^(1/4), which is T.

A quick run of mine at the judge's settings (fixed N, new seeds):

| N | T | Links per point | Average W(x,x) | Ceiling | W(x,x) in the middle |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 500 (6 runs) | 7.9 | 11.2 | 0.101 | 0.154 | 0.115 |
| 1,000 (4 runs) | 9.3 | 17.8 | 0.130 | 0.194 | 0.149 |
| 2,000 (3 runs) | 11.1 | 27.9 | 0.165 | 0.243 | 0.190 |
| 4,000 (1 run) | 13.2 | 42.7 | 0.208 | 0.300 | 0.247 |

- The middle values match the judge's 0.114, 0.151, 0.192 and 0.246.
- The average grows as T^1.4 here, but so far the ceiling itself grows as T^1.3. **So the judge's T^1.4 can't last for the average.** These sizes are too small to read off a final power. The T^5 for φ⁴ is suspect for the same reason.
- This doesn't show that W(x,x) keeps growing. It only caps the average. It says nothing direct about one point, or about the massive or layered rules.

**If a published conjecture holds on a sprinkling, any lasting growth of the average has to sit in the grainy modes.** [Jones and Yazdi, 2606.00311](https://arxiv.org/abs/2606.00311), eqs (24) and (25), conjecture that smooth 4D eigenvalues fall as n^(−1/3). Their 200,000-point run "roughly agrees". Add up the first N^(3/4), the cut used in [2008.07697](https://arxiv.org/abs/2008.07697), and the share of W(x,x) is constant at fixed density. That bears directly on kill test 3(c), "hidden, harmless". The judge saw growth even with that cut, up to a few thousand points, so this needs a run at larger sizes.

## Other fields

| Line | Result |
| --- | --- |
| Smooth theory from averaging the wave operator: [1411.6513](https://arxiv.org/abs/1411.6513), searched. [1604.02448](https://arxiv.org/abs/1604.02448), abstract only | Extra "off-shell" particles, made when ordinary ones scatter. Averaging first gives a smooth theory that is the same everywhere, so it can't show our effect |
| Swerves: [0810.5591](https://arxiv.org/abs/0810.5591), [1009.1593](https://arxiv.org/abs/1009.1593), [astro-ph/0607485](https://arxiv.org/abs/astro-ph/0607485), [2409.02188](https://arxiv.org/abs/2409.02188) | Single particles or gases heating up. In Philpott's thesis and Kaloper and Mattingly, no vacuum production found |
| Energy loss and dark energy: [1604.04183](https://arxiv.org/abs/1604.04183), [1711.05183](https://arxiv.org/abs/1711.05183) | Matter, not the vacuum. The second says massless fields "are ruled out as leading probes of discreteness". **Someone from that school would object to a massless-only test, so run a massive field too** |
| Pure states turning mixed: [Unruh and Wald, hep-th/9503024](https://arxiv.org/abs/hep-th/9503024). Banks, Peskin and Susskind (1984), abstract only | The old version of "locality or energy conservation must go". Unruh and Wald give examples with tiny violations. That's a possible source of ways out |
| Randomly shaken mirrors: [2212.13821](https://arxiv.org/abs/2212.13821) | Particles from random motion of a cavity wall. Same mechanism, no relativity |
| Lorentz-invariant defects as a field's surroundings: [1703.10585](https://arxiv.org/abs/1703.10585), [2310.04319](https://arxiv.org/abs/2310.04319) | A mass shift after averaging. No emission worked out |
| New causal-set propagators: [2610.26221](https://arxiv.org/abs/2610.26221), [2604.24812](https://arxiv.org/abs/2604.24812) | Free propagators only |
| Algebraic version: [1908.01973](https://arxiv.org/abs/1908.01973), section IV | Has a formal S-matrix. Our text search found nothing on vacuum emission |

## What's left for us

1. **The rate on the points themselves**, with its scaling. We found nobody who has it.
2. **Whether W(x,x) settles, grows as T, or something between**, and in which modes. This is cleaner than the glow, and it matters to Hawkins, Rejzner and Zalel's "no renormalisation is needed".
3. **Whether the zero-or-infinite rule carries over.** Its proofs assume a vacuum that looks the same to everyone. A causal set in a finite region has an edge and a frame. If the rate grows with the region, that's how "infinite" would look.
4. **Whether a smooth low-energy detector notices.** No paper we found puts a detector on a sprinkling.
5. **An amplitude rule** that keeps scattering and a dark vacuum. We found none in print.

**If it holds up, credit it like this:** Zalel for saying particles can appear, and Pearle and Myrvold for zero or infinite. We'd add the size on a sprinkling, and where it goes.

## What was searched, 27 December 2026

- **arXiv:** 28 queries, including causal set with interacting, vacuum, momentum, energy conservation, scattering and decoherence; random lattice; spacetime defects; dynamical Casimir with disorder; and everything naming "causal set" since 1 November 2026. The newest hit on the topic is [2612.35925](https://arxiv.org/abs/2612.35925) (21 December), about swerves of gravitational waves.
- **INSPIRE:** about 20 searches by abstract, title or author.
- **INSPIRE citation lists, by title:** 2402.08555 (9 papers), 2607.04980 (1), 2611.38386 (0), 2610.26221 (0), 2306.12484 (5), 1701.07212 (25), 0909.0944 (86), 0806.3083 (75), 1107.0698 (56), 1908.01973 (18), 0709.0539 (12), 1309.0314 (16), 2212.10592 (3). Also two INSPIRE full-text searches: "causal set" with "vacuum persistence" gave none, and with "particle production" and "sprinkling" gave six, all looked at by title. One of those was Piccione.
- **Zenodo:** seven searches. The relevant hits are about entanglement entropy and spectra. We read the summaries of eight records. None has a rate.
- **GitHub:** five searches. No code for interacting fields on causal sets.
- **Web:** 13 searches, including detectors on causal sets, random media, averaging and defects.

## Gaps

- **Not found or not opened:** Albertini's thesis, which Jubb calls "the inspiration for much of what follows". Her [2025 talk slides](https://www.icts.res.in/sites/default/files/seminar%20doc%20files/Emma%20Albertini%20Feb%2020.pdf) were read, and have no rate. Meyer's 1997 work on Feynman diagrams on causal sets, which Johnston mentions, wasn't found either. **Either could hold a surprise.**
- The 1980s random-lattice papers were seen as abstracts only.
- Collapse papers weren't fully searched again. An earlier [search of ours](../joining-up/glow/PRIOR-WORK.md) covers most of them.
- Citation lists were scanned by title, so a remark buried in an unrelated paper could be missed. INSPIRE's full-text search doesn't cover everything.
- A search that finds nothing isn't proof that nothing exists.
