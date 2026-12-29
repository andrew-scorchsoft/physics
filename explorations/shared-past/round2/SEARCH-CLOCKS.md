# What is already known about records locked by a missing clock (D261)

29 December 2026 · Claude, literature search only · no new theorem is claimed here, and no specialist has checked it. "Opened" means I downloaded the text and read the quoted part.

## Verdict

* **(a) Unknown independent shifts limit local detection.** The base fact is **KNOWN**, under the name *local superselection rule* or *lack of a shared reference frame*. Our trade-off with record error, $G\le D_{\rm rec}+4\delta(1-\delta)$, was **not found** in it. D261 can't claim that lacking a common clock limits what messages can find. That dates from 2003.
* **(b) Partly synchronised.** The two ingredients are **KNOWN**: a non-uniform shift law (2007) and a finite shared reference state with its error rate (2003–04). The curve of $G$ against $\delta$ and the size of the reference was **not found**.
* **The most useful thing the search turned up.** The 2003 lock is a *different* lock from ours, and it doesn't have our main limitation. Its keepers can read their own records. See "Two locks" below.
* **(c), (d)** are at the end.

## Two locks, easily confused

| | Ours | Verstraete and Cirac |
|---|---|---|
| Unknown on each run | which *slot* is slot zero | the *phase* between record values |
| Allowed local operations | those that commute with shifting the slot | those that conserve the record's own value (charge, particle number or energy) |
| Can a keeper read their own record? | No | **Yes, perfectly** |
| Best gap by messages on the flat packet with balanced sign | $G=4\delta(1-\delta)$, reaching 1 at $\delta=\frac12$ | $G=0$ at every $\delta$ |
| What the shared reference is | a common slot origin | a common phase |

An unknown *time* origin forbids superpositions of *energy*. So a record of "which time slot" gets our lock. A record of "which energy", or which charge, gets theirs. The right-hand gap follows at once from their Proposition 2, because blanking the phases leaves only the dephased state, so $G\le D_{\rm rec}$. That step is **our reading, not a statement in the paper, and nobody has refereed it**. I checked the flat packet at $M=6$ numerically: the distance between the two settings after averaging is 1 for unknown slots and 0 for unknown phases.

**This matters for the decision note.** The README says observers who can read their own past have no protection. That holds for the resources considered there. It fails if the record is held in a conserved quantity and the observers share no phase reference. The scope of that sentence needs a second look.

**It may also survive repetition.** [MEDIUM](MEDIUM.md) finds that a clock origin which stays put is given away by one shared event. Verstraete and Cirac say their bit stays hidden "even if they are given multiple copies of the same hiding state". My check at $M=4$, with one unknown phase per keeper held fixed over up to four copies, agrees for the alternating sign ($D=0$). It fails for a half-and-half sign ($D=0.35,0.70,0.84$ at 2, 3 and 4 copies). A sign that looks exactly like a phase offset stays hidden. Others leak. NUMERICAL only.

## Closest papers, opened

| Source | What it proves | What it leaves |
|---|---|---|
| [Verstraete and Cirac, quant-ph/0302039](https://arxiv.org/abs/quant-ph/0302039) (PRL 2003) | Proposition 2: $\rho$ and its locally dephased version $\mathcal N(\rho)$ "cannot be distinguished using local operations and classical communication". So $\lvert01\rangle\pm\lvert10\rangle$ hides a bit perfectly. A shared entangled reference with $N$ particles reveals it with probability $N/(N+1)$. A *separable* pair of phase-locked coherent states also does, as the amplitude grows | One particle, one bit. No price on the records |
| [Schuch, Verstraete and Cirac, quant-ph/0404079](https://arxiv.org/abs/quant-ph/0404079), §V, Theorem 5, Eq. (19), Table I | The many-valued version: $N$ Fourier states $\sum_n e^{2\pi ikn/N}\lvert n\rangle\lvert N-1-n\rangle$ are "totally indistinguishable" locally. With a reference, the error in naming $k$ is $(N+1)(N-1)/3MN$ for a flat one of size $M$, or $(N^2-1)/12V$ for a Gaussian one of variance $V$. A perfect test needs "an infinite amount of nonlocality" | **Closest to "least shared reference".** Average error over all $k$ and pure references. Counts for nothing that the test destroys which value was recorded. [Companion letter, quant-ph/0310124](https://arxiv.org/abs/quant-ph/0310124) |
| [Bartlett, Rudolph and Spekkens, quant-ph/0610030](https://arxiv.org/abs/quant-ph/0610030) (review, 2007), §II.C, §III.C.3, §VI.C.1 | Eq. (3.33): optimising over local symmetric operations equals optimising over all local operations on the state averaged with *independent* group elements, $\mathcal U_A\otimes\mathcal U_B$ (shown for entanglement measures). Partial correlation is a "weighted G-twirling" with a "non-uniform measure". Bounded references still allow hiding if enough systems are used | Defines the partly synchronised case but gives no detection bound. No record error |
| [Kitaev, Mayers and Preskill, quant-ph/0310088](https://arxiv.org/abs/quant-ph/0310088), Theorem 1 and §VI | Theorem 1: cheats who may pass quantum systems among themselves can simulate anything a superselection rule forbids. §VI: hiding holds only without a shared phase standard, and "quantum communication is needed to establish" one | The lock is never absolute. It is a statement about a missing resource |
| [Zhang and Jennewein, 2501.16670](https://arxiv.org/abs/2501.16670), Lemma 1, Proposition 1, Theorem 2 | Two telescopes without a shared phase reference: the first-order signal has no information left. With at most $N$ reference photons the recovered fraction is at most $\cos\frac{\pi}{N+2}\approx1-\frac{\pi^2}{2N^2}$, with the optimal state given | An optimal finite reference, but for *estimating* a weak signal. No records to protect. [Tsang, 1108.1829](https://arxiv.org/abs/1108.1829), has the older local limit |
| [Keraitis, Zenodo 25127330](https://zenodo.org/records/25127330), 12 December 2026, Theorems 1 and 2 | Fermion rings of size $L$, two fluxes. If the unknown phases are **renewed on every copy**, the copies needed grow exponentially in $L$. If they are unknown but **stay the same**, $\Theta(L\log(1/\epsilon))$ copies are enough | Closest to "fresh or persistent origin?" Credits superselection hiding for the general pattern. A preprint with AI-assisted proofs and, it says, no specialist review. Allows joint tests, and no record error |
| [Jiang, Zenodo 24168007](https://zenodo.org/records/24168007), 13 November 2026, Theorems 2–5 | Redundant records seen from a quantum reference frame. A helper who publishes one of $K$ messages about the old origin restores the ideal record structure only to error of order $1/K^2$, or $e^{-2R}$ for $R$ nats | **Closest pairing of records with a partly shared origin.** It asks when records become ideal, not what influence they hide |
| [Lugli, Perinotti and Tosini, 2002.10197](https://arxiv.org/abs/2002.10197), Theorems 1, 2 and 4 | Local discrimination of fermion states (a two-sector rule). Exact condition, optimal error, and one maximally entangled ancilla pair is enough | Only two sectors. Damage not priced |
| [Mohammady, Miyadera and Loveridge, 2110.11705](https://arxiv.org/abs/2110.11705), Theorem 3.1 | Under a conservation law, small error *and* small disturbance both need large coherence in the apparatus | The likely tool for joining reference size to $\delta$. One system, not two parties with messages |

**Also opened, less close.** [Harrow, Oliveira and Terhal, quant-ph/0506133](https://arxiv.org/abs/quant-ph/0506133): Theorem 1, uniform misalignment gives no gain in bit commitment, but some non-uniform laws do. [Ahmadi, Smith and Dragan, 1508.03341](https://arxiv.org/abs/1508.03341): sending spin states when frames are partly correlated. [van Enk, quant-ph/0410083](https://arxiv.org/abs/quant-ph/0410083): "refbits" for a partly present phase reference. [White, Vaccaro and Wiseman, 0807.0064](https://arxiv.org/abs/0807.0064): best reference for recovering entanglement, one particle. [Jennings, 1011.4252](https://arxiv.org/abs/1011.4252): independent averaging at both ends, for spins. [Bartlett and others, quant-ph/0412158](https://arxiv.org/abs/quant-ph/0412158): a reference "activates" entanglement. [Paterek and others, 1004.5184](https://arxiv.org/abs/1004.5184): a reference helps violate a Bell inequality only if it was *not* made by local operations and messages. [Le, Mironowicz and Horodecki, 2006.06364](https://arxiv.org/abs/2006.06364), Theorem 1: when records look objective in every frame. [Mitsuhashi and Tajima, 2609.40255](https://arxiv.org/abs/2609.40255) and [2612.30382](https://arxiv.org/abs/2612.30382): conversion rates under messages plus a symmetry, for many copies. [Degradation of a reference, quant-ph/0602069](https://arxiv.org/abs/quant-ph/0602069): the number of uses grows as the square of its size.

**Private frames as keys.** [quant-ph/0403161](https://arxiv.org/abs/quant-ph/0403161), and §III.D of the review: a frame shared by two friends and unknown to an eavesdropper works like a one-time pad. The holders there *have* the key. Ours don't, so it's the reverse situation.

**Clocks in practice.** [Preskill, quant-ph/0010098](https://arxiv.org/abs/quant-ph/0010098), §§VI–VII and IX: an unknown offset survives entanglement purification, and measuring in the superposition basis needs a "phase lock". [Ho, Lamas-Linares and Kurtsiefer, 0901.3203](https://arxiv.org/abs/0901.3203): two unsynchronised clocks recover their offset to nanoseconds just from pairs of simultaneous events. [2612.01548](https://arxiv.org/abs/2612.01548), abstract only, December 2026: the photons themselves carry the clock. So shared events are themselves a clock reference, which supports MEDIUM's kill.

## Zenodo 25174983, now read

[Rondon De Vivo, "Reading time from a quantum reference"](https://zenodo.org/records/25174984), 13 December 2026, 18 pages. The number in RESTART redirects to version 25174984. One system and one stored reference undergo a **common** unknown rotation, drawn from all rotations. Theorems 1 and 2 give the exact region of two scores for one measurement on the system: how much of the signal its outcome keeps, and how much its least-disturbed output keeps. It cites Lim and others only as related work.

**It doesn't cover THEOREM.md.** It has one party measured, a common rotation, no address record, no message protocol and no $\delta$. It does say "Independent rotations on S and M erase even the pair signal", and "With a persistent frame and many training pairs, the task would change". Both agree with what we find. **No priority problem.**

## (c) The closest open question a paper asks

Bartlett, Rudolph and Spekkens, §VII:

> "What is the answer to such questions in the case where one has an imprecise RF or two parties share RFs that are only partially correlated? […] these sorts of questions have been scarcely addressed for the case of shared RF that are partially correlated."

It is from 2007 and is about tasks in general. Ahmadi and others repeated the point in 2016: "the literature is mostly concerned with the special case wherein the local RFs of involved parties are completely uncorrelated". They name Bell tests and optimal states as next steps. **I found no paper that asks about hidden influences and records.** Zhang and Jennewein ask for optimal references under loss: "Determining optimal ancilla states and measurements for noisy, repeaterless networks remains an open problem."

## (d) What would still be worth proving

1. **The three-way trade-off.** With records held in a conserved quantity, readable by their keepers, and a shared reference of size $R$: the largest $G$ at record error $\delta$. The ends are known: $G=0$ at $R=0$, and Schuch and others' error rates when $\delta$ is free. The middle joins two established literatures, answers the 2007 question for one task, and would be usable by people working on reference frames and long-baseline interferometry. **This is the one I'd pick.** Kill it first by asking whether a reference good enough for the test always lets $\delta$ fall as $1/M$.
2. **The same for our slot shifts with a non-uniform law.** Weaker. MEDIUM already has a protocol costing about $1.17\,b/M$, and ordinary clocks fail the premise. A matching lower bound would be a lemma.
3. **Which signs stay hidden when the unknown phase persists.** Small. Verstraete and Cirac give one case. It decides whether the readable lock survives calibration.

**Not worth claiming:** that no common clock limits local detection, that independent shifts matter and common ones don't, that a finite reference unlocks at a rate set by its size, or that renewed phases protect better than persistent ones.

## What was searched

29 December 2026. **arXiv** (about 90 abstract and title queries, plus newest-first lists to late December 2026 for superselection, reference frames, data hiding, clock synchronisation, quantum clocks, symmetric local operations and Darwinism). **Zenodo** public search (20 queries). **GitHub** repositories (five queries, nothing relevant). **Web** (four queries, little use). **Citations** in OpenAlex: all listed papers citing Verstraete–Cirac (138), Schuch and others (126), van Enk (40) and Lugli and others (12), read by title.

Words tried: superselection, data hiding, G-twirl, weighted twirl, private or misaligned or bounded reference frames, phase reference, refbit, asymmetry with local operations, covariant local operations, conservation-law measurement limits, energy-time and time-bin entanglement without a clock, unsynchronised clocks, which-time measurement, broadcast structure across frames, long-baseline telescopes.

**Gaps.** Several arXiv queries were refused for rate limits and not all were repeated. The published Schuch and Lugli versions weren't compared with arXiv. [Fathi, Zenodo 19020677](https://zenodo.org/records/19020677), on records forcing phase information into large coalitions, was only skimmed. It bears on round one more than on clocks, and should be read there. No paper I looked for by name was closed to me. For the papers under "Also opened" and the long ones I read the abstract, the named theorem and the passages on local operations, not every page.

**Safe wording.** "We found no earlier example of a bound joining the gap, the record error and the shared reference. The hiding itself is due to Verstraete and Cirac (2003)."
