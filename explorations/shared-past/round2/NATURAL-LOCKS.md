# Records labelled by energy or charge: is the missing clock a real lock?

29 December 2026 · Claude, for [D261](../ROUND2.md), line 1b · numbers from [natural_locks.py](natural_locks.py), under a second. Proofs are by their author. No second reader and no specialist has checked them. Every source quoted was opened, and the part used was read.

**Verdict. This is a textbook fact in other words.** Two laboratories that share no phase reference can't see a relative phase between distant memories. Groups that link distant memories know this and build phase locks to deal with it. The lock is real as a shortage of a resource. It is not a law, and it hides very little:

* The only influences that stay hidden over repeated runs are ones that look exactly like a clock error. For two evenly matched alternatives that is the same thing as moving one laboratory by half a wavelength.
* If the influence is switched on for some runs and off for others while the clock phase holds still, two runs already start to show the switch.
* What reveals it doesn't have to be a clock. Earlier runs, left unread, will do.

The line is a reinterpretation and no more. It does not meet the programme's bar.

## Setting

On each run the two keepers hold $\sum_i\sqrt{q_i}\,z_i\,e^{i\varphi_i}|i\rangle_A|i\rangle_B$ with all $q_i>0$. The label $i$ is an energy level (Alice's and Bob's may differ). $z_i$ is the influence, $|z_i|=1$. With no influence, $z_i=1$. The phase is
$$\varphi_i=\big(E^A_i\varepsilon_A+E^B_i\varepsilon_B\big)/\hbar ,$$
where $\varepsilon_A,\varepsilon_B$ are the errors of the two keepers' clocks relative to the event. For a shared excitation ($|01\rangle\pm|10\rangle$) only $\varepsilon_A-\varepsilon_B$ matters. For equal excitations ($|00\rangle\pm|11\rangle$) both clocks must also know when the event happened. A third holder just adds another term. $G$ is the best gap between "influence on" and "influence off" that messages can reach.

**Messages do as well as a joint test (PROVED).** Bob reads his system in the Fourier basis and sends the result $k$. Alice removes the phase $e^{2\pi ik i/M}$. She then holds, alone, the same matrix the pair held, for every state supported on matching labels. So $G$ is exactly the trace distance after averaging over the unknown phase. With no shared phase at all, $G=0$ for every $z$ (KNOWN: [Verstraete and Cirac](https://arxiv.org/abs/quant-ph/0302039), Proposition 2).

## 1. How good a clock, and how long does it last?

**One run, Gaussian clock error of rms $\sigma$, equal level spacing $\Delta E$, $s=\Delta E\,\sigma/\hbar$ (PROVED).** Here $\sigma$ is the spread of whichever combination of $\varepsilon$ enters above.

* Two equal alternatives: $G=e^{-s^2/2}$ exactly.
* Any $M$ and any $z$: $G\le2\sum_{k\ge1}e^{-s^2k^2/2}$. So an error of a few $\hbar/\Delta E$ locks *every* influence, whatever $M$ is.
* Any sign pattern with flat weights: $G\ge1-s^2(M^2-1)/6$. So an error well below $\hbar/(M\Delta E)$ unlocks every pattern.

*Proof.* The matrix element between levels $k$ apart is multiplied by $e^{-s^2k^2/2}$. The two diagonals at distance $k$ have trace norm at most 1 each, and $|1-z_iz_j^*|\le2$, which gives the upper bound. For the lower bound, test for the uninfluenced state. Its fidelity is $\sum q_iq_je^{-s^2(i-j)^2/2}\ge1-s^2{\rm Var}(i)$, and the influenced state fails by the same amount. ∎

Between the two limits it depends on the pattern (NUMERICAL):

| $s$ | 0.01 | 0.1 | 0.3 | 1 | 2 | 3 |
|---|---|---|---|---|---|---|
| $M=2$ | 1.000 | 0.995 | 0.956 | 0.607 | 0.135 | 0.011 |
| $M=64$, alternating signs | 1.000 | 0.999 | 0.998 | 0.761 | 0.171 | 0.014 |
| $M=64$, first half +, second half − | 0.952 | 0.248 | 0.082 | 0.020 | 0.004 | 0.000 |

"$M\Delta E\,\delta t/\hbar<1$" is therefore needed for slow patterns and not for fast ones.

**Clock table.** $\tau^*=\hbar/\Delta E=1/2\pi\nu$. The other columns give the time for two such clocks, once synchronised, to differ by $\tau^*$ rms. That is one radian, $G=0.61$. At three times $\tau^*$ the gap is 0.01.

| Record | $\nu$ | $\tau^*$ | Free quartz (TCXO) | Caesium beam | Hydrogen maser, rate removed | Best cavity laser, rate removed | Strontium lattice clock | Height unknown by 1 m (see below) |
|---|---|---|---|---|---|---|---|---|
| Optical level, Sr | 429 THz | 0.37 fs | 0.3 ns | about 4 µs* | about 2 ms* | 5 s | 30 s | 3 s |
| Photon number, 1550 nm | 193 THz | 0.82 fs | 0.6 ns | about 8 µs* | about 4 ms* | 12 s | 2 min | 8 s |
| Cs hyperfine | 9.19 GHz | 17 ps | 12 µs | 3 s | 2 h | 3 days | 170 days | 1.8 days |
| Rb-87 hyperfine | 6.83 GHz | 23 ps | 16 µs | 4 s | 3 h | 4 days | 240 days | 2.5 days |
| Silicon phonon | 5.1 GHz | 31 ps | 22 µs | 6 s | 4 h | 5 days | 320 days | 3 days |
| Eu:YSO nuclear spin | 46.2 MHz | 3.4 ns | 2 ms | 1.3 h | 19 days | 1.5 yr | 95 yr | 1 yr |
| Proton spin at 1 T | 42.6 MHz | 3.7 ns | 3 ms | 1.4 h | 20 days | 1.7 yr | 100 yr | 1 yr |
| Sr⁺ Zeeman pair | 14 MHz | 11 ns | 8 ms | 4 h | 62 days | 5 yr | 310 yr | 3 yr |

\* Shorter than any averaging time on the data sheet, so only a guide. The microwave outputs jitter by far more than an optical period, so these clocks can't hold an optical phase at all.

*Inputs.* TCXO: rate $10^{-6}$, stability $10^{-9}$ ([NIST 1498](https://tf.nist.gov/general/pdf/1498.pdf), Table 17.5; upper-end values). With its rate removed the TCXO entries grow a thousandfold. Caesium: accuracy $5\times10^{-13}$ and the stability table for the high-performance tube ([5071A](https://ilrs.gsfc.nasa.gov/docs/timing/HP5071A.pdf)). Maser: $1.5\times10^{-13}$ at 1 s to $1.5\times10^{-15}$ at $10^4$ s ([MHM-2020](https://milexia.com/products/wp-content/uploads/sites/7/2022/11/00003090A.pdf)). Laser: flicker $5\times10^{-17}$ ([Matei and others](https://arxiv.org/abs/1702.04669)). Lattice: $4.8\times10^{-17}/\sqrt T$ ([1902.02741](https://arxiv.org/abs/1902.02741)) and systematic $8.1\times10^{-19}$ ([2403.10664](https://arxiv.org/abs/2403.10664)). Entries beyond a few days extrapolate the noise laws. Frequencies: Sr and Rb from the [CCTF 2017 list](https://www.bipm.org/en/committees/cc/cctf/21-2017/resolution-2), caesium by definition, phonon from [1710.11147](https://arxiv.org/abs/1710.11147), europium from [2109.06669](https://arxiv.org/abs/2109.06669), proton from CODATA, strontium ion from [2111.10336](https://arxiv.org/abs/2111.10336). *Independent check on the laser column:* the formula gives 12 s at 194 THz, and the paper measured usable phase coherence of 11 to 55 s.

**Two corrections to the simple picture.**

* **Height differences don't re-lock a stored record (PROVED).** A memory and the clock beside it run slow or fast together. Alice's excited level turns by $\omega\tau_A$ and so does her clock, so in her own clock's frame the record stands still. The height column applies only between the last synchronisation and the event, or if a clock is fed from elsewhere. FALSE as first guessed: "an unknown height re-locks stored records".
* **A keeper can remove most drift alone.** The rate error of a clock against the memory next to it can be measured locally. A spare atom of the same kind, set going at synchronisation, keeps the phase as long as the memory itself does. Only the *starting* phase needs another laboratory.

### Is the phase fresh on every run, or fixed?

Both happen. What decides it is the time between runs against the time to drift one radian.

* **Fixed.** Oxford's ion pairs arrive every 8 ms on average. Two free-running lasers as good as the best would hold phase for about 5 s, or 600 pairs. Microwave and nuclear-spin records stay fixed for far longer with ordinary clocks.
* **Fresh.** When one photon heralds the pair, the fibre's optical phase is written into the state. An unlocked fibre pair drifted at 2.4 rad/ms at 100 km in [Lucamarini and others](https://arxiv.org/abs/1811.06826), one radian in 0.4 ms. In 36.5 km of installed fibre the phase moved 0.1 rad in 122 µs ([Minář and others](https://arxiv.org/abs/0712.0740)). The [Delft to The Hague link](https://arxiv.org/abs/2404.03723) succeeds 0.48 times a second. Without its phase locks every success would carry a new phase.

A fresh phase is not a deep secret either. A pilot beam can log it, and the log can be used later. [Li and others](https://arxiv.org/abs/2212.04311) "reconcile the phase reference via data post-processing" in twin-field key distribution over 504 km. That is unlocking by messages after the event, with a classical log as the reference.

### Which influences stay hidden over repeated runs?

**Fresh phase, uniform and independent on each run: all of them, for every $n$ (PROVED).** Every run is dephased separately.

**Fixed phase, setting the same on all $n$ runs.** Let $T$ be the closed group of phase vectors $(e^{i\varphi_i})$ the unknown clocks can produce, spread uniformly. Let $\Lambda$ be the whole-number relations it respects:
$$\Lambda=\Big\{m\in\mathbb Z^M:\ \sum_im_i=0,\ \prod_it_i^{m_i}=1\ \text{for all }t\in T\Big\}.$$
For clock errors these are the $m$ with $\sum m_i=0$, $\sum_im_iE^A_i=0$ and $\sum_im_iE^B_i=0$.

> **Theorem (PROVED).** (i) $z$ is hidden for every $n$ exactly when $z_i=e^{i\theta}t_i$ with $t\in T$, that is, when it is itself a possible clock error. (ii) Otherwise it first shows at $n=\min\{\sum_im_i^+\,:\,m\in\Lambda,\ \prod_iz_i^{m_i}\ne1\}$, where $m^+$ is the positive part, and $G\to1$ as $n$ grows. (iii) For every $n$, $G_n=\sum_\lambda\sqrt{P_\lambda^2-|O_\lambda|^2}$. Here $\lambda$ runs over classes of label strings that share a phase, $P_\lambda$ is the class's probability and $O_\lambda$ is the sum of (probability × $\prod z$) in it.

*Proof.* Averaging over $T$ removes coherence between strings with different phases and keeps it inside each class. In class $\lambda$ the two settings give pure states of weight $P_\lambda$ and overlap $O_\lambda$. That gives (iii). Messages reach it by the Fourier step above. $G_n=0$ needs $|O_\lambda|=P_\lambda$, so $\prod z$ is constant on each class. Two strings are in one class exactly when their counts differ by some $m\in\Lambda$, and $m$ occurs among strings of length $n$ exactly when $\sum m^+\le n$. So $z$ is hidden for all $n$ exactly when $\prod z_i^{m_i}=1$ on $\Lambda$. $\Lambda$ is the set of characters that are trivial on the closed group $U(1)\cdot T$, and a closed subgroup of a torus is fixed by those characters, which gives (i). For the limit: when $z$ is outside that group, the two compact families of states, over all clock errors, don't meet. Measuring the runs one at a time locally therefore separates them with error going to zero. ∎

**What this says in practice.**

* **Equal spacing** (charge, photon number, phonon number, a spin in a field). Only linear phases $z_i=e^{i(\alpha+\beta i)}$ hide. Among signs that leaves "no influence" and strict alternation. **Every other sign pattern shows at two runs** (PROVED: otherwise $z_{i-1}z_{i+1}=z_i^2=1$ for all $i$). Checked over all patterns for $M\le8$.
* **Uneven but commensurate levels** (whole-number multiples of a unit, no common factor in the gaps). The only hidden signs are "all the same" and "sign = parity of the level number" (PROVED: $e^{2i\theta(E_i-E_j)}=1$ for all pairs forces $\theta=0$ or $\pi$). The number of runs needed can grow: 3 for levels 0, 1, 3 and 4 for levels 0, 1, 4.
* **Irregular levels with no whole-number relations.** Then $\Lambda=0$ and *every* influence is hidden for ever, if the clock error is spread without limit. With a real spread $\sigma$, a relation that misses by $\Omega$ counts as exact when $\Omega\sigma\ll1$ and as absent when $\Omega\sigma\gg1$. For levels $0,1,2+a$, clock error $5\hbar/\Delta E$ and signs $(+,+,-)$, two runs give 0.314, 0.305, 0.191 and 0.014 at $a=0$, 0.05, 0.2 and 0.5.
* **Two alternatives are always "linear".** With $M=2$ nothing is ever learned from repetition alone.

| Equal spacing, runs $n$ | 1 | 2 | 3 | 4 | 8 | 16 | 32 |
|---|---|---|---|---|---|---|---|
| $M=4$, alternating | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| $M=4$, halves | 0 | 0.354 | 0.700 | 0.843 | 0.984 | 1.000 | 1.000 |
| $M=64$, halves | 0 | 0.552 | 0.807 | 0.909 | 0.994 | 1.000 | 1.000 |
| $M=64$, one sign flipped | 0 | 0.285 | 0.396 | 0.462 | 0.626 | 0.796 | 0.931 |

The $M=4$ halves row agrees with SEARCH-CLOCKS (0.35, 0.70, 0.84).

**But if the setting changes between runs, nothing is safe (PROVED).** Take two runs with the same unknown phase, the influence on for the first and off for both in the comparison case. Alice's strings $(i,j)$ and $(j,i)$ carry the same clock phase for *any* levels, and their relative sign is $z_i/z_j$. So $G\ge2p(1-p)$ where $p$ is the weight of the minus signs. **That is one half for any balanced sign, regular levels or not.** With $n$ unread earlier runs known to be uninfluenced, $M=2$ gives $G=0.5,\,0.71,\,0.89,\,0.95,\,0.99$ for $n=1,2,5,10,50$ (exact sum in the script). If the phase wanders between the two runs, the $M=2$ gap falls to $\frac12e^{-\Delta E^2\,{\rm Var}(\varepsilon_1-\varepsilon_2)/2\hbar^2}$.

This narrows a remark in SEARCH-CLOCKS. Verstraete and Cirac's bit survives "multiple copies of the same hiding state". It does not survive copies in which the bit is sometimes different. **What stays hidden is only the absolute setting of an influence that never changes.** That is a convention, like where to put zero on a clock. The two-copy step itself is KNOWN: the [Bartlett, Rudolph and Spekkens review](https://arxiv.org/abs/quant-ph/0610030), Section III.C.2, uses it to extract entanglement without a phase reference and credits Wiseman (2003).

## 2. Charge

**There is no true lock.** KNOWN.

* A charge label is a whole number, so the equal-spacing case above applies. The hidden influences are linear in charge, the same as an unknown phase of the reference.
* [Kitaev, Mayers and Preskill](https://arxiv.org/abs/quant-ph/0310088), Section VI: if Alice and Bob "share access to a common phase reference state, their activities will be unrestricted". Theorem 1 shows that parties who can pass such states among themselves can simulate whatever the charge rule forbids. The only cost is the small error from a finite reference.
* Making that reference takes a quantum channel or an earlier meeting. Counted charges sent one at a time carry no phase. A superconducting link or two halves of one condensate do.
* The reference must also be kept. A superconducting phase turns at $2eV/\hbar$, so one unknown nanovolt gives about 3 million radians a second (Josephson constant, CODATA). A shared superconductor has to stay joined, or have its voltage logged.
* Odd against even fermion number is a stricter case, since no condensate of pairs can serve as its reference. Shared fermions can: SEARCH-CLOCKS records Lugli and others' result that one maximally entangled ancilla is enough.
* A charge difference *between laboratories* shows in the electric field outside. That is a copy of the record in the surroundings, which hides the sign for the usual reason and for good.

So a missing reference limits what a pair of laboratories has. It is not a limit on what physics allows.

## 3. Does checking the shared past supply the clock?

This was the project's first question, so the answer is split by what is checked.

| What the keepers check | Does it unlock? |
|---|---|
| Both labels agree | **No** (PROVED). Every such check commutes with the clock phases, so its results are the same for all phases. Reading the labels in order to compare them also removes the coherence on that run |
| Each record is durable: read it now and later | **No** (PROVED), for the same reason |
| "Same event", by each timing an accompanying signal against its own clock | **Only if the timing is finer than $\hbar/\Delta E$.** Then the difference of the two time stamps, less the travel times, is the missing clock offset |
| Earlier shared events, already read | **No** (PROVED). Read labels carry no phase |
| Earlier shared events with a known setting, *unread* or read in a superposition basis | **Yes.** They are the reference, up to whole periods |

The third row gives a clear dividing line. [GPS common view](https://tf.nist.gov/time/commonviewgps.htm) is typically good to 1 to 10 ns. Taken as an rms error, 1 ns leaves gaps of 0.96 for the europium and proton spins and 0.996 for the 14 MHz pair. The same check leaves hyperfine, phonon and optical records fully locked. A 50 ps link of the Delft kind reaches only 0.10 to 0.28 for rubidium and phonon records. An optical two-way link holds [below 1 fs](https://arxiv.org/abs/1509.07888) over 4 km, which opens every microwave record and still leaves strontium's optical one at 0.03. So for optical records an ordinary check that "these are the same event" doesn't help.

**So a checkable shared past does not by itself unlock causal agreement.** Agreement and durability can be perfect and carry nothing about the phase. What unlocks is a shared past whose *phase* was kept.

**Reading an energy needs no shared clock (checked), and the stated requirement was wrong.** "A local clock good to $\hbar/\Delta E$ over the reading time" is FALSE as a general rule. A reading that commutes with the energy depends on no starting phase. It can be done with fixed fields or a fixed grating. If a probe of frequency $\nu_p$ is used, only its *rate* matters, to about $\Delta E/h\nu_p$. [Aharonov, Massar and Popescu](https://arxiv.org/abs/quant-ph/0110004) separate the two cases: with a known Hamiltonian the energy can in principle be measured precisely in "an arbitrarily short time", and with an unknown one it takes $\Delta t\,\Delta E\gtrsim1$.

## 4. The statement

> **Proposition (PROVED, from KNOWN parts).** An event leaves $\frac1{\sqrt2}(|01\rangle\pm|10\rangle)$ in two memories whose levels are $\Delta E$ apart. The sign is the influence. Assume:
> 1. the keepers hold the whole state, with no copy of the label anywhere else;
> 2. their relative clock error is Gaussian with rms $\sigma$, and nothing else they hold is correlated with it;
> 3. they share no entanglement and send only messages;
> 4. they hold one run. With more runs sharing one clock error, the setting never changing and $\sigma\gg\tau^*$, the gap is still zero. If the setting can change, Section 1 applies and it isn't.
>
> Then each keeper can read their record with no error, the readings always match (one up, one down), and they last as long as the levels do. The best gap by any exchange of messages is
> $$G=e^{-(\sigma/\tau^*)^2/2},\qquad \tau^*=\hbar/\Delta E .$$
> It is 0.995 at $\sigma=\tau^*/10$, 0.61 at $\tau^*$ and 0.011 at $3\tau^*$.

**Three limits on the wording.**

* "Until they share a clock" is too strong. Shared entanglement, a quantum channel or unread earlier runs with a known setting also do it.
* Readable *or* testable, not both on one run. The full test leaves each label random. The clock buys the choice.
* Assumption 1 does the most work. An ordinary durable record has copies in its surroundings, and then no clock helps ([MEDIUM](MEDIUM.md), Section 4). These are quantum memories, not notes in a logbook.

**A real case.** [Nichol and others](https://arxiv.org/abs/2111.10336) entangled two strontium ions 2 m apart. The pair is first stored in levels 14 MHz apart. A laser pulse on each ion then moves it to an optical transition at 445 THz.

| Same pair, same event | $\tau^*$ | What unlocks it |
|---|---|---|
| Before the pulse, 14 MHz | 11 ns | a cable, or GPS at 1 ns |
| After the pulse, 445 THz | 0.36 fs | one laser shared by both ions, which is what they used |

The labels read equally well in both rows. The clock needed differs by a factor of 30 million. Their pair fidelity of 0.960 would allow a gap of about 0.92. With two independent lasers the $M=2$ gap would be zero on one pair. Good lasers would hold a fixed phase for seconds, though, so a few runs with a known setting would restore it. That is an ordinary phase scan. There is also a way back: a keeper whose own laser has kept its phase since the pulse can undo the pulse, and return to needing only 11 ns.

**What is already textbook.**

* [Cabrillo and others](https://arxiv.org/abs/quant-ph/9810013) and [DLCZ](https://arxiv.org/abs/quant-ph/0105105): the pair made by one detected photon carries the optical path phase.
* [Humphreys and others](https://arxiv.org/abs/1712.07567): the optical phase difference between the two nodes "must be known".
* [Stolk and others](https://arxiv.org/abs/2404.03723): "this phase must be known in order for the generated entangled states to be useful". They run five phase locks for it. [Twin-field key distribution](https://arxiv.org/abs/1811.06826) faces the same problem.
* [Preskill (2000)](https://arxiv.org/abs/quant-ph/0010098), Section IX, on atomic clocks: to measure in the superposition basis Alice and Bob "need to establish a 'phase lock'". That is the proposition in one line. [Jozsa and others](https://arxiv.org/abs/quant-ph/0004105) noted that locking the phase only up to whole periods is enough for some uses.
* Schemes that use two photons, or that store both alternatives at the same energy, exist to avoid the optical phase. [Gao and others](https://arxiv.org/abs/0903.1977) say so in their title.

**Would anything here surprise an experimenter?** No. The nearest thing to a useful remark is the split in Section 3: matching energy records certify nothing about the phase, and time stamps help only below $\hbar/\Delta E$. An experimenter would call both obvious. The run-counting theorem is a short exercise with known tools, and seven quick arXiv title and abstract queries found no statement of it. That is not a proper search, so nothing here is claimed as new.

## What this means for the line

* **The real-lock reading of line 1b fails.** Energy records do let keepers read their past while hiding a phase, so the correction to round one's scope stands. But for a setting that never changes, the hidden part is the same as a clock error, and for one that does change it leaks as soon as the phase lasts two runs.
* The trade-off between gap, record error and reference size (SEARCH-CLOCKS, item d1) is still a proper question about resources. It shouldn't be motivated as a natural protection of the past.
* **What would bring us back:** a setting where the phase is fresh on every run *and* no log, pilot, quantum channel or common origin could exist even in principle.

**Nothing new to observe.** The formulas predict ordinary quantum mechanics. Seeing them fail would mean the clock-error model was wrong.

## Kept failures

| Idea | Outcome |
|---|---|
| Lack of a clock hides an influence across repeated runs | FALSE if the setting ever changes while the phase holds. TRUE only for influences equal to a clock error |
| $M\Delta E\,\delta t/\hbar<1$ is needed for every influence | FALSE. Alternating signs need only $\Delta E\,\delta t/\hbar<1$ |
| Unknown height differences re-lock stored records | FALSE when each clock sits beside its memory |
| Reading an energy needs a clock good to $\hbar/\Delta E$ | FALSE in general. It needs a rate at most |
| Verifying that two records agree supplies the reference | FALSE, unless the check times the event to better than $\hbar/\Delta E$ |
| Charge gives a stronger lock than energy | FALSE. It is a missing resource in both cases |

## Left open

* With runs where the setting switches at random and the phase wanders slowly, what is the least record error for a given gap? The two-run protocol here spends both records. This feeds item d1 only.
