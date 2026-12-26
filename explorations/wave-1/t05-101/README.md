# T05-101: could being watched by gravity be what slows time?

**Watching can slow a clock, but it doesn't explain why gravity does.** For the simplest clock, steady watching also scrambles it. The effect is so strong that real clocks rule that version out. We guessed the same limit would hold for every clock, and it doesn't. A clock with spare energy levels, or one that really stops and restarts very fast, can run slow and stay in rhythm, much like a video you keep pausing. But then the slowing has to be put in by hand. Nothing here explains why gravity would slow every clock alike, or by the amount Einstein predicts.

**Status of the registry claim: FALSE.** What replaces it is PROVED below, for idealised clocks. An AI did this work and an AI referee checked it ([REFEREE.md](REFEREE.md)). One proof, Theorem E, was added after that. A second AI referee has now checked its statement and proof, and they hold ([REFEREE-2.md](REFEREE-2.md)). No referee has read the text corrected after each report, or checked the wider searches behind the NUMERICAL row. [PROOF.md](PROOF.md) lists these parts. No human specialist has read any of it.

## The question

Andrew Lee Ward asked whether gravity might partly observe particles, and whether that stop-start could be why time runs slower near mass. Like a video you keep pausing, it would take longer to play.

Part of this is well known. Looking at a quantum system often enough does hold it back, which is called the quantum Zeno effect. The idea in our list went further: slow a clock by a small fraction e with looking alone, and you must scramble it at a rate of at least about w sqrt(2e), where w is its frequency, however many levels it has.

"Looking alone" means nothing is done with the result. Exactly: the process is memoryless, and its jump operators are Hermitian. "Steady" means its rates and its question never change.

## What we found

| Clock and kind of watching | Least scrambling for a slowdown e | Status |
| --- | --- | --- |
| Two levels, steady watching | w sqrt(e(2-e)), and this can be reached | PROVED |
| Any number of levels d, averaged over all the clock's modes | About sqrt(2/d) times that for large d | PROVED |
| Three or more levels, one level sacrificed, looking at the transitions that survive | **None. It can be made as small as you like** | PROVED |
| Three levels, two of them at the same energy, nothing sacrificed | No more than 0.76 of the claimed minimum, for both transitions that tick, when e is small | PROVED |
| Three levels, all transitions of different frequency, nothing sacrificed, weak watching | The claimed minimum may survive: searches never got the worst transition below 1.03 times it | NUMERICAL |
| Any clock with a hidden slow setting that flips fast | None, and every clock slows by the same fraction | PROVED (the effect is KNOWN) |
| Two levels, looks timed to the clock's own beat | About (pi/2) e^2 w at full strength. None if the question also turns with the clock | PROVED |
| Watching the clock's energy | There's no slowdown at all | KNOWN |
| Time that moves forward in random jumps | About w sqrt(1.5e), and faster clocks slow by a bigger fraction | PROVED |
| A swinging oscillator, watched through position or momentum | There's no slowdown at all | PROVED |

A "mode" is one of the clock's natural patterns of change. Most are transitions between two levels. The rest carry how full each level is.

[PROOF.md](PROOF.md) has exact statements and proofs.

### Why the claim fails

Take a clock with three evenly spaced levels. Keep asking one question: "are you in this one state?", where the state is mostly the middle level with a little of the other two mixed in. The middle level gets wrecked. The outer two survive, and the beat between them slows. Ask faster and the beat gets cleaner.

In our example the clock runs 1% slow and scrambles at 0.000004 (in units where the levels are 1 apart). The claim said at least 0.28.

This works for any clock with three or more different levels and any small enough slowdown. All the surviving transitions slow by exactly the same fraction as the looking speeds up.

You could object that wrecking a level is cheating. So here's a clock where nothing is wrecked. Two of its three levels share an energy. One question slows both transitions that tick by exactly the same fraction, and both scramble at about 0.65 to 0.75 of the claimed minimum, for small slowdowns. The registry said in advance what would kill the claim, and this meets it for both transitions that tick. The two levels that share an energy have no beat to slow, so their claimed minimum is zero and can't be beaten. The link between them does scramble, and part of it goes faster than the ticks. The gain is only a constant factor, though.

Groups of atoms escape too. Watch the total spin of N atoms sideways, and their fastest shared beat scrambles at 1/sqrt(2N-1) of the claimed minimum.

### What survives

In the first example the scrambling hasn't gone away. It has been dumped on the sacrificed level. Add up every mode and there's an exact budget: slowing the whole clock costs total scrambling, and steady looking alone can never speed the clock up on average.

## Real clocks

Strontium clocks tick at 429.228 THz. At Tokyo Skytree, two of them 450 m apart in height differed by 21.18 Hz, a fraction of 4.9e-14 ([2502.06104](https://arxiv.org/abs/2502.06104)).

| Slowdown | Steady watching, two-level limit: scrambled within | Full-strength timed looks: scrambled within |
| --- | ---: | ---: |
| 1 mm of height, 1.09e-19 | 0.8 microseconds | longer than the age of the universe |
| Skytree, 4.9e-14 | 1.2 nanoseconds | about 3,000 years |
| Earth's surface compared with far away, 7.0e-10 | 10 picoseconds | about 8 minutes |

If watching is what slows clocks, steady watching of an isolated two-level clock fails badly:

- The Skytree clocks showed clear fringes after running freely for 20 milliseconds. If watching causes the difference between them, the limit is 1.2 nanoseconds. That's wrong by a factor of about 20 million.
- Another strontium clock kept its rhythm for 118 seconds ([2505.06444](https://arxiv.org/abs/2505.06444)). If watching causes all of Earth's slowdown, the limit is 10 picoseconds. That's wrong by a factor of about 10 trillion.

Timed looks are **not** ruled out by these numbers. But a timetable is itself a clock that already runs at the slowed rate, so it only moves the question.

The other escapes aren't ruled out either. To match 118 seconds, they'd need to be fast:

- **Sacrificed level:** at least about 4e19 looks a second for Skytree, and 6e23 for Earth's full slowdown.
- **Complete stops and starts:** about the same rates. A single stopped setting that's rarely visited needs unequal switching, which isn't "looking alone" by our definition. Keeping to that definition takes one stop among more than a billion settings.
- **A hidden setting that runs only slightly slow (twice the average slowdown):** about a million flips a second for Skytree, and 2e14 for Earth's full slowdown.

## What it means for the original question

- The video picture can be made exact. If a clock really stops for a tiny fraction of the time, and the stops are fast enough, it just runs slow and stays in rhythm.
- But it's the *stops* that slow it, not the looking. Someone still has to say why there's a stopped state, why it stops every kind of clock equally, and why the stopped fraction matches Einstein's formula. Those are the things we wanted explained.
- The sacrificed-level trick needs a different, finely tuned question for every kind of atom. Gravity slows them all alike.
- Gravity responds to energy, and watching a clock's energy doesn't slow it at all.
- Published models where gravity comes from measurement get their pull from **feedback**: the result is used to push things. In [Khosla and Altamirano's](https://arxiv.org/abs/1611.09919) model the average slowdown is present from the start and the measuring adds only noise. That kind of theory is still alive, and its noise is far too small for today's clocks to see.

So the idea isn't dead. The version where steady looking does the work on a two-level clock is.

## Closest earlier work

Searched on 26 December 2026 under: Zeno effect and time dilation, gravity as measurement and clocks, frequency shift against decoherence rate, relaxation-rate limits for Lindblad generators, trace and eigenvalue identities, Zeno subspaces, pinching and interlacing, motional averaging, metric fluctuations, random time steps. The referee added bounds linking Lindblad frequencies to rates, measurement-slowed Rabi oscillations and stroboscopic locking. On the same day we searched again for damped Bloch equations, Zeno dragging and trace identities. Four papers in this list came from another agent's scoring note, not our own search: 1109.0954, 2108.08316, 1811.11562 and quant-ph/9902029.

- **Zeno effect.** Itano and others, Phys. Rev. A 41, 2295 (1990). We reproduce the calculated column of their Table I.
- **Slow motion inside a watched subspace.** Facchi and Pascazio, [quant-ph/0201115](https://arxiv.org/abs/quant-ph/0201115), stress that the Zeno effect "does not necessarily freeze everything". Zanardi and Campos Venuti, [1404.4673](https://arxiv.org/abs/1404.4673), show that strong noise leaves a projected Hamiltonian with small leakage. Our counterexample is their mechanism. The recipe for giving every surviving transition the same slowdown is an old matrix fact applied to clocks. We haven't seen it stated for clocks.
- **Watched two-level systems running slow.** This is KNOWN. Goan and Milburn, [cond-mat/0103005](https://arxiv.org/abs/cond-mat/0103005), found in 2001 that "the period of coherent oscillations between the two qubit states increases" with stronger measurement. Walls and others, [2209.10626](https://arxiv.org/abs/2209.10626), see the same and also treat spins 1 and 3/2. Greenfield and others, [2506.12679](https://arxiv.org/abs/2506.12679), equation 28, is the exact case where our two-level limit is reached. In the parts we read, none of them says that no other way of watching does better.
- **Possible spectra of two-level channels.** Wolf and Perez-Garcia, [1005.4545](https://arxiv.org/abs/1005.4545), Theorem 1. It's a relative of our two-level limit, but doesn't mention the natural frequency.
- **Timed and turning looks.** Hacohen-Gourgy and others, [1706.08577](https://arxiv.org/abs/1706.08577), dragged a real qubit with a slowly turning measurement. Layden and others, [1410.3826](https://arxiv.org/abs/1410.3826), show that imperfect looks at a finite rate can freeze a state completely (abstract and a word search only).
- **Hidden switch.** This is motional averaging, measured in a superconducting circuit by Li and others, [1205.0675](https://arxiv.org/abs/1205.0675).
- **Limits on relaxation rates.** Kimura and others, [2011.10346](https://arxiv.org/abs/2011.10346), and Muratore-Ginanneschi and others, [2409.00436](https://arxiv.org/abs/2409.00436). These limit the rates, not the frequencies.
- **Frequency shifts from noise.** Oi and Schirmer, [1109.0954](https://arxiv.org/abs/1109.0954), relate shifts and scrambling when only the energy is disturbed. That case can't slow a whole clock evenly. Hayden and Sorce, [2108.08316](https://arxiv.org/abs/2108.08316), give the convention we use for separating energy from noise.
- **Time in random steps.** Milburn, [gr-qc/0308021](https://arxiv.org/abs/gr-qc/0308021), extending his 1991 model, and Bonifacio, [quant-ph/9902029](https://arxiv.org/abs/quant-ph/9902029). These are the closest published pictures of stop-start time. We found nothing in the parts we read that uses them to explain gravity's slowing of clocks.
- **Time dilation from slow quantum updates.** Ranjbar, [1811.11562](https://arxiv.org/abs/1811.11562), conjectures that "the relative rate of time evolution depends on the amount of quantum correlations in a system". It's a different mechanism, but the nearest in spirit to Andrew's question.
- **Gravity from measurement and feedback.** Kafri, Taylor and Milburn, [1401.0946](https://arxiv.org/abs/1401.0946). Tilloy and Diosi, [1509.08705](https://arxiv.org/abs/1509.08705), where "Back-action generates the standard Newton pair-potential". Kafri and Taylor, [1311.4558](https://arxiv.org/abs/1311.4558).

We found no earlier statement of the two-level limit, the averaged budget or the example with nothing sacrificed. All have short proofs, so specialists may well know them. The likeliest place for the two-level limit is textbooks on nuclear magnetic resonance, which we haven't read. A word search of one full solution of the Bloch equation ([1704.00826](https://arxiv.org/abs/1704.00826)) didn't turn it up. Finding nothing doesn't show that nobody has done it.

## How to check

`python scripts/verify.py` takes about 10 seconds. It needs numpy and scipy. It reproduces the 1990 Zeno table, tries to break the two-level limit, checks that planted violations are caught, and tests every PROVED row of the results table. `python scripts/search_distinct.py` takes about a minute and repeats the search behind the NUMERICAL row. The first referee's own code is in `scripts/referee/` and the second's is in `scripts/referee2/`.

## Limits

- The averaged budget needs finitely many levels. Real atoms have infinitely many.
- Theorem B's best constant is proved for Hermitian jumps only. For other traceless jumps we prove a weaker one, and numerical searches suggest the same best constant holds (CONJECTURE).
- We don't know the least scrambling if *every* transition must slow equally and none may be sacrificed. We have an example where both transitions that tick scramble at no more than about 0.76 of the claimed minimum, but two of its levels share an energy. We also have searches (not proofs) suggesting the minimum survives for small slowdowns when no two transitions share a frequency.
- Watching with memory isn't covered in general. The hidden switch is one example of it.
- The idea that gravity "looks" is modelled here as a standard quantum measurement. A different theory of measurement could behave differently.

## Files

[PROOF.md](PROOF.md), [DEAD-ENDS.md](DEAD-ENDS.md), [LOG.md](LOG.md), [REFEREE.md](REFEREE.md), [REFEREE-2.md](REFEREE-2.md), [scripts/verify.py](scripts/verify.py), [scripts/search_distinct.py](scripts/search_distinct.py), [scripts/lib.py](scripts/lib.py), [proposals.jsonl](proposals.jsonl)
