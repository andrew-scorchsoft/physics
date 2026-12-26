# T05-101: could being watched by gravity be what slows time?

**Not in the simple way the idea needs, but our proposed proof was too strong and is false.** Being watched can slow a clock. For the simplest clock it also scrambles it, so badly that real clocks rule it out. A clock with a spare energy level, or a hidden "stop" state, escapes. Then watching can slow it as smoothly as you like, but the slowing has to be put in by hand. Nothing here explains why gravity would choose the amount Einstein predicts.

**Status of the registry claim: FALSE.** What replaces it is PROVED below. An AI did this work, and no second agent or outside specialist has checked it yet.

## The question

Andrew Lee Ward asked whether gravity might partly observe particles, and whether that stop-start could be why time runs slower near mass. Like a video you keep pausing, it would take longer to play.

Part of this is well known. Looking at a quantum system often enough does hold it back, which is called the quantum Zeno effect. The idea in our list went further: slow a clock by a small fraction e with looking alone, and you must scramble it at a rate of at least about w sqrt(2e), where w is its frequency, however many levels it has.

"Looking alone" means nothing is done with the result. Exactly: the process is memoryless with fixed rates, and its jump operators are Hermitian.

## What we found

| Clock and kind of watching | Least scrambling for a slowdown e | Status |
| --- | --- | --- |
| Two levels, steady watching | w sqrt(e(2-e)), and this can be reached | PROVED |
| Any number of levels d, averaged over every transition | About sqrt(2/d) times that for large d | PROVED |
| Three or more levels, looking at the transitions you care about | **None. It can be made as small as you like** | PROVED |
| Any clock with a hidden slow or stopped setting that flips fast | None, and every clock slows by the same fraction | PROVED (the effect is KNOWN) |
| Two levels, looks timed to match the clock's own beat | About ew, far below w sqrt(2e) | PROVED |
| Watching the clock's energy | There's no slowdown at all | KNOWN |
| Time that moves forward in random jumps | About w sqrt(1.5e), and faster clocks slow by a bigger fraction | PROVED |
| A swinging oscillator, watched through position or momentum | There's no slowdown at all | PROVED |

[PROOF.md](PROOF.md) has exact statements and proofs.

### Why the claim fails

Take a clock with three evenly spaced levels. Keep asking one question: "are you in this one state?", where the state is mostly the middle level with a little of the other two mixed in. The middle level gets wrecked. The outer two survive, and the beat between them slows. Ask faster and the beat gets cleaner.

In our example the clock runs 1% slow and scrambles at 0.000004 (in units where the levels are 1 apart). The claim said at least 0.28.

This works for any clock with three or more different levels and any small enough slowdown. All the surviving transitions slow by exactly the same fraction as the looking speeds up.

### What survives

The scrambling hasn't gone away. It has been dumped on the sacrificed level. Add up every transition and there's an exact budget: slowing the whole clock costs total scrambling, and looking alone can never speed the clock up on average.

## Real clocks

Strontium clocks tick at 429.228 THz. At Tokyo Skytree, two of them 450 m apart in height differed by 21.18 Hz, a fraction of 4.9e-14 ([2502.06104](https://arxiv.org/abs/2502.06104)).

| Slowdown | Two-level limit: scrambled within | Timed looks: scrambled within |
| --- | ---: | ---: |
| 1 mm of height, 1.09e-19 | 0.8 microseconds | about an hour |
| Skytree, 4.9e-14 | 1.2 nanoseconds | 7.5 milliseconds |
| Earth's surface compared with far away, 7.0e-10 | 10 picoseconds | 0.5 microseconds |

The Skytree clocks showed clear fringes after running freely for 20 milliseconds. Another strontium clock kept its rhythm for 118 seconds ([2505.06444](https://arxiv.org/abs/2505.06444)). If watching is what slows clocks, the lower Skytree clock is slowed by at least the measured difference. So steady watching of an isolated two-level clock is wrong by a factor of about 100 billion.

The escapes aren't ruled out by these numbers. To match 118 seconds, they'd need to be fast:

- **Sacrificed level:** at least about 4e19 looks a second for Skytree, and 6e23 for Earth's full slowdown.
- **Complete stops and starts:** about the same rates.
- **A hidden setting that runs only slightly slow (twice the average slowdown):** about a million flips a second for Skytree, and 2e14 for Earth's full slowdown.

## What it means for the original question

- The video picture can be made exact. If a clock really stops for a tiny fraction of the time, and the stops are fast enough, it just runs slow and stays in rhythm.
- But it's the *stops* that slow it, not the looking. Someone still has to say why there's a stopped state, why it stops every kind of clock equally, and why the stopped fraction matches Einstein's formula. Those are the things we wanted explained.
- The sacrificed-level trick needs a different, finely tuned question for every kind of atom. Gravity slows them all alike.
- Gravity responds to energy, and watching a clock's energy doesn't slow it at all.
- Published models where gravity comes from measurement get their pull from **feedback**: the result is used to push things. In [Khosla and Altamirano's](https://arxiv.org/abs/1611.09919) model the average slowdown is present from the start and the measuring adds only noise. That kind of theory is still alive, and its noise is far too small for today's clocks to see.

So the idea isn't dead. The version where looking alone does the work, on an ordinary clock, is.

## Closest earlier work

Searched on 26 December 2026 under: Zeno effect and time dilation, gravity as measurement and clocks, frequency shift against decoherence rate, relaxation-rate limits for Lindblad generators, trace and eigenvalue identities, Zeno subspaces, pinching and interlacing, motional averaging, metric fluctuations, random time steps. Four papers in this list came from another agent's scoring note, not our own search: 1109.0954, 2108.08316, 1811.11562 and quant-ph/9902029.

- **Zeno effect.** Itano and others, Phys. Rev. A 41, 2295 (1990). We reproduce the calculated column of their Table I.
- **Slow motion inside a watched subspace.** Facchi and Pascazio, [quant-ph/0201115](https://arxiv.org/abs/quant-ph/0201115), stress that the Zeno effect "does not necessarily freeze everything". Zanardi and Campos Venuti, [1404.4673](https://arxiv.org/abs/1404.4673), show that strong noise leaves a projected Hamiltonian with small leakage. Our counterexample is their mechanism. The recipe for giving every surviving transition the same slowdown is an old matrix fact applied to clocks. We haven't seen it stated for clocks.
- **Hidden switch.** This is motional averaging, measured in a superconducting circuit by Li and others, [1205.0675](https://arxiv.org/abs/1205.0675).
- **Limits on relaxation rates.** Kimura and others, [2011.10346](https://arxiv.org/abs/2011.10346), and Muratore-Ginanneschi and others, [2409.00436](https://arxiv.org/abs/2409.00436). These limit the rates, not the frequencies.
- **Frequency shifts from noise.** Oi and Schirmer, [1109.0954](https://arxiv.org/abs/1109.0954), relate shifts and scrambling when only the energy is disturbed. That case can't slow a whole clock evenly. Hayden and Sorce, [2108.08316](https://arxiv.org/abs/2108.08316), give the convention we use for separating energy from noise.
- **Time in random steps.** Milburn, [gr-qc/0308021](https://arxiv.org/abs/gr-qc/0308021), extending his 1991 model, and Bonifacio, [quant-ph/9902029](https://arxiv.org/abs/quant-ph/9902029). These are the closest published pictures of stop-start time. We found nothing in the parts we read that uses them to explain gravity's slowing of clocks.
- **Time dilation from slow quantum updates.** Ranjbar, [1811.11562](https://arxiv.org/abs/1811.11562), conjectures that "the relative rate of time evolution depends on the amount of quantum correlations in a system". It's a different mechanism, but the nearest in spirit to Andrew's question.
- **Gravity from measurement and feedback.** Kafri, Taylor and Milburn, [1401.0946](https://arxiv.org/abs/1401.0946). Tilloy and Diosi, [1509.08705](https://arxiv.org/abs/1509.08705), where "Back-action generates the standard Newton pair-potential". Kafri and Taylor, [1311.4558](https://arxiv.org/abs/1311.4558).

We didn't find the two-level limit or the averaged budget written down. Both have short proofs, so they may well be known to specialists. Finding nothing doesn't make them new.

## How to check

`python scripts/verify.py` takes about 10 seconds. It needs numpy and scipy. It reproduces the 1990 Zeno table, tries to break the two-level limit, checks that planted violations are caught, and tests each row of the first table.

## Limits

- The averaged budget needs finitely many levels. Real atoms have infinitely many.
- Theorem B's best constant is proved for Hermitian jumps only. For other traceless jumps we prove a weaker one, and numerical searches suggest the same best constant holds (CONJECTURE).
- We don't know the least scrambling if *every* transition must slow equally and *every* one must stay as sharp as possible.
- Watching with memory isn't covered in general. The hidden switch is one example of it.
- The idea that gravity "looks" is modelled here as a standard quantum measurement. A different theory of measurement could behave differently.

## Files

[PROOF.md](PROOF.md), [DEAD-ENDS.md](DEAD-ENDS.md), [LOG.md](LOG.md), [scripts/verify.py](scripts/verify.py), [scripts/lib.py](scripts/lib.py), [proposals.jsonl](proposals.jsonl)
