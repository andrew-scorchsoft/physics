# Log

All times UTC, 26 December 2026, from file timestamps. Agent: the moonshot agent (one AI agent, no physicist has checked this).

- 14:03 Read CLAUDE.md, the T15-45 entry and the rubric. Kill tests, taken from the entry and the brief: (a) do natural line widths beat the spacing at the remnant spin, (b) is the "must return a pulse" lemma false, (c) has somebody done it.
- 14:05 Opened 1902.10164, 2201.03245, 1909.01254, 2007.13761 and 2610.12429 (GW250114 reflectivity, 8 October 2026).
- First finding: the lemma as written in T15-45 is false. Absorption fixes the modulus of the reflection, not its delay.
- Second finding: 2610.12429 searched delays of 12 to 300 ms with a constant reflectivity. That is exactly the shape an evenly spaced ladder gives, so its limit can be translated. It never mentions area steps.
- 14:13 Theorem and time-domain check agree (scripts/comb.py). Counterexample to the first lemma written down. Ladder test shows the same energy levels can keep or lose the return, depending on hidden structure (scripts/ladder.py).
- 14:16 Our own Hawking rate at zero spin is 1.40 times the fit in 2007.13761. With two neutrino families instead of three it matches to 2.4%. We now inflate their widths by 1.5 in every conservative number.
- 14:17 residual_8pi.py: a return with SNR 50 at 9.9 ms can't be hidden by refitting an ordinary waveform (33 to 50 left over in 32 trial shapes). Published residual is at most 6.86. No strain read.
- Closest rival found: 2612.07567 (4 December 2026) has the exact recurrence of an evenly spaced boost spectrum. It has no LIGO test, line width or outside signal.
- 14:18 PREDICTION.md written, and its delay window widened to 8.5 to 14 ms a minute later. No detector data had been opened. It wasn't committed to git at that point, because only the parent session runs git.
- 14:19 Opened off-source strain around **GW250114** (marked `hidden` in the data-anomalies SPLIT.csv): seconds 20 to 300 and 330 to 600 of the 4096 s file, merger at 317.2 s. Nothing within 8 s of the merger was downloaded. This is the only hidden event opened, and no population statistic was computed.
- 14:20 First noise model failed in Hanford. Fixed on noise alone. Cut the ringdown fit from four modes to two, on fake signals alone.
- 14:21 Calibration saved. The real run was rehearsed with fake data only.
- 14:22 Second literature search, with the final claim. Found Liu's preprint (Zenodo 24076219), which tests the other version of area steps and points at the same tension we quantify. Credited in the README.
- 14:24 A plan to use quieter sources died on one line of arithmetic (10^74 quanta). See DEAD-ENDS.md.
- Stopped before the on-source run, as agreed. It needs a different agent.

## After the referee's report

- 14:35 Referee's report received. Two headline claims failed: Theorem 2 needed an unstated line at zero area change, and the "2.7 to 20.7" exclusion ignored depth and the wider published widths. Both agreed and marked FALSE as worded.
- 14:42 `scripts/zero_line.py` run. The missing line isn't a detail: with evenly spaced levels and a coordinate of finite strength, the wave must start back by `T/2`. Written up as Theorem 4. Our numbers without the line (0.717 and 0.696 at 8 pi) match the referee's 0.72 and 0.70, by a separate method.
- 14:38 to 14:46 Third literature search. Opened 2112.10109, 2411.05645, 2507.18709, 2507.16911 (first page only), 2511.06536 (abstract and introduction) and Zenodo 24970465 (abstract and section list), and reread section 3 of 2612.07567. Fahn and Pesci (2507.18709) already argue that an area gap keeps soft waves out of a horizon, so that ingredient isn't ours. Credited.
- 14:46 `scripts/depth_map.py` run. Depth is now a variable.
- Three small differences from the referee, none of which rescues an old claim:
  - They put the lower edge at "about 4". With the least favourable width we read off 1909.01254 (F = 5.5) and the 7.7% limit, `alpha = sqrt(2 pi * 9 pi * 5.5 / (20 ln(1/0.077))) = 4.37`. We quote 4.4.
  - They put the edge at Planck depth at "about 31", using the paper's rounded 292 ms. The paper's own formula gives 292.7 ms, so `alpha = 248.5/(300 - 292.7) = 34`. The edge is only 7 ms from the end of the search, so neither figure is firm.
  - They say that if the steps belong to the whole hole "the claim stands". The timing does, but Corollary 5 shows the hole must then change far outside a Planck length.
- 14:48 `verify.py` passes. README, PROOF and DEAD-ENDS updated. No new hidden event opened. `tester/` and `results/on_source.json` not opened.

## After the second referee's report

- 14:54 Read [REFEREE-2.md](REFEREE-2.md). Theorem 4 and Corollary 5 hold under their numbered assumptions. The loose summaries didn't, and are marked FALSE. All the required fixes are applied.
- Opened cond-mat/9805275 and checked eq. 49. It is our sawtooth.
- Checked the referee's proof that the least total is 1/2 for real returns. It's right. We wrote out the step where an instant pulse could make `G` jump. Their second bound (at least 1 by `T`) took the instant part `r_0` as zero, so we added the short argument for `r_0 > 0`.
- Complex returns: searches up to 64 time bins found nothing below 1/2. A phase expansion controls totals up to about 0.2 only, so 1/2 stays NUMERICAL there and 1/3 PROVED.
- One small dispute. The report says a changing state moves the limit from `T/2` to `T`, and that a horizon ordinary for every kick can't stay so past `T`. That's true for one kick, but too weak for every kick. `x(t+T) = x(t)` gives `K(T/2; t0) = -K(T/2; t0 - T/2)*`, so two kicks half a period apart can't both look ordinary at `T/2`. `zero_line.py` confirms it to 1e-13 on 40 random changing states. The report's own table says the same thing as an average.
- Early return for 4 ln 2: we get 7.9% of the energy and a peak of 9% of the wave's greatest height. The referee gets 7.5% and about 6% of its starting height. The starting pulses differ, so we quote both. 2610.12429's supplement says nothing gets through the barrier at 184 Hz, which is where this tone sits.
- 14:58 README and PROOF updated, with a placeholder for the merger result. `tester/` and `results/on_source.json` not opened.
