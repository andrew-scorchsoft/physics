# Log: hidden tax on quantum branches (T11-108)

The agent running this didn't write PLAN.md. Entries are in the order things happened.

## 26 December 2026, before opening any result file

Data commits: `CQCL/random-circuit-sampling` b108bb9555ad01520f6543c10aee4e477f218fa4, `CQCL/quantinuum-hardware-specifications` 59e68bb55bd616694dc8fa37a435e2a68fe1cb6b. Read so far: the paper, Quantinuum's analysis code (read, not run), circuit files and file names. No result values.

**Counted from the circuit files.** Every circuit is full: G = N d / 2 exactly. Measurement is q[i] to c[i]. The `N56_d12` folders under `N56_depths` and `N_scan_depth12` are byte-for-byte the same, for results and circuits, so they're counted once. The two `N40_d12_MB` sets differ. That leaves 20 mirror settings, 50 circuits each. The paper (section IV) says 20 shots per circuit, and 100 at depth 24.

**Problem 1 with the plan: ordinary faults don't give e1 = 0 on this machine.** Table A1 of the paper gives a memory error per qubit per layer that rises from 1.5(4)e-4 at N=16 to 4.0(4)e-4 at N=56, because moving more ions takes longer. In the plan's own units that's an ordinary e1 of roughly 0.0003 to 0.0005, about the size of the planted signal. So the plan's test 1 can't tell a tax from waiting time. Its stated check for "longer waits" comes only after a hit.

- Change: we report test 1 as written (**1A**), and also **1B**: -ln F = a N + G (3 m(N) + e0 + e1 (N-40)/16). Here m(N) is the memory error we fit ourselves from the Transport_1QRB files at each N, with its error carried as a nuisance. The 3 is 2 qubits times 3/2, for average to process infidelity (paper, eq. 10). 1B is the test that bears on a tax.
- **1C** is 1B with a separate e0 for the N=40 verification set, which was run later than the rest (paper, section IV). Without it, calendar drift and N are mixed up, since nearly all of the N=40 depth information comes from the later set.

**Problem 2: the "nearest" component set was not taken in the experiment.** The 2024_05_20 H2-1 set follows upgrades that the paper says came after its data (two-qubit error 1.28(8)e-3 after, 1.57(5)e-3 during). The sampling repo has two-qubit benchmarks from 1 to 9 May, run in among the circuits. Change: test 2 uses those as the main version, and we report the 2024_05_20 version too.

**Test 2 fixed in advance.** 2A: slope of -ln F against G at fixed N=56 (and N=40), minus -ln(1 - eps(N)), eps = (5/4) e2Q + 3 m(N). This needs no readout number. 2B: all settings, one constant excess x per gate, with readout error and the paper's effective depth shift of 1.12 layers put in.

**Problem 3: faults in the first and last layers often do no harm** (paper, appendix A2). At fixed depth shift this removes about 0.56 N eps from -ln F. It goes into `a`, so `a` isn't the readout error alone. It can also make `a` depend on N by a few per cent.

**Limits.** "95% upper limit" means one-sided: estimate + 1.645 standard errors. If the estimate is below zero we also give the safer max(0, estimate) + 1.645 se.

**Test 3 bias, noted in advance.** If the error rate varies between circuits or shots, averaging gives a negative G-squared term: -(spread squared)/2. With the 20% spread the paper calls plausible, that's about -2e-7 per gate squared. It hides a positive term of that size.

**Planted-signal check: passed** (`plant.py`, output in `planted_signal_output.txt`; 2,000 fake experiments per case, still no results opened). A planted e1 of 0.0005 is recovered without bias and passes 3 standard errors in at least 99.5% of runs, in the fit and the bootstrap, for 1A and 1B. Expected standard error: 0.00005 for 1A, 0.00008 for 1B.

**Correction to Problem 1.** I guessed that ordinary memory growth would look like e1 of 0.0003 to 0.0005. The simulation says 0.00007, because the fit leans on N=40 to 56, where memory error is flat. So the plan's flaw is real but small: it lifts the false-alarm rate of 1A from 0.1% to about 5%. 1B removes it.

**New warning from the check.** With a 20% circuit-to-circuit spread in error rate, e1 comes out about 0.00004 too low if a tax is present (0.00002 without one), and the 1B limit covers the truth 86 to 91% of the time, not 95%. The bootstrap sees the extra scatter but not this bias.

## Results opened (after the check above)

**Parsing check: passed.** Shots are 20 per circuit and 100 at depth 24, as stated. The mirror return fractions match the green points in Quantinuum's own vector copy of Figure 9(a): 0.489 at 56 qubits, depth 8, and 0.172 at depth 20 (bar midpoints read from `N56_dscan_Dec_9.pdf`: 0.489 and 0.172). Reversing the bit order gives zero correct shots in all 20 settings, so the order is right. The paper gives no fidelity as a number in its text that we could find.

## Tests 1 to 3 (`analyse.py`, output in `analyse_output.txt`)

Our fits reproduce the paper's parts: two-qubit error 1.57(5)e-3, later set 1.28(8)e-3, and all seven memory errors in Table A1.

- **1A, the plan's version:** e1 = 0.0000009 +- 0.000048 (bootstrap), 95% limit 0.00008. But the model doesn't fit: chi-squared 56.4 for 17 degrees of freedom, p = 4e-6. The zero is a cancellation. N <= 40 alone gives +0.00045 (4.5 se), and N >= 40 alone gives -0.00022 (3.2 to 3.4 se). Don't quote the 1A limit alone.
- **A trap.** Drop the later N=40 set and 1A gives +0.00016 at 3.2 to 3.4 se, in the fit and the bootstrap. That would have counted as "a hint" under the plan. It's the memory error rising with N: with measured memory taken out, the same data give -0.00005 +- 0.00007.
- **1B:** e1 = -0.00006 +- 0.00007, limit 0.00006, or 0.00012 if we don't take credit for the negative value. Chi-squared 24.3 for 17 (p = 0.11). 1C is the same to within 0.000003.
- **2A at N=56:** measured 0.00315(10) per gate, parts 0.00316(11), excess -0.00001 +- 0.00015. Limit 0.00024 per gate, 0.00012 per qubit per layer.
- **2A at N=40** (later set): excess 0.00036 +- 0.00027, limit 0.0008 per gate. With the 2024_05_20 parts it's 0.0007 +- 0.0003 (2.5 se), but those parts postdate the upgrades, so we'd expect that. At N=56 the 2024_05_20 parts give 0.00003 +- 0.00016.
- **2B:** constant excess -0.00001 +- 0.00008 (limit 0.00014). It needs the paper's simulated depth shift of 1.12 layers: with no shift it's -0.00026 +- 0.00009, so the shift matters more than the statistics. A part growing in proportion to N is below 0.00016 per gate at N=56, or 0.0004 if a constant excess is left free.
- **Test 3:** c2 = 0.7e-6 +- 0.8e-6, limit 2.0e-6. That allows an extra 0.0013 per gate at depth 24. A weak test.

## Second method and dull causes (`second.py`, output in `second_output.txt`)

- Cross-entropy (N <= 40): 1B e1 = 0.00004 +- 0.00033 (linear), 0.00021 +- 0.00026 (likelihood). Excess over the parts 0.00005 +- 0.00016 and 0.00012 +- 0.00016. Agrees with the mirror result, four times less precise on e1, and says nothing about 56 qubits.
- Separate code (per-circuit likelihood, Nelder-Mead) returns the same 1A value to four digits.
- **Memory faults come in bunches.** In the transport runs the all-right fraction falls more slowly than independent qubits would give, by a factor 0.91 +- 0.04. So the parts over-predict, which could hide a tax. Scaling memory by 0.91 moves 2A to 0.00010 +- 0.00014, limit 0.00034.
- **Single-qubit errors are counted twice.** The two-qubit benchmark files hold about 2.2 single-qubit rotations per two-qubit gate, and those errors are in the memory number too. At 2.9e-5 each that's about 0.0001 per gate. Adding both corrections gives a cautious limit of about 0.0004 per gate, or 0.0002 per qubit per layer.
- Circuits differ slightly more than counting noise (chi-squared per degree of freedom 1.13, p = 0.003), like an 11% spread in error rate. By the planted check that biases e1 by about -0.00001. The bootstrap covers the rest.
- These subset fits, the 0.91 factor and the double-counting correction were added after seeing the data.

## Literature, 26 December 2026

Searched the web and the arXiv API for tests of quantum mechanics at high complexity, collapse limits from quantum computers, excess error growing with entanglement or qubit number, and Palmer's qubit limit. Opened:

- **Slagle, arXiv:2108.02201v4.** The idea is already here: run a random circuit then its inverse, and look for fidelity falling faster than exponentially with depth, because quantum mechanics might emerge from something with less computing power. The introduction says the 60-qubit superconducting runs already match their gate errors. It treats extra decay as setting in past a certain depth and size, asks for about 80 to 100 qubits and depth 70 to 90, and gives no limit on extra error per gate. Semantic Scholar lists five citing papers. From their titles, none is an experimental limit; we didn't open them.
- **Kalai, Shoham and Voelkmann, arXiv:2512.10722, section 3 and appendix C.** Uses this same data. It covers fractions of ones and cross-entropy fidelities, and only counts the mirror circuits. It sets no limit on an extra term, and says the samples are too small for several purposes.
- **Palmer, arXiv:2510.02877v3.** Predicts a breakdown at 200 to 400 qubits for current technology, so 56 qubits doesn't test it.
- **Buts, arXiv:2612.39954** (23 December 2026). A proposal for collapse noise in error-corrected memories, not a limit. It argues that collapse and ordinary noise of the same form can't be told apart, which applies to us too.
- **Helios, arXiv:2511.05465, section III.** Finds 98-qubit results consistent with the parts, and calls a rigorous version of that comparison an open problem.

We found no earlier numerical limit on an extra error per gate that grows with qubit number. The search was short.
