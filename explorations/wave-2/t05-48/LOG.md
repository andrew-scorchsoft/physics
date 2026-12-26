# Log for T05-48

## 2026-12-26, about 14:07 to 14:25 UTC: reading and searching

- Read the registry entry, wave 1's T05-01, T05-34 and T05-101 folders and their dead ends. Wave 1 has nothing on mediators with ball state spaces.
- Opened in full or in the relevant sections: 1110.5482, 1111.4060, 1804.05736, 2012.01441, 2301.10261, and Yangcheng Li's Zenodo papers 25387475 and 25473256 (December 2026).
- **1111.4060, end of the discussion, leaves our first lemma open in so many words:** "the existence of interacting dynamics between Euclidean balls of different dimension".
- **1110.5482 conjectures** that quantum theory is the only locally quantum theory with a reversible interaction between any pair of systems.
- **Li, 25387475, Theorem 1B is the nearest neighbour.** A probe that may be a qubit fixes the state space of another system, if one orbit contains every pure product and every score is correlated with the probe. We don't assume either of those.
- Before running anything we had a hand sketch: positivity to second order gives a Jordan algebra of couplings.

## Kill test, written before the scripts were run

- **The claim dies** if a ball with d other than 3 has couplings to both qubits, obeys positivity for every product state and product effect at all times, and lets A influence B.
- **First search:** for each d, look for any qubit-ball coupling that passes the second-order positivity test. Expected from the sketch: none for even d, one type for odd d.
- **Second search:** ask for two couplings with different axes, or a local rotation that moves the axis. Failing means a zero-violation solution for d = 5 or 7.
- **Planted checks:** the search must find the ordinary quantum coupling at d = 3, and must reject a wrong coupling put in by hand.

## 2026-12-26, 14:36 to 14:40 UTC: picked up after an interruption

- The first session stopped after writing PROOF.md and the scripts. It left no README, dead ends or run results. This session ran the scripts and read the proof line by line.
- `verify.py`: all checks pass in about 8 seconds.
- **One step in section 5 was badly worded.** It said W_n and σ_z^A Z anticommute. They don't unless n_z = 0. The step still works, because the three terms of W_n generate every rotation of n. To be fixed in PROOF.md.
- **The blind search is too weak at d = 7.** It returned a smallest violation of 0.18, yet the coupling β_n + iJ is known to give zero there. So its non-zero answers for even d aren't evidence by themselves. A stronger second check is needed.

## 2026-12-26, 14:40 to 14:53 UTC: rest of the search, and a stronger second check

- **More papers opened (abstract, statements of results and scope):**
  - Li, Zenodo 25473036, 25472774, 25473599, 25474251, 25474975, 25475318, 25512372, and 25656982, which appeared today. All assume much more symmetry or many copies, and conclude that whole theories are quantum. None treats an arbitrary mediator between qubits.
  - Han, Zenodo 24749553 (2 December 2026). It hides a qubit inside a non-quantum system and couples it by a CNOT. **This already shows that a non-quantum system can couple reversibly to a qubit.** Our example of a qubit joined to a square is the same trick, so it isn't ours.
  - 2506.21122: mediators that are classical on their own can entangle if local tomography is dropped.
  - 2612.23175, 2611.37379, 2612.32878, 2608.17572: abstracts only, different questions.
- Open Quantum Problems 42 (also listed as F12) is the general form of this question, and is still open.
- **PROOF.md fixed:** the wording of the rotation step, one paragraph added on the shape of the sector, and one citation removed because the log doesn't show that anyone opened it.
- **New `second_check.py`,** which uses the algebra of commutators instead of probabilities. One coupling exists for d = 3, 5, 7 (found from every start), none for d = 2, 4, 6, 8. Two independent couplings exist only for d = 3.
- **A false alarm on the way.** The first version fixed the size of the commutator of the two couplings. At d = 5 it then crept towards 1e-4, which looked like a counterexample. The solutions were huge, nearly parallel couplings (sizes 20 to 70 and still growing). With an orthonormal pair, the smallest rule-breaking is 0.39.
- **Starting `search.py`-style hunts near the known answer** helped at d = 5 (1e-6) but not at d = 7 (0.03), so that code was dropped.
- `search.py` results: d = 2, 1.0; d = 3, 4e-11; d = 4, 0.16; d = 5, 5e-5; d = 6, 0.22; d = 7, 0.18. For two couplings: d = 3, 1e-10; d = 5, 0.39; d = 7, 0.33. The d = 7 value for one coupling should be zero, so this search isn't reliable there, and its d = 6 value is weak evidence.

## 2026-12-26, 14:53 to 14:58 UTC: writing up

- Added Corollary 3 (a ball that can be turned freely must have d = 3). It follows in a few lines from what was there. It also bears on T11-09, the nine-dimensional ball, but only when local tomography holds, and T11-09 asks for more than that.
- Wrote the README, DEAD-ENDS and proposals.
- Status: finite, exactly reversible, locally tomographic case PROVED on paper by one agent. No referee yet. The best target for a referee is Lemma 2, then section 5.

## 2026-12-26, after the referee

An AI referee read the proofs line by line and found no wrong step in the main theorem or the ball theorem. I checked each point before changing anything, and rejected none.

- **The false short version.** "If A and B become entangled, the A-M and M-B couplings don't commute" is FALSE. I reran `referee/checks.py`: with a go-between that starts as a Bell pair, the couplings commute, nothing signals, and the partial transpose of A and B is -0.5. Claim 1 as proved isn't affected, because section 5 only needs two couplings that clash, on either side. The false version is now in the README, PROOF.md and DEAD-ENDS.
- **"Couplings" now means everything the allowed motion generates.** The ZZ, ZZ and X-turn example signals 0.92 in the referee's run.
- **Claim 1c** now says that M is prepared by measuring A or B and keeping the runs that work.
- **The short answer** now says "by exactly reversible motion". Without that, a phone call would be a counterexample.
- **PROOF CHANGE, Theorem 2.** The case d = 1 is handled separately, and the one-axis statement has its own short proof. The results don't change.
- **PROOF CHANGE, section 6.** "The odd balls are real non-quantum examples" had no reason given. I added the referee's argument after working through each step. `referee/nogo_check.py` gives a violation of 2.0 for d = 5 and about zero for d = 3. It covers only models where the coupling is a Hamiltonian σ_z ⊗ h/2, and no separate referee has read it.
- **Earlier work:** opened 1202.4513, 1610.00682, 2003.07974 and 2511.02683 (abstracts and the statements we cite) and added them. Reopened Han's source file: it does prove that no finite quantum model exists, so the README now says so.
- No script changed. No second referee has read these changes.
