# Log

All entries 26 December 2026.

1. **Where it came from.** Andrew asked for the work of an imagined child of Eric Weinstein and Sabine Hossenfelder. Ideas weighed: Geometric Unity against our own 14-dimension theorem (R29), and Hossenfelder's superdeterminism. We chose the second because it could be turned into a theorem with a number, and the number could be checked.
2. **What would kill it, written first.** Two sides of the identity differing for CHSH. Or a classical strategy for the new game that wins with chance d^-c with c stuck below 1.
3. **Identity (Theorem A).** Three separate optimisers agree with each other for CHSH (0.0462738 bits). Two agree for three random correlations.
4. **First route to the lower bound.** The Khot-Vishnoi game gives at most φ^-5 = 0.090 bits per unit of entanglement by the simple win-or-lose count. Not tight.
5. **Second route.** Pauli (stabiliser) measurements looked neat, but we only had an L2 bound, which is too weak. Dropped. See DEAD-ENDS.md.
6. **Third route, which worked.** Replace Khot-Vishnoi's random noise by the sign of a random sum of m characters. Quantum players see almost all of its weight on a short list, and classical players see something close to pure noise.
7. **Blind check.** An agent given only the questions got the same three answers, with a different game for the hard step. See BLIND.md.
8. **Referee.** A separate agent tried to break the proof and couldn't. It found seven things to fix, and we accepted all of them. The main ones: Theorem E's closing sentence forgot "if outcomes are local" and used a p-value read afterwards as if it were fixed in advance (103 bits should be 88), and the corollary read as stronger than the proof. The rewritten Theorem E part 2 follows the referee's own repair, so only its proposer and the author have checked it.
9. **Experiments.** An agent opened each Bell paper and copied its p-value. See results/bell_tests.csv.
10. **Literature.** The identity and the ceiling turned out to be published (2014 and 2015), so they're marked KNOWN. The many-copy limit answers a question from 2003, and no earlier answer turned up.
11. **Scope corrected.** Hall and Branciard's paper showed that "superdeterminism" has stricter meanings that cost more. Our ceilings cover only the loosest kind. Logged as T11-103.
12. **Clifford game (T11-104).** The Pauli game we'd dropped works after all. A fourth-moment bound replaces the second-moment one and gives an explicit limit at every size.
13. **Second referee.** Checked sections 5 to 7 and the reworded corollary. No broken step, and no cheating strategy. It fixed a rounded number and made us say plainly that the two sides' settings must be correlated. See REFEREE-2.md.
14. **The game isn't ours.** A second search found that Bankston published it in 2022, with an exponential bound and no rate. We changed every claim to match. The same paper asks for a better bound, and ours is one.
15. **Paper.** Drafted Foundations 01, "The price of a conspiracy".
16. **Cold read.** A fourth AI read the finished paper and found no fatal error, but four things to fix. We'd claimed too much about the 2003 question, compared ourselves with a weak rival, cited the wrong theorem number, and used only part of our own lemma.
17. **Half a bit per pair (Theorem H).** Following that last point, we proved the eigenvalue exactly by revealing the shared set one element at a time. The Clifford game went from a third of a bit to half a bit per pair.
18. **Last referee.** Checked Theorem H and found no broken step. The eigenvalue matches exact fractions up to 40 qubits. The paper is finished.
19. **Independent settings (T11-105).** The hoped-for claim is false. Two simple local models, played off against each other, cap the evidence at half the entanglement (Theorem I).
20. **A square over larger number systems (Theorem J).** Independent settings, perfect quantum play, and a classical score that falls as 2^(-n/6) or faster.
21. **Third referee.** Found no fatal error. It removed a needless and wrong step from Theorem I's proof, found the exact six-pair value, and found a classical strategy that caps the new game at a quarter of the entanglement when its size is a multiple of 4 pairs (Theorem K). See REFEREE-3.md.
22. **Hardware simulation (T11-106).** With Quantinuum's published error rates, 20 pairs is about the best size. Registered as prediction P12 before looking for any run.
23. **Cold read of Foundations 02.** No error in the proofs, and its own simulation agreed. It made us add magic squares as a rival (they halve the Clifford game's lead at 20 pairs), stop claiming the quarter limit for every size, say that the predicted range was widened by hand, and change the title from "Free choice costs half". Nobody has checked the rewording.
24. **Getting ready for a real run.** IonQ's Forte Enterprise is the machine we can reach. Its two-qubit gates failed 0.9% of the time on 25 December, twice as often as the 2023 figure we first used. Shorter circuits help: each player picks the graph with fewest links for their own measurement. Our simulation gives 54% to 62% wins at 10 pairs, and IonQ's own noise model gives 40%, against a local limit of 19.4%. On this machine the game gives little or no more evidence per run than magic squares. Nothing has been run on hardware. The IonQ skill in `.claude/skills/ionq` holds the prices, limits and tool.
