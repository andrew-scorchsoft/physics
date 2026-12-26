# Referee report for T05-48

One AI referee, 26 December 2026. It took no part in the work, attacked the claims before opening the folder, and wrote its own derivation and code. It isn't a specialist or a journal referee.

## Verdict

**The main theorem and the ball theorem hold, with changes to the wording.** I found no error in Lemmas 1 to 4, in the step that extracts the qubit, or in the ball proof. My own derivation, made before reading the proof, reached the same algebra.

**One version of claim 1 is false.** It's the one that says entanglement between A and B means the A-M couplings clash with the M-B couplings. A mediator that starts out entangled inside itself breaks that. The conclusion "M contains a qubit" survives. The README's own wording is safe, but it needs a sentence so that nobody shortens it into the false version.

## Best attack before opening the folder

1. **Pre-entangled mediator (works against the short wording).** Let M be two qubits Q1 and Q2 in a Bell state. Swap A with Q1, and swap Q2 with B. Every A-M coupling commutes with every M-B coupling, no signal ever passes, and M starts independent of A and B. Yet A and B end up maximally entangled with M ignored (partial transpose -0.5, `referee/checks.py` part A). What clashes here is two A-M couplings with each other. M still contains a qubit, in fact two, so the main conclusion stands.
2. **Commuting couplings plus a turn of M (works against a literal reading).** Take ZZ between A and M, ZZ between M and B, and let M turn about X. The two couplings as written commute, and A still signals to B (0.92, part B). The theorem is right only because "couplings" means everything the allowed group generates, which includes ZZ turned into ZY.
3. **Weakest clashing case (the claim survives).** With only Z couplings to A, X couplings to B and no turns of M, the available moves have dimension 21, not 63. I expected loading to fail. It doesn't: A's unknown state can be written into M if B is used as a tool (loading error 3e-8, part C). A alone can't do it.

## Each claim

| Claim | Verdict | Label |
| --- | --- | --- |
| 1. Any signal, or entanglement made while M is ignored, means M contains a qubit beside a spectator, which can be prepared, turned and measured | Holds | PROVED |
| 1, short version: "...then the A-M and M-B couplings don't commute" | True for a signal, if "couplings" means all generated ones. **False for entanglement** | FALSE as worded |
| 1b. If all couplings commute, including two A-M ones with each other, only a fixed random mixture of local turns happens | Holds | PROVED |
| 1c. If a signal can pass, the set-up can entangle A and B with M unread | Holds, but the preparation reads A or B | PROVED |
| 2a. Even d can't couple to a qubit | Holds | PROVED |
| 2b. Odd d can, along one axis | Holds. "One fixed axis" is for d other than 3 | PROVED |
| 2c, 2d. Only d = 3 passes anything on, and only d = 3 couples if the ball turns freely | Holds | PROVED |
| 3. Odd d >= 5 gives consistent, non-quantum mediators that entangle with a qubit | Holds. "Non-quantum" wasn't justified, so I give an argument below | PROVED |
| 4. "No non-quantum mediator exists" is false | Holds. Han has a stronger example | KNOWN |

These labels rest on written proofs read line by line by one AI referee.

## The proof, step by step

- **Setting.** Bounded because product states span and product effects separate, so the closure is compact. Correct. Averaging does separate the pieces.
- **Lemma 1.** Follows. The nilpotent rank-one matrices form a connected complex manifold, so vanishing on the diagonal does extend. The two-qubit case needs entangled states and effects of AB, as the author says.
- **Lemma 2.** I recomputed the commutators. (a) to (d) follow. Diagonalisability needs C and D to commute, which (a) supplies.
- **Lemma 3.** The second-order expansion is right. The test effect overshoots a valid one only at fourth order, so the inequality isn't affected.
- **Lemma 4.** Follows.
- **Section 4.** Follows. The proof that the weights are positive is neat and correct.
- **Section 5, finding the qubit.** The double commutator gives -X_z(a) with the right factor. τ, P, Z and Y have the claimed products. The swapped double commutator does put Z in the same set as s.
- **Section 5, the map Φ.** The rule uq̄ = uq† holds for Y too. The availability of σ_iP is fine because P is a polynomial in an allowed coupling. The two-stage rotation is correct now. The measurement argument deals properly with terms having P on only one side.
- **Section 5, sector.** The real form H_2 ⊗ N_R and the trace property follow. "Sector" means a piece you can project onto. It needn't be a direct summand of the state space. Han's example isn't one.
- **Part 3.** Follows.
- **Section 6.** (a), (b) and (c) follow. Two small gaps are listed below. I also rebuilt the odd balls a different way (part D).

## Added here: the d >= 5 example isn't quantum in disguise

This matters because a ball of any dimension, taken alone, **can** be copied by a big enough quantum system with Clifford matrices. So "its state space isn't a quantum one" is weak by itself. Its states and coupling can also be copied: pure ball states become boundary density matrices of a (k+1)-level system, k = (d-1)/2, and the coupling becomes σ_z ⊗ diag(1, -1, ..., -1)/2. What can't be copied at the same time is the measurements.

**Claim (PROVED here, checked by nobody else).** For odd d >= 5 there's no finite quantum model with linear maps from ball states to density matrices and from ball effects to quantum effects, matching all probabilities, in which the coupling acts as a Hamiltonian σ_z ⊗ h/2.

*Proof.*
1. Let T be the image of the centre and G(v) the image of a direction v. Matching the coupling gives hT = Th = G(n), hG(v) = iG(Jv) and G(v)h = -iG(Jv) for v orthogonal to n.
2. So h² = 1 on the support of T. T splits into blocks T+ and T-, and G(v) is purely off-diagonal, with block g(v) that is complex linear up to conjugation.
3. The states along v and -v can be told apart perfectly. So (T + G(v))(T - G(v)) = 0, which gives T² = G(v)².
4. Hence g(v)g(v)* = T+² and g(v)*g(v) = T-² for every unit v.
5. For d >= 5 pick a unit w orthogonal to v and Jv. Polarising gives g(v)g(w)* = 0.
6. But g(w)* reaches the whole support of T-. So g(v) = 0, which contradicts step 4. ∎

For d = 3 there's no such w and the ordinary qubit works. `referee/nogo_check.py` finds a violation of 2.0 for d = 5 at every matrix size tried up to 6, and about zero for d = 3.

The Hamiltonian assumption matters. I haven't ruled out quantum models that realise the coupling some other way.

## Faults to fix

1. **README, claim 1 and "Why, in plain English".** Say that entanglement can arrive with no signal if M starts entangled inside itself, and that the clash may then be between two A-M couplings. Give the Bell-pair example. Any registry line that says "then the A-M and M-B couplings don't commute" must drop the entanglement case.
2. **README, claims 1 and 1b.** Say that "couplings" means all those generated by the allowed motion, including M's own. Otherwise ZZ, ZZ and a turn about X looks like a counterexample.
3. **README, claim 1c.** The proof prepares M by measuring A or B. In general you keep the runs where that succeeds. The README warns about discarded runs when M is read, so it should be open about this one. It's heralded on A or B, not on M.
4. **README, short answer.** "If one quantum bit can affect the other through the go-between at all" is false for ordinary irreversible messages. Measuring A and telephoning B affects B with no qubit in the telephone line. Put "by exactly reversible motion" in that sentence.
5. **PROOF.md, section 6, "The odd balls are real non-quantum examples".** No reason is given. Use the argument above, or say only that the state space isn't the qubit's.
6. **PROOF.md, Theorem 2(b), and README 2b.** The one-axis statement is only implied by (c). Add a line: for d other than 3 all couplings commute, and with Lemma 2(a) their real parts commute, so two boosts must share an axis. Say it doesn't apply to d = 3, where the axis can move.
7. **PROOF.md, Theorem 2, "If not, λ = η = 1/2".** This uses the d - 1 zero eigenvalues, so it doesn't cover d = 1. There D = 0, C is itself a projector, and the result is immediate. Also say "d >= 5" wherever becoming entangled is claimed, since d = 1 is odd too and is a classical bit.
8. **README, "Earlier work".** Add the papers in the next section.

## Scripts

I ran all three. `verify.py` and `second_check.py` match the README. `search.py` gives exactly the numbers in the log, and it misses the known d = 7 coupling, as the README admits. My code shares nothing with theirs.

## Earlier work

Searched on 26 December 2026: arXiv (search and listing queries), Zenodo records and general web search. Terms included mediator, local tomography, generalised probabilistic theory, Bloch ball, unequal ball dimensions, hybrid systems and Planck's constant, and hidden or embedded quantum subsystem. I found no earlier statement of claims 1 or 2.

| Opened | What it has | What's left |
| --- | --- | --- |
| 1110.5482, Theorem 1 and Conclusions | Identical qubits plus one continuous reversible interaction give quantum theory. Conjectures the same for any "locally quantum" theory | Assumes every part is quantum. Here M's shape is unknown |
| 1111.4060, closing discussion | Equal d-balls interact only for d = 3. Leaves balls of different dimension open, and says a third system can't carry an interaction between equal d-balls when they can't interact directly | Claim 2, and qubits at the ends |
| 1804.05736, statements and scope | Many equal balls | As above |
| 2012.01441, theorem and discussion | A mediator that entangles isn't classical. Says it needn't be quantum | Says nothing about what's inside it |
| 2301.10261, Theorem 1 | A classical system can't take information reversibly from a fully non-classical one | Concerns classical systems only |
| **1202.4513, Proposition 1 (missing from the README)** | If a theory has a qubit, local tomography and highly symmetric, self-dual state spaces, every system is a complex matrix algebra | Needs heavy symmetry of M, which claim 1 doesn't. Close in spirit: one qubit forces the rest |
| **1610.00682 (missing), definitions and postulates** | Without entanglement, non-classical systems can't interact reversibly | No qubit extracted |
| **2003.07974, Theorem 1 (missing)** | A mediator that entangles two qubits has at least two variables that can't be measured together | The direct ancestor of "two dials must clash". It gives no qubit algebra |
| 2511.02683, introduction (missing) | Argues that the locality assumption in these theorems isn't natural for gravity | Supports the README's caution |
| Li, Zenodo 25387475, section 4.3, Theorem 1B | A fixed probe, possibly a qubit, fixes other systems' state spaces, if one orbit contains all pure products and every score is correlated | Assumptions are much stronger, and so is the conclusion. The README is fair |
| Li, Zenodo 25473036, abstract and section 1 | A similar rule with pure-state transitivity | As above |
| Han, Zenodo 24749553, sections 1 and 2 | Two discs joined to a qubit, coupled to a qubit by a continuous path to a CNOT, with a proof that no quantum model exists | Has claim 4, in a stronger form than the square example |

## What I didn't check

- Infinite dimension, approximate reversibility and discrete steps. The author doesn't claim them.
- The rest of Li's and Han's papers, including whether their proofs are right.
- Papers citing the closest ones. I used searches and didn't walk a citation index.
- 2506.21122 and Open Quantum Problems 42 beyond a skim.
- My own addition above, which needs another reader.
