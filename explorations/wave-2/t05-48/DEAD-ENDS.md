# Dead ends for T05-48

- **"No non-quantum mediator exists."** FALSE. Join a qubit to any non-quantum passenger and nobody can tell from A and B. The most you can prove is that a qubit is in there somewhere.
- **"A non-quantum ball can't couple reversibly to a qubit."** FALSE for d = 5, 7 and every larger odd number. It can couple along one fixed axis, and even become entangled with the qubit. (d = 1 couples too, but it's just a classical bit.) What it can't do is pass anything on.
- **"If a mediator gets entangled with a qubit, it's quantum."** FALSE, by the same example. The right test is whether something gets through to the other side.
- **Using entanglement as the trigger.** It's stronger than needed. Any signal from A to B is enough.
- **"If A and B become entangled, the A-M couplings clash with the M-B couplings."** FALSE. The referee's example is a go-between made of two qubits that start entangled with each other, one swapped with A and one with B. The clash is then between two A-M couplings. What replaces it: M contains a qubit (claim 1), and a clash between the two sides is certain only if a signal can pass.
- **"Its states form a ball, so it isn't quantum."** Not enough by itself. A ball of any dimension, taken alone, can be copied inside a big quantum system. The d = 5 example needs the longer argument in PROOF.md, section 6.
- **Counting runs where the mediator was measured.** Keeping only some outcomes lets a d = 5 ball leave A and B fully entangled. Every "no entanglement" claim here is about a mediator that's ignored.
- **The octonions at d = 7.** Their cross product gives seven couplings that each work alone. Any two together give probabilities down to about -0.29.
- **Even dimensions as a near miss.** At d = 2 the best attempt gives a probability of (1 - sqrt 2)/4, about -0.10. It isn't close.
- **A blind search over positive probabilities.** It fails at d = 7, where it reports a violation of 0.18 although an exact solution exists. Starting near the answer didn't fix it. Searching the algebra of commutators does.
- **Fixing the size of the commutator in a search for two clashing couplings.** The search runs off to huge, nearly parallel pairs, and the error creeps towards zero. That looks like a counterexample at d = 5 but isn't one. Use an orthonormal pair.
- **Reading this as a result about gravity.** It needs a finite, exactly reversible, locally tomographic mediator. Drop any one of those and the proof stops. For large noise, or without local tomography, the conclusion itself fails.
