# Can physics cap the size of a quantum computer?

D123 · 27 December 2026 · AI-assisted, no specialist review.

**The question.** Errors add disorder to a quantum computer, and error correction has to carry it away as heat. Heat leaves through the surface. Does that force every error-corrected machine to grow like its surface instead of its volume, whatever its design?

**The answer.** Not in general, and it sets no maximum size. If errors strike each qubit independently at a fixed rate, there is a minimum amount of disorder to remove for each protected qubit. Beyond some size the machine must then spread out instead of filling space. Today that minimum is far below what refrigerators can carry. Wiring and control electronics matter much more.

**What was already known, and by whom.**

- Gács and Reif (1988) argued that error-correcting arrays need an extra dimension for heat. Frank and Knight (1997) gave an area limit for ordinary irreversible computers.
- John Tripodo (23 December 2026) gave the minimum per protected qubit, for any code. We found the same bound separately and a few days later. It is his result, and we mark it KNOWN.
- We add only small extensions: thermal noise with its heat counted, a limit on the number of clean qubits, and the constant in the area law.

**What failed.**

- An area law for every quantum memory. A material that corrects itself in thermal equilibrium needs no steady cooling. Two 2026 preprints claim such materials can exist in three dimensions. We have not checked their proofs.
- A bound based on the number of physical qubits. Fully scrambled qubits gain no more disorder.
- Our first claim about how long a sealed machine can last. It holds for one kind of noise, and fails when the surroundings cool the qubits.
- Our first list of assumptions. Entangled coolant prepared in advance gets round the bound, so it must be excluded.

**What remains open.**

- Is there a useful minimum for calculations that start and end with ordinary data? Our method gives only a very weak one.
- What is the exact minimum for the standard noise model? It lies between 2 and about 7.75 bits per protected qubit in each error time.
- Does computing inside a self-correcting material bring the area law back?

**Files.** [HEAT.md](HEAT.md) has the theorem, limits and numbers. [PRIOR.md](PRIOR.md) has the sources. [REVIEW.md](REVIEW.md) is the referee report. This work follows the [literature note on error correction](../bell-settings/counts/FAULTS.md).
