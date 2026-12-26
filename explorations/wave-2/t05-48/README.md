# If gravity can create quantum links reversibly, must it be a quantum system?

**Question (T05-48).** Two quantum bits never touch. Something in between, like gravity, lets them affect each other. If that go-between works smoothly and could be run backwards exactly, does it have to be quantum?

> [!IMPORTANT]
> **No referee or specialist has checked this yet.** One AI agent wrote the proofs on 26 December 2026. A second session of the same task reread them and corrected one step, but that isn't an independent check.

## The short answer

**Under strong assumptions, yes: the go-between must contain at least one full qubit.** It doesn't have to be quantum all the way through.

- **It must hold a qubit.** If one quantum bit can affect the other through the go-between at all, there's a complete qubit inside it. Entanglement isn't even needed for this. Any signal will do.
- **The rest can be anything.** A qubit with some strange non-quantum passenger attached passes every test. So the stronger half of the original claim, "no non-quantum theory exists", is **false**.
- **The simple test case is settled.** Suppose the go-between is one system whose states form a ball in d dimensions. Only d = 3 works, and that is the ordinary qubit.

**This is a long way from a statement about gravity.** The proof needs the go-between to be finite, perfectly reversible and fully visible to separate local measurements. A real gravitational field has infinitely many parts, nobody can show that it's perfectly reversible, and gauge theories make the last assumption doubtful. See [what's left out](#what-the-assumptions-leave-out).

**Why, in plain English.** Imagine the ways a qubit can lean on the go-between as a set of dials. If all the dials can be read together, each qubit just gets turned by a fixed random amount, and nothing passes between them. For something to pass, two dials must clash. Negative probabilities are forbidden, and for reversible motion that is very strict: it forces clashing dials to obey the same algebra as a qubit's.

## The exact claims

Assumptions, for all of them:

- The go-between M has a state space of finite dimension, of any shape.
- **Local tomography:** separate measurements on the parts fix every joint state.
- A and B are ordinary qubits, which can be turned freely. The pair AB has all its usual states and measurements.
- M couples to A and to B by continuous reversible motion. There's no direct coupling between A and B.
- M starts out independent of A and B.

| | Claim | Status |
| --- | --- | --- |
| 1 | If A can signal to B through M, or B to A, or if A and B become entangled while M is ignored, then M contains a qubit. The couplings act on it as qubit Hamiltonians, and A and B can prepare, rotate and measure it | **PROVED** |
| 1b | If M's couplings all commute, A and B only undergo a fixed random mixture of local turns. No signal, no entanglement | **PROVED** |
| 1c | If a signal can pass, the same setup can also entangle A and B without anyone reading M | **PROVED** |
| 2a | A ball of even dimension can't couple to a qubit at all | **PROVED** |
| 2b | A ball of odd dimension can, along one fixed axis. For d = 5, 7, ... it can even become entangled with the qubit | **PROVED** |
| 2c | Only the d = 3 ball can carry a signal between two qubits, or entangle them while it's ignored | **PROVED** |
| 2d | If the ball can also be turned freely, only d = 3 can couple at all | **PROVED** |
| 3 | "No non-quantum mediator exists" | **FALSE.** A qubit joined to a non-quantum square passes. The trick is **KNOWN**: Han published it on 2 December 2026 |
| 4 | "Any mediator that becomes entangled with a qubit must be quantum" | **FALSE.** The d = 5 ball in 2b is the counterexample |
| 5 | The same holds for infinite systems, or for slightly irreversible ones | Open |

[PROOF.md](PROOF.md) has the proofs, and says where each assumption is used.

**A warning for experiments.** With the d = 5 ball, A and B stay unentangled if the ball is ignored. But if someone measures the ball and keeps only some outcomes, A and B can end up fully entangled. So throwing away runs based on the mediator's state can fake the signal.

## What the assumptions leave out

- **Fields.** Gravity as a field has infinitely many degrees of freedom. Nothing here covers that.
- **Noise.** Known theories of classical gravity coupled to quantum matter are irreversible, and 2301.10261 proves they have to be. So they're untouched. This result closes the reversible route, not those.
- **Mediators that hide joint properties.** If local measurements can't see everything, 2506.21122 gives mediators that are classical on their own and still entangle.
- **Direct action at a distance.** We assume there is a mediator.
- **Discrete steps.** The motion must be continuous.

**For unification,** it narrows the options in an idealised world. You can't keep a finite, reversible, locally visible mediator and avoid having a qubit in it. Gravity could still dodge every one of those words.

**What could be observed?** Nothing directly. The theorem needs exact reversibility, and no experiment can establish that. A version that allows for noise might give a number, which is why it's the best next step.

## The next lemma

**Allow a little noise.** Suppose the motion is reversible up to a small error. How much can A influence B before M has to contain something close to a qubit? For purely classical mediators, published trade-offs between noise and force answer this. For a mediator of arbitrary shape we haven't found an answer. After that comes infinite dimension.

## How to check it

```
python scripts/verify.py          # about 10 seconds
python scripts/second_check.py    # about 2 minutes
python scripts/search.py          # about 4 minutes
```

- **verify.py** checks the key identities, reproduces part of the published equal-ball result, finds the hidden qubit in two scrambled mediators, and compares their output with an ordinary quantum mediator.
- **second_check.py** hunts for couplings using only the algebra. It finds one for d = 3, 5 and 7 from every random start and none for d = 2, 4, 6 and 8. It finds two independent ones only for d = 3.
- **search.py** hunts using only positive probabilities. It agrees up to d = 5. **At d = 7 it misses a coupling we know exists**, so don't rely on it at d = 6 or 7.

These are floating-point checks. The claims rest on the written proof.

## Earlier work

**We found no earlier statement of claims 1 or 2.** We searched on 26 December 2026: arXiv, Zenodo, general web search, and papers citing 1110.5482, 1111.4060, 1804.05736, 2012.01441 and 2301.10261. We used the words mediator, probe, hidden subsystem, reversible, local tomography, generalised probabilistic theory and ball state space. This area is moving weekly, so search again before relying on that.

| Work | What it has | What we add |
| --- | --- | --- |
| [1110.5482](https://arxiv.org/abs/1110.5482), de la Torre, Masanes, Short, Müller | If every system is a qubit, one continuous reversible interaction forces quantum theory. Conjectures much more | The middle system has unknown shape |
| [1111.4060](https://arxiv.org/abs/1111.4060), Masanes, Müller, Pérez-García, Augusiak | Two equal balls interact only if d = 3. Leaves balls of different dimension open, but notes that one can't carry an interaction between two equal balls with d other than 3 | Settles the case of a qubit with a d-ball, and the d-ball between two qubits |
| [1804.05736](https://arxiv.org/abs/1804.05736), Krumm, Müller | Extends that to any number of equal balls | As above |
| [2012.01441](https://arxiv.org/abs/2012.01441), Galley, Giacomini, Selby | A mediator that entangles isn't classical, with no need for reversibility | "Not classical" becomes "contains a qubit", at the price of much stronger assumptions |
| [2301.10261](https://arxiv.org/abs/2301.10261), same authors | A classical system can't take in information from a fully non-classical one reversibly | As above |
| [Zenodo 25387475](https://zenodo.org/records/25387475), Li, December 2026 | **The closest.** Theorem 1B: a known probe fixes the shape of other systems, if a single orbit on the pair contains every pure product state and every score is correlated with the probe | We assume neither, so our conclusion is weaker: M contains a qubit, not M is quantum |
| [Zenodo 25473036](https://zenodo.org/records/25473036), Li, December 2026 | A similar fixed-probe rule, if every system's pure states are linked by symmetry | We need no symmetry of M |
| [Zenodo 24749553](https://zenodo.org/records/24749553), Han, December 2026 | A non-quantum system with a qubit hidden inside, coupled reversibly to another qubit | The converse: a hidden qubit is the only way |
| [Open Quantum Problems 42](https://oqp.iqoqi.oeaw.ac.at/reversible-dynamics-on-composite-systems/) | The general question of which theories allow reversible interaction. Still open | A special case, with qubits on both sides |

We read Li's and Han's papers only in the parts that bear on this. None of the Zenodo papers is peer reviewed, as far as we can tell.
