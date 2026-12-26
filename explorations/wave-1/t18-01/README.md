# T18-01: can any three-point measurement prove something is quantum?

**Short answer: no, not on its own, even if you also push the system and watch it respond. A classical machine can always be built that gives the same numbers, as closely as you like. But the claim as we first wrote it was slightly too strong, and there are four ways round it.**

Measure a system at one, two or three moments. Average the results over many runs, and look at how the readings vary together. Also give it small pushes and record how it reacts. Could those numbers ever force you to say "this is quantum"?

They can't. We write down a classical machine, with a random starting point, that produces the same numbers. It obeys Hamilton's equations, the general rules of classical mechanics. The catch is that it is made to order: we design it from the quantum answers, and it doesn't look like any natural object. So this limits what the numbers *prove*. It doesn't make a classical explanation likely.

## What we claim

Units with hbar = 1. Definitions and proofs are in [PROOF.md](PROOF.md).

| | Statement | Status |
| --- | --- | --- |
| Original claim | Every finite set of data up to third order is reproduced, with no exception | FALSE if "reproduced" means exactly (KNOWN in substance since 2013). True to any accuracy. Its conclusion, that no such test can certify anything quantum, holds only if none of the four extras below is used |
| Theorem 1 | Averages up to third order, under any finite set of pushes and settings, have a causal and local classical model to any accuracy | PROVED (short corollary of published work) |
| Theorem 2 | A classical **Hamiltonian** system, pushed on the same quantity that is read, matches every one-, two- and three-point function, in every operator ordering, of **any finite list of readings**. It's exact if and only if no zero-spread combination of readings has a nonzero third moment. A positive definite covariance is enough | PROVED |
| Theorem 2A | For a system with finitely many levels in a stationary state, **one** classical system does this for all observables at all times. It runs by itself, its state is stationary and its energy is bounded. Exact if the state has full rank (any thermal state), otherwise to any accuracy | PROVED (energy bound not yet refereed) |
| Theorem 2B | Two readings that commute, such as readings in separated places, have classical partners that never disturb each other. With the simplest version of the machine this holds for pushes of any strength | PROVED |
| Theorem 2C | For local readings on a quantum field in its vacuum, the exception never occurs, so any finite list is matched exactly | PROVED, given the Reeh-Schlieder theorem |
| Theorem 3 | For two-point data of a finite system in a thermal state or a unique ground state, the imitator can also give up no work to any cyclic push, however strong, while conserving energy when left alone. It's exact at all times | PROVED |
| Theorem 3b | If the imitator must be in a true classical Gibbs state, two frequencies are enough to rule it out | PROVED (textbook physics, sharp statement) |
| Theorem 4 | With readings in one time order, small-push responses never add evidence at **any** order against a classical rival driven by noise. If such a rival can match the plain moments to any accuracy, it can match the responses too | PROVED |

Classical quantities have no ordering. "Every operator ordering" means that classical averages match the symmetrised quantum averages, and Poisson brackets match `-i` times commutators. All the orderings can be rebuilt from those numbers.

**Why "exactly" fails.** Bednorz, Bednorz and Belzig showed this in 2013 with three entangled qubits. A smaller example is one qubit in state |0>, read as X, (1-Z)/2, X. The middle reading is always zero, yet the symmetrised triple product is 1/3. Any added noise, however small, removes the contradiction. So no real experiment can use it through third-order data alone.

## The four ways round it

1. **Known bounds on the outcomes.** If you know each reading is +1 or -1, two-point data can already violate a Bell or Leggett-Garg inequality. Bednorz and co-authors point out that this knowledge is really fourth-order information. Our linear programme shows both sides: the same qubit is classically possible at third order and impossible once three fourth moments are added.
2. **Assumed classical equilibrium.** Quantum thermal noise has an effective temperature `(w/2) coth(w/2T)`, which grows with frequency w. A classical Gibbs state has one temperature at all frequencies. The thermal (KMS) relations therefore do rule out a classical system *in true equilibrium*, but not one that is merely stationary and gives up no energy to a push. The dividing line is whether you demand "no work" from one copy or from any number of copies.
3. **A trusted quantum part.** Entanglement tests with known quantum masses or detectors assume some quantum mechanics from the start. We say nothing against them.
4. **"What looks the same is the same."** Lostaglio (2020) proves that the response to a small push can rule out every classical model of one kind, called non-contextual. That needs two extras. First, tests with *every* measurement must show that a push forwards or backwards, chosen by coin toss, is almost always indistinguishable from doing nothing. Second, you must assume that procedures which can't be told apart are also the same underneath. Our machine breaks that second rule: its hidden parts move at every push. The first extra also needs far more data than averages up to third order.

Extra physical assumptions can help too. Green and Porto's three-point test for the early universe assumes local evolution without strong dissipation. Our result doesn't refute it: it says that the assumptions carry the weight, not the three-point numbers.

**Doesn't a 2026 paper say the opposite?** Ballesteros, Gambín Egea and Pérez Rodríguez show that ripples in the early universe evolve differently under classical and quantum rules, even if the two agree at one moment. There is no conflict. They keep the **same Hamiltonian** and change the rules. Our imitator has a **different Hamiltonian**, designed to fit. Their result rules out the obvious classical rival. Ours says that some classical rival always remains. They also find that classical evolution from a finite starting time doesn't produce the spike that Green and Porto propose as its mark, at least in the example they work out.

## What it means for unification

A graviton, quantum field or horizon can't be certified from a finite list of two- and three-point functions and responses alone. A paper that claims such a signature should name which of the four extras it uses, or go to fourth order. That is a filter on evidence. It says nothing about whether gravity is quantum.

## Check it yourself

```bash
cd scripts
python verify.py
```

Under a minute, with NumPy, SciPy and SymPy. It reproduces three published numbers, then runs the kill test in exact fractions, checks 1,224 identities of Theorem 2 exactly, compares with finite kicks as a second route, and tests Theorems 3 and 4. Last, it builds the machine of Theorem 2A for 2, 3 and 4 levels, pushes it at random times and compares it with exact quantum responses. The kill test catches every planted failure: a non-positive covariance, the zero-spread qubit and a fourth-order violation. The referee's separate scripts are in `scripts/referee/`. One of them reaches Theorem 2 by a different construction.

## Limits

- Theorem 2's machine does nothing until it is pushed, and its quantities are labelled by time. Theorem 2A removes that, but only for finitely many levels and a stationary state.
- Theorem 2A's machine has bounded energy, but a tailor-made push can still extract work from it. Whether a **passive** imitator exists at **third** order is open.
- Its energy bound works only for small pushes, which is what a response function measures. A hard push changes the pace of the whole machine at once, so Theorem 2B at any strength needs the version with unbounded energy.
- Theorem 3 covers finitely many levels. Continuous spectra should follow by approximation, but we haven't written that out.
- Theorem 4 needs a single time order. With separated regions only third order is covered.
- For quantum fields we cover finite lists of readings only. Whether one classical field can match every point at once is open. We make no claim that the imitator is natural or likely.
- Near zero spread the imitator needs rare huge bursts. A fourth moment would show them.
- The referee and the authors are AI. No specialist has checked this, and one might call the algebra of Theorem 2 an exercise.

## Closest earlier work (searched 2026-12-26)

- **Bednorz, Bednorz and Belzig, [arXiv:1308.4239](https://arxiv.org/abs/1308.4239), Sections III and IV, Appendix A.** Has the third-order result for moments, the zero-eigenvalue exception with its GHZ example, and the fourth-order violations. Appendix C goes further than our Theorem 1 in one way: for separated observers, measurable correlations up to third order have an exact local model even at zero spread. In fairness, Theorem 1 follows from this paper in a few lines. It has no response functions, brackets or thermal states. We add Theorems 2 to 4 and the exact criterion with responses.
- **Bednorz and Belzig, [arXiv:1103.1245](https://arxiv.org/abs/1103.1245).** Abstract and introduction opened: at least fourth moments are needed to see Wigner negativity.
- **Ballesteros, Gambín Egea and Pérez Rodríguez, [arXiv:2604.18416](https://arxiv.org/abs/2604.18416).** Same Hamiltonian, classical against quantum evolution. Discussed above. We read the abstract, the introduction and the closing discussion.
- **Lostaglio, [arXiv:2004.01213](https://arxiv.org/abs/2004.01213)** (introduction, main theorem and its assumptions). Linear response as a certificate of contextuality. Discussed above.
- **Schrödinger's equation as classical mechanics.** Briggs and Eisfeld, [Phys. Rev. A 85, 052111](https://doi.org/10.1103/PhysRevA.85.052111) (abstract and introduction), trace this to Dirac and to Strocchi (1966). Ashtekar and Schilling, [gr-qc/9706069](https://arxiv.org/abs/gr-qc/9706069) (abstract), give the geometric version. Treat the quantum average of each observable as a classical quantity, and quantum evolution becomes a classical flow. In fairness, that already copies every response of a single average. It doesn't give the right averages of *products* of readings, which is what Theorems 2 and 2A add.
- **Bartlett, Rudolph and Spekkens, [arXiv:1111.5057](https://arxiv.org/abs/1111.5057)** (abstract). Classical phase-space mechanics with limited knowledge reproduces all of Gaussian quantum mechanics. It's a natural ancestor of Theorem 2 at second order.
- **Bednorz, Belzig and Nitzan, [arXiv:1104.4126](https://arxiv.org/abs/1104.4126)** (abstract). Fourth-order time correlations of a two-level system rule out a classical account.
- **Campisi, [arXiv:2508.12797](https://arxiv.org/abs/2508.12797).** Classical states that give up no work are decreasing functions of the energy. So that ingredient of Theorem 3 is known. We didn't find the use of it to imitate quantum noise.
- **Wang, Chen and Liu, [arXiv:2009.10429](https://arxiv.org/abs/2009.10429).** Commutator signals exclude classical noise that ignores the probe. A classical system that reacts isn't excluded.
- **Green and Porto, [arXiv:2001.09149](https://arxiv.org/abs/2001.09149)**, for the early universe.
- Not opened: Górecki and Pusz (1980) and Daniëls (1981) on classical passive states. The journal pages didn't load or gave only a short abstract. A search engine quotes the first as saying Gibbs states are "essentially the only" passive ones. That must use a stronger condition than ours, but we haven't confirmed which.

Search terms covered classical models of response functions, macrorealism with linear response, noise-free sensing, classical passive states, zero-point noise and Poisson brackets for three-point functions. The referee also searched for Lie-Poisson versions, classical models of double commutators and low-order certification papers from 2025 and 2026. A third round, after the referee's report, looked for classical systems that copy quantum responses and turned up the Lostaglio and Schrödinger-equation entries above. We found no earlier example of Theorem 2 or 2A. That isn't proof that there is none.

**What would change our mind:** an error in the few lines of Theorem 2 or 2A, or an earlier paper with the same construction.
