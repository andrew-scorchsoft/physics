# T18-01: can any three-point measurement prove something is quantum?

**Short answer: no, not on its own, even if you also kick the system and watch it respond. But the claim as we first wrote it was slightly too strong, and there are three ways round it.**

Measure a system at one, two or three moments. Also give it small pushes and record how it reacts. Could those numbers ever force you to say "this is quantum"?

They can't. We give an explicit classical machine, obeying Newton-style mechanics with a random starting point, that produces the same numbers. Its catch is that it is purpose-built: it is closer to a pre-recorded tape with levers than to a natural object. So this limits what the numbers *prove*. It doesn't make classical explanations likely.

## What we claim

Units with hbar = 1. Definitions and proofs are in [PROOF.md](PROOF.md).

| | Statement | Status |
| --- | --- | --- |
| Original claim | Every finite set of data up to third order is reproduced **exactly** | FALSE |
| Theorem 1 | Moments up to third order, under any finite set of kicks and settings, have a causal and local classical model to any accuracy | PROVED (short corollary of published work) |
| Theorem 2 | A classical **Hamiltonian** system, pushed on the same quantity that is read, matches **every** one-, two- and three-point function in **every** operator ordering. It's exact unless a reading with exactly zero spread has a nonzero third moment | PROVED |
| Theorem 3 | For two-point data of a finite system in a thermal state or a unique ground state, the imitator can also conserve energy, have a lowest energy and give up no work to a cyclic push. It's exact at all times | PROVED |
| Theorem 3b | If the imitator must be in a true classical Gibbs state, two frequencies are enough to rule it out | PROVED (textbook physics, sharp statement) |
| Theorem 4 | With readings in one time order, small-push responses never add evidence at **any** order. Only the moments with no push matter | PROVED |

The counterexample to the original wording is one qubit in state |0>, read as X, (1-Z)/2, X. The middle reading is always zero, yet the symmetrised triple product is 1/3. Any added noise, however small, removes the contradiction. So no real experiment can use it through third-order data alone.

## The three ways round it

1. **Known bounds on the outcomes.** If you know each reading is +1 or -1, two-point data can already violate a Bell or Leggett-Garg inequality. Bednorz and co-authors point out that this knowledge is really fourth-order information. Our linear programme shows both sides: the same qubit is classically possible at third order and impossible once three fourth moments are added.
2. **Assumed classical equilibrium.** Quantum thermal noise has an effective temperature `(w/2) coth(w/2T)`, which grows with frequency w. A classical Gibbs state has one temperature at all frequencies. The thermal (KMS) relations therefore do rule out a classical system *in true equilibrium*, but not one that is merely stationary and gives up no energy to a push. The dividing line is whether you demand "no work" from one copy or from any number of copies.
3. **A trusted quantum part.** Entanglement tests with known quantum masses or detectors assume some quantum mechanics from the start. We say nothing against them.

Extra physical assumptions can help too. Green and Porto's three-point test for the early universe assumes local evolution without strong dissipation. Our result doesn't refute it: it says that the assumptions carry the weight, not the three-point numbers.

## What it means for unification

A graviton, quantum field or horizon can't be certified from two- and three-point functions and responses alone. A paper that claims such a signature should name which of the three extras it uses, or go to fourth order. That is a filter on evidence. It says nothing about whether gravity is quantum.

## Check it yourself

```bash
cd scripts
python verify.py
```

About 40 seconds, with NumPy, SciPy and SymPy. It reproduces three published numbers, then runs the kill test in exact fractions, checks 1,224 identities of Theorem 2 exactly, compares with finite kicks as a second route, and tests Theorems 3 and 4. The kill test catches every planted failure: a non-positive covariance, the zero-spread qubit and a fourth-order violation.

## Limits

- Theorem 2's machine has no Hamiltonian of its own when nobody pushes. Its quantities are labelled by time. A clock variable makes it time-independent, but then the energy has no lowest value. Whether an energy-bounded, passive imitator exists at **third** order is open.
- Theorem 3 covers finitely many levels. Continuous spectra should follow by approximation, but we haven't written that out.
- Theorem 4 needs a single time order. With separated regions only third order is covered.
- Finite lists of readings only. No claim about locality of the imitator as a field theory, natural dynamics or how likely it is.
- Near zero spread the imitator needs rare huge bursts. A fourth moment would show them.
- No specialist has checked this.

## Closest earlier work (searched 2026-12-26)

- **Bednorz, Bednorz and Belzig, [arXiv:1308.4239](https://arxiv.org/abs/1308.4239), Sections III and IV, Appendix A.** Has the third-order result for moments, the zero-eigenvalue exception and the fourth-order violations. In fairness, Theorem 1 follows from it in a few lines. It has no response functions, brackets or thermal states. We add Theorems 2 to 4 and the exact criterion with responses.
- **Bednorz and Belzig, [arXiv:1103.1245](https://arxiv.org/abs/1103.1245).** Abstract and introduction opened: at least fourth moments are needed to see Wigner negativity.
- **Campisi, [arXiv:2508.12797](https://arxiv.org/abs/2508.12797).** Classical states that give up no work are decreasing functions of the energy. So that ingredient of Theorem 3 is known. We didn't find the use of it to imitate quantum noise.
- **Wang, Chen and Liu, [arXiv:2009.10429](https://arxiv.org/abs/2009.10429).** Commutator signals exclude classical noise that ignores the probe. A classical system that reacts isn't excluded.
- **Green and Porto, [arXiv:2001.09149](https://arxiv.org/abs/2001.09149)**, for the early universe.
- Not opened: Górecki and Pusz (1980) and Daniëls (1981) on classical passive states. The journal pages didn't load or gave only a short abstract. A search engine quotes the first as saying Gibbs states are "essentially the only" passive ones. That must use a stronger condition than ours, but we haven't confirmed which.

Search terms covered classical models of response functions, macrorealism with linear response, noise-free sensing, classical passive states, zero-point noise and Poisson brackets for three-point functions. Finding nothing closer isn't proof that nothing exists.

**What would change our mind:** an error in the few lines of Theorem 2, or an earlier paper with the same construction.
