# One matrix decides which multi-centre black holes are causal

**Gravity 46 · Version 2, 30 December 2026 · AI-assisted research, not reviewed by a specialist**

[Read the paper](one-matrix-decides-causality.pdf) · [LaTeX](manuscript.tex) · [Notes, referees' reports and code](../../../explorations/go-for-gold/bubbles)

Supergravity, the low-energy limit of string theory, has exact solutions in which many black holes, or many smooth "bubbles", hang in space at fixed distances. Most choices of charge give nonsense: somewhere you could travel into your own past. The usual check is to test a complicated function at every point of space. We show that a small matrix does the job. It's built from the charges, the positions and the constants at infinity, and its eigenvalues give the answer.

## What we show

It's for the STU model and its close relatives (duality group SL(2) × SO(2,m)), at the classical level.

- **If the matrix has no negative eigenvalue, the solution is causal.** Each charge must also pass a simple check of its own, set out in the paper's recipe. Time runs forwards everywhere, with an explicit margin set by the entropies of the black holes.
- **The reverse holds too.** If there are no closed timelike curves and the quartic invariant I4 is positive, the matrix has no negative eigenvalue. This needs a mild condition at centres without a horizon.
- **One point tests a whole family.** Causality can't be lost part-way along a connected set of solutions. Manschot, Pioline and Sen expected something close to this in 2011.
- **Entropies.** When black holes can be brought together through causal solutions, their entropies add up to no more than that of the combined black hole. Denef suggested this, and Sen noted in 2011 that there was "no direct proof".
- **A 2017 conjecture.** Avila, Ramírez and Ruipérez conjectured this kind of test for smooth five-dimensional solutions. We prove it for Abelian fields, with two added conditions that rule out degenerate metrics, if "no closed timelike curves" is meant literally. They test for them with I4 ≥ 0 alone, and for that reading one direction is still open for three or more centres.
- **Black holes in five dimensions.** The matrix also decides causality for five-dimensional solutions with horizons. Breunhölder and Lucietti called a related question "an important technical problem" in 2017. Our condition uses the positions too, so it doesn't show that their own constraints are enough.

## What isn't ours

- The matrix for bubbles, the conjecture and the proof for two centres are from [1709.03985](https://arxiv.org/abs/1709.03985).
- S. Kang proved the causal bound for one three-centre family before this, in a version dated 27 December 2026 ([Zenodo 25689429](https://zenodo.org/records/25689429)). The trick of turning space inside out about a point is there, and so is the form of the rotation term we use.
- Bena and Warner contracted the bubble equations in 2007. Gaasbeek had a two-way test and the entropy result for two scaling centres in 2012. We couldn't find a copy of his 2007 thesis.

For the general matrix, the complex kernel, the energy identity and the proof that causality is constant on components, we found no earlier example. We searched on 30 December 2026. [PRIOR-WORK.md](../../../explorations/go-for-gold/bubbles/PRIOR-WORK.md) and [PRIOR-WORK-2.md](../../../explorations/go-for-gold/bubbles/PRIOR-WORK-2.md) have the details and the gaps.

## How it was checked

- [One AI referee](../../../explorations/go-for-gold/bubbles/REFEREE-EXTEND.md) redid the proofs with its own code. It found circular reasoning in one of them, and some overclaims. They're fixed here.
- [Another agent](../../../explorations/go-for-gold/bubbles/blind/BLIND.md) was told the candidate criterion and the notation, and asked if it was true or false. It wasn't told that we believed it, and it didn't see our proofs. It proved both directions with the same kernel and identity, under narrower conditions, and found no mismatch in 1,863 solutions. It defined "regular" by the time function, so it didn't check the step that starts from closed timelike curves. Nobody has refereed its proof.
- Two more referees checked the earlier five-dimensional results.
- [A second referee](reviews/referee-1.md) read the finished draft before seeing any notes, and redid every proof. It found no wrong step in the theorems, but asked for seven fixes, made here. The recipe could have passed a bad solution, and one argument was incomplete.
- **Written by the second referee, then rederived by the lead agent and a [final reader](reviews/final-read.md):** the proof for the case where I4 touches zero, a weaker condition at centres without a horizon, and the corollary on five-dimensional black holes.
- No specialist has checked any of it.

## What it doesn't show

- I4 > 0 on its own might be enough to force a positive matrix. That's a conjecture. No counterexample turned up in about 41,000 random cases.
- It doesn't cover non-Abelian fields or other cubic models. For N = 4 supergravity it gives one direction only.
- It doesn't say which charges can bind. You need positions that already solve Denef's equations.
- It doesn't prove the split attractor conjecture.

## Check it yourself

- `python3 check.py` needs only numpy and takes a few seconds. It runs the worked example, tests the formulas against the usual ones, and compares the matrix with sampled values of I4 − |ω|² on 200 random solutions. `report(G, h, X)` tests your own solution.
- `bash build.sh` rebuilds the PDF. It needs LaTeX.

## What it leaves open

- Does I4 > 0 alone force the matrix to be positive?
- Which charges allow a positive matrix at some solution of Denef's equations? Is a component causal exactly when a flow tree ends in it?
- Do scaling solutions made of real black holes mostly fail the test?
- How large can |ω|²/I4 get? The most we've seen in five-dimensional solutions with a positive matrix is 0.2136.
- Is there a matrix for other models or for non-Abelian fields, and does the converse hold for N = 4?
