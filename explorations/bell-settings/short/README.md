# D50 · How much information must Bell settings share?

27 December 2026 · AI-assisted research. [Foundations 03](../../../papers/foundations/foundations-03/shared-settings.pdf) collects the main arguments. No external specialist has checked them.

**Answer to D50 — No.** Take one collective test on $n$ Bell pairs. The two instructions sent to the laboratories can be correlated with each other. They remain independent of the devices. We ask for $n-o(n)$ bits of average evidence against the best local explanation, keeping all trials.

* The information shared by the instructions must grow faster than $n$. This rules out every fixed number of bits per pair on either side. More private randomness cannot make up the shortfall.
* Knowing one instruction can leave at most $n$ bits of uncertainty about the other in a family achieving this rate. This construction relies on [F01, Theorem 10](../../../papers/foundations/foundations-01/conspiracy.tex). The obstruction above stands without it.
* The stronger general statement uses entanglement of formation $S$. At deficit $\Delta=S-E=o(S)$ the shared cost is $\Omega(S^2/(\Delta+1))$. This includes finite-dimensional mixed states of arbitrarily large rank.
* For games, keeping both win guarantees of the standard Khot–Vishnoi example requires at least $2^{\Omega(n^2/\log n)}$ questions per side at the same Bell-pair budget. A large ratio of biases measures something different.

## Why the lower bound works

Imagine a walk alternating between the two labs' questions, carrying a possible answer at each stop. It is a mathematical comparison. Nobody performs incompatible measurements on a physical system in sequence. A matrix calculation keeps track of phases and relates one step to the overlap at the ends of a long walk. A local model tries to agree on the starting question using shared randomness. The proof pays for selecting useful walks, including rare ones. Reversing the path moves the cost from the size of one question list to how much information two adjacent questions share.

## Evidence and review trail

| File | What to check |
| --- | --- |
| [Plan](PLAN.md), [initial search](PRIOR.md), [computer science search](PRIOR-TCS.md), [final search](FINAL-SEARCH.md) | Decision tests, precedents and residual priority uncertainty. |
| [Main proof](PROOF.md), [shared information](SHARED.md) | Weighted paths, local simulation, reversal, and the distinct conditional entropy result. |
| [General states](STATES.md), [stronger bound (C)](REVIEW-STATES.md), [independent constant check](CONSTANT-CHECK.md) | The progression from rank to entropy to a constant additive cost. The last two notes answer the question at the end of STATES. |
| [Flat changes of basis](FLAT.md) | A separate derivation given the question alone, with a sharper constant in its restricted class. A stabiliser basis here is a joint eigenbasis of one maximal commuting Pauli group. |
| [First review](REVIEW.md), [second review](REVIEW-2.md), [manuscript review](MANUSCRIPT-REVIEW.md) | Independent rederivations and attempts to falsify the claims. The initial manuscript received wording and cross-reference corrections. The constant bound in §9 was checked separately. |
| [Finite checks](check_path.py) | Run `OPENBLAS_NUM_THREADS=1 python explorations/bell-settings/short/check_path.py` from the repository root with NumPy. Direct path sums and a complex matrix computation check inequalities for 60 synthetic examples. A separate reviewer tested 96 more. These checks do not certify a proof. |

## Failed approaches and limits

* **FALSE.** Replacing the question count in the exponentially small win conclusion with Shannon entropy fails. A rare active block gives the [counterexample](REVIEW.md). This leaves the average evidence bound intact.
* Deleting all small matrix entries is unsafe. A small mean squared error does not control the operator norm of the deleted matrix. The general proof avoids multiplying these truncated changes of basis.
* The result is an upper bound on distributions, with no specific state preparation or noise model for an apparatus. It gives no fresh numerical forecast for an experiment. [P12](../../../PREDICTIONS.md#p12) concerns a particular noisy device and a different question.

## What remains open

[D99](../../../DIRECTIONS.md#d99) asks whether a logarithmic deficit is attainable at the necessary shared cost. F01 gives a sublinear deficit on much larger question alphabets. No claim of practical near-optimality follows.
