# Design freeze, 29 December 2026

D212. Written before using the other sessions' work, proving the claim or running trials. The external brief supplied the comparison classes, shared gate, untimed geometry question and sensor intervention. The earlier D123 warned about protected stores. The following is our independent test, informed by the coding screen. No geometric cost, speed, conserved quantity or critical parameter enters the score.

## Two tests and a stricter version

Use even k growing through powers of two, T = k^a epochs (round up, fixed a ≥ 0, default 1). N counts binary locations including scratch, controller, wires in flight and support when internalised. Count layout and program bits separately. One epoch has a preparation, one noisy storage interval, a simultaneous response deadline and a verification phase. This order and repeated reset opportunities are supplied. Charge all k answers per epoch jointly, probability of even one wrong answer or miss over the run at most 0.1. Compare per-answer loss separately. Demand at least constant aggregate fresh throughput per parallel gate tick and polynomial size and horizon. No real parameter of growing precision.

1. Retain a uniform independent k-bit challenge through the interval. After it, apply a fresh independent bit mask by XOR and deliver each result at its own port. Neither the challenge nor the correct answer may remain on an uncharged wire.
2. Learn fresh labelled Boolean rules in two banks, each with k/2 features. For feature i the target is x XOR m_i with independently changing intercepts. Recover the intercept from an example, then predict at a fresh input after storage. Swap predictions and check with independently held examples at the partner after commitments. At a change, make a trial with the previous model, observe the labels and repair before the scored query. Change a sensor's access without telling the learner. Demand a prediction of what it will miss and effective rerouting, and compare prediction of a second device. A one-step echo, a delegating relay or a pilot lamp alone is a failed definition of a sophisticated learner. Charge any spare, pilot and other copy. A partner must have no path back before commitment or count it in the read budget.
3. Challenge the simple rule with a growing family of nontrivial feature mixes and a separate self-calibration trial. No inference of consciousness or open-ended science. Test design, fault tolerance and production from a distribution separately.

## Quantified conjecture for the simultaneous storage cut

For every fixed 0 < p < 1, 0 ≤ β < 1 and a ≥ 0, for every uniform family passing test 1 with T epochs and at most floor(βk) noiseless bits passed across each interval, let L bound the sum over output bits of the numbers of distinct noisy binary cells in their respective input sets per epoch. Sets may overlap arbitrarily, fixed before seeing the fresh message or faults. Encode jointly without restriction. Independently erase each cell with probability p, retaining the erasure flag. Every use of a cell sees the same realised value. Decoders may access all protected bits. No other cross-interval state dependent on the message. Conjecture

    liminf L / (k ln(kT)) ≥ (1−β) / ln(1/p).

Seek the sharp analogue for independent bit flips with p < 1/2. Cost is dependency count at the cut. Test whether storage size, actual reads, reset cost, gate count or geometric separation can replace it. Try concentrated fan-out, global parity, a shared decoder, common outages, hidden schedule bits, correlated preparation and a fast adaptive retry before accepting any bound. A viable family below the constant kills the conjecture. A published general theorem kills priority.

## Worlds and failure tests

Compare reversible Boolean permutations with explicit tapes, irreversible resetting machines, basis-preserving quantum realisations, and full mixing. Examine geometrically free matchings, trees, expanders and dense weak gates. Hold layout and precision accounting fixed. Challenge inaccessible distinctions with one extra, priced intervention. Isolate an ideal store, a common broadcaster and hidden shared loss. Drop a conclusion if a controller, external schedule, prepared support, paid gate or measurement supplies it. Explicitly vary the order of limits and the ensemble.

## Frozen computational checks

No sampling, seeds or tuning. For independent erasure use p = 1/4, for flips p = 1/8. On k = 2,4,8, T = 1,k, r = 1,3,5 identical copies per bit, plus held-out k = 6, T = 3, r = 7, predict exact all-correct probability (1−e)^(kT), with e = p^r/2 for erasure (fair independent fallback), and e the strict binomial majority tail for flips. A common outage per epoch deleting all banks with probability p predicts (1−p+p 2^(−k))^T. Perfect isolated retention gives 1 with local delivery and 2^(−kT) at disconnected uninformed peers. 

Independent family to stress arbitrary overlap. For each k = 2,3,5, one cell stores m_1 and k−1 cells store m_1 XOR m_i. Independent erasures p = 1/4. Port 1 reads the hub, each other port reads the hub and its own cell, fresh independent guesses on any missing operand (guess the whole output). Predict per-epoch success p 2^(−k) + (1−p)(1−p/2)^(k−1). In every case any nonzero exact discrepancy fails. A separate tester must enumerate channel outcomes, avoiding these formulae for the observed side. All are checks of finite instances only.
