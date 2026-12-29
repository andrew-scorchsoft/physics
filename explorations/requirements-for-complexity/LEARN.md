# A checkable learner and a sensor that can fail

D212 · Supplement to the original design, after the channel-only checks. P32 is separate. No other session's result was used to pick this task.

The simple intercept in the freeze admits a one-bit latch per channel. Even the more demanding version below is a specialised transducer. Passing either cannot certify a general scientific observer. Here is what the stronger one does buy.

## Protocol

Set d = k/2. Each bank has its own fresh uniform d-bit coefficient vector m. For binary input x the output at position i is

    y_i = m_i XOR (x_i AND m_(i−1)),   m_0 = 0,   i = 1,...,d.

Before updating, predict on the training x from the previous estimate (initially zero). Then receive its full label. Learn m by solving from left to right. At the earliest coefficient change the old prediction is necessarily wrong. Record the mismatch and replace the estimate before the scored query. The partner receives a separately drawn labelled example from the same rule and learns its own checking vector. No verifier can send anything back until both banks have committed. Only a public specified training law, fresh examples and challenges are supplied. The environment that creates labels is a paid part of the test harness. It does not supply query labels before commitment.

In a separate observation channel each input lane has routes 0 and 1. The environment secretly sets a fresh bit g per lane. Route g transmits a bit and the other always returns zero. The learner sends one pilot 1 on route 1. Its ordinary return is g. Store the own coefficients, checking coefficients and calibration bits using independent repetition across the noisy cut. Clear all accessible training inputs and pilot returns outside these blocks. After storage let an intervention mask s swap the connectors, so that the live address is g XOR s. Announce s, never g. Predict which route will fail before reading any new data. Route the new x only through the predicted live address, commit the output, then exchange the outputs and have the partner verify them at the true public query (available to the checker after commitment). Reveal both alarm bits. An incorrect route forecast counts as a failure even if x was zero. The two predicted response probabilities for a unit probe are a permutation of (0,1), so a binary forced-route experiment can check them directly.

The score requires both route forecasts, rule answers and honest verification at all epochs. Previous-model misses on training are diagnostic, outside that score. A checker receives an independent example **conditional on the rule**. It has independent memory faults but can share a faulty label source. Arbitrary sabotage of both copies is outside the test.

## Additional frozen test, before implementation or data

No random seed or parameter fitting. Use d = 1, 2, 4 and a held-out non-power d = 7. Exhaust every d-bit m and query x at bank A, in integer order, bits least significant first. At bank B use the bitwise complement of m and of x within d bits. Each trial starts from the complementary previous model, so both learners must detect an error. At each bank take the local training input equal to the local query rotated one place to the left, the checker's example at its complement. These are deterministic stress cases, not the independent deployment distribution. Use local g equal to local m XOR local x and repeat for both all-zero and all-one s. Add one separate two-epoch trace at d=2 with (m,x) at A equal to (1,2) then (3,1), start both models at zero, carry the decoded state, use s=0 then all ones. All other prescriptions are unchanged.

Use three copies per logical bit, flipping one position (lane index modulo three, zero based) in every triple. Compare with two separate negative controls on every trial. Toggle just the first bit of A's transmitted answer after commitment. Separately replace A's first own coefficient fault by two flips, leaving checkers intact. Predictions and exact failure thresholds in the P32 entry. All trials test finite logic. The scalable witness uses the longer code in WORLDS.md.
