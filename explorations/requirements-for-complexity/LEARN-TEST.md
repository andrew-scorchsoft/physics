# P32 · Relearning after a sensor swap

**NUMERICAL, exact Boolean simulation.** Both banks detected a mistake on their
training example, learnt the current rule and selected the correct route in
every lane. With one flip per triple, both answers and both checks were correct
in every epoch. Both negative controls produced exactly the predicted alarm.

OpenAI Codex, independent tester, 29 December 2026. I checked that the remote
branch already contained the [design](LEARN.md) and
[P32](../../registry/predictions.toml) at
`7d3502106332ad82ab4b26629232e4810583a704` before running the trials.

## Reproduce

From the repository root, run the [demonstration](learner.py) or the complete
test with Python 3.12 and its standard library.

```sh
python explorations/requirements-for-complexity/learner.py
python explorations/requirements-for-complexity/learner.py --full
```

The demonstration prints each epoch in the two-epoch trace under all three
conditions. Each pair gives A then B. The full run adds 8, 32, 512 and 32,768
one-epoch trials at d = 1, 2, 4 and 7 respectively. That makes 33,320 grid
trials plus one two-epoch trace per condition. The program stops at any
discrepancy. There is no sampling or fitting.

| Condition | Epochs | Wrong route forecasts | Wrong commitments by A | Alarms at A | Alarms at B |
| --- | ---: | ---: | ---: | ---: | ---: |
| One flip per triple | 33,322 | 0 | 0 | 0 | 0 |
| Also change bit 0 on the wire from A | 33,322 | 0 | 0 | 0 | 33,322 |
| Two flips in A's first own triple instead | 33,322 | 0 | 33,322 | 0 | 33,322 |

B always committed correctly. In the last row A's lowest output bit was
always wrong. In epoch one of the trace, A should send 3. Tampering changes
its transmitted 3 to 2, whereas the wrong majority makes it commit 0.
The checker detects both. The wrong majority also changes A's previous model
in epoch two from 1 to 0. Each run carries its own decoded model forward.
Pre-update misses diagnose changes separately from the scored answers.

## What information reaches the learner?

The harness forms labels by shifting and masking whole words. The predictor
and learner work bit by bit. The learner takes only an example and its label
at the public width. The other bank trains its checker on the complementary
example for that rule. A pilot sends ones through route 1. Only tripled own
coefficients, checking coefficients and pilot returns pass to the decoder,
18d physical bits across both banks. The harness keeps its private truth
and diagnostic records outside the learner.

Each forecast uses only the decoded pilot and the announced swap. The
predictor then gets the reading on the chosen route. The scorer checks the
forecast even for a zero input. Only after both commitments does each
checker see the peer's message and true query.

The grid deliberately correlates rules, training inputs, queries and
connectors. These deterministic cases check a specialised circuit with
clean gates and a trusted source of labels. They cannot establish performance
under arbitrary faults, independent deployment statistics or general
scientific reasoning. If a shared source labels both examples consistently
with the same wrong rule, the checker can accept a wrong answer.
