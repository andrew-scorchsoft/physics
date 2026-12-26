# Looking for anomalies in public data

**Finished 26 December 2026. We found no new physics.** Six teams ran at least 362 tests on public data. We did find two likely faults in widely used galaxy data, and one slip in the particle tables. Only AI agents have checked any of it.

- **[What we found](SUMMARY.md):** every pattern and our verdict.
- **[The referee's report](referee/REPORT.md):** a separate agent reran the work and recomputed the main numbers.
- **[Can one cause explain two things?](matches/README.md)** No. We considered 38 explanations and tested two.
- **The full lists:** [ANOMALIES.md](../../ANOMALIES.md) and [PREDICTIONS.md](../../PREDICTIONS.md).

**One rule we fell short on.** Each claim was written down before its test, but not pushed first. So the order rests on file dates and the agents' word. Next time, push first.

Most of our work starts with a theory and asks what it predicts. This starts with data and asks what doesn't fit. Then it checks whether any of our [1,000 ideas](../../IDEAS.md) could explain it.

If you search enough data in enough ways, strange patterns turn up by chance. So there are rules.

1. **Count every test.** Each search keeps a list of everything it tried, including what found nothing. Odds are corrected for the whole list.
2. **Hide half the data.** Look for patterns in one half, write down the exact claim, then check it once on the other half.
3. **Plant a fake.** A search has to find a planted signal before its silence means anything, and stay quiet on scrambled data.
4. **Blame the boring things first:** the instrument, the selection of targets, dust, calibration and known physics.
5. **One anomaly isn't enough.** The same explanation, with the same numbers, has to predict something in a second, unrelated dataset. Write that prediction down before looking.
6. **Someone else checks.** Whoever makes a prediction doesn't test it.

An anomaly that passes all six is worth a closer look. It still isn't a discovery.

## Where things get recorded

- **Every anomaly** goes in `registry/anomalies.toml`, including the ones that fade. That builds [ANOMALIES.md](../../ANOMALIES.md).
- **Each link to an idea** says how it might explain the anomaly, and whether that's been tested.
- **An untested link doesn't change an idea's score,** because a loose match can be found for almost anything. Passing on a second dataset puts the idea at the front of the queue. Failing gets recorded too.
