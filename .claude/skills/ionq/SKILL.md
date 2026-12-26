---
name: ionq
description: Quote, simulate and run circuits on IonQ's quantum computers. Use for anything that needs real quantum hardware, a price or credit estimate for it, IonQ's noisy simulator, or the results of an IonQ job. Always quote before spending.
---

# Running circuits on IonQ

Checked on 26 December 2026 against IonQ's documentation, its free price estimator and one account. Prices and machines change, so run `status` and `quote` again each time.

## Rules

1. **Never spend without a yes to an exact quote.** Tell the user the credits, the dollars, the machine, and the number of circuits and shots. Wait for their answer. A yes to one quote doesn't cover a bigger one, a repeat or a rerun.
2. **Go in this order:** `sim`, then `sim --noise`, then `quote`, then `dryrun`, then ask, then `run`. All but the last are free.
3. **Testing a prediction?** Commit and push it, with the analysis plan and the exact circuits, before `run`. Keep every result, including failures.
4. **Never print the API key**, or put it in a file, a command or the chat.
5. A sent job can't be taken back once it has run. Queued jobs can be cancelled.

## Commands

```bash
python .claude/skills/ionq/ionq.py status
python .claude/skills/ionq/ionq.py sim circuits.json --shots 100 --noise forte-enterprise-1
python .claude/skills/ionq/ionq.py quote circuits.json --shots 1
python .claude/skills/ionq/ionq.py dryrun circuits.json --shots 1
python .claude/skills/ionq/ionq.py run circuits.json --shots 1 --max-credits 20 --approved "Andrew, 26 December 2026"
python .claude/skills/ionq/ionq.py fetch circuits.run.jobs.json
```

`run` refuses to send anything unless it has both a limit and a note of who approved it, and the fresh quote is under the limit. Job numbers are saved after each job is sent, so a lost session can still `fetch` paid results. Commit that file straight away.

## What it costs

- **Credits are $5 each**, before any tax. The smallest purchase is 25 credits ($125) and they last 365 days.
- **You pay for machine time:** 0.238889 credits a second, or about $1.19. So 25 credits buy about 105 seconds.
- **Two-qubit gates cost most.** Measured with the estimator at 20 qubits, 60 one-qubit gates and 40 two-qubit gates:

| Shots per circuit | 1 | 2 | 5 | 10 | 100 | 1,000 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Credits | 0.25 | 0.17 | 0.24 | 0.38 | 2.76 | 21.0 |
| Dollars | 1.23 | 0.83 | 1.22 | 1.89 | 13.81 | 104.94 |

- **Many circuits cost far more than many shots.** Each circuit carries roughly 0.1 to 0.2 credits of set-up. The estimator really does price 2 shots below 1. We don't know whether the bill follows.
- At 100 shots, going from 40 to 80 two-qubit gates takes 2.76 credits to 4.84. Going from 60 to 240 one-qubit gates only takes it to 3.31. The number of qubits hardly matters.
- IonQ says that estimates aren't binding. Credits are held when a job is sent, charged when it runs, and released if it fails or is cancelled.
- Accounts billed by the gate have a minimum charge per circuit. This one is billed by the second, and the estimator shows no such minimum.
- **Simulators and dry runs are free.**

## Limits

- **36 qubits** on Forte Enterprise, and any two can be linked directly. The free simulators stop at 29.
- **The estimator doesn't check your circuit.** It happily priced 37 qubits. A dry run does check.
- **Up to 1,000,000 shots** a job. A multi-circuit job takes up to 5,000 circuits and 150,000 gates.
- **Error correction for averages ("debiasing")** switches itself on at 500 shots or more. The tool turns it off, because it changes what a single shot means.
- **Gates run one at a time**, about 0.65 ms for each two-qubit gate, and qubits forget their phase in about a second. So long circuits lose more than the gate errors suggest. We inferred "one at a time" from published timings and Forte's design, so check it if it matters.
- **Ordinary gates get recompiled.** IonQ may merge or cancel them. If the exact circuit matters, use native gates.
- **Queues vary a lot.** On 26 December 2026 the average wait was 17 hours on Forte Enterprise 1, but the estimator predicted about 2 minutes for a small job of ours. `quote` shows the prediction. Results may come after a session ends, so commit the jobs file.
- IonQ says that its noise model is only a rough guide to the real machine.

## Setting up

- **Key.** This environment has a network secret for `api.ionq.co`, which adds the key to requests by itself. The tool also reads `IONQ_API_KEY` if it's set. In a new environment, ask for the key with the `request_credential` tool: header `Authorization`, prefix `apiKey`.
- **Switch the machine on.** "Project does not have ... enabled" means that someone must go to [Projects](https://cloud.ionq.com/projects), open the project's settings, then QPU Targets, and turn it on. Even dry runs need this.
- **Budget.** The project needs a budget above zero. Set it to the most you're willing to spend, as a second safety net.
- **Buying credits** is done by an account admin on the Spend page. The API key can't buy credits or show the balance.

## Sources

[Cost and usage](https://docs.ionq.com/guides/billing-and-usage/job-cost-and-usage.md) · [Buying credits](https://docs.ionq.com/guides/billing-and-usage/working-with-payg-credits.md) · [Machines](https://docs.ionq.com/user-manual/backends.md) · [Noise models](https://docs.ionq.com/features/simulation-with-noise-models.md) · [Creating jobs](https://docs.ionq.com/api-reference/v0.4/jobs/create-job.md) · [Full index](https://docs.ionq.com/llms.txt)
