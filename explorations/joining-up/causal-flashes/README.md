# Can causal flashes keep empty space quiet?

**27 December 2026. AI work, lowest order only. Not refereed. No specialist has checked it. It doesn't meet the project's bar.** This is D65, the largest gap in [the no-entangling theorem](../no-entangling/README.md).

## The short answer

**Yes, but fast matter pays for it.** We built a model of two free fields whose random kicks hit both kinds of matter at once. It's local and causal, and it can't entangle them. The average pull and the pusher's drag obey relativity exactly. Empty space glows at a finite rate. So causality alone doesn't close the gap.

**There's always a price.** In any model of this kind, matter must be heated or disturbed more the faster it moves, *as measured in its own frame*. The rate must grow faster than its boost squared (boost is energy divided by rest energy). So relativity still fails, in the noise that matter feels.

**Sometimes causality does forbid it:** if the matter that pushes is massless, like light, or if flashes can look back over only a bounded region.

## How the model works

A flash looks at species 2 in the recent past, then gives species 1 a push. To keep empty space quiet, flashes in fast frames are rarer and more violent. That trick was [known here](../no-entangling/joint-kicks/README.md) for whole wave packets. The worry was that a local test must go off sometimes even when nothing is there.

It must, but **the longer a flash looks back, the rarer the false alarms**, if the pushing matter has a mass. Massless waves leave at the speed of light and never return, so looking back doesn't help at all.

## What we claim

| Claim | Status |
| --- | --- |
| A local, causal model that can't entangle, with a relativistic pull and drag and a finite glow | PROVED at lowest order ([section 3](PROOF.md#3-a-causal-flash-model-with-a-finite-glow)). Totals NUMERICAL |
| Finite glow needs heat plus damage that grows faster than boost squared, or cubed if the energy is finite too. Our model shows that these powers are the best possible | PROVED at lowest order ([section 4](PROOF.md#4-the-price)) |
| No finite glow if the pull is a true average force on everything, and matter's loss of coherence is relativistic | PROVED at lowest order |
| No finite glow for a massless pusher, if the law is relativistic event by event | PROVED at lowest order ([section 5](PROOF.md#5-when-causality-does-forbid-it)) |
| No finite glow if each flash fits a fixed region in its own frame and pulls equally | PROVED at lowest order |

**What we assume.** Each kick is an operation on species 2 times an operation on species 1. The pull on a packet is made nearby. The model has free fields, with the pusher more than twice as heavy as the receiver.

## What it does to the main theorem

- **The theorem still needs its assumption about kicks.** "One species at a time" can't be swapped for "causal".
- **It can be swapped for something physical.** Joint kicks are allowed if the heat that matter causes, and the coherence it loses, are also the same at every speed.
- **So the choice is sharper.** Gravity that can't entangle, built from product kicks, needs one of these:
  - a glow without limit
  - a law with a rest frame, either in the average pull or in what fast matter suffers
  - a breach of causality, or kicks that aren't local.

## What's weak

- **What counts as "the average law".** In our model the pull is relativistic and the heat isn't. If you count the heat as part of the average law, the model fails, and the second claim is the answer.
- **It isn't gravity yet.** The source is a field, not energy. With energy as the source, matter at rest seems to heat its surroundings without limit. (Sketch only.)
- **The pull makes pairs.** It isn't a force on matter that's already there.
- **Lowest order only.** Causality is argued, not proved, if someone acts mid-flash.
- **We made only a short search.** We found no earlier example of a causal relativistic model like this, but the step about looking back is probably known.

## What it leaves open

- Can flashes with *energy* as their source keep both empty space and slow matter quiet?
- Is there a causal model with a true average force on matter already there?
- How bright must a flash model be, given how little fast matter such as cosmic rays is heated? The growth faster than boost squared makes this testable in principle.
- Does the massless result hold when only the total law is relativistic, not each event?

**What would change our mind:** a mistake in [the causality check or Lemma 4](PROOF.md#3-a-causal-flash-model-with-a-finite-glow), or a product-kick model with finite glow and bounded heat and damage.

## How it was checked

The three inequalities were tested on thousands of random and hostile cases. The model's algebra was checked with full matrices. Its sums over speed were done in two ways, and so was the look-back test. The proofs were written by the agent that found them. **A fresh referee is the next step.**

## Files

[Proof](PROOF.md) · [Dead ends](DEAD-ENDS.md) · `scripts/`: `inequalities.py`, `flash_model.py`, `look_back.py` (about a minute and a half in all, output beside each)
