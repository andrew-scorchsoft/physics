# The most compact gas cloud that can hold itself up

Working notes for [D11](../../DIRECTIONS.md#d11). Written by an AI and checked only by other AIs. No physicist has looked at it. The finished paper is [G11](../../papers/gravity/gravity-11).

## The question

Stars form when cold clouds of gas collapse. How tightly can a cloud be packed before it must?

Bonnor and Ebert answered this in the 1950s for gas at one temperature. Real clouds are messier. They can be warmer outside than in, layered, or change phase. Could some clever arrangement hold up a tighter cloud?

## The answer

**No.** Suppose sound never travels faster than `s` anywhere in a round, still cloud of mass `M` and radius `R`. If the cloud can survive a small squeeze, then

```text
G M / (R s²)  ≤  2.4345
```

Only the critical Bonnor-Ebert cloud reaches the limit. For molecular gas that stays at 10 K, it's about 20 Suns of gas for each parsec of radius.

| Statement | Status | Checked |
| --- | --- | --- |
| **Theorem 1.** The limit above, when gas follows one pressure curve | PROVED by hand | Two AI referees, 5,000 random clouds, a search of 15.9 million layered clouds, and a third agent who was given only the question and found the same limit with its own proof |
| **Theorem 2.** No cloud in balance passes 2.5176, stable or not, and the Bonnor-Ebert mass is the largest | KNOWN in substance | We prove it for clouds with density jumps too. See [who had it first](LITERATURE.md) |
| **Theorem 3.** The same limit for layers of different gas, and for matter that converts at once or not at all when squeezed. Here `s` must cap both how the cloud is built and how it responds | PROVED, with a computer checking two inequalities | One AI referee re-derived it and rebuilt the computer step with other software. Two more checked the repairs. [Proof](STRONGER.md) |

## Why it's true

Compare any cloud with the one-temperature cloud that has the same packing `Gm/(r s²)` at some depth. Softer gas always falls behind in density, so its mass is less spread out. That makes it lose stability at a lower packing, never a higher one.

The awkward part is that softness changes both the cloud and the way it wobbles. We use two measures of the wobble in which softness cancels out. What's left comes down to `Y² + 3Y + 4` being positive, which it always is.

The full argument is in [PROOF.md](PROOF.md).

## What's ours and what isn't

We found no earlier proof of Theorem 1, searching arXiv, Zenodo, OpenAlex, Crossref, ADS and the web on 26 December 2026. It's the weak-gravity end of a conjecture by [Urbano and Veermäe](https://arxiv.org/abs/1810.07137), so the answer won't surprise anyone in the field. Theorem 2 belongs largely to Cabrera Iglesias. Yukie Maeda used an approach close to our Theorem 3 on relativistic stars before us. We could have missed something in the maths literature on the Gelfand problem. [Details](LITERATURE.md).

## What it doesn't cover

Real clouds spin, stir and carry magnetic fields, and all three help to hold them up. The limit counts only gas pressure. So a cloud above it isn't a contradiction. It's either collapsing or being held up by something else.

## Read more

- [Who checked it, and what they found](reviews)
- [What didn't work](DEAD-ENDS.md)
- [The log](LOG.md)
- To rerun the checks: `python scripts/verify.py` (about 10 seconds) and `python scripts/certify.py` (about 35 seconds)
