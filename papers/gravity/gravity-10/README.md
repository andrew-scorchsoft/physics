# The most compact stable star is made of the stiffest matter

Andrew Lee Ward · 26 December 2026, wording revised 28 December · Working paper written by AI

[Gravity 10 (PDF)](the-most-compact-stable-star.pdf) · [On Zenodo, as a working paper](https://doi.org/10.5281/zenodo.25712953)

How tightly can a star be packed before it collapses? In 2018 [Urbano and Veermäe](https://arxiv.org/abs/1810.07137) conjectured a simple rule. Whatever limit you put on the speed of sound, the most compact stable star is made of the stiffest matter that limit allows. We have a computer-assisted proof for every limit up to the speed of light.

Read backwards, a star's size and mass give a minimum speed of sound inside it. For the heavy pulsar PSR J0740+6620 it's about half the speed of light, taking the measured central values, ignoring its spin and assuming any phase change is fast.

**Yukie Maeda got to the light-speed case first**, with [much the same main ideas](https://zenodo.org/records/25660854). What we add is every other limit. Our [G08](../gravity-08) had done one third only.

**No person has checked this proof.** AI systems (Claude, OpenAI's models or both) developed the argument, wrote the code and the paper, and did the checking. The checkers were all AI, so they may share blind spots. Andrew chose the questions and steered the work. The proof covers stars that don't rotate, made of a perfect fluid, whose phase changes are fast. We couldn't open Hartle's 1978 review, which may cover some of this ground.

## Check it

| What | Where |
| --- | --- |
| The paper's source and figures | `stiffest.tex`, `plots.py` |
| The hand proof, in more detail | [PROOF.md](../../../explorations/all-caps/PROOF.md) |
| First program (about 90 seconds) | [certificate](../../../explorations/all-caps/certificate): `bash run.sh` |
| Second program, by a separate AI agent with different software (about 25 minutes, needs CAPD) | [certificate/rebuild](../../../explorations/all-caps/certificate/rebuild) |
| The limit for any speed of sound | [curve.py](../../../explorations/all-caps/scripts/curve.py): `python curve.py 0.245` turns a compactness into a speed |
| What the reviewers found | [reviews](../../../explorations/all-caps/reviews) |

## What to try to break

1. **Lemma 7**, on how the comparison ends. It carries the argument from the centre to the surface.
2. **Lemmas 5 and 6**, where softness only ever pushes one way.
3. **The programs.** The theorem needs only one of them to be right.

One stable star above the curve would show that something is wrong.
