# How tightly can a gas cloud be packed?

Andrew Lee Ward · 26 December 2026 · AI-assisted working paper for external review

[Gravity 11 (PDF)](how-tightly-can-a-gas-cloud-be-packed.pdf)

Stars form when cold clouds of gas collapse. If all the gas is at one temperature, we've known since the 1950s how tightly a cloud can be packed before it goes. We prove that changing the pressure law doesn't help, as long as packing is measured against the fastest sound in the cloud. If pressure depends only on density, sound never travels faster than `s` in a round, still cloud, and the cloud can survive a small squeeze, then `GM/(R s²)` is at most 2.4345.

The main proof is by hand. An extension to layered gas uses a computer for two inequalities in one variable.

**Experts would expect this answer.** It's the weak-gravity end of a 2018 conjecture about neutron stars. We found no earlier proof. A nearby limit that ignores stability was [proved first by Cabrera Iglesias](https://zenodo.org/records/23740962).

**No specialist has checked this.** It leaves out spin, turbulence and magnetic fields, which all help to hold real clouds up.

## Check it

| What | Where |
| --- | --- |
| The paper's source and figure | `clouds.tex`, `plots.py` |
| The proofs, in more detail | [PROOF.md](../../../explorations/critical-cloud/PROOF.md) and [STRONGER.md](../../../explorations/critical-cloud/STRONGER.md) |
| Algebra and 5,000 random clouds (about 10 seconds) | [verify.py](../../../explorations/critical-cloud/scripts/verify.py) |
| The computer step of Theorem 3 (about 15 seconds) | [certify.py](../../../explorations/critical-cloud/scripts/certify.py) |
| What the reviewers found, and a second proof | [reviews](../../../explorations/critical-cloud/reviews) |

## What to try to break

1. **Equation (5).** Softness pushes one way only, because `Y² + 3Y + 4` is never zero. The whole proof turns on it.
2. **Step 3**, the test for instability, when the gas is very soft at the centre.
3. **The expansion in Section 4**, which the computer step relies on.

One stable cloud above 2.4345 would show that something is wrong.
