# Can one simple group hold gravity, the forces and three families, with normal spins?

**Only two groups are left: Spin(3,11) and Spin(7,7).** Matter comes in three near-copies called families. Some physicists hope a single symmetry group holds gravity's Lorentz symmetry, the other forces and all the matter. We ask that every force carrier has whole-number spin, as all known ones do, and that the group's anomaly cancels. Then every other simple group gives an even number of families, or none. Three is odd.

*27 December 2026. One AI agent did this. The proof is in [PROOF.md](PROOF.md). **Nobody else has checked it, human or AI.** It hasn't met this project's bar for a breakthrough.*

## The result

| Status | Claim |
| --- | --- |
| **PROVED**, unrefereed | For SL(n,C), SL(n,R) and SL(n/2,H), with matter multiplets of any size, the number of families is even. Assumptions below. |
| **PROVED**, unrefereed, given R29 and R88 | So an odd number of families needs Spin(3,11) or Spin(7,7). |
| **PROVED**, given R29 | In those two, three families means three net copies of the same 64-component spinor. Each has its own right-handed neutrino. (With only the Standard Model or SU(5) unbroken, this needs every multiplet to have fewer than 10^32 components.) |
| **KNOWN** | An ordinary kinetic term for the internal forces gives ghosts in Spin(7,7) but not Spin(3,11) ([0909.4537](https://arxiv.org/abs/0909.4537)). Add that, and Spin(3,11) is the only one left. |

**Assumptions.** Four dimensions. Finite multiplets. Lorentz and Standard Model symmetry unbroken inside the group. No unpaired matter except families. All force carriers have whole-number spin. The cubic anomaly of the big group cancels.

**Both of the last two are needed.** Without the spin rule, SL(12,C) has a three-family set (R87). Without the anomaly rule, three copies of the 32 of SL(32,C) work.

## What each earlier result gives

- **R29** leaves only p + q = 14 among real rotation groups, with an even number of families in Spin(1,13) and Spin(5,9).
- **R88** leaves only SO(14,C) among complex rotation groups. The spin rule makes its number even.
- **R87** left the SL groups open. It ruled out three families only for multiplets of rank two or less. The new theorem closes that at every rank. It answers our own open question T17-107.

## Why it works

If force carriers have whole-number spin, a full turn has to commute with the whole group. Each multiplet then has one kind of spin. Take a special Lorentz element, a half turn on right-handed spinors that leaves left-handed ones alone. On half-integer-spin multiplets its trace is always even. Half that trace, taken mod 2, is fixed by the multiplet's anomaly. The same half trace counts families mod 2. So if the anomaly is zero, the number of families is even.

## Who might use it

People building unified models with gravity.

- SL(2N,C) models (Chkareuli, [2511.19210](https://arxiv.org/abs/2511.19210)) can't get three families from complete, anomaly-free multiplets with Lorentz x SU(N) embedded in the usual way. His own model gets round this: its quarks and leptons are composite, and its right-handed composites fill only SU(5) x SU(3) multiplets.
- It supports the choice of SO(3,11) (Nesti and Percacci) and SO(7,7) (Maiezza and Nesti, [2111.11076](https://arxiv.org/abs/2111.11076)).
- It doesn't explain why there are three. In the groups that are left, three is put in by hand.

**What we'd see.** Nothing distinctive. Three right-handed neutrinos and the usual SO(10) relations between couplings come with the groups that are left, but ordinary SO(10) says the same.

## Limits

- It counts particles. It isn't a working theory. Non-compact groups still have force carriers with negative energy.
- The anomaly rule is a formal condition on the big group. A theory where that group is always broken could avoid it with extra terms.
- It covers simple groups only. Two groups side by side escape.
- One could argue that the spin rule applies only after the big symmetry breaks. Then R87's sets survive.

## Checks

From `scripts/` (needs `python-flint`):

```
python key_lemma.py     # tests the key step on 600 random cases, plain separate code (1 second)
python survey.py 5      # smallest number of families for 20 choices of V, spinor-type matter, rank up to 5
python all_ranks.py 4   # the same with whole-number-spin multiplets allowed, rank up to 4
python check_512.py     # rebuilds one example exactly
```

- Every number found is even. The smallest is 4, in SL(32,C).
- With spinor-type matter only, the smallest is 512. The earlier write-up said 3,584 was the smallest at rank three for that V. That's **FALSE**: `check_512.py` builds an exact set with 512.
- Ignoring the anomaly, odd numbers do appear, so the search can find them.

## What it leaves open

1. Can SL groups with this spin rule give exactly two families? The smallest we found is four.
2. Does the evenness survive if the anomaly is cancelled by extra fields that shift under the group, as strings do it?
3. Is there a two-derivative theory for Spin(3,11) in which the force carriers that mix Lorentz and internal directions do no harm? This is the main obstacle for the only group left, and it isn't new.

See [PRIOR-WORK.md](PRIOR-WORK.md) and [DEAD-ENDS.md](DEAD-ENDS.md).
