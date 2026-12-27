# Can one simple group hold gravity, the forces and three families, with normal spins?

**Only two groups can, if we also demand that a number called the "cubic index" is zero.** Matter comes in three near-copies called families. Some physicists hope one symmetry group holds gravity's Lorentz symmetry, the other forces and all the matter. We ask that every force carrier has whole-number spin, as all known ones do. Then in the SL types of group, an odd number of families needs an odd cubic index, which measures the big group's anomaly. If the index has to be zero, those groups hold an even number of families, or none. Together with our earlier results, that leaves two groups that can hold three: Spin(3,11) and Spin(7,7).

**That last step uses a formal rule.** "Index zero" is a condition on the big group. A group that's broken from the start needn't obey it. So this is a theorem about lists of particles, not a proof that nature must use one of those two groups.

*27 December 2026, AI work. One agent wrote the [proof](PROOF.md). A second [refereed it](REFEREE.md) line by line and it stood, after changes to the wording. A third, [given only the question](blind/REPORT.md), found the same two groups by a different proof and went further. **No specialist has checked any of this.** It hasn't met this project's bar for a breakthrough.*

## The claims

| Status | Claim |
| --- | --- |
| **PROVED**, refereed | SL(n,C) and SL(n,R), any size of multiplet: N ≡ c x (cubic index) mod 2. Here N is the number of families, and c depends only on how the known symmetries sit in the group. **No anomaly rule is needed.** |
| **PROVED**, refereed | So with cubic index zero, N is even. In SL(n/2,H) it's even without that rule. |
| **PROVED**, refereed, given R29 and R88 | With cubic index zero, an odd number of families needs Spin(3,11) or Spin(7,7). For rotation groups this leans on R29 and R88, not on the new theorem. |
| **PROVED**, not yet refereed | SL(n,R) and SL(n/2,H) with cubic index zero: N is a multiple of 4. It's a multiple of 60 if the group's vector has only spin-1/2 pieces. |
| **PROVED**, not yet refereed | SL(n,R) with cubic index zero: N is even even if some force carriers have half-integer spin. |
| **PROVED** by an exact example, not yet refereed | SL(142,C) can hold exactly two families. So "even" can't be improved for SL(n,C). |
| **PROVED**, given R29 | In Spin(3,11) and Spin(7,7), three families means three net copies of the same 64-component spinor, each with a right-handed neutrino. If only the Standard Model or SU(5) is unbroken, this is proved only when no multiplet has more than 10^32 components. |
| **KNOWN** | An ordinary kinetic term gives ghosts (negative-energy particles) among the internal forces in Spin(7,7) but not in Spin(3,11). Supporters of SO(7,7) reply that these can sit at the Planck scale. Both groups have ghosts among the carriers that mix Lorentz and internal directions. |

**Assumptions.** One simple group. Four dimensions. Finite multiplets. Lorentz and Standard Model symmetry unbroken inside the group. No unpaired matter except families. Whole-number spin for every force carrier. "Cubic index zero" is added only where the table says so.

**The last two are needed for SL(n,C).** Three copies of the vector of SL(32,C) hold three families, with index 3. SL(7,C) and SL(12,C) hold three with index zero, but some of their force carriers have spin 1/2 (R87).

## How small can the number be?

| Which spins fermion multiplets may have | Smallest N found | Status |
| --- | ---: | --- |
| Any | 2, in SL(142,C) | The least possible |
| Half-integer only, as ordinary spin and statistics ask | 192, in SL(36,C) | NUMERICAL, a limited search. The true minimum is open |

The small examples with N = 2 and N = 4 put some fermions in whole-number-spin multiplets. That breaks the usual link between spin and statistics, so they show what the theorem allows, not what a sensible model would use.

## What each earlier result gives

- **R29** leaves only p + q = 14 among real rotation groups, with an even number of families in Spin(1,13) and Spin(5,9).
- **R88** leaves only SO(14,C) among complex rotation groups. The spin rule makes its number even.
- **R87** left the SL groups open. It ruled out three families only for multiplets of rank two or less. This closes that at every rank, and answers our own question T17-107.

## Why it works

If force carriers have whole-number spin, a full turn commutes with the whole group. So each multiplet has one kind of spin.

- *First proof.* Take a half turn that acts on right-handed spinors only. On half-integer-spin multiplets its trace is always even. Half that trace, mod 2, is fixed by the cubic index, and it also counts families.
- *Second proof, from the blind solver.* The number of families is one coefficient in a small algebra that remembers only Lorentz spin, colour and weak charge. Every term that could make it odd carries the cubic index. The two proofs share no steps.

## What's old and what's ours

A 1987 rule says that an SU(N) multiplet's cubic index and its second index are equal mod 2. From that, two lines give this: with cubic index zero, 15N plus the number of leftover neutral doublets is even. So N is even at once **if** nothing neutral is left over. Allow right-handed neutrinos and that rule says nothing about N. The theorem here still does. That case, the "no anomaly rule" form, and the list of groups are what we add. Details are in [PRIOR-WORK.md](PRIOR-WORK.md).

## Who might use it

Few people. Someone about to search elementary SL(n) multiplets for three families could skip it, but we know of nobody doing that. Chkareuli, who builds SL(2N,C) models, has already left elementary quarks and leptons for composite ones, so this agrees with their choice and doesn't change it. People working on SO(3,11) and SO(7,7) get a reason why other groups are harder. It would fit best as one part of a paper with R29, R87 and R88.

**Ways out**

- *Mirror families made heavy by strong forces.* Chamseddine and Mukhanov ([1602.02295](https://arxiv.org/abs/1602.02295)) get three families from SO(1,21) this way. It breaks our "nothing else unpaired" rule, so it doesn't conflict.
- *Composite quarks and leptons* that don't fill whole multiplets.
- *Two groups side by side* instead of one simple group.
- *Extra terms* that absorb an odd cubic index in a broken group.
- *The spin rule holding only after the big symmetry breaks.*

**What we'd see.** Nothing distinctive. The groups that are left come with three right-handed neutrinos and the usual SO(10) relations between couplings, but ordinary SO(10) says the same. Nothing here explains why there are three.

## Checks

From `scripts/` (the first two need no extra packages, the others need `python-flint`):

```
python index_proof.py   # second proof on 5,500 random cases, and every example, exactly (1 second)
python key_lemma.py     # key step of the first proof on 600 random cases (1 second)
python survey.py 5      # smallest N for 21 choices of V, half-integer-spin fermions, rank up to 5
python all_ranks.py 4   # the same with any fermion spins, rank up to 4
python check_512.py     # rebuilds one example exactly
```

Ignoring the cubic index, odd numbers do appear, so the searches can find them. The referee's and the blind solver's codes are separate from these and agree with them.

**A correction to our own earlier work.** Wave 2 said that for V = (2,1) x 16 at rank three, families come only in multiples of 3,584. That's **FALSE**. `check_512.py` builds an exact set with 512.

## What it leaves open

1. If fermions sit only in half-integer-spin multiplets, what's the smallest number of families an SL group can hold? We found 192.
2. For SL(n,R), is N still a multiple of 60 when the vector has higher-spin pieces? Only 4 is proved.
3. In a broken SL(n,C), can an extra term absorb an odd cubic index in a consistent theory, or does that bring its own problems? This decides how much the anomaly rule is worth.
4. Can the carriers of Spin(3,11) that mix Lorentz and internal directions be made harmless with a two-derivative action? This is the main obstacle for the groups that are left, and it isn't new.

See also [DEAD-ENDS.md](DEAD-ENDS.md).
