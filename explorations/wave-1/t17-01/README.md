# Can one spinor hold gravity, the forces and three families?

*Exploration T17-01, 26 December 2026. AI did the maths, the code and the checking. No outside specialist has reviewed it.*

## The question

Matter comes in three near-identical families, and nobody knows why. One old hope is that a single object of a big symmetry group contains all three. Some authors go further and put gravity's Lorentz symmetry in the same group. We asked whether a spinor of any rotation-type group SO(p,q) could do that, allowing every possible way of fitting the smaller groups inside.

## The short answer

**No, if the leftovers have to be harmless. Yes, if you ignore the leftovers.**

- Suppose every particle outside the families can pair up and become heavy. Then p + q must be exactly 14, and one half-spinor gives one family (or two, in the groups where it can't be made real). Three families need extra copies put in by hand.
- This holds for any matter in SO(p,q), not only spinors. Going bigger than 14 never works.
- The original claim didn't say what happens to the leftovers. If you count only spin-1/2 particles, it's false. We found embeddings with 3 and 5 net families, but they leave other unpaired particles behind.

It doesn't explain why there are three families. It closes one route.

## The claims

| Status | Claim |
| --- | --- |
| **PROVED** | Let gravity's SL(2,C) and the Standard Model group sit in any way inside SO(p,q), with matter in any finite-dimensional representations. If the unpaired matter is N ≠ 0 standard families and nothing else, then p + q = 14, the vector is 4 + 10, and an irreducible multiplet has N = ±1. |
| **PROVED** | Only four groups are possible: Spin(3,11), Spin(1,13), Spin(7,7) and Spin(5,9). With SU(5) or SO(10) unbroken, only the first two. |
| **PROVED** | Spin(1,13) and Spin(5,9) always give an even number of families, whatever the matter. So three families need Spin(3,11) or Spin(7,7), and at least two multiplets. |
| **PROVED** | Among all absolutely simple groups, only these four and the SL/SU type can work. E6 can't even contain the Lorentz and Standard Model algebras together. |
| **PROVED** | The unpaired part of a half-spinor is never two or more copies of the same thing, for any subgroup and any idea of what a family is. |
| **FALSE** | "The net number of spin-1/2 families is always 0 or 1." SO(7,15) gives 3 and SO(3,19) gives 5, with unusual embeddings. |
| **KNOWN** | The version without gravity: among SO(n), only SO(10) works. Published on 18 November 2026. |

The exact statements are in [PROOF.md](PROOF.md).

**What counts as a family.** This matters, because published counts differ by a factor of two. A real (Majorana-Weyl) half-spinor of SO(3,11) holds one. A half-spinor of SO(1,13) can't be made real, so it holds two. Neither can hold three. The table's N = ±1 counts a complex half-spinor's (2,1) part; a complex field also brings the conjugate of its (1,2) part, which doubles the count.

## Why it's true

Give every particle its charges and add up odd powers of them. Particles that pair up cancel, so only the unpaired ones count.

- For one Standard Model family, the sums of the first and third powers of hypercharge vanish. That's the usual anomaly cancellation. The fifth-power sum doesn't: it's 4,320 when charges are counted in units of 1/6.
- Add spin, and the family's first non-zero sum is at the seventh power.
- For any matter in SO(n), the first non-zero odd sum is at power n/2 or higher.

So n can't be more than 14. The Lorentz and Standard Model groups together are too big for an SO(n) with chiral matter below 14.

## What it means for published models

This is our reading, not something the authors have agreed to.

- **SO(3,11):** Nesti and Percacci's one-family result ([0909.4537](https://arxiv.org/abs/0909.4537)) stands. They say it's the largest such group with a chiral low-energy spectrum. The theorem supports that for every embedding, as long as no other pieces are unpaired.
- **SO(1,17):** Stefas and Zoupanos ([2609.29590](https://arxiv.org/abs/2609.29590), section 5.2) write that the construction "predicts two fermion families". Their equation (115) contains 16bar_L(1) as well as 16_L(-1). Keeping both, the net number is zero. The two families appear after 16bar_L(1) is relabelled as 16_R(-1) and then removed by a projection onto one handedness.
- **SO(2,16):** the same applies to "4 x 16_L" in [2608.23220](https://arxiv.org/abs/2608.23220), equations (28) and (29).

*In fairness:* these authors say openly that they project, and an earlier SO(1,17) paper ([2309.15892](https://arxiv.org/abs/2309.15892), section 3) calls it "an additional discrete symmetry". If an extra group acting on the copies stays unbroken, it can also keep mirrors apart from families. The theorem covers the spectrum once only Lorentz symmetry and the Standard Model (or SO(10)) are left. *What would change our mind:* a term in an SO(1,17)-invariant theory that removes the mirror half and leaves the families light.

## How to check it

From `scripts/`:

```
python verify.py       # decisive checks, about 10 seconds
python reproduce.py    # published results, a few seconds
python scan.py su5 30  # wider search, a few seconds
```

- `verify.py` tests the key identity in exact fractions, lists every embedding up to the stated size, counts the SO(14) and SO(18) spinors independently, and checks the E6 step.
- `reproduce.py` recovers all six rows of Fonseca's Table 2, the SO(18) → SO(10) x SO(5) branching, and SU(19)'s three families.
- The search must first catch a planted three-family example. It does.

The searches cover SU(5) and SO(10) up to n = 30. For the Standard Model they cover n up to 14, with hypercharges up to 1 in steps of 1/6. Each finds exactly one clean case. The proof doesn't rely on the searches.

## Limits

- The leftovers condition does real work. See section 7 of [PROOF.md](PROOF.md).
- An extra strong force could hide the mirrors, as Wilczek and Zee suggested in 1982. The theorem says some helper like that is compulsory, not that it can't exist.
- It assumes four dimensions, ordinary finite-dimensional matter, and exact Lorentz symmetry inside the big group. Extra dimensions escape.
- SL and SU groups escape too. One 231-dimensional multiplet of SL(22,C) holds exactly three SO(10) families with nothing else unpaired. We haven't tried to cancel its anomalies.
- It says nothing about whether a non-compact unified group makes a healthy theory.

## Closest earlier work

All opened on 26 December 2026.

| Work | What it has | What we add |
| --- | --- | --- |
| Agrawal, Nee and Reig, [2611.24671](https://arxiv.org/abs/2611.24671), section S3 | The fifth-power argument without gravity: only SU(n), SO(10) and E6 survive | Gravity's Lorentz group, the exact dimension, real forms, one family per multiplet, E6 excluded |
| Fonseca, [1504.03695](https://arxiv.org/abs/1504.03695), section 3.5 | Computer scans of SO(14), SO(18) and SO(30) | Nothing without gravity: the paper above supplies the proof |
| Nesti and Percacci, [0909.4537](https://arxiv.org/abs/0909.4537) | One or two families for SO(3,11) and SO(1,13), standard embedding; lists all four groups | Every embedding, all matter, and "even only" for SO(1,13) |
| Distler and Garibaldi, [0905.2658](https://arxiv.org/abs/0905.2658) | No chiral theory inside E8 | SO(p,q) and E6 |
| Koike, [math/0502397](https://arxiv.org/abs/math/0502397), section 2 | The factorisation identity for spinor-type representations | Only its use here |

We searched for family unification from SO(N) spinors, no-go theorems, mirror families, fifth-order indices, difference characters, gravity unification groups, and E6 with the Lorentz group. We also read through the titles of papers citing Nesti-Percacci (67) and Fonseca (29). We found no version that includes gravity. That isn't proof that none exists. We didn't open Wilczek and Zee's 1982 paper; we rely on Fonseca's account of it.
