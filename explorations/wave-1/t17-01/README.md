# Can one spinor hold gravity, the forces and three families?

**No, unless something hides the leftovers.** Particle physics has three near-copies of the same family of matter, and nobody knows why. One hope is that a single object in a big symmetry group holds all three, along with gravity's own symmetry. For rotation-type groups we proved that it can't: the group must have exactly 14 dimensions, and one basic multiplet then holds one family or two, never three. The proof assumes that all other matter can pair up and become heavy. If you allow odd leftover particles, three is possible.

This doesn't explain why there are three families. It closes one route to an answer.

*Exploration T17-01, 26 December 2026. AI did the maths, the code and the checking. Two other AI agents refereed it, and their corrections are in this version. The [first](REFEREE.md) checked the main theorem. The [second](REFEREE-2.md) checked the parts added or repaired after that: Corollary 3, the E6 step and the strong-force result. A few later passages have been checked only by the agents that wrote them, and [PROOF.md](PROOF.md) lists them at the top. No specialist has read any of it.*

## The question

A particle and its mirror image can pair up and become very heavy, so we wouldn't see them. The matter we do see is what's left unpaired. We asked how much unpaired matter a group of type SO(p,q) can hold once it contains both gravity's Lorentz symmetry and the Standard Model forces. We allowed every way of fitting the smaller groups inside, including unusual ones.

The original idea said "always 0 or 1 families". That's **false as written**, because it didn't say what happens to other unpaired particles. With the condition "nothing else unpaired" added, a version of it is proved.

## The claims

| Status | Claim |
| --- | --- |
| **PROVED** | Let gravity's SL(2,C) and the Standard Model group sit in any way inside SO(p,q), with matter in any finite-dimensional representations. If the unpaired matter is a non-zero number of standard families and nothing else, then p + q = 14 and the vector is 4 + 10. |
| **PROVED** | A single irreducible multiplet with that property is a half-spinor. It holds one family if it's real, and two if it's complex or quaternionic. So three families need at least two multiplets. |
| **PROVED** | Only four groups are possible: Spin(3,11), Spin(1,13), Spin(7,7) and Spin(5,9). With SU(5) or SO(10) unbroken, only the first two. |
| **PROVED** | Spin(1,13) and Spin(5,9) always give an even number of families, whatever the matter. So three need Spin(3,11) or Spin(7,7). Nesti and Percacci stated the SO(1,13) case in 2009. |
| **PROVED** | Among absolutely simple groups, only these four and the SL/SU type can work. E6 can't even contain the Lorentz and Standard Model algebras together. |
| **PROVED** | If SO(10) or Pati-Salam symmetry is unbroken, the unpaired matter is simply N copies of the same half-spinor. With only the Standard Model or SU(5) the same is true unless some multiplet has more than 10^32 components. *Added after the first referee's report. The second referee checked it and found the 10^32 bound.* |
| **FALSE** | "The net number of spin-1/2 families is always 0 or 1." SO(7,15) gives 3 and SO(3,19) gives 5, with unusual embeddings and other unpaired spins left over. |
| **KNOWN** | The version without gravity: among SO(n), only SO(10) works. Published on 18 November 2026. |

The exact statements are in [PROOF.md](PROOF.md).

**What counts as a family.** Published counts differ by a factor of two, so this matters. A real (Majorana-Weyl) half-spinor of SO(3,11) holds one. A half-spinor of SO(1,13) can't be made real, so it holds two.

## Why it's true

Give every particle its charges and add up odd powers of them. Particles that pair up cancel, so only the unpaired ones count.

- For one Standard Model family, the sums of the first and third powers of hypercharge vanish. That's the usual anomaly cancellation. The fifth-power sum doesn't: it's 4,320 when charges are counted in units of 1/6.
- Add spin, and the family's first non-zero sum is at the seventh power.
- For any matter in SO(n), the first non-zero odd sum is at power n/2 or higher.

So n can't be more than 14. Below 14, no SO(n) that allows unpaired matter has room for the Lorentz and Standard Model groups together.

## What it means for published models

This is our reading, not something the authors have agreed to.

- **SO(3,11):** Nesti and Percacci's one-family result ([0909.4537](https://arxiv.org/abs/0909.4537)) stands. They say it's the largest such group with a chiral low-energy spectrum. The theorem supports that for every embedding, as long as no other pieces are unpaired.
- **SO(1,17):** Stefas and Zoupanos ([2609.29590](https://arxiv.org/abs/2609.29590), section 5.2) write that the construction "predicts two fermion families". Their equation (115) contains 16bar_L(1) as well as 16_L(-1). Keeping both, the net number is zero. The two families appear after 16bar_L(1) is relabelled as 16_R(-1) and then removed by a projection onto one handedness.
- **SO(2,16):** the same applies to "4 x 16_L" in [2608.23220](https://arxiv.org/abs/2608.23220), equations (28) and (29).

*In fairness:* these authors say openly that they project, and an earlier SO(1,17) paper ([2309.15892](https://arxiv.org/abs/2309.15892), section 3) calls it "an additional discrete symmetry". If an extra group acting on the copies stays unbroken, it can also keep mirrors apart from families. The extra U(1) in equation (115) doesn't do that, because 16bar_L(1) is the exact conjugate of 16_L(-1). The theorem covers the spectrum once only Lorentz symmetry and the Standard Model (or SO(10)) are left. *What would change our mind:* a term in an SO(1,17)-invariant theory that removes the mirror half and leaves the families light.

## How to check it

From `scripts/`:

```
python verify.py       # decisive checks, about 10 seconds
python reproduce.py    # published results, a few seconds
python scan.py su5 30  # wider search, a few seconds
```

- `verify.py` tests the key identity in exact fractions, lists every embedding up to the stated size, counts the SO(14) and SO(18) spinors independently, and checks the E6 step and the strong-force sum.
- `reproduce.py` recovers all six rows of Fonseca's Table 2, the SO(18) → SO(10) x SO(5) branching, and SU(19)'s three families.
- The search must first catch a planted three-family example. It does.
- `referee/` and `referee2/` hold the two referees' own checks. They share no code with ours.

The searches cover SU(5) and SO(10) up to n = 30. For the Standard Model they cover n up to 14, with hypercharges up to 1 in steps of 1/6. Each finds exactly one clean case. The proof doesn't rely on the searches.

## Limits

- The leftovers condition does real work. See section 7 of [PROOF.md](PROOF.md).
- An extra strong force could hide the mirrors, as [Wilczek and Zee](https://doi.org/10.1103/PhysRevD.25.553) discussed in 1982. The theorem says some helper like that is compulsory, not that it can't exist. For one half-spinor in four dimensions, without supersymmetry and with all its particles light, we also show that no such force leaving three families grows strong at low energy by itself ([PROOF.md](PROOF.md), section 8). It would have to be strong already. For SO(18), making some particles heavy first doesn't change that. Part of this result is a small step from Wilczek and Zee's paper. They also point out that hiding the mirrors this way would break the electroweak force at far too high an energy.
- It assumes four dimensions, ordinary finite-dimensional matter, and exact Lorentz symmetry inside the big group. Extra dimensions escape.
- SL and SU groups escape too. One 231-dimensional multiplet of SL(22,C) holds exactly three SO(10) families with nothing else unpaired. We haven't tried to cancel its anomalies.
- **Complex groups such as SO(n,C) aren't covered.** That matters, because [2510.11674](https://arxiv.org/abs/2510.11674) builds a gravity-plus-forces model on SO(1,9,C). The case n = 14 is open.
- With only the Standard Model or SU(5) unbroken, matter made of several multiplets can include ones that aren't clean one by one. That needs a multiplet with more than 10^32 components, so it doesn't matter for model building.
- It says nothing about whether a non-compact unified group makes a healthy theory.

## Closest earlier work

All opened on 26 December 2026. Wilczek and Zee was read as a scan on a university course page.

| Work | What it has | What we add |
| --- | --- | --- |
| Agrawal, Nee and Reig, [2611.24671](https://arxiv.org/abs/2611.24671), section S3 | The fifth-power argument without gravity: only SU(n), SO(10) and E6 survive | Gravity's Lorentz group, the exact dimension, real forms, the count per multiplet, E6 excluded |
| Wilczek and Zee, Phys. Rev. D 25, 553 (1982) | Mirror families for the standard embedding: "an equal number" of each kind, an "incontrovertible group-theoretic fact". SO(14) holds at most two families. With one spinor, SO(18) is the largest asymptotically free group in the series SO(4N+2) | Every embedding, all matter and gravity. For the strong-force result, the SO(18) case and one line for larger groups |
| Babu, Barr and Kyae, [hep-ph/0202178](https://arxiv.org/abs/hep-ph/0202178), section 1 | The SO(5) force that would leave three families isn't asymptotically free. They call it "doubtful" that any four-dimensional model avoids this | A short proof for a single half-spinor |
| Fonseca, [1504.03695](https://arxiv.org/abs/1504.03695), section 3.5 | Computer scans of SO(14), SO(18) and SO(30) | Nothing without gravity: the paper above supplies the proof |
| Nesti and Percacci, [0909.4537](https://arxiv.org/abs/0909.4537) | Standard embedding: all four groups listed, one family for SO(3,11), two for SO(1,13), "an even number of families" for SO(1,13), and SO(3,11) as the largest group that works | A proof for every embedding and all matter; the even count for Spin(5,9) |
| Krasnov and Percacci, [1712.03061](https://arxiv.org/abs/1712.03061) | Review with the real and quaternionic counting | No theorem there to extend |
| Distler and Garibaldi, [0905.2658](https://arxiv.org/abs/0905.2658) | No chiral theory inside E8 | SO(p,q) and E6 |
| Koike, [math/0502397](https://arxiv.org/abs/math/0502397), section 2 | The factorisation identity for spinor-type representations | Only its use here |

We searched for family unification from SO(N) spinors, no-go theorems, mirror families, fifth-order indices, difference characters, gravity unification groups, and E6 with the Lorentz group. We also read through the titles of papers citing Nesti-Percacci (67) and Fonseca (29). The referee searched separately, including titles from 2026. As of 26 December 2026 we found no earlier example of the 14-dimensional theorem with gravity included. That isn't proof that none exists, and we didn't check papers behind paywalls. The method is a modest step beyond Agrawal, Nee and Reig's.
