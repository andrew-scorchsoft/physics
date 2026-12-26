# Can other kinds of group hold gravity, the forces and three families?

**On paper, yes, but every small example breaks a basic rule about spin.** Matter comes in three near-copies called families, and nobody knows why. Wave 1 showed that one large class of groups can't hold gravity, the other forces and three families cleanly. We've now checked the rest.

- Some groups (SU(p,q)) can never hold any families, because every particle comes with its mirror image.
- Some (SL(n,R) and SL(n,H)) give families only in multiples of four, for simple matter.
- One type, SL(n,C), can hold exactly three with its anomalies cancelled. With simple matter the smallest such group is SL(12,C). With more complicated matter, three copies of a one-family set in SL(7,C) also work.
- All the small examples mix particles of whole and half-integer spin in the same multiplet, including among the force carriers. Nature doesn't seem to allow that. If you forbid it, the simple sets hold no families at all.

*Explorations T17-101 and T17-102, 26 December 2026. One AI agent did all of this. **No referee and no specialist has checked it yet.***

## The question

A particle and its mirror image can pair up and become very heavy. What we see is what's left unpaired. We ask which symmetry groups can contain both gravity's Lorentz symmetry and the Standard Model forces, and leave exactly three families unpaired and nothing else. We also ask that the group's own "anomaly" sum vanishes, which a consistent quantum theory needs.

Fields are counted together with their conjugates, so N is the physical number of left-handed families. Wave 1 counted some fields before adding conjugates, so its numbers can differ by two.

## The claims

Proofs are in [PROOF.md](PROOF.md). "Rank at most two" means the vector V, its symmetric and antisymmetric squares S²V and Λ²V, and their duals. For SL(n,C) it also includes V times its complex conjugate, unless we say otherwise. "Clean" means nothing else is left unpaired.

**Rotation groups with complex entries, SO(n,C) (T17-102)**

| Status | Claim |
| --- | --- |
| **PROVED** | If the unpaired matter is a non-zero number of families and nothing else, then n = 14. SO(10,C) fails. |
| **PROVED** | A single irreducible multiplet holds one or two families, never three. |
| **FALSE** | "The usual embedding is the only one." There are others, now all listed. In them one complex 64-component spinor holds exactly one family. |
| **PROVED** | If each multiplet must have only whole-number spin or only half-integer spin, the usual embedding is the only one, and the number of families is always even. |
| **PROVED** | Among other complex simple groups only SL(n,C) is left. E6(C) and the rest fail. |

**SU and SL groups (T17-101)**

| Status | Claim |
| --- | --- |
| **PROVED** | SU(p,q) never has net families, for any matter. The same holds for every group with a compact Cartan subgroup. The idea is a textbook one, so this may well be known. |
| **PROVED** | SL(n,R) and SL(n/2,H), rank at most two, anomaly-free: N is a multiple of 4. We assume the whole-number-spin part of V is self-dual. |
| **FALSE** | T17-101 read as "three families only as three copies of the same matter". SL(20,C) with 3Λ²V + 2S²V* gives three with one net copy, and so does Λ²V + 16V*. The three comes from V instead. |
| **PROVED** | T17-101 read literally, with only V, Λ²V, S²V and duals: if no multiplet appears three times, there are at most two families. |
| **FALSE** | The same with V times its conjugate allowed. SL(12,C) with Λ²V* + 2S²V + (V x V-bar)* is anomaly-free and has exactly three. |
| **PROVED** | SL(n,C), rank at most two, any number of copies: any clean anomaly-free set with families needs n ≥ 12. The bound uses an exact computer search of 754 cases, then a hand argument. |
| **NUMERICAL** | At n = 12 only one embedding works, up to mirror images. Hypercharges were tried up to 1 in steps of 1/6. |
| **PROVED** | If all gauge bosons must have whole-number spin, anomaly-free fermions of rank at most two give no families in any SL group. |
| **PROVED** | Going to higher rank, SL(7,C) with V + Λ²V* + Λ³V holds one SU(5) family. SL(16,C) with V + Λ²V + Λ³V + Λ⁴V + 2Λ⁵V* + Λ⁶V holds three, with nothing repeated three times. Both mix spins. |
| **PROVED** | With the right spins, rank three does allow families: SL(32,C) has an anomaly-free set with 3,584 of them. Whether three is possible is **open**. |

## The smallest example

Let V be the 12 of SL(12,C), made of three blocks of four:

- a spin-1/2 doublet that is also a weak doublet;
- the mirror kind of spin-1/2 doublet, carrying hypercharge +1/2 and -1/2;
- a spinless block of three colours and one lepton-like entry, with hypercharges 1/6 and -1/2.

Then two copies of the 66 and one 78bar are anomaly-free and hold exactly one family, with a right-handed neutrino. Three times that gives three. The unbroken forces can be the whole Pati-Salam group.

## What it means

- Together with wave 1, the simple groups not yet excluded are locally Spin(3,11), Spin(1,13), Spin(7,7), Spin(5,9), SO(14,C) and the SL types.
- **What Lorentz symmetry changes.** Compact SU(20) already has an anomaly-free set with three families and no threefold copying (Agrawal, Nee and Reig). Our SL(20,C) example uses the same multiplets, 3 x 190 + 2 x 210bar, with a different V. So existence isn't the obstacle. The obstacle is spin.
- **The spin rule is the real no-go.** In the examples, some force carriers would have spin 1/2, and scalars share a multiplet with quarks. In flat-space quantum theory, half-integer spin goes with fermions. An argument could be made that the rule applies only after the big symmetry breaks. We don't settle that.
- **It doesn't explain three families.** In our main class of simple SL(n,C) examples the three always comes from a three put in somewhere.
- We checked particle content only. We built no theory, and non-compact groups raise separate problems such as negative energies.

*On published models.* Nesti and Percacci ([0706.3307](https://arxiv.org/abs/0706.3307), section 6) put Lorentz and the weak force side by side in SO(4,C), and found a mirror family in SO(13,C). They judged that this route couldn't be joined to the strong force in an orthogonal group. Going one dimension up, to SO(14,C), one complex spinor holds one family and no mirror. That comes at the price of the spin rule, a difficulty they raise themselves in section 5. The SO(1,9,C) model in [2510.11674](https://arxiv.org/abs/2510.11674) uses the embedding we exclude for n = 10, but it doesn't claim a family count, and leftover particles or a different breaking pattern would escape our theorem.

## How to check it

From `scripts/`:

```
python verify.py              # exact checks of every example and key step, about a second
python check_independent.py   # second method with random matrices, no shared code (needs numpy)
python scan_sl.py 11 -v       # the search behind n >= 12, about 10 seconds
python scan_sl.py 12          # finds SL(12,C), about 90 seconds
python scan_antisym.py        # higher-rank sets, and Georgi's SU(11) set
python rank3.py               # rank-three survey with the right spins
```

`verify.py` first recovers published results: SU(5), the SU(12) and SU(20) sets of 2611.24671, and Georgi's SU(11) set. It also rejects planted failures with one charge changed or one multiplet missing.

## Limits

- Four dimensions, finite-dimensional multiplets, and Lorentz x Standard Model unbroken inside the group.
- "Anomaly-free" is the formal cubic sum over the big group. What a gravitational gauge anomaly means before a metric exists is not settled here.
- The multiple-of-four result assumes V has no charged pieces such as pure spin 1. The list of ways to get three assumes A and B in V are self-dual. The other results don't need this.
- Rank three and above is only sampled.

## Closest earlier work

All opened on 26 December 2026.

| Work | What it has | What we add |
| --- | --- | --- |
| Agrawal, Nee and Reig, [2611.24671](https://arxiv.org/abs/2611.24671), sections S2 to S4 | All compact SU(n) sets with up to two indices, including three families without threefold copying | Lorentz symmetry inside the group |
| Chkareuli, [2411.11854](https://arxiv.org/abs/2411.11854) and [2511.19210](https://arxiv.org/abs/2511.19210), section 7 | SL(2N,C) models. Notes that antisymmetric multiplets have the wrong spins when V is Lorentz times SU(N) | A no-go for rank two in general, and embeddings where the spins of the matter come out right but scalars come too |
| Nesti and Percacci, [0706.3307](https://arxiv.org/abs/0706.3307) | Lorentz and weak force in SO(4,C), SO(7,C) and SO(13,C) | The full list for SO(n,C) |
| Fonseca, [2012.08410](https://arxiv.org/abs/2012.08410) | Review that quotes Georgi's SU(11) set (1979), which has no repeated multiplet. We didn't open Georgi's paper | The SL(n,C) version |
| Maiezza and Nesti, [2111.11076](https://arxiv.org/abs/2111.11076) | SO(1,13) and SO(5,9) rejected for mirror families | A general reason covering SU(p,q) |
| Wave 1, [T17-01](../../wave-1/t17-01/README.md) | SO(p,q), E6, and the factorisation method | Complex groups and SL types |

**What was searched, 26 December 2026:** web searches for SL(2N,C) and SL(n,C) unification with anomalies and families; SO(14,C), SO(10,C), SO(8,C) and gravi-weak unification; no-go results for non-compact groups, SU(p,q) and compact Cartan subgroups; spin and statistics in such groups; family unification without repeated multiplets; and papers from 2026. We found no earlier example of the SO(n,C) list, the SL results or the explicit sets. That was a light search. We didn't go through citation lists or papers behind paywalls.
