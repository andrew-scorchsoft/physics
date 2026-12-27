# Referee report

27 December 2026. Written by an AI agent that had no part in the work and was asked to break it. **No specialist has checked it.** I read [PROOF.md](PROOF.md) line by line, worked through the parts of waves 1 and 2 it leans on, and wrote separate code ([referee-code/](referee-code/)).

## Verdict

**The mathematics holds. I found no odd number of families and no gap in the list of groups.** The changes needed are to the physics wording, above all what "the anomaly cancels" means.

| Claim | Verdict |
| --- | --- |
| Lemma 1 | **STANDS** |
| Lemma 2 | **STANDS** |
| Theorem A, N is even at every rank | **STANDS WITH CHANGES.** The proof is right. Reword assumption 4, and drop it for SL(n/2,H), where it isn't needed |
| "Assumption 4 can't be dropped" | **STANDS WITH CHANGES.** True for SL(n,C) and SL(n,R), **FALSE** for SL(n/2,H) |
| Corollary B, odd N needs Spin(3,11) or Spin(7,7) | **STANDS.** Every other simple group is excluded by a written proof. A shorter one for E6 is below |
| Three families means three net copies of the 64 | **STANDS**, with the limits PROOF.md already gives. Never quote it without them |
| Ghosts: so(10) is definite, so(4,6) has 24 wrong signs | **KNOWN**, and right |
| "Add that, and Spin(3,11) is the only one left" (README) | **STANDS WITH CHANGES.** It leaves out the published answer to it |

I didn't repeat the literature search, so I give no view on whether Theorem A is already known.

## Repairs

**1. Say what the anomaly rule is, and what it isn't.** Assumption 4 sets the trace of X³ over all fermions to zero, for X in G's algebra. For real matter of SL(n,C) this trace is 2 Re(A₁ tr X³), so it means exactly A₁ = 0, and A₂ = A₁ by reality. The proof uses that correctly.

But it isn't a computed gauge anomaly. The usual anomaly weights fermions by their handedness, and here handedness is part of G. The rule treats a multiplet as if every component were a separate left-handed fermion. Example: 4V + Λ²V + (V⊗W)\* in SL(32,C) passes the rule with N = 4. Its spin-1/2 particles are four 16s of the SU(16) that commutes with Lorentz, so the ordinary SU(16)³ anomaly of those particles is 4, not 0.

*Exact change.* In PROOF.md, replace the text of assumption 4 with: "**Cubic index zero:** the cubic trace over all fermions vanishes on G. This is a formal condition. It isn't derived from a loop calculation, and it isn't needed for the unbroken forces, whose anomalies already cancel family by family." In the README headline section, "that the group's anomaly cancels" needs "in the formal sense below".

**2. State the stronger result, which needs no anomaly rule.** The proof already shows, from assumptions 1 to 3 alone,

    N ≡ c · A₁(M)  mod 2,

where c = c(A) + c(B\*) depends only on V. (For SL(n,R), c = c(A).) So **an odd number of families needs an odd cubic index**. Theorem A is the case A₁ = 0. This is better, because a reader who distrusts assumption 4 still learns something. It also says what any other cure must do: it has to absorb an odd index.

**3. SL(n/2,H) doesn't need assumption 4.** Under assumption 3, half-integer-spin multiplets have odd degree. Odd-degree irreducibles of SL(n/2,H) are quaternionic, so each appears an even number of times in real matter. Then M_odd = 2M', so N(χ_L - χ_R)(F - F\*) is twice an integer combination. F - F\* has a coefficient 1, so N is even. ∎ This is the argument wave 1 uses for Spin(1,13).

**4. Fix the ghost line.** Nesti and Percacci (0909.4537, introduction) do set aside SO(5,9) and SO(7,7), because "a standard Yang-Mills action would lead to ghosts". Two things are missing.

- Their last section says the groups they keep "would seem naively to have ghosts with Planck mass", and that tree-level analysis "is certainly not conclusive".
- Maiezza and Nesti (2111.11076) answer the objection to SO(7,7). They argue that it breaks in one step at the Planck scale, so that the non-compact generators of SO(4,6) "have mass at or above the Planck scale". That puts its ghosts on the same footing as those of SO(3,11).

*Exact change* to the README row: "An ordinary kinetic term gives ghosts among the internal forces in Spin(7,7) but not in Spin(3,11). Supporters of SO(7,7) reply that these can sit at the Planck scale. Both groups have ghosts among the carriers that mix Lorentz and internal directions." Delete "Add that, and Spin(3,11) is the only one left", or put "if you don't accept that reply" in front.

**5. Smaller wording.**

- Say that M contains fermions only. Scalars and force carriers don't enter the cubic trace.
- "Clean" is slightly wider than "families plus things that can be made heavy". One weak doublet with Y = 0 counts as paired with itself, yet it can't get a mass. This makes the theorem cover more, not less.
- "Whole-number spin, as all known ones do": the mixed carriers of Spin(3,11) also contain spin 2 and spin 0 parts. They still satisfy the rule.
- The N = 4 set was found by wave 2's referee. Credit that report.
- In Lemma 1, the sentence on a single hermitian copy isn't needed. M is a whole-number combination of the ring's monomials, so the bullet before it already covers this.

## 1. The two lemmas

| Attack | Finding |
| --- | --- |
| Is ℓ allowed? | Yes. Finite-dimensional characters extend to the complexified group, and only the character identity is used |
| Parity of (j,k) at ℓ | Right. The trace is ±(2j+1) for k whole, which is even when j is half-integer. It's 0 for k half-integer. V pieces such as (2,3) and (4,1) behave the same way |
| Is half the trace whole? | Yes. S is self-dual, so each Lorentz type has self-dual K-content, and (1) follows |
| Λ_t(V(ℓ)) = P²Q(t²) | Right. I redid both the even and odd parts. PθP adds P₁², which has only even powers, so taking the odd part is safe |
| Do V and W together generate everything? | Yes. e_j(V) and e_j(W) for 0 < j < n generate the whole representation ring of SL(n) x SL(n). V\* is e_{n-1}(V) |
| Monomials against true irreducibles | Harmless. Each irreducible is a whole-number combination of monomials, and both sides of the lemma are additive mod 2, since squaring is additive there |
| Cubic index of a mixed product | Right. Traces of single generators vanish, so only "one index times the other dimensions" survives. Odd-degree Λ^j has even dimension when n is even |
| Even-degree matter with an odd index | Impossible, as claimed |
| X/X₅ with more structure | It lies in the real numbers modulo 1, so it has at most one element of order two. An element of order four, or an irrational charge, changes nothing |
| Case 2 | Right. w₁ and x' are independent, κ holds exactly two weights of F, and λ(w) = 0 on κ makes the factor (k-1)/2 drop out |
| The extra term ∂G | Vanishes because V has determinant 1 and X has no torsion. This is the only place the determinant matters |

I also reran the author's `key_lemma.py` and `check_512.py`. Both pass.

## 2. Search for a counterexample

`two_adic.py` shares no code or method with the author's scripts. It uses true irreducibles, checked against Weyl's dimension formula. It imposes the conditions at exact points with 2-adic coordinates, and gets the cubic index from a series expansion. It then asks whether any whole-number solution has N odd.

| Test | Result |
| --- | --- |
| Controls that should give odd N: no anomaly rule, or V with mixed spins (SL(12,C), SL(22,C)) | Odd N found every time |
| 17 chosen V for SL(n,C), rank up to 5: octets, weak triplets, quarter and irrational charges, (4,1) and (2,3) pieces, families split between (2,1) and (1,2) | N even or 0 |
| 1,370 random V with n ≤ 60, rank up to 3 | 52 allow N ≠ 0, all even |
| 7 V for SL(n,R), rank up to 5 | N even or 0. Without the anomaly rule, three of them allow odd N |

**N isn't always a multiple of four.** Take SL(38,C) with V = (2,1)⊗16 + (1,2)⊗(weak triplet) and matter 34V + Λ²V\*. The index is 34 - 34 = 0. In Λ²V everything is self-dual once conjugates are added, so N = 34. The theorem can't be improved to "a multiple of four". Whether N = 2 is possible stays open. I tried six V of size 2 mod 4 at rank up to 5, and the smallest step was 30 (`hunt_two.py`, NUMERICAL).

## 3. Is the list of groups complete?

I went through every simple real Lie algebra. Nothing is missing.

| Group | Why it's out | Written proof |
| --- | --- | --- |
| SU(p,q) | Conjugate equals dual | Wave 2, Theorem 1 |
| SO(p,q), p + q odd or a multiple of 4 | Every multiplet is self-dual | Wave 1, Theorem 2 |
| SO(p,q), p + q = 6, 10, 18, 22, ... | Degree and rank leave only 14 | Wave 1, Theorem 1 |
| SO(p,q), p + q = 14, both even | (2,2) + 10 forces odd p and q | Wave 1, Theorem 1; wave 2, Theorem 1 |
| Spin(1,13), Spin(5,9) | Quaternionic, so N is even | Wave 1, Corollary 2 |
| SO\*(2m) | Compact Cartan subgroup. For m = 7, (2,2) can't sit once in a quaternionic space | Both waves |
| Sp(2n,R), Sp(p,q), all forms of G2, F4, E7, E8 | Self-dual | Wave 1, Theorem 2 |
| All forms of E6, including E6(6) and E6(-26) | No room for H. The proof uses only the complexified algebra, so the real form doesn't matter | Wave 1, Theorem 2 |
| SO(n,C) | n = 14 only, and then N is even with the spin rule | Wave 2, Theorem 2 and corollary |
| Sp(2n,C), and complex G2, F4, E7, E8 | Self-dual | Wave 2, Theorem 4 |
| Complex E6 | Degree argument | Wave 2, Theorem 4 |
| SL(n,R), SL(n/2,H), SL(n,C) | N even | Theorem A |

Small coincidences, such as SL(4,R) with Spin(3,3), are too small to hold H.

**A shorter proof for E6, real or complex.** Under assumption 3, z is central and z² = 1. The centre of E6 has order 3 (order 9 for complex E6, once complexified). So z = 1, there is no half-integer spin, and N = 0. ∎ Corollary B therefore doesn't need wave 2's long E6(C) argument. I'd add this.

**A shorter route for SO(2m,C), m odd.** Here z² = 1 rules out z = -1 on V, since a central element acting as -1 on V has order 4. So V₁ has only whole-number spin and no zero weight. Wave 2's size and degree steps leave n = 10 or 14, with 4 or 8 dimensions for the Lorentz and weak groups together. The Lorentz group needs (2,2), or (3,1) or (1,3) with a pair of charges, and the weak group needs 4 more dimensions. So only n = 14 with (2,2) + 10 fits. Wave 2's list of pieces leaves out the six-dimensional (3,1) with charges ±q. That's harmless, because two dimensions can't hold the weak group.

Corollary B uses none of the parts of wave 2 marked as unread by a fresh referee.

**Three copies of the 64.** I recomputed the 336 forms, the weight (120, 40, 8, 0, 0, 0, 0) and the dimension 2.38 x 10^32 (`groups.py`). They agree. With only the Standard Model unbroken, exotic sets with larger multiplets are allowed in principle. "Net" matters too: extra 64s can come in mirror pairs.

## 4. Definitions

- *Exotics.* Clean allows any vector-like extras, since they cancel in M - M\*.
- *Counting.* Right. A left-handed family and its right-handed conjugate count once. One V of SL(32,C) gives N = 1.
- *Assumption 3.* It's equivalent to whole-number spin for all force carriers. z acts on a piece (j,k) as (-1)^(2j+2k), and the vector index of the gauge field doesn't change this. It acts trivially on the adjoint exactly when it's central.
- *Spin(3,11).* Its 91 generators are 6 in (3,1) + (1,3), 45 in (1,1) and 40 in (2,2) ⊗ 10. All have whole-number spin, so it passes the same test. Spin(7,7) is the same.

## 5. How a specialist would react to the anomaly rule

I think there would be three responses.

- **"It's a known kind of condition."** Chkareuli (2511.19210, page 25) speaks of "cubic SL(2N,C)³ anomalies" and notes that theirs cancel because the theory is vector-like. So imposing the rule isn't eccentric.
- **"You don't need it."** Only Lorentz and the Standard Model are unbroken, and whole families are anomaly-free under those. A broken, formally anomalous group can be described at low energy with an extra Goldstone-type term. Then three copies of V in SL(32,C) aren't excluded.
- **"Which phase is it computed in?"** Above the breaking scale these models have no background metric, so the usual calculation isn't available.

So Corollary B is a theorem about multiplets that satisfy a formal rule. It isn't a proof that nature must use Spin(3,11) or Spin(7,7). The README's Limits section says part of this. It should also be next to the headline.

## What would change my mind

An explicit V and set of multiplets with half-integer-spin V, zero cubic index and odd N. `two_adic.py` will test any candidate in seconds.

## Code

Run from `referee-code/`. `two_families.py` and `hunt_two.py` need `python-flint`.

```
python hunt.py 200        # section 2: controls, chosen V, random V (4 minutes)
python two_families.py    # explicit small sets, including N = 34 in SL(38,C)
python hunt_two.py        # the search for N = 2
python groups.py          # E6, centres, the 10^32 bound, signs of the invariant form
```
