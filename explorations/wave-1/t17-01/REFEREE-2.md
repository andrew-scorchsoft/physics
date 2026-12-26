# Second referee report on T17-01: Corollary 3, section 8 and the E6 step

*26 December 2026. An AI agent with no part in the work tried to break these three pieces. No human specialist has checked this.*

## Verdict

**All three hold. No step is wrong. One credit is missing, two sentences around the results need changing, and two hedges can be replaced by facts.**

| Piece | Verdict |
| --- | --- |
| Corollary 3 (SO(10) or Pati-Salam unbroken) | **Holds.** One line of the proof could say more |
| "This fails when K is only the Standard Model or SU(5)" | **Holds**, and "probably very large" can become a proved bound: at least one multiplet of more than 10^32 components |
| E6 step in section 5 | **Holds.** The repair is right |
| Proposition 4 (section 8) | **Holds**, for a wider class than claimed |
| Text around Proposition 4 | **Needs fixes 1 to 3 below** |

## Required fixes

**1. Credit Wilczek and Zee for most of the k ≥ 12 case.** Phys. Rev. D 25, 553, page 556, says of a single spinor of SO(4N+2): "SO(18) is the largest group for which one has an asymptotically free theory." They give [-176+64] for SO(18) and [-220+256] for SO(22). A subgroup of embedding index j has its matter index multiplied by exactly j and its gauge index by at most j. So no simple subgroup of Spin(22) or larger is asymptotically free either. That is one line from their remark. What section 8 adds is that line and the SO(18) case.

*Replace* the first paragraph of section 8 with:

> Wilczek and Zee noted in 1982 that, with one spinor holding all the fermions, SO(18) is the largest asymptotically free group in the series SO(4N+2). They also noted that SO(8) is asymptotically free "albeit by a tiny margin" and that their unbroken SU(2) x SU(2) isn't. Babu, Barr and Kyae (hep-ph/0202178, section 1) call it "doubtful" that a four-dimensional model exists in which the confining force is asymptotically free. For a single half-spinor there is a short proof. The case k ≥ 12 is a small step from Wilczek and Zee's remark.

The present wording, "doubtful that any four-dimensional model does better", isn't what Babu, Barr and Kyae say.

**2. "Heavy intermediate scales that remove some of the fermions" isn't a way out for SO(18).** The last paragraph of section 8 offers it as one. But while C and the Standard Model are both unbroken, the only fermions that can get a mass are pairs shared by s+ and s-, plus the neutral states. I removed every one of them, for every simple subgroup C of Spin(8) with a non-zero net number. None becomes asymptotically free. There are only five, up to swapping s+ and s-:

| C in Spin(8), with its 8-vector | Net families | b, all light | b, everything removable gone |
| --- | ---: | ---: | ---: |
| Spin(7), 8 | 1 | -3 | -5/3 |
| SU(4), 4 + 4bar | 2 | -20/3 | -16/3 |
| Sp(4) = Spin(5), 4 + 4 | 3 | -31/3 | -9 |
| SU(2), four doublets | 5 | -106/3 | -98/3 |
| SU(2), 4 + 4 | 3 | -206 | -578/3 |

Here b = (11/3)c - (2/3)(matter index), and b > 0 means asymptotically free. The -31/3 agrees with Babu, Barr and Kyae's 62/3 for SO(5), which uses a generator normalisation twice as large. I also ran k = 12 and k = 16 and found no exception, but that is NUMERICAL, not a proof for all k.

*Replace* the last paragraph of section 8 with:

> **This doesn't rule the idea out.** A force that isn't asymptotically free could already be strong when SO(8) breaks, which is what Wilczek and Zee assumed. Extra dimensions would also change the sum. Making some fermions heavy at an intermediate scale doesn't help in SO(18): with C and the Standard Model unbroken, even removing every fermion that can get a mass leaves C not asymptotically free (REFEREE-2.md, exact check of all cases). The arithmetic is in `verify.py`, check H.

It is also fair to add Wilczek and Zee's own objection (page 557). The mirror mass term isn't a singlet under the electroweak SU(2) x U(1), so if SO(8) breaks and becomes strong at 10^10 GeV, the electroweak force breaks there too. They call this "a very undesirable result". Section 7 says "If SO(5) confined, the three singlets would be left". That should be "might be left", because confinement could also break the electroweak force or leave massless composites.

**3. The heading claims more than the proposition.** "The extra force can't grow strong by itself" is false for SO(14), as Proposition 4 itself says. *Use:* "Side result: for SO(18) or larger, the extra force can't grow strong by itself".

**4. The status paragraph at the top** says nobody but the author has checked section 8 and Corollary 3. Update it to point here.

## Optional improvements

**5. A real bound for "probably very large" (Corollary 3).** *Replace* "We haven't built the smallest example, and it is probably very large" with:

> Such an example always needs a multiplet with more than 10^32 components. On H the one relation is v_1 + ... + v_5 = 0. So Q is divisible by 1 - e^f for f = w_3 + ... + w_7, and, being Weyl invariant, for all 336 forms ±w_i1 ± ... ± w_i5 (counted up to overall sign). These are different primes, so Q is divisible by their product. That product is Weyl invariant with highest weight (120, 40, 8, 0, 0, 0, 0). So some μ is at least that, and its multiplet has highest weight at least (241/2, 81/2, 17/2, 1/2, 1/2, 1/2, 1/2), with dimension at least 2.4 x 10^32.

This gives a stronger corollary. *With only the Standard Model or SU(5) unbroken, Corollary 3's conclusion still holds for any matter whose irreducible multiplets each have fewer than 10^32 components.* For model building, the exception doesn't exist. The README's "it can be a stranger mixture" could say so.

Why the details work: f is a primitive vector in the weight lattice of Spin(15), because f/2 isn't a weight, so 1 - e^f is irreducible and its zero set is connected and is exactly the torus of H. The product has no sign under any simple reflection (checked by computer). "At least" means the difference is a dominant weight, and Weyl's formula grows with that. The leading weight is taken in dictionary order.

**6. Proposition 4 holds for every embedding.** It is stated for C inside the standard Spin(k). That isn't needed.

- *Spin(n) with n ≥ 22:* the argument in fix 1 never uses where C or SO(10) sits.
- *n odd or a multiple of 4:* the spinor is self-dual, so the net number is zero.
- *n = 18 and n = 14:* the only embedding of SO(10) is the standard one, because its next self-dual representation without a singlet has 20 dimensions.

If only the Standard Model is asked for, SO(18) still works. I listed all 167 simple subalgebras of so(18) (type and vector representation). Seventeen are asymptotically free. Only SU(6) to SU(9) among them have singlets in the half-spinor, and the part of so(18) that commutes with those doesn't have room for SU(3) x SU(2).

**7. Corollary 3, proof.** After "works on that torus", add: "The constants relating w_i to v_i are ±1, because they are already ±1 on the Standard Model's torus." Without it the reader has to supply why V is still (2,2) + 10 with K's own weights.

**8. The surviving SO(14) case may not confine either.** An SU(2) with 16 doublets is SU(2) with eight flavours. Its two-loop coefficient has the opposite sign, and a lattice study (Leino and co-authors, [1701.04666](https://arxiv.org/abs/1701.04666), abstract) reports an infrared fixed point. "Asymptotically free" isn't the same as "confines". One sentence would do.

**9. SO(18) here means without gravity.** With Lorentz symmetry inside the group, add four dimensions: the half-spinor of SO(3,19) has the matter content of SO(18)'s. Say so, since the rest of the page uses n with gravity included.

## What I tried before reading the proofs

| Attack | Result |
| --- | --- |
| Corollary 3: is the rank really 7? | Yes for Pati-Salam, 6 for the Standard Model, with v_1 + ... + v_5 = 0 as the only relation |
| Extra U(1)s in K acting on families but not on the vector | No room: the family formula fixes the charges through the same v_i |
| Dividing by an excess that vanishes | Safe. It is non-zero, and functions on a connected torus have no zero divisors |
| Cancellation among several multiplets | Excluded at rank 7, because a character is fixed by the maximal torus |
| Section 8: every simple C in Spin(k), every embedding, k = 3 to 10 and 12 | The only asymptotically free case with a non-zero net number is SU(2) in Spin(4), net 2 |
| Triality, so that SO(8) acts through a different 8 | All three have b = 2/3 and net zero |
| Unusual embeddings such as SU(2) with 8 = 4 + 4 | Net three, but very far from asymptotically free |
| Products of forces | Hold. No proper subgroup of Spin(8) has an asymptotically free factor |
| Supersymmetry | Worse, as claimed: 3c is at most 15 for proper subgroups, against 32 |
| E6: is the map injective? | Yes. An ideal can only be a sum of the simple factors and u(1), and each acts |
| E6: is the rank-6 image a root subsystem? | Yes. It contains a Cartan subalgebra, so it is a sum of root spaces |

## Line by line

- **Corollary 3.** Correct. "Every other multiplet comes paired with its dual or is self-dual" follows because irreducible characters of Spin(14) are independent. The failure argument is also correct: the sign in Lemma 1 is the same for every μ, so negative coefficients really are handled by swapping to the dual, and Q must contain some μ ≠ 0.
- **E6.** Correct. The point that sl(2,C) is simple as a *real* algebra is what makes the repair work: one Lorentz factor can't be lost without the other. All 720 A2 pairs in E6 have 12 orthogonal roots and at most two that are mutually orthogonal.
- **Proposition 4.** Correct. The index of s± is 2^(k/2-4), the matter index is 32 j 2^(k/2-4), and c ≤ j(k-2). In the k = 8 list, A4 and C3 don't in fact fit in so(8), which is harmless. "One-loop" is stated, and b = 0 never occurs.

## How to check

From `scripts/referee2/`. Nothing is imported from the author's or the first referee's code.

```
python corollary3_e6.py     # ranks, the 10^32 bound, E6; under a second
python hidden_force.py      # section 8, every simple subgroup; about 2 seconds
python heavy_pairs.py       # fix 2; about 2 seconds
python any_embedding.py     # point 6; about 3 seconds
```

The author's `verify.py` also passes. I opened Wilczek and Zee (scan on a Munich course page), Babu, Barr and Kyae (PDF) and the abstract of 1701.04666. I did not search for earlier versions of Corollary 3.
