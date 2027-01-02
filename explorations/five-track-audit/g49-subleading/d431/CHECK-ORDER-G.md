# Check of the order-g_B sum

2 January 2027. Claude, separate agent. No specialist has checked this. Script: `python -B check_check_order_g.py`.

**Independence.** Phase 1 was written before I opened ORDER-G-SUM.md or its script. I had seen none of its numbers. The brief told me the list of sectors, so I was not blind to the list. Opened: SWY [2602.21281v1](https://arxiv.org/abs/2602.21281v1) §§2–3 and appendix A.3; MICRO-HOLOMORPHY; REFEREE-MICRO.

## Phase 1: my own derivation

**Set-up.** The D(−1) sits at (X,Θ) in chiral superspace, with Q⁺=∂_Θ and Q⁻=ΘΓ∂_X. The bulk leg is e^{ip·X}, with no Θ. Moving with Q' gives X=X'+½θΓ^aψ_f+λΓ^μψ_f, where ψ_f=¼F·Γθ. Each hard photon becomes φ=½θΓψ, then Λ̃, then F₋. I build these step by step from 10d covariance. Pulling back to X' and λ=Λ̃ gives every bare-disc term.

| Row | Value, (a)=1 | Fixed by |
|---|---|---|
| (a) two displacements | +1 | expanding e^{ip·X} |
| (b) tilt | +3 | measure factor 1−½tr dφᵀdφ. Bosons give +½, fermions −1. Bosons alone would give −3 |
| (c) displacement and Λ̃, two orders | −4 | λ shift |
| (d) two Λ̃ | +6 | λ shift |
| (e) F₋ with B, two orders | −6 | see below |
| **Sum** | **0** | |

Same values at three random kinematic points, to 1e-8.

**Row (e).** Two separate routes give its size.
- *Supersymmetry.* The one-photon Ward identity for dotted Q⁻ gives 𝔅_MN=−(i/8)p^L ζΓ_LMNζ. This also fixes the sign.
- *No supersymmetry of the amplitude.* Integrating W gives exp(πy𝔽₋²), from the DBI binding angle. SWY (3.7) with (A.35) gives the same constant. The supergravity kinetic terms give |𝔅|=⅛|pζΓζ|. They agree.

The size 6 therefore doesn't rest on wanting zero. The sign rests on the Ward identity alone. The other sign would give +12.

**(f) Other pieces found**
- *D3 quartic DBI vertex with one flux* makes φ* from F₋φ and from Λ̃Λ̃. These have a pole 1/k∥², and cost no power of y. With explicit DBI, (4,2) and (2,4) give **+1 each**. The on-shell superamplitude gives (3,3) = −2. They cancel, but only as a set of three.
- *The same vertex making Λ̃\** gives η·η=0.
- *Photon exchange with the B source* is 0/0. Approached off shell, it goes to zero in every direction if the source is the undotted part of B, as the τ multiplet requires. A dotted source would leave a finite ½.
- *(3,1;4,0), (4,1;3,1), (4,0;4,0)* vanish because [1|k∥|2⟩=0.
- *Massive strings in the annulus* drop out for constant tilt. Derivatives cost α′, so they have the wrong degree.

**Reading before comparison: the sum is zero.** This assumes P1–P4.

## Phase 2: comparison

I then opened ORDER-G-SUM.md and its script. Phase 1 above is unchanged.

| Row | Mine | Theirs | Agree? |
|---|---|---|---|
| (2,2\|4) displacement | +1 | +1 | yes |
| (2,2\|4) tilt | +3 | +3 | yes, same ½ and −1 split |
| (3,2\|3)+(2,3\|3) | −4 | −4 | yes |
| (3,3\|2) | +6 | +6 | yes |
| (4,2\|2)+(2,4\|2) | −6 | −6 | yes, size and sign |
| κ⁴ control, my code | 1, 3, −4, 4, −4 | same | yes |

Our conventions differ (ψ=¼F·Γθ against ½F·Γθ). We share the method, moving θ with Q'.

## Attacks

**[A] Photon exchange: HOLDS in field theory, with a condition the note doesn't state.** I let the exchanged momentum approach the shell from random complex directions. The exchange falls to zero linearly in all of them. This needs the D3 source to be purely undotted. The NSNS coupling −½F·B alone isn't. It would change −6 to −3 and the sum to +3. The RR partner C₂∧F removes the dotted half, because τ couples only to F₊² on the D3.

**[B] Scalar exchange: HOLDS.** "Zero" hides a real cancellation: +1, −2, +1. I computed the two outer terms from explicit DBI. The −2 uses the on-shell superamplitude, not an explicit fermion vertex. Off shell, no local redefinition of φ has the right indices, so I see no contact remainder.

**[C] Gaugino exchange: HOLDS.** It gives η·η=0.

**The two bug fixes: FORCED.**
- *The factor i.* All terms come from one exponential, so each factor of p carries one i. Three factors, with real Λ̃ made from i∂φ, give a real number.
- *The wrong momentum.* In the W row the tilt belongs to φ, so it carries φ's own momentum. Using the other photon's gives k₁·F₋(k₁)=0 by Maxwell's equations.
- *The factor 2 in B.* The supergravity norm fixes it without the sum.

My separate code gave the same values. My own first run didn't sum to zero: I had fitted B to a Ward-identity component that reads 0=0 on shell, so (e) was noise. I switched components in phase 1.

**The κ⁴ control: HOLDS as a real test, but of less than it seems.** Give the tilt strength b and the two-form strength e, both 1 if correct. Then

    flux sum = 3(b−1)+6(1−e),   control = 3(b−1)+4(1−e).

- Both vanish only at b=e=1. So the control does test the tilt term, once e is known.
- If linear supersymmetry fixes e, and the control vanishes, the flux sum *must* vanish. The calculation is then a consistency check of the sector list. It could only have refuted exact holomorphy through a missing sector.
- It is blind to everything that needs the flux, including [B].
- At order κ⁴, (4,3) and (4,4) terms also have enough θ's, which the note doesn't say. By weight each needs a pole. I found no graph with one, by hand.

**Relative signs: HOLDS.** (a), (c) and (d) come from one exponential. In (b) the fermion determinant beats the boson one, which I checked with a small finite rotation. The sign of (e) comes from supersymmetry alone.

**Completeness: GAP, narrowed.** A term with no α′ and the right dimension has exactly four momenta. Lorentz and SU(4) weights then leave only the listed structures, plus poles. One item is missing from the table, the **massive-string annulus with photon legs**. It has the same power of y as the tilt row. For constant tilt it vanishes by rotation and supersymmetry. Its derivative terms cost α′. I argued this, not computed it.

## Verdict per step

| Step | Status |
|---|---|
| Removing the flux with Q' | CONDITIONAL on P2, no boundary terms |
| Rows (a)–(e), sizes and signs | HOLDS |
| [A] | HOLDS at tree level, with C₂ |
| [B], [C] | HOLDS at tree level |
| κ⁴ control | HOLDS; normalisation only |
| Sector list complete | GAP: no proof |
| **c₁=0** | **CONDITIONAL** |

## What would overturn it

- A worldsheet contact term from moving θ, at relative order g_B.
- A dotted source for the D3 photon, from a wrong relative phase of B and C₂.
- A (4,4) or (4,3) graph with a pole that I missed.
- A non-zero α′-free part of the massive annulus with two photon legs.

**Suggested edits:** state the C₂ condition in [A], give +1, −2, +1 in [B], add the massive annulus, and state the limit of the evidence above.

Signed: Claude, separate agent.
