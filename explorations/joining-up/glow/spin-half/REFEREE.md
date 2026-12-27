# Referee's report: electrons, light and massive spin 1

**27 December 2026. One AI referee, who wrote none of this work. No specialist has checked it.** It covers [PROOF.md](PROOF.md), [README.md](README.md) and [DEAD-ENDS.md](DEAD-ENDS.md). I read the claims first, tried to break them, and only then read the proofs. My code is in [referee-code](referee-code) and shares nothing with `scripts/`. Items marked **[mine]** are new here, so nobody has refereed them.

## 1. Verdicts

| Statement | Verdict |
| --- | --- |
| **Theorem A:** massive Dirac particle, any mix, order G or G² | **STANDS WITH CHANGES.** The result is right. Section 2 of the proof covers contact terms from the record's noise only. A short lemma covers the rest (repair 1) |
| **Theorem B:** light and one massive Dirac particle, at order G² alone | **STANDS WITH CHANGES** (repairs 1 and 2). There's no tuned case |
| Formula (2) for A, and its double pole | **STANDS.** Derived again by hand and by contour integral |
| The tuned case at order G | **STANDS.** There's a one-line version (repair 3) |
| Light: A = 2Q⁴ f2, and no exception for pure friction | **STANDS WITH CHANGES** (repair 2). It needs uniform Gaussian noise, as the text says |
| Massive spin 1, no tuned case | **STANDS WITH CHANGES.** a and b were fitted. They're now exact (repair 4) |
| Massless spin 1/2, f2 not zero | **STANDS** |
| Massless, trace-only: "the rate is still infinite" is FALSE | **STANDS.** But the README says more than the proof does (repair 5) |
| Tuned mix also glows at order G², NUMERICAL | **STANDS** as numerical evidence |
| Sizes: about 1 GeV and about 4 GeV | **STANDS** as orders of magnitude |

With repairs 1 to 5, I'd call these PROVED at lowest order, for the setting in the [main proof](../PROOF.md), with one fresh reader needed for the parts marked [mine]. It doesn't meet this project's bar, and the README rightly says so.

## 2. Trying to break it

I looked for a causal, relativistic pull, not zero, with uniform Gaussian noise that's independent of the record, and a finite rate.

| Attempt | What happens |
| --- | --- |
| Tune f2 and f0 so that an electron has no pull on its twin | Glows at order G, at every phase of F |
| Choose the mix freely, and differently at the two kicks, to cancel the spin sum (Dirac and massive spin 1, 12 settings each) | Never zero. The least was a tenth of the largest, with the four parts scaled to the same size |
| Pure friction on light | Dark at order G. At order G² the double pole is there, because F is real and not zero at spacelike p |
| Let decoherence have a different contact term from the record | Changes only pairs with J of 2 or less (section 3) |
| Rescale the electron's field, reorder operators in time, or use the equations of motion inside T | The same |
| Noise with a rest frame | The chance stayed above the bound in every direction, in 12 random cases |
| Mass going to zero with a trace-only pull | The bound falls as m⁴. It's zero only at m = 0, as the proof says |
| **Add a coupling with two derivatives on the electron** | **This gets past "J of 3 or more".** Its contact terms reach J = 3. A free Dirac particle doesn't have one, so the theorem is safe. See repair 1 |
| Noise tied to the record | Excluded by the setting. The way out in [REFEREE-CHANGES.md](../REFEREE-CHANGES.md), section 5, applies here too: **the claim is about the part of the pull that the record carries** |

## 3. Do the proofs survive the two known traps?

**Independent noise: yes.** It's now in the main proof's setting, which this proof borrows.

**Contact terms from decoherence: yes, but the proof doesn't say why.** Section 2 lists the terms that come from expanding the vierbein action. Those are the record's. Decoherence couples through T[h], so two decoherence kicks have a different contact term, or none. The terms also depend on how the operators are ordered in time, which can bring in a frame vector.

**Lemma [mine].** *Any local operator that makes one electron pair, with at most one derivative on the fields, makes only J of 2 or less. This holds whatever gamma matrices, kicks or frame vectors it contains.*

*Proof.* The product psibar Gamma psi holds only Lorentz scalars, vectors and antisymmetric tensors, for all 16 choices of Gamma. So it carries J of 0 or 1. Derivatives of the whole product give the pair's total momentum, which has no direction in the rest frame. One derivative of psibar relative to psi is one vector, so it adds at most 1. Kicks and frame vectors are fixed numbers that the operator is contracted with. They don't act on the pair. ∎

**Why it's enough.** Each vertex has at most one derivative, and the line between them has one more in the denominator than in the numerator. So every term in which that line cancels has at most one derivative. That covers the vierbein's second order, the spin connection, field rescalings, parts of T that vanish on shell, and time ordering. For the two-quanta state,

  psi(n) = X(n) B1 B2 + (local term) x1 x2,

where x is the decoherence part of the kick. Keeping J of 3 or more removes the second piece, however the quanta overlap.

*Checked* (`spin_and_pole.py`): all 16 matrices, with all indices free, have a J >= 3 share of 10⁻¹⁴ with no derivative or one. With two derivatives it's 0.5.

**For light and massive spin 1,** the local operators are A_a A_b and F_ab F_cd with no further derivative. For massive spin 1, the line's mass term adds nothing else: the only leftovers from time ordering are constants in the (A_0, A_0) and (F_0i, F_0j) pairs, which I checked by hand. F_ab has spin 1, so FF carries J of 2 or less with all four indices free. `break_it.py` finds a J >= 3 share of 10⁻¹⁵.

## 4. Line by line

| Step | What I did | Result |
| --- | --- | --- |
| 1. Vierbein, spin connection and contact term | Derived the second-order spin connection by hand from zero torsion: (i/16), as stated. Built the amplitude from the operator's own expansion | Correct |
| 1. Shift identity | X(shift, h2) + T(P)·(Lie derivative of h2) = 0, on both legs, for all three fields | 10⁻¹⁵. Without the spin connection it fails |
| 2. Low J is a polynomial of degree 3 or less | A(n) has L up to 2, B(n) has L up to 3 | Correct for spin 1/2. For spin 1 it's degree 4 |
| 2. X3 is conserved | By hand: the leftover is a total derivative of T plus terms in T, so it's one T(P). Each half alone could reach J = 3, so both orders of the kicks are needed | Correct. 10⁻¹² on both legs |
| 2. J of 3 is the lowest safe cut | Tried J of 2 or more | Not conserved. So 3 is right |
| 2. Weak self-interaction, one quantum left | As in the main proof. J is conserved between orders, so nothing interferes with J of 3 or more at order G² | Correct |
| 2. Bound (1) | Lemma 4 for each direction and each spin state, then the triangle inequality | Correct |
| 3. The inner line leaves one number | (l+m) p (l+m) = 2 l·p (l+m), and [l,p] gives zero | Correct |
| 3. Formula (2) and its working | By hand, from traces | Correct |
| 3. Size and sign of the pole | Contour integral, m = 1 and 0.4, random strengths | -A A/2 to 12 digits |
| 4. Tuned case | R2 and R0 from pair states made at rest | (s-4m²)(8m²+3s)/6 and 2m²(s-4m²)/3, to 8 digits |
| 4. Infinite boost sum | At fixed P the kicks and the pair's direction are integrated over, and \|t\| depends only on Lorentz products. So the bound depends on s alone, and the integral of d³P/P0 is infinite | Correct |
| 5. Light | Same contour code | +A A/2 to 12 digits. The strength at order G is 2s², the crossed A |
| 5. Massive spin 1 | Exact algebra, then six random double poles | a, b and the determinant are exact |
| 5. Theorem B | f2 not zero: light. f2 = 0: A = -(m²/3)(4m² + Q²) f0 | Correct |

**The fermion traps.**

- *Identical particles.* An electron and a positron aren't identical. For two photons the factor of 1/2 changes the rate, not whether it's zero.
- *Signs.* The antiparticle's spin sum makes the pole negative. The absolute value in (1) takes care of it.
- *Spin sum cancelling the pole.* It can't, because each factor is a single number times (l + m).
- *Massless limit.* A goes to -Q⁴ f2/2, smoothly.

## 5. Numbers from my own code

| Quantity | Mine | Theirs |
| --- | --- | --- |
| Energy by 1 GeV, trace-only | 8.01 eV/cm³ | 8.0 |
| Critical density passed at, trace-only | 3.46 GeV | 3.45 |
| The same, times 0.55 for any mix | 3.9 GeV | 4.0 (they also keep J of 3 or more) |
| Kicks from 52 to 104 micrometres only | 9.73 GeV | 9.71 |
| Electron energy that lifts a microwave photon to 3 keV | 0.96 GeV, cooling in 1.2 billion years | about 1 GeV, about a billion years |
| Kick boost for a 1 GeV pair at 52 micrometres | 1.3 x 10¹¹ | 1 x 10¹¹ |
| Least mix over trace-only, pair masses 2.4, 4, 10 and 20 m | 0.70, 0.72, 0.79, 0.87 | 0.71, 0.73, 0.79, 0.87 |
| Tuned mix over Einstein's at order G² | 0.99 to 1.10 (10 settings) | never below 0.98 |

So 1 GeV and 4 GeV are right, given the assumptions. The X-ray figure is a threshold, as the text says, not a rate limit. The critical density is the firmer claim.

## 6. Exact repairs, in order of importance

1. **PROOF.md, section 2. The worst gap [mine].** Before "These have J of 2 or less", put the lemma from section 3 above, and the sentence "This holds for the record's noise, for decoherence, and for any ordering, so (1) may use one X3 for all of N." Add: *"It uses the minimal coupling. If a coupling has more derivatives, so that local terms have up to k on the fields, keep J of k + 2 or more. The poles don't change, but A does."*
2. **PROOF.md, section 5, light and massive spin 1.** Say that local terms are A_a A_b or F_ab F_cd with free indices, whatever kind of noise they come from, and that the low-J part is a polynomial of degree 4 or less in n. Say that for light the pole is *plus* A A/(2 Q1² Q2²).
3. **PROOF.md, section 4, tuned case.** Replace the argument about phases with: *"With R2 = (s-4m²)(8m²+3s)/6 and R0 = 2m²(s-4m²)/3, equation (3) at Q² = -s gives F2 R2 + F0 R0 = 0. So the rate is at least |F2| R2 + |F0| R0 - Im(F2 R2 + F0 R0) = 2|F2| R2."* This is the main proof's step 5 again. The present argument is also right.
4. **PROOF.md, massive spin 1.** Replace "fitted to exact numerical values" with "derived exactly (`referee-code/proca_exact.py`)".
5. **README.md, table, massless spin 1/2.** "A trace-only pull makes none" is too strong. Write: *"A trace-only pull makes none at order G, and none with J of 3 or more at order G²."* PROOF.md already has the caveat about pairs with J = 2.
6. **Theorem A, "whatever the noise".** Write "whatever its strength, memory or rest frame", since it must be Gaussian, uniform and independent of the record.
7. **README.md, first paragraph.** The claim is about the part of the pull that the record carries. Say so, as the main page does.

## 7. What I didn't check

- The rows for finite time, the count of electrons beyond a factor of 2, and the X-ray budget itself, beyond a rough look.
- The least mix for pairs heavier than 20 electron masses.
- Any literature. Nobody has searched for this part, so don't call it ours yet.
- Protons, electric charge, strongly non-Gaussian noise, and anything past the lowest order.
- I read their `nonzero.py` and saved outputs after my own runs, but didn't rerun their scripts.

## 8. Code

| Script | What it does | Time |
| --- | --- | --- |
| `kicks.py` | Amplitudes for all three fields from the action, and the split by J | - |
| `shift_identity.py` | The coordinate-shift identity | 1 s |
| `spin_and_pole.py` | J of contact terms, conservation, the double poles | 90 s |
| `break_it.py` | Strengths at order G, free mixes, the tuned case, noise with a frame | 2.5 min |
| `proca_exact.py` | Exact algebra for massive spin 1 | 5 s |
| `mixes.py` | Least mix for slow kicks, and the massless limit | 50 s |
| `energy.py` | The GeV figures | 1 s |

Outputs are next to the scripts.
