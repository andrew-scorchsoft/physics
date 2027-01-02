# Recheck of the revised annulus manuscript

2 January 2027. Claude, as a fresh referee. I did not write the revision and did not read the earlier reports. Not blind: I had the manuscript. No human specialist has checked this. The text judged is [PAPER-DRAFT](../thesis-synthesis-20270101/PAPER-DRAFT.md) as revised; page numbers are the printed ones in the thesis [2].

**Verdict on the version I was given: REPAIRABLE, by edits to the text only.** No number in the new parts is wrong. One argument (section 3) does not prove as much as it says, one statement about the source (section 6) is unfair, and one open question (section 6) can be mostly closed. The replacements below were put in while I was finishing, and I compared the edited text with the old one sentence by sentence. **With them the verdict is PASS WITHIN STATED SCOPE.** The scope is the local term for the stated section and germs, not a coefficient. The replacement text and the argument in defect 2(b) are mine, so nobody else has checked them.

Own scripts, importing nothing from the repository: [b_recheck_ratio.py](b_recheck_ratio.py), [b_recheck_germs.py](b_recheck_germs.py), [b_recheck_matching.py](b_recheck_matching.py), [b_recheck_sources.py](b_recheck_sources.py). All exit 0. The longest takes about 45 seconds.

## What I confirmed

| Item | Status | How |
|---|---|---|
| Quotations from pp. 112, 115, 116, 149 | correct | read from page images |
| No term for the jump anywhere in the printed chapter 2 | confirmed as a reading | see below |
| (2.91) and the p. 114 range are interchanged | NUMERICAL | sewing (2.86) in (2.90) covers 2πt > log α², 1/L < u < π−1/L. (2.108) also integrates the CO–(O) region over t below log α²/2π |
| 9/128 + 5L/(64π), and 1/8 − 3L/(64π) with (2.155) | PROVED (arithmetic) | S = 16π − 6L, a₁ = S/(128π) + 1/128 |
| NS density −8 csc²u dT du against auxiliary −cot²u du, same sign | PROVED, given the sewing rule and free fields | new derivation with one Gaussian rule for both fields, sign not inserted |
| 8cot u dT; 12cot u dT + 4du; flat circles 10cot u dT + 4du | NUMERICAL | displayed kernels averaged on finite circles, three values of u and two sets of radii |
| Rescaling shift 4∫h csc²u du, and 4πε | NUMERICAL | from the Möbius maps. At L = 160 and ε = 0.3: 3.73991 against the exact finite-L 3.73991, limit 3.76991 |
| 140.0017517 and −140.0026567 at α = λ = 640 | NUMERICAL | own theta functions and sewing |
| The cancellation is an identity | PROVED at the order used | central is Stokes. 2 sin u F_NS → P₄ − P₃ = −P₂ as u → 0, so the 1/u part, the only source of L/α², cancels against the Ramond part |
| A = 2i/π, a₀ = −1/32, and −1/64 for the printed (1.47) | PROVED (arithmetic) | (1.47) prints 2√2/π |
| Removed table described accurately | confirmed | seven rows, three of them not the printed ones. With the printed position row L does not cancel |
| Reproduction commands | all 12 scripts exit 0 | about 90 seconds in total, slowest 39 |

**Where I looked for the missing term.** Section 2.2.2 and Figure 2.5 (pp. 90–93), section 2.4 (pp. 110–124), the discussion (pp. 101–104), and section 2.7 (pp. 149–155).

- Page 116 makes the C(OO) placement the same as the vertex's, and Figure 2.5 puts vertical segments only on the two side walls.
- Pages 86 and 118 drop every propagating state except κ¹, so the Ramond part of the C(OO) region contributes nothing.
- The remarks that vertical integration is needed on pp. 112, 115 and 122 concern other walls: the side of the C(OO) region, and the disc with two κ¹ legs, where it gives zero.
- The theta functions enter only through (2.93), (2.98) and (2.110), and the last two cancel.
- The Ramond zero modes enter only through 16ΔV = 16π in (2.65), which has no L. So as printed it cannot hide a term 16L.

## Defects, in order of importance

### 1. Section 3: the second derivation fixes only the dT part

The argument uses dF = H_V − H_p. A term F_u du with F_u independent of t has no effect on dF. The manuscript's own second representative shows that this matters. The same argument there gives 12J = 24L − 12π, and the wall is 24L − 8π. What is missed is exactly the 4du.

The dropped boundary terms are also described too narrowly. At a cut-off T_M, the integral of 8csc²u over the region above the interface is exactly

    −8J + 16 cot(u₀)[T_M − T_*(u₀)].

The second term comes from the side edges u = u₀ and π − u₀. They are not corners or the q → 0 end, and the term is larger than the one kept. The sign and the factor 8 of the dT part are sound. The step to "the finite part is −8J" needs F_u = 0, which comes from the table in section 4.

Two smaller points. The "eight net states" are ten matter states less two ghosts. And the later "two further checks" are not separate: the first uses the same NS density and the same descent identity.

**Replace** from "Sewing the eight net massless NS states" to the end of that paragraph with:

> Sewing the massless NS states with the same disc and operator order (ten $ce^{-\phi}\psi^\mu$, less the ghost pair $ce^{-2\phi}\partial\xi$, $c\eta$) gives the density $-8\pi\csc^2u\,dt\,du$. The spin sum with both changers on the closed puncture vanishes, (2.93), so the Ramond part is $H_V=+8\pi\csc^2u$ at long neck, where $H_p\to0$ (section 6). Moving the changer throughout the propagator region must give the same amplitude as leaving it and filling the gap, so $\partial_uF_t-\partial_tF_u=H_V-H_p$. With reflection antisymmetry this fixes $F_t=-8\pi\cot u$, hence $-8\cot u\,dT$ on the interface, against $-\cot^2u\,du$ for the auxiliary loop. The $dT$ parts therefore have ratio $+8$. The argument does not see a term $F_u\,du$ with $F_u$ independent of $t$. For the transverse representative $F_u=0$ by the table in section 4, and the wall is $-8J$ in raw units. For the second representative the same argument would give $12J$ and miss the $4\,du$. In the equivalent integral of $H_V$ over the region above the interface, the side edges $u=u_0,\pi-u_0$ give a further $16\cot u_0\,[T_{\max}-T_*(u_0)]$, which is not part of this wall. The argument uses the spin-sum weights and the placement of $X_0$ on the Ramond neck. Two independent scripts carry it out from disc correlators ([b_disc_ratio.py](../precursor-review-20270102/b_disc_ratio.py), [b_recheck_ratio.py](../precursor-review-20270102/b_recheck_ratio.py)).

**Then replace** "Two further checks are available. Direct NS sewing gives $-8\pi\csc^2u\,dt\,du$ before removing the ground trace, equal to the raw horizontal spin sum; the Ramond spin has opposite sign. The descendant identity $H_V-H_p=\partial_u F_t-\partial_tF_u$ fixes $F_t=-8\pi\cot u$ with reflection fixing the additive constant. For separated" with "One further check is available. For separated", and "Neither check uses" with "It does not use".

**In the abstract replace** "and a second argument from disc sewing and Stokes' theorem agrees" with "and a second argument from disc sewing and Stokes' theorem agrees for the $d(\pi t)$ part".

### 2. Section 6: removing the L₀ = 0 Ramond states does not cancel the term

This can be settled for the propagator. Two facts do it.

**(a) The sewing boundary does not know about the projection.** Moosavian, Sen and Verma [3] sew open punctures by (2.8) with 𝒢 inserted, allow this on one surface in section 5, and choose the elementary vertex to fill the gap up to the s = 0 boundary (pp. 16–18, 29–31). The s = 0 term in their identity (5.5) is a sum over **all** open basis states with ⟨φ̃|𝒢|φ̃⟩. The L₀ = 0 states are in it. Gauge fixing comes later and acts only on the propagator, s > 0. KNOWN.

> **Corrected later the same day.** The conclusion of (b) holds, but not the reason given. X₀ doesn't vanish on the whole L₀ = 0 level, and the last term starts at w¹, not w². What vanishes is b₀X₀. See [B-ZERO-MODE-READ](B-ZERO-MODE-READ.md). The manuscript uses the corrected argument.

**(b) Those states contribute nothing to the propagator region once the changer is on the neck.** PROVED, for zero open-string momentum.

- At L₀ = 0 and b₀ = 0, the picture −3/2 states are β₀ⁿ acting on c e^{−3φ/2}S, with ghost number 1 − n. The picture −1/2 states are γ₀ⁿ acting on c e^{−φ/2}S, with ghost number 1 + n.
- X₀ = {Q, ξ₀} keeps the ghost number. It commutes with b₀, because {b₀, ξ₀} = 0, {Q, b₀} = L₀ and L₀ commutes with ξ₀. So it can only join n = 0 to n = 0.
- There X(w) acting on c e^{−3φ/2}S has terms starting at w¹ (matter, since ∂X has no momentum to contract), w¹ (c∂ξ) and w² (the b e^{2φ} term). None is constant, so X₀ = 0 on these states and H_p = 0 at this level.
- This agrees with ∂_uF_t = 8π csc²u = H_V, where the two sides come from different calculations.

So taking these states out of the propagator removes zero. It cannot cancel the wall. It also shows how the term can get lost. With both changers on the closed puncture, as on p. 116, the L₀ = 0 part of the region beyond the interface is not zero. It equals the wall plus edge terms. Dropping it without the wall drops the wall.

What is left is the integral over the sixteen θ. The printed 16ΔV has no L, so it cannot cancel 16L. A finite compensation there, or in the gauge and position measures, is not excluded. **What would decide it:** derive the θ Jacobian from the disc vertices with (2.173) on every Ramond sewing, and check that the sum of all terms is free of L and of ε in section 4.

**Replace** in section 6 from "Those are the states" to "that is an argument and not a proof." with:

> Those are the states that the prescription removes from the propagator and treats as collective coordinates. That removal does not cancel the wall. In [3] the elementary vertex is chosen to match the sewn surface at the boundary of the sewing region, and the boundary term in the identity (5.5) there sums over all open states, before any gauge fixing. The removal acts only inside the propagator region. There, with $X_0$ on the neck, the $L_0=0$ part of the two-form already vanishes, because $X_0$ annihilates $ce^{-3\phi/2}S_\alpha$ at zero momentum ([recheck](../precursor-review-20270102/B-RECHECK.md)). What is not excluded is a compensating term in the integral over the collective coordinates themselves. The printed value $16\Delta V=16\pi$, (2.65), contains no $L$ and so cannot cancel $16L$, but a finite part has not been checked.

**Replace** in section 1 "This step is ours. It is supported by picture counting (section 2) and by the general construction in [3], (1.9)." with "[2] does not make this step. Picture counting requires it (section 2), and the general construction in [3] prescribes it: (2.8) and the text after it insert $\mathcal G$ of (1.9) when open punctures are sewn, and section 5 there allows this on a single surface." **Replace** "What we cannot exclude is a compensation in the treatment of the $L_0=0$ Ramond states, which the prescription removes from the propagator and which carry the whole ordered term (section 6)." with "The whole ordered term comes from the $L_0=0$ Ramond states, which the prescription removes from the propagator. That removal does not cancel it, but we cannot exclude a finite compensation in the integral over the collective coordinates (section 6)."

**Replace** the specialist test's "for example in the treatment of the $L_0=0$ Ramond states?" with "for example in the integral over the fermionic collective coordinates?", and open question (i) with "Does the fermionic collective-coordinate integral, derived with the same $\mathcal X_0$ rule, contain a term that compensates the interface term?"

### 3. Section 6: the printed disc entries do combine

The manuscript says that the printed entries "do not combine this way by themselves", that taken literally they cancel, and that the relative phase is an input. That is unfair. On pp. 28–29 the thesis calls the axion δτ₁ and the dilaton δτ₂, as it does on pp. 163–164. With those labels (1.41), (1.46) and (A.25) add to 2i/π. They cancel only with the labels in the one sentence after (A.28). The thesis also fixes the phase and the size a second time. (1.43) and (1.45) in (A.25) give modulus 2√2, which is the printed (2.57), and dividing by the √2π of (1.44) gives 2/π. So the error is confined to (1.47).

**Replace** from "This is a correction of an apparent extra" to "but the size is confirmed separately: with" with:

> The printed (1.47) has an apparent extra $\sqrt2$. The entries (1.41) and (1.46) add in (A.25) when $\delta\tau_1$ is the axion and $\delta\tau_2$ the dilaton, as on pp. 28–29 and 163–164. They would cancel only with the labels in the sentence after (A.28), which are exchanged. The value is confirmed inside [2]: (1.43) and (1.45) combine in the same way to modulus $2\sqrt2$, as in (2.57), and dividing by the factor $\sqrt2\pi$ of (1.44) gives $|A|=2/\pi$. The size is confirmed separately: with

### 4. Section 4: which circle, and what was checked

"An averaging circle that is flat in the strip coordinate" does not say which circle. It is the pair of circles about the closed puncture and its reflection. Making only one of them flat gives 11. The finite part then becomes −6π, which should be said. And the L-dependence cancels only with a position row that differs from the printed one.

**Replace** "An averaging circle that is flat in the strip coordinate instead gives $10\cot u\,dT+4\,du$ for the second representative." with "If the two averaging circles, about the closed puncture and its reflection, are flat in the strip coordinate instead, the second representative gives $10\cot u\,dT+4\,du$, with ordered finite part $-6\pi$. The first is unchanged."

**Replace** "That compensation has been checked only for the dependence on $L$." with "That compensation has been checked only for the dependence on $L$, and there only with a position-trace entry that differs from the printed one (section 6)."

### 5. Section 5: units of −371/α²

The table and the quoted values are in units of 𝔯. The −371/α² is the residual itself. In units of 𝔯 the coefficient would be −93 at 𝔯 = 4 and −1483 at 𝔯 = 1/4. **Replace** "finite-stub residual about -0.000905, numerically about $-371/\alpha^2$ for $\mathfrak r=1/4,1,4$." with "finite-stub residual about -0.000905. The residual itself, not divided by $\mathfrak r$, is numerically about $-371/\alpha^2$ for $\mathfrak r=1/4,1,4$."

### 6. Section 1: fairness to the source

The thesis flags this problem itself, and the paper should say so. **Add** after the sentence containing (2.116)–(2.117):

> Elsewhere (pp. 86, 118) every propagating open state except the ghost mode $\varkappa^1$ is dropped at large stubs, so the Ramond part of this region contributes nothing there. The remarks on pp. 112, 115 and 122 that vertical integration is needed concern other walls. The author states that the remaining $\widetilde\lambda$ may be "due to a mistake in our calculations or a sign of some missing logical piece" (p. 104) and does not claim a finished value.

In the abstract, "for every spin structure" is an inference from the plural "diagrams" on p. 116 and the text on p. 115. **Replace** "As printed, the source calculation [2] uses" with "As we read it, the printed calculation in [2] uses".

### 7. Smaller points

- **Abstract against section 7.** "one of them from the thesis alone" contradicts section 7, where that agent also had related papers and a question pointing at this interface. Replace with "one of them given only the thesis, related papers and a question pointing at this interface".
- **An undefined object.** The "NS auxiliary loop" is never identified with anything in [2]. Before "put $U=c\partial c\,e^{-2\phi}\partial\xi$" insert "the NS auxiliary field is the ghost mode $\varkappa^1$ of [2], whose self-contraction is the entry $-\pi+2\widetilde\lambda$ of (2.115);".
- **A number that should be shown.** After "so this is an open discrepancy and not a correction." add "With that entry, the wall and the other printed entries, $L$ cancels but $S=3\pi$ and $a_1=1/32$, so cancelling $L$ does not by itself select $1/8$." Then replace "It is at most a consistency check" with "The removed table is at most a consistency check", because "It" now points at the wrong thing.
- **Display.** All local links now resolve, and the maths has been moved to fenced blocks. I did not test the rendering.

## Left over after the edits

Three small ones.

- Section 3: in raw units the second representative would give $-12J$, not $12J$. Replace "the same argument would give $12J$ in place of the full wall and miss the $4 du$" with "the same argument would give $-12J$ and miss the $-4 du$ that completes the wall in raw units".
- Section 4: `\mathrm{Im}r` has lost its space. Use `\mathrm{Im}(r)`.
- Section 7: add `b_recheck_ratio b_recheck_germs b_recheck_matching b_recheck_sources` to the last reproduction line. They import nothing from the repository.

## Is it self-contained?

For the local one-form, its relative sign and the two integrals: yes, after the edits. A reader can get the +8 from the disc argument and the section 4 kernels without [7a]. The absolute conversion S = −a_A still relies on [7a] and is not needed for the ratio. Nothing in the paper supports citing it for a₁, and it says so.

## What this leaves open

- Does the θ integral, done with the same Ramond rule, contain a finite term that compensates the wall?
- Does the full sum stay fixed under the ε deformation of section 4? That tests every entry, and it does not need the value 1/8.
