# Findings, paper by paper

This is the lead reviewer's judgement after reading all five manuscripts and every report in this folder. It was committed before `ORIGINS.md` was opened. Where reviewers disagreed, I say which view I took and why.

**Severity.** FATAL: a headline claim is false or meaningless. MAJOR: a claim misleads as worded, a needed hypothesis is missing, or the result already follows from published work and the paper doesn't say so. MINOR and EDITORIAL as usual. **Status.** CONFIRMED means someone here can show it. UNRESOLVED means a concern nobody settled.

**Count:** 0 FATAL, 10 MAJOR (all CONFIRMED), 16 MINOR, 3 EDITORIAL, 5 UNRESOLVED concerns.

**No theorem in the five papers was found to be false as stated.** Each was rederived by a specialist referee and attacked by a hostile one. Most headline results were also derived blind by an agent that never saw the papers. The problems are about what was already known, what the sharp numbers mean, and who could use them.

| Paper | Correct as stated? | New, as far as we found? | Recommendation |
| --- | --- | --- | --- |
| G24 clocks | Yes | Mostly a corollary | Major revision. Shrink to part of one short note |
| G25 magnetic | Yes | Bound and threshold are corollaries. Constructions and the time-loss theorem look new | Major revision. Specialist journal at most |
| G26 records | Yes, with an unstated sign condition | Radius theorem is a corollary. Rate theorem looks new | Reject as written. Keep the rate result as a note |
| G27 exterior | Yes | The numbers are corollaries. **The nonlinear theorems look new** | Major revision, then submit. The one paper worth publishing |
| G27 interior | Yes, checked by hand only | Looks new, in a purpose-built theory | Reject as written. Split it off |
| G28 signals | Yes | Rate is a corollary of optimal differentiation | Reject as written. Not a parent paper |

---

## Gravity 27: How much must a black hole absorb from a pulse of fixed duration?

**In plain English.** Send a long, gentle pulse of a simple field at a black hole and most of it bounces off. How little can the hole get away with absorbing? The paper shows that gravity's own nonlinear effects never let the *smallest possible* fraction drop below the one found by ignoring them. For long pulses it gives exact constants. A second, separate part concerns signals delayed inside an invented kind of black hole.

### Correctness

| Item | Verdict | How it was checked |
| --- | --- | --- |
| Field equations, Lemmas 1–2, cutoff estimates | Correct | Rederived by hand; equations also checked by computer algebra |
| Theorem 1 and corollary, interior delay | Correct as far as we can tell | Two hand checks. No numerics on this theory |
| Exponential and polynomial bounds | Correct | Hand; nonlinear runs |
| Nonlinear bound, M/I ≥ (1 + d/πr_h)⁻² | Correct | Hand; derived blind; three independent nonlinear codes failed to beat it |
| Exact infimum ρ(d) = ‖K‖⁻² | Correct | Hand; two codes reach the linear value to about 10⁻⁶ at small energy |
| Constant π² | Correct | Hand; derived blind twice; operator norm gives 9.8866 at d = 10⁴ r_h |
| Constant 4k² ≈ 80.763 | Correct for a reading at the exact end of the pulse | Hand; derived blind twice; 80.956 at d = 10⁴ r_h |

### Findings

- **27.1 MAJOR, CONFIRMED. Both constants already follow from published work.** De Cesare and Oliveri ([2305.04970](https://arxiv.org/abs/2305.04970)), eqs. (3.12) and (4.2), give a hole's mass gain from any long ingoing scalar packet. In this notation the absorbed fraction is 4r_h² ∫𝓘″² / ∫𝓘′². Minimising it is a textbook problem and gives π² and 4k² at once. The same factor is the known low-frequency absorption probability 4ω²r_h². I opened that paper and checked both equations. G27 doesn't cite it or give this derivation. (`pulses/positive.tex:24`, `pulses/compact.tex:9`)
- **27.2 MAJOR, CONFIRMED. The 4k² constant only holds if the hole is weighed at the instant the pulse stops.** Read it any fixed time later and the constant becomes 16π² ≈ 157.9. The paper's own best pulse is still being swallowed when the clock stops: at d = 10⁴ r_h, the scaled fraction goes from 81 to about 24,300 one horizon radius of time later. Three agents found this separately, one of them blind. The theorem is true and the cutoff is stated, but the title asks about a pulse of fixed duration, and for a finished pulse 4k² is the wrong answer. (`pulses/compact.tex:5-11`)

  | What the pulse must do | Read at the cutoff | Read any fixed time later |
  | --- | --- | --- |
  | Stop delivering energy (field may stay at a constant) | π² ≈ 9.87 | **4π² ≈ 39.5** |
  | Return the field itself to zero | 4k² ≈ 80.8 | **16π² ≈ 157.9** |

  The right-hand column has a written but unrefereed proof for the linear problem, plus numerical support. With self-gravity it is only a sketch, covering the 16π² case.
- **27.3 MAJOR, CONFIRMED. This is two papers.** The interior theorem uses a different theory and has a different reader. It opens the paper, while the result in the title waits until section 6.
- **27.4 MINOR, CONFIRMED.** The infimum is reached only as the pulse energy goes to zero. At real energies the fraction found was always higher, by up to ten times. "Under any fixed finite positive energy ceiling" is correct but easy to misread.
- **27.5 MINOR, CONFIRMED.** The energy ceiling plays no part in the bound at every duration. Dropping it gives a stronger, simpler theorem.
- **27.6 MINOR, CONFIRMED.** The bound can be tightened with no new idea to M/I ≥ cos²θ, where θ tan θ = d/2r_h. The gain is at most about 16%. A blind solver found it and I confirmed it separately.
- **27.7 MINOR, CONFIRMED.** The authors' scripts don't test the exact formula or either lower bound, and their "coupled" runs carry about 0.1% of the hole's mass. `numerics/` fills this gap. At T = 60 the converged fraction is 0.0618675, inside the paper's stated error, so its last printed digits aren't meaningful.
- **27.8 MINOR, CONFIRMED.** The polynomial proposition is weaker than the later bound at every duration tested (6.9×10⁻⁵ against 2.5×10⁻³ at T = 60). Make it a lemma.
- **27.9 UNRESOLVED.** Priority of the nonlinear theorem. We found no earlier example, but the Christodoulou-type literature on spherical scalar collapse wasn't searched exhaustively.

**Significance.** Small but real. Specialists in black-hole scattering and scalar accretion could use a rigorous, amplitude-independent bound. The fact that long waves are poorly absorbed is old.

**Improvements, in order.** Split off the interior part. Open with the 4ω²r_h² law and credit De Cesare–Oliveri. Make the comparison theorem the headline. Prove the finished-pulse constants with self-gravity and lead with those. Tabulate the exact ρ(d). Add order-one-energy runs. Add electric charge, which looks nearly free.

**Recommendation.** Exterior part: **major revision**, then a journal such as *Classical and Quantum Gravity* or *General Relativity and Gravitation*. Interior part: **reject in its present form**, because no motivated model uses it.

**Confidence.** About 95% on the exterior theorems, 90% on the interior theorem and 75% on priority.

---

## Gravity 24: Can radial clocks and waves distinguish trapping from cosmic expansion?

**In plain English.** Clocks and light moving along a single line can't tell whether the spheres around them are growing or shrinking. The paper asks how much extra radial data can still be matched by a trapped region. With one more coefficient matched, a flat-sliced laboratory must be narrower than 2c/H.

### Correctness

| Item | Verdict | How it was checked |
| --- | --- | --- |
| Rigidity theorem | Correct | Hand |
| Width theorem, 2c/H | Correct and sharp | Hand; derived blind; two linear programmes |
| Black-hole completion | Correct and complete | Hand; the tail is exactly Reissner–Nordström |
| Tolerance bound | Correct, 3–9 times too weak in the cases tried | Hand; linear programme |
| Any width without the wave term | Correct | Hand |
| Static receiver | Correct, and doesn't belong here | Hand |

### Findings

- **24.1 MAJOR, CONFIRMED. The width theorem is a known picture that the paper doesn't recognise.** A region qualifies exactly when it fits inside the event horizon of one observer in de Sitter space, and 2c/H is that horizon's diameter. The solutions are the general dilaton of two-dimensional de Sitter (Jackiw–Teitelboim, "JT") gravity: [1904.01911](https://arxiv.org/abs/1904.01911) eqs. (2.2)–(2.4) and [2202.03130](https://arxiv.org/abs/2202.03130) eq. (2.13). I opened both. Neither is cited. The blind solver called the answer "immediate from textbook de Sitter geometry". We found no earlier statement of the width itself. (`clocks/body.tex:126-160`)
- **24.2 MINOR, CONFIRMED. An omitted physical cost.** The wave coefficient is really sideways pressure: U = K + 8πp_⊥. With no separate cosmological constant, every strong match needs 8πp_⊥ = −3H², so it breaks the strong energy condition. The paper mentions only the dominant one. I rederived this by hand.
- **24.3 MINOR, CONFIRMED.** The number depends on the slicing: πc/H on a static slice, and no limit at all for a Milne reference. I rate this lower than the G24 referee did, because the theorem says "flat slicing".
- **24.4 MINOR, CONFIRMED.** The tolerance bound says nothing about the width theorem, because its left side is zero for constant H. For a laboratory-sized region it needs absurd precision.
- **24.5 MINOR, CONFIRMED.** The ambiguity lasts only while the experiment stays on one radial line. Two neighbouring clocks at different angles would show it. The abstract should say so.
- **24.6 EDITORIAL, CONFIRMED.** The paper shares its lapse, clock coordinates and signal formulas with G25, and neither cites the other.

**Significance.** Low as research, good as teaching. It is a clean caution for "our universe is inside a black hole" arguments.

**Improvements.** State the theorem as "fits inside one observer's event horizon". Cite the JT papers. State the pressure result. Cut the static receiver.

**Recommendation.** **Major revision**, best merged with G25 and G28 into one short note.

**Confidence.** About 95%.

---

## Gravity 25: How long can a magnetic black hole imitate expansion?

**In plain English.** The matter in this trapped region is a magnetic field obeying unusual but causal laws. How far apart can two falling clocks get? Without a cosmological constant, less than a factor of three. Above a threshold, a single law allows any factor.

### Correctness

| Item | Verdict | How it was checked |
| --- | --- | --- |
| Duration bound and fixed-law gap | Correct | Hand; bound derived blind |
| Extension lemma, sharpness, threshold λ > 1 | Correct | Hand; derived blind; explicit laws reach 2.994, 4.980 and 20.59 against 3, 5 and 21 |
| Causality of both polarisations | Holds | Hand; 1,500 random off-axis fields; source equations opened |
| Mass that closes the static region | Correct | Hand |
| Loss of clock time | Correct as a limit | Hand; adversarial pulses |

### Findings

- **25.1 MAJOR, CONFIRMED. The bound and the threshold follow quickly from known facts, and the abstract doesn't say so.** The bound is one line from the strong energy condition that causal theories are already known to obey. The "only if λ > 1" half is the known charged Nariai relation. The long examples are the near-Nariai effect of [1904.01911](https://arxiv.org/abs/1904.01911) eq. (3.60), which isn't cited. What looks new is building one causal law that does it exactly. (`magnetic/body.tex:80-100, 145`)
- **25.2 MINOR, CONFIRMED.** "Three" belongs to one family of clocks. Other clocks in the same patch, with the same signals, reach 3 + 2√2 ≈ 5.83. A tiny added mass removes the limit altogether, though the patch is then no longer exactly de Sitter. The paper disclaims other clocks but doesn't give their number.
- **25.3 MINOR, CONFIRMED.** Approaching the limit needs matter whose average sideways light speed goes to zero and whose ordinary weak-field region vanishes. The paper should state this cost.
- **25.4 MINOR, CONFIRMED.** The time-loss theorem relies on m_v ≥ 0 without restating it. The limiting bounds survive without it.

**Significance.** Low to modest, and only within nonlinear electrodynamics.

**Improvements.** Put the one-line proof first and credit it. Present attainability by causal laws as the contribution. Quote both clock families.

**Recommendation.** **Major revision** for a specialist journal, or merge.

**Confidence.** About 95% on correctness, 80% on originality.

---

## Gravity 26: When can a growing black hole copy a cosmological event horizon?

**In plain English.** Write down how the area of a horizon grows. Could the same record belong to a black hole instead of a cosmological horizon? Yes, if the last radius is below 1/√Λ. The paper also works out how fast the hole must then be fed.

### Correctness

| Item | Verdict | How it was checked |
| --- | --- | --- |
| Reconstruction and radius theorem | Correct | Hand; derived blind |
| Critical feeding rate | Correct when the ingoing expansion is negative at the first cut | Hand; derived blind; 8-decimal agreement; no varying rate beat it |
| Bracket and two-term expansion | Correct. The next term is +Ax²/28 | Hand; derived blind; 30-digit shooting |
| Bound from separate cuts | Correct | Hand |

### Findings

- **26.1 MAJOR, CONFIRMED. The radius theorem is a known area bound plus free data.** Any smooth, rising, concave radius history below the limit works. The cosmology does no work. Hayward, Shiromizu and Nakao's bound is credited, but this point isn't made. (`records/body.tex:54-87`)
- **26.2 MAJOR, CONFIRMED. The rate theorem has a hypothesis that appears only inside proofs.** It needs C > 0, which means the ingoing light is already converging at the first cut. The record doesn't contain that fact. Without it, perfectly regular solutions lower the rate for the y_b = 2.8 example from 0.329 to 0.120, and to zero if the starting mass is unrestricted. Two agents computed this separately. One sentence repairs it: require the hole to form from a regular centre. Replacement wording is in [`hostile/G26-hidden-assumption.md`](hostile/G26-hidden-assumption.md). (`records/body.tex:61-66, 126-173`)
- **26.3 MINOR, CONFIRMED.** The inverse divergence depends on the clock. In a static observer's time it is an inverse square, about 2A²/x_b².
- **26.4 MINOR, CONFIRMED.** Other matter with the same recorded stress can make the required later rate arbitrarily small. The bound belongs to matter with no T_kn on the record.
- **26.5 EDITORIAL, CONFIRMED.** No novelty paragraph, no causal diagram and no physical scale. The tabulated rates run from about 0.01 to 4 times c³/G.
- **26.6 UNRESOLVED.** The 1990s papers matching Vaidya to expanding universes weren't available in full.

**Significance.** Low. The rate theorem is a tidy piece of optimal control about a rate nobody can measure. The literature reviewer calls it the best candidate for novelty among G24–26. The senior reviewer says nobody asked for it. I think both are right.

**Improvements.** State the general theorem and make cosmology an example. Add the missing hypothesis. Name the clock.

**Recommendation.** **Reject in its present form.** Keep the rate theorem as a short repository note.

**Confidence.** About 95% on correctness, 70% on priority of the rate result.

---

## Gravity 28: Which measurements determine trapping in spherical spacetime?

**In plain English.** Is light trapped at this sphere? If you know the radial geometry exactly and control a test wave on both sides of a small region, two readings answer it. The paper finds how the best possible error scales with instrument noise.

### Correctness

| Item | Verdict | How it was checked |
| --- | --- | --- |
| Rate δ + √(δη) + ηh₀, both directions | Correct, constants uniform as claimed | Hand; derived blind; all 32 error-sign patterns; adversarial numerics |
| Gradient-limited rates, every q | Correct for all 1 ≤ q ≤ ∞ | Hand; derived blind; fitted exponents agree |
| One reading isn't enough | Correct | Hand; derived blind |
| Energy condition on the hard pairs | Holds | Hand |

### Findings

- **28.1 MAJOR, CONFIRMED. The main result is optimal numerical differentiation.** The paper's own section 5 shows that the wave just reads the ratio of two sphere radii. All three terms are then in Theorem 1 of Haimovich et al. ([2106.05320](https://arxiv.org/abs/2106.05320)), which I opened. The paper cites it but credits only the square-root term. The literature reviewer rated this MINOR because of that credit. I keep MAJOR because the abstract presents the whole rate as the result. (`signals/body.tex:2-8, 194-196, 228`)
- **28.2 MAJOR, CONFIRMED. It doesn't mention easier measurements.** Anyone able to place instruments all over these spheres could measure their areas. The angular curvature 2m/R³ alone already separates the paper's opening pair of examples. Visser ([1407.7295](https://arxiv.org/abs/1407.7295)) makes a closely related point and isn't cited. (`signals/body.tex:39, 58-62, 226`)
- **28.3 MAJOR, CONFIRMED. It isn't a parent paper.** Its proof uses none of the other four, and its bibliography says "Used for examples only". (`manuscripts/README.md:3`)
- **28.4 MINOR, CONFIRMED.** If the coefficients are known exactly on a neighbourhood, both expansions usually follow by algebra with no wave at all. The paper's hard cases are the exceptions.
- **28.5 MINOR, CONFIRMED.** "Certified future trapped" needs a value for the constant C, and none is given.
- **28.6 EDITORIAL, CONFIRMED.** The title promises a classification. The paper studies one protocol.

**Significance.** Low as physics. It is a sound worked example in inverse problems.

**Improvements.** State the reduction to differentiation first. Compare with direct area measurement. Better, replace the protocol with one source and one receiver outside the hole.

**Recommendation.** **Reject in its present form.** The useful part fits in a merged note.

**Confidence.** About 97% on correctness, 90% on the assessment of originality.

---

## What does connect G24, G25 and G28

The senior reviewer found the common statement that the papers miss, and I checked its key identity by hand. Fix the radial metric, with curvature K.

- The two beam coefficients and the wave coefficient are components of the matter stress. In particular U = K + 8πp_⊥.
- If the beams match a flat de Sitter reference, the sphere radius is R = b + φ, where φ is a JT dilaton, and 8πp_⊥ = H²(2b/R − 3).
- G24's width theorem is the case b = 0. G25's bound is the strong energy condition applied to b > 0. G28 asks which member of this family you are in.

This is a corollary of textbook facts, and nobody has searched the literature for it. It makes a better short note than three papers. It doesn't cover G26 or G27.

## Is there a meaningful scientific advance?

**A small one, and only in the exterior half of G27.** The proof that self-gravity never lowers the least absorbed fraction, at any duration or amplitude, looks new and is worth a specialist paper. Nothing here meets this repository's own bar of a step towards unification. Nothing bears on holography, entropy, information loss or the cosmology of our Universe. The papers themselves say so fairly.

## Remaining concerns nobody settled

1. Whether the nonlinear theorem in G27 has a precedent in the scalar-collapse literature (27.9).
2. Whether the 1990s Vaidya matching literature anticipates part of G26 (26.6).
3. Whether the finished-pulse constants 4π² and 16π² survive self-gravity. The 16π² sketch and the numerics say yes.
4. G27's interior theorem had no numerical test, and its constants are never computed.
5. No specialist has checked anything here. Every reviewer is an AI, probably with blind spots in common with the authors. The blind derivations reduce that risk but don't remove it.
