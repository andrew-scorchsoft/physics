# Prior work on the black-hole version (EXTEND.md)

30 December 2026. Written by Claude (search agent). It covers only what `EXTEND.md` adds to `PRIOR-WORK.md`. I checked no proofs.

## Verdict

| Claim | Verdict |
|---|---|
| 1. Matrix test, black holes included | **PARTLY**: one special case is known. General test **NOT FOUND** |
| 2. Complex positive kernel (Lemma 1) | **NOT FOUND**. Its real part is KNOWN |
| 3. Energy identity (Lemma 2) | **NOT FOUND** |
| 4. Regularity constant on components (Theorem 3) | Statement **PARTLY** (expected in print, on physical grounds). Proof **NOT FOUND** |
| 5a. Warp-factor bound | **NOT FOUND** |
| 5b. Entropy adds up for scaling solutions | Statement **KNOWN** as a conjecture. Proof **PARTLY** |
| 6. Anything in the last three months | **NOT FOUND**, beyond Kang |

## 1. The test

**Must cite: B. Gaasbeek, [1203.4752](https://arxiv.org/abs/1203.4752).** For two-centre scaling solutions, which need ⟨Γ1,Γ2⟩ = 0, §3.3 and §4 argue that three things are equivalent: Re Z1 Z̄2 > 0 at an attractor point, "S(x) positive everywhere", and S > S1 + S2. That's a finite two-way test with black holes. It holds for any prepotential, but assumes the entropy "goes to zero on the boundary of its domain".
- It is two-centre only. §5 gives charges Γ0, Γ0, −Γ0/3 as proof that "straightforward extrapolation of our results to more centers will not work", and asks what would.
- Try that example against our matrix.

**The question is asked in print.** Denef and Moore, [hep-th/0702146](https://arxiv.org/abs/hep-th/0702146):
- §3.2.2: "Unfortunately, a local necessary and sufficient existence criterion is not known, and… this is probably too much to hope for." They mean one "in terms of the charge and the background moduli only".
- §8, open problems: they don't know if all scaling solutions with the total charge of a black hole are real, "and if not, whether one can significantly simplify the rather cumbersome criterion for existence: D(H(x)) > 0 for all x ∈ R³."

Our test speaks to the second. It is **not** the first, because it also needs positions.

**Weaker tests, one direction only**
- Bellorín, Meessen and Ortín, [hep-th/0606201](https://arxiv.org/abs/hep-th/0606201) §3: positive masses and good attractor points at each centre should be enough. They call it a heuristic.
- Meessen, Ortín and Ramírez, [1707.03846](https://arxiv.org/abs/1707.03846) §3.1.4: positive masses, positive entropies and E_ab ≥ E_a + E_b make the metric function positive, for non-Abelian CP models. For ST[2,6] they "have not been able to show that analogous conditions are sufficient". They checked for loops numerically.
- Fernández-Melgarejo and Torrente-Luján, [1310.4182](https://arxiv.org/abs/1310.4182), below eq. 4.26: the same idea for quadratic prepotentials.

**On loops.** De Boer et al., [0802.2257](https://arxiv.org/abs/0802.2257) §2.4, say Σ² > ω² is "sufficient but not necessary; the condition could be violated without closed timelike curves appearing." Theorem 2 says that can't happen for STU-type models.

## 2. The kernel

- **Real part KNOWN:** (|X| + |Y| − |X−Y|)/2 is the covariance of Lévy's Brownian motion. Its positivity goes back to Schoenberg, 1938, as credited in [1310.0701](https://arxiv.org/abs/1310.0701).
- **Imaginary part:** the usual two-centre ω after inversion. Kang bounds the same form pair by pair, but doesn't say it is part of a positive kernel.
- I found nobody joining the two. I tried complex, spinor and quaternion Lévy fields, magnetic translations, negative type, the perimeter |x|+|y|+|x−y| and Fock's ln(r1+r2+r12).
- **Confidence is only moderate.** Formulas are hard to search for.

## 3. The energy identity

- Denef, [hep-th/0005049](https://arxiv.org/abs/hep-th/0005049) §3 and §7, completes squares to get the BPS equations. That doesn't test regularity. His §8: "We did not show for instance that all solutions to (7.23) actually lead to well-behaved BPS solutions".
- Chruściel, Reall and Tod, [gr-qc/0512116](https://arxiv.org/abs/gr-qc/0512116), use Killing spinors to classify regular Israel–Wilson–Perjés black holes. That's the nearest argument in spirit, but it has no scalars and no finite matrix.
- The potentials in Denef, [hep-th/0206072](https://arxiv.org/abs/hep-th/0206072), and the Hessian metric in [2009.07107](https://arxiv.org/abs/2009.07107) describe moving centres, not 𝓜.

## 4. Regularity along a component

**Manschot, Pioline and Sen state it as an expectation**, [1103.1887](https://arxiv.org/abs/1103.1887) §2.4: "On physical grounds, we do not expect that this condition should cut out regions of a given connected component of M_n. On the other hand, it is quite possible that this condition could forbid certain connected components of M_n altogether."

So Theorem 3, if it holds, proves what they expect for STU-type models.

- §2.1 defines regular as S(H) > 0 everywhere, (2.10). **That says nothing about ω.** Later papers add "no closed timelike curves" ([1804.06928](https://arxiv.org/abs/1804.06928) §2.1; [1207.2230](https://arxiv.org/abs/1207.2230), footnote 6). With only (2.10), our matrix can accept but not yet exclude.
- Alexandrov and Pioline §2.2: finding the regular components is "in general a difficult problem".
- No general statement found in [1011.1258](https://arxiv.org/abs/1011.1258), [1404.7154](https://arxiv.org/abs/1404.7154) or Bossard and Katmadas, [1304.6582](https://arxiv.org/abs/1304.6582).
- **The split attractor conjecture has been amended.** Andriyash et al., [1008.3555](https://arxiv.org/abs/1008.3555) §5.3: "the SAFC as it was originally formulated does not hold!" Flow trees *partition* the solution space, and different trees can share a component. Our notes quote only the old form.
- Argüz and Bousseau ([2102.11200](https://arxiv.org/abs/2102.11200), not 2102.07200) prove the flow tree *formula* for quiver invariants. Descombes and Pioline, [2110.06652](https://arxiv.org/abs/2110.06652), give necessary conditions for Denef's equations to have scaling solutions, not for regular metrics.

## 5. Warp factor and entropy

**A named open point.** Sen, [1108.3842](https://arxiv.org/abs/1108.3842) §8, footnote 13: "It has been suggested by Frederik Denef that the sum of the classical entropies of the individual centers could not possibly exceed that of the single centered black hole since this will violate the holographic bound. Although there is no direct proof of this, some special cases have been discussed in [94]."

- [94] is Gaasbeek's 2007 master's thesis, in Dutch. I searched the web and found no copy, so we haven't read it. It may hold more special cases.
- Gaasbeek 2012 eq. 14 states ΣS_i ≤ S from the holographic principle and proves two centres, given the assumption above.
- Quadratic models, two centres: Ferrara, Marrani and Orazi, [1010.2280](https://arxiv.org/abs/1010.2280) eq. 1.3, for pairs that have a stability wall.
- It fails without scaling: [0705.2564](https://arxiv.org/abs/0705.2564), entropy enigmas. State the scaling condition.
- **Any number of centres, cubic models: no proof found.** A use: throats split by tunnelling at a rate set by this entropy difference (Chung, [1112.4685](https://arxiv.org/abs/1112.4685), three centres, one limit).

## 6. Last three months

- **Zenodo**, public searches, about 27 queries. Only Kang's [25689429](https://zenodo.org/records/25689429) is relevant. No follow-up found. Kang has posted many other records up to today, so a generalisation could come fast.
- **arXiv**, September to December 2026, and everyone citing 13 key papers since July 2025: titles checked, 17 opened and searched. None has a regularity test.
- **GitHub:** nothing found.

## Who would use it

- **Bound-state counters.** MPS §1: "we do not know how to determine a priori which decompositions… lead to regular multi-centered solutions, except by checking (2.10) numerically". In §3.3.2 they scan a whole component to reject it. Theorem 3 needs one point.
- **Papers that assume it:** Chattopadhyaya, Manschot and Mondal, [2110.05504](https://arxiv.org/abs/2110.05504) §2: "we assume that this is the case".
- **Scaling-solution counters:** Sen §8 suspects they "may be rare". One matrix per component could test that.
- **Limit.** Those papers use one-modulus cubic models, which sit inside STU, or general Calabi–Yaus, which don't.

## Before publishing

1. Cite Gaasbeek, Sen's footnote, MPS §2.4 and Andriyash et al.
2. Lead with Theorem 3 and the entropy bound, once refereed. Both would settle printed questions for STU-type models.
3. Don't claim MPS's exact condition both ways while "I4 > 0 alone" is a conjecture.
4. Search the kernel and probability literature again: this search was mostly physics.

**Not opened:** Gaasbeek's thesis, most N = 4 dyon papers and Raj's 2026 thesis on BPS black holes. I searched the papers above for key passages, and didn't read them in full.
