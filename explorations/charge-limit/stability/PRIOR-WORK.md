# Earlier work on the stability of the driven charged stars (Gravity 32 follow-up)

Search done 28 December 2026 by one AI agent. Papers marked "opened" were read as arXiv PDFs, by keyword then the relevant sections, not cover to cover. No solver was run. A search that finds nothing is not proof that nothing exists.

## Verdict

| Claim | Verdict | One line |
|---|---|---|
| (1) No growing mode from the onset to the turning point, round and not round | **No earlier example found** for this set-up. Same kind of result KNOWN for round global AdS4 | A numerical check, not a new idea |
| (2) A growing mode past the turning point | **No earlier example found** for this set-up. Expected by everybody | Follows from (3) plus standard index counting |
| (3) Growth starts where dQ/domega = 0 at fixed edge field, not at the turn | **The principle is KNOWN.** The case with gravity, a gauge field and a localised edge field: no earlier example found | Vakhitov-Kolokolov / Grillakis-Shatah-Strauss. "No stability switch at a fold" was published in 2011 |
| (4) Growth rates are real | **Partly known** | Same type of argument in print for general static backgrounds with matter (2000) and as a recipe in Prabhu-Wald (2015). The charged scalar with an electric background and a degenerate horizon was not found |

**Don't call (3) a discovery.** Say "the usual charge criterion holds here", and cite the sources below.
**(1) must be worded as "we found no growing mode"**, which is what a numerical search gives.

## Claim 1

- **1606.00830, Arias, Mas, Serantes, section 5.1 (opened).** Charged massless scalar, Einstein-Maxwell, global AdS4, round only. "a zero mode develops precisely at the point where Q(phi0) reaches its first maximum and that, past this point, the solutions become linearly unstable". So (1), (2) and the charge rule are KNOWN there. Missing: edge field, flat Poincare horizon, massive scalar, disturbances that aren't round.
- **1709.07880, section IV.B and figure 3 (opened).** Stability is tested only for solutions WITHOUT the scalar: zero modes, plus the lowest quasinormal frequency at n=8, Delta=4, q=q_W, where Im omega changes sign at the zero mode. The solutions with the scalar are not tested. **This also means a growth rate for the scalar-free solutions is already in print**, so our note that we have none should point to it.
- **1901.11096 (opened).** Same treatment, "consider the case where Phi is perturbatively small". Section 3 and figure 7: at alpha=1 (dilaton), a=10, "a second branch of solutions at slightly larger q" and "a two-fold non-uniqueness". So a fold in this family of problems is in print, with stability not discussed. It says non-round disturbances are "clearly stable in pure AdS, so will decay away before a(t) is turned on". That argument doesn't cover the star itself, which is what our m=1 to 4 checks test.
- **2008.02513, 2207.11703, 2401.07866 (opened, stability passages).** All use the zero-mode test on the scalar-free solution only. 2401.07866, conclusions: "We did not establish the stability analysis of these excited-state solutions."
- **1412.1830, section II (opened).** For the scale-invariant point charge, the two branches meet at the largest a. The upper branch has a disturbance "unstable in the RG sense", which "becomes marginal precisely" at the maximum, by "an infinitesimal variation of the charge without changing the boundary conditions". Preliminary, no scalar, and a statement about static scaling, not growth in time. It is the nearest published remark on a fold in this kind of system and must be cited with (3).
- **2407.00151, Biggs and Santos (opened).** Static charged pairs. They read the Einstein-DeTurck-Maxwell operator's spectrum for static round-about-the-axis modes: "a single negative mode", the usual one, and "no evidence of additional unstable modes". No scalar.
- **1712.07648, Markeviciute and Santos, section 5 (opened).** Edge-driven (rotation) solutions with folds. Stability tested with a probe scalar only.

**What we'd add:** the full coupled test for the driven star, including m=1 to 4.

**Wording trap.** "Stable" is too strong for a second reason. 2507.12529 (Chen, Kovacs) argues that extremal branes have a weak horizon instability in which enough transverse derivatives fail to decay, and 2510.18947 (Horowitz, Santos and others) applies that to the Poincare horizon: "the answer is yes, but it is a weaker instability". No exponential growth is involved, so (1) survives, but it says nothing on this.

## Claim 2

No earlier example for this set-up. 1606.00830 has it for round stars in global AdS4. Jetzer 1989 (Phys. Lett. B 231, 433; not opened) has it for charged boson stars in flat space, according to the Living Review 1202.5809 (opened): "configurations with a mass larger than the critical mass are dynamically unstable".

## Claim 3

**The principle is known, in four layers.**
1. **Vakhitov-Kolokolov and Grillakis-Shatah-Strauss.** Not opened (no working free copy). The 1987 paper is stated in 2012.11637, section 1 (opened): stability is decided by the sign of the derivative of the charge in omega, once the spectrum has one negative direction. The reason is ours too: growing modes conserve charge.
2. **1112.2583, Yang, "No Stability Switching at Saddle-Node Bifurcations of Solitary Waves" (opened).** Proves that for nonlinear Schrodinger equations with any external potential, stability does not change at a fold, against what "was believed". That is (3)'s surprising half, published in 2011. Its fold is in the wave's frequency and ours is in the edge field. It has no gravity or gauge field.
3. **General relativity.** 1310.5117, Schiffrin and Wald, section III (opened): "the presence of a turning point does not, in general, imply the existence of a dynamic instability." hep-th/0412118 (opened): where the change is seen depends on the ensemble. Counting growing modes with the constraint taken off is theorem 2.1 of 2005.00973, Lin and Zeng (opened), and 1810.00809 proves a turning-point rule for relativistic stars.
4. **Boson stars.** The Living Review, eq. 87: changes happen only where dM and dN both vanish, so at the extremum of charge. 1606.00830 has the charged AdS4 version.

**A warning that helps us.** 1612.00737, Panin and Smolyakov (opened): the Vakhitov-Kolokolov proof FAILS for Q-balls with a gauge field, because the operator is unbounded below through the electric potential. They find stable gauged Q-balls on both signs of dQ/domega. 2211.11198 (opened) agrees: at e=0.17 all solutions were stable with both signs. 2406.02817 says it sees no link. So a reader will ask why the rule works here with a gauge field. Our answer has to be that the electric constraint is solved first, so the potential is not a free direction. **A referee should check exactly that step.** Also, their extra instabilities are not round, so m>0 checks past the turn matter.

**Useful contrast.** In two driven global AdS4 systems with no conserved charge (one has a real scalar, in the other the edge source feeds charge in and out), growth DOES start at the turn in the source: 1612.07701 section 3 and figure 2, and 1712.07637 figure 5 (both opened). Our edge field leaves the charge conserved, which is why ours is later. That comparison is worth a sentence.

**What we'd add:** the rule at work with gravity, a gauge field, a localised edge field and a horizon, and the size of the gap between the turn and the onset.

## Claim 4

- **1501.02522, Prabhu and Wald (opened).** Theorem 1 (kinetic energy positive) and theorem 2 (growth) are for vacuum, asymptotically flat, non-degenerate horizons. The remark after theorem 2 gives the recipe: a Lagrangian theory, a good gauge, a reflection symmetry and positive kinetic energy. "Thus, it should be possible to generalize our results to a wide variety of other cases as well as a wide variety of other theories." Appendix B does test scalar and Maxwell fields on a fixed hole, neutral only.
- **gr-qc/0010067, Sarbach, Heusler, Brodbeck (2000), and gr-qc/9906090 (opened). Closest on matter, and we hadn't listed it.** Perturbations of ANY static background obey a wave equation whose spatial part is "manifestly elliptic and self-adjoint", using maximal slicing to make the kinetic part positive. Done for Yang-Mills-Higgs and perfect fluids, but only "static, purely magnetic" backgrounds, and formally (they leave the constraint projection partly open). A self-adjoint operator with positive kinetic part gives real squared rates. Our background is electric, so it is outside their case.
- **1606.00830, section 5.1:** asserts that omega squared is real "as we are considering a time-reversal invariant" problem. That alone is not enough: 1712.07637 finds complex frequencies in a driven scalar system, and 2509.18656 (opened, abstract and introduction) finds them for excited Q-balls, whose scalar has nodes. So the one-sign condition is doing real work. Say so.
- **1512.02644, Green and others, section 5 (opened):** canonical energy for charged AdS holes. Warns that a charged field's energy can be negative, and gives no growth theorem.
- **1306.6087, Keir (opened):** canonical energy with Maxwell and neutral scalars. "we did not include charged matter in our model".
- **2211.11574 and 2511.03259 (abstracts):** charged fluid and superconducting stars, same method, no scalar field.
- **1708.03248 (abstract):** extremal holes covered only when the disturbance vanishes near the horizon.

**What we'd add:** the electric background with a charged scalar, the node-free condition, and the Poincare horizon. Useful, modest. The horizon step is the one others have avoided, so it needs the most care.

## Who would care, and has anyone asked?

- **Asked directly?** Not found. Nobody we read asks whether the static solutions WITH the scalar are stable.
- **Asked nearby:** 1709.07880's discussion rests on the bulk being "expected to remain close to the static solutions" as a is raised, and says of the full evolution that "there is value in doing so". (1) supports that expectation. 2401.07866 notes that stability was not done for its excited solutions.
- **Who:** the few people working on this censorship example, and anyone who evolves it in time, since they'd know which branch to start from. Gauged Q-ball people might like (3), as a case where the charge rule works. That is a small audience.
- **It's a supporting check** for the critical-charge result. It doesn't meet the project's bar and isn't worth its own paper.

## Suggested wording

"We found no growing linear mode before the turning point for the cases checked. Past it, exponential growth starts only where dQ/domega vanishes at fixed edge field. This is the standard charge criterion for solitary waves [Vakhitov-Kolokolov; Grillakis-Shatah-Strauss; Yang 2011], seen for round stars in global AdS4 in 1606.00830. It is not automatic with a gauge field [1612.00737]. The argument that growth rates are real adapts Prabhu-Wald and Sarbach-Heusler-Brodbeck. We found no earlier stability test of these solutions with the scalar present (searched 28 December 2026)."

## What was searched (28 December 2026)

- **INSPIRE citation lists, titles and abstracts pulled in full:** 1709.07880 (146), 1702.05490 (104), 1901.11096 (62), 1412.1830 (49), 1604.06465 (97), 2008.02513 (12), 2401.07866 (3), 1501.02522 (21), 1606.00830 (30), 1805.06469 (14), 2407.00151 (1). 338 different records. I read every title since 2023, and every earlier title whose title or abstract mentions stability, perturbations, modes, turning points or evolution.
- **Citation lists, titles:** gr-qc/9906090, gr-qc/0010067, 1306.6087, 1612.00737, 1612.07701, 1712.07637, 1310.5117. The lookup for 1112.2583 failed.
- **INSPIRE:** about 35 title and author searches, including Horowitz, Santos, Dias, Biggs and Crisford up to this month. INSPIRE's abstract search returned nothing for any phrase, so I treat it as not working.
- **arXiv:** about 35 abstract searches, newest first, up to 28 December: Vakhitov-Kolokolov, gauged Q-balls, charged and AdS boson stars, DeTurck modes, canonical energy, turning points, saddle-node folds, inhomogeneous quasinormal modes, Aretakis, Poincare horizon, AdS electric multipoles.
- **Zenodo (public search):** 10 phrases gave answers and nothing relevant to gravity. "holographic superconductor", "Vakhitov-Kolokolov" and "cosmic censorship" gave hits, so the search works. Recent Vakhitov-Kolokolov records there are flat-space Dirac and Q-ball work.
- **GitHub:** 5 searches, nothing.
- **Web:** 7 searches.

## Weak spots

- **Not opened:** Vakhitov-Kolokolov 1973, Grillakis-Shatah-Strauss 1987, Jetzer 1989, Schunck-Kusmartsev-Mielke 1992 ("Stability of charged boson stars and catastrophe theory"), Friedman-Ipser-Sorkin 1988, Katz, Sorkin. Check each before citing.
- **Theses not opened:** Biggs 2024, Davey 2023, Sukhov 2023 ("Explorations of Boson Stars"), Travieso Mayo 2025. Crisford's 2019 thesis was searched by keyword in full text: its chapter 7 repeats 1709.07880's scalar-free test and has no stability test with the scalar.
- Citing papers before 2023 without a stability word in title or abstract were not looked at.
- Condensed-matter work on trapped condensates with folds probably has more examples of (3). I stopped at Yang 2011.
