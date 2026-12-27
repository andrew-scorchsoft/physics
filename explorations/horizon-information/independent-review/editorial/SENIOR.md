# Senior assessment of Gravity 24–28 as a programme

Revision 8bd36e0. New calculations are in [`senior_check.py`](senior_check.py) and [`senior_monotone.py`](senior_monotone.py). Nobody has refereed them.

**Short answer.** There is one small advance, in the exterior half of G27: a bound on how little of a scalar pulse a black hole can absorb, valid with full self-gravity. The rest is mostly correct and mostly a consequence of known results. G28 is not a parent paper. A real unifying statement for G24, G25 and G28 does exist, but it is a lemma with a useful consequence, not a breakthrough.

## 1. What is learned about physics?

- **Black-hole absorption (G27).** Long waves are poorly absorbed: old. New as far as our search shows: no choice of pulse shape or strength lets self-gravity push the least absorbed fraction below its linear value, at any duration.
- **What radial data miss (G24, G25, G28).** The radial metric alone does not tell you whether spheres grow or shrink. Any warped product allows that. The useful content is in Section 2.
- **Horizon records (G26).** Area against affine parameter is weak data, as characteristic theory already says.

Holographers would use none of it. Nothing here bears on entropy, encoding or unitarity, and the papers fairly say so.

## 2. Is G28 a parent paper?

**No.** Its theorem uses no companion result, and theirs don't use it.

**There is a genuine common statement, which the papers miss.** Take g = h + R²dΩ² with h fixed, K its Gauss curvature, M = ∇∇R/R, and ℓ± the radial null vectors. Put Λ into the stress.

1. *The three matched coefficients are stress components.* M(ℓ±,ℓ±) = −4πT(ℓ±,ℓ±), and the wave coefficient is U = □R/R = K + 8πp_⊥. So at fixed h, matching beams and waves means exactly matching T±± and the tangential pressure. The only stress component left free is the T₊₋ (energy density) one, equivalent to the angular curvature 2m/R³.
2. *The remaining freedom is small.* The radii with the same h and M form a linear space of dimension 1, 2 or 3. For two members, R∇S − S∇R is a Killing field of h. The dimension is 1 if h has no Killing field, and 3 exactly when h has constant curvature and M = −Kh.
3. *On two-dimensional de Sitter space,* beams match a flat expanding universe exactly when R = b + φ, with φ a Jackiw–Teitelboim (JT) dilaton, ∇∇φ = −H²φh. Then ρ + p_r = 0 and **8πp_⊥ = H²(2b/R − 3)**.

Consequences, with λ = Λ/H²:

- G24's sharp-width theorem is b = 0. G24's unrestricted clock match and G25's geometry are b > 0.
- If the matter apart from Λ obeys the strong energy condition, 2b/R ≥ 3 − λ. Then U differs from its cosmological value by at least (3 − λ)H². G25's duration bound is this inequality at the starting radius.
- So for λ < 3, **a trapped region can pass G24's full test only if it is held up by tangential tension**: without Λ, 8πp_⊥ = −(3 − λ)H². So all its strong matches in asymptotically flat black holes break the strong energy condition. G24 never says so.
- G28 asks which member of the space in item 2 you are in, given approximate M.

*Status.* I checked items 1 and 3 symbolically. Item 2 follows from the Killing identity G24 cites, plus the referee's algebraic relation (G28 report, F3). The ingredients are textbook: call it a corollary. I haven't searched for it.

The G24 referee calls U an operator supplied by hand. That is too harsh: at fixed h it is a local pressure.

**It also limits G24.** Its constant-curvature conclusion holds only for cosmological (FLRW) references. Take h = −N(x)²dt² + dx² with, say, N = 2(1 − x²/2 − x⁴). The radii Ne^{−t}/10 and Ne^{t}/10 have identical h and M at all times. The first is trapped and the second expanding, both satisfy dominant energy on the patch tested (|x| ≤ 0.2, |t| ≤ 1), and h does not have constant curvature.

The lemma doesn't cover G26 or G27.

**A real parent paper** would prove a stable version of item 2 for a source and receiver in one exterior, within one matter theory: either both signs are determined with a stated error, or a pair of admissible spacetimes shows they aren't. G28 lists this as open.

## 3. Results ranked by lasting value

**Correct and probably new**

1. G27, the linear operator gives the exact infimum at every duration, with M/I ≥ (1 + d/πr_h)⁻²: short proof, no smallness, a clean physical message.
2. G27, the nonlinear long-pulse limits: the numbers follow from known absorption, the uniformity doesn't.
3. G26, the exact cap on later accretion: neat optimal control. It needs θ_n < 0 on the first cut, and null dust, and nobody asked for it.
4. G25, sharp time loss under infalling dust: a clean kick estimate, for one clock in one metric.
5. G27, interior delay: sound estimates in a theory built for the purpose.

**Correct but a corollary**

- G24 rigidity and width. The width is a de Sitter event-horizon diameter, and the solution family is the known JT dilaton.
- G25's upper bound (one line from the energy condition) and the λ > 1 threshold (charged Nariai).
- G26's radius threshold (the 1993 area bound plus free data).
- G28's rate (classical noisy differentiation). An observer with G28's access could measure the spheres directly.

**Correct but an artefact of the set-up**

- G25's factor of three: another congruence gives 5.83, and a tiny mass offset removes the limit.
- G27's 4k² ≈ 80.8: read the mass slightly later and the least fraction has constant 16π².
- G24's 2c/H as a number (π/H on a static slice).
- G26's inverse divergence (it depends on the clock and the matter).
- G24's tolerance bound, which is empty for its de Sitter theorem.

## 4. Is there a meaningful advance?

**A small one: item 1 above.** It merits a specialist paper, not a letter. It matters because it controls backreaction rigorously. It covers only spherical symmetry, a massless scalar and the least-absorbed pulse. Nothing else reaches that level alone. Nothing meets the project's own bar of moving physics towards unification.

## 5. Portfolio advice

| Paper | Action |
| --- | --- |
| G27 exterior | **Publish** after repair, about 8 pages, *Classical and Quantum Gravity* or *General Relativity and Gravitation* |
| G27 interior | Drop as a paper. Keep as a note |
| G24 + G25 + G28 | **Merge into one short note** around Section 2: classification, tension result, horizon meaning of the width, one black-hole example. Teaching or *GRG* note. Search JT and warped-product work first |
| G25 loss theorem | Leave in the repository |
| G26 | Drop as a paper. State the general point in a paragraph and keep the cap as a note |
| G28 as parent | Drop |

The editor's plan of about five separate papers is too generous: the proofs are sound, but few people need the answers.

### The case for the absorption paper

*Interesting enough?* Yes, if it leads with the nonlinear comparison and treats the constants as illustrations. A reader who knows Γ = 4ω²r_h² gets every constant in five lines. Headline the finished pulse: **4π²** if only the energy flux must stop, **16π²** if the field itself must return to zero. Give π² and 4k² as values read at the cutoff. The two finished-pulse constants are established in the linear problem. Self-gravity is included only in a sketch by the G27 referee. That gap must be closed first.

*The sharper bound* cos²θ, with θ tan θ = d/2r_h, is correct: I rederived it. It is at most 16% better than the paper's, and only about 11% better than the best of the paper's two bounds. The exponential one still wins for d below about 12 r_h. Add it as one line.

*Who needs it?* A few specialists in rigorous scattering, scalar collapse and scalar accretion. I know of no one waiting for it.

*Extensions:*

- **Charge:** almost free. The paper's sign condition already covers fixed charge, because q₀ = Q²/r² decreases. Low-frequency matching gives the same constants with r_h → r₊. Include it.
- **Positive Λ:** the best cheap extension, because the answer changes in kind. A constant field joins the two horizons, so flux matching gives Γ(0) = 4r_h²r_c²/(r_h² + r_c²)². The r⁻² law should stop once d reaches the cosmological scale. The literature report lists related linear work (arXiv:2511.09168).
- **Mass:** most relevant to dark matter, but the outer boundary changes and users want typical rates, not minima.
- **Higher multipoles and gravitational waves:** a steeper power (r_h/d)^{2ℓ+2}. Tiny effects, and full self-gravity is out of reach.
- **Spin:** absorption can be negative, so the comparison method fails. A different problem.

### The most valuable next piece of work

**Prove or refute: for every finished pulse, self-gravity never lowers the absorbed fraction.** The present theorem compares only the best pulses. A statement for each pulse would make every test-field absorption calculation a rigorous lower bound, which accretion modellers could use.

I tried the kill test. *Read at the instant the pulse ends, the statement is false.* A signed pulse with d = 3r_h reflects 3.903×10⁻⁵ of its energy at negligible amplitude and 4.098×10⁻⁵ at I = 0.1r_h. Two independent nonlinear codes agree. *Read after the pulse has finished, it survives.* Random profiles (24 at each of five durations, read 12r_h later) and a small adversarial optimisation at six duration–delay pairs gave no decrease. This is a CONJECTURE with modest numerical support.

*What would kill it:* one completed pulse whose final absorbed fraction falls with amplitude in two codes. Search next at d of 10–100 r_h, with very low reflection and I of order r_h. If it fails, publish the counterexample beside the theorem.

## 6. Systematic weaknesses

1. **Sharp constants for self-chosen set-ups.** Headline numbers move under a harmless change of slice, clock, congruence or reading time. Test that first.
2. **Correctness mistaken for significance.** The reviews found no false theorem as stated, and many that didn't need a paper.
3. **Neighbouring fields missed.** JT gravity, characteristic data, optimal recovery and low-frequency backreaction each hold the nearest result. Searches used the project's own words.
4. **Checks that couldn't fail.** Scripts mostly re-evaluate the derived formulas. G27's "nonlinear" runs were almost linear.
5. **Physical meaning left out.** Event-horizon diameter, charged Nariai, 4ω²r_h² and tangential pressure should each open a paper.
6. **Synthesis by packaging.** A common question was treated as a common theorem.

The strengths are careful algebra and honest scope statements.

## Confidence

High on Sections 2 (items 1 and 3), 3 and 5's verdicts. High on the instantaneous-reading counterexample. Moderate on the novelty of G27's comparison theorem: Christodoulou-type estimates weren't searched fully. Low on whether the conjecture is true. The charge and Λ remarks are leading-order arguments, not proofs.
