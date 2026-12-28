# Referee report: "Why are they so close?" (gravity-32)

**Verdict: major wording changes, no change of direction.**
- The trap rule is correct and both factors reproduce.
- "Partial reason" is fair only if the section also reports three things it now leaves out. These are how much rests on choosing P = 1, the misses for other edge shapes, and that the frozen numbers were not fully converged.
- One source is misreported: its authors withdrew the general form of the claim in a note added in proof.

No specialist has checked any of this. I am an AI agent.

## What I recomputed (own code, before opening your notes)

**Trap rule: STANDS.**
- Signs and factors follow from R + 6 − F². For a tiny lump with M = Q, balance means V = N(1−P) = 0 and ∇V = 0, which is P = 1 and ∇P = 0.
- Non-spherical exact check, using the 1/r solution (AdS₂ slicing, field equations verified symbolically). The curvatures are 1/y₀, 1/y₀ and 0, and the identity holds for every charge. At P = 1, y₀ = 2/3, which gives 3/2, 3/2, 0.
- Numerical check on the 1/r⁸ background: the two sides agree to about 5e-7 at weak field and 1e-3 at P = 1.

**Zero-point formula: STANDS, with neglected terms of order 1 in q²**, so of relative size 1/Δ² in q. It is exact for empty AdS.

**The two factors: BOTH REPRODUCED.** The background is a 2D Einstein–DeTurck solve at T = 0. It reaches P = 1 at a = 6.989; 1412.1830 Table I gives 6.99. The curvatures there are 0.82, 1.09, 1.09. The scalar threshold comes from a variational solve that agrees to six figures on two grids.

| Δ | 2 | 4 | 5 | 6 | 7 |
|---|---|---|---|---|---|
| (a) star / Δ | 1.12203 | 1.03353 | 1.02285 | 1.01693 | 1.01327 |
| (b) threshold / Δ, 1/r⁸ | 0.8791 | 0.9611 | 0.9739 | 0.9813 | 0.9860 |
| Product | 0.9864 | 0.9933 | 0.9961 | 0.9979 | 0.9991 |
| Paper's "predicted" | 0.9870 | 0.9939 | 0.9967 | 0.9985 | 0.9996 |
| Measured (paper) | 0.9822 | 0.9857 | 0.9951 | 0.9999 | 1.0022 |

- The paper's row is 0.0005 to 0.0006 too high throughout. Your own later runs in REPORT.md give 0.9865, 0.9933, 0.9962, 0.9980, 0.9991, which match mine. The paper doesn't mention them.
- 1/r edge: 0.8057 × 1.1220 = 0.9040 at Δ = 2, and 0.9460 at Δ = 4. Both match the paper.
- 1/r² edge at Δ = 2: product 0.9964, against 0.9855 measured.
- AdS₅ massless: e² = 10.531309, 1.27% below 32/3. Confirmed.

## Required changes, most important first

**1. The hovering claim is misattributed.** 1412.1830 argues for V < 0. Its "Note added in proof" then says this "is actually only the case when there is vanishing potential difference Δμ between the hovering black hole horizon and the Poincare horizon", and that hovering holes "also exist with nonzero potential difference".
- *Now:* "Ref. [hover] shows that a tiny extremal lump, with mass equal to charge, can hover at rest only where P=1 and P is stationary."
- *Replace with:* "Ref. [hover] argues that a tiny extremal lump, with mass equal to charge, can hover at rest where P=1 and P has a maximum, if it's at the same electric potential as the horizon far below. (A note added to that paper says other cases exist when the potentials differ.) We take that case, because our scalar doesn't change with time when the potential is zero at that horizon."

**2. The level is put in by choosing P = 1, and the paper doesn't say so.**
- For a heavy scalar the first term gives q ≈ Δ/P. The "three" only fixes the next term.
- At P = 0.9 I get 0.965, 1.051 and 1.075 at Δ = 2, 4 and 6, instead of 0.879, 0.961 and 0.981. So 1% in P moves the answer by about 0.8 to 1%, as much as the gaps being explained.
- Your REPORT.md says P = 0.9 gives "0.010 to 0.015 lower". That is true only of q × P, not q. Your own table em8.txt shows q going up. Correct it.
- The critical star itself isn't at P = 1. In empty AdS its surroundings have P of about 1.44, 1.15 and 1.10 at Δ = 2, 4 and 6.
- Your notes also record that using the background at the real peak strength fails, giving more than 1.03 at Δ = 4. The paper omits this.
- *Add after "Nothing is fitted.":* "But the level depends on using the space at P=1. Moving P by 1% moves the estimate by about 1%, as much as the gaps themselves. P=1 is right for a tiny lump. The real star isn't tiny: in empty anti-de Sitter space it sits where P is about 1.4 at Δ=2 and 1.1 at 6. Using the space at the actual peak strength instead made the estimate worse. So nearness to q_W is mostly built in by the extremal lump. What's tested is the size of the small gap."

**3. "The shape of the edge field hardly matters" is contradicted by unreported misses.** REPORT.md has these for Δ = 2:

| Field | Estimate | Measured |
|---|---|---|
| best found | 1.0001 | 0.9870 |
| 1/r^1.5 | 0.9966 | 0.9802 |
| 1/r² | 0.9966 (I confirm) | 0.9855 |

- The miss reaches 1.6%, about as big as the gap, and one ordering is wrong.
- *Now:* "The sum is flat near its top, so the shape of the edge field hardly matters."
- *Replace with:* "The sum is flat near its top, so this term changes little between compact edge fields. It isn't small for 1/r, where one curvature is zero."
- *Add as the first bullet of "What it doesn't explain":* "For Δ=2 it does worse on other edge fields. It gives 0.997 for 1/r^1.5 and 1/r², and 1.000 for the best field, against 0.980, 0.986 and 0.987 measured. So it misses by up to 1.6%, and it doesn't show why no field we tried gets above 0.987."

**4. State the convergence, and how the estimate compares with "no gap".**
- *Now:* "They miss by up to 0.8%."
- *Replace with:* "They miss by up to 0.8%. Finer grids later lowered every prediction by about 0.0005, and a referee's separate program agrees. We show the frozen numbers. The estimate beats simply guessing q_W at Δ=2, 4 and 5. It does worse at 6 and 7, and has the wrong sign there."
- Change "0.880 at Δ=2 and 0.982 at 6" to "0.879 at Δ=2 and 0.981 at 6".

**5. "Multiplying" is one choice among several, and there were rival candidates.**
- Adding the two shifts instead gives 1.001 at Δ = 2. The choice of rule therefore moves the answer by as much as the whole gap there.
- PREDICTION.md froze several rival estimates (A, B1 to B3, C to F), with the product named as favourite.
- *Now:* "That step is a guess, not a derivation. Nothing is fitted."
- *Replace with:* "That step is a guess, not a derivation. Adding the two shifts is just as natural. It gives almost the same answer for heavy particles, but 1.001 at Δ=2. We froze several rival estimates at the same time and named this one as the favourite. Nothing is fitted."

**6. Zero-point formula: say what is neglected and that a real trap is needed.** The identity fixes only the sum. A negative curvature would mean a saddle, and the square roots would fail. At Δ = 2 the formula has no real solution if the sum of roots is below √8 ≈ 2.83. For 1/r it is 2.45.
- *Now:* "A heavy scalar in a trap has a zero-point energy. To leading order it needs q²−qΣ√h_i=Δ(Δ−3)."
- *Replace with:* "This is a trap only if all three curvatures are positive, or at worst zero. The rule doesn't guarantee that, but it's true for the fields we use here. A heavy scalar in a trap has a zero-point energy. It needs q²−qΣ√h_i=Δ(Δ−3), up to terms of order 1, which change q by a fraction of order 1/Δ². It's a heavy-particle formula. At Δ=2 it can have no solution at all."
- I checked positivity for 1/r⁸, 1/r² and 1/r only. Confirm it for the others, or name those three.

**7. The acceleration story isn't shown.**
- For 1/r⁸ the unevenness term lowers q by only 0.7% at Δ = 2 and 0.13% at Δ = 4. The full drop is 12.1% and 3.9%.
- The direct acceleration term is +|∇ln N|²/4 on the right-hand side, which *raises* q. The net drop must come from the uneven, non-harmonic shape of the trap that goes with it.
- *Now:* "The hovering point accelerates, and solving the scalar in the scalar-free space at P=1 gives a charge below q_W"
- *Replace with:* "The formula above leaves out smaller terms, because the hovering point accelerates and the trap isn't a perfect bowl. They matter more than the unevenness. Solving the scalar in full, in the scalar-free space at P=1, gives a charge below q_W"

**8. The frozen star prediction is reported only where it worked.** At Δ = 2 the even-trap star has 1.03, against 1.13 to 1.16 measured. The frozen peak curvature at Δ = 4 was 1.9e4, against 1.4e4.
- *Now:* "So the object at the peak is close to the critical star of empty anti-de Sitter space, in a slightly uneven trap."
- *Replace with:* "At Δ=2 the same star has 1.03, against about 1.15 measured, and the frozen peak curvature at Δ=4 was about a third too high. So for Δ=4 and above, the object at the peak is close to the critical star of empty anti-de Sitter space."

**9. The dilaton match holds only for weak coupling.** 1901.11096 claims it for α < 1. For α > 1 it says the curve "does not seem to approach the weak gravity bound".
- *Now:* "Ref. [hs] found the match with two electric fields, and with a dilaton."
- *Replace with:* "Ref. [hs] found the match with two electric fields, and with a weakly coupled dilaton (α<1). For stronger coupling it saw no approach to the bound at the strengths it reached."

**10. The 2013 unit conversion is inferred.** The printed action and equations don't give it. My three AdS₅ masses fit a single factor of 40/9 to 3 parts in 10⁴, so the inference is sound.
- *Now:* "Ref. [b5] had already printed the same value in other units, without the comparison."
- *Replace with:* "Ref. [b5] had already printed what looks like the same value in other units (2.3696), without the comparison. Its text doesn't fix the conversion. We inferred a factor of 40/9, which fits all three particle masses it lists."

**11. Sentences elsewhere.**
- "What it means" now says: "The next section gives a partial reason for both the closeness and the gap." *Replace with:* "The next section gives a partial reason for the closeness, and a rough estimate of the gap."
- Checking table, "The estimate comes from one agent". *Replace with:* "The estimate comes from one agent. A referee got both factors with new code for the 1/r⁸ and 1/r fields. Nobody has derived the rule that multiplies them."
- Open question 3: add "and to explain which space to use, since the star isn't at P=1".

## Optional
- "Its one test on a new case was only fair": give the size. It predicted a 5.4% gap and a rough run found about 4.0%.
- Define "the star's critical charge" where it first appears: the charge at which its two families merge.
- "The authors of the match called it…": the quote is from Horowitz and Santos, two of the three authors. The 2017 paper itself says "rather mysterious".
- "We have a partial reason": consider "a partial, rough reason".

## Is it an explanation or numerology?
It is neither pure numerology nor a derivation.
- **Solid:** the identity, and the statement that a heavy scalar bound to an extremal lump needs q near Δ, with corrections that shrink as Δ grows.
- **Weak:** the percent-level table.

A specialist would object that:
- P = 1 restates the weak gravity threshold for small holes;
- the scalar-free space at P = 1 isn't the space the star sits in;
- the product has no derivation;
- at Δ = 2, the only case in the 2017 paper, a heavy-particle expansion doesn't apply.

With changes 2 to 7 made, "partial reason" is fair.

## Sources opened

| Paper | Verdict |
|---|---|
| 1901.11096 | "quite mysterious" is exact; two fields fair; dilaton needs change 9 |
| 1709.07880 §V | Hint described fairly |
| 1412.1830 | Not fair, see change 1. The test potential V and the P = 1 reading are right |
| 1112.4447 | Quote exact. 32/3 is both the smallest charge for arbitrarily small hairy holes and the soliton dividing line. They did confirm that the families merge there, and did say the match might only be close. Fair |
| 1301.2452 | Needs change 10 |
| 1112.3979 | Does give q_c² ≃ 1.259 in units where balance is 1, so 1.122. Fair |
| 1712.02668 eq. 23 | Fair for zero cosmological constant. It is written for V ± Cψ − 1, so it matches the trap rule at P = 1 |

## Honesty of the record
- The hash of PREDICTION.md matches the text above its footer. The table numbers, the 0.76 and 0.64, the 0.946 and 0.960, and the crossing near Δ = 8 all match the notes.
- The disclosures about the 0.2–2% hint and the 1/r value already seen are honest.
- By your log the agent opened repository reports at 21:17:39 and the frozen file was committed at 21:18:17, 38 seconds later. So the freeze time rests on the agent's own timestamp. Don't claim more than that.
- The omissions are changes 2, 3, 4, 5 and 8. All of them are in REPORT.md or PREDICTION.md but not in the paper.

## Not checked
- Any measured peak, or any full solution with the scalar and an edge field.
- The estimates for 1/r^1.5, the best-found field, the ring and the flat top.
- The rough 0.960 run.
- The heavy-limit equations and the coefficients c. My full solutions, to Δ = 12 in four dimensions and 16 in five, are consistent with the quoted trend, but I didn't derive c.
- The two-field and dilaton derivations.
- The novelty search.

Nothing in the repository was changed. The code is in [code](code).
