# Referee report: T02-05

Referee: a separate AI agent, 2026-12-26. I did not do the work.

## Verdict: holds with fixes

The claim is right as worded, and the proof is sound for the case it treats. The condition on Z1 does no work once half the supersymmetry is gone. Three things need fixing before it is recorded:

1. The proof covers one of three inequivalent ways to choose the eight supercharges.
2. "The Ward identities make the alternating function symmetric" is not correct as stated.
3. The headline needs the strong-parity caveat beside it.

The closest-work list also misses two relevant papers. No result changes.

## What I did before opening PROOF.md

I read arXiv 2601.11705v3 and looked for my own argument. I reached the same construction: a full N=2 superspace term built from the gluon's family only, then a planar counting argument for Z1. I also reached Proposition 2 independently, as an attempted attack. So two routes agree on the main steps, but both use the same textbook fact about off-shell N=2 superspace.

My script is `scripts/referee/referee_check.py`. It shares no code with the author's and uses exact fractions. The author's `verify.py` passes, `n4.py 4` returns the published relations through a31, and `n2.py` runs and gives the "unfinished" pattern the log describes.

## Attacks and results

| Attack | Result |
|---|---|
| Choose a different pair of the four supersymmetry labels, so that z^13 or z^14 is the gluon's scalar partner instead of z^12 | **Gap found.** For z^13 the proof works unchanged. For z^14 it fails as written, because a new vertex does enter Z1. The conclusion survives (Fix 1). |
| Demand that *every* six-scalar amplitude is free of Levi-Civita terms | Ties the coefficients: at order k = 2 the five free numbers drop to at most two. The author has this (Proposition 2). My sewing of the double pole agrees. |
| Is "five" convention-dependent? | Yes, mildly. Without reflection symmetry it is six (Fix 2). |
| Is the matter action still invariant when the vector multiplet is off shell? | Yes. This is the standard minimal coupling, and massless matter needs no central charge. The algebra closing only on matter equations of motion does no harm: the Ward identities need an invariant action, not off-shell closure. |
| Could S_K shift two- or three-point functions, or bring in auxiliary-field poles? | No. W starts linear in fields, so S_K starts at four. Auxiliary fields are removed order by order. |
| Is Proposition 3 right beyond the scalar component? | Yes. On the pole the closed form equals the product of two contact four-gluon amplitudes, checked for one all-gluon helicity choice at 8 random exact points. |
| Does the infinite-spin tower really meet section 2.4 of 2609.29919? | Yes. That section allows infinitely many spins and the forward sum is exact. I checked the Legendre coefficients are positive for spins 0 to 10. |
| Does Corollary 2 rest only on an odd-looking infinite-spin example? | No. A finite-spin example also works (Fix 4). |

## Required fixes

**Fix 1. Cover all three choices of supercharges.** Z1 = A[z^12 z^13 z^14 z^23 z^34 z^24] treats the three scalars differently, so "keep eight of the sixteen" gives three different conditions. PROOF.md takes the supersymmetry labels to be {1,2}. For {1,4} the gluon's partner scalars sit at legs 3 and 4, and the arcs {1,2}, {3}, {4}, {5,6} allow a four-leg vertex. So "Z1 is untouched" is false there. (`verify.py` reports that neighbouring positions fit four arcs, but only as a control, using legs 1, 2.) This argument closes the gap:

> Legs 1 and 2 (z^12, z^13) both carry label 1, and legs 5 and 6 (z^34, z^24) both carry label 4. Each pair is therefore a triplet of SU(2)_R. The only triplet in the vector multiplet is the auxiliary field D^ij, and it couples to matter scalars without momenta. The vertex then depends only on p1+p2, p3, p4 and p5+p6. Momentum conservation leaves three independent vectors, and three vectors cannot form a Levi-Civita term. So Z1 changes but still satisfies the condition.

Theorem 1 should say "Z1 has no Levi-Civita term, for any choice of which eight supercharges are kept". It should say "unchanged" only for {1,2} and {1,3}.

**Fix 2. Say where the symmetry of F_alt comes from.** Cyclic symmetry only maps A[- + - +] to itself. F_alt(s,u) = F_alt(u,s) needs reflection symmetry (as 2601.11705 assumes when it gets the five-point conjugate amplitude) or trace reversal. Without either there are six free coefficients at k = 2, not five. State the assumption in the set-up.

**Fix 3. Put the caveat in the headline.** With sixteen supercharges, parity of Z1 implies parity of all six-scalar amplitudes (2601.11705, section 1 and footnote 11). With eight it does not. "The same condition" is therefore weaker here, and 2610.10712v2 states its N=4 condition as "parity of all-scalar amplitudes". Under that reading "no coefficient is fixed" is false (Proposition 2), and whether the open string is still singled out with matter included is open. The README says this under claims 3 and "Open", but a registry line carrying only the headline would mislead. Suggested wording:

> "With eight supercharges, parity of Z1 fixes no four-gluon coefficient at any order. Requiring it of every six-scalar amplitude makes the two gluon functions equal and symmetric. For the gluon family alone it still does not give the sixteen-supercharge values at six points. With matter included that is open."

**Fix 4 (recommended). Add a finite-spin rival to Corollary 2.** Readers may dismiss an infinite-spin tower as unphysical, and gravity papers exclude it by assumption. Take the average of two Veneziano functions with different alpha', keeping the massless pole fixed. Every condition in 2609.29919 section 2.4 is linear, so the average keeps them all, and it has finitely many spins at each mass. It breaks the sixteen-supercharge relation unless the two alpha' are equal: weights 1/2 and alpha' = 1, 1/2 give g^2 a20/a00^2 = 68/125 instead of 2/5. By Theorem 1 it has an eight-supercharge low-energy completion. As with the tower, this says nothing about higher-point amplitudes with massive legs.

**Fix 5. Trim one sentence.** README, "What it means": "massless scattering alone can't single out the string" is too strong. What is proved is that low-energy tree-level Ward identities, factorisation and the Z1 condition can't, combined with the four-point assumptions. Positivity of higher-point amplitudes, or their behaviour at finite energy, has not been tested.

**Fix 6. Add the missing earlier work** (next section).

## Earlier work

Searches: web search for N=2 and N=3 versions, sixteen against eight supercharges, and the soft bootstrap; arXiv listing queries; and all 35 papers INSPIRE lists as citing 2601.11705 (titles checked, likely ones opened). Semantic Scholar was rate-limited, so I couldn't use it. I found no paper stating the claim. Closest, in order:

- **[2601.11705v3](https://arxiv.org/abs/2601.11705)**, section 3.4.3. Quotation checked and correct: N=4 is "significantly more restrictive than N = 1 or N = 2 SUSY". The expectation was already published. The proof was not.
- **[1505.07093](https://arxiv.org/abs/1505.07093)**, "Exact coefficients for higher dimensional operators with sixteen supersymmetries", section 2.1. **Missing from the author's list.** It asks "what conclusions one can draw with reduced supersymmetry" and writes local N=1 and N=2 super-matrix elements for F^n with no N=4 counterpart. That is the same mechanism (independent local terms remove the relation) for abelian theories. It doesn't treat the planar six-scalar condition.
- **[2612.39162v1](https://arxiv.org/abs/2612.39162)**, 23 December 2026. **Missing.** Its introduction says: "A natural question is whether such uniqueness extends to theories with less supersymmetry". "Less" there means N=4 with gravity, still sixteen supercharges, so it doesn't overlap, but it shows the question is live and priority could be short-lived.
- **[2610.10712v2](https://arxiv.org/abs/2610.10712)**, Sung. **Missing.** All-multiplicity completions with sixteen supercharges. Useful as a contrast, and for the wording of the strong condition.
- **[2610.02124v1](https://arxiv.org/abs/2610.02124)**, discussion section. Quotation checked and correct.
- **[hep-th/0005265](https://arxiv.org/abs/hep-th/0005265)**, eqs (33)-(34). Checked: these are the off-shell N=2 constraints.
- **[2609.16924v1](https://arxiv.org/abs/2609.16924)**, N=1 positivity at four points only. No overlap.

**Fair assessment of novelty.** Claim 1 is a short consequence of textbook N=2 superspace once the question is asked. An expert would probably call it expected. The counting for Z1, Proposition 2 and Proposition 3 are the parts I could not find anywhere. A search that found nothing doesn't prove they are new.

## In fairness

The author stated the kill test first, recovered the published relations with the same solver, raised the strongest objection to their own result, and proved part of the answer to it. The limits section is honest.

## What would change my mind

A Ward identity with eight supercharges that relates Z1-type amplitudes to each other, or a proof that every-amplitude parity with matter brings back g^2 a20 = (2/5) a00^2. The first would contradict Theorem 1. The second would leave Theorem 1 true but reverse its meaning.
