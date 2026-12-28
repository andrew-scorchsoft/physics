# Cold read of Gravity 33, version 1

28 December 2026. Written by an AI agent that was given only the paper, reading as a causal set theorist. It didn't check the proofs: another reader has them. It isn't a specialist review.

## Verdict

**Not ready to post yet, but every fix is to the wording or the credits.** We found no earlier example of the main results. All the quotations are word for word right. No reference is invented or has the wrong authors.

Four things would annoy a specialist:

1. The title says something the paper disproves. Theorems 7 and 8 build finite states on an endless random web.
2. Some of the people it builds on aren't credited, above all X, Dowker and Surya for the link rule in de Sitter space, and Dowker, Henson and Sorkin for how far links do average out.
3. It says it answers Sorkin's question. Sorkin asked about a web that is endless towards the future, and there the paper's own equation (9) gives a finite state.
4. Section 8 goes further than the theorems on renormalisation and on "the natural home for the theory".

## Citations

"Right" means the source was opened, the title and authors match, and it says what the paper claims.

| Source | Result | Notes |
|---|---|---|
| Bombelli, Henson, Sorkin | Right | Theorem 1 and its corollaries. The infinite volume of the Lorentz group is the obstruction there too. |
| Johnston 2009 | Right | Equation (17) gives √ρ/(2π√6). |
| Johnston thesis, 5.8.2 | Right | Both quotations exact. 5.8.2 only points back to 4.8.2, which is where the difficulties are set out: the sums may not converge, and the representation isn't unique. Cite both. |
| Sorkin 2011 | Words right, context wrong | See fix 3. |
| Afshordi, Aslanbeigi, Sorkin | Right | Journal missing: JHEP 08 (2012) 137. |
| Moore 1988 | Couldn't open | Catalogue details below. The entry lacks a title. |
| Reply 1988 | Couldn't open | The entry names only Bombelli, "and others". That's unfair to three people. |
| Wüthrich and Huggett, 5.1 | Mostly right | It does quote Moore and describe both parts of the reply. But the reply's second point is about expanding universes, not only "a finite past". See fix 4. |
| Bolognesi and Lamb, 4.1 | Right | They report log T for D = 2 and T^(D−2) for D ≥ 3, citing the reply. |
| Bardestani and Mallahi-Karai | Right | "A cousin" is fair. Their Theorem 1.1: the graph Q(v − w) = 1 has infinite Borel chromatic number exactly when Q is isotropic. Say this in half a sentence, as "cousin" alone tells the reader nothing. |
| Jin, Kwan, Lichev, Theorem 1.1 | Right | It does give the D = 2 link case. With high probability the largest link-free set among n random points in a square is at most Cn log log n / log n, so its share tends to 0. A null square is such a box, and translation invariance does the rest. An earlier bound is enough: see fix 8. |
| Nikiforov, inequality (2) | Right | He credits it to Rada and Tineo (J. Math. Anal. Appl. 289, 446, 2004). So should the paper. |
| Li and Lian | Right in section 9, wrong in section 5 | The name "skew energy" is right. But the survey doesn't have the fourth-moment bound it's cited for beside (6). Its Theorem 6.1 gives the *upper* bound, √(2mn). |
| Fedida and Głowacki, B.1 | Mostly right | The theorem is for bounded operators and a unique translation-invariant state, and it says φ(x) acts on that vacuum as a constant. "Trivial" is loose. |
| Aslanbeigi and Buck | Right, but undersold | See fix 9. Journal missing: JHEP 08 (2013) 039. |
| Surya, X, Yazdi | Right | Slabs of global de Sitter space, in 2 and 4 dimensions. |
| Dable-Heath and others | Right | Remark IV.3 says that another inner product gives another two-point function. |
| Hawkins, Minz, Rejzner | Loosely right | It builds the SJ state from a given inner product, rather than offering other states. Journal missing: J. Phys. A 57, 395205 (2024). |
| Hawkins, Rejzner, Zalel | Right | The introduction says "The coincidence limits W_xx … are finite, so V(φ_x) is a well-defined operator and no renormalisation is needed." It also contrasts this with a normal-ordered interaction. See fix 5. |
| Khedayr, section 9 | Real, but credit misplaced | It finds linear growth, from elements near the light cone and far away. It credits the growth to earlier work, and it already treats an expanding universe. See fix 6. |
| Agnese | Right | Proves linear growth of the standard deviation. It says this is the scaling of a crude estimate by Sorkin. |

### The two 1988 notes

We found no open copy. The APS pages refused us, and OpenAlex and Semantic Scholar list both as closed. Crossref, INSPIRE, OpenAlex and OSTI agree on these details:

- Cristopher Moore, "Comment on 'Space-time as a causal set'", Phys. Rev. Lett. 60, 655 (1988). The abstract only says that it is a comment on the 1987 Letter.
- Luca Bombelli, Joohan Lee, David Meyer and Rafael D. Sorkin, "Bombelli *et al.* reply", Phys. Rev. Lett. 60, 656 (1988). The abstract says that the Lorentz invariance of a discrete space-time is commented upon.

## Has anyone done this already?

We found no earlier example of any of the four: no finite homogeneous state on an endless sprinkling, growth of the average of φ² with duration in every state, noise in smeared fields on sprinklings in every state, or finite states on sprinklings of expanding universes over their whole endless past. We searched arXiv, INSPIRE (including the papers it lists as citing the two 1988 notes), Zenodo and the web on 28 December 2026, up to records dated that day. We read many Zenodo records by title only.

The nearest things we found, none of them cited in the paper:

- X, Dowker and Surya, "Scalar Field Green Functions on Causal Sets", Class. Quantum Grav. 34, 124002 (2017), arXiv:1701.07212. The link rule in de Sitter space.
- Dowker, Henson and Sorkin, "Discreteness and the transmission of light from distant sources", Phys. Rev. D 82, 104048 (2010), arXiv:1009.3058. Links between a distant source and an extended detector, with the scatter worked out.
- Hossenfelder, "A No-go theorem for Poincaré-invariant networks", Class. Quantum Grav. 32, 207001 (2015), arXiv:1504.06070. An invariant network can't have finitely many links through a finite region.
- Nedin, "Spectral approximation and smeared Sorkin–Johnston convergence for two-dimensional sprinkled causal sets", Zenodo 23646431 (25 October 2026, not refereed). High density in a fixed 2D diamond. It's the natural companion to Theorem 8.
- Dowker and Sorkin, "Symmetry-breaking and zero-one laws", arXiv:1909.06070. The zero-one law for sprinklings, close to the ergodic step used here.

## Fixes, most serious first

**1. The title contradicts Theorems 7 and 8.** The expanding patch is an endless random web, and it has a finite state. Even in flat space, Proposition 6 gives a state that is quiet anywhere you choose. "Quiet" is never defined.

> *An endless flat random web has no steady vacuum*

or, keeping the image, *An endless flat random web can't stay quiet*. Then define it in the abstract: "We call a state quiet if the field's mean square is finite at every point and the same, on average, everywhere and at all times."

**2. The link rule in de Sitter space has no source.** Section 7 says "take the link rule with strength κ√ρ", and Appendix B derives its limit as if it were new. X, Dowker and Surya proved that the mean of this rule tends to the retarded function of the conformally coupled massless field.

> For any density ρ, take the link rule with strength κ√ρ. X, Dowker and Surya showed that its mean tends to the retarded function of the *conformally coupled* massless field as ρ → ∞ [ref].

Say "conformally coupled" in the abstract and in Table 1 too. The minimally coupled massless field is the harder case for cosmology, and nothing here covers it.

**3. The paper doesn't quite answer the question it quotes from Sorkin.** His passage imagines a causal set "infinite toward the future", and asks if the theory can be "a component of" a consistent whole. With a finite past, equation (9) is a finite state on the endless web. So the no-go isn't an answer to him. Replace the sentence in section 1:

> Sorkin, thinking of a causal set that is endless towards the future, called it "an important question" whether the theory can be part of one "defined consistently on an untruncated causal set" [4]. We study a web that is endless in both directions, as Johnston's remark needs. With a finite past, finite states do exist (section 7).

In section 9, change "raised the question we answer" to "raised the question that led to this one". Cite Johnston's 4.8.2 as well as 5.8.2. It's fair to add that he thought a very large finite causal set would do for all practical purposes.

**4. The escape by expansion was already in the 1988 reply, as reported.** Wüthrich and Huggett say the reply points to Friedmann universes, where each past light cone has a finite volume. They add that curvature limits the number of nearest neighbours to a finite number. Section 1 and section 9 credit only "a finite past".

> The reply is reported to say that this is what a relativistic neighbourhood has to look like, and that in important cases, such as Friedmann universes, each past light cone has a finite volume, so the infinity goes away [8]. Theorem 7 shows that an endless past is allowed too, if space expands fast enough.

**5. The paragraph on renormalisation is too strong.** That "no renormalisation is needed" is right for finite sets, and that a growing W(x,x) is a real worry is right too. But the usual first step is to normal order, which removes the single-point loop. Hawkins, Rejzner and Zalel say plainly that they chose not to. A reader will ask why that isn't the repair. Also, W(x,x) differs from point to point, so one mass correction wouldn't do. "Nobody has worked out" can't be known.

> On a finite causal set W(x,x) is finite, and Hawkins, Rejzner and Zalel point out that an interaction then needs no renormalisation, even without normal ordering. Finite isn't the same as fixed. By Theorem 4 the average of W(x,x) grows with the region, so without normal ordering a φ⁴ interaction carries an effective mass term that differs from point to point and grows on average. Normal ordering removes that term, but what it subtracts depends on the region and the state. Loops that join different points need a separate study. We've found no paper that does it.

**6. The scatter of the wave operator wasn't first reported this month.** Khedayr credits the growth to Sorkin (2007) and to Aslanbeigi, Saravani and Sorkin, and says Kaneko found it numerically. Kaneko's record is dated 2 October 2026 and names the light-cone tail as the cause. Sorkin's estimate for four dimensions already grows with the size of the universe. Khedayr also found that expansion cuts the depth off, which is the paper's own closing point.

> The same spread is behind the growing scatter of the causal set wave operator, a classical object. Sorkin gave a rough estimate of it in 2007 [gr-qc/0703099], Kaneko found the growth numerically [Zenodo 23091783], and this month Khedayr and Agnese worked it out [20, 21]. Khedayr also finds that an expanding universe cuts it off.

**7. "Too thinly spread to average out" needs squaring with Dowker, Henson and Sorkin (2010).** They found that a signal carried by links from a source a gigaparsec away scatters by only about one part in 10¹² in a nanometre detector. Specialists know this and will think it clashes. It doesn't. By the paper's own estimate averaging fails only after a time σ³, and for a detector 10²⁶ Planck lengths wide that's 10⁷⁸ Planck times, against an age of about 10⁶¹. Add to "Why smoothing fails":

> This doesn't clash with Dowker, Henson and Sorkin [ref], who found that links carry light from distant sources with almost no scatter. Their detector is so wide that the distance is far below σ³, and there the links do average out. The failure is at far longer times, or for far smaller blobs.

And change the abstract to "arbitrarily far along its light cone, and in the end too thinly spread to average out".

**8. Say how big the effect might be, and label it a guess.** Section 6 says it can't give a number for our universe. That's honest, but every reader will want the scale, and leaving it out makes the result sound more alarming than it is. If the lower bound held uniformly, the noise in flat space after 10⁶¹ Planck times would pass the ordinary vacuum noise only for blobs smaller than about 10⁻²⁰ m.

> As a guide only: if the bound held for all sizes, which we haven't shown, it would reach the ordinary vacuum noise only for blobs narrower than about 10⁻²⁰ m in a flat universe as old as ours.

**9. "The natural home for the theory" is overclaimed.** Three problems. The proof of an escape is for one spacetime, one rule and D = 4, not for "a universe that expands". A beginning alone doesn't make things quiet: by Theorem 4 the noise of links in flat D = 4 then grows with age. And no one in the field treats endless Minkowski space as the real universe. Growth models in the programme normally have a finite past (Bento, Dowker and Zalel, arXiv:2109.10749, ask whether it can be otherwise), so the conclusion will look like old news unless it's put as support. "Which is also where we live" should go.

> No finite state that treats all places and times alike, whether made from the web or not, is available in endless flat space. In the expanding patch of de Sitter space one is. We haven't treated other expanding universes. A beginning also makes finite states possible, but in flat space their noise must then grow with age. This fits the usual view in the programme that endless flat space is a testing ground and not a model of the universe.

In the abstract, change "An expanding universe can escape" to "Some expanding universes can escape", or name de Sitter space at once.

**10. Use Aslanbeigi and Buck properly.** The field in Theorems 7 and 8 is exactly the one for which they found the SJ state undefined in four dimensions, on both the global and the expanding patch (their section 3.2 and Table 1). Surya, X and Yazdi then found it well defined on a finite web. That is the best motivation for open question 1, and the paper doesn't mention it.

> For the field in Theorem 8, the conformally coupled massless one in D = 4, Aslanbeigi and Buck found that the smooth SJ state isn't defined, on the whole of de Sitter space or on the expanding patch. On webs in finite slabs Surya, X and Yazdi found that it is.

**11. Smaller credits.**
- Beside (6): cite Rada and Tineo through Nikiforov for the left side, and Li and Lian, Theorem 6.1, for the right side.
- For links in D = 2, add that an earlier bound of Chen, Pach, Szegedy and Tardos (Random Struct. Algorithms 34, 11, 2009), quoted by Jin, Kwan and Lichev, is already enough.
- Mention Theorem 1.2 of Jin, Kwan and Lichev, which covers D ≥ 3 for coordinate order. The light-cone order is different, so Theorem A is still needed.
- Mention Hossenfelder's no-go theorem beside Moore's. Hers is about networks, and this paper is about states.
- Cite Dowker and Sorkin's zero-one law where boosts are said to act ergodically.
- Give the full titles and authors of the 1988 notes, as above, and keep "Not opened".

**12. Table 3 doesn't match its caption.** The caption gives about 0.015 T/σ⁴. The predicted row is 0.045, 0.069 and 0.103, which is 0.0041 T to 0.0046 T, more than three times smaller. If that's an effect of the finite diamond, say so.

> The prediction tends to 0.015 T/σ⁴ for very large T. In diamonds of these sizes the ends matter, and it is 0.004 T/σ⁴ to 0.005 T/σ⁴, as shown in the first row.

Also say that T is the height of a diamond here, but the thickness of a slab in Table 2.

**13. Two symbols do two jobs each.** κ is the strength of a link and also the normalised kernel κ(x, y). D is the dimension, a relation (script D) and a matrix in section 6. Rename the kernel and the matrix.

**14. Say what "state" leaves out.** Specialists will ask about the equation of motion, positivity and purity.

> We ask only for a positive two-point function with the right commutator. Any further condition, such as an equation of motion or purity, makes the no-go results stronger. It would have to be checked separately for the states in section 7.

**15. The result on full de Sitter symmetry deserves a number.** It's a theorem with a proof, buried in a paragraph. It also assumes that W is a function of the web alone, without the extra randomness that Theorem 2 allows. Say so there.

**16. Words a physicist outside the field will trip on.**
- "In law" (abstract): say "statistically the same".
- "Expanding patch": add "(the Poincaré patch, in flat slicing)".
- "Bunch–Davies" (Theorem 8): add "the standard vacuum of inflation".
- "Web": say once that this is a causal set made by sprinkling, since causal sets needn't be.
- Example (ii) under Theorem 3 needs a pointer to equation (9), which proves it.
- "Trivial" (section 9): say "acts on the vacuum as a constant".
- "It's right for the finite sets they study" sounds like marking someone's homework. Fix 5 removes it.

## What works well

The status box, Table 1, "What Theorem 5 doesn't say", and the plain admission that the Bunch–Davies vacuum is put in by hand are all clear and fair. The idea behind Theorem 1 is explained well enough for an outsider to follow. A physicist outside the field could read sections 1, 6.1, 7 and 8 and come away with the right picture, once the fixes above are made.
