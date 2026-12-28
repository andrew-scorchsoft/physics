# Referee's report: shrinking bubbles

**27 December 2026.** One fresh AI agent, told to break it. My checks are in `ref_check.py`. I wrote my own code before opening the repo's scripts. No specialist has checked any of this.

## Verdict

1. **The counterexample stands. PROVED.** It answers the question Horowitz and Lu wrote down. They may still feel that the interesting question is whether such a bubble keeps shrinking.
2. **The bound E ≥ S_h/2 stands. PROVED,** but only for data with SO(3)×U(1) symmetry. "Round" on its own claims too much.
3. **The circle-only extension stands, given the published theorems,** once two missing assumptions are added.
4. **Both slips in Yoshino's paper look real, and the second goes further than the repo says.** Two sentences in this folder about that paper are FALSE (section 4).

I found no counterexample to any theorem here.

## 1. The counterexample

| Check | Result |
| --- | --- |
| Y equation, from the Ricci tensor of their metric | Right (exact) |
| Positive functions | By hand: α(1)=0 and α′>0, so α>0 and H>0. Y starts at 32 with a positive source, so β>0 everywhere |
| Smooth tip | α has a simple zero (α′(1)=100/3), and everything is smooth in ρ. So ρ is even and √α odd in the distance from the tip |
| Circle size | β(1)=4/(R²α′(1)²) is their eq. for c, with R²=1/8 |
| Far away | α₁=0, α₂=−1/3, and the rest is exponentially small. Y−16ρ tends to a constant, so β→1. This fits their expansion |
| Their extra condition, h₂>0 | Holds, because it's H>0 |
| Energy, their normalisation (E=m+μ) | By hand E ≤ −(32−12−12·17/49)/32 = −0.4949. My numbers: −1.14542 from Y, and −1.14272, −1.14515, −1.14539 from the metric at ρ = 10³, 10⁴, 10⁵ |
| First push | R_θθ = 1 − 32·3/100 = 1/25, so Ä = −8π/25 < 0 |

**Is this their "expanding"?** Yes. They use Ä = −8πR_θθ(ρ₀), taken from Corley and Jacobson, where A is the bubble's area and time is proper time on the bubble. The choice of slicing doesn't matter. The bubble is a fixed place (where the circle vanishes), it starts at rest, and the sphere's size has zero slope there, so a varying lapse adds nothing. Area and radius give the same sign.

**Would they accept it?** As an answer to the sentence they wrote, I think so. They ask about "any" time-symmetric bubble, and this one has their symmetry, their far-away conditions and h₂>0. Two things to be open about:

- Their reason for asking is cosmic censorship: a collapsing negative-energy bubble "might form naked singularities". A dent 1/49 wide says little about that, and every bubble run for the note bounced (I didn't rerun them). The note should say so in its first answer, not only in the third.
- They might ask whether it needs an extremely thin layer. It doesn't seem to (NUMERICAL). In the same family I found an example with layer width 0.137, R²=0.62 and E=−0.010, so the layer is 0.17 of the circle's radius.

**Theorem 2 (dents): PROVED, with one small gap.** The corollary says "If r′>0 before, then r′>0 after". That isn't true for every φ allowed. It needs φ′(x) ≤ x for x ≥ 0. Such φ exist, so add that. The version in `blind.md` that keeps R fixed is also right.

## 2. The bound for round bubbles

**The steps hold. PROVED.**

- **Trapped in 5D and 4D agree.** The volume of S²×S¹ goes as r²f = S². So each 5D expansion is 2∂ln S, and the 4D one is the same times a positive factor.
- **The mass only grows.** I didn't use the null form. From the Hamiltonian and momentum constraints alone, for any moving round data, I get exactly
  M′ = (3/8)(S²/f)[S′(p²+q²) − 2Ṡpq], with p=f′/f and q=K_φ.
  This can't be negative when S′ > |Ṡ|, which is the untrapped condition.
- **It's their energy.** With r=ρ and f=1+2μ/ρ, 1−2M/S → 1−2(m+μ)/ρ, so M→m+μ, scalar part included. The K term drops out if K falls like ρ⁻², as assumed. The proof should state that assumption.
- **The bubble does no harm.** There M ≈ −r₀³/(8ℓ^{3/2}), which tends to −∞. The proof starts from infinity and stops at the first marginal surface, where S>0, so it never uses the singular point. It doesn't even need the bubble to be smooth.
- **Theorem 3′ is right.** The two surfaces share a tangent plane, so the K terms match, and the inner one has at least as much mean curvature.
- **The edge of collapse:** right, and it follows at once from the bound.

**What to fix**

1. **Say SO(3)×U(1).** Data that are round but vary along the circle aren't covered. The note's "no slice that keeps the round symmetry" is too wide. That case is only a CONJECTURE.
2. **The metric form isn't fully general, and the proof doesn't say why that's fine.** The symmetry alone allows a mixed term K_ℓφ (electric charge). The momentum constraint gives K_ℓφ̂ = Q/(r²f²), which blows up at the bubble unless Q=0. A magnetic twist would change S²×S¹ at infinity. So both vanish for these bubbles. For a black string with no bubble they needn't, but they only add positive energy.

**Attempts to break it (NUMERICAL)**

- The plain black string gives E=S_h/2 exactly, so the bound can't be improved.
- Random round data with a throat, 1,800 cases, half moving: smallest E/(S_h/2) = 1.000001. This is a weak test, because it uses the same mass formula.
- Yoshino's exact family, with its own mass formula, is an independent test. In 34,258 cases with a horizon round a bubble, horizon area/(16πE²·length) is at most 0.9557, and E>M/2 every time.

## 3. Circle symmetry only

I opened both papers.

- **Bray.** Theorem 1 is for a complete manifold with no boundary. **Cite Theorem 19 instead.** It's the version with an outer-minimising minimal boundary, and that's what we need, because the inside is singular after dividing out the circle. It needs three dimensions, scalar curvature ≥ 0 and standard fall-off. I rederived the scalar curvature formula and it's right.
- **Galloway and Lee.** Theorem 4 covers dimensions below 8, the dominant energy condition everywhere, and a boundary with θ₊<0 strictly. It gives E ≥ |P|. The scalar and Maxwell fields satisfy this. Corollary 6 also allows θ₊≤0, if each piece of the boundary has a point with θ₊<0. So only fully marginal boundaries are left out.

**Two missing assumptions**

1. **The circle action must be free outside the surface.** "The circle never shrinks" isn't enough. There could be isolated fixed points, or circles that close up early, and the quotient would then have cone points. "Encloses every bubble" should say "encloses every point where the action isn't free".
2. **The surface must enclose all the bubbles.** `PROOF.md` says this but the note doesn't. A black string sitting beside a bubble isn't ruled out at negative energy.

With those added: PROVED, given the published theorems.

## 4. Yoshino, 2501.11642

I derived this from Sections II, III and V before reading our scripts or `PRIOR-WORK.md`. `PROOF.md` had already told me what to look for, so it wasn't fully blind. I read the arXiv version, not the journal one (Phys. Rev. D 111, 084048).

**Fig. 5, right: about 97% sure it's a slip (NUMERICAL).** The formulas for F, Ω and M_ADM solve the constraint exactly. They never give an area ratio above 0.9557. The plot shows up to about 1.4. If a₂'s sign is flipped in the area only, with the horizon's position left alone, the plot is reproduced:

| r_min/M | Level | Read off plot (r_B/M) | Their formulas | a₂ flipped |
| --- | --- | --- | --- | --- |
| 12 | 0.2, 0.4, 0.6 | 0.52, 1.29, 1.80 | 0.632, 1.931, none | 0.528, 1.286, 1.800 |
| 1.8 | 0.8, 1.0, 1.2 | 0.079, 0.170, 0.221 | none, none, none | 0.079, 0.170, 0.221 |

I read the last row by eye from a 300 dpi copy, after a poorer reading at low resolution.

**Bubbles in Sec. III.B: singular unless r_B=r_min. PROVED from their formulas.** The slope of the sphere's radius at the bubble is (r_B²−r_min²)/(r_B²+Mr_B+r_min²). It must be zero on a smooth bubble, because the place where a symmetry stands still has no extrinsic curvature. Otherwise a curvature component grows as 1/(r−r_B), even with the period chosen to avoid a cone.

**Sec. V has the same problem, which the repo missed. PROVED from their formulas, plus a reading of one figure.** Their first boundary condition only keeps the equation finite. A smooth bubble also needs ∂_r(Ψ²r)=0, and with their conditions that forces S=1+r₁/r₀ for every angle. For r₀=1 and r₁=3 that's S=4. Their plot has S varying with angle, between about 3.5 and 4.7. So all five of those bubbles have a 1/distance curvature singularity too. Their form of Φ is too narrow to allow both conditions at once.

**Does it change their conclusions? Yes, some.**

- Area above the Schwarzschild string's (Sec. III.B and the summary): **FALSE** for their formulas. The comparison with the Gregory–Laflamme instability loses its basis.
- With M>0, as they take it, the smooth cases have M_ADM=M/2>0 and no horizon round the bubble. So their negative-mass bubbles and hidden bubbles are all singular ones.
- The strings with no bubble (Sec. III.A) and the multi-string data (Sec. IV) aren't affected.

**How it could be our misreading.** The plot could use a definition of area that isn't in the text, though the text gives A₃ plainly. The author may accept a weak singularity at the bubble: he only asks for no conical one, and the curvature is integrable. The journal version may differ. I'd be about 98% sure of the curvature result either way, since it's a two-line calculation.

**Two of our sentences are FALSE and need changing**

- `PROOF.md`: "The formulas and the rest of the paper aren't affected." The formulas aren't, but the text and the summary repeat the claim.
- `PRIOR-WORK.md`: "The paper's other sections use a different ansatz that does impose regularity." It imposes only part of it.

Also, the maximum is 0.956 to three places, not 0.955.

## What I didn't check

The evolution runs, the table of bounces and the nine edges (NUMERICAL, theirs). The search for earlier work. The no-symmetry case, which is rightly marked CONJECTURE.
