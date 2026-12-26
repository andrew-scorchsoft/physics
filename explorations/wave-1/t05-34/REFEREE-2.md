# Second referee's report: Corollary A1 and Theorem A4

Written by an AI agent that had no part in the work. No specialist has checked it. Scope: Corollary A1 and Theorem A4 in section 3 of [PROOF.md](PROOF.md), and the remarks attached to them. Theorem A was taken as given. I read the statements and looked for counterexamples before reading the proofs.

## Verdict

**Both hold, with fixes.** I found no counterexample to either as I read them. A1's proof is sound. A4's idea is right, but its statement leaves three things unsaid, and one of them makes the theorem false if read the wrong way. With a start time there is also a real gap in A4's proof. It can be filled in a few lines using what is already assumed, and the filling is below. Two of the plain-English consequences of A1 say more than A1 proves.

| | Status | Needs |
| --- | --- | --- |
| A1(i) | Holds | One quantifier |
| A1(ii) | Holds | One line on distributions, one constant |
| Bullets after A1 | Overstated | Ring and light aren't compact sources |
| A4, no start time | Holds | Fixes 1 and 2 |
| A4, with a start time | Holds once a gap is filled | Fix 3 |

## Attempts to break them

**1. A4, reading "traceless part" the everyday way. This breaks it.** Take b = (p^2 eta - p p) phi, a pure spin-0 source. Its spin-2 part is zero, but b - (1/4) eta tr b isn't. Now let D = 0 on pure spin-0 sources and infinity on everything else. This D is invariant and lower semicontinuous, because those sources form a closed subspace. Let G apply the local spin-2 operator p^2 b - (1/3)(p^2 eta - p p) tr b and then the retarded inverse of p^2. That G is causal, tempered and invariant, and it vanishes on pure spin-0 sources, so Lemma 1 holds with any finite M. D is finite for a compact source whose everyday traceless part isn't zero, yet G responds to traceless sources. So the definition has to be in the statement.

With the right definition, the same example is useful. It shows the "infinite" horn of A4 is consistent, so A4 can't be strengthened to rule it out.

**2. A4, dropping compact support of b.** This fails too, as expected: D can be finite on sources with only timelike momenta and say nothing about spacelike ones. The statement does say "compact support", so nothing to fix.

**3. A4 with an odd D that no measure describes.** For example, D = sum of |c_i|^2 on finite sums of c_i (g_i b), with the shifted copies treated as orthogonal. Lower semicontinuity rules this out. Even without it, Lemma 1 and the continuity of G force G = 0 there. See the optional improvement below.

**4. A1(i) with momenta that aren't spacelike.** Theorem A only controls spacelike p, so I looked for a causal response living on or inside the light cone. The support argument kills it. g vanishes outside a compact set minus the forward cone, so g-hat is a boundary value of one analytic function, and zero on an open set means zero everywhere. g is smooth, so it is zero at every point, not just almost everywhere.

**5. A1(ii) with a G that isn't symmetric.** An unsymmetric invariant form might have paired the trace of one source with the spin-2 part of the other. It can't. Solving for all invariant bilinear forms, with no symmetry assumed, gives exactly two. Both are symmetric and neither mixes the parts.

## Line by line

**A1(i).** f * b is conserved, traceless, rapidly decreasing, and has momenta in a compact spacelike set, so Theorem A applies. Swapping the integral with G is allowed because G is tempered. The support claim is right: x lies in supp a - supp b - (forward cone).

**A1(ii).** Correct. G is a distribution in p, so "at spacelike p, G is a bilinear form" needs a word (fix 5). I checked that d d W is symmetric, conserved and traceless. The smeared linearised Weyl tensor is -2 times h(a), not h(a), with the usual curvature convention. The conclusion isn't affected.

**The operator p^2 b - (1/3)(p^2 eta - p p) tr b.** Conserved, traceless and local. Correct. I didn't open Bednorz and Belzig to check the reference to their eq (10).

**A4, smearing.** Correct for real f if lower semicontinuity is meant in the topology of rapidly decreasing functions. Riemann sums do converge there, and the coefficient sums tend to the integral of |f|.

**A4, spanning.** Correct. Three points needed checking, and all are fine. b-hat(p0) is complex, but the five-dimensional part stays irreducible over the complex numbers. The set where the spin-2 part is non-zero is open and dense, because p^2 times that part is analytic. H here must mean the group fixing p0, and it does.

**A4, continuity.** Correct. The f_i can be taken real, because b-hat(-p) is the conjugate of b-hat(p). I rebuilt random traceless c this way from a compact b, with and without a trace.

**A4, finish.** Steps 1 to 3 work on O in place of U: O is a union of whole surfaces p^2 = Q^2, and steps 1 to 3 only need the traceless tensors there. Without a start time, the proof is complete. With one, see fix 3. A1(i) does only need one open set.

## Exact fixes

**1. Define the spin-2 part in the statement of A4 (needed).** Replace "whose traceless (spin-2) part isn't zero" with:

> whose spin-2 part isn't zero, meaning that p^2 b - (1/3)(p^2 eta - p p) tr b isn't identically zero. (This isn't the same as b having a non-zero traceless part b - (1/4) eta tr b, which pure spin-0 sources also have.)

**2. Say what D is, and in which sense sources converge (needed).** The proof opens with "the sources with finite D form a linear space" and "sqrt(D) is a seminorm". That needs D to be quadratic, and condition 1, which said so, has been dropped. Replace "Now let D take values in [0, infinity]" with:

> Now let D be a quadratic form that may be infinite: D takes values in [0, infinity], D(rb, rb) = r^2 D(b, b), and D(b + c, b + c) + D(b - c, b - c) = 2 D(b, b) + 2 D(c, c).

After "if sources b_n tend to b" add "(as rapidly decreasing functions)".

**3. Fill the gap with a start time (needed).** With a start time, D is only given for sources that begin at some finite time. Theorem A extends it to the rest "by continuity", which A4 has given up. But f * b and c have no beginning, so D(f * b, f * b) and D(c, c) aren't yet defined. Add after *Smearing*:

> *With a start time.* D is then given only for sources that begin at some finite time. Let c be a finite sum of f_i * (g_i b), with rapidly decreasing f_i, and let c^(s) be the same sum with each f_i cut off smoothly before the time -s. By smearing, sqrt(D(c^(s) - c^(r), c^(s) - c^(r))) <= (sum of ||f_i^(s) - f_i^(r)||_1) sqrt(D(b, b)). So D(c^(s), c^(s)) has a limit, which we call D(c, c). It doesn't depend on how c is written: if c = 0, then c^(s) is the limit of c^(s) - c^(r) as r grows, so lower semicontinuity gives D(c^(s), c^(s)) <= liminf over r of D(c^(s) - c^(r), c^(s) - c^(r)), which tends to 0 as s grows. The extended D is still quadratic and invariant, and the smearing bound still holds.

In *Finish*, replace "and step 5 goes through" with:

> so D(c, c) = 0 gives D(c^(s), c^(s)) -> 0 faster than any power. Each c^(s) begins no earlier than -s minus a constant fixed by the supports of the g_i b. Moving a and c^(s) later by s plus a constant and using Lemma 1, as in step 5, gives G(a, c^(s)) -> 0. G is tempered, so G(a, c) = 0.

**4. Tone down two bullets after A1 (needed).** A ring that spins for ever isn't a compact source. Nor can a compact conserved source leave net angular momentum or energy behind, since those totals are zero for it. So "by (i)" isn't enough on its own.

- *Frame dragging* is true, and there is an exact version. Take any function Phi(x) and any switching function chi(t), set V = curl(z Phi) with z the unit vector along the axis, and let b^{0i} = chi lap V_i and b^{ij} = -chi' (d_i V_j + d_j V_i), with b^{00} = 0. This is conserved and traceless. Choose lap Phi to match the ring, and cut Phi off at a radius R. Inside R, b is the difference between a left-spinning and a right-spinning ring, switched on at time -s. The opposite spin sits in a shell beyond R, and if R is large enough no signal from it reaches a. By (i) the response is exactly zero. Suggested text: "By (i), a ring spun up to the left and the same ring spun up to the right give the same field. (An everlasting ring isn't a compact source. Put the opposite spin in a shell too far away to matter.)"
- *Light.* A free pulse isn't compact or rapidly decreasing in space-time, and light being emitted isn't conserved by itself. Suggested text: "Maxwell's T is traceless, so it adds nothing to the trace, and by (i) the trace is all that counts. (For a pulse that was never emitted, this is the limit in which a traceless start is pushed back.) An emitter does change the field if its own trace changes."

**5. Small ones.**

- A1: say "for every a of compact support" in (i), and "every b of compact support" in (ii).
- A1(ii): after "a bilinear form unchanged by H", add "(G is a distribution in p there, but it is Lorentz covariant, so on each surface p^2 = Q^2 it is a smooth invariant tensor, and only the dependence on Q^2 can be rough)". Positivity isn't available for G, so step 2 can't simply be quoted.
- A1(ii): "smeared with W" should read "smeared with a trace-free W that has the symmetries of the Weyl tensor is, up to a constant factor, h(a)". Then "its mean is zero" should read "it doesn't respond to any source".
- A4 *Spanning*: say that H means the group fixing p0, and that spans are over the complex numbers.
- A4 *Meaning*: "a working spin-2 response" should read "any causal, translation-invariant response to a traceless compact source, with D Lorentz invariant and lower semicontinuous". As it stands, the paragraph drops the conditions.

## Optional improvement: lower semicontinuity isn't needed when there's no start time

Let D' be the largest lower semicontinuous form below D, that is, D'(b, b) = the least possible liminf of D(b_n, b_n) over sequences b_n tending to b. It is again quadratic, and it has the same symmetries. G(a, .) is continuous, so Lemma 1 passes to the limit: G(a, b)^2 = lim G(a, b_n)^2 <= 4 M(a, a) D'(b, b). D' is also finite wherever D is. So the proof runs with D' in place of D, and the extra condition can be dropped. I haven't extended this to the case with a start time, where the sources b_n might begin earlier and earlier.

## What I ran

`python scripts/referee2/check_a1_a4.py`, a few seconds, all passing. It shares no code with `verify.py`. It covers the invariant forms without assuming symmetry, the spanning and rebuilding steps with a real compact source, the pure spin-0 example, the Weyl smearing and its constant, the ring source, and the smearing bound in a one-dimensional model. These are spot checks. The verdict rests on reading the proofs.
