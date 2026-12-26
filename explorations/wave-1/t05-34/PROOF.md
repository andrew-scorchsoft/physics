# Proofs

Written and refereed by AI agents. No specialist has read them.

- **First AI referee** ([REFEREE.md](REFEREE.md)): Theorem A, an earlier version of Corollary A1, and most of section 4.
- **Second AI referee** ([REFEREE-2.md](REFEREE-2.md)): Corollary A1 and Theorem A4, taking Theorem A as given. Both held, with fixes. The fixes are now in the text.
- **Not checked by any referee:** the fixes themselves. After the first report, those are the complex case in section 2 and the end of step 5. After the second, they are the start-time paragraph in A4, the last remark after A4 and the reworded remarks after A1. Neither report mentions Corollaries A2 and A3, or lists B4(i) among its checks.

[LOG.md](LOG.md) lists every change.

Units have c = hbar = 1. The signature is (-,+,+,+) and p^2 = k^2 - w^2, so p^2 > 0 means spacelike.

## 0. Setting

Work to linear order around flat empty space.

- **Sources.** A source is a real, conserved, symmetric tensor T^{mu nu}(x), smooth and rapidly decreasing. We test the theory on pairs of source histories T+ and T-, the two branches of a superposition. Write Tbar for their average and Delta for their difference.
- **Metric.** The metric disturbance h is a classical random field, known up to coordinate changes. So only smeared values h(a) = integral of h_{mu nu} a^{mu nu} count, with a conserved.
- **Response.** The mean of h(a) shifts by G(a, b) when the source shifts by b.
- **Field noise.** M(a, a) is the variance of h(a).
- **Decoherence.** The coherence between the two branches is multiplied by a factor of size exp(-Gamma), with Gamma = (1/2) D(Delta, Delta). In Theorem A, D is finite and continuous. Theorem A4 lets it be infinite for some sources.
- **Start time.** If the theory starts on a surface t = t0, D and G are first given for sources after t0. Translations extend them to all sources of compact support. A source with an infinite past means the limit in which its start is pushed back.

This is the general Gaussian classical-quantum theory. Memory is allowed: G, M and D can be any kernels in space and time. In the scalar analogue, replace T^{mu nu} by a scalar source J.

**Classical** means this. For every set E of metric histories, the weight that the theory gives to (T, T') and E is positive definite as a kernel in (T, T'). That is complete positivity with h as a classical record.

## 1. The trade-off (known, derived here with its constant)

**Lemma 1.** If M(a, a) is finite, then G(a, b)^2 <= 4 M(a, a) D(b, b) for all conserved a, b.

*Proof.* Take T± = ±b/2. For any event E about the number x = h(a), positivity of the two-by-two weight gives |Q(E)| <= sqrt(P+(E) P-(E)), where P± are the probabilities in the two branches and Q is the coherence. Add up over a fine partition: the total coherence obeys exp(-Gamma) <= BC, where BC = integral of sqrt(p+ p-) dx. For two Gaussians with variance M(a, a) whose means differ by G(a, b), BC = exp(-G(a, b)^2 / (8 M(a, a))). Since Gamma = (1/2) D(b, b), the claim follows. ∎

**It doesn't need Gaussian noise.** Let V± be the variances of x and s the shift between its means. Writing p+ - p- as a product of the difference and the sum of square roots, Cauchy-Schwarz about the midpoint of the means gives

s^2 <= 4 (1 - BC) (V+ + V- + s^2/2).

Also Gamma >= 1 - BC. Scale the source by e and let e go to 0. If Gamma = (e^2/2) D(b, b) + o(e^2), s = e G(a, b) + o(e) and V± tends to M(a, a), then G(a, b)^2 <= 4 M(a, a) D(b, b) again. So everything below holds for the *weak-source response* of any classical theory with those limits.

## 2. The key lemma (known)

The mathematics is standard: non-compact groups like SO(2,1) have no non-trivial finite-dimensional unitary representations. Its use on tensors is published too. [Bednorz and Belzig, 2203.13187v2](https://arxiv.org/abs/2203.13187), section II.A, "just assuming invariance and positivity", show that the correlations of a conserved vector vanish at spacelike momentum, and that those of a conserved symmetric tensor keep only the trace, their eq (8). They apply it to vacuum noise. We apply it to decoherence.

**Lemma 2.** Let H be the identity component of SO(2,1), acting on a finite-dimensional real space V. Let K be a symmetric form on V with K >= 0 that H leaves unchanged. Then K vanishes on every irreducible part of V that isn't trivial.

*Proof.* The kernel N of K is a subspace that H preserves, and H acts on V/N by isometries of a positive definite form. A boost acts on V as exp(eta B), where B can be diagonalised with real eigenvalues (weights). On V/N the eigenvalues of exp(eta B) must have size 1 for all eta, so every eigenvector of B with non-zero weight lies in N. Each non-trivial irreducible part W has such a vector: if all its weights were zero, every boost would act trivially, and boosts generate H. So N meets W, and since W is irreducible, N contains W. By Cauchy-Schwarz for K >= 0, vectors in N also have no cross terms with anything else. ∎

**Applied to gravity.** Fix a spacelike p = (0; 0, 0, Q). A conserved source obeys p_mu T^{mu nu} = 0, so its components are a symmetric tensor over the directions (t, x, y). Under H, that is a trivial part (the trace) plus one irreducible five-dimensional part (the traceless, or spin-2, part). So an invariant K >= 0 sees only the trace.

*Complex case.* Section 3 needs this for a complex Hermitian K. H acts by real matrices, so the lemma applies to the real part of K. For real v, v^T K v only involves that real part. So K(v, v) = 0 for real traceless v, and by Cauchy-Schwarz for complex ones too.

*Concrete version.* The invariant forms are c2 K2 + c0 K0, with K0 = |tr T|^2 and K2 = T*_{ab} T^{ab} - |tr T|^2/3. A source with only a momentum density T_{0x} gives -2 c2. A source with only a shear stress T_{xy} gives +2 c2. Both must be >= 0, so c2 = 0.

**Applied to electromagnetism.** A conserved current is a vector over (t, x, y), which is irreducible and non-trivial. So K = 0 altogether.

**Contrast.** For timelike p the group is SO(3), which has no boosts, and K2 is positive. Ordinary gravitational wave noise is fine.

## 3. Theorem A: classical spin-2 forces can't be Lorentz invariant

**Theorem A.** Suppose

1. Lemma 1's inequality holds, and D is a finite, continuous quadratic form on rapidly decreasing conserved sources;
2. D is unchanged by translations and by rotations and boosts;
3. the field variance is finite: either M(a, a) is finite and doesn't change in time, or the theory starts on an initial surface t = t0 and M(a_s, a_s) grows at most like a power of s when a is moved later by s;
4. the response is unchanged by translations.

Then G(a, b) = 0 for every a of compact support and every conserved, traceless source b whose momenta lie in a compact set of spacelike p.

*Proof.*

**Step 1: D as a measure.** On the open region U = {p^2 > 0}, the projector Pi onto conserved tensors is smooth. So S -> D(Pi S, Pi S) is a positive, translation-invariant, continuous form on test tensors with momentum support in a compact part of U. By the Bochner-Schwartz theorem it equals the integral of S-hat* dmu S-hat, with mu a positive matrix-valued measure on U.

**Step 2: symmetry.** mu is Lorentz covariant, so it equals its own average over a small smooth patch of the Lorentz group. The group moves points freely along each surface p^2 = Q^2, so this average has the form dnu(Q^2) times the invariant measure on the surface times a smooth matrix density K(p). For nu-almost every Q^2 that density is >= 0 and covariant, so at p = (0; 0, 0, Q) it is unchanged by H.

**Step 3.** Lemma 2, in its complex form, says K has no traceless part. So D(b, b) = 0 for the sources b in the theorem.

**Step 4, no start time.** Lemma 1 gives G(a, b)^2 <= 4 M(a, a) x 0 = 0.

**Step 5, with a start time.** D is unchanged by translations, so it is defined on all sources of compact support, and by continuity on all rapidly decreasing ones. Steps 1 to 3 still hold. Write b as two derivatives of a superpotential:

b^{mu nu} = d_alpha d_beta U^{mu alpha nu beta}, where U-hat is minus (b^{mu nu} p^alpha p^beta + b^{alpha beta} p^mu p^nu - b^{mu beta} p^nu p^alpha - b^{alpha nu} p^mu p^beta) / p^4.

This is smooth because p^2 isn't zero on the support. Cut off U smoothly before the time t0 - s, and call the resulting source b^(s). It is still conserved. The missing piece e_s = b - b^(s) falls faster than any power of s. Since D(b, b) = 0, Cauchy-Schwarz gives D(b, .) = 0, so D(b^(s), b^(s)) = D(e_s, e_s) also falls faster than any power. Now move a and b^(s) later by s, so that both sit where the theory is defined. By translation invariance and Lemma 1,

G(a, b^(s))^2 <= 4 M(a_s, a_s) D(e_s, e_s) -> 0.

G(a, b) is the limit of G(a, b^(s)), so it is zero. ∎

**What isn't assumed.** The noise M needn't be Lorentz invariant, or Gaussian (section 1). The kernels can have any memory. Nothing is assumed about heating. The theorem doesn't need causality, or a Lorentz-invariant response.

**Corollary A1 (only the trace gravitates).** Suppose also that G is a tempered kernel and is causal: G(a, b) = 0 unless a meets the causal future of b.

(i) G(a, b) = 0 for every a of compact support and *every* conserved, traceless b of compact support, whatever its momenta. So two conserved sources with the same trace have the same effect on the mean field.

(ii) If G is also Lorentz invariant, then G(a, b) = 0 for every conserved, traceless a of compact support and every conserved b of compact support, traceless or not. So the mean metric that sources produce is conformally flat at linear order.

*Proof.* (i) Let b_x be b moved by x, and g(x) = G(a, b_x). For any test function f whose momenta are spacelike and in a compact set, the integral of f g is G(a, f * b) = 0. This is Theorem A, because f * b is conserved, traceless and made of those momenta. (Take real and imaginary parts if f is complex.) So g-hat vanishes on the open set p^2 > 0. By causality g(x) vanishes unless x is in a compact set minus the forward cone, so g-hat is the boundary value of a function analytic in a tube. Such a function is zero if its boundary value vanishes on an open set. So g = 0.

(ii) At spacelike p, G is a bilinear form unchanged by H. (G is a distribution in p there, but it is Lorentz covariant. So on each surface p^2 = Q^2 it is a smooth invariant tensor, and only the dependence on Q^2 can be rough.) By (i) it sees only the trace of b. An invariant form can't pair the trivial part with the five-dimensional one (Schur's lemma), so it sees only the trace of a. Repeat the argument in (i) with a traceless. The linearised Weyl tensor, smeared with a compact, trace-free W that has the symmetries of the Weyl tensor, is h(a) up to a constant factor, with a^{mu nu} = d_alpha d_beta W^{mu alpha nu beta}. This a is conserved and traceless. So the mean Weyl tensor doesn't respond to any source of compact support. ∎

There are plenty of sources to use in (i): for any conserved b of compact support, p^2 b - (1/3)(p^2 eta - p p) tr b is a polynomial in p times b-hat, so it is conserved, traceless and still has compact support. This is, up to notation, eq (10) of Bednorz and Belzig.

What follows at linear order is below. Steady objects and free light pulses aren't sources of compact support, because a compact conserved source has no net energy, momentum or angular momentum. So each point says how to get from one to the other.

- **There is no frame dragging.** By (i), a ring spun up to the left and the same ring spun up to the right give the same field. An everlasting ring isn't a compact source, so put the opposite spin in a shell too far away to matter. In detail, let V = curl(z Phi), with z the unit vector along the axis, and let b^{00} = 0, b^{0i} = chi(t) lap V_i, b^{ij} = -chi'(t) (d_i V_j + d_j V_i). This is conserved and traceless. Choose lap Phi to match the difference between the two rings, and cut Phi off beyond a radius R. Let chi switch on at some early time, and off again after a. However early it switches on, R can be made large enough that no signal from the cut reaches a. The response is then exactly zero.
- **Light adds nothing to the field.** Maxwell's T is traceless, so it adds nothing to the trace, and by (i) the trace is all that counts. A free pulse that was never emitted is taken as the limit in which a traceless start is pushed back. We haven't built such a start explicitly. An emitter can still change the field if its own trace changes.
- **Matter doesn't bend light.** By (ii) the metric it produces is conformally flat, which light doesn't notice. A steady star is handled like the ring: b^{00} = chi lap phi, b^{0i} = -chi' d_i phi, b^{ij} = chi'' phi delta_ij is conserved, and phi can be cut off far away.
- **No source of compact support makes tensor gravitational waves** in the mean field, by (ii).

Newton's attraction between slow masses can survive, carried by the trace.

**Corollary A2 (forces from currents).** Replace T by a conserved current J and h by a potential A. Under the same assumptions Theorem A gives G(a, b) = 0 for every b made of spacelike momenta, and causality extends it to every conserved current of compact support. So separating two opposite charges and bringing them back has no effect on the mean field: there is no Coulomb force. The same holds for each colour of a gauge field at linear order.

Lemma 2 covers any other finite set of components too: at spacelike momentum only parts that boosts leave alone can decohere. We have written out the consequences for vectors and two-index tensors only.

**Theorem A4 (infinite decoherence is all or nothing).** Now let D be a quadratic form that may be infinite: D takes values in [0, infinity], D(rb, rb) = r^2 D(b, b) for real r, and D(b + c, b + c) + D(b - c, b - c) = 2 D(b, b) + 2 D(c, c). Keep conditions 2 to 4, Lemma 1 and the assumptions of A1. Replace continuity by a weaker condition: D is lower semicontinuous, meaning that if sources b_n tend to b (as rapidly decreasing functions) then D(b, b) <= liminf D(b_n, b_n). If the theory has a start time, this is asked of all sources that begin at some finite time, even when the b_n begin earlier and earlier.

Suppose D(b, b) is finite for just *one* conserved source b of compact support whose spin-2 part isn't zero, meaning that p^2 b - (1/3)(p^2 eta - p p) tr b isn't identically zero. (This isn't the same as b having a non-zero traceless part b - (1/4) eta tr b, which pure spin-0 sources also have.) Then the conclusion of A1(i) still holds.

*Proof.* The sources with finite D form a linear space that translations, rotations and boosts preserve, and sqrt(D) is a seminorm on it. Both follow from D being quadratic.

*Smearing.* For rapidly decreasing f, approximate f * b by finite sums of translates of b. Each sum has sqrt(D) at most the sum of its coefficients' sizes times sqrt(D(b, b)). By lower semicontinuity, sqrt(D(f * b, f * b)) <= ||f||_1 sqrt(D(b, b)). With a start time, this is so far only for f of compact support.

*With a start time.* D is then given only for sources that begin at some finite time, and there is no continuity to extend it. Let c be a finite sum of f_i * (g_i b), with rapidly decreasing f_i and Lorentz transformations g_i. Let c^(s) be the same sum with each f_i cut off smoothly outside a ball of radius s in space-time. So c^(s) has compact support, and so do its boosted copies. By smearing,

sqrt(D(c^(s) - c^(r), c^(s) - c^(r))) <= (sum of ||f_i^(s) - f_i^(r)||_1) sqrt(D(b, b)).

So D(c^(s), c^(s)) has a limit, which we call D(c, c). It doesn't depend on how c is written. To see this, suppose c = 0. Then c^(s) is the limit of c^(s) - c^(r) as r grows, so lower semicontinuity gives D(c^(s), c^(s)) <= liminf over r of D(c^(s) - c^(r), c^(s) - c^(r)), which tends to 0 as s grows. The extended D is still quadratic and invariant, and the smearing bound still holds.

*Spanning.* b-hat is analytic because b has compact support. So the set of spacelike p0 where the spin-2 part of b-hat(p0) isn't zero, and where its trace isn't zero unless it vanishes identically, is open and dense. Fix such a p0. From here on H is the identity component of the group that fixes p0, and spans are over the complex numbers. The vectors g b-hat(p0) with g in H span a space that H preserves. The trivial and five-dimensional parts are irreducible (over the complex numbers too) and different, so this space contains the whole five-dimensional part. Pick finitely many g_i whose vectors g_i b-hat(p0) span it. The Fourier transforms of the sources g_i b still span the spin-2 part at every p in a small ball around p0: either they span all six dimensions, or b is traceless and they span all five.

*Continuity.* So any conserved traceless c with momenta in that ball (and its mirror image under p -> -p) is a finite sum of f_i * (g_i b), with rapidly decreasing f_i that depend linearly and continuously on c. They can be taken real because b-hat(-p) is the complex conjugate of b-hat(p). Then sqrt(D(c, c)) <= (sum of ||f_i||_1) sqrt(D(b, b)). So D is finite and continuous on such c.

*Finish.* Using boosted copies of b, the same holds near every point of a Lorentz-invariant open set O of spacelike momenta. A partition of unity extends it to all c with momenta in a compact part of O. Steps 1 to 3 then give D(c, c) = 0, with O in place of U and the projector onto conserved, traceless tensors in place of Pi. Without a start time, Lemma 1 gives G(a, c) = 0 at once. With one, cut off the f_i as above instead of a superpotential. The tail has sqrt(D) at most (sum of ||tail of f_i||_1) sqrt(D(b, b)), which falls faster than any power, so D(c, c) = 0 gives D(c^(s), c^(s)) -> 0 just as fast. Each c^(s) begins no earlier than -s minus a constant fixed by the supports of the g_i b. Moving a and c^(s) later by s plus a constant and using Lemma 1, as in step 5, gives G(a, c^(s)) -> 0. G is tempered, so G(a, c) = 0. Finally, the proof of A1(i) only needed G to vanish on some open set of momenta, and O will do. ∎

**Meaning.** Take a Gaussian theory whose metric noise is finite, as in condition 3, and whose decoherence D is Lorentz invariant and lower semicontinuous. Any causal, translation-invariant response to a traceless compact source then needs infinite decoherence for *every* compact source difference with a spin-2 part. A superposition of two places for a slow body, later recombined, is such a difference. (A purely spin-0 difference would need stresses comparable with its energy density.) So interference would never be seen, but it is.

**The infinite case can't be ruled out by argument alone.** Let D be 0 on pure spin-0 sources, b = (p^2 eta - p p) phi, and infinite on all others. Let G apply p^2 b - (1/3)(p^2 eta - p p) tr b and then the causal inverse of p^2. This D is invariant and lower semicontinuous, G is causal and invariant, and Lemma 1's inequality holds for any finite, positive M, because G vanishes wherever D does. So it takes observation, not A4, to exclude it. The same example is why "spin-2 part" had to be defined with care above.

**Without a start time, lower semicontinuity isn't needed.** Let D'(b, b) be the least possible liminf of D(b_n, b_n) over sequences b_n tending to b. D' is quadratic, lower semicontinuous and no larger than D, with the same symmetries. G(a, .) is continuous, so Lemma 1 passes to the limit: G(a, b)^2 <= 4 M(a, a) D'(b, b). The proof then runs with D' in place of D. We haven't extended this to theories with a start time.

**Corollary A3 (why quantum fields escape).** For a quantum mediator, the positivity condition involves only the dissipative part of G. In the vacuum that is zero at spacelike p, so no noise is needed there. The classical condition involves all of G.

## 4. The scalar analogue

Now J is a scalar, for example the trace of T, and F(z) is the response as a function of z = p^2. A causal invariant response is analytic except on the timelike axis z <= 0. Lemma 1 reads 4 M D >= |F|^2, so the total noise N = M + D acting on matter obeys N >= |F|.

A particle of mass m at rest that absorbs energy w absorbs p^2 = 2 m w and k = sqrt(w^2 + 2 m w). To lowest order, with a constant vertex g, it heats at the rate

P = (g^2 / (8 pi^2 m)) x integral from 0 to infinity of k w N(2 m w) dw.

**Proposition B1.** If |F| >= c/Q^2 for all large Q^2, then P is infinite. *Proof.* The integrand is at least of order w^2 x (1/w). ∎

**Proposition B2 (the registry claim is false).** There are Lorentz-invariant, causal, positive kernels with 4MD = |F|^2, a 1/r force and finite P. *Proof.* Two examples.

*Example A, exact long-range 1/r, but not steady.* Let f(z) = [(1 + sqrt(1 + z/mu^2))/2]^(-n) and

F = f/z, D = d0 |f|, source noise S = 1/(4 d0 |f|), M = |F|^2 S.

f is analytic off z <= -mu^2, f(0) = 1, and f falls like Q^(-n). D and S are positive, continuous and at most polynomially large, so they're honest noise kernels. At spacelike momentum N = f (d0 + 1/(4 d0 z^2)), so the integrand of P falls like w^(2 - n/2) at large w and grows only like w^(-1/2) as w -> 0, which is integrable. For n > 6, P is finite. The force is exactly 1/r up to corrections of order exp(-mu r), since f is analytic near z = 0. If the vertex grows like a power of Q, choose a larger n. Here M isn't integrable at the light cone, so the field has to start at some time and its fluctuations then grow (see B3). The kernels D, S and F are Lorentz invariant, but the state of the field isn't.

*Example B, steady and fully invariant, but 1/r only inside a window.* Let 0 < b << a < c_1 < ... < c_8 and

F = sqrt(1 + z/a) / sqrt(z (z + b)) x product over j of (1 + z/c_j)^(-1/2), M = D = |F|/2.

Every factor is analytic off z <= 0. |F| has only inverse-square-root singularities, so M and D are locally integrable. F falls like Q^(-9), so P is finite. For b << Q^2 << a, F is close to 1/z, so the force is close to 1/r for distances between a^(-1/2) and b^(-1/2). Beyond that it dies away. With a = 1 and b = 1e-8, V(r) times 4 pi r is 0.999 at r = 20, 0.88 at r = 2,000 and 0.03 at r = 200,000. The window can be made as long as you like. ∎

Example B alone settles the registry claim. By B1 and B3 no steady invariant example can have 1/r at every distance.

**Proposition B3 (a steady, invariant classical scalar can't carry an exact 1/r tail).** If M and D are locally finite, then F can't behave like c/Q^2 as Q^2 -> 0 from the spacelike side. *Proof.* On a compact region K touching the light cone away from p = 0, the integral of |F| is at most 2 sqrt(M(K) D(K)), which is finite. But 1/|p^2| isn't integrable there: it diverges logarithmically. ∎ The same argument rules out any undamped free wave, F ~ 1/(p^2 + mu^2) near its mass shell.

**Proposition B4 (dark vacuum), at lowest order.** Matter in its vacuum absorbs p with rate density K = N - Im F for w > 0 (retarded side), times its spectral density rho(s) at s = -p^2.

(i) The rate per unit volume and time is infinite unless K = 0 wherever rho > 0. *Proof.* The integral over all k at fixed s is the infinite volume of a hyperboloid.

(ii) K = 0 forces Re F = 0 and N = |F| there. *Proof.* K >= |F| - |Im F| >= 0. ∎

(iii) If rho > 0 for all s > 0 (matter with massless quanta), then F is a finite sum of odd powers of Q, so there's no 1/Q^2 tail. *Proof.* Let H(z) = sqrt(z) F(z). F is real at spacelike z, so its two boundary values on the cut are complex conjugates. If they're purely imaginary, H has equal real values on both sides, and so is analytic across the cut. H is then analytic except at 0, and power-bounded, so it's a finite sum of integer powers of z. ∎

(iv) If all matter has mass at least m, Example B with every c_j < 4 m^2 has K = 0 above the pair threshold. *Proof.* For s above all branch points on the retarded side, each factor of type (1 + z/c)^(1/2) is -i times a positive number. The factor before the product contributes (-i)/((-i)(-i)) = i, and the eight others contribute (1/(-i))^8 = 1. So F = i|F|. ∎

## 5. Independent check

`scripts/verify.py` checks Lemma 2 exactly with computer algebra, again with finite boosts and no projectors. It checks the polynomial spin-2 operator in A1 exactly, the spanning step in A4 on random sources, and the examples in section 4 numerically. The referee's scripts in `scripts/referee/` share no code with it. They check the superpotential in step 5, the non-Gaussian trade-off and the range of Example B. The second referee's script, `scripts/referee2/check_a1_a4.py`, shares no code with `verify.py` either. It checks the invariant forms without assuming symmetry, the spanning step in A4 with a compact source, the Weyl smearing in A1, the ring source and the pure spin-0 example. The analytic steps in section 3 (measures, cut-offs, tubes, lower semicontinuity) are checked by hand only, by AI. The top of this page says which of them no referee has seen.
