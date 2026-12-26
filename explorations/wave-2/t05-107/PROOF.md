# Proofs

Written by an AI agent on 26 December 2026. An AI referee then read them line by line and found no error that breaks a theorem ([REFEREE.md](REFEREE.md)). We changed these parts afterwards, and nobody has rechecked them: the assumption on K in section 0, a remark after the proof in section 1, steps 2, 4, 6 and 7 of section 3, the wording of section 5, and the second bullet of section 6. No specialist has read any of it.

Units have c = hbar = 1. The signature is (-,+,+,+), and p^2 > 0 means spacelike. P is the set of spacelike momenta. G is the group of translations, rotations and boosts. T is its translation part.

## 0. Setting

**Sources.** S_c is the space of real, conserved, symmetric tensors b^{mu nu}(x) that are smooth and rapidly decreasing. At a spacelike p, a conserved tensor has six components: the trace part, and a five-dimensional traceless part, called **spin-2**. "A spacelike spin-2 source" means a traceless b in S_c whose Fourier transform is supported in a compact subset of P. Complex sources are handled through their real and imaginary parts.

**Decoherence.** We assume that the coherence between two source histories T+ and T- is multiplied by a factor of size exp(-Gamma(b)), with b = T+ - T-, where

1. Gamma is finite and continuous on S_c
2. Gamma doesn't change when b is translated, rotated or boosted.

Nothing is said about how fast Gamma grows with b. Wave 1 assumed that Gamma is a quadratic form.

**The noise field.** Complete positivity makes the total coherence K(T+, T-) positive definite, with K(T, T) = 1. Its *size* is exp(-Gamma(b)), a function of b alone. Its phase can be anything. The complex conjugate of K is positive definite too, and so is the product of the two (Schur's theorem). That product is |K|^2 = exp(-2 Gamma(b)). So exp(-2 Gamma(b)) is a positive definite, continuous function of b, equal to 1 at b = 0. (An earlier version also assumed that K itself depends on b only, up to phases. The referee pointed out that this isn't needed.) By Minlos's theorem (S_c is nuclear), it is the characteristic functional of a random field phi on the dual space S_c':

exp(-2 Gamma(b)) = E exp(i phi(b)), with phi symmetric, so that phi and -phi have the same law.

So **finite decoherence** only says that phi exists. **Finite variance** says that E phi(b)^2 is finite. They aren't the same. Elements of S_c' are tensor fields h up to changes of coordinates.

**The group at fixed momentum.** H is the identity component of the group that fixes p0 = (0; 0, 0, Q). It is SO_0(2,1), the part of SO(2,1) that doesn't reverse time. A boost in H acts on the spin-2 part with weights 2, 1, 0, -1, -2: it multiplies the components by exp(weight x rapidity).

## 1. Theorem 1: one momentum

**Theorem 1.** Let V be a finite-dimensional real or complex representation of H with no non-zero vector that H leaves fixed. Let nu be a measure on V without 0, unchanged by H, with nu(|v| > e) finite for every e > 0. Then nu = 0. So the only H-invariant probability measure on V is the point mass at 0.

*Proof.* Take a boost a_eta with rapidity eta, and let pi v be the part of v with positive weights. The smallest positive weight is L > 0. Put W(e) = {|pi v| > e}. Its measure is finite, and a_eta maps it into W(c e exp(L eta)). The measure is unchanged, so nu(W(e)) <= nu(W(c e exp(L eta))). The right side tends to 0 as eta grows, because these sets have finite measure and shrink to nothing. So pi v = 0 almost everywhere. Use the same argument for h a_eta h^{-1}, with h in a countable dense subset of H. By continuity, almost every v has no positive or negative weight part for any boost. So every boost fixes v, boosts generate H, and v = 0. For a probability measure, apply this to its restriction to V without 0. ∎

No assumption about variance or tails is used. The word *identity component* matters. For all of SO(2,1) the last sentence of the theorem is FALSE. Send the piece that reverses time to -1 and the rest to +1. Then the fair coin on {+1, -1} is invariant, and no non-zero vector is fixed. (On the spin-2 components nothing changes, because a measure unchanged by all of SO(2,1) is unchanged by H.) **Status: known in substance.** For probability measures it follows from Corollary 1.10 of [Bader, Duchesne and Lécureux, 1411.5327](https://arxiv.org/abs/1411.5327), which covers all algebraic actions. The version for infinite measures is a few lines more.

**What it means for jumps.** A jump law nu on V gives finite decoherence only if the integral of min(1, |v.b|^2) is finite. If that holds for one b that isn't fixed, it holds for all b in the span of its boosted copies. So at one spacelike momentum there are no invariant jumps with a spin-2 part, however wild.

**Why it isn't enough.** A field isn't a list of independent values, one for each momentum. For Gaussian noise it effectively is, because translation invariance makes different momenta uncorrelated. With infinite variance that step isn't available.

## 2. Theorem 2: faster than linear is enough

**Theorem 2.** Assume 1 and 2, and suppose that for every source b there is an exponent k > 1 with Gamma(t b) = O(t^k) as t -> 0. Then Gamma(b) = 0 for every spacelike spin-2 source b.

Wave 1 is the case k = 2.

**Lemma 2 (invariant seminorms).** Let N be a continuous seminorm on S_c that G leaves unchanged. Then N(b) = 0 for every spacelike spin-2 source b.

*Proof that Lemma 2 gives Theorem 2.* For a random number X with characteristic function u -> E exp(iuX), P(|X| > 2/t) is at most (1/t) times the integral over |u| < t of (1 - E exp(iuX)). With X = phi(b), that is O(t^k). Since k > 1, E|phi(b)| is finite. Put N(b) = E|phi(b)|. It is an invariant seminorm. It is continuous by the closed graph theorem: if b_n -> b and phi(b_n) converges in L^1, the limit is phi(b), because Gamma is continuous. By Lemma 2, phi(b) = 0 almost surely, so Gamma(b) = 0. ∎

*Proof of Lemma 2.* N extends to complex sources, up to a factor of 2. For integrable smooth f, N(f * b) <= 2 ||f||_1 N(b), because f * b is a limit of finite sums of translates.

*A useful tensor.* For a null vector n and p in P, put n_p = n - p (n.p)/p^2 and

E_n(p) = n_p n_p - (1/3)(eta - p p/p^2) (n_p.n_p).

It is conserved, traceless and smooth on P. If a Lorentz transformation sends n to d n, it sends E_n to d^2 E_n.

*Thin slabs.* Take n(s) = (1, cos s, 0, sin s) and a small neighbourhood K of p0. At s = 0 and p = p0, p.n(s) is zero and its s-derivative is Q. So near p0 the planes p.n(s) = 0 are the level sets of a smooth function s(p). Fix a smooth bump rho with integral 1, supported in (-1, 1), and a smooth chi supported in K. For small d > 0 let b_{d,s} have the Fourier transform rho(p.n(s)/d) chi(p) E_{n(s)}(p).

Undo the rotation by s, then boost so that n(0) becomes d n(0) and the opposite null vector m becomes m/d. The new Fourier transform is

d^2 rho(p.n) chi(p') E_{n(0)}(p), where p' has p'.n = d p.n, p'.m = (p.m)/d and the same transverse part, up to the rotation.

Its support has |p.n| <= 1, |p.m| <= C d and bounded transverse part, with p^2 in a compact set of positive numbers. So it lies in a compact K' in P that doesn't depend on d or s. As a function of p.n, (p.m)/d and the transverse part, rho chi is smooth with bounds that don't depend on d or s. Stretching one coordinate doesn't change the L^1 norm of the inverse Fourier transform. So the boosted source is d^2 f * b', with ||f||_1 <= C and with b' one fixed source, whose transform is a cut-off times E_{n(0)}. Hence

N(b_{d,s}) <= C d^2.

*Adding up.* Let c_d be the integral over s of b_{d,s}/d. About 1/d separate slabs contribute, so N(c_d) <= C d. As d -> 0, c_d converges, with all derivatives, to c_0, whose transform is chi(p) E_{n(s(p))}(p) divided by the size of the s-derivative of p.n(s). So N(c_0) = 0.

*Finish.* N(f * c_0) = 0 for all f, so we may multiply the transform by any smooth function. Apply elements h of H: this gives the same with n(0) replaced by h n(0). At p0, E_n = n n, and the tensors n n with n null and orthogonal to p0 span the traceless part. Choose five that do. They still span near p0. So N vanishes on every traceless source with momenta near p0. Every point of P can play the part of p0. A partition of unity finishes the proof. ∎

**Where spin 2 matters.** Each boost gains d^2 and there are 1/d slabs. For a conserved current the gain is only d, and the argument fails. So does the lemma: the largest value, over all light rays, of |sum of b_mu dx^mu along the ray| is a continuous invariant seminorm on conserved currents, and it isn't zero at spacelike momentum. The scale of the ray's direction vector drops out. For a tensor it doesn't. We haven't settled Theorem 2 for currents with 1 < k < 2.

## 3. Theorem 3: sprinkled jumps, however heavy the tail

**Sprinkled noise.** This is the relativistic version of rare, random kicks. A set of jump types and places X carries a sigma-finite measure nu that G leaves unchanged. Each x in X makes a field phi_x in S_c', and moving x moves its field. The decoherence is

Gamma(b) = integral over X of (1 - cos phi_x(b)) dnu(x).

We suppose that each jump is **localised or straight**: it comes with a flat subspace L_x of space-time, of dimension 0 (a point), 1 (a line, such as a particle's path), 2 (a sheet, such as a straight string) or 3 (a wall). Moving x moves L_x, and phi_x doesn't change under translations along L_x. The field may spread as far as it likes from L_x. Jumps may carry a frame, spin, internal structure and any distribution of strengths.

**Theorem 3.** If the decoherence Gamma of sprinkled noise is finite and continuous, then Gamma(b) = 0 for every spacelike spin-2 source b.

There is no condition on tails. The proof first turns "finite decoherence" into a finite count of momentum modes, then uses the boost argument of Theorem 1.

**Step 1: small jumps and large ones.** Average Gamma(t b) over 0 < t < 1. Since 1 - sin(u)/u >= c min(1, u^2), the integral of min(1, phi_x(b)^2) dnu is finite for every b.

**Step 2: coordinates.** Drop the x with phi_x = 0, and replace X by its image in the space of pairs (phi, L). The image measure is still sigma-finite, by step 1. Let Y be the pairs (phi_y, V_y) with V_y through the origin. Let N_y be the Euclidean complement of V_y. Each x is one y moved by one a in N_y. Translation invariance gives nu = (measure nubar on Y) times (Lebesgue measure da on N_y). This uses the standard product theorem: a sigma-finite measure on Y x R^m that shifts of R^m leave unchanged is a measure on Y times Lebesgue measure. (Treat each dimension of L_x separately, and identify N_y with R^m in a measurable way.)

Let D_y be the set of momenta p with p.v = 0 for all v in V_y. Because phi_y doesn't change along V_y, its Fourier transform is a distribution on D_y. The pairing p.a makes D_y the dual of N_y, and matches Lebesgue measures.

**Step 3: a lemma on band-limited functions.** Let f be a function on R^m of at most polynomial growth, with Fourier transform supported in a fixed ball. Let J be the integral of min(1, |f|^2), and suppose J is finite. Then f is bounded. If sup|f| > 1 then J >= c, with c > 0 fixed by m and the ball. If sup|f| <= 1 then ||f||_2^2 = J.

*Proof.* Choose k larger than the growth power. For any z the function |f(a)| (1 + |a - z|)^{-k} has a maximum, at a_0 say. By Bernstein's inequality with this weight, there is a radius r, the same for all z, with |f| >= |f(a_0)|/2 >= |f(z)|/2 on the ball of radius r about a_0. If f were unbounded, take z_i with |f(z_i)| -> infinity. The set {|f| > 1/2} has finite measure, so these balls stay in a bounded region. But f is bounded there, a contradiction. Once f is bounded, use Bernstein without the weight: |f| >= sup|f|/2 on a ball whose radius depends only on m and the ball of momenta. ∎

**Step 4: finitely many modes.** Let K be a small compact set in P. Choose smooth traceless conserved tensors e_1, ..., e_5(p) that form a basis near K, and sources b_i whose transforms equal e_i on K. Put f_i(a) = phi_y(b_i moved by a), on N_y. By step 1, the sum of the J's of the f_i has a finite integral over Y. So by step 3:

- the set Y_1 of y where some sup|f_i| > 1 has finite nubar-measure
- outside Y_1, the sum of the ||f_i||_2^2 has a finite integral.

In particular f_i is in L^2 for almost every y. So the transform of phi_y on spin-2 tensors is a function G^y(p) in L^2 on K and D_y, not just a distribution. Let Z be the set of pairs (y, p) with p in D_y and in P. Give it the measure zeta = nubar times Lebesgue measure on D_y. Since K meets D_y in a set of bounded area,

zeta{(y, p) in Z : p in K, |G^y(p)| > s} is finite for every s > 0, and tends to 0 as s -> infinity. Call this set W_s(K).

*Larger sets.* This needed K to be small, so that the e_i form a basis. Any compact subset of P is covered by finitely many small ones. Changing the basis changes |G^y(p)| by a bounded factor. So W_s is also finite, and tends to 0, for every compact subset of P. Step 7 uses it for the set OK.

**Step 5: how things move.** A Lorentz transformation U maps D_y to D_{Uy}. Let g = g(U, y) be the factor by which it stretches Lebesgue measure. The matching factor on N is 1/g. Since nu is unchanged,

- the integral of F(Uz) g(U, y)^2 dzeta(z) equals the integral of F dzeta
- G^{Uy}(Up) = (1/g) U.G^y(p), where U. is the action on spin-2 components.

So a stretch weakens the field but makes room for more jumps.

**Step 6: a boost for each momentum.** For p in K choose a transformation S_p, continuous in p, that takes the direction p0 to p. This is possible because K is small. There is no continuous choice over all of P, so B_p below is defined for p in K only. Fix h in H, and let a_eta be a boost in H. Then B_p = S_p h a_eta h^{-1} S_p^{-1} fixes p. We need the map z = (y, p) -> u B_p z, with u in a small compact neighbourhood O of the identity. The extra u avoids a set of measure zero, because G^y(p) is only defined almost everywhere.

*Claim.* Let z = (y, p) range over the pairs with p in K. The integral over u in O of the integral of 1_W(u B_p z) g(u B_p, y)^2 dzeta(z) is at most |O| zeta(W), for any measurable W. *Proof.* Put U = u B_p for fixed z. Haar measure doesn't change under right multiplication. Swap the integrals and use step 5 with z' = Uz, p' = Up. This gives the integral over z' in W of the size of the set of U with q = U^{-1}p' in K and u = U B_q^{-1} in O. The map u -> u B_q, with q = u^{-1} p' in K, keeps each coset {u : u q = p'} and multiplies it on the right by an element of the group fixing q. So it preserves Haar measure. The set is therefore as big as the set of u in O with u^{-1} p' in K, which is at most |O|. ∎

**Step 7: the squeeze.** Let v_z be the spin-2 components G^y(p), carried back to p0 by S_p. Let w_z be the unit multivector that describes the plane S_p^{-1} D_y, which contains p0. Then g(u B_p, y) is between fixed multiples of |h a_eta h^{-1} w_z|. The weights of a boost on multivectors are 1, 0 and -1.

Let A be the set of z with p in K where the positive-weight part of v_z is larger than e. Split it by w_z. The claim is used only as an upper bound, with both sides divided by |O|.

- *If the weight-1 part of w_z is larger than t.* Then g is between c t exp(eta) and C exp(eta). The field after the move has size at least c exp(eta) e / g >= c' e. So u B_p z lies in W_{c'e}(OK), which has finite measure. By the claim, c^2 t^2 exp(2 eta) zeta(A) <= zeta(W_{c'e}(OK)). Let eta -> infinity: zeta(A) = 0.
- *If that part is zero but the weight-0 part is larger than t.* Then g is between c t and C. The field grows at least like exp(eta) e. So c^2 t^2 zeta(A) <= zeta(W_{c' exp(eta) e}(OK)) -> 0.
- *If w_z has only weight -1.* This happens only when D_y contains, besides p, exactly one null direction orthogonal to p, and that direction is the one this boost shrinks.

So for almost every z, and every h in a countable dense subset of H, either v_z has no positive-weight part for h a_eta h^{-1}, or h is one of the excluded ones. For a given z, the excluded h all send m to one fixed null line. They form a closed set with no interior, so the remaining h are still dense. By continuity, v_z has no positive-weight part for any boost in H. As in Theorem 1, v_z = 0.

So G^y = 0 almost everywhere on P, phi_x(b) = 0 for every spacelike spin-2 source, and Gamma(b) = 0. ∎

The proof works for any finite set of components with non-zero weights at least 1, so it also covers conserved currents.

**Corollary 3a (no memory).** Suppose the decoherence is local: Gamma(b) is the space-time integral of gamma(b and finitely many of its derivatives at x), where gamma is continuous and exp(-s gamma) is positive definite for every s > 0. Suppose it is Lorentz invariant. Then Gamma(b) = 0 for every spacelike spin-2 source.

*Proof.* By the Lévy-Khintchine formula, gamma is a quadratic form plus an integral of 1 - cos(m . jet) over a measure in m. So Gamma is a quadratic form plus sprinkled noise whose jumps are concentrated at points. That decomposition is unique, so each piece is invariant. L_x is the point where the jump's linearised curvature sits. (If that curvature is zero, the jump is a change of coordinates and does nothing.) Use Theorem 2 with k = 2 for the first piece and Theorem 3 for the second. ∎

**Corollary 3b (jumps that start at a point).** In Theorem 3, suppose the linearised curvature of each jump is confined to a bounded region, or to the future light cone of a point. Then the linearised Weyl curvature of each jump is zero. So Gamma(b) = 0 for *every* traceless source of compact support, whatever its momenta.

*Proof.* If the curvature is confined like this, the Fourier transform of the jump's Weyl curvature is entire, or is the boundary value of a function analytic in a tube. On P it is built from the spin-2 part of the jump alone, so by Theorem 3 it vanishes on the open set P. So it vanishes everywhere. A linearised metric on flat space with zero Weyl curvature is a change of coordinates plus a multiple of eta (a standard fact, used here without opening a source). So phi_x sees only the trace of b. ∎

This also removes any gravitational-wave noise made of such jumps. It is a statement about jumps with a beginning, not about waves from the infinite past.

## 4. Theorem 4: from no decoherence to no force

**Theorem 4.** Suppose the total coherence obeys section 0, and Gamma(b) = 0 for every spacelike spin-2 source, for example by Theorem 2 or 3. Then for such b, the sources T and T + b give *the same probability law* for every record the metric keeps.

If also the metric is a random field plus a linear, translation-invariant, causal, tempered response G(a, T), then the response to every traceless conserved source of compact support is zero.

*Proof.* Let P+ and P- be the laws of the record in the two branches. As in wave 1, positivity gives exp(-Gamma) <= the integral of sqrt(P+ P-). If Gamma = 0, the integral is 1, so P+ = P-. For the second part, adding b shifts the random number h(a) by G(a, b). A shift that leaves a probability law unchanged is zero. So G(a, b) = 0 for spacelike spin-2 sources b. The causality argument of wave 1's Corollary A1(i) then extends this to every traceless conserved b of compact support. ∎

Unlike wave 1, this needs no assumption that the metric noise is finite.

## 5. A test case that isn't sprinkled

Take the integer lattice in four dimensions, and give it a random boost, rotation and shift. The group of integer Lorentz transformations has finite covolume (a theorem of Borel and Harish-Chandra), so this is a genuine invariant *probability* law. One random pattern fills all of space-time.

**Proposition 5.** No tensor field that is fixed entirely by such a lattice, in a way that respects its symmetries, has a spin-2 part at spacelike momentum. (If each site also carries its own random mark, the integer symmetries no longer fix the field, and the proof doesn't apply.)

*Proof.* The field's transform sits on the lattice momenta q, with a tensor v_q at each. The integer transformations that fix a spacelike q must fix v_q. Those that don't reverse time form a lattice in the group SO_0(2,1) fixing q, by the same theorem. So the orbit of v_q under SO_0(2,1) carries an invariant probability measure. By Theorem 1 the spin-2 part of v_q is zero. ∎

## 6. What is not proved

Theorems 2 and 3 leave a gap. A field could escape if **both** of these hold:

- for some source, decoherence grows no faster than linearly in the source's strength. Then the noise has no finite average size.
- the noise isn't sprinkled in the sense of section 3. It is correlated over all of space-time without being a gas of localised or straight objects, or it is a gas of objects that change along their own line, sheet or wall.

**We don't conjecture that the gap is empty.** There is a warning in pure mathematics. A bounded entire function is constant, so one would guess that no random entire function can look the same everywhere. With finite averages, that is right. But Weiss built such random functions, with infinitely heavy tails. See [Buhovsky, Glücksam, Logunov and Sodin, 1703.08101](https://arxiv.org/abs/1703.08101), who also show that the tails must be heavy. Those constructions use translations only, and cut space into large blocks. The Lorentz group resists that, because most of the volume of a large ball of boosts lies near its edge. We don't know which way it goes.

**A bound that any escape must obey.** We tried to push the slab argument of Lemma 2 below k = 1. Counting terms suggests that it works for power-law noise down to k = 2/3. That isn't a proof, because the sums over slabs no longer converge as integrals.
