# Proofs

Units have c = hbar = 1. The signature is (-,+,+,+) and p^2 = k^2 - w^2, so p^2 > 0 means spacelike.

## 0. Setting

Work to linear order around flat empty space.

- **Sources.** A source is a real, conserved, symmetric tensor T^{mu nu}(x), smooth and rapidly decreasing. We test the theory on pairs of source histories T+ and T-, the two branches of a superposition. Write Tbar for their average and Delta for their difference.
- **Metric.** The metric disturbance h is a classical random field, known up to coordinate changes. So only smeared values h(a) = integral of h_{mu nu} a^{mu nu} count, with a conserved.
- **Response.** The mean of h(a) shifts by G(a, b) when the source shifts by b.
- **Field noise.** M(a, a) is the variance of h(a).
- **Decoherence.** The coherence between the two branches is multiplied by a factor of size exp(-Gamma), with Gamma = (1/2) D(Delta, Delta).

This is the general Gaussian classical-quantum theory. Memory is allowed: G, M and D can be any kernels in space and time. In the scalar analogue, replace T^{mu nu} by a scalar source J.

**Classical** means this. For every set E of metric histories, the weight that the theory gives to (T, T') and E is positive definite as a kernel in (T, T'). That is complete positivity with h as a classical record.

## 1. The trade-off (known, derived here with its constant)

**Lemma 1.** If M(a, a) is finite, then G(a, b)^2 <= 4 M(a, a) D(b, b) for all conserved a, b.

*Proof.* Take T± = ±b/2. For any event E about the number x = h(a), positivity of the two-by-two weight gives |Q(E)| <= sqrt(P+(E) P-(E)), where P± are the probabilities in the two branches and Q is the coherence. Add up over a fine partition: the total coherence obeys exp(-Gamma) <= BC, where BC = integral of sqrt(p+ p-) dx. For two Gaussians with variance M(a, a) whose means differ by G(a, b), BC = exp(-G(a, b)^2 / (8 M(a, a))). Since Gamma = (1/2) D(b, b), the claim follows. ∎

**It doesn't need Gaussian noise.** Let V± be the variances of x and s the shift between its means. Writing p+ - p- as a product of the difference and the sum of square roots, Cauchy-Schwarz about the midpoint of the means gives

s^2 <= 4 (1 - BC) (V+ + V- + s^2/2).

Also Gamma >= 1 - BC. Scale the source by e and let e go to 0. If Gamma = (e^2/2) D(b, b) + o(e^2), s = e G(a, b) + o(e) and V± tends to M(a, a), then G(a, b)^2 <= 4 M(a, a) D(b, b) again. So everything below holds for the *weak-source response* of any classical theory with those limits.

## 2. The key lemma

**Lemma 2.** Let H be the identity component of SO(2,1), acting on a finite-dimensional real space V. Let K be a symmetric form on V with K >= 0 that H leaves unchanged. Then K vanishes on every irreducible part of V that isn't trivial.

*Proof.* The kernel N of K is a subspace that H preserves, and H acts on V/N by isometries of a positive definite form. A boost acts on V as exp(eta B), where B can be diagonalised with real eigenvalues (weights). On V/N the eigenvalues of exp(eta B) must have size 1 for all eta, so every eigenvector of B with non-zero weight lies in N. Each non-trivial irreducible part W has such a vector: if all its weights were zero, every boost would act trivially, and boosts generate H. So N meets W, and since W is irreducible, N contains W. By Cauchy-Schwarz for K >= 0, vectors in N also have no cross terms with anything else. ∎

**Applied to gravity.** Fix a spacelike p = (0; 0, 0, Q). A conserved source obeys p_mu T^{mu nu} = 0, so its components are a symmetric tensor over the directions (t, x, y). Under H, that is a trivial part (the trace) plus one irreducible five-dimensional part (the traceless, or spin-2, part). So an invariant K >= 0 sees only the trace.

*Concrete version.* The invariant forms are c2 K2 + c0 K0, with K0 = |tr T|^2 and K2 = T*_{ab} T^{ab} - |tr T|^2/3. A source with only a momentum density T_{0x} gives -2 c2. A source with only a shear stress T_{xy} gives +2 c2. Both must be >= 0, so c2 = 0.

**Applied to electromagnetism.** A conserved current is a vector over (t, x, y), which is irreducible and non-trivial. So K = 0 altogether.

**Contrast.** For timelike p the group is SO(3), which has no boosts, and K2 is positive. Ordinary gravitational wave noise is fine.

## 3. Theorem A: classical spin-2 forces can't be Lorentz invariant

**Theorem A.** Suppose

1. Lemma 1's inequality holds, and D is a continuous quadratic form;
2. D is unchanged by translations and by rotations and boosts;
3. the field variance is finite: either M(a, a) is finite and doesn't change in time, or the theory starts on an initial surface t = t0 and M(a_s, a_s) grows at most like a power of s when a is moved later by s;
4. the response is unchanged by translations.

Then G(a, b) = 0 for every conserved, traceless source b made of spacelike momenta only, and every a.

*Proof.*

**Step 1: D as a measure.** On the open region U = {p^2 > 0}, the projector Pi onto conserved tensors is smooth. So S -> D(Pi S, Pi S) is a positive, translation-invariant, continuous form on test tensors with momentum support in a compact part of U. By the Bochner-Schwartz theorem it equals the integral of S-hat* dmu S-hat, with mu a positive matrix-valued measure on U.

**Step 2: symmetry.** mu is Lorentz covariant, so it equals its own average over a small smooth patch of the Lorentz group. The group moves points freely along each surface p^2 = Q^2, so this average has the form dnu(Q^2) times the invariant measure on the surface times a smooth matrix density K(p). For nu-almost every Q^2 that density is >= 0 and covariant, so at p = (0; 0, 0, Q) it is unchanged by H.

**Step 3.** Lemma 2 says K has no traceless part. So D(b, b) = 0 for the sources b in the theorem.

**Step 4, no start time.** Lemma 1 gives G(a, b)^2 <= 4 M(a, a) x 0 = 0.

**Step 5, with a start time.** D is only defined on sources after t0, but translations extend it to all sources of compact support, and then to all rapidly decreasing ones by continuity, so steps 1 to 3 hold. Take b with b-hat smooth and compactly supported in U, and a of compact support. Write b as two derivatives of a superpotential:

b^{mu nu} = d_alpha d_beta U^{mu alpha nu beta}, where U-hat is minus (b^{mu nu} p^alpha p^beta + b^{alpha beta} p^mu p^nu - b^{mu beta} p^nu p^alpha - b^{alpha nu} p^mu p^beta) / p^4.

This is smooth because p^2 isn't zero on the support. Move a and b later by s, and cut off U smoothly before t0. The cut source b_s is still conserved. It differs from the moved b by an amount that falls faster than any power of s, so D(b_s, b_s) does too, because D(b, b) = 0 and D(b, .) = 0. Then G(a_s, b_s)^2 <= 4 M(a_s, a_s) D(b_s, b_s) -> 0, while G(a_s, b_s) -> G(a, b). General a follow by continuity. ∎

**What isn't assumed.** The noise M needn't be Lorentz invariant, or Gaussian (section 1). The kernels can have any memory. Nothing is assumed about heating.

**Corollary A1 (the whole linear theory is scalar).** Suppose the response is also causal and Lorentz invariant:

G(a, b) = integral of F2(p) [a*_{mu nu} b^{mu nu} - (1/3)(tr a)* tr b] + F0(p) (tr a)* tr b,

with F2 and F0 tempered and Lorentz invariant, and vanishing outside the forward light cone in x-space. Then F2 = 0 everywhere.

*Proof.* Theorem A gives F2 = 0 on the open set p^2 > 0. F2 is the boundary value of a function analytic in the forward tube, because its x-space kernel lives in the forward cone. An analytic function in a connected tube whose boundary value vanishes on an open set is zero. ∎

So h_{mu nu} is F0 * T times eta_{mu nu}, up to a coordinate change. Three things follow at linear order:

- **Light isn't bent.** The metric is conformally flat, and Maxwell's T is traceless.
- **There is no frame dragging.** Mass currents T_{0i} don't source anything.
- **There are no tensor gravitational waves.**

Newton's attraction between slow masses can survive, carried by F0.

**Corollary A2 (forces from currents).** Replace T by a conserved current J and h by a potential A. Under the same assumptions G(a, b) = 0 for every b made of spacelike momenta. A static charge has only spacelike momenta (w = 0), so there is no Coulomb force at all. The same holds for each colour of a gauge field at linear order.

**Corollary A3 (why quantum fields escape).** For a quantum mediator, the positivity condition involves only the dissipative part of G. In the vacuum that is zero at spacelike p, so no noise is needed there. The classical condition involves all of G.

## 4. The scalar analogue

Now J is a scalar, for example the trace of T, and F(z) is the response as a function of z = p^2. A causal invariant response is analytic except on the timelike axis z <= 0. Lemma 1 reads 4 M D >= |F|^2, so the total noise N = M + D acting on matter obeys N >= |F|.

A particle of mass m at rest that absorbs energy w absorbs p^2 = 2 m w and k = sqrt(w^2 + 2 m w). To lowest order, with a constant vertex g, it heats at the rate

P = (g^2 / (8 pi^2 m)) x integral from 0 to infinity of k w N(2 m w) dw.

**Proposition B1.** If |F| >= c/Q^2 for all large Q^2, then P is infinite. *Proof.* The integrand is at least of order w^2 x (1/w). ∎

**Proposition B2 (the registry claim is false).** There are Lorentz-invariant, causal, positive kernels with 4MD = |F|^2, a 1/r force and finite P. *Proof.* Two examples.

*Example A, exact long-range 1/r.* Let f(z) = [(1 + sqrt(1 + z/mu^2))/2]^(-n) and

F = f/z, D = d0 |f|, source noise S = 1/(4 d0 |f|), M = |F|^2 S.

f is analytic off z <= -mu^2, f(0) = 1, and f falls like Q^(-n). D and S are positive, continuous and at most polynomially large, so they're honest noise kernels. At spacelike momentum N = f (d0 + 1/(4 d0 z^2)), so the integrand of P falls like w^(2 - n/2) at large w and grows only like w^(-1/2) as w -> 0, which is integrable. For n > 6, P is finite. The force is exactly 1/r up to corrections of order exp(-mu r), since f is analytic near z = 0. If the vertex grows like a power of Q, choose a larger n. Here M isn't integrable at the light cone, so the field has to start at some time and its fluctuations then grow (see B3).

*Example B, stationary.* Let 0 < b << a < c_1 < ... < c_8 and

F = sqrt(1 + z/a) / sqrt(z (z + b)) x product over j of (1 + z/c_j)^(-1/2), M = D = |F|/2.

Every factor is analytic off z <= 0. |F| has only inverse-square-root singularities, so M and D are locally integrable. F falls like Q^(-9), so P is finite. For b << Q^2 << a, F is close to 1/z. ∎

**Proposition B3 (a stationary classical field can't carry an exact 1/r tail).** If M and D are locally finite, then F can't behave like c/Q^2 as Q^2 -> 0 from the spacelike side. *Proof.* On a compact region K touching the light cone away from p = 0, the integral of |F| is at most 2 sqrt(M(K) D(K)), which is finite. But 1/|p^2| isn't integrable there: it diverges logarithmically. ∎ The same argument rules out any undamped free wave, F ~ 1/(p^2 + mu^2) near its mass shell.

**Proposition B4 (dark vacuum), at lowest order.** Matter in its vacuum absorbs p with rate density K = N - Im F for w > 0 (retarded side), times its spectral density rho(s) at s = -p^2.

(i) The rate per unit volume and time is infinite unless K = 0 wherever rho > 0. *Proof.* The integral over all k at fixed s is the infinite volume of a hyperboloid.

(ii) K = 0 forces Re F = 0 and N = |F| there. *Proof.* K >= |F| - |Im F| >= 0. ∎

(iii) If rho > 0 for all s > 0 (matter with massless quanta), then F is a finite sum of odd powers of Q, so there's no 1/Q^2 tail. *Proof.* Let H(z) = sqrt(z) F(z). F is real at spacelike z, so its two boundary values on the cut are complex conjugates. If they're purely imaginary, H has equal real values on both sides, and so is analytic across the cut. H is then analytic except at 0, and power-bounded, so it's a finite sum of integer powers of z. ∎

(iv) If all matter has mass at least m, Example B with every c_j < 4 m^2 has K = 0 above the pair threshold. *Proof.* For s above all branch points on the retarded side, each factor of type (1 + z/c)^(1/2) is -i times a positive number. The factor before the product contributes (-i)/((-i)(-i)) = i, and the eight others contribute (1/(-i))^8 = 1. So F = i|F|. ∎

## 5. Independent check

`scripts/verify.py` checks Lemma 2 exactly with computer algebra, again with finite boosts and no projectors, and checks the examples in section 4 numerically. The analytic steps in section 3 (measures, cut-offs, tubes) are checked by hand only.
