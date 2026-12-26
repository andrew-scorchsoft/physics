# Building a blurry network: proofs

**Read this first.** A [referee](../referee/REFEREE-BUILD.md) checked sections 1, 2, 5 and 6. The sum of 3/2 is for the smooth reading, not the rounded counts (2.8). In Theorem 5, K grows under the opposite boost to the one written. Theorem 4's 0.246 isn't a real limit. [REPORT.md](REPORT.md) has the corrected version.

Written on 26 December 2026 by the builder agent. **Nobody else has checked these proofs.** Numbers come from `rung1_field.py`, `rung2_sharp.py`, `rung3_states.py` and `rung3_statistics.py`, with their output in the `.out` files.

**Notation.** As in [../../pick-two/quantum/PROOF.md](../../pick-two/quantum/PROOF.md), called "Q" here. An observer u is a forward unit vector. Rapidity is r or h. n(x) is the null rotation of size x about a fixed light ray, and b(t) is the boost of rapidity t along it, so b(t) n(x) b(-t) = n(e^t x). In 3+1, x is a complex number, and turns about the ray change its phase.

## 1. Two limits on what blur can do

**Theorem 1 (PROVED): the escape with E_i + E_j <= 1 is a coin toss.** Let E_1, E_2, E_3 be yes/no questions, sharp or not. Suppose E_i + E_j <= 1 for each pair, and a state W has W(E_i) >= 1/2 for each, as symmetry requires (Q, section 1). Let Omega be the vector for W. Then E_i Omega = Omega/2, so W(A E_i) = W(A)/2 for every observable A.

*Proof.* Put R_ij = 1 - E_i - E_j >= 0. Adding the three pairs gives W(sum of R) = 3 - 2 sum W(E_i) <= 0. So each W(R_ij) = 0, and as R_ij >= 0, R_ij Omega = 0. So E_1 + E_2, E_2 + E_3 and E_1 + E_3 each act on Omega as 1. Solving gives E_i Omega = Omega/2. ∎

The answer is linked to nothing else that can be measured. If the E_i are local observables of a field and Omega is its vacuum, then E_i = 1/2 exactly, because no local operator other than 0 gives 0 on the vacuum (Reeh-Schlieder, KNOWN). **So a useful blurry network must let two observers both be right: E_i + E_j <= 1 has to fail.**

**Theorem 2 (PROVED, under the stated domain conditions): a blurry link can't be a 4-vector.** Suppose the link's duration for u is T_u = u.X, where the four components X needn't commute. Suppose T_v >= 0 is self-adjoint for every v in the closed forward cone. Suppose they share a form core D, are linear in v on D, and T_n + T_n' (light rays n, n') is the form sum. Let the Lorentz group act by unitaries with U T_v U^-1 = T_(Lv), and let Omega be invariant. Then T_u Omega = 0 for all u.

*Proof.* Let n be a light ray, o an observer and v_k = n + o/k. On D the forms T_(v_k) = T_n + T_o/k decrease to T_n, so T_(v_k) -> T_n in the strong resolvent sense (monotone convergence of forms, KNOWN). Let q_k be the Minkowski length of v_k, so q_k -> 0. T_(v_k) is q_k times the duration for a unit observer, so invariance gives <1/(1 + T_(v_k))> = <1/(1 + q_k T_o)> -> 1. So <1/(1 + T_n)> = 1 and T_n Omega = 0. Any u is a positive combination of two rays. ∎

This needs no finite mean, unlike the mean-link version in Q, and it holds in 1+1 too. **So in any invariant state, "duration" can't obey t_u = u.x, even as operators.** A model must give up the idea that a link is a vector.

## 2. Rung 1: an exact example

Take a free massless scalar field in 3+1, in its vacuum. Observer u smears it with a Gaussian of width s in time and space *in u's own frame*, all centred on one event. On shell the smearing is exp(-s^2 (u.p)^2).

**(a) Whole numbers (PROVED, checked two ways).** Let Q be the smeared field and P its smeared time derivative, with [Q,P] = ik. Then N_u = (P^2 a + Q^2/a)/(2k) - 1/2, with a chosen to balance the two, is an oscillator's number operator. Its values are exactly 0, 1, 2, ... In the vacuum its chances are thermal, with mean

  1/sqrt(pi) - 1/2 = 0.0642,

because sqrt(<Q^2><P^2>)/k = 1/sqrt(pi), whatever s is. Every observer's own N_u has these same statistics.

**(b) "No longer for you than for me?" (PROVED).** Use |phi_u| or its rounding as u's reading. The overlap of two observers' readings is

  C(r) = 2 arctan(tanh(r/2)) / sinh r.

*Proof.* Integrating over p leaves the average over directions of 2/((u.n)^2 + (v.n)^2). In the frame midway between them this is the integral of 1/(c^2 + s^2 x^2) over 0 < x < 1, with c, s = cosh, sinh of r/2. ∎

All these readings commute: each smearing is unchanged by x -> -x, and the field's commutator is odd. So the three questions are sharp and have ordinary joint chances:

| Speed | Each | 1 and 2 both true | None, one, two, three true |
| --- | --- | --- | --- |
| 0.81c | 1/2 | 0.292 | 0.203, 0.268, 0.355, 0.174 |
| 0.9c | 1/2 | 0.311 | 0.224, 0.260, 0.308, 0.208 |
| 0.9999c | 1/2 | 0.333 | 0.250, 0.250, 0.250, 0.250 |

(Monte Carlo and quadrature agree to 0.001.) The sum is exactly 3/2 because **exclusiveness fails**. For one shared vector link the chance in column 3 would be 0. For the N_u, where different observers' readings needn't commute, each chance is still at least 1/2 by the half turn, and Theorem 1 says E_i + E_j <= 1 must fail.

**The dull explanation.** An ordinary random field with overlap C(r) gives the same table, so (b) isn't quantum at all. The three observers read three different things. Nothing here is "the same link", and calling N_u a number of links is a label we've added.

## 3. Rung 2: how sharp?

**(a) A clock.** Observer u adds up N_u at ticks tau apart. For the massless field with s = 1, by Wick's theorem and separately by a two-particle momentum integral (they agree to all digits shown):

| Sum | Relative spread | Status |
| --- | --- | --- |
| Ticks far apart (tau >= 10) | 4.10/sqrt(n). The formula sqrt((m+1)/m) with m = 0.0642 gives 4.07 for independent ticks | NUMERICAL |
| Ticks tau = 0.5, sharp ends | 14.2/n (0.0221 at n = 640) | NUMERICAL, n up to 2,560 |
| Ticks tau = 0.5, smooth window of length L | 7.2/L^2 (4.4e-4 at L = 128) | NUMERICAL, L up to 128 |

Quicker than square root because the vacuum has only positive energies, so a slow average sees almost nothing. Separate ticks spoil this: they let in energies near 2 pi/tau. That leaves a square-root term, too small to see at tau = 0.5 but in charge by tau = 2.

**(b) A region (PROVED, KNOWN physics).** Weight a local scalar density 1 + g O(x) by a smooth function of size L. If O has scaling dimension d, its variance is L^8 times the integral of |f(Lp)|^2 over an invariant measure on forward momenta, which scales as L^(-2d). So the relative spread is L^(-d). The free field has d = 1, the smallest allowed in 4D (KNOWN). With a mass gap it falls faster than any power. A sprinkling gives V^(-1/2) = L^-2. So blurry volumes are worse than a sprinkling for d = 1, equal for d = 2 and better above that. Its white noise isn't available to a positive-energy vacuum.

**What this doesn't do.** Flat spacetime was put in by hand to define the smearing. The readings check distances. They don't create them.

## 4. Rung 3: exact finiteness

**Theorem 3 (PROVED).** Suppose a region O1 lies in O2 with room to spare, so that small Poincare moves of O1 stay inside O2. Suppose moves act by automorphisms and O2's observables form a finite-dimensional space. Then every observable of O1 is unchanged by every Lorentz transformation and translation, in 2+1 or more.

*Proof.* Take A in O1 and let W_r be the span of the moved copies of A for moves of size under r. Its dimension is a whole number that falls as r falls, so W_r = W for all small r. A small move g then takes W into W. Small moves generate the group, so the whole group acts on W, keeping the operator norm. That's a homomorphism to a compact matrix group, which can be taken unitary. The proof of Q's Theorem 4 makes null rotations, and so all Lorentz moves, act as 1. A translation by (L - 1)y is a commutator of L and the translation y, so it acts as 1 too, and these generate all translations. ∎

So a region that moves under boosts doesn't help. Continuity isn't needed. The exact clash is well known in spirit: Goheer, Kleban and Susskind (hep-th/0212209, section 3) use a null rotation shrinking under a boost to show that de Sitter and Rindler symmetry rule out a discrete spectrum. The escapes are symmetry that isn't exact, isn't an automorphism, or regions that aren't definite. Raasakka (1705.06711) takes the second: finite local algebras, with the Lorentz group acting on a qubit's thermal states by non-unitary maps.

**A symmetric finite example (PROVED, KNOWN pieces).** SL(2, Z[i]) is an infinite discrete group of Lorentz transformations. Reduced modulo a prime it acts on finite spaces, exactly and not trivially, and the evenly mixed state is invariant. But its slowest pure boost has trace 3, or 0.958c, and it can't record directions: a finite count unchanged by a boost sits on that boost's two fixed rays, and two boosts in the reducing kernel share none.

## 5. Rung 3: near symmetry

**Theorem 4 (PROVED): if boosts nearly work on every state, they do nearly nothing.** Let V(g) be unitaries on a finite-dimensional space, continuous in g, with |V(g)V(g') - V(gg')| <= e in operator norm for products used below. If e < 0.246, then every null rotation n(x) in range has |V(n(x)) - 1| <= s1(e), where s1 is about 3e for small e (0.030 at e = 0.01, 0.307 at e = 0.1). The only boost needed is rapidity ln 2, or 0.6c.

*Proof.* Let f(x) = |V(n(x)) - 1|. Since n(2x) = b n(x) b^-1 with b = b(ln 2), V(n(2x)) is within 2e of V(b)V(n(x))V(b)^-1, so f(2x) <= f(x) + 2e. Also V(n(x))^2 is within e of V(n(2x)). So |V(n(x))^2 - 1| <= f(x) + 3e. For a unitary at distance s <= sqrt 2 from 1, its square is at distance s sqrt(4 - s^2). So s sqrt(4 - s^2) - s <= 3e whenever f(x) = s <= sqrt 2. The left side rises from 0 to 0.7380 at s = 1.0756. If 3e is smaller, f can't take values just above s1(e). But f is continuous and f(0) = |V(1) - 1| <= e < s1. So f(x) <= s1 throughout. ∎

The number of states doesn't appear, so **no finite number is enough**. Any Lorentz transformation is a product of four null rotations, so all are within 4 s1 + 3e of 1 if the factors are in range. Phases don't help: apply the theorem to the action on operators, with 2e for e. In infinite dimensions the continuity assumed here fails, which is how fields escape. Closely related and KNOWN: near-representations of the group of null rotations and boosts are near true ones (Kazhdan's theorem for amenable groups, as quoted in arXiv:1010.0565, Theorem 1.1), and Shtern's work on finite-dimensional quasirepresentations of connected Lie groups (abstract read only). We may just have a short, explicit local case.

**Theorem 5 (PROVED): if boosts must work only on the link's own states, the cost is still exp(2h).** On a space of dimension D, let the null rotations about one ray act exactly, V(n(x)) = exp(i x.K). Let psi be the link's state as seen after a boost of rapidity h, and let all but a share eta of psi have |K| >= Lam. Let B_a be unitaries for a = r exp(i theta), 1 <= r <= 2 (boosts up to 0.6c, with turns), with

  B_a V(n(x)) psi = V(n(ax)) B_a psi to rms error e, over |x| <= 1.

Then for Lam >= 8.3, in 3+1,

  **D >= 0.0168 Lam^2 (1 - e^2/2 - sqrt(eta))^2.**

In 2+1, for Lam >= 2.5, D >= 0.0597 Lam (1 - e^2/2 - sqrt(eta))^2.

*Proof (3+1).* Use the eigenbasis of K, with eigenvalues k_j. Average over x with weight m, a product of two triangles of half-width w = 1/sqrt 2, which lies in |x| <= 1. Its transform is q(s) = sinc^2(s1 w/2) sinc^2(s2 w/2) >= 0. The error bound says that the average over a and x of Re<V(n(ax)) phi, B_a V(n(x)) psi> is at least 1 - e^2/2, with phi = B_a psi. The part of psi with |K| < Lam adds at most sqrt(eta). The rest is at most the sum over j, k of |phi_j||B_jk||psi_k| q(k_k - a* k_j). By Cauchy-Schwarz, and since rows of B have length 1, that's at most the square root of sum_k |psi_k|^2 sum_j q^2. So

  (1 - e^2/2 - sqrt(eta))^2 <= max over |k| >= Lam of sum_j avg_a q(k - a* k_j)^2.

If |k_j| >= Lam/4, changing variable from a to s = a* k_j gives at most (32 pi^2/9)/(3 pi |k_j|^2) <= 59.6/Lam^2. If |k_j| < Lam/4 then |k - a* k_j| >= Lam/2 and q^2 <= (8/Lam)^4, which is smaller once Lam >= 8.3. There are D values of j. ∎ The 2+1 case is the same with one triangle on [-1, 1] and the constant 16 pi/3.

**Why Lam is k0 exp(h).** Boosting along the ray multiplies K by exp(h). If the link at rest can't notice a null rotation smaller than about 1/k0, then Lam = k0 exp(h). So

  **states needed >= constant x (k0 e^h)^2.**

Blur makes k0 smaller, so it divides the cost by the blur squared. **It doesn't change exp(2h).** The bound survives any rms error e with e^2/2 + sqrt(eta) < 1, so large errors don't help either. For a link state 1/(u.n) on the sphere of directions, the share above k0 is exactly k0^2 (K_1(k0)^2 - K_0(k0)^2), by the Bessel transform of 1/(1 + r^2). That gives D >= 3.1e-4 e^(2h) at e = 0.1.

**An upper value (NUMERICAL, with a sketch of why it suffices).** Keep only spins up to L, so D = (L + 1)^2. The share of a boosted link that's lost settles to a function of L e^-h (s is the label in the complementary series; the more s nears 1, the blurrier the link):

| Blur s | Overlap at h = 1 | D/e^(2h) losing 10% | Losing 1% |
| --- | --- | --- | --- |
| 0 | 0.851 | 0.438 | 1.55 |
| 0.5 | 0.887 | 0.334 | 1.33 |
| 0.9 | 0.970 | 0.063 | 0.594 |
| 0.98 | 0.994 | 0.0006 | 0.163 |

(Values at h = 6. For s = 0 the exact large-h values are 0.435 and 1.552.) Cutting a boost down to these spins and taking the nearest unitary acts correctly on every state that's nearly inside, before and after. Only the constant falls with blur.

**What Theorem 5 leaves open.** It assumes the null rotations about one ray act exactly, or as closely as a true group. We haven't ruled out a cheaper scheme where they too are only near.

## 6. If only the statistics must be right, it's cheap

**Theorem 6 (PROVED, by a KNOWN method).** Let K(r) be the overlap of the link states of two observers at relative rapidity r, here r/sinh r. For any e < 1, dl < 1 and h there are unit vectors in D real dimensions, one for each observer up to rapidity h, whose overlaps equal K(r) to within 2e/(1 - e) + 1.2 dl, with

  **D = ln(2 N^2) / (e^2/4 - e^3/6), N <= 3 exp(2h + dl)/dl^3.**

*Proof.* Choose N observers so that everyone is within dl of one of them. The volume of a ball in rapidity space, at most (pi/2) e^(2r), gives N. Give each observer the vector of their nearest chosen one. As K >= 1 - r^2/6, vectors dl apart differ by at most dl/sqrt 3, so this costs at most 2 dl/sqrt 3. Map the N vectors by a random Gaussian matrix to D dimensions. Overlaps come from lengths of sums and differences, each off by a factor over 1 +- e with chance at most 2 exp(-D(e^2/4 - e^3/6)) (the Johnson-Lindenstrauss estimate). There are N^2 such lengths. So overlaps are right to e, and to 2e/(1 - e) after rescaling to unit length. ∎

So **D grows like 16 h/e^2, not exp(2h).** With e = 0.04 and dl = 0.0144, which guarantees every overlap to 0.1:

| h | Statistics only | Boosts as operations (rms error 0.1): proved least | Kept spins, 10% lost |
| --- | --- | --- | --- |
| 10 | 1.8e5 | 1.5e5 | 2e8 |
| 20 | 2.8e5 | 7e13 | 1e17 |

**As a model.** The link has D states, evenly mixed. Observer u asks "is it in state u?" If u finds yes, v then does with chance K(r)^2, to within twice the overlap error, whatever the frame. So all pairs of observers up to rapidity h agree with relativity, with finitely many states.

**The dull explanation.** D dimensions hold exponentially many nearly perpendicular vectors, and an error e hides every overlap smaller than e. Chao, Reichardt, Sutherland and Vidick (arXiv:1701.01062) use this for "overlapping qubits". Cao and co-authors (arXiv:2304.02673) use maps of this kind to "spoof" de Sitter space with fewer degrees of freedom. We only add the count for boosts and the contrast with Theorem 5.

**What fails (NUMERICAL).** No boost operation goes with it. Random squeezing to D = 100, for h = 2, 3 and 4:

| h | rms overlap error | Best overlap any unitary 0.6c boost can reach |
| --- | --- | --- |
| 2 | 0.077 | 0.969 |
| 3 | 0.097 | 0.822 |
| 4 | 0.100 | 0.531 |

The statistics hold steady while the boost dies. Keeping the best D directions instead of random ones gives 0.856 at h = 3, so the choice isn't to blame. The failure would show only in superpositions of many observers' states, or after long strings of readings, since the error grows with each reading.
