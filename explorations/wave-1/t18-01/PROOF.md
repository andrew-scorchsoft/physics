# Proofs for T18-01

Status: written by AI. A separate AI referee checked Theorems 1, 2, 3, 3b and 4 (see [REFEREE.md](REFEREE.md)) and proposed most of 2A to 2C. The bounded-energy step of Theorem 2A was added afterwards. It has a proof and a script behind it, but no second reader yet. No specialist has reviewed any of this. Units have hbar = 1.

## Set-up

A quantum system has state `rho` and Hermitian Heisenberg-picture operators `A_1, ..., A_n`. The label carries everything: which quantity, and at which time and place. For unbounded operators we assume the products below have finite expectations. Write

- `[A,B]' = -i[A,B]`. This is Hermitian, and is the partner of the Poisson bracket.
- `mu_i = <A_i>` and `C_ij = <{A_i,A_j}>/2 - mu_i mu_j`
- `T_ijk` = the central third moment (the average of the products of `A - mu` over all six orders)
- `Om_ij = <[A_i,A_j]'>`
- `K_ij,k = <{[A_i,A_j]', A_k}>/2`
- `L_ij,k = <[[A_i,A_j]', A_k]'>`

**These are all the three-point functions there are.** For distinct i, j, k the six orderings of `<A_i A_j A_k>` come in complex-conjugate pairs, so they hold 6 real numbers: one from T, three from K, and two from L (three double commutators minus one Jacobi identity). So "all orderings" and "T, K, L and lower orders" are the same data.

Classical quantities have no ordering. So "matching every ordering" means this: classical averages equal the symmetrised quantum averages, and averaged Poisson brackets equal the averages of `-i` times commutators. Every ordering can then be worked out from those numbers.

**Responses.** Add sources with `H -> H - sum_s f_s A_s`. To first and second order, each response of `<A_t>`, and each first-order response of `<{A_t,A_u}>/2`, is a signed sum of `Om`, `K` and `L`, with step functions that enforce cause before effect. For example `d<A_t>/df_s = -Om_ts` for t after s. In a classical system with the same coupling, the formula is the same with `[ , ]'` replaced by `{ , }`. That is the usual Kubo formula. A source may push on a quantity that is never read out: just add it to the list.

**Lemma 0 (known, 1308.4239 Section III).** `C` is positive semidefinite. If `n.C.n = 0`, then `V = sum n_i(A_i - mu_i)` satisfies `V rho = rho V = 0`.
*Proof.* `n.C.n = Tr(rho V^2) = ||V rho^(1/2)||^2`. ∎

## Theorem 1. Responses are moments in disguise. PROVED

Take a finite set of experiments (choices of source strengths and measurement settings), on any partially ordered set of times and places. Then for every eps > 0 there is one classical probability space with random variables `x_t(f)`, depending only on those sources in the causal past of t, that matches in every experiment

- all means and all **central** third moments exactly
- all covariances of different readings exactly, and all variances within eps^2.

The randomness is chosen independently of the settings. The extra variance also shifts raw third moments that repeat a reading: `E[x x y]` moves by `eps^2 E[y]`.

*Proof.* Let `A_t(f)` be the Heisenberg operator of reading t in experiment f. By causality it depends only on f restricted to the past of t; call this restriction the label. All the operators `A_label` act on **one** Hilbert space with **one** state. So their matrix `C` (for all pairs of labels, including pairs from different experiments) is positive semidefinite by Lemma 0, and `C + eps^2 I` is positive. Fix a symmetric array `T` on the labels, equal to the required third moment when the three labels belong to one experiment, and zero otherwise. Lemma 1 gives a probability with mean mu, covariance `C + eps^2 I` and third moments T. ∎

The third moments can be symmetrised in the Weyl way or in the Keldysh way that weak measurements produce. The proof only uses that they are real numbers fixed by the labels.

**Credit.** This is a short corollary of 1308.4239. That paper's Appendix C also proves something this theorem doesn't give: for separated observers who choose between settings, all *measurable* (commuting) correlations up to third order have an **exact** local model, even when C is singular.

**Lemma 1 (known, 1308.4239 Appendix A; this version is shorter and has finitely many atoms).** For any positive definite `C` and any real symmetric `T` there is a finitely supported probability with mean 0, covariance C and third moment T.
*Proof.* Write the cubic form `T(l,l,l)` as `sum_m c_m (u_m.l)^3`, a finite sum of cubes of linear forms (polarisation). Choose delta > 0 with `R = C - delta sum_m u_m u_m^T` positive definite. For each m take an independent `Y_m` with mean 0, variance delta and third moment c_m: value a with probability q/a, value -b with probability q/b and 0 otherwise, where `a - b = c_m/delta`, `a + b = s`, `q = delta/s`, and s is large. Then `E Y = 0`, `E Y^2 = q(a+b) = delta`, `E Y^3 = q(a^2-b^2) = c_m`. Write R as `sum_k v_k v_k^T` and take independent symmetric three-valued variables for each k. Add everything. Means, covariances and third central moments of independent variables add. ∎

## Theorem 2. Honest classical mechanics is enough. PROVED

Let `C` be positive definite. Then there is a phase space with canonical pairs `(q_i,p_i)`, constant random labels `W_i`, polynomial functions `X_i`, and a probability distribution of starting points, such that **every** average and bracket up to three points is reproduced exactly:

`E X_i = mu_i`, `E X_i X_j = <{A_i,A_j}>/2`, `E X_i X_j X_k` = the symmetrised product, `E{X_i,X_j} = Om_ij`, `E{X_i,X_j}X_k = K_ij,k`, `E{{X_i,X_j},X_k} = L_ij,k`.

So with sources entering as `H(t) = -sum f_i(t) X_i`, where the quantity pushed is the quantity read, all responses agree as well.

*Proof.* Let W have mean 0, covariance C and third moment T (Lemma 1). Let `G_ij,l = sum_k (K_ij,k - Om_ij mu_k) (C^-1)_kl` and `S_i,jk = (L_ij,k + L_ik,j)/3`. S is symmetric in j,k. Put, with repeated indices summed,

`X_i = mu_i + W_i + p_i + Om_ij q_j/2 + G_ij,l q_j W_l/2 + S_i,jk q_j q_k/2`,

and start at `q = p = 0` with W random. Since `dX_j/dp_a = delta_ja`,

`{X_i,X_j} = dX_i/dq_j - dX_j/dq_i = Om_ij + G_ij,l W_l + (S_i,jk - S_j,ik) q_k`,

using that Om and G are antisymmetric in i,j. Next `{{X_i,X_j},X_k} = S_i,jk - S_j,ik = (2 L_ij,k + L_ik,j - L_jk,i)/3`. The Jacobi identity `L_ij,k + L_jk,i + L_ki,j = 0` turns this into `L_ij,k`. At `q = p = 0`, `X_i = mu_i + W_i`, so the moments are right, and `E{X_i,X_j}X_k = Om_ij mu_k + G_ij,l C_lk = K_ij,k`. ∎

**When C is singular (exact criterion). PROVED.** Every quantum C is positive *semi*definite, so this is the only other case. An exact classical model, of this kind or merely noise-driven, exists **if and only if** `T(n,.,.) = 0` for every n with `C n = 0`.
*Proof.* Needed: classically `n.C.n = 0` means `n.(x - mu) = 0` with probability one, so its products average to zero. Enough: then T lives on the range of C and Lemma 1 applies there. By Lemma 0, `sum_k n_k (K_ij,k - Om_ij mu_k) = <{[A_i,A_j]',V}>/2 = 0`, so `K - Om mu` also lies in the range of C and G can still be solved for. Nothing else in the proof used `C^-1`. ∎

So responses never obstruct. Only a third moment that involves a reading with exactly zero spread can. In every case, replacing C by `C + eps^2 I` gives a model that is exact apart from an extra eps^2 in the variances.

**The exception is real (KNOWN).** Section IV of 1308.4239 already gives a three-qubit example with commuting readings: the GHZ state has `<(A+B)^2> = 0` for three pairs, yet `<AAA> = <BBB> = 1`. Here is a smaller one that uses non-commuting readings. Qubit in the state |0>, readings `X, P, X` with `P = (1-Z)/2`. Then `<P> = <P^2> = 0`, but the symmetrised product of X, P, X is `<XPX>/3 = 1/3`, and the Keldysh ordering `<{X,{P,X}}>/4` gives 1/2. So "exactly, for any finite set" is **false**.

**What the imitation costs. PROVED.** If classically `Var V = eps^2` and `E V A B = c`, Cauchy-Schwarz gives `E A^2B^2 >= c^2/eps^2`. The imitator needs rare, large bursts, and only a fourth moment sees them. In the qubit example `E X_1^2 X_3^2 >= 1/(9 eps^2)`, so at least one of the two X readings has `E X^4 >= 1/(9 eps^2)`. The quantum value is 1.

## Theorem 2A. One classical system for every observable at every time. PROVED

Take a quantum system with d levels, Hamiltonian H_q, and a stationary state rho of full rank (any Gibbs state, for example). There is a classical system with

- a smooth time-independent Hamiltonian that is bounded above and below
- a normalised, stationary distribution with compact support
- one phase-space function `X_A` for each observable A, linear in A, with `X_1 = 1`

that matches **all** one-, two- and three-point functions, in every ordering, of **all** observables at **all** real times, exactly. If rho doesn't have full rank (a pure ground state, say), the same holds except that the covariance of A and B gains `eps^2 (tr AB - tr A tr B/d)`, with eps as small as we like. Brackets and third central moments stay exact.

*Proof.* Let `B_1..B_N`, `N = d^2-1`, be traceless Hermitian matrices with `tr B_i B_j = delta_ij`. If a combination V of them has zero spread, then `(V - <V>) rho = 0` by Lemma 0. At full rank rho can be inverted, so V is a multiple of the identity. V is traceless, so V = 0. So C is positive definite. Otherwise use `C + eps^2 I` in its place. Take the functions `X_i` of Theorem 2 for this list and set `X_A = tr(A)/d + sum_i tr(A B_i) X_i`. All the data are linear in each observable, so this settles equal-time data. It remains to supply the motion.

*Free motion.* `B_i(t) = sum_j R_ij(t) B_j`, where `R(t) = e^(t Gam)` is orthogonal and Gam is antisymmetric. Since rho is stationary, `mu, C, T, Om, K, L`, and so also G and S, don't change when R(t) acts on all their indices. The formula for X therefore obeys `X_i(Rq, Rp, RW) = sum_j R_ij X_j(q, p, W)`. Give each W_i a conjugate partner pi_i, on which X does not depend. Nothing in the bracket algebra changes. The function

`H0 = sum_ij Gam_ij (p_i q_j + pi_i W_j)`

generates `q' = Gam q, p' = Gam p, W' = Gam W, pi' = Gam pi`, which is the rotation R(t). So `X_i` at time t is `sum_j R_ij(t) X_j`, as in quantum mechanics.

*Stationary state.* Start at `q = p = pi = 0`, with W drawn from Lemma 1. The free motion keeps q, p, pi at zero and rotates W. Average the law of W over the closure of the rotations R(t), which is a compact group. This leaves the mean, C and T alone, because they are invariant, and makes the state stationary.

*Bounded energy.* H0 has no lowest value, but the state sits entirely on `H0 = 0`. Choose a smooth bounded function h with `h(s) = s` for `|s| <= delta`, and use `h(H0)` as the Hamiltonian. Its flow is that of H0 run at speed `h'(H0)`, which is 1 wherever `|H0| <= delta`. H0 is conserved between pushes. The support is compact, so all weak enough pushes over a given stretch of time keep `|H0| < delta`. There the two systems move identically, and all responses, being derivatives at zero push, are equal. ∎

**What was known.** Take the state vector as a point of phase space and `f_A = <psi|A|psi>` as the classical partner of A. Then Schrödinger's equation is Hamiltonian and brackets of the f_A copy commutators (Dirac; Strocchi 1966; Ashtekar and Schilling, gr-qc/9706069). So all responses of single averages were already available classically, to every order. The products fail: `f_A f_B` isn't `<{A,B}>/2`. Theorem 2A gets products and brackets right together, up to third order.

**What this imitator still lacks.** It isn't passive, unless H_q is a constant and nothing moves. Shift q by a and p by b, both small and chosen so that `b.Gam a < 0`: the energy falls below its starting value of zero. In fairness, small pushes on its readings don't reveal this. The work done by a push `-f(t) X_A` is fixed by the response of `<X_A>`, so through third order in f it equals the work done on the quantum system.

The same idea works for a state that isn't stationary, but then we only claim the time-labelled version of Theorem 2.

## Theorem 2B. Separated readings stay separate. PROVED

If `A_i` and `A_j` commute, then `{X_i, X_j} = 0` at **every** point of the phase space of Theorem 2 (or 2A), not just on average. So with the Hamiltonian of Theorem 2, or with H0, pushing one never affects the other, however hard the push.

*Proof.* The bracket is `Om_ij + G_ij,l W_l + L_ij,k q_k`. If `[A_i,A_j] = 0`, then Om_ij, K_ij,k and L_ij,k all vanish, and G is built from the first two. If the bracket of two functions vanishes everywhere, the flow of one conserves the other. ∎

This fails for hard pushes with the bounded Hamiltonian `h(H0)`: a push that takes H0 past delta slows the motion everywhere at once. So bounded energy and separation at any strength haven't been achieved together.

## Theorem 2C. A quantum field in its vacuum meets the exact criterion. PROVED, given the Reeh-Schlieder theorem

Take a finite list of smeared Bose fields (or polynomials in them), all inside one bounded region of space-time, in a theory obeying the Wightman axioms. Then Theorem 2 applies exactly in the vacuum state Vac.

*Proof.* Let V be a combination of the readings, with its mean removed, and zero spread. Then `V Vac = 0`. Let B be any product of the readings and C' any polynomial of fields smeared in a region spacelike to all of them. Then `<C' Vac, V B Vac> = <V C' Vac, B Vac> = <C' V Vac, B Vac> = 0`. By Reeh-Schlieder the vectors `C' Vac` are dense, so `V B Vac = 0`. Every ordering of a third moment that contains V has the form `<B Vac, V B' Vac>`, so it vanishes. That is the criterion. ∎

This covers finite lists. Whether one classical *field* can match the infinite list of all points at once is open.

## Theorem 3. The imitator can obey energy conservation and the second law, for two-point data. PROVED

Take a quantum system with finitely many levels, in its Gibbs state at temperature `1/beta`, or in the zero-temperature limit of that state (the ground state, or an equal mixture if there are several), and observables `A_1..A_n`. There is a classical system with

- a time-independent Hamiltonian `H >= 0` on finitely many separate harmonic wells. The phase space is disconnected, and which well the system is in is a random label that never changes
- a stationary, normalised, finite-energy distribution `F(H)`, with F strictly decreasing

that reproduces exactly, **for all real t**, every mean, every `<{A_i(t),A_j}>/2` and every `<[A_i(t),A_j]'>`, the last as an averaged Poisson bracket. No cyclic change of the Hamiltonian can lower this system's average energy ("passive": known, and proved here for completeness).

*Proof.* Quantum side. Group transitions by energy gap w > 0. With a the lower level, let `z_ij(w) = sum p_a (A_i)_ab (A_j)_ab^*`, a positive semidefinite matrix. The Boltzmann factor for the reverse transitions gives, with `x = e^(-beta w)`,

- symmetrised part: `(1+x) Re(z_ij^* e^(iwt))`
- bracket part: `2(1-x) Re(i z_ij^* e^(iwt))`,

plus a constant matrix `mu mu^T + K0` with K0 positive semidefinite, and no bracket. The ratio of strengths at gap w is `2 tanh(beta w/2)`.

Classical side. Diagonalise `(1+x) z^* = sum v v^dagger` and give each vector v its own well: action-angle plane with `H = wJ`, and `A_i = b_i + Re(v_i g(J) e^(i theta))` with a smooth bump g away from J = 0. Averaging over the angle and integrating once by parts in J gives

- symmetrised part: `(1/2) Re(v_i v_j^* e^(iwt)) I`, with `I = 2 pi int F(wJ) g^2 dJ`
- bracket part: `(1/2) Re(i v_i v_j^* e^(iwt)) w I'`, with `I' = 2 pi int (-F'(wJ)) g^2 dJ`.

So we need `I = 2` and `I/I' = theta(w) := (w/2) coth(beta w/2)`. The ratio I/I' is an average of `-F/F'` over the bump. Take `F(E) = N (1 + E/(m T0))^(-m)`, m > 2, for which `-F/F' = T0 + E/m` takes every value above T0. Choose `T0 = 1/beta` at positive temperature, since `y coth y > 1`, or any T0 below half the smallest gap at zero temperature, where `theta = w/2`. Slide the bump: by continuity some position gives exactly theta(w). Scale g so I = 2. N normalises the total over all wells, and the integrals converge because m > 2.

Static part. Let P_s > 0 be the total probability of well s. If there are fewer than n+1 wells, add wells of any frequency with `v = 0`, so that they carry no oscillating signal. Choose functions phi_1..phi_n of the well label that are orthonormal in L2(P) and orthogonal to 1, and set `b^s = mu + sum_k phi_k(s) r_k` with `sum r_k r_k^T = K0`. This gives the mean mu and the extra covariance K0. It adds nothing to the brackets, because within a well b is constant and the bump term averages to zero over the angle.

Passivity. Any external driving preserves phase-space volume, so the final density has level sets of the same volumes. The set `{F(H) > s}` is a set of lowest energy, so it minimises the integral of H among sets of its volume. Integrate over s. ∎

**Theorem 3b. Where two-point tests do bite. PROVED.** Suppose the classical state is Gibbs, `F = e^(-H/T)/Z`. Then `-F/F' = T`, so the ratio above equals T at every frequency, for any classical Hamiltonian and any observables (the classical fluctuation-dissipation theorem). The quantum ratio `(w/2) coth(beta w/2)` is strictly increasing in w. So quantum equilibrium data with nonzero response at two different frequencies can't come from any classical Gibbs state, at any temperature. One frequency is enough if the temperature is known.

If the classical energies fill an interval, asking that **every number of independent copies** be passive already forces Gibbs. For `phi = -log F`, comparing k copies gives `sum phi(E_i) <= sum phi(E'_i)` whenever `sum E_i < sum E'_i`. With two copies, at continuity points, `phi(a) + phi(b) = 2 phi((a+b)/2)`, so the monotone function phi is affine. ∎

So the difference between "no work from one copy" and "no work from many copies" is exactly the difference between a two-point test that proves nothing and one that works.

## Theorem 4. Responses add nothing at any order, in time order. PROVED

Fix a degree d >= 1 and an order m >= 1. Let readings be made at times 1..n and kicks between them. The data are all (Weyl or Keldysh) moments of degree at most d, as functions of the kick strengths f, with all their derivatives at f = 0 up to order m. **Suppose the moments at f = 0 lie in the closure of the classical set, meaning that classical probabilities reproduce them to any accuracy. Then causal classical models reproduce all the response data to any accuracy.** If the f = 0 moments are in the interior, one model does it exactly.

For d = 3 the hypothesis always holds, because a cubic polynomial that is nowhere negative has degree at most 2.

*Proof, interior case.* Interior points of the moment cone are represented by actual measures (standard). Subtract a small Gaussian first, so that `x(0)` has law `mu0` = finitely many atoms + a small Gaussian. Look for `x_t(f) = x_t(0) + sum_S f^S D_t^S(x(0))/S!`, with S running over multisets of at most m kicks and D polynomial, and `D_t^S = 0` unless t is later than the latest kick sigma in S. This is causal: `x(0)` is just the noise.

Go by induction on |S|. The derivative `d^S E[x^a]` is `sum_(t>sigma) E[d_t x^a . D_t^S]` plus terms already fixed. If the monomial a contains no reading later than sigma, both sides vanish: in the quantum data by causality, and classically because the kick sigma has nothing to act on. So we need the linear map from `(D_t)_(t>sigma)`, polynomials of degree at most d-1, to `(sum_t E[d_t x^a . D_t])_a` to be onto, where a runs over monomials of degree at most d that contain at least one reading later than sigma. If it were not, a nonzero polynomial `p = sum p_a x^a` would satisfy `sum_t E[d_t p . D_t] = 0` for all D. Taking `D_t = d_t p` gives `E[(d_t p)^2] = 0`, and since mu0 contains a Gaussian, `d_t p = 0` identically for every t > sigma. Then p contains no later reading, but each of its monomials does. So p = 0.

*Closure case.* Add an independent Gaussian `eps g` to every reading, the same whatever the kicks. The data change by O(eps^2), stay causal, and the f = 0 moments move into the interior: for a nonnegative polynomial p other than 0, `E_g p(x + eps g)` is bounded below by a positive constant, because the top-degree part of p doesn't change as x moves. ∎

**Where the proof stops.** It needs a single time order. If kicks s1, s2 act on far-apart readings, `d^2 E[x_t x_u]/df_1 df_2 = E[D_t^1 D_u^2]` holds no free top-order term. So for local causality in space, only Theorem 1 (third order) is proved. Theorem 4 also uses a noise-driven model, not the mechanics of Theorem 2. Whether pushes help at fourth order against a rival that must obey Hamilton's equations is open.
