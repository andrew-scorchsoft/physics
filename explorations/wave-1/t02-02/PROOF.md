# Proofs

**What is new here and what is not.** Lemma 2 and the vanishing of D^4R^4 in 11D (the heart of Theorem 1) are KNOWN: Bossard, Howe and Stelle, arXiv 1009.0743 (2010), section 2. We keep a worked version because it is explicit and has independent checks. We found no earlier example of Theorems 2 and 3 in the form given here; README.md lists what was searched and what comes close.

Conventions: gravity action (1/2)R - (1/2)(d phi)^2 for "canonical" scalars. The stripped four-graviton amplitude is

F(s,t,u) = kappa^2/(stu) + g0 + g2 (s^2+t^2+u^2) + g3 stu + ...

"Tree-level" means: weak coupling, no loops, poles only at particle masses, a gap between the massless and the massive particles. The massless particles are exactly one maximal supergravity multiplet. At energies below the gap, every massless amplitude is then the tree amplitude of supergravity plus local supersymmetric corrections.

Published inputs, all opened:

- [BHS] Bossard, Howe and Stelle, arXiv 1009.0743, section 2: the torus argument, (Laplacian + 60) f5 = 0 (eq. 2.18), and the allowed dimensions (eqs 2.20 to 2.22).
- [B] Beisert and others, arXiv 1009.1643: SU(8) averaging, the soft-scalar relation (10)-(12), and Table I ("For L < 7, there are no independent singlet operators with n > 4").
- [WY] Wang and Yin, arXiv 1505.05861, section 5.5: D^4R^4 obeys a Laplace equation in 5D and 4D because no singlet six-point vertex exists.
- [S] Tree-level type II string theory exists on a flat six-torus, with four-point amplitude Virasoro-Shapiro.

## Lemma 1 (uniqueness)

**In 4D with 32 supercharges there is no local, Bose-symmetric, SU(8)-singlet vertex of mass dimension 12 at five or six points in the sectors needed below.**

This is in [B]. Independent check: an SU(8)-singlet six-point NMHV superamplitude is, at each kinematic point, a binary form P of degree 8. The graviton amplitude with negative helicities on i,j,k is P(l_ijk), where l_ijk = <ij>m_k + <jk>m_i + <ki>m_j and m runs over the two independent solutions of sum_i m_i |i] = 0 modulo the angle spinors. This is 11 linear conditions on 20 amplitudes.

At dimension 12 each negative-helicity graviton needs four angle spinors and each positive one four square spinors. That uses all 24, so the only candidate is

(<12><23><31>[45][56][64])^2.

It fails the 11 conditions at an exact kinematic point modulo a prime, so it fails as an identity. At five points the condition is A = <ij>^8 G with one G for all ten pairs. The unique dimension-12 candidate fails too. The same code finds 2 solutions at dimension 16, six points, and 1 at dimension 18, five points. Both match Table I of [B]. QED.

## Lemma 2 (Laplace equation)

**In any tree-level theory with 32 supercharges in 4D, the coefficient f of D^4R^4, as a function on the scalar space E7/SU(8), satisfies (Laplacian + 60) f = 0.** The normalisation is that of [B].

Take the 12-derivative part of the six-point amplitude with two scalars and four gravitons. It is linear in f: a product of two corrections has at least 8 + 8 - 2 = 14 derivatives. Average it over SU(8). Supersymmetry and factorisation survive, because supergravity and all four-point amplitudes are SU(8) symmetric. By Lemma 1 the averaged amplitude is fixed by its poles, and those are fixed by f. So it is f times a universal function. Its limit with both scalars soft is the SU(8) average of the second covariant derivative of f, which is Laplacian(f)/70. Hence Laplacian(f) = c f with c universal.

Two independent routes fix c.

*Without strings, as in [BHS].* Maximal supergravity has a two-loop D^4R^4 divergence in 7D whose coefficient does not depend on the scalars. Reduce it on a three-torus. Then f = V^5, with V now the volume of that three-torus, and the eigenvalue is ((D-4)/(D-2)) n (D+n-32) at D = 7, n = 5, which is -60 ([BHS] eq. 2.16). In the same way the one-loop R^4 divergence in 8D (n = 3) gives -42.

*With strings.* In 4D Einstein frame its coefficient is e^{-10 phi}, with action R - 2(d phi)^2. The scalar metric is 4 d phi^2 + (32 axions scaling as e^{phi}) + (1 axion scaling as e^{2 phi}), so the volume factor is e^{34 phi}. Therefore c = (100 - 340)/4 = -60. The two agree. QED.

The same argument with 8 derivatives gives -42 for R^4. At 14 derivatives two R^4 vertices can appear, so (Laplacian + 60) f6 = -f0^2. Here f0 = g0 and f6 = g3/3. We take the size of the source from string theory, so statements about g3 are not string-free.

## Theorem 1 (KNOWN in substance: no D^4R^4 in 11D, so no tree-level string there)

[BHS] state: "there are no invariants of types d^4R^4 or d^6R^4 in eleven dimensions, although the higher-order supersymmetrisation of the R^4 invariant could involve a d^6R^4 term" (their d is a derivative). The statement about Virasoro-Shapiro follows in one line, since its g2 is not zero.

**Take a tree-level theory in flat eleven-dimensional space, with full 11D Lorentz invariance, 32 supercharges, exactly one massless multiplet, and a gap between massless and massive particles. Then g2 = 0. In particular its four-graviton amplitude cannot be Virasoro-Shapiro, for which g2 = kappa^2 zeta(5) in units alpha' = 1 (convention of arXiv 2607.14230).**

Proof. Put the theory on a flat seven-torus of volume V. Keep only states with no momentum round the torus. At tree level these amplitudes close among themselves and are the 11D amplitudes with momenta in four dimensions.

*What f depends on.* The 70 scalars are the torus metric (28), C_ijk (35) and the duals of C_{mu nu i} (7). A constant C_ijk, or a constant shift of a dual scalar, does nothing to these amplitudes. A constant change of torus shape is a change of coordinates. So f depends on V only. In 4D Einstein frame (spacetime part of the 11D metric = V^{-1} g_E),

V x V^{-2} x V^{4+k} = V^{3+k} multiplies D^{2k}R^4,

so f = g2 V^5 for k = 2.

*The Laplacian.* The reduced action is R - (1/2 + 1/7)(d ln V)^2 - ..., with 35 axions whose kinetic terms scale as V^{-6/7} and 7 as V^{-12/7}. The volume factor of the scalar metric is V^{-15-6} = V^{-21}. Hence

Laplacian V^p = (7/9)(p^2 - 21 p) V^p.

For p = 5 this is -(560/9) V^5. Lemma 2 demands -60 V^5. So (20/9) g2 = 0. QED.

Controls: p = 3 gives exactly -42, so an R^4 term is allowed. p = 6 gives -70, so -10 f6 = -f0^2, that is **kappa^2 g3 = (3/10) g0^2**. The published M-theory coefficients (arXiv 1808.10554, eq. 1.2) are g0 = 1/384 and g3 = 1/491520. Their ratio is exactly 3/10. String tree level has 1/2 instead.

The mismatch is -20/9 on a torus of any dimension checked (4D to 9D). It is also what the published eigenvalue 5(12-D)(D-7)/(D-2) gives at D = 11, where there are no scalars and the Laplacian must vanish.

*Loops do not change this.* Count derivatives in the 11D six-point amplitude. Supergravity has 2, R^4 has 8, and each loop adds 9. D^4R^4 has 12. One loop gives 11, two R^4 vertices give 14, one loop with R^4 gives 17. So nothing else reaches 12 derivatives, and at that order the amplitude is still a tree amplitude, linear in g2. Hence g2 = 0 also holds in M-theory itself. (The later D^6R^4 relation, at 14 derivatives, is untouched by loops for the same reason.)

## Corollary (no tree-level completion at all, under one more assumption)

Suppose also that the massive part of F obeys an unsubtracted dispersion relation in s that can be continued to t = 0. Then g0 = sum of 2 rho/m^2 and g2 = sum of rho/m^6, over exchanged states with rho >= 0. Theorem 1 forces every rho to vanish. **So no tree-level theory with massive states coupling to two gravitons completes 11D supergravity.** The assumption about t = 0 is real: Theorem 1 does not need it, the corollary does. Theorem 1 alone excludes only theories with g2 not equal to 0.

## Theorem 2 (one mass scale must vary at the string rate)

**Take a tree-level theory with 32 supercharges in D dimensions, 4 <= D <= 11, on flat space, with one massless multiplet and a mass gap. Suppose that near some vacuum its scalars change F only through one overall mass scale M measured in Planck units, and that g0 and g2 are non-zero. Then**

|grad ln M| = 1/sqrt(D-2) and kappa^2 g3 = (1/2) g0^2.

Proof in 4D. Dimensional analysis gives f = const x M^{-q} with q = 6 for R^4 and q = 10 for D^4R^4. Put x = |grad ln M|^2 and y = Laplacian(ln M). Then Laplacian(M^{-q}) = (q^2 x - q y) M^{-q}. Lemma 2 and its R^4 version read

36x - 6y = -42 and 100x - 10y = -60,

so x = 1/4 and y = 17/2. In canonical normalisation the squared rate is 2x = 1/2 = 1/(4-2). With q = 12, (144x - 12y + 60) f6 = -6 f6 = -f0^2, so g3 = g0^2/2.

For D > 4 put the theory on a torus of dimension n = D - 4. In 4D Planck units ln M gains -(1/2) ln V, which is orthogonal to the D-dimensional scalars and adds 1/(4(1/2 + 1/n)) = (D-4)/(2(D-2)) to the squared rate. The remainder is 1/2 - (D-4)/(2(D-2)) = 1/(D-2). QED.

In eleven dimensions there is no scalar, so the rate is 0, not 1/3. That is Theorem 1 again.

*How to read this.* The value 1/sqrt(D-2) is the known rate for a string's mass scale (arXiv 2506.03253, eq. 2.6). Strings solve the two equations by construction, so the content is that they are the only solution. The rate itself needs no string input, because -42 and -60 also follow from supergravity divergences (Lemma 2). The relation for g3 does use the string, through the size of the source.

*What was known.* In ten-dimensional type IIB, one field and the R^4 equation alone leave two possible powers, 3/2 and -1/2, and the first is the string rate (arXiv 2604.27835, eqs 10 to 13). That paper says the exponential rate "may be considered a consequence of the above Laplace equation". What we add is the second equation, which leaves one solution, in every D from 4 up and without choosing a form for the scalar space.

## Theorem 3 (five points do not kill it)

**There is a five-graviton-multiplet tree superamplitude with full 11D symmetry, massless poles given by Virasoro-Shapiro, and massive poles at the string masses. On each massive pole it factorises through 11D multiplets that already appear at four points, at every level where all even-spin 11D partial waves of the four-point residue are strictly positive. That condition has been checked exactly up to level 200.**

Proof.

1. *The space.* Five massless multiplets give 80 fermionic generators. The 32 supercharges are null and mutually anticommuting on them. The solutions therefore form the 256-dimensional spinor space of 80 - 64 = 16 generators. Type IIA and 11D have the same supercharges, so they share this space. In 4D language it is the forms of degree 0 to 8 in eight variables.
2. *The symmetric part.* The unused directions rotate under SO(7). The invariants are exactly three: degree 0 (MHV, function f+), degree 8 (anti-MHV, f-), and one form of degree 4 (function g).
3. *The string.* By the KLT double copy, its amplitude has the same three functions, with the degree-4 form e1234 + e5678 (squared size 2). Write PT for the vector of Parke-Taylor factors and S for the symmetric kernel. Then f+ = PT.S.PT, g = PT.S.PTbar, f- = PTbar.S.PTbar, up to spinor phases. With u, v = (PT +- PTbar)/2, we have f+- = a + c +- 2b and g = a - c, where a = u.S.u, b = u.S.v, c = v.S.v. When the four momenta become dependent, PTbar equals PT up to a common phase. So v vanishes like the Gram square root eps, b is of order eps and c of order eps^2.
4. *The move.* Keep f+, f- and g. Replace the degree-4 form by the SO(7)-invariant one with squared size 14/9.
5. *Symmetry.* At eps = 0 the unused rotations grow to SO(8). The three invariants are the components ++, --, +- of a symmetric traceless SO(9) tensor in a plane, and the SO(8) singlet is its 99 component. It has equal degree-0 and degree-8 parts and a degree-4 part of relative squared size 14/9 (computed in `fivepoint.py`). So at eps = 0 the moved amplitude is the SO(8) singlet times a. The remaining parts are b times a vector component and c times a two-index component. These are what a polynomial in the transverse momentum requires. So the amplitude is regular and 11D covariant.
6. *Massless poles.* There g has no residue, and f+- match four-point times three-point amplitudes, which are SU(8) symmetric.
7. *Which spins a massive pole can carry.* Work at level n in the rest frame of legs 1 and 2, and let z be the direction of p1 - p2.
   - The two massless multiplets have 256 x 256 = 2^16 states. In this frame the 32 supercharges form a Clifford algebra whose irreducible representation has 2^16 states. So for each z the pair fills exactly one copy, and the supercharges do not depend on z. The pair is therefore (one fixed copy) x (a function of z). (The rotations that leave z alone act trivially on that second factor, because they have no other one-dimensional representation, so it is an ordinary function.) Massive multiplets that couple to it are labelled by an ordinary spin J, with a strength c_J.
   - The four-point residue for 1, 2 going to 1, 2 is the sum of c_J^2 times the spin-J Gegenbauer polynomial, each c_J^2 being a sum of squares over states because the string has no negative-norm states. That residue is the square of (t+1)...(t+n-1). It has degree 2n-2 and is even. So c_J = 0 for every odd J and every J > 2n-2, state by state.
   - The same states carry the five-point residue. So, in the fixed frame, f+, f- and g are even polynomials in z of degree at most 2n-2.
8. *The move keeps this true in 11D.* Hold p3, p4, p5 fixed. Let h be the part of z at right angles to them. In 11D, h is a vector h_i with eight components. In the string's 4D slice it is one number. Reflecting the slice sends h to -h and swaps f+ and f-. So b is odd in h and a, c are even. By step 3, c vanishes at h = 0. Hence b = h b' and c = h^2 c'. On the sphere, b' has degree at most 2n-3 and c' at most 2n-4: write c as a polynomial in the other components y, note that it vanishes where |y| = 1, and divide by 1 - |y|^2 = h^2. The moved residue is a (singlet) + b' h_i (vector) + c' h_i h_j (two-index tensor). This is an even polynomial in the full 11D direction, of degree at most 2n-2, so it is a sum of spins J = 0, 2, ..., 2n-2 of SO(10).
9. *Factorising.* In 11D each of those spins couples at four points with strength c_J^2 > 0, by the positivity condition. Divide the spin-J part of the five-point residue by c_J. The result defines the amplitude for one massive multiplet and three massless ones. Its own massive poles are treated the same way. QED.

Checks of steps 7 and 8, to 60 digits at levels 1 to 3: the residues span exactly the allowed 1, 6 and 15 dimensions (`referee/fivepoint_residues.py`), and b' and c' span exactly the allowed 0, 3, 10 and 0, 1, 6 (`regularity.py`). Planted errors are caught. Positivity: `fivepoint.py` to level 40, and `referee/residue_signs.py` to level 200 by a different formula, both exact.

If an 11D partial wave were negative at some higher level, four points alone would already rule the theory out, so the conclusion that five points add nothing would need rewording but would not help an 11D string. We have not proved positivity at all levels.

Cross-check: the soft-volume derivative of V^{3+k} against the soft-dilaton derivative of e^{-(6+2k) phi} has squared ratio 7/9 = (14/9)/2 at every order. The five-point amplitude passes a test of first derivatives. Theorem 1 is a test of second derivatives, which is why the obstruction starts at six points.
