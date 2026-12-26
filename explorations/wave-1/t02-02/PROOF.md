# Proofs

Conventions: gravity action (1/2)R - (1/2)(d phi)^2 for "canonical" scalars. The stripped four-graviton amplitude is

F(s,t,u) = kappa^2/(stu) + g0 + g2 (s^2+t^2+u^2) + g3 stu + ...

"Tree-level" means: weak coupling, no loops, poles only at particle masses, a gap between the massless and the massive particles. The massless particles are exactly one maximal supergravity multiplet. At energies below the gap, every massless amplitude is then the tree amplitude of supergravity plus local supersymmetric corrections.

Published inputs, all opened:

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

The string fixes c. In 4D Einstein frame its coefficient is e^{-10 phi}, with action R - 2(d phi)^2. The scalar metric is 4 d phi^2 + (32 axions scaling as e^{phi}) + (1 axion scaling as e^{2 phi}), so the volume factor is e^{34 phi}. Therefore c = (100 - 340)/4 = -60. QED.

The same argument with 8 derivatives gives -42 for R^4. At 14 derivatives two R^4 vertices can appear, so (Laplacian + 60) f6 = -f0^2. Here f0 = g0 and f6 = g3/3, and string theory fixes the source.

## Theorem 1 (no tree-level string in 11D)

**Take a tree-level theory in flat eleven-dimensional space, with full 11D Lorentz invariance and 32 supercharges. Then g2 = 0. In particular its four-graviton amplitude cannot be Virasoro-Shapiro, for which g2 = kappa^2 zeta(5) in units alpha' = 1 (convention of arXiv 2607.14230).**

Proof. Put the theory on a flat seven-torus of volume V. Keep only states with no momentum round the torus. At tree level these amplitudes close among themselves and are the 11D amplitudes with momenta in four dimensions.

*What f depends on.* The 70 scalars are the torus metric (28), C_ijk (35) and the duals of C_{mu nu i} (7). A constant C_ijk, or a constant shift of a dual scalar, does nothing to these amplitudes. A constant change of torus shape is a change of coordinates. So f depends on V only. In 4D Einstein frame (spacetime part of the 11D metric = V^{-1} g_E),

V x V^{-2} x V^{4+k} = V^{3+k} multiplies D^{2k}R^4,

so f = g2 V^5 for k = 2.

*The Laplacian.* The reduced action is R - (1/2 + 1/7)(d ln V)^2 - ..., with 35 axions whose kinetic terms scale as V^{-6/7} and 7 as V^{-12/7}. The volume factor of the scalar metric is V^{-15-6} = V^{-21}. Hence

Laplacian V^p = (7/9)(p^2 - 21 p) V^p.

For p = 5 this is -(560/9) V^5. Lemma 2 demands -60 V^5. So (20/9) g2 = 0. QED.

Controls: p = 3 gives exactly -42, so an R^4 term is allowed. p = 6 gives -70, so -10 f6 = -f0^2, that is **kappa^2 g3 = (3/10) g0^2**. The published M-theory coefficients (arXiv 1808.10554, eq. 1.2) are g0 = 1/384 and g3 = 1/491520. Their ratio is exactly 3/10. String tree level has 1/2 instead.

The mismatch is -20/9 on a torus of any dimension checked (4D to 9D). It is also what the published eigenvalue 5(12-D)(D-7)/(D-2) gives at D = 11, where there are no scalars and the Laplacian must vanish.

## Corollary (no tree-level completion at all)

Suppose also that the massive part of F obeys an unsubtracted dispersion relation in s that can be continued to t = 0. Then g0 = sum of 2 rho/m^2 and g2 = sum of rho/m^6, over exchanged states with rho >= 0. Theorem 1 forces every rho to vanish. **So no tree-level theory with massive states coupling to two gravitons completes 11D supergravity.** The assumption about t = 0 is real: Theorem 1 does not need it, the corollary does.

## Theorem 2 (the dilaton is compulsory)

**Take a tree-level theory with 32 supercharges in D dimensions, 4 <= D <= 11, on flat space. Suppose that near some vacuum its scalars change F only through one overall mass scale M measured in Planck units, and that g0 and g2 are non-zero. Then**

|grad ln M| = 1/sqrt(D-2) and kappa^2 g3 = (1/2) g0^2.

Proof in 4D. Dimensional analysis gives f = const x M^{-q} with q = 6 for R^4 and q = 10 for D^4R^4. Put x = |grad ln M|^2 and y = Laplacian(ln M). Then Laplacian(M^{-q}) = (q^2 x - q y) M^{-q}. Lemma 2 and its R^4 version read

36x - 6y = -42 and 100x - 10y = -60,

so x = 1/4 and y = 17/2. In canonical normalisation the squared rate is 2x = 1/2 = 1/(4-2). With q = 12, (144x - 12y + 60) f6 = -6 f6 = -f0^2, so g3 = g0^2/2.

For D > 4 put the theory on a torus of dimension n = D - 4. In 4D Planck units ln M gains -(1/2) ln V, which is orthogonal to the D-dimensional scalars and adds 1/(4(1/2 + 1/n)) = (D-4)/(2(D-2)) to the squared rate. The remainder is 1/2 - (D-4)/(2(D-2)) = 1/(D-2). QED.

In eleven dimensions there is no scalar, so the rate is 0, not 1/3. That is Theorem 1 again. The value 1/sqrt(D-2) is the known rate for a string's mass scale (arXiv 2506.03253, eq. 2.6). Here it is derived without assuming strings.

## Theorem 3 (five points do not kill it)

**There is a five-graviton-multiplet tree superamplitude with full 11D symmetry, massless poles given by Virasoro-Shapiro, and massive poles at the string masses. On each massive pole up to level 40 it factorises through 11D multiplets that already appear at four points.**

Proof.

1. *The space.* Five massless multiplets give 80 fermionic generators. The 32 supercharges are null and mutually anticommuting on them. The solutions therefore form the 256-dimensional spinor space of 80 - 64 = 16 generators. Type IIA and 11D have the same supercharges, so they share this space. In 4D language it is the forms of degree 0 to 8 in eight variables.
2. *The symmetric part.* The unused directions rotate under SO(7). The invariants are exactly three: degree 0 (MHV, function f+), degree 8 (anti-MHV, f-), and one form of degree 4 (function g).
3. *The string.* By the KLT double copy, its amplitude has the same three functions, with the degree-4 form e1234 + e5678 (squared size 2). Write PT for the vector of Parke-Taylor factors and S for the symmetric kernel. Then f+ = PT.S.PT, g = PT.S.PTbar, f- = PTbar.S.PTbar, up to spinor phases. With u, v = (PT +- PTbar)/2, we have f+- = a + c +- 2b and g = a - c, where a = u.S.u, b = u.S.v, c = v.S.v. When the four momenta become dependent, PTbar equals PT up to a common phase. So v vanishes like the Gram square root eps, b is of order eps and c of order eps^2.
4. *The move.* Keep f+, f- and g. Replace the degree-4 form by the SO(7)-invariant one with squared size 14/9.
5. *Symmetry.* At eps = 0 the unused rotations grow to SO(8). The three invariants are the components ++, --, +- of a symmetric traceless SO(9) tensor in a plane, and the SO(8) singlet is its 99 component. It has equal degree-0 and degree-8 parts and a degree-4 part of relative squared size 14/9 (computed in `fivepoint.py`). So at eps = 0 the moved amplitude is the SO(8) singlet times a. The remaining parts are b times a vector component and c times a two-index component. These are what a polynomial in the transverse momentum requires. So the amplitude is regular and 11D covariant.
6. *Poles.* At massless poles g has no residue, and f+- match four-point times three-point amplitudes, which are SU(8) symmetric. At level n the residue is a polynomial of degree at most 2n-2 in the direction of p1 - p2, even under exchange of 1 and 2. It is therefore a finite sum of even spins J <= 2n-2 of SO(10). Each such spin couples at four points with strictly positive strength (exact check to level 40). Dividing by that coupling defines the remaining four-point amplitudes. QED.

Cross-check: the soft-volume derivative of V^{3+k} against the soft-dilaton derivative of e^{-(6+2k) phi} has squared ratio 7/9 = (14/9)/2 at every order. The five-point amplitude passes a test of first derivatives. Theorem 1 is a test of second derivatives, which is why the obstruction starts at six points.

Beyond level 40, step 6 needs positivity of the D = 11 residues at all levels, which we have not proved.
