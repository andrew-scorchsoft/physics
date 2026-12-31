# Ordered disk quartic for k D(-1) on one flat D3 (blind worldsheet calculation)

Source: SWY arXiv:2602.21281v1, Appendices A and B (label w4), eq. label kaction. Nothing in the physics repository was read.
Notation: C = C_{D^2}; M_i^j = wbar^j.w_i; P=(Tr M)^2=(wbar^i.w_i)(wbar^j.w_j); Q=Tr M^2=(wbar^j.w_i)(wbar^i.w_j);
W^c_i^j = wbar^j tau^c w_i. Fierz: Tr W^cW^c = 2P-Q, (Tr W^c)^2 = 2Q-P.
F(x)=(pi/2K(x))^2, F(0)=1, F(1)=0.

## Results
Noncompact D3, any k:

    S_4 = (1/16C) [ Q + 2(P-Q) ] = (1/16C) Tr_k(W^c W^c) + 0 * (Tr_k W^c)^2
          Q: xi^1 exchange ;  2(P-Q): integrated contact, not zero for k>1

Compact T^4 (all 3-3 level-zero modes with zero momentum integrated or exchanged as well), v=(4 pi^2 alpha')^2/V_4:

    S_4 = (1/16C) [ Tr(W^cW^c) + v (Tr W^c)^2 ]

If the 3-3 zero-momentum auxiliary is NOT eliminated (contact plus (-1)(-1) exchange only):
    (1/16C)[Q+2(1-v)(P-Q)] = (1/16C)[(1-2v/3) Tr W^cW^c + (2v/3)(Tr W^c)^2].

Cross term: S = (1/16C) Tr(W^c + i H^c_{mu nu}[a_mu,a_nu])^2, cross term (i/8C) Tr W^c H^c[a,a], SWY's a.
chi: S = + Tr chi_a (wbar.w) chi_a, coefficient 1, no commutator or double-trace term.

## Derived equations
1. Colour. In a four-w disk the D(-1) segments join (2,3) and (4,1). Spinor a=e12 e34 then gives Q, b=e14 e32 gives P.
   Schouten: e13 e24 = a-b. SWY's sigma structure is sigb eps sigb^T = -4 eps(dotted), so the contact is proportional to a-b, i.e. Q-P.
2. Twist function. Green function on y^2=z(z-x)(z-1) with zero period over the Neumann segment gives A=(E/K-1)/2.
   Excited-twist functions: tau at 0,1 -> |F'|; tau at 0,x -> |(F/x)'|. SWY's x-dependence is exactly F':
   (1/x)F(1-E/((1-x)K)) = dF/dx. Hence int_0^1 = F(1)-F(0) = -1 exactly.
3. Momentum regulator (T-dual D5/D9, alpha'=1, s: D5-D5 channel, t: D9-D9 channel). One cyclic order, N=x^-s(1-x)^-t:
   PCO on 1,3: N[uF(a/x+b/(1-x)) + sigma F'(a-b)];  PCO on 1,2: N[-sF/x(a/x+b/(1-x)) + sigma'(F/x)' a].
   They agree iff sigma=sigma'=+1 (integrate by parts, s+t+u=0). Both then equal
       A = -(t a + s b) J,  J=int_0^1 dx F/(x(1-x)) N = pi int_0^oo dT x(T)^-s (1-x(T))^-t,  x=lambda(iT).
   This fixes the sign that is invisible at k=1.
4. Limit s,t->0: J=-1/s+O(1), so A = a(t-u)/(2s) + (b - a/2). Gluon exchange is M=-g^2(t-u)/s, repulsive for like charges, so
   V=(g^2/2)(2P-Q)=(g^2/2)Tr W^cW^c. With g^2=1/(8C) (from SWY's 2C[chi,chi]^2 = [A,A]^2/4g^2, A=chi) this is 1/(16C).
   Split: b-a/2 = (+a/2: xi^1) + (b-a: int F'(a-b)). The xi^1 part agrees with SWY's A_3^2 P = -(1/8C)a relative to the contact.
5. x->1. The integrand goes as 1/((1-x) log^3), integrable. This is the 3-3 massless exchange k^2/k^2 smeared over int d^4k.
   Nothing is subtracted; the boundary value F(1)=0, but only as 1/log^2 (F(1-1e-20) is still 0.004), so a naive cut-off misleads.
   Compact: F gets the winding sum, F(1)=v, and a true pole -v/t appears. J=-1/s-v/t+... gives
   contact (b-a/2)+v(a-b/2), hence the v (Tr W^c)^2 term.
6. Zero-momentum PCO dependence. PCO on both w (or both wbar), region [eps,1]: contact (b-a)F(eps).
   PCO on adjacent w,wbar: bulk = -a F(eps)/eps, b-part zero; the vertical segment at x=eps adds a F(eps)(1-eps)/eps + b F(eps).
   The sum is identical. Dropping the vertical term gives a wrong and divergent answer.
   In this picture the finite term is localised entirely at the D(-1)-D(-1) degeneration.
7. a a w wbar. Order wbar a_mu a_nu w: amplitude = -[delta(t-u)/(2s) + G^{mu nu}/2] R, R=Gamma(1/2-t)Gamma(1-s)/Gamma(1/2-s-t)->1,
   G = w sigb^{nu mu} wbar. No delta_{mu nu} contact (a prop. to 1 is a modulus); V=g^2 w sigb^{nu mu} wbar a^can_mu a^can_nu.
   This equals the cross term of g^2 tr Tr[(w wbar + a abar)_traceless]^2 with a=a^can/sqrt2, the ADHM combination, plus sign.
   For tau with [tau^1,tau^2]=2i tau^3 as matrices _adot^bdot the sign is W^c + iH^c[a,a], H^c_{ij}=+eps_{cij}.
   With SWY's sigma-bar=(1,-i sigma) and 0 read as 4, H_{4N}=+delta, which is the symbol their appendix calls eta, not eta-bar.
   That is an x^4 orientation label, not a physical sign.
   One D(-1) segment only, so the only chain is wbar a a w; Tr(aa)Tr(w wbar) needs another boundary (higher order in g_s).
8. chi chi w wbar. amplitude = delta_ab (u/s) = -delta_ab[(t-u)/(2s)+1/2]: contact is the seagull, coefficient 1.
   psi^a psi^b has only its delta_ab contraction on Delta S^adot, an SO(6) singlet, so no [chi_a,chi_b].
9. Order counting: with unit-normalised strings X~C^{-1/4} an n-point disk is C^{1-n/4}; quartics are O(1), annulus terms are suppressed.

## Numerically checked
- twist_correlators.py: A (3 values of w), d ln Z/dx, both excited functions vs derivatives, and the classical part with D(-1)s
  separated along the D3: quantum+classical = d/dx(F q^h), 13 digits.
- amplitude_D5D9.py: picture independence at s=-1.3,t=-0.4 for sigma=+1, failure for sigma=-1; low-energy limits; compact contacts;
  separated D(-1)s: A_b -> s/(s-h) = 1 + h/(s-h). Contact +1 sits against an exchange with physical-sign residue,
  a second sign check that does not use the gluon.
- unitarity_levels.py: residues at levels 1-8 have non-negative Gegenbauer coefficients for sigma=+1 and definite spin parity;
  sigma=-1 gives ghosts already at level 1.
- colour_and_pco.py: Fierz for k=1,2,3,5; for k=2, w=1 the wrong sign gives 3Q-2P=-2 (unbounded below).
- aaww_chichi.py: Beta-function limits, ADHM perfect square with random matrices, 9 digits.

## Verdict on SWY
- The magnitude and x-dependence of the printed integrand are right. The displayed line carries -1/(4 alpha') although the product of the two
  picture-0 vertices is +1/(4 alpha'); it is right if that minus is the overall -1/C^2 of A_4 already absorbed. Read literally as the bare
  correlator, with the -1/C^2 then applied again, it would give (1/16C)(3Q-2P), which is excluded. k=1 cannot distinguish them.
- The W^cW^c, W^c[a,a] and chi^2 wbar w bosonic terms of kaction are confirmed for every k on a noncompact D3, up to the eta/eta-bar label.

## Assumptions
- Integrals defined at s,t<0 and continued to 0 (standard; for the noncompact case the t->0 limit is not analytic but is finite).
- T-duality along the six transverse directions, at tree level, relates the D5/D9 contact at zero momentum to the D(-1)/D3 term.
- Picture independence of on-shell amplitudes. A sigma that fails it is rejected.
- g^2=1/(8C) uses the relative normalisation of [X,X]^2 and the stretched mass h=x^2/(4 pi^2 alpha'), checked by hand, not from a disk.
- xi^1 kinetic term -C/4 and vertex 1/4: SWY's values; confirmed only through agreement with the D5/D9 total.
- Integration contour for xi^1, D^c and Wick rotation of a^0 and the measure: not examined.
- D(-1) separations much smaller than sqrt(alpha') (true at weak coupling by item 9). At fixed separation the off-diagonal quartic changes.
- Supersymmetry was NOT used; that the answer is a D-term square is an outcome.

## Failures and dead ends
- Phases of excited-twist/spin correlators could not be fixed from OPE square roots; sign taken from picture independence and unitarity.
- The raw sign of SWY's <c tau S ...> correlator (cocycles, Grassmann order) was not derived, only which reading is consistent.
- Channel duality (x <-> 1-x) alone does not fix the sign: (3Q-2P)+v(3P-2Q) is equally symmetric.
- An intended test of eta in the aaww amplitude by the modulus argument failed: the wrong sign changes only derivative terms.
  The working criterion is absence of the GSO-odd tachyon pole at s=-1.
- No independent disk evaluation of terms with fermions, or of chi-a commutator terms.
