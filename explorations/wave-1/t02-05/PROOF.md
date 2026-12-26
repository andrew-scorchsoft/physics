# Proofs

## Set-up

Planar (leading in colour) tree amplitudes in four dimensions. All momenta outgoing, s_ij = <ij>[ij], gauge coupling g. "Order by order" means in the low-energy expansion.

**Particles.** Exactly those of N=4 super-Yang-Mills. In N=2 language: one vector multiplet (gluon, two gluinos, complex scalar φ = z^12, with φbar = z^34) and one adjoint matter multiplet (hypermultiplet) with scalars z^13, z^14, z^23, z^24. The two-derivative theory is N=4 super-Yang-Mills.

**Four gluons with eight supercharges.** The Ward identities give two independent functions:

- A[- - + +] = <12>^2 [34]^2 F_adj(s12, s23), where the first argument is the channel of the equal-helicity pair;
- A[- + - +] = <13>^2 [24]^2 F_alt(s12, s23), with F_alt symmetric.

Each is -g^2/(su) + f(s,u), with f a polynomial at each order. Sixteen supercharges force f_adj = f_alt = f = Σ a_{k,q} s^{k-q} u^q with a_{k,q} = a_{k,k-q}.

**Scalar parity**, as in arXiv 2601.11705 eq. (1.8): Z1 = A[z^12 z^13 z^14 z^23 z^34 z^24] is unchanged when < > and [ ] are exchanged. In other words it has no Levi-Civita term. "Strong scalar parity" will mean the same for *every* six-scalar amplitude.

The sixteen-supercharge result (2601.11705 eq. (1.11)) is: scalar parity implies g^2 a20 = (2/5) a00^2 and g^2 a21 = (1/10) a00^2.

## Theorem 1 (eight supercharges, same condition, everything free)

Let f_adj be any real polynomial or formal power series in (s,u), and f_alt any symmetric one. There is a theory with the particles above, N=4 super-Yang-Mills as its two-derivative part, eight supercharges, SU(2)_R x SU(2)_F x U(1)_r and spatial-reflection symmetry, whose four-gluon functions are exactly these, whose tree amplitudes at every multiplicity obey the Ward identities and factorise on massless poles, and which has Z1 = Z1(two-derivative). In particular scalar parity holds.

**Proof.** *Action.* Use the off-shell N=2 vector multiplet: gauge-covariant derivatives and a covariantly chiral field strength W in standard N=2 superspace. Let S = S_(N=4 SYM) + S_K with

S_K = ∫ d^4x d^4θ d^4θbar Tr[ sum of terms with two W, two Wbar and vector covariant derivatives ].

The integrand is a gauge-invariant superfield, so S_K is invariant without using equations of motion, for any coefficients. Matter enters only through its usual two-derivative action, which is separately invariant in an off-shell vector background. (That and the superspace itself are textbook facts, used here and not re-derived.) So S is invariant and its tree amplitudes obey the Ward identities and factorise.

*Four gluons.* W vanishes in the vacuum, so S_K starts at four vector-multiplet fields and does not change two- or three-point functions. Its four-point matrix element comes from acting with all eight supercharges on the lowest component Tr(φ_a φ_b φbar_c φbar_d) p(s,u). On shell this is

δ^4(Qtilde) Q^4 [ η_a^1 η_b^1 η_a^2 η_b^2 p ] = δ^4(Qtilde) [ab]^2 p,

whose gluon component is <cd>^2 [ab]^2 p(s,u). The order Tr(W W Wbar Wbar) gives any polynomial f_adj = p, and Tr(W Wbar W Wbar) gives any symmetric f_alt. Operator ordering of derivatives only affects five or more fields. Hermitian conjugation reverses the trace and swaps W with Wbar, which maps each structure to itself with s and u unchanged, so real p can be made hermitian by averaging with the conjugate. Averaging with the reflected action imposes reflection symmetry in the same way. S_K contains only R-singlet, F-neutral terms with equal numbers of W and Wbar, so the stated symmetries hold.

*Z1 is untouched.* Vertices of S_K have at least four legs, all from the vector multiplet (including its auxiliary fields). In a planar tree such a vertex splits the cyclic labels 1,...,6 into at least four consecutive arcs, one per leg. Matter parity (matter → -matter) is a symmetry of S, so a vector-multiplet leg carries an even number of external matter particles. In Z1 legs 1 and 5 are vector and 2, 3, 4, 6 are matter. The arc containing 6 needs a second matter leg, so it contains {6,1,2} or {4,5,6}. What is left is {3,4,5} or {1,2,3}, which has two matter legs that must share an arc, so it makes at most two arcs. The total is at most three, a contradiction. So no diagram for Z1 contains an S_K vertex. Its conjugate has the same vector and matter positions, so the same holds. Two-derivative Z1 is g^4 (1/s34 - s24/(s34 s234) - s35/(s34 s345)), which has no Levi-Civita term. ∎

**Corollary 1.** At order k = 2, where sixteen supercharges with scalar parity leave no free four-gluon coefficient, five are free: three in f_adj and two in f_alt. If one also insists that f_adj = f_alt is symmetric, a20 and a21 are both free. More conditions of the same type at higher multiplicity, using only eight supercharges and massless factorisation, cannot help, because the theory exists at all multiplicities.

**Corollary 2 (the infinite-spin rival survives).** Take f_adj = f_alt = λ^2/((m^2-s)(m^2-u)), expanded at low energy. It meets the four-point conditions listed in arXiv 2609.29919 section 2.4: simple poles at s = m^2 and u = m^2 only; residue λ^2/(m^2-u), which has positive Legendre coefficients because 1/(3-x) does; and f(s,0) = (λ^2/m^2)/(m^2-s), an exact unsubtracted dispersion relation. By Theorem 1 it has an eight-supercharge low-energy completion obeying scalar parity, order by order. With sixteen it does not: a20 = a21 = λ^2/m^8, but the two relations need the unequal values 2/5 and 1/10. So the uniqueness theorem for the Veneziano amplitude does not carry over to eight supercharges under the same assumptions. This says nothing about whether the massive tower itself has consistent higher-point amplitudes.

**Corollary 3.** A theory with eight supercharges also has any four of them, so the freedom persists with four supercharges or none.

## Proposition 2 (strong scalar parity ties the two functions together)

In a theory with these particles, two-derivative part and eight supercharges, strong scalar parity implies f_adj(s,u) = f_adj(u,s) = f_alt(s,u).

**Proof.** Let (q2, qbar3) and (q5, qbar6) be neutral matter pairs. Take A[φ1 q2 qbar3 φbar4 q5 qbar6] near s23 = s56 = 0, with gluons a = 23 and b = 56 exchanged. The two allowed helicity choices are

- A4[φ a+ φbar b-] = [1a]^2 <1b>^2 F_adj(s1a, s1b), which after sewing gives N F_adj(s1a, s1b), with N proportional to [12]<23>[31] <15>[56]<61>;
- the opposite choice, giving Nbar F_adj(s1b, s1a), with Nbar equal to N with brackets exchanged.

On the branch [23] = 0, <56> = 0 only the first survives, and on <23> = 0, [56] = 0 only the second. Exchanging < > and [ ] maps one branch to the other and leaves s1a, s1b alone. Invariance of the amplitude therefore needs F_adj(s,u) = F_adj(u,s). The same argument for A[φ1 φbar2 q3 qbar4 q5 qbar6] compares F_alt(s12, s2a) with F_adj(s2a, s12). Contact terms have no such double pole, so they cannot help. ∎

## Proposition 3 (vector multiplet alone, strong scalar parity, relations still fail)

Take only the N=2 vector multiplet. The data a00 ≠ 0, a10 = a20 = a21 = 0, with f_adj = f_alt, extend to six-point amplitudes through order s^3 that obey all eight supercharges, factorise, and have no Levi-Civita term in any φ^3 φbar^3 amplitude in any ordering.

**Proof.** *Orders linear in a00.* The order α'^2 part of the open superstring has this data. Restrict external states to the vector multiplet; matter cannot be exchanged, by matter parity. In N=4 theory the map (φ → φbar, one other real scalar → minus itself) is in SO(6), so a reflection-symmetric theory has φ^3 φbar^3 amplitudes invariant under bracket exchange.

*Order s^3.* With all k = 1, 2 data and the five-point contact terms at these orders zero, the only poles come from two a00 vertices joined by a propagator. Label each leg + (multiplet containing φ, g+) or - (containing φbar, g-). A channel T contributes only if T or its complement has exactly two + legs; call that one T, let x be its - leg and y the lone + leg outside. For T = (a,b,c) put Γhat_T^I = [ab]η_c^I + [bc]η_a^I + [ca]η_b^I. Up to one overall sign the amplitude is

a00^2 Σ_T δ^4(Qtilde) Γhat_T^1 Γhat_T^2 <x|P_T|y]^2 / s_T.

Each numerator is a polynomial annihilated by all eight supercharges. Integrating the exchanged multiplet over its two Grassmann variables gives δ^4(Qtilde) Γhat^1 Γhat^2 times a factor fixed by the helicity weights, so the residue is right for every component once it is right for one. The scalar component of the numerator is

( <y|P_T|x] <x|P_T|y] )^2 = [ (2x·P_T)(2y·P_T) - s_T (2x·y) ]^2,

a function of Mandelstam invariants. At s_T = 0 it equals (s_L s_R)^2, the product of the two scalar four-point amplitudes. ∎

These amplitudes have g^2 a20 - (2/5) a00^2 ≠ 0. So here the relations fail even under the strongest available parity condition. This argument is independent of superspace.
