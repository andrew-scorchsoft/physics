# D148. Blind check by OpenAI Codex

I read PLAN, PRIOR and the D140 gate specification. I have not read the proposed D148 proof or referee reports.

**Failure test.** Try an initial squeezed or correlated state that cancels the vacuum pair source while the drive acts. Test the exact time derivative of an anomalous pair average on many disjoint high momentum shells. If the source survives and the other terms require a fixed energy per shell after time averaging, even an input prepared specifically for that pulse cannot rescue the gate.

**Outcome.** For this Hamiltonian the cancellation fails. On any fixed time interval I where the real smooth drive is nonzero in the interior, the integrated original free energy obeys

    ∫_I E(t) dt ≥ c log(1/r)

for small r, in fixed units. This rules out a bounded budget even for one arbitrary input. No comparison of labels or assumption about the output is needed. The argument uses an equal-time commutator in the evolving state, with no expansion in the drive.

## Pair equation

Use the Schrödinger picture and write a,b for the annihilators of q,φ. Put

    H = H₀ + V,     V = ∫ j(t,x) S_x φ_r(x) dx,
    S_x = sin(r q_r(x))/r,     C_x = cos(r q_r(x)).

Both smooth real spatial mollifiers have integral one and scale r. Write u_k(x)=[a(k),q_r(x)], v_l(x)=[b(l),φ_r(x)], so u is the creation coefficient (2π)^(-3/2) exp(−ik·x) times the unnormalised Fourier transform of the mollifier at rk divided by √(2ω_q(k)), and similarly for v. The exact interaction commutator is

    [a(k)b(l),V] = ∫ j(t,x) [
        u_k v_l C_x + u_k C_x φ_r(x)b(l) + v_l S_x a(k)] dx.

Test this with

    K(k,l) = L^(-2) 1_A(k) 1_A(l) h(k+l),     A = {L ≤ |k| < 2L},

and integrate in time against real smooth g supported inside I. Choose g so J(x)=∫gj dt is nonzero. Choose smooth compact h so ∫ h(p) Ĵ(p) dp > 0, for instance by multiplying the conjugate Fourier transform by a nonnegative bump. Use dyadic L between r^(-3/4) and r^(-7/8). There are order log(1/r) disjoint shells.

## Why the source survives

For X=r q_r(x)=a(f)+a†(f), the function w(s)=⟨exp(isX)⟩ obeys

    |w'(s) + s ‖f‖² w(s)| ≤ 2 ‖a(f)ψ‖ ≤ C √(r E(t)).

Commute the annihilator to the right and use ‖f/√ω_q‖²=O(r) by rescaling. Here ψ may include any purifying spectator. Since ‖f‖² tends to a finite constant σ² by rescaling, ⟨C_x⟩ differs from exp(−‖f‖²/2) by at most C√(r E(t)), uniformly in x. No Gaussian assumption on ψ enters.

Write M=∫_I E dt. It suffices to treat M≤log(1/r). The first commutator term, integrated against K and g, then tends uniformly in the chosen shells to

    exp(−σ²/2) (2π)^(-3) ∫_{1≤|z|<2} dz/(2|z|) ∫ h(p) Ĵ(p) dp > 0.

Indeed use k=Lz, l=p−k. Both mollifier transforms tend uniformly to one, and the shifted annulus differs by vanishing measure. The expectation error costs O(√(r M)).

## The two remainders and the free term

Let E_A be the sum of the two free energies in A and M_A its time integral. Both ‖S_x ψ‖ and ‖φ_r(x) C_x ψ‖ are at most C(r^(-1)+r^(-1/2)√E), by boundedness of sine and cosine, independence of the fields and the free creation and annihilation estimates. Also

    ∫_A ‖b(l)ψ‖ dl ≤ C L √E_A,

and likewise for a. With |u|,|v|≤C L^(-1/2) and h integrable, the last two commutator terms together therefore cost at most

    C L^(-3/2) (r^(-1) + r^(-1/2)√M) √M_A = o(1)

after time integration. Even the crude full vacuum norm of the smeared field works on these shells.

For B(T)=∫T(k,l)a(k)b(l) dk dl, contraction against b(l)ψ and the creation norm identity give

    |⟨B(T)⟩| ≤ C √(E_A/L) (‖T‖_HS + ‖T‖_op √(E_A/L)).

Indeed the squared norm of the family of a-creations smeared by the columns of T, integrated over l, is bounded by the squared Hilbert–Schmidt norm plus the squared operator norm times the shell occupation. For T=K the norms are O(L^(-1/2)) and O(L^(-2)) by direct integration and the convolution bound. Multiplication by ω_q(k)+ω_φ(l) costs at most C L in both.

Integrate i∂_t⟨B(K)⟩=⟨[B(K),H]⟩ against g and move the time derivative onto g. The derivative and free terms together are bounded by

    C (√M_A + L^(-2) M_A).

They must balance the nonzero source up to o(1), hence M_A≥c₀>0 on each shell. Summation proves the claim.

## Domain check

For fixed r the argument applies to weak Schrödinger solutions in the free interaction picture with finite integrated energy. In that picture the right side V(t)ψ(t) is integrable since V is bounded from the number form domain to Hilbert space at fixed r. For the pair equation first insert P_n=f((N+1)/n) on both sides of B, with total particle number N and smooth compact f equal to one near zero. The truncated pair and its free commutator are bounded. In the interaction picture their free time dependence is differentiable in norm by the compact shell support. Thus the bounded test has the asserted weak derivative.

To remove the cutoff put D=N+1. The form [N,V] is bounded between number form vectors by C_r ‖√D ξ‖ ‖√D ζ‖. Conjugating N by either Weyl exponential in the sine adds a linear field and a constant. The linear field times φ_r satisfies this form bound by putting one field on each side, and [N,φ_r] is linear. Fourier inversion of f and integration along number rotations therefore give the same bound for [P_n,V] with an extra factor 1/n. In the cutoff error terms, ‖√D B P_n ψ‖/n and its B† counterpart tend to zero, dominated by C_K ‖√D ψ‖. This follows sector by sector since the pair operators cost at most C_K D and shift number by two. The remaining commutator forms converge by number form continuity at fixed r, using the displayed estimates. Positive masses ensure ⟨D⟩ is integrable. This justifies removing the cutoff without assuming a second energy moment.

**Scope.** A linear current q_r gives the same obstruction by setting C_x=1 and using the field norm bound for S_x. A prescribed classical source or independent global label lacks the double commutator. Additional control dynamics acting on these shells could alter the pair equation. The calculation leaves open whether such dynamics can cancel the pair source at bounded total cost, or whether a pulse with shrinking or rapidly changing envelope can retain a useful displacement.
