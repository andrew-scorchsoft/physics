# D100 independent calculation — rescuing one surviving particle

I used the registry question alone, before seeing the other D100 work. This calculation gives a sharp answer for **algebraic access** to one smooth packet. Its lower bound applies to causal protocols confined to the same diamond. The upper bound assumes one can address a whole oscillator in that diamond. It does not establish a causal implementation.

## Test that could kill the argument

Try to break a bound based on the probability that either particle escapes. A decoder can recognise one local particle as an unambiguous sign of the excited logical state. This works to leading order for population. A measurement outside the diamond still bounds the coherence.

## Precise statement

In three spatial dimensions take $m>0$, $\hbar=c=1$, the one-particle space $L^2(d^3x)$ in the position representation of the annihilation operators, $\omega=(m^2-\Delta)^{1/2}$ and $H=d\Gamma(\omega)$ with vacuum energy zero. Fix the real normalised Schwartz function

$$
 f(x)=N m^{3/2}\exp\{-[1+m^2|x|^2]^{1/6}\},\qquad
 q(R)=\int_{|x|>R}|f(x)|^2\,d^3x.
$$

Use the code $|0_L\rangle=\Omega$, $|1_L\rangle=|2_f\rangle=a^\dagger(f)^2\Omega/\sqrt2$. Target the identity channel from this code to a two-level probe. Discard the field and all other systems. The error is the worst output trace distance (half the trace norm), on pure qubit inputs or including an arbitrary reference. The two choices give the same leading term.

**PROVED within this access model.** Allow unitaries on the probe, independent ancillas and the local field algebra of $|t|+|x|<R$. The lower bound only needs the dilation to commute with exterior observables at $t=0$. The infimum error satisfies

$$
 \epsilon_*(R)=\tfrac12 q(R)[1+o(1)].
$$

The explicit upper bound uses a bounded generator and uniformly bounded mean free energy during the gate. This assumes a fixed finite energy allowance large enough for the construction. No implementation cost for distributed controls is included.

Writing $y=(mR)^{1/3}$, radial integration gives

$$
 q(R)=12\pi N^2\int_y^\infty s^8 e^{-2(1+s^6)^{1/6}}\,ds
     \sim 6\pi N^2 y^8 e^{-2y}.
$$

Indeed $(1+s^6)^{1/6}=s+O(s^{-5})$, and integration by parts gives the leading term. For $L=\log(1/\epsilon)$ the least algebraic radius satisfies

$$
 (mR_*(\epsilon))^{1/3}
 =\tfrac12\big[L+8\log L+\log(3\pi N^2/2^8)\big]+o(1).
$$

Bracket the expression for $y$ by any fixed $\pm\eta$ and use monotonicity to justify the inversion. In particular $R_*\sim L^3/(8m)$. This scale depends on the chosen tail.

## Interior and exterior oscillators

A spatial cutoff of an annihilation wave function need not give a local field observable. We control the distinction as follows.

Take $d=m^{-1}(mR)^{1/2}$. For each fixed $j$, $q(R+jd)/q(R)\to1$, whereas $q(2R)/q(R)\to0$. For an interior mode use the normalised product of $f$ with a smooth cutoff equal to one up to $R-3d$ and zero from $R-2d$ outwards. For an exterior mode use a cutoff supported between $R+2d$ and $2R$, equal to one from $R+3d$ to $2R-d$. Use fixed smooth transition profiles scaled to width $d$, with values in $[0,1]$. Denote either normalised mode by $g$, and put $c=\langle g,f\rangle$. Then

$$
 1-c_{\rm in}^2=q(R)[1+o(1)],\qquad
 c_{\rm out}^2=q(R)[1+o(1)].
$$

For the first relation, the transition shell has weight $o(q)$, so both the unnormalised overlap and squared norm are $1-q+o(q)$. For the second both are $q+o(q)$. Both families have uniformly bounded $H^2$ norms. For the exterior family the first two derivatives of $f$ there are bounded by constants times $f$, and the squared normalising denominator is asymptotic to $q$.

For real test functions use $\phi(F)=[a(\omega^{-1/2}F)+a^\dagger(\omega^{-1/2}F)]/\sqrt2$ and $\pi(G)=i[a^\dagger(\omega^{1/2}G)-a(\omega^{1/2}G)]/\sqrt2$. Start with $F_0=\omega^{1/2}g$, $G_0=\omega^{-1/2}g$. Multiply both by a second smooth cutoff equal to one on the $d$-neighbourhood of the radial support interval of $g$, vanishing outside its $3d/2$-neighbourhood. This keeps the smears strictly on the chosen side of $R$. Divide both by the positive square root of their new mutual inner product to obtain $F,G$ with $\langle F,G\rangle=1$.

For $A=m^2-\Delta$ use $F_0=A^{-3/4}Ag$, $G_0=A^{-1/4}g$. The kernel of $A^{-s}$ for $s>0$ is the integral of

$$
 \frac{t^{s-1}}{\Gamma(s)} e^{-m^2t}(4\pi t)^{-3/2}e^{-|x|^2/(4t)}
$$

over $t>0$. On $|x|\ge d$, splitting the Gaussian exponent in half and using $m^2t/2+d^2/(8t)\ge md/2$ bounds its tail in $L^1$ by $C_{s,m}e^{-md/2}$. Young's inequality gives the same decay in $L^2$ for $F_0$ outside the buffer and in $H^1$ for $G_0$ there by moving the derivative onto $g$. The cutoff derivative is uniformly bounded. The inner product before rescaling differs from one by $O(e^{-md/2})$. The errors in $F$ and $G$ remain of this order in $L^2$ and $H^1$, respectively.

Consequently the local canonical oscillator

$$
 b=\frac{\phi(F)+i\pi(G)}{\sqrt2}=a(u)+a^\dagger(v),\quad
 u,v=\tfrac12(\omega^{-1/2}F\mathbin{\pm}\omega^{1/2}G)
$$

has $[b,b^\dagger]=1$ and

$$
 \|\sqrt\omega(u-g)\|+\|\sqrt\omega v\|\le\delta_R,
 \qquad \delta_R=Ce^{-md/2}=o(q^k)\quad(k>0\text{ fixed}).
$$

The regular canonical pair acts as an oscillator with a multiplicity space. Its Weyl operators are local by construction, hence so are the oscillator matrix units and number projections $P_n$ in the von Neumann algebra they generate.

## Exterior constraint on coherence

For exterior $b$ let $E=1-P_0$. Write $p_j=\langle j_L|E|j_L\rangle$. Then

$$
 p_0\le\|b\Omega\|^2=O(\delta_R^2),\qquad
 p_1=1-(1-c_{\rm out}^2)^2+O(\delta_R)=2q+o(q).
$$

To check the second estimate, $b^\dagger b-a^\dagger(g)a(g)$ has norm $O(\delta_R)$ as a map from sectors of total particle number at most two to Fock space. Expand the products and use the creation and annihilation bounds on finite sectors, with $m>0$. On a unit vector $\psi$ in those sectors of definite $g$-occupation $n$, the unit spectral gap gives $\|(1-P_n)\psi\|\le\|(b^\dagger b-n)\psi\|=O(\delta_R)$. Decomposing $f=cg+\sqrt{1-c^2}\,h$ with $h\perp g$ gives binomial probabilities for the three occupations, proving the estimate.

Let $\Psi_j$ be pure dilated outputs, retaining every discarded degree of freedom. The output probability of $E$ is still $p_j$ by commutation. For probe channel $\Lambda$, insert $E$ and $1-E$ around the probe matrix unit between $\Psi_1$ and $\Psi_0$ and apply Cauchy–Schwarz separately. This gives

$$
 |\lambda|=|\langle0|\Lambda(|0_L\rangle\langle1_L|)|1\rangle|
 \le\sqrt{p_0p_1}+\sqrt{(1-p_0)(1-p_1)}
 =1-q+o(q).
$$

For each input $(|0_L\rangle+e^{i\theta}|1_L\rangle)/\sqrt2$ the output off-diagonal element differs from $e^{-i\theta}/2$ by at most $\epsilon$ because the error matrix is traceless and Hermitian. Average after multiplication by $e^{i\theta}$ to get $|1-\lambda|\le2\epsilon$. Thus $\epsilon\ge q/2+o(q)$ even without a reference. The argument needs no bound on device energy.

## Decoder that attains the coefficient

First calculate as if the accessible oscillator were $a(g_{\rm in})$. Start the probe in $|0\rangle$. Exchange $|2,0\rangle$ with $|0,1\rangle$, and $|1,0\rangle$ with $|1,1\rangle$, acting identically elsewhere. The labels are mode occupation and probe value. Write $s^2=1-c_{\rm in}^2$ and $c=c_{\rm in}$. The vacuum is unchanged and the pair becomes

$$
 c^2\Omega|1\rangle+\sqrt2 cs |1_g1_h\rangle|1\rangle
 +s^2 |2_h\rangle|0\rangle.
$$

The reduced channel multiplies the coherence by $c^2$ and transfers only $s^4$ of the excited population to the ground state. Its difference from the identity is the sum of $(s^2/2)(Z\rho Z-\rho)$ and $s^4\rho_{11}(|0\rangle\langle0|-|1\rangle\langle1|)$. With a reference $\rho_{11}$ is the corresponding positive block. The trace distance is at most $s^2/2+s^4$ in both cases.

Implement the same exchanges in the true interior oscillator $b$. The difference of the dilated outputs on the code has norm $O(\delta_R)$ uniformly, including a reference. The occupation estimate handles the vacuum, one-survivor and two-lost components since the exchanges on those initial probe-zero states act as the identity or a flip without changing occupation. For the local pair the lowering matrix unit is $P_0 b^2/\sqrt2$. On $|2_g\rangle$ this yields $\Omega+O(\delta_R)$ in norm, because $b^2-a(g)^2$ is $O(\delta_R)$ on the two-particle sector and $P_0\Omega=\Omega+O(\delta_R)$. The component outside $P_2$ costs $O(\delta_R)$ as before. Linearity on the two logical basis vectors gives the uniform estimate. Contractivity upon discarding the field finishes the upper bound.

## Energy and causal scope

Denote the two exchanges together by the self-adjoint involution $S$. A unit-duration gate uses $K=\pi(I-S)/2$ with $\|K\|\le\pi$. Throughout $U_t=e^{-itK}$, both $[b,U_t]$ and $[b^\dagger,U_t]$ have bounded norm uniformly in $R,t$, since $U_t-I$ involves just the first three occupation levels. In momentum space the identity

$$
 [a(k),U_t]=u(k)[b,U_t]-v(k)[b^\dagger,U_t]
$$

uses the momentum coefficients defined by $[a(k),b^\dagger]=u(k)$ and $[a(k),b]=v(k)$. Subtracting the indicated combination leaves a linear field commuting with both quadratures. Equivalently one can check the identity on their Weyl operators and then on finite oscillator matrix units by integrating the Weyl operators against their Schwartz matrix coefficients. Thus, as a quadratic form estimate using $\int\omega(k)\|a(k)\psi\|^2 dk=\langle H\rangle_\psi$,

$$
 \|H^{1/2}U_t\psi\|\le
 \|H^{1/2}\psi\|+C(\|\sqrt\omega u\|+\|\sqrt\omega v\|)\|\psi\|.
$$

The right hand side is uniformly bounded on the code by the estimates above. A fixed finite probe Hamiltonian also has bounded expectation. This is an interaction-picture energy estimate. A bounded logical Hamiltonian acting across the whole smear need not decompose into a finite-speed network with the same energy bound.

## What remains open

Can a causal network of specified local interactions and propagating probes attain the same $q(R)/2$ error with an independent energy bound per device and all required field interactions inside the diamond? If the readout must occur at the future tip, its timing also needs to be included. The calculation gives no such construction. A second open issue for this argument is a packet whose tail changes substantially on the buffer width needed for the massive kernels. The relative error estimate used here then fails. No laboratory prediction or claim of priority follows from this calculation.
