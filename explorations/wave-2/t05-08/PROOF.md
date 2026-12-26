# Proofs

Written by one AI agent on 26 December 2026. **No referee or specialist has checked them yet.**

`P_A` and `P_B` are the momenta of two quantum bodies along one direction. Each "body" can be a whole cloud of particles, with `P_A` its total momentum. hbar is kept.

## 0. Setting

**Classical carrier.** Next to A and B there may be a classical system with states z, for example a classical gravitational field. It carries momentum `pi(z)`. The total is `T = P_A + P_B + pi(z)`. With no carrier, drop pi.

**Evolution.** Over any time interval, the joint evolution is a completely positive, probability-preserving map, with branch operators `K_{i,z',z}` taking z to z'. Nothing assumes it's Markovian: the memory can sit in z, and only the start and the end matter. In the Heisenberg picture

E*(O)(z) = sum over i, z' of `K^dagger O(z') K`.

**Hypothesis S (no entangling).** Every branch operator is a product, `K = A_i x B_i`. All local operations steered by classical messages are of this kind. In finite dimensions S is the same as "creates no entanglement between A and B, even when each holds extra quantum systems". (Apply the map to maximally entangled pairs on each side. If the output is separable, its decomposition gives the product operators.) In infinite dimensions we assume S directly.

**Exact conservation** means that the full probability distribution of T never changes, whatever the state. That is `E*(exp(isT)) = exp(isT)` for all real s. Conserving only the average of T is much weaker, and isn't enough below.

**Symmetry isn't conservation.** A theory can treat all places alike and still leak momentum. Random kicks `exp(ikR)` on the centre of mass R do this.

## 1. Exact conservation, any time, any memory

**Theorem 1.** Assume S and exact conservation. Then for every bounded function f, the operator `E*(f(P_A))(z)` commutes with `P_A` and with `P_B`. So the probability distribution of A's final momentum doesn't change if A or B starts somewhere else. This holds even relative to the classical field, whose starting state z is held fixed.

*Proof.* Write `U_s = exp(isT)`. This is unitary for each z, and `E*(U_s) = U_s`. So

sum of `(K U_s - U_s K)^dagger (K U_s - U_s K)` = 1 - 1 - 1 + 1 = 0.

Hence every branch operator obeys `K exp(is[P_A + P_B + pi(z)]) = exp(is[P_A + P_B + pi(z')]) K`. Put `A(s) = exp(-isP_A) A exp(isP_A)`, and B(s) likewise. The condition says

`A(s) x B(s) = exp(is[pi(z') - pi(z)]) A x B`.

Two non-zero products are equal only if the factors are proportional, so `A(s) = c(s) A`. Conjugation keeps the norm, so |c(s)| = 1. So `A^dagger f(P_A) A` is unchanged when conjugated by `exp(isP_A)`. The same goes for `B^dagger B` and `P_B`. Sum over branches. ∎

**Corollary 1.1.** Exact momentum conservation plus S rules out any force that depends on distance, Newton's included, for any memory, any number of bodies split in two groups, and any classical field that carries momentum.

**Momentum can still be handed over.** Take `K = exp(iqx_A)` while the field jumps from momentum p to p - hbar q. The total is exactly conserved and A does gain momentum. But the push is the same everywhere.

**Extra systems matter in the definition.** Swapping two particles creates no entanglement when neither holds an extra system, yet it isn't of the form S. That's why S is stated with extra systems allowed.

## 2. Markovian and position-diagonal: a complete classification

Here we don't need extra systems, only product states of A and B.

Let `rho(x; y)`, with `x = (x_A, x_B)`, evolve by `d rho/dt = Phi(x; y) rho(x; y)`, with Phi continuous, plus any Hamiltonian that acts on A and B separately, such as kinetic energy. The first part is the general completely positive "position-diagonal" case: Phi is conditionally positive definite and vanishes at x = y. Local Hamiltonians are assumed regular enough that short-time expansion works on smooth, compactly supported test functions.

**Theorem 2.** Suppose the total momentum is exactly conserved. Then `Phi(x; y) = f(x_A - x_B, y_A - y_B)`, and these are equivalent:

- (a) no product state ever becomes entangled;
- (b) `f(r, r') = g(r - r')`.

In case (b) the position part is a random mixture of equal and opposite kicks, and the mean force is the same at every distance. So every distance-dependent force entangles some product state.

*Proof.*

*Form of Phi.* As in Theorem 1, exact conservation lets us shift x and y separately by common translations. So Phi depends only on `r = x_A - x_B` and `r' = y_A - y_B`.

*(b) implies (a).* f is conditionally positive definite, so g is the exponent of a random walk with stationary steps (Levy-Khinchine). Its jumps are `exp(ikx_A) exp(-ikx_B)`: products of local unitaries chosen at random. Combining these with local Hamiltonians (Trotter) gives only local operations with shared randomness.

*(a) implies (b), step 1.* Partial transposition swaps x_B with y_B. It turns Phi into `Q(x; y) = f(x_A - y_B, y_A - x_B)`. We show (a) forces Q to be conditionally positive: `q(c) = sum c_i* c_j Q(X_i; X_j) >= 0` whenever the c_i add up to 0. Suppose q(c) < 0 for some points X_i. Take a product state whose wavefunction `psi = a x b` never vanishes, such as Gaussians. Let `psi~ = a x b*`, and let chi be the sum of `c_i` times narrow bumps of unit integral at X_i, divided by the complex conjugate of `psi~`. Then `<chi, psi~>` is the conjugate of the sum of the c_i, which is 0. Then at time t

`<chi| rho^PT(t) |chi> = t (q(c) + small) + o(t)`.

The zeroth-order term vanishes because `<chi, psi~> = 0`. Local Hamiltonians vanish at first order for the same reason: each of their terms has one factor `<chi, psi~>` or its conjugate. So the partial transpose goes negative and the state is entangled, against (a).

*Step 2.* Take `X = (x_A, x_B)` and `Y = (x_A + s, x_B - s)`. Then `Q(X;X) = Q(Y;Y) = Q(X;Y) = 0`, because each compares equal relative positions. So c = (1, -1) on X, Y gives q(c) = 0. For a conditionally positive form, such a c is orthogonal to every other zero-sum vector (Cauchy-Schwarz). Testing against Z - X gives `Q(X;Z) = Q(Y;Z)` for all Z. Written out: `f(x_A - z_B, z_A - x_B) = f(x_A - z_B + s, z_A - x_B + s)` for all s. That's (b).

*Force.* The mean force on A is a derivative of f at r' = r, which for (b) is a constant. ∎

**Corollary 2.1 (interferometer form).** Drop exact conservation. Let the potential be V(r), let the noise be any position-diagonal Markovian noise that adds no force (so Phi is `-(i/hbar)(V(r) - V(r'))` plus a real part), and suppose no product state becomes entangled. Define two decoherence rates (each rate Gamma means coherence falls like exp(-Gamma t)):

- `Gamma_pair(s)`: superpose the whole pair with a copy moved rigidly by s, keeping the separation at r + s;
- `Gamma_A(a)`: superpose A at two places a apart, with B in one place.

Then **`Gamma_pair(s) Gamma_A(a) >= omega^2 / 4`**, with `hbar omega = V(r+a+s) - V(r+a) - V(r+s) + V(r)`.

Placement: B sits at 0 and A at r for `Gamma_A`, moving to r + a. For `Gamma_pair`, the pair goes from (r, -s) to (r + s, 0).

*Proof.* Use Q as in step 1 at O = (r, 0), P = (r + s, -s), R = (r + a, 0). The form gives `2 Gamma_pair(s)` on O - P and `2 Gamma_A(a)` on O - R. The imaginary part of the cross term is omega, up to sign. Cauchy-Schwarz gives `omega^2 <= 4 Gamma_pair Gamma_A`. ∎

## 3. Approximate conservation, any time, any memory

**Definitions.** Let G = E*(P_A). The mean impulse on A is `g = G - P_A`, and the mean leak in the total is `m = E*(T) - T`. For an operator X, the mean-square change is

`D(X, X) = E*(X^2) - E*(X) X - X E*(X) + X^2` = sum of `[X, K]^dagger [X, K]`,

where [X, K] means `X(z') K - K X(z)`. For a product state, write

- `Var(dP_A)` = <D(P_A, P_A)> - <g>^2;
- `Var(dT)` = <D(T, T)> - <m>^2.

These are the variances of the change in P_A and in T, defined with the usual symmetric ordering. In the Markovian limit they're the ordinary diffusion rates times t. Write `d_A O = (i/hbar)[P_A, O]`, so <d_A g> is how fast the mean impulse changes when A's starting packet is moved. Likewise d_B.

**Theorem 3.** Assume S and finite second moments, with the derivatives below existing. For any product input state, and any z,

**`Var(dP_A) Var(dT) >= (hbar^2/4) ( |<d_A g> - <d_A m>| + |<d_B g>| )^2`.**

It also holds for separable inputs, by averaging.

*Proof.* For a completely positive unital map F and operators X, Y, the form `D_F(X, Y) = F(X^dagger Y) - F(X^dagger) Y - X^dagger F(Y) + X^dagger Y` is positive, so in any state |<D_F(X,Y)>|^2 <= <D_F(X,X)><D_F(Y,Y)>.

*First use, F = E\*.* P_A and T commute, so

`D(P_A, T) - D(T, P_A) = [T, G] + [E*(T), P_A] = -i hbar (d_A g + d_B g - d_A m)`.

Here pi drops out, because a classical momentum commutes with everything. This is where "classical" is used.

*Second use, the partial transpose.* Let t be transposition on B. By S, the map `F = t E* t` is completely positive too: replace each B_i by its complex conjugate. Put `W = P_A + P_B^t + pi`, the transpose of T. The operators P_A, P_B and pi commute, and t reverses the order of B-operators, so

- `D_F(P_A, P_A) = t(D(P_A, P_A))` and `D_F(W, W) = t(D(T, T))`;
- `D_F(P_A, W) - D_F(W, P_A) = t([P_A, G] - [P_B, G] + [E*(T), P_A]) = -i hbar t(d_A g - d_B g - d_A m)`.

A product state stays a state under t, so take its transpose as the state. Expectation values of t(O) become those of O.

*Removing means.* Replacing [X, K] by [X, K] - cK, with real c = <g> or <m>, turns each mean square into a variance. The imaginary part of the cross term doesn't change, because g and m are self-adjoint.

*Combine.* Twice the imaginary part of the cross term is at most twice the root of the product. So `Var(dP_A) Var(dT) >= (hbar^2/4) |<d_A g - d_A m> ± <d_B g>|^2` for both signs. The larger of the two is the claim.

*Mixtures.* The root of a product of averages is at least the average of the roots, and variances only grow on mixing. ∎

**Corollary 3.1 (two bodies, no carrier).** If the average rules don't depend on where the pair is and average total momentum is conserved, then d_B g = -d_A g and m = 0. So

**`Var(dP_A) Var(dT) >= hbar^2 <d_A g>^2`.**

For a Markovian Newtonian pair, `<d_A g>` = K t with `K = 2 G m_A m_B / d^3` along the line joining them, and **`D_A D_T >= (hbar K)^2`**. Here D is the growth rate of momentum variance, which equals the two-sided white force-noise spectrum. Across the line, use K/2 in place of K.

**Corollary 3.2 (field with its own momentum).** With a classical carrier, a push on A that depends on A's place relative to the field already gives `Var(dP_A) Var(dT) >= (hbar^2/4) <d_A g>^2`, if the total is conserved on average. A classical field that keeps the books on average can't keep them exactly.

**Corollary 3.3 (Kafri-Taylor without the Markov assumption).** The same two steps with P_B in place of T give

`Var(dP_A) Var(dP_B) >= (hbar^2/4) ( |<d_B g_A>| + |<d_A g_B>| )^2`,

which is `hbar^2 <d_A g>^2` when action equals reaction on average.

**Rotations.** Replace momentum by angular momentum about an axis, and distance by angle. The proof is unchanged where the derivatives exist.

## 4. The bound can't be improved

**Proposition 4.** For linear forces, the bound `D_A D_T >= (hbar K)^2` is approached as closely as you like by an explicit local model.

*Proof.* Set hbar = 1. Measure each x_j weakly, giving momentum back-action at rate k and an estimate with noise 1/(4k). Use the estimate from j to push the other mass by -K y_j **and mass j itself by +K y_j**, so each result causes an equal and opposite pair of pushes. A local quadratic Hamiltonian removes any unwanted self-force. The pushes cancel in the total, so only back-action is left:

- `D_T = 2k`;
- `D_A = k + K^2/(2k)`.

The product is K^2 + 2k^2, which tends to K^2 as k goes to 0. ∎

**So there's no floor on momentum violation alone.** It can be made as small as you like, but only by making each mass jitter without limit.

## 5. What is and isn't covered by earlier work

For Markovian quadratic noise, 2603.26075 (necessity) and 2605.26215 eq. (11) (sufficiency) already give `D_A D_B - D_AB^2 >= (hbar K)^2`. Since `D_A D_T - (D_A + D_AB)^2 = D_A D_B - D_AB^2`, the Markovian bound in Corollary 3.1 follows in one line. Theorems 1 and 3 and the classification in Theorem 2 don't follow from that. The mathematical tools are standard: Theorem 1 is close in spirit to the Wigner-Araki-Yanase theorem.
