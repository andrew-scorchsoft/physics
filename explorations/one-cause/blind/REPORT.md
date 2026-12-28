# When does Lorentz-invariant randomness blow up? A blind attempt

This was worked out from scratch, without reading the rest of the repo and without a literature search. Results named as known are recalled from memory and need checking against sources. No one has refereed the proofs. PROVED here means that a written proof is given below.

Scripts: `checks.py`, output in `checks_output.txt` (one core, about 30 seconds).

## Plain-English summary

**The one cause.** A boost can push anything to a speed as near to light as you like, and there is infinitely much room to do so. If randomness has no preferred frame, the total amount of it reaching a point, or shaking the vacuum, is therefore either exactly zero or infinite. It can't be a finite non-zero number. That one line explains the infinite particle production from the vacuum and the infinite mean square for a uniform wave. **Most of the "one theorem" is that line**, plus the remark that a non-zero average response forces some randomness.

**What isn't in that line:**

1. *There is no safe level of noise.* A signal from one point has a finite mean square at each finite time, but it always ends up growing exponentially, however weak the noise. In ordinary random media, weak noise is harmless. We get the exact rate. For weak noise of strength g it is a power, g^(1/(d-1)), in two or more space dimensions, but only e^(-c/g) in one.
2. *Partial quantum cancellation doesn't help.* If you add up media with complex weights, the growth goes away only if the forward and backward histories share no medium at all. Sharing 5% still gives exponential growth.
3. *Spin or other finite sets of indices don't help.* The cancellations that boosts might allow between components never work. The carrier must remember a velocity, which needs infinitely many components.
4. *The classical and quantum cases aren't the same under a finite age.* A finite age makes the classical case finite. It doesn't do so for the quantum case in two or more space dimensions.
5. *Expansion brings back a safe level.* In an expanding de Sitter patch with rate H, noise is harmless below a threshold. For weak noise, that is when the flat-space growth rate is below ((d-1)!)^(1/(d-1)) H.

**The quantum loophole is real, and is ordinary physics.** Noise that can only take energy out, as from a bath in its own vacuum, has a non-zero response and makes nothing. It needs memory. A memoryless law can't do it.

**A counterexample that limits the claim.** "Zero or infinite" is false for events that look the same in every frame. Pair creation in a constant electric field in one space dimension, bubble nucleation, and the scattering of points itself all have finite rates.

Whether amenability matters: not for zero-or-infinite, which needs only one boost direction. It matters for rates, for typical behaviour, and for item T9 below.

## 1. Set-up

D = d+1, L = the connected Lorentz group, tau = proper time, rho = density of points. Omega_(d-1) is the area of the unit sphere in d dimensions (2 for d=1, 4 pi for d=3). H^d is the space of unit future timelike vectors.

An invariant function kappa(z) = k(tau) on the forward cone has Laplace transform

    khat(M) = int kappa(z) e^(-p.z) d^Dz = int tau^d k(tau) F_d(M tau) dtau,   p timelike, p^2 = M^2,
    F_d(x) = int over H^d of e^(-x cosh eta) = 2 (2 pi)^((d-1)/2) x^(-(d-1)/2) K_((d-1)/2)(x).

**Setting (a).** Points Pi are Poisson. A unit kick at 0 gives the response at x

    G(x,0) = sum over chains 0 < y1 < ... < yn < x (yi in Pi, n >= 0) of w(x,yn) ... w(y1,0).

*Class A:* given Pi, the weights of different ordered pairs are independent, with mean f(x-y) and mean square g(x-y) >= |f|^2. Both are invariant and bounded by C e^(c tau). Weights may be complex. The average response is Gbar = R = f + rho f*f + ...

**Setting (b).** (box + m^2 + Sigma_ret) phi = xi with m > 0 and invariant noise <xi(x) xi(y)> with Fourier transform W(k) >= 0. For timelike k, W = W_+(k^2) at positive energy and W_-(k^2) at negative energy. Consistency of the commutators fixes the difference from the average response:

    W_+(s) - W_-(s) = Gamma(s),   the dissipative part of Sigma_ret.    (floor-b)

Hence W_+ + W_- >= |Gamma|. A classical force has W_+ = W_-, so Gamma = 0. The number of quanta made per unit volume and time, at lowest order in the coupling (exact for a classical force), is

    r = W_-(m^2) m^(d-1) Vol(H^d) / (2 (2 pi)^d).

*Class B:* this law, with W_- continuous near s = m^2 and no background field.

## 2. The theorem

### T1. Zero or infinity, for any finite set of components. PROVED

Let V, V' be finite-dimensional representations of L (or its double cover) on which boosts are diagonalisable with real weights. That is automatic for d >= 2, and holds for tensors and spinors in d = 1. Let N be a measure on R^D whose values N(E) are linear maps taking positive matrices on V to positive matrices on V'. Suppose it is covariant: N(aE)(aSa\*) = a N(E)(S) a\*. **If N(R^D) is finite, N is concentrated at z = 0.**

*Proof.* Take the boosts a_s along one axis. On V they are diagonalisable with weights e^(mu s); let S_mu be a positive matrix that is the identity on the weight-mu space V_mu and zero on the others. Boosts can be taken Hermitian, so a_s S_mu a_s\* = e^(2 mu s) S_mu.

- A = N(R^D) is covariant, so A(S_mu) has weight 2 mu. Its diagonal block (nu,nu) has weight 2 nu, so it vanishes unless nu = mu. A positive matrix with a zero diagonal block has zero off-diagonal blocks there. So A(S_mu) lives on V'_mu.
- 0 <= N(E)(S_mu) <= A(S_mu), so N(E)(S_mu) also lives on V'_mu. Then m(E) = tr N(E)(S_mu) obeys m(a_s E) = e^(-2 mu s) e^(2 mu s) m(E) = m(E).
- So m is a finite measure invariant under the boosts. Every point with (z0,z1) not (0,0) goes to infinity under them, so by Poincare recurrence m lives on {z0 = z1 = 0}.
- Add up over mu: N(E)(1) = 0 for every E that misses that set, and by positivity N(E) = 0. Repeat for every boost axis. The sets meet only at 0. QED

With V = V' = C this is the "one line". With components it isn't immediate, because boost factors in the matrix elements could have made one component's integral converge.

### T2. The combined theorem. PROVED (within classes A and B)

Define the **fluctuation budget**:

- (a) B = rho int kappa, with kappa = |R|^2 + (g - |f|^2): the mean-square passed on, in total, by one point.
- (b) B = r, the mean number of quanta made per unit volume and time.

Then:

1. **B is 0 or infinity**, in both.
2. **Floor.** (a) kappa >= |Gbar|^2 at every separation, so B is infinite if the average response is non-zero. (b) W_- >= max(0, -Gamma), so B is infinite if Gamma(m^2) < 0. If the law is memoryless, so that W doesn't depend on k0 in some frame, then W is a constant, W_+ = W_-, Gamma = 0, and B is infinite unless W = 0.
3. **Consequence.** (b) The production rate itself is infinite. (a) A uniform input gives an infinite mean square at the first step. A point kick has a finite mean square S(tau) which grows exponentially, at rate exactly M\*. If kappa itself grows slower than every exponential (true for any ordinary decaying or oscillating average response), M\* is the unique root of

       rho khat(M*) = 1,   M* > 0.

   There is no threshold.

*Proof of 1.* T1 on R^D: in (a) apply it to kappa(z)dz, in (b) to W_- times the invariant measure on the mass shell, which doesn't contain 0.

*Proof of 2.* (a) is the formula for kappa, proved next. (b) is (floor-b) with W >= 0. For the memoryless case, W is a function of k0^2 - k^2 (and the sign of k0 if timelike) that is independent of k0 at fixed k. Fixing k and letting k0 range over the reals gives one constant for every k^2 >= -|k|^2 and both signs of k0. Let |k| grow.

*Proof of 3(a).* E|G|^2 is a sum over pairs of chains. Their shared points form a chain c1 < ... < cj. Between two neighbouring shared points, either both chains go direct, by the same step, giving g, or they are different and share nothing, giving |R|^2 - |f|^2 after averaging over the points (multivariate Mecke formula, independent weights). So each gap gives kappa, and

    S = E|G|^2 = kappa + rho kappa*S.     (renewal)

Everything converges absolutely. |f|^(\*n)(x) <= C^n e^(c tau) times the volume of n-step chains, because tau(x) >= the sum of the taus along a chain. The chain volumes sum to at most an exponential, so khat(M) is finite for large M. If kappa grows slower than every exponential, khat(M) is finite for every M > 0. It is strictly decreasing and continuous, tends to 0 as M grows, and tends to infinity as M falls to 0, because int kappa is infinite by part 1. So M\* > 0 exists and is unique. (If instead kappa grows at some exponential rate a > 0, then S >= kappa grows at least that fast, and M\* is the larger of a and the root, if there is one.) Taking transforms, Shat = khat/(1 - rho khat) for M > M\*, and Shat diverges as M falls to M\*. If S <= C e^(a tau) for large tau with a < M\*, Shat(M\*) would be finite, a contradiction. If S exceeded e^(a tau) with a > M\* for all large tau, Shat would diverge above M\*, a contradiction. So M\* is the exponential rate (limsup, ignoring sets of measure zero). QED

*Sharper (PROVED if khat is finite just below M\*, by the classical renewal theorem):* int d^dx E|G(t,x)|^2 tends to const times e^(M\* t), in every frame, since it obeys the one-dimensional version of (renewal). *Pointwise asymptotics:* S(tau) ~ C G_tach(tau), where G_tach is the retarded solution for mass^2 = -M\*^2 and C = 2M\*/(-rho^2 khat'(M\*)). NUMERICAL.

**Numerical test of (renewal).** d=1, f = -m^2/(2 rho), m = 1.5, rho = 1, so R = f J0(m tau) and M\* = 0.8143. Average of 20,000 random media, against the pole formula with nothing fitted:

| tau | mean response | f J0 | E G^2 | pole formula | median G^2 |
|---|---|---|---|---|---|
| 4 | -0.181 +- 0.014 | -0.169 | 3.80 +- 0.09 | 3.74 | 0.87 |
| 6 | 0.100 +- 0.027 | 0.102 | 14.7 +- 0.4 | 15.3 | 2.1 |
| 8 | -0.041 +- 0.059 | -0.054 | 68.5 +- 2.1 | 66.8 | 7.7 |
| 10 | 0.02 +- 0.12 | 0.016 | 308 +- 11 | 303 | 28.7 |

In d=3, with zero-mean weights, M\* = 0.753: measured 0.0457 +- 0.0007 and 0.0750 +- 0.0009 at tau = 5 and 6, formula 0.0453 and 0.0749. The median grows too, but in d=1 it is well below the mean. A growing mean square doesn't prove that typical media grow, and we haven't proved it.

**White-noise version. PROVED** from the standard second-moment equation for (box + m^2) phi = gamma xi phi + J with white xi. In d=1, khat = 1/(2M sqrt(M^2+4m^2)), so M\*^2 = -2m^2 + sqrt(4m^4 + gamma^4/4). For m = 0 this gives E|G|^2 = (1/4) I0(gamma tau/sqrt 2). In d >= 2 khat diverges at the light cone, so the second moment is infinite at once.

### T3. No finite, varying, frame-free field. PROVED

A random field, or a quantum field acting on an invariant vacuum, with finitely many components, covariant under translations and L, and with finite mean square at a point, doesn't vary: phi(x) is the same random variable (or vector) for every x. (Assume joint measurability, or strongly continuous translations.)

*Proof.* The covariance is then a continuous positive-definite function, so by Bochner it is the transform of a finite positive matrix measure in momentum. T1 with trivial input space puts that at k = 0. QED

For quantum fields I believe this is an old result (Wightman, 1960s). It is the cleanest single statement covering (a) and (b): *a non-trivial steady state with finite mean square doesn't exist in either.* Finite quantities need the vacuum part removed, which is just what the escape in section 3 does.

### T4. Rules with memory of the medium. PROVED

Weights may now depend in any way on the points in between.

- *Zero-one law.* Any quantity computed from the whole Poisson medium (with independent marks) that is unchanged by boosts about x is not random at all. *Proof:* approximate an invariant event by one depending on a compact set C off the plane {z0 = z1 = 0}. The volume of C meeting a_s C tends to 0, so the event is nearly independent of itself, hence has probability 0 or 1. So "sum over all points in my past" is constant, infinite or undefined, never finite and random.
- *Floor.* If G(x,0) depends only on points between 0 and x, then Var G >= rho |dGbar/drho|^2 / V(tau), with V the volume between them. *Proof:* Cramer-Rao for the density; the information in a Poisson process is V/rho. (Assume finite variance and that one may differentiate under the average.) So if the average law depends on the density of points at all, it fluctuates.

Growth for every such rule isn't proved. CONJECTURE: it holds whenever adding one far-away point between 0 and x changes the average by roughly R times R. The exact chaos expansion E|G|^2 = sum over n of (rho^n/n!) int |E D^n G|^2 then has the same form as (renewal).

### T5. No norm-preserving frame-free local rule on scattered points. PROVED

If each point passes on total mean square 1, or picks exactly one successor in its future, by a rule that is frame-free in distribution, then the position of the successor has an invariant distribution of total mass 1 on the open cone. T1 forbids it. By T1 it stays forbidden if the point also carries a spinor or tensor. I believe the version without components is known in causal set theory.

*Growth with components.* PROVED if V stays irreducible under rotations (for example a two-component spinor in d=3): khat(p) acting on the identity is then a multiple of the identity, that multiple runs from infinity to 0, and the proof of T2 goes through. In general it is FALSE: see escape E7.

## 3. The escapes

**Class A, if and only if. PROVED.** The mean square stays bounded if and only if f = 0 and g = 0, so there is no law at all. The phases of the weights don't matter, and nor does a zero average: zero-mean weights grow too.

**Class B, if and only if. PROVED.** The production rate is finite if and only if W_-(m^2) = 0. Given the average response, that means *the noise at the mass shell is exactly at its quantum floor and Gamma(m^2) >= 0*. It splits into two:

- **B1. Vacuum bath:** W_- = 0, W_+ = Gamma > 0. Example: phi coupled linearly to a second field in its vacuum, with a continuum of masses starting below m. The field decays and makes nothing. By T2 it must have memory.
- **B2. Silent on shell:** W_+(m^2) = W_-(m^2) = 0. Then the average response has no damping at m, only a shift. Example: xi = (box + m^2) chi with chi an invariant noise, which is only phi relabelled as phi + chi.

Dropping an assumption opens the rest. The list below covers each assumption used in T2, but I don't claim it is complete outside the two classes.

| | Assumption dropped | Setting (a) | Setting (b) |
|---|---|---|---|
| E1 | Forward and backward histories see the same classical medium | Coherent sum: average the amplitude over media, then square. S = \|Gbar\|^2 | B1, the vacuum bath, for heating |
| E2 | Randomness is refreshed from place to place | One random mass for all spacetime: S = average of \|Gbar_m\|^2, which decays | Noise with all its weight at k = 0: one constant random force, no quanta |
| E3 | Noise is not a relabelling | Random phases on the points: G = u(x) ubar(0) Gbar, \|u\| = 1, average \|E u\|^2 Gbar, S = \|Gbar\|^2 | B2 |
| E4 | Positivity | Weights with negative "probability" | Negative-norm states |
| E5 | Exact boost symmetry | Cutoff: a threshold appears | Cutoff: finite rate |
| E6 | Carrier has no velocity | Particle that remembers its momentum | One particle in noise with only spacelike momenta |
| E7 | Every kick can feed itself | One-way chain: species 1 feeds species 2 only, S = kappa and stops | No match: the vacuum fails at the first step |
| E8 | Quanta are free, translations commute | A self-kick at z = 0, which has finite mass | Frame-free events (section 5) |
| E9 | Infinite past | Finite: B(T) grows as a power of T | Doesn't rescue d >= 2 (T8) |
| E10 | Linearity | Saturation, not studied | Same |

**The dictionary.** E2, E3, E4 and E5 match directly. E1 matches in part: both remove energy-raising links between the forward and backward histories, but the bath keeps the energy-lowering ones, while the coherent sum removes all. E7 and E9 have no quantum partner. The floors differ too: |response|^2 in (a), and |response| to the first power in (b). In (b) the floor can be split unevenly between giving and taking energy. A classical medium can't do that, which is why (a) has no B1 *inside* its class.

E3 is thinner than it looks. PROVED from T3: a phase field u that is measurable over continuous spacetime must be one global phase. Independent phases on scattered points are the only kind I found.

### T6. Partial sharing isn't enough. PROVED in class A with fixed weights (g = |f|^2)

Let the forward and backward histories see media sharing a fraction q of their points, the rest being independent. The same proof gives S_q = kappa + q rho kappa\*S_q, so M\* solves q rho khat(M\*) = 1. This is positive for **every** q > 0. NUMERICAL, same d=1 model at tau = 16:

| q | M\* | measured | pole formula |
|---|---|---|---|
| 0.5 | 0.418 | 51 +- 4 | 43 |
| 0.2 | 0.169 | 0.525 +- 0.019 | 0.542 |
| 0.05 | 0.042 | 0.0333 +- 0.0009 | 0.0398 |
| 0 | none | 0.004 (exact) | |

At q = 0.05, M\* tau is only 0.7, so the pole formula hasn't settled yet.

So a sum over media with complex weights escapes only if nothing at all records which medium was there.

### Memory in a classical random potential

- PROVED at lowest order: for (box + m^2 + V) phi = 0 with invariant classical V, pairs come only from timelike momenta of V with |k| >= 2m, and scattering only from spacelike ones. If V has only timelike momenta with 0 < |k| < 2m, neither happens.
- It fails at the next order: differences of two such momenta include spacelike ones. This is an argument, not a proof.
- CONJECTURE: no classical random potential with memory escapes at all orders, except by E2 or E3.

## 4. Numbers

### T7. Weak-noise growth rate. PROVED

Write rho kappa = g k(tau), with k fixed, bounded by a decaying exponential, and I = int tau k dtau finite. As g goes to 0:

    d >= 2:  M* ~ [ (4 pi)^((d-1)/2) Gamma((d-1)/2) I g ]^(1/(d-1))       (d=3: M* ~ sqrt(4 pi I g))
    d = 1:   M* ~ 2 exp(-gamma_E - <ln tau>) exp(-1/(2 g I)),  <ln tau> = int tau ln(tau) k dtau / I

*Proof:* put the small-x form of F_d into g khat = 1. It is (4 pi)^((d-1)/2) Gamma((d-1)/2) x^(-(d-1)) for d >= 2, and 2(ln(2/x) - gamma_E) for d = 1. Dominated convergence does the rest. Checked: the roots agree to 4 or 5 figures at the smallest g tried, in d = 1, 2, 3.

This is where d = 1 is special. It is a matter of volume (linear against exponential in rapidity), so it goes with amenability here but doesn't come from it.

If kappa is not short-ranged, the powers change. For kappa from a massive wave in d=1, M\* is proportional to g.

### Cutoffs, age and expansion

**Boost cutoff Lambda. PROVED (integrals).** The budget becomes B = g V_d(Lambda) int tau^d k, with V_1 = 2 Lambda and V_d ~ Omega_(d-1) e^((d-1) Lambda) / (2^(d-1) (d-1)). A safe level then appears at g_c = 1/(V_d int tau^d k), exponentially small in Lambda for d >= 2. The quantum rate is finite and proportional to V_d: about (E_max/m)^(d-1) in number, one more power in energy. For d >= 2 a fraction 1 - e^(-(d-1)) of the quanta sit within one unit of rapidity of the cutoff, so the answer is all cutoff. For d = 1 that fraction is 1/Lambda.

**Finite age T, classical. PROVED.** For uniform input, B(T) ~ g I Omega_(d-1) T^(d-1)/(d-1) for d >= 2, and 2 g I ln T for d = 1. It passes 1 at T_c ~ ((d-1)!)^(1/(d-1)) / M\* for d >= 2. *Proof:* at proper time tau, age T allows cosh(eta) < T/tau; integrate, and use the duplication formula.

**T8. Finite age T, quantum. PROVED.** Take a classical force with a continuous spectrum W(s) of compact support near m^2 and area A, switched on with a Gaussian profile of length T. The number in mode k per unit volume tends to T^2 A/(4 omega^2) at large omega. That sums to a **finite** number for d = 1, but diverges as log(k_max) for d = 2 and as k_max^(d-2) for d >= 3. *Proof:* n_k = (T^2/2 omega) int dk0 e^(-T^2 (k0-omega)^2) W(k0^2-k^2); substitute s = k0^2 - k^2, so that k0 - omega ~ (s-m^2)/2 omega goes to 0. NUMERICAL, k_max = 10^2 to 10^5: 4.72, 4.76, 4.76, 4.76 in d=1; 8.6, 13.2, 17.8, 22.3 in d=2; 62, 632, 6331, 63320 in d=3. So the dictionary breaks here. The reason is that the noise, being invariant, is itself infinitely strong at short distance (T3).

**de Sitter.** In full de Sitter space the points at proper time tau from x still form an H^d, so the budget is still 0 or infinite. PROVED. Curvature alone doesn't help. Now take the expanding flat patch. Its edge limits the boosts looking back to cosh(eta) < coth(H tau), which is finite (from e^(H t') = cosh H tau - sinh H tau cosh eta > 0). So the budget for uniform input is finite and there is a safe level. For H small compared with the range of k and d >= 2,

    g_c ~ (d-1) H^(d-1) / (Omega_(d-1) I),   that is   flat-space M*(g_c) = ((d-1)!)^(1/(d-1)) H.

PROVED for uniform input with an integrable kernel. Checked: M\*/H = 1.0000 (d=2) and 1.4142 (d=3) at H = 0.01. For d = 3, noise is harmless when M\* < sqrt(2) H. I haven't treated the quantum rate in de Sitter. CONJECTURE: it is still infinite, since the divergence comes from momenta far above H.

### One particle against the vacuum

A particle has a velocity, so its kicks need only be invariant under rotations about that velocity. Those form a compact group, and finite rates are allowed.

- PROVED at lowest order: with noise spectrum sigma(-k^2) on spacelike k only, the scattering rate is proportional to int sinh^(d-1)(eta) sigma(2m^2(cosh eta - 1)) d eta, finite for example for a Gaussian sigma, while the vacuum makes nothing. At next order two spacelike momenta can add to a timelike one above 2m, and then T1 makes the rate infinite unless it vanishes. I expect it doesn't vanish (CONJECTURE).
- PROVED: in the limit of small kicks the velocity diffuses on H^d with some constant K. Since Laplacian(cosh eta) = d cosh eta, the mean energy grows as e^(K d tau) in proper time, but only linearly in lab time, d<E>/dt = K d m. The limit is the known "swerves" model of causal set theory.
- Here amenability shows in *typical* behaviour: rapidity grows like sqrt(2 K tau) for d = 1, but like K(d-1) tau for d >= 2. Known.

**T9. A phase that exists only for d >= 2. PROVED.** Let the particles also multiply at rate b per unit proper time, so the momentum density obeys gamma df/dt = (K Laplacian + b) f. The number at any fixed momentum grows exponentially if and only if b > K (d-1)^2/4. For 0 < b < K(d-1)^2/4 the number at any fixed momentum *falls to zero* while the total number grows without bound. An observer who sees only moderate energies would think the medium safe.

*Proof.* The generator is symmetric in L^2 with weight gamma. A growing mode exists if and only if b|f|^2 - K|grad f|^2 has positive integral for some f, and the bottom of the spectrum of -Laplacian on H^d is (d-1)^2/4. Below that the form is strictly negative, so the weighted norm of f tends to 0, and so does the number in any bounded region. There is also a positive function h, constant on spheres and falling to 0 at infinity, with (K Laplacian + b)h = 0. So int gamma f h is conserved. It is positive, and the density moves out to where h tends to 0, so the total int gamma f must tend to infinity. QED

By a scaling argument (not a proof) the total grows as a power of lab time, t^alpha with alpha = [(d-1) - sqrt((d-1)^2 - 4b/K)]/2. In d = 1 this phase is empty. This is a real use of non-amenability, though it is a standard fact about branching on hyperbolic space in new clothes.

## 5. Attempts to break it

| Claim tried | Verdict |
|---|---|
| "Any frame-free random law with a non-zero average response has growing mean square" | FALSE: E2 (one random mass), E3 (phases on points) |
| "A non-zero average response forces particle production" | FALSE: B1, ordinary decay into a vacuum bath |
| "The rate of anything frame-free from the vacuum is 0 or infinite" | FALSE: see below |
| "Infinite budget always means exponential growth" | FALSE with several components: E7 |
| "Growth needs a non-zero average response" | FALSE: zero-mean weights grow (d=3 test) |
| "Complex weights in one shared medium can cancel the growth" | FALSE in class A: only the moduli enter kappa |
| "Making histories only partly independent removes it" | FALSE: T6 |
| "A finite age cures both cases" | FALSE: T8 |
| "Non-amenability is what causes the blow-up" | FALSE: d = 1 blows up too |

**Frame-free events.** T1 allows finite mass at a fixed point of L. If what is made is itself unchanged by boosts, there is nothing to integrate over.

- Points of a Poisson process: finite rate rho.
- Bubble nucleation in false-vacuum decay: the expanding bubble is boost-invariant, and has a finite rate per unit volume and time.
- Pair creation by a constant electric field in d = 1: the field is frame-free, and the rate per unit volume and time is finite (Schwinger's formula), although it makes massive charged particles. The pair follows a boost-invariant hyperbola, and translations in the field don't commute, so the quanta aren't the free ones assumed in class B.

These are textbook results, quoted from memory. So class B must say "free outgoing quanta, no background field".

**Weak points of my own work**

- The combined theorem is two results sharing a lemma and a floor, not one mechanism. The steps from lemma to conclusion differ: none for (b), a renewal argument for (a).
- Class A needs the weights to be independent, given the points. T4 covers rules with memory only in part.
- (b) is at lowest order for a quantum bath. With Gamma > 0 at m the quanta decay, so "number made" loses its meaning beyond that. The exact statement is that the negative-energy part of <phi phi>, |G_ret|^2 W_-, has total 0 or infinity.
- d >= 2 with a wave singular on the light cone (any ordinary massless or massive wave) makes khat infinite. Then the mean square is infinite at once, not exponentially growing.

## 6. How much is trivial?

**Reduces to the one line:** T2 parts 1 and 3(b), the infinite variance for uniform input, T3 and T5 without components, and the boost cutoff formula.

**A short step beyond, probably known in some form:** T3 for components, the floors, the memoryless result, the energy growth in one-particle motion, and T9.

**Not obvious from the line, and what I would keep:** no threshold, with the exact rate (T2, T7); T1 for finite sets of components; growth for any shared fraction (T6); the split between classical and quantum at finite age (T8); and the threshold M\* = ((d-1)!)^(1/(d-1)) H in an expanding universe. Each has a short proof with standard tools. I haven't checked whether any is already published. The no-threshold result is close to known work on the wave equation with multiplicative white noise.

None of this is a breakthrough. It is a tidy no-go with a clear list of exits.

## 7. What it leaves open

- Does every rule with memory of the medium grow, for example causal set wave operators that count the points in between? T4 gives a floor, not growth.
- Do *typical* media grow in d >= 2, or only the mean square?
- Is there a classical random potential with memory that is safe at all orders?
- Is the quantum production rate in an expanding universe finite for any frame-free noise with W_- not zero?
