# Can a non-entangling interaction leave the vacuum alone? (blind answer)

Written from the question alone, without opening the rest of this folder's parent or the git history. No specialist has checked it, and nobody has refereed it. Code: `check_inequality.py`, `rate_integrals.py`.

## Answer

- **Zero? No.** If F is causal, covariant and non-zero, and both sources can create pairs, a non-entangling interaction must create particles from the vacuum. Zero-temperature baths with feedback, purely dissipative responses and one-way responses all fail to avoid it.
- **Finite? No, not with F and g both Lorentz covariant.** The lowest-order rate per unit time and volume, added over the two species, is infinite.
- **Does the noise have to be Lorentz invariant? No.** Covariance of the average law is enough. Frame-dependent noise can move the cost between the species and between momenta, but cannot make the sum converge.
- **Does drag matter?** It changes the size at each momentum, not the conclusion. Drag on the *source* species lowers the noise the *receiver* needs. Covariant drag is the same at every boost, so it cannot make the sum converge. Frame-dependent drag that grows fast enough with momentum can make the lowest-order rate finite, but never zero.
- **Without covariance of F** the rate can be finite. **Without causality** it can be zero.

Status: the inequalities are PROVED below under the stated assumptions. The divergence is PROVED at lowest order for interactions linear in each source (assumption B). Outside B there is an exact inequality (PROVED), and a divergence argument that needs an extra uniformity assumption.

## Notation

T1, T2 are the sources, W1(p), W2(p) their vacuum spectral densities (for a mass m scalar, non-zero for p0>0, s = p² > 4m²). F12 is the force on 1 due to 2, F21 the reverse, g1, g2 the self-responses. "Forward" means p0>0, s>0. For free fields T(p) at forward p only creates pairs, at −p only destroys pairs, and at spacelike p only scatters.

**Assumption B (used for the lowest-order rate only):** at lowest order the evolution is quadratic in the sources, each term containing T1's and T2's linearly:

    N_ab [T_a,[T_b,rho]]   and   F_ab [T_a,{T_b,rho}],

with any memory kernels, cross-noise N12 included. No bath, Hamiltonian or Gaussian state is assumed.

Then species a picks up momentum p at a rate K_a(p) W_a(p), where for forward p

    K_a(p)  = creation kernel,     K_a(-p) = destruction kernel = K_a(p) + 2 gamma_a(p),

and gamma_a is the dissipative part of g_a. The vacuum creation rate is

    R = ∫ d⁴p/(2π)⁴ [ K_1(p) W1(p) + K_2(p) W2(p) ].

A zero-temperature bath has K_a(p) = 0 and K_a(−p) = 2 gamma_a. So positivity alone does allow zero creation.

## Step 1. The four inequalities at each forward p

Write N for N12(p) and F21* for the complex conjugate of F21(p). Expanding the double commutators gives these coefficients, with one Cauchy-Schwarz bound each:

| process | amplitude | bound |
|---|---|---|
| 1 gains p, 2 loses p | N + (i/2)(F12 + F21*) | ≤ √[K1(p) K2(−p)] |
| 1 loses p, 2 gains p | N − (i/2)(F12 + F21*) | ≤ √[K1(−p) K2(p)] |
| both gain p | N − (i/2)(F12 − F21*) | ≤ √[K1(p) K2(p)] |
| both lose p | N + (i/2)(F12 − F21*) | ≤ √[K1(−p) K2(−p)] |

(The second and fourth are complex conjugates of the literal coefficients, which does not change the modulus.)

The last two are ordinary complete positivity. The first two are complete positivity after transposing species 2. That is required because a non-entangling map sends (1 + its reference)(2 + its reference) product states to unentangled states, whose partial transpose is positive. Transposing swaps "acts on the ket" with "acts on the bra", which turns a coherent exchange into an off-diagonal jump term.

Subtract row 3 from row 1. **The free cross-noise N drops out**, and so does F21:

> **Key inequality.** |F12(p)| ≤ √K1(p) · ( √K2(p) + √K2(−p) )

Hence, using (√a+√b)² ≤ 2(a+b),

> K1(p) · ( K2(p) + gamma_2(p) ) ≥ |F12(p)|² / 4.

Swap 1 and 2 for F21. So K1(p) = 0 forces F12(p) = 0: the **receiver** must be heated. With no drag, K1 K2 ≥ |F12|²/4 and K1 + K2 ≥ |F12|.

## Step 2. It cannot be zero

A causal, covariant, tempered F12 is a boundary value of a function of s analytic off the real half-line s ≥ 0. If it vanished for forward p on any open interval of s, it would vanish everywhere. So F12 is non-zero somewhere in every interval above both pair thresholds, where W1 and W2 are positive. By Step 1, K1 is non-zero there. So R > 0.

This also covers contact interactions (F a polynomial in s) and simple poles.

## Step 3. It cannot be finite

Translation covariance and positivity make K a positive matrix-valued measure in p. Step 1 holds for the measure of any set A:

    |F12|(A) ≤ √K1(A) (√K2(A) + √K2(−A)).

Take a small A above both thresholds with |F12|(A) = c > 0, and infinitely many boosts L_n for which the sets L_n A do not overlap. Covariance of F and g gives, for every n,

    c²/4 ≤ K1(L_n A) · ( K2(L_n A) + gamma_2(A) ),     with c and gamma_2(A) the same for all n.

If the sum of K2(L_n A) converged, K2(L_n A) would go to zero, so K1(L_n A) could not fall below about c²/(4 gamma_2(A)) (or would grow without limit if gamma_2(A) = 0), and the sum of K1 would diverge. So K1 and K2 cannot both have finite sums. W1 and W2 depend only on s and are bounded below on A, so **R is infinite**. No symmetry of N or K was used.

With smooth kernels the sum up to momentum P grows at least like P² per unit time and volume.

For stress tensors, decompose at each p into spin 2 and spin 0 in its rest frame. Conservation leaves only spatial components there, so the metric is positive and the argument applies in each channel. It needs a channel where F is non-zero and **both** species have weight. The trace of free light's stress tensor vanishes, so a pure trace coupling to light gives nothing: light must couple through spin 2.

## Step 4. An exact version, without assumption B

Start species 1 in the vacuum and let E be the channel from species 2's input to species 1's output, after discarding species 2. Non-entangling means E cannot send entanglement with species 2's reference to species 1. So E's Heisenberg map E\*, followed by a transpose, is completely positive, and the usual Schwarz inequality for that map, transposed back, reads

> **E\*(X) E\*(X)† ≤ E\*(X†X)** for every operator X on species 1.

(Every channel obeys E\*(X)† E\*(X) ≤ E\*(X†X). The order on the left is what is new.) This is exact. It needs no weak coupling, no Gaussian noise, no assumption about cross-noise or drag, and a reference for species 2 only.

Let X destroy one normalised pair packet of species 1, so X|vac> = 0. The average law says E\*(X) = −i ∫∫ F12(x−y) <X T1(x)> T2(y). Taking the vacuum value for species 2,

> <X†X> after the interaction, from the vacuum ≥ ‖ (that smeared T2)† |vac> ‖² = ∫ |F12|² |f|² W1² W2 / ∫ |f|² W1 > 0.

In words: if 1's average response could reveal a coherence in 2 between vacuum and one pair, then a non-entangling mechanism must sometimes make that response when nothing is there.

If the response of such packets, drag included, is the same for boosted packets, the right side is the same for infinitely many independent packets in the same region. So the expected number created is infinite for the receiver itself. This bound is second order in F, weaker than Step 1 packet by packet but more general. Turning it into "the rate diverges at order F²" also assumes the perturbative error is uniform over boosts. I have not proved that.

## Counterexamples tried

| attempt | result |
|---|---|
| Ordinary field exchange, or one common zero-temperature bath (purely dissipative, F12 = −iγ) | zero creation, completely positive, but **entangles** |
| Monitor 2 with a zero-temperature bath, feed back on 1 | allowed, and saturates the key inequality: K2(p)=0, K2(−p)=κ, K1(p)=\|F12\|²/κ. Source not heated, receiver is |
| One-way response, F21=0 | same bound, no relief |
| Covariant monitoring with white error S, feedback F | K2 = 1/(4S), K1 = S\|F\|². Causal, covariant, non-entangling, infinite rate |
| Frame-dependent noise, K1=\|F\|/(4u), K2=\|F\|u/4, u=1+\|p\|³, no drag | receiver finite, source worse, sum infinite. Meets the product bound; not claimed as a full model |
| Frame-dependent source drag growing like \|p\|⁵ | lowest-order rate finite, non-zero (checked in the inequalities, not built as a field theory) |
| Covariance dropped: monitor T2 through a causal filter h, then feed back | **finite, non-zero**: K2=\|h\|²/(4S), K1=S\|F\|², both integrable if h falls fast enough. Explicit |
| Causality dropped: F and its noise only at spacelike p | **exactly zero**, covariant, non-entangling at lowest order |
| Non-relativistic, number-conserving sources | **zero**: no pairs to create, so W vanishes |

In the drag case the predicted probability of destroying one packet eventually exceeds one, so lowest order fails there. Step 4 then says finiteness is only possible because the response of fast packets is itself frame-dependent.

## Numerical checks

- **Exact inequality (Step 4):** 4,000 random non-entangling maps on two three-level systems, no violation. 4,000 strongly transmitting entangling maps, 3,421 violations.
- **Step 1 table, two qubits plus two reference qubits, exact evolution:** the sign of the lowest partial-transpose eigenvalue matched the inequalities in all 1,500 random cases (93 entangling). The mean law and creation rate agreed with the formulas to 1e-15.
- **Second method, Gaussian modes with squeezed references:** 1,000 cases, no mismatch (71 entangling).
- **Smallest creation rate over all cross-noise:** never below the key inequality, and equal to it in 2,047 of up to 3,000 cases.
- **With memory** (source, cavity, monitoring, feedback): the exact inequality held with margin 0.04 or more. Replacing monitoring by a coherent link violated it (−0.78).
- **Momentum integrals:** the P² growth and the finite exceptions appear as expected.

These check the algebra at one momentum. The field-theory steps (2 and 3) rest on the written proof only.

## Which assumptions do work

| assumption | needed? |
|---|---|
| Complete positivity | Yes, for removing N at lowest order. Step 4 uses only positivity after partial transpose |
| Never entangles, reference on the source species | Essential. Without it ordinary field exchange gives zero |
| Reference on the receiving species | Not needed for the key inequality |
| Translation covariance | Used to work momentum by momentum and define a rate. Step 4 avoids it |
| F causal | Needed for "not zero". Avoidable if F is simply assumed non-zero above the pair thresholds |
| F covariant | Needed for "infinite", not for "not zero" |
| g covariant | Needed for "infinite" at lowest order, for the source's drag only. Boundedness over boosts is enough |
| Noise covariant | **Not needed** |
| Both sources create pairs in a shared channel | Essential |
| Linearity in each source (B) | Needed for the first-order rate. Step 4 replaces it with a weaker, second-order bound |
| No Hamiltonian or classical mediator | Not used |

## Caveats

- "Infinite" means the lowest-order rate has no finite value for the free vacuum over infinite time and volume. In a finite time, fast packets do not fit, so the number is limited by the duration. It does not say what a full theory with a cut-off does.
- The proof is at the level of physicists' rigour: K is taken to be a tempered measure and T1, T2 suitably smeared.
- I did not search properly for earlier work. Kafri and Taylor, "A noise inequality for classical forces" (arXiv:1311.4558), relate non-entangling forces to noise. Horodecki, Shor and Ruskai (arXiv:quant-ph/0302031) treat channels that break entanglement. I saw only abstracts or extracts of these, so no claim of priority is made.

## What this leaves open

- Can a full causal field model with frame-dependent source drag keep the rate finite beyond lowest order and still give a covariant force between slow bodies?
- How large is the unavoidable rate if covariance is only tested up to a known boost?
