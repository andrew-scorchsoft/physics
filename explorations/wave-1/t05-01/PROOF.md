# Proofs for T05-01

Status: theorems 1 to 4 have complete written proofs here, by an AI. A second AI checked them line by line ([REFEREE.md](REFEREE.md)). No outside specialist has. The numbers marked "certified" come from interval arithmetic in `scripts/`.

**What was already published.**

- **Theorem 1 is KNOWN.** It is in Al-Jiddah, [Zenodo 25304596](https://doi.org/10.5281/zenodo.25304596) (16 December 2026), proof of theorem 5.5, and in Layton and Panella, [arXiv 2612.39828](https://arxiv.org/abs/2612.39828) (23 December 2026), appendix E.
- **The conclusion of theorem 2 is KNOWN.** Al-Jiddah's proposition 3.1 and remark 3.2 have it, using cylinders of uneven density. Ours is a separate proof for cones of uniform density.
- **Theorem 3 is known at zero angle, and for spheres at every angle** (Al-Jiddah, theorems 6.2 and 6.5). We found no earlier statement for other mirror-symmetric bodies between 0 and 72 degrees.
- **Theorem 4** is a short observation. For shifts along the normal, Al-Jiddah's theorem 6.1 is much stronger.

We wrote these proofs before we knew of either preprint.

**Scope of every statement below.** Rigid bodies in two positions each; Newtonian, continuous, memoryless classical-gravity models; one noise kernel that is the same everywhere; measuring errors uncorrelated with the kick they cause. Dropping the last condition allows noise below the floor used here (arXiv 2612.39828, appendix F).

## 0. The model and the exact entanglement test

Units: K(x,y) = 1/|x-y|, and <u,v> means the double integral of u(x) K(x,y) v(y). K is positive definite, so ||u||^2 = <u,u> >= 0.

The least noisy continuous, memoryless classical-gravity model without smearing (the Diósi-Penrose kernel, D(k) = D_*(k) in arXiv 2611.38148) acts on rigid bodies whose positions are frozen into branches s. With mu_s the mass density in branch s, a density-matrix element evolves as

    rho_{s,s'}(t) = rho_{s,s'}(0) exp( -T ||mu_s - mu_s'||^2 + i T (||mu_s||^2 - ||mu_s'||^2) ),   T = G_N t / (2 hbar).

This is equations 13 to 15 of arXiv 2411.02287. Give body i two branches, s_i = +1 or -1, and let w_i be the difference of its two mass densities. Put E_i = ||w_i||^2 and X = <w_1, w_2>.

**Lemma 0.** If E_1 E_2 >= 2 X^2, no product state of the two two-branch bodies ever becomes entangled. If E_1 E_2 < 2 X^2, the state |++> is entangled at all small enough t > 0.

*Proof.* Up to terms that depend on s alone or s' alone or that are local phases, the exponent is linear in the products s_i s'_j. After swapping s_1 and s'_1 (the partial transpose), the exponent is T times

    f(s) + conj f(s') + s^T B s',    B = (1/2) [ [E_1, -(1+i)X], [-(1-i)X, E_2] ].

B is Hermitian, with non-negative trace and 4 det B = E_1 E_2 - 2 X^2. If B >= 0, the matrix s^T B s' is positive semidefinite, so its entrywise exponential is too (Schur product theorem). Multiplying entrywise by the partial transpose of a product state keeps it positive. For two qubits a positive partial transpose means separable. If B has an eigenvector v with a negative eigenvalue, take c(s) proportional to v_1 s_1 + v_2 s_2. It is orthogonal to the constant vector, so the terms f drop out, and the expectation of the partial transpose of |++> in c starts at zero with negative slope. QED

For equal E, define **G = E/|X|**. Entanglement happens exactly when G < sqrt(2). In general G = sqrt(E_1 E_2)/|X| >= 1. This matches the published threshold; the short derivation is ours. For |++> and E_1 = E_2, with x = G_N X t/hbar, the lowest eigenvalue of the partial transpose is

    (1/4) [ 1 - e^{-Gx} cosh x - sqrt( e^{-2Gx} sinh^2 x + 4 e^{-Gx} sin^2(x/2) ) ].

**More noise only helps separability.** If D(k) = D_*(k) + D'(k) with D' >= 0, B gains (1/2)[[E'_1, -X'],[-X', E'_2]], which is positive semidefinite. So every no-entanglement result below holds for all noise allowed by the trade-off.

## 1. Thin plates shifted sideways entangle (KNOWN)

**Theorem 1.** Take any flat plate shape with bounded surface density, thickness t. Face it with a copy across a clear gap g, and shift both sideways by the same fixed vector a (not zero). Then G -> 1 as t, g -> 0. So the pair entangles once t and g are small enough, though one fixed plane separates the bodies in every branch.

*Proof.* Let sigma be the plate's lateral Fourier transform. Up to a common constant,

    E = 2 ∫ d^2q |sigma(q)|^2/q (1 - cos q.a) S(qt),   X = 2 ∫ d^2q |sigma(q)|^2/q (1 - cos q.a) C(qt) e^{-qg},

with S(y) = 2(y-1+e^{-y})/y^2 and C(y) = ((1-e^{-y})/y)^2. Both S and C lie in (0,1] and tend to 1 as y -> 0. The function |sigma|^2/q is integrable, because a plate with bounded surface density has finite Newtonian energy. By dominated convergence E and X tend to the same positive limit. QED

**Certified cases** (`scripts/certify_discs.py`, `scripts/verify.py`)

| Pair | G | Verdict |
| --- | --- | --- |
| Discs, radius 1, thickness 0.1, gap 0.1, shift 1 | 1.373 +/- 0.0007 | entangle |
| Discs, radius 1, thickness 0.05, gap 0.05, shift 1 | 1.182 +/- 0.0008 | entangle |
| Control: discs, thickness 0.1, gap 0.1, shift only 0.5 | 1.50 +/- 0.0013 | don't |
| Square plates, side 2, thickness 0.1, gap 0.1, shift 1 along an edge | 1.33427940 (all digits certified) | entangle |
| Control: discs with thickness 1, gap 0.1, shift 1 | 2.845 | don't |
| Control: cubes, side 2, gap 0.1, shift 1 | 4.2457 | don't |

**Smearing is not doing the work.** Smear the mass with any normalised kernel g_s. In Fourier space |g_s(k)| <= 1, so E can only fall, and X tends to its bare value as the smearing length goes to 0. So each strict inequality G < sqrt(2) survives all small enough smearing.

## 2. Turning one body round breaks the collinear case too (conclusion KNOWN)

**Theorem 2.** Take a solid uniform cone with base radius 1 and height H. Face it, base to base, with the same cone turned round. Shift both along their common axis by a, leaving a clear gap g between bases in the closest branch. Then G -> 1 when H -> infinity and, for each H, a and g are taken small enough. So two congruent solid bodies, separated by one plane perpendicular to the line joining them in all branches, and shifted along that line, can be entangled.

*Proof.* Put the first cone below z = 0, base on top. The difference of its two positions is w = mu - nu, both non-negative: mu is the slab, thickness a, gained at the base, and nu is the thin skin lost along the sloping side. The second body has the mirror image, -θw or θw. The overall sign doesn't matter. The reflection θ keeps norms. Since K > 0,

    E = ||mu||^2 + ||nu||^2 - 2<mu,nu> <= ||mu||^2 + ||nu||^2,
    |X| >= <mu,θmu> - 2<mu,θnu> >= <mu,θmu> - 2 ||mu|| ||nu||.

*nu is weak.* It loses at most 2 pi a/H of mass per unit height, and lies within radius 1. Its potential at any point is at most C a (1 + ln H)/H: heights more than 1 away give the logarithm, and the nearby part is a skin with surface density at most of order a/H. So ||nu||^2 <= C' a^2 (1 + ln H)/H. But ||mu||^2 >= c a^2 with c > 0 for a <= 1 and H >= 2, as mu has mass of order a in a bounded region. Hence e = ||nu||/||mu|| -> 0 as H -> infinity, uniformly in a.

*The slabs match.* For fixed H, r = <mu,θmu>/||mu||^2 -> 1 as a, g -> 0, by the argument of theorem 1. So G <= (1+e^2)/(r-2e) -> 1. QED

**Certified case.** A square spire of eight blocks, each 5 tall, with sides 2, 1.871, 1.732, 1.581, 1.414, 1.225, 1, 0.707. It faces its upside-down copy, wide ends together, shift 0.02 along the line, clear gap 0.02: **G = 1.30642895**. The same two spires the same way up give G = 7.455, which respects the published bound of 2.

**What this does and doesn't say about arXiv 2611.38148.** Its proof uses one density profile rho for both bodies, in one orientation, so theorem 2 isn't a gap in the proof. It shows that "identical" there has to mean "identical and the same way up". Al-Jiddah's remark 3.2 already says so: "plane separation and collinear displacement alone do not prevent entanglement in the TD model".

**Why the spire is so tall.** Al-Jiddah's theorem 6.1 says that for shifts along the normal, no pair entangles unless the size along the line (the geometric mean of the two, counting all branches) is above 60.88 gaps. The spire above has about 2,000.

## 3. A safe zone for tilted shifts

**Theorem 3.** Let two rigid bodies, not necessarily of equal shape, size or mass, be separated by a plane z = const in all branches. Suppose each body is mirror-symmetric in some plane parallel to it. Shift body i by a vector making an angle θ_i with the normal, with any length and any sideways direction, and place the bodies with any sideways offset. If both angles are at most 72 degrees, then E_1 E_2 >= 2 X^2. So no unsmeared model obeying the noise trade-off, within the scope at the top of this page (two-position rigid bodies, one uniform noise kernel, measuring errors uncorrelated with the kick), can entangle them.

*Proof.* Split everything into lateral waves q, using 1/r -> (2 pi/q) e^{-q|z|}. Drop the common 2 pi/q. Fix q.

*Step 1: each body.* Let the shift have normal part a > 0 and phase phi = q.a_sideways. Put s = qa. Centre the body at z = 0. Its wave profile h(z) is even, with support of width L. The difference is w(z) = h(z-a/2) e^{-i phi/2} - h(z+a/2) e^{i phi/2}, supported on a width l = L+a. Let U_± be the integral of w(z) e^{±qz} e^{-ql/2}: the sizes of the field seen above and below. With M the integral of h e^{qz} (the same for e^{-qz}, as h is even),

    U_+ = 2M e^{-ql/2} sinh((s-i phi)/2),   U_- = -2M e^{-ql/2} sinh((s+i phi)/2).

So |U_+| = |U_-| = U. Among all sources on the interval with given U_+ and U_-, two sheets at its ends have the least energy (orthogonal projection in the energy norm, since e^{±qz} are the potentials of end sheets there). With e = e^{-ql} this gives

    E(q) >= ( |U_+|^2 + |U_-|^2 - 2e Re(U_-^* U_+) ) / (1-e^2) = b U^2,   b = 2 (1 + e c)/(1 - e^2),
    c = (cosh s cos phi - 1)/(cosh s - cos phi),   which lies in [-1, 1].

*Step 2: the pair.* The bodies are disjoint, so the cross term factorises: |X(q)| = e^{-q gap} U_1 U_2 <= U_1 U_2. So E_1(q) E_2(q) >= b_1 b_2 |X(q)|^2.

*Step 3: b >= sqrt(2) up to 72 degrees.* b >= sqrt(2) exactly when Q(e) = e^2/sqrt(2) + c e + 1 - 1/sqrt(2) >= 0. Here 0 < e <= e^{-s}. Let κ = sqrt(2 sqrt(2) - 2) = 0.91018. If c >= -κ, Q has no sign change and we're done. Take |phi| <= 3.09 s, which covers every angle up to 72 degrees (tan 72° = 3.078).

- *s <= 0.45.* c < -κ would need 1 - cos phi > (1+κ)(cosh s - 1)/(cosh s - κ), so phi^2 > (1+κ) s^2/(cosh s - κ) >= 9.9 s^2, so |phi| > 3.14 s. Contradiction.
- *s >= 0.45 and c < -κ.* The minimum of Q sits at -c/sqrt(2) > 0.643 > e^{-s}. So Q is falling on (0, e^{-s}] and only e = e^{-s} matters. There b >= sqrt(2) reads cos phi >= y(s), with y(s) = (sqrt(2)+1)(sqrt(2)(1+e^{-2s}) - 2)/(2e^{-s}). For s >= ln(1+sqrt(2)) = 0.8814, y <= -1 and it always holds. For s in [0.45, 0.8814], |phi| <= 3.09 s < pi, so cos phi >= cos(3.09 s), and interval arithmetic certifies cos(3.09 s) > y(s) (check 6 in `verify.py`).

*Step 4: add up the waves.* |X| <= sum |X(q)| <= sum sqrt(E_1(q) E_2(q))/sqrt(2) <= sqrt(E_1 E_2)/sqrt(2). QED

If a = 0 for one body, its angle is 90 degrees and the theorem doesn't apply to it. The case phi = 0 was already known: then c = 1 and b = 2/(1-e) >= 2. Al-Jiddah's theorem 6.2 is stronger there, because it needs only one of the two bodies to be symmetric.

**Where 72 comes from.** The bound b drops below sqrt(2) first at 72.18 degrees, at s = 0.740, with a zero-thickness layer. A single wave has negative density, though, so a real body may need a steeper angle. The smallest entangling angle found, with thin striped plates, is about 79.1 degrees (NUMERICAL, a coarse search). Between 72.2 and 79.1 degrees is open.

## 4. No shape can help at short wavelengths

**Theorem 4.** For any two bodies separated by a plane with clear gap g in all branches, with any shapes and shifts, each lateral wave obeys E_1(q) E_2(q) >= e^{2qg} |X(q)|^2. So entanglement needs some structure in the shifted masses at sideways wavelengths longer than 2 pi g/ln(sqrt 2) = 18.1 g.

*Proof.* Using only the field on the facing side, E_i(q) >= U_i^2 with U_i measured at that body's facing surface, and |X(q)| = e^{-qg} U_1 U_2. If every wave present has e^{qg} >= sqrt(2), step 4 above gives E_1 E_2 >= 2X^2. QED

"Longer" here means that waves shorter than 18.1 gaps cannot do it alone. A compact body always has some weight at long wavelengths, so this is guidance on where the effect comes from, not a ban on small plates.
