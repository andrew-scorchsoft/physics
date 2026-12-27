# Proofs

**How this was checked.** One fresh referee read the first version (`REFEREE.md`), and a separate solver, who never saw it, was given only the question (`blind/REPORT.md`). Both agree with the ten-dimensional core. A second referee then read every statement added after that (`REFEREE-2.md`) and found no headline claim wrong. This version makes the repairs they listed, and nobody has read it since. Some repairs are the second referee's own arguments. They are marked **[second referee's own argument; unchecked by anyone else]** and listed at the end. No specialist has checked any of it.

PROVED here means a written proof *from the inputs named*. The inputs are physics, not theorems.

## Setting and inputs

M is the space of vacua (moduli space). E is the coefficient of the leading correction, R^4, to four-graviton scattering in Planck units. With the fixed supersymmetry factor removed, the amplitude is

f(s,t) = 8 pi G/(stu) + E + smaller terms at low energy.

1. **Setting.** Exact maximal supersymmetry (32 supercharges) and flat space. In D = 10, IIB type, M = Gamma\H^2, with H^2 the hyperbolic plane of curvature -1 and Gamma a discrete group, possibly trivial. M is complete. Completeness is a real assumption: everything except Theorem 1 uses it. We work with the lift of E to H^2, so orbifold points do no harm.
2. **The equation**, D = 10: Delta E = (3/4) E. *Derived in the literature*, not a theorem in the mathematical sense.
   - Green and Sethi (hep-th/9808061) prove it from supersymmetry for a sixteen-fermion term, and reach R^4 through linearised supersymmetry.
   - Wang and Yin (1502.03810) derive its form for R^4. They write of their list of vertices: "We conjecture that these are in fact the only supervertices that obey supersymmetry Ward identities, and will proceed with this assumption". They fix the number 3/4 by checking it on the string tree term.
3. **Positivity**, D = 9, 10: E = (2/pi) integral ds Im A(s,0)/s^5 > 0, with A = s^4 f. KNOWN: eq. (11) of 2612.37743, and 2102.02847 for D = 10. It assumes the usual analyticity and crossing, and A/s^4 -> 0 at high energy for fixed t < 0. Take the limit t -> 0 at the end, because at t = 0 the graviton pole is infinite. E is strictly positive because gravitons scatter.
4. **Distance and cutoff.** Canonical distance is d = r/sqrt(2), with r the hyperbolic distance. The gravity cutoff is *defined* as Lambda = E^(-1/6) in Planck units, following 2310.07213. That paper warns that "strictly speaking, this gives us an upper bound on the species scale". So these are statements about E, not about particles.

R40 and R89 in this repo sparked the link but are not the source of inputs 2 and 3. They concern eleven dimensions and weakly coupled theories.

# Ten dimensions, IIB type

## Theorem 1. M is not compact (PROVED from 1 and 2; positivity is not needed)

It is enough that E is non-zero somewhere. If M were compact, integrate E Delta E = (3/4) E^2 over M. The left side is minus the integral of |grad E|^2, so E = 0 everywhere. QED

Bossard, Howe and Stelle (1009.0743) already drew the weaker conclusion that E is not constant.

## Theorem 2. From every vacuum the cutoff falls exponentially

**(a) Within any distance (PROVED from 1 to 4).** Within canonical distance d of every vacuum p there is a vacuum q with

Lambda(q) <= (pi/2)^(1/6) exp(-d/sqrt(72)) Lambda(p).

*Proof.* The mean of E over the circle of radius r about p solves the radial equation, is regular at r = 0 and starts at E(p). So it is P_{1/2}(cosh r) E(p), and some point on the circle has at least this value. Next, P_{1/2}(cosh r) = (1/pi) integral_0^pi (cosh r + sinh r cos a)^(1/2) da. The bracket is e^r cos^2(a/2) + e^(-r) sin^2(a/2) >= e^r cos^2(a/2), and cos(a/2) integrates to 2. So E(q) >= (2/pi) e^(r/2) E(p). Put r = sqrt(2) d. The path to q has length d, so q is at distance at most d in M. QED

**(b) Along one direction (PROVED from 1 to 4).** From every vacuum p there is a single geodesic ray that leaves every bounded region of M, with E >= C e^(r/2) along it for all r >= 0. So Lambda falls at rate at least 1/sqrt(72). C > 0 depends on p and on the ray.

*Proof.* By Sullivan (1987), Theorem 2.11, E(z) = integral of P(z,xi)^(3/2) dmu(xi) for a unique positive finite measure mu on the boundary circle, with P the Poisson kernel equal to 1 at p. Let B(w,e) be the arc of half-width e about w. By differentiation of measures, length(B(w,e))/mu(B(w,e)) has a finite limit as e -> 0 for mu-almost every w. Pick such a w. Then mu(B(w,e)) >= c e for small e, with c > 0, and mu(B(w,e)) is positive for all e, so the bound holds for all e <= 1 with a smaller c. Follow the ray from p to w. At distance r the point is between e^(-r) and 2e^(-r) from w in the disc, so P >= e^r/9 on the arc of half-width e^(-r). So E >= (1/27) e^(3r/2) mu(B(w,e^(-r))) >= C e^(r/2) for all r >= 0. The distance in M is at most r, so the rate also holds with distance in M. As E grows without limit, the ray leaves every bounded region. QED

The direction must be chosen. For SL(2,Z), E stays bounded for ever along the geodesic to the golden ratio. (The referee and the blind solver each gave this step; the version here was worked through again.)

1/sqrt(72) is 1/sqrt((D-1)(D-2)) at D = 10. That is exactly the minimum rate proposed in 2306.16450, eq. (1.3), from an entropy bound. They want it in *every* infinite-distance direction. We get one direction from every vacuum.

## Theorem 3. The slope bound holds everywhere (PROVED from 1 to 4; the mathematics is KNOWN)

|grad Lambda|/Lambda <= 1/sqrt(8) = 1/sqrt(D-2) at every point of M.

*Proof.* Borbely (1998) proved that a positive solution of Delta f = lambda f on a complete n-dimensional manifold with Ricci curvature at least -(n-1)K^2 has |grad f|/f <= [(n-1)K + sqrt((n-1)^2 K^2 + 4 lambda)]/2. With n = 2, K = 1, lambda = 3/4 this is 3/2. Divide by 6 and multiply by sqrt(2). Shorter still: |grad log P| = 1, so Sullivan's formula gives |grad E| <= (3/2) E at once. QED

*The self-contained proof the referee checked.* Look at all positive solutions on H^2 with f(o) = 1. By Harnack's inequality they form a compact set, and isometries move any point to o, so the largest slope is reached, by some f at o. Put u = log f and Q = |grad u|^2. If grad u = 0 there, Q = 0 and there is nothing to prove. Otherwise Delta u = lambda - Q, and at o grad Q = 0 and Delta Q <= 0. Bochner's formula gives (1/2) Delta Q = |Hess u|^2 - <grad u, grad Q> - Q. As grad Q = 0, Hess u kills grad u, so its only non-zero entry is lambda - Q. Then 0 >= (lambda - Q)^2 - Q, so sqrt(Q) <= 1/2 + sqrt(1/4 + lambda) = 3/2.

*What is known and what is added.* The number was already found from the same equation for power-law solutions in far limits (2506.03253), and |grad E| <= (3/2) E was already used for the actual string function (2612.11903, eq. 3.7). Added: any positive E, any Gamma or none, and the interior.

The planted failure in `verify.py` is weak evidence. Any function that changes sign has infinite logarithmic slope at its zero.

## Theorem 4. Positivity replaces the growth assumption (PROVED from 1 to 3, and M of finite area)

E = sum over cusps of c_i E_i, with every c_i >= 0 and at least one positive. E_i is the Eisenstein series of cusp i with s = 3/2.

*Proof.* M is not compact, so it has cusps, finitely many because the area is finite. Rescale one to width 1 and write E = sum_n a_n(y) e^(2 pi i n x). (E has weight zero and no multiplier, so there are no irregular cusps.) As E > 0, |a_n| <= a_0. The equation gives a_0 = c y^(3/2) + b y^(-1/2), and a_n = sqrt(y) times a mix of K_1(2 pi|n|y), which decays, and I_1(2 pi|n|y), which grows exponentially. The bound removes every I_1. At y = 1 it also bounds the K_1 coefficient by a_0(1)/K_1(2 pi|n|). So the sum over n is at most of size e^(-2 pi(y-1)), and E - c y^(3/2) -> 0 uniformly in x. Also c >= 0, since E > 0. Each E_i converges, grows as y^(3/2) at its own cusp and falls as y^(-1/2) at the others. So w = E - sum c_i E_i tends to 0 at every cusp. If w is not zero it has a positive maximum or a negative minimum, and Delta w = (3/4) w forbids both. If every c_i were 0, E would be 0. QED

Green and Sethi needed to "assume that f has a power law behavior near the boundary". Specialists in hyperbolic surfaces would probably call this an exercise.

**Exactly when is E unique? (PROVED from 1 to 3, for finitely generated Gamma).** For finitely generated Gamma, E is unique up to a constant if and only if M has finite area and exactly one cusp.

*Proof.* With finite area and k cusps, the E_i are linearly independent (look at the growth at each cusp), so the allowed E form a k-dimensional cone, and k = 1 is the unique case. With infinite area and Gamma finitely generated, part of the boundary circle is free of the limit set. Choose there an arc J that no element of Gamma, except the identity, maps to overlap itself, and keep it away from the fixed points of any reflections. For any positive measure nu on J, put g(z) = integral over J of P(z,xi)^(3/2) dnu(xi) and sum g(gamma z) over Gamma. It converges: J is a compact set off the limit set, and the points gamma z gather only at the limit set, so P(gamma z, xi) <= const * e^(-dist(o, gamma z)) for xi in J. The sum is then at most a constant times the Poincare series at 3/2, which converges because the critical exponent is at most 1. It is a positive invariant solution whose measure on J is nu. Different nu give different solutions, so the cone has infinite dimension. QED

This condition was found by the blind solver. "Finitely generated" is used only to find J, so the infinite-dimension part works for every Gamma whose limit set is not the whole circle **[second referee's own argument; unchecked by anyone else]**. Infinitely generated Gamma whose limit set is the whole circle is not settled.

## Corollary 5. The rate at the cusps (PROVED from 1 to 4 and finite area)

- **One cusp, including SL(2,Z).** E = c E_1 with c > 0. In the only far limit, Lambda falls at rate exactly 1/sqrt(8), the rate of an emergent string. E also has a floor above zero, because it is positive, continuous and grows at the cusp.
- **Several cusps.** The same holds at each cusp with c_i > 0, and there is at least one. At a cusp with c_i = 0, the coefficient b of y^(-1/2) is above zero: if b were 0, the mean of E over x would be 0, and E > 0 forbids that. So E falls as y^(-1/2) there and the cutoff *rises* without limit, at rate 1/sqrt(72). Excluding this is a separate assumption: E has a floor above zero.

Only the *rate* is a string's. No string is found.

## Theorem 6. Infinite area forces the slow rate (PROVED from 1 to 4, for finitely generated Gamma)

If Gamma is finitely generated and M has infinite area, then along almost every direction from any vacuum the ray runs off to infinity, and Lambda falls no faster than 1/sqrt(72): Lambda >= C exp(-d/sqrt(72)), with C > 0 depending on the ray.

*Proof.* Use the measure mu from Theorem 2(b). For almost every w in the sense of length, mu(B(w,e))/e stays bounded as e -> 0 (differentiation again), so mu(B(w,e)) <= c e for all e, because the total mass is finite. At distance r along the ray to w, P is at most a constant times e^(-r)/(e^(-2r) + a^2) at angle a from w. Cut the circle into rings a ~ 2^j e^(-r). Each adds at most a constant times e^(3r/2) 2^(-3j) times c 2^j e^(-r). The sum over j converges, so E <= C' e^(r/2). By the lemma below, the limit set has length zero. So almost every ray ends off the limit set, goes out through a flaring end, and its distance from the start in M is r minus a bounded amount. QED

*Lemma: the limit set has length zero* **[second referee's own argument; unchecked by anyone else]**. If Gamma is elementary, the limit set has at most two points. Otherwise let h be the harmonic measure of the limit set, a harmonic function on M between 0 and 1. M is a compact piece plus cusps and at least one funnel. h tends to 0 out of each funnel. A bounded harmonic function extends across a cusp, as in the punctured disc. So if h is not zero it reaches its maximum, is constant, and is therefore 0. (This is a standard fact. The first version quoted it without opening a source.)

*What it means.* If Gamma is finitely generated and the cutoff falls strictly faster than 1/sqrt(72) in every infinite-distance direction, M has finite area. The same words cover every Gamma whose limit set is not the whole circle **[second referee's own argument; unchecked by anyone else]**, but not all infinitely generated Gamma: there the distance in M can be much shorter than the length along the ray. For comparison, 2412.03640 argues from finite amplitudes that the volume is finite *or grows no faster than in Euclidean space*. For finitely generated Gamma that also gives finite area, because infinite area means exponential growth **[second referee's own argument; unchecked by anyone else]**. Here finite area would follow from a statement about rates instead. Without such a statement it does not follow: Gamma trivial and E = P_{1/2}(cosh r) obeys every input here. (Found by the blind solver; the proof was worked through again.)

## The floor on E: assumption 5 is FALSE in string theory

The first version claimed that E has a floor above zero in every case, from this extra input:

> 5. For -delta <= t < 0, the part of the cut with s' < delta contributes at most eta to f(s,t), in every vacuum, with delta * eta -> 0 as delta -> 0.

**FALSE.** The deduction from it was valid, but string theory breaks it. (The first referee found this. The reason below is ours, and the second referee read it.) Fix delta and go to weak coupling, so that many string states lie below delta. In string units, with poles at whole numbers and T = |t|, the tree amplitude is a sum over n of C(T,n)^2 [1/(s-n) + 1/(T-s-n)], up to a factor. When T is a whole number the terms n and T - n cancel in pairs, for every s. The term n = 0 is the graviton pole. At whole T the full amplitude vanishes, so the states up to T cancel the graviton pole completely, and those above T have zero residue. At other T the states up to the next whole number do so almost completely (better than 99.9% at T = 40.1, 40.5 and 40.9). Take delta at least one string unit above T.

> **FALSE, kept on record.** The last version said of the states below T: "In general they nearly do: 99% at T = 40.5". That value was a lucky one. Counting only states up to T, they cancel 99% at T = 40.5 but only 58% at T = 40.9, because the state just above T is missed. Assumption 5 still fails.

Restricting assumption 5 to vacua with small E saves the argument but makes it circular: it then says the same as "E has a floor". So the old Theorem 5 is withdrawn. For finite area, the floor is equivalent to every c_i > 0 (Theorem 4). With one cusp it is automatic. With several, or with infinite area, it is open. The numerical minimum 0.114(3) in 2612.37743 supports it, but is an extrapolated estimate and not a proof.

# Nine dimensions

## Where the equations come from

The first version used one equation, from Green, Russo and Vanhove (1001.2535, eq. 3.8), who read it off the string answer. **Better source: Wang and Yin, 1505.05861, section 5.4.** From the absence of three kinds of supervertex they get three equations, (5.40), for f(tau, sigma):

Delta f = a1 d_sigma f + a2 f,  d_sigma^2 f = a3 d_sigma f + a4 f,  d_tau d_sigma f = a5 d_tau f.

- **The form** comes from supersymmetry, granted that their list of vertices is complete. They say "It appears that" it is.
- **All five numbers are fixed by matching to string theory**, at tree level and one loop: a1 = -1/2, a2 = 3/7, a3 = 3/14, a4 = 27/49, a5 = -9/14. They say the numbers are "in principle fixed by supersymmetry Ward identities" and call string theory "a crutch". In fairness to them, they also say that (5.42) "is entirely a consequence of supersymmetry" and that the equations "do not depend on the specific string theory". One valid example is a legitimate way to find constants that supersymmetry has already fixed.

Solving them gives their (5.42), checked here by hand and by computer:

**E = e^(-9 sigma/14) F(tau) + C e^(6 sigma/7), with Delta F = (3/4) F and C constant.**

*Without the crutch.* **One reader's argument, not refereed** (the second referee's, in full in `REFEREE-2.md`, section 6; unchecked by anyone else). The label of Theorem 7 does not rest on it. It takes three inputs, none of them string theory:

- **A.** Wang and Yin's list of supervertices is complete, so (5.40) holds with some fixed constants for every supersymmetric R^4 term.
- **B.** There is a ten-dimensional IIB R^4 term with F not constant and Delta F = (3/4) F.
- **C.** The eleven-dimensional R^4 invariant exists.

Put B on a circle of radius R and C on a torus of area V. Power counting gives E = (R/l_10)^(6/7) F and E = (V/l_11^2)^(6/7) C. Nine-dimensional supergravity is unique, and matching its charge unit in the two descriptions gives R/l_10 = (V/l_11^2)^(-3/4). With sigma = log V in eleven-dimensional units, the terms are e^(-9 sigma/14) F and e^(6 sigma/7) C. Asking (5.40) to allow both gives five conditions with one solution, the five numbers above.

For C the referee cites hep-th/0305129 (abstract and closing discussion read). For 3/4 without strings they cite a supergravity loop calculation, hep-th/9706175. We have opened neither. Nobody has searched for an earlier version of this argument.

*Clash with 1009.0743.* Its eqs. (2.6) and (2.7) use the geometric Laplacian of the nine-dimensional space, with eigenvalue 4/7. The C term obeys that. The F term does not: it gives 15/14. That paper tested only the term that comes down from eleven dimensions. The operator in 1001.2535 has an extra first-order term, and with it both terms give 6/7. So it is not the Laplacian of the metric, though 1001.2535 calls it a Laplace operator. Both statements are true of different operators. With the metric's own second-order part, adding (1/3) d_sigma is the only first-order term that gives both pieces one eigenvalue, and it is then 6/7. With the true Laplacian there is no single equation. (The last version said (5.40) settles this for 6/7. That was circular: the numbers in (5.40) and 6/7 were read from the same string function.)

Distances: with l the length along sigma in the units where H^2 has curvature -1, dl = (3/sqrt(7)) dsigma. So the F term goes as e^(-3l/(2 sqrt 7)) and the C term as e^(2l/sqrt 7). Canonical distance is again length/sqrt(2).

## Theorem 7. Nine dimensions (PROVED from (5.42), 1, 3 and 4)

The section above says where the numbers in (5.42) come from: string theory, for now.

**(a) M is not compact.** Only E not identically zero is needed. If M were compact, E or -E would have a positive maximum. There d_sigma E = 0 and Delta E <= 0, but the first equation gives Delta E = (3/7) E > 0. Contradiction.

**(b) F >= 0 and C >= 0.** M is complete, so sigma runs over all real numbers on the covering space. Multiply E > 0 by e^(9 sigma/14) and let sigma -> -infinity: F >= 0. Multiply by e^(-6 sigma/7) and let sigma -> +infinity: C >= 0. By the maximum principle F is either positive everywhere or zero everywhere.

**(c) The slope bound.** |grad Lambda|/Lambda <= 1/sqrt(7) = 1/sqrt(D-2) everywhere. *Proof.* grad log E is a weighted average of the gradients of the logs of its two terms, with weights that are not negative, by (b). The first gradient has size at most sqrt(9/28 + 9/4) = 3 sqrt(2/7), by Theorem 3 for F. The second has size 2/sqrt(7), which is smaller. Multiply 3 sqrt(2/7) by sqrt(2)/6. QED

**(d) The guaranteed fall.** Within canonical distance d of every vacuum p there is a vacuum q with Lambda(q) <= pi^(1/6) exp(-sqrt(2/63) d) Lambda(p). *Proof.* One of the two terms is at least E(p)/2. If it is the C term, raise l by L: it grows by e^(2L/sqrt 7). If it is the F term, move a length L in the direction made of 3/(2 sqrt 7) parts along falling l and 1/2 part in H^2, choosing the best point of the circle as in Theorem 2(a). It grows by at least (2/pi) e^(kL), with k = sqrt(9/28 + 1/4) = 2/sqrt(7). Either way E(q) >= (1/pi) e^(2L/sqrt 7) E(p). Put L = sqrt(2) d. QED

sqrt(2/63) = 0.178 is the known rate when two extra dimensions open up. It is above 1/sqrt(56) = 0.134, the minimum proposed in 2306.16450 for D = 9.

**(e) Moving sigma alone.** If F and C are both non-zero, the cutoff falls at both ends of every line of fixed tau, at rates 1/sqrt(56) and sqrt(2/63). These are the rates for one and for two extra dimensions opening up. (The first remark of this kind is in `SEARCH.md`.)

**(f) Uniqueness.** If Gamma = SL(2,Z), acting on H^2 alone, Theorem 4 gives F = c E_{3/2}. So E is fixed up to c, C, or one constant and a shift of sigma if both are non-zero. Wang and Yin already say SL(2,Z) fixes f. Positivity supplies the growth condition.

*The first version's proof of (c)*, from the single 6/7 equation and Choquet's theorem, was read by the referee and stands as mathematics. It needs less input and gives the same bound. Its circle of exponents, centre 2/sqrt(7) from the origin and radius 4/sqrt(7), is **KNOWN**: 2506.03253, eqs. (3.26) and (3.27) and Figure 3, repeated in 2604.27835, eq. (14). With only that one equation, the blind solver finds a guaranteed rate of just 1/(3 sqrt(7)) = 0.126, and the second referee derived the same number.

# Other cases

**IIA, one scalar (conditional remark).** Eq. (3.21) of 2506.03253 is read off from the string result. It gives E = a e^(-3 phi/2) + b e^(phi/2), and positivity gives a, b >= 0. If both are positive, the cutoff falls at 1/sqrt(8) at one end and 1/sqrt(72) at the other. Those are the rates of a string and of one extra dimension. The rates are fixed; the physical picture is not proved. 1009.0743 has a different IIA equation, (2.3), but only checked it on the second term.

**D = 8: M is not compact (PROVED from eq. (6.2) of 1001.2535; no positivity).** Here E is the coefficient in the full (1PI) amplitude, at a scale fixed in Planck units, so it is a function on M. (Section 5.3 of 1505.05861 notes that supersymmetry strictly applies to a Wilsonian action, whose coefficient has no constant term in its equation but is not duality-invariant.) For the full coefficient, Delta E = 6 pi. On a compact space without boundary the integral of Delta E is zero. Contradiction. The constant 6 pi comes from the one-loop logarithm, and is essential: without it, constant E would be allowed. Changing the scale only shifts E by a constant. The other theorems are not claimed: E has no definite sign in D <= 8 (2612.37743).

**D <= 7: E is negative somewhere (PROVED from eq. (6.2) of 1001.2535 and finite volume; no unitarity).** There Delta E = -k E with k > 0, for example k = 12/5 in D = 7. Let M be complete, with finite volume, and E not identically zero. Then E < 0 somewhere.

*Proof.* Suppose E >= 0. Then Delta E <= 0, so the strong maximum principle gives E > 0 everywhere. Take a cut-off chi equal to 1 within distance R of a point, 0 beyond 2R, with |grad chi| <= 1/R. Multiply Delta E = -kE by chi^2/E and integrate by parts:

-k int chi^2 = int chi^2 |grad E|^2/E^2 - 2 int chi <grad chi, grad E>/E >= - int |grad chi|^2.

So k int chi^2 <= Vol(M)/R^2. Let R -> infinity: k Vol(M) <= 0. Contradiction. QED

*Weaker condition* **[second referee's own argument; unchecked by anyone else]**. "Finite volume" can become "volume growing no faster than a power of distance". The proof gives k Vol(B_R) <= Vol(B_2R)/R^2, and repeating it forces growth faster than any power. That is the kind of condition 2412.03640 argues for. Some such condition is needed: with Gamma trivial in D = 7, a single term of the lattice sum solves the equation and is positive everywhere.

So in any theory with this equation and such an M, no positivity rule for E alone can hold below eight dimensions. In D = 4 the four-graviton amplitude is infrared divergent, and E means the coefficient in the effective action. The negative values themselves are known (2612.37743). The reason was the blind solver's; this proof is a different one. 1001.2535 says of its general equation "we do not have a general proof", and only that it "probably" holds below D = 6. There is better support in two cases, as the second referee reports: 1505.05861, eqs. (5.5), (5.6) and (5.8), gives -12/5 in D = 7, and 1009.0743, eq. (2.12), gives -42 in D = 4.

# What has been read, and what has not

**Read by the first referee:** Theorem 1, 2(a), 3, the first part of 4, and the older proof of 7(c).

**Read by the second referee:** Theorem 2(b), the condition for uniqueness, Corollary 5, Theorem 6, the pairing argument, the nine-dimensional equations, Theorem 7, D = 8, and D <= 7.

**Unchecked by anyone but the second referee, who wrote them:**

1. The argument that the five numbers in D = 9 follow without string theory.
2. The harmonic-measure proof in Theorem 6, and the step from Euclidean growth to finite area.
3. Uniqueness and slow rate for every group whose limit set is not the whole circle.
4. D <= 7 with volume growing like a power of distance, instead of finite volume.

The wording of the repairs has not been read by a referee either.
