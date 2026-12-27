# Proofs

Nobody has refereed these. No specialist has checked them. Labels say what each step rests on.

## Setting and assumptions

M is the space of vacua (moduli space). E is the coefficient of the leading correction, R^4, to four-graviton scattering, measured in Planck units. The amplitude with its fixed supersymmetry factor removed is

f(s,t) = 8 pi G/(stu) + E + smaller terms at low energy.

1. **Exact maximal supersymmetry (32 supercharges), flat space, D = 10 IIB-type.** M = Gamma\H^2, where H^2 is the hyperbolic plane with curvature -1 and Gamma is a discrete group. Gamma can be trivial. M is complete.
2. **Supersymmetry fixes a Laplace equation**: Delta E = (3/4) E. KNOWN: Green and Sethi, hep-th/9808061; amplitude derivation by Wang and Yin, 1502.03810.
3. **Unitarity and a dispersion relation**: for fixed small t <= 0, A/s^4 -> 0 at high energy, where A = s^4 f. Then E = (2/pi) integral ds Im A(s,0)/s^5 >= 0. KNOWN in D = 9, 10, 11: eq. (11) of 2612.37743; also 2102.02847. The graviton pole drops out. R89 in this repo gives the averaged version. E is strictly positive, because gravitons scatter.
4. **Distances and cutoff.** Canonical distance is d = r/sqrt(2), with r the hyperbolic distance. The gravity cutoff is *defined* as Lambda = E^(-1/6) in Planck units, as in 2310.07213. Linking this to an actual tower of particles is not proved here.

Neither string theory nor SL(2,Z) duality is assumed. Neither is any behaviour of E at the edge of M.

## Theorem 1. M is not compact (PROVED, given 1 to 3)

If M were compact, E would have a maximum. There Delta E <= 0. But Delta E = (3/4)E > 0. Contradiction.

The same argument shows E is not constant, so no continuous symmetry acting transitively on M is exact. (The second part was already R40 and R89, Corollary 2.)

## Theorem 2. From every vacuum the cutoff falls in some direction (PROVED, given 1 to 4)

For every vacuum p and every distance r there is a vacuum q, at the end of a geodesic of length r, with

E(q) >= P_{1/2}(cosh r) E(p) >= (2/pi) e^{r/2} E(p).

So Lambda(q) <= (pi/2)^{1/6} exp(-d/sqrt(72)) Lambda(p).

*Proof.* Lift E to H^2. Its mean over the circle of radius r about p solves the radial equation, is regular at r = 0, and starts at E(p). So it is P_{1/2}(cosh r) E(p). Some point on the circle has at least the mean value. For the second inequality use P_{1/2}(cosh r) = (1/pi) integral_0^pi (cosh r + sinh r cos a)^{1/2} da. The bracket is e^r cos^2(a/2) + e^{-r} sin^2(a/2) >= e^r cos^2(a/2), and the integral of cos(a/2) from 0 to pi is 2. QED

Lengths here are along a geodesic in the covering space. In M itself, q can be closer to p than r if Gamma folds the path back.

## Theorem 3. The cutoff never changes faster than the string rate, even in the interior (PROVED, given 1 to 4)

|grad log E| <= 3/2 everywhere on M. In canonical distance, |grad Lambda|/Lambda <= 1/sqrt(8) = 1/sqrt(D-2).

*Proof.* Lift E to H^2. Look at all positive solutions of Delta f = lambda f with lambda = 3/4. By Harnack's inequality, those with f(o) = 1 form a compact set, and isometries move any point to o. So the largest slope over all solutions and points is reached, by some f at o. Put u = log f and Q = |grad u|^2. Then Delta u = lambda - Q. At o, grad Q = 0 and Delta Q <= 0. Bochner's formula with curvature -1 gives

(1/2) Delta Q = |Hess u|^2 - <grad u, grad Q> - Q.

grad Q = 0 means Hess u kills grad u. In two dimensions the Hessian then has one non-zero entry, its trace lambda - Q. So 0 >= (lambda - Q)^2 - Q, which gives sqrt(Q) <= 1/2 + sqrt(1/4 + lambda) = 3/2. QED

Equality holds for f = y^{3/2}, the pure tree-level string term. Gradient estimates of this kind are standard mathematics. We did not open a source for this exact one, so the proof is given in full.

This is the bound that 2310.07213 says it finds "evidence" for from string examples. Positivity is essential: `verify.py` breaks the bound with a solution that changes sign.

## Theorem 4. No growth assumption is needed for uniqueness (PROVED, given 1 to 3 and M of finite area)

E = sum over cusps i of c_i E_i, with c_i >= 0. Here E_i is the Eisenstein series of cusp i with s = 3/2. If Gamma = SL(2,Z), then E = c E_{3/2}, which is the string answer up to one number.

*Proof.* By Theorem 1 there is at least one cusp. Near a cusp of width 1, write E = sum_n a_n(y) e^{2 pi i n x}. Since E > 0, |a_n| <= a_0 for every n. The equation gives a_0 = c y^{3/2} + d y^{-1/2}, and a_n = sqrt(y) times a mix of K_1(2 pi|n|y), which decays, and I_1(2 pi|n|y), which grows exponentially. The bound kills every I_1. So E - c y^{3/2} -> 0 at the cusp, and c >= 0 because E > 0. Each E_i converges (3/2 > 1), behaves as y^{3/2} at its own cusp and tends to 0 at the others. So w = E - sum c_i E_i tends to 0 at every cusp. If w is not zero, it has a positive maximum or a negative minimum, and Delta w = (3/4) w forbids both. QED

Green and Sethi had to say "if we assume power law behavior" at this point. Positivity supplies it.

## Theorem 5. E cannot come arbitrarily close to zero (PROVED only with the extra assumption 5)

5. **Calculable infrared.** For -delta <= t < 0, the part of the cut with s' < delta contributes at most eta to f(s,t), on a fixed energy window [a,b] with a much bigger than delta. This holds in every vacuum, with delta * eta -> 0 as delta -> 0. In words: at low enough energy the graviton pole beats graviton loops, uniformly over vacua.

*Claim.* There is epsilon > 0 with E >= epsilon in all vacua.

*Proof.* Suppose E_n -> 0 along some vacua. Im A(s,0) >= 0, so Im A_n(s,0)/s^5 has total mass tending to 0. The optical theorem gives Im A(s,0) >= C(s) integral dOmega |A(s,theta)|^2, with C(s) > 0. So f_n -> 0 in the square-integrable sense for s in [a,b] and -delta < t < -delta/2. Now use the dispersion relation at such t. The cuts with s' > delta obey |Im A(s',t)| <= Im A(s',0). Their contribution is a Cauchy transform of a measure whose mass tends to 0, so it tends to 0 as a distribution on [a,b]. The cuts with s' < delta give at most eta. So f_n tends to 8 pi G/(stu) up to eta. The pole has size at least 8 pi G/(b^2 delta), which beats eta for small delta. So the limit is not 0. Contradiction. QED

This gives no value for epsilon. The numerical minimum in 2612.37743 is 0.114(3) in D = 10, in its normalisation, where the string minimum is 0.1389. The argument was written last and is the least checked part of this file.

## Corollary 6. Every far limit is a string limit (given 1 to 5 and finite area)

At cusp i, E tends to c_i y^{3/2} + O(y^{-1/2}). Theorem 5 forbids c_i = 0. So in *every* infinite-distance limit Lambda falls as exp(-d/sqrt(8)), exactly the rate of an emergent string.

If Gamma has infinite area this fails. Solutions exist that fall only at 1/sqrt(72), so finite area is doing real work.

## Nine dimensions (PROVED, given the equation of Green, Russo and Vanhove, 1001.2535)

M is the line (coordinate nu) times Gamma\H^2, with

[(7/4)(nu d_nu)^2 + (1/2) nu d_nu + Delta] E = (6/7) E.

*Claim.* |grad Lambda|/Lambda <= 1/sqrt(7) = 1/sqrt(D-2) everywhere.

*Proof.* Positive solutions with E(o) = 1 form a compact convex set, so each is an average of extremal ones (Choquet). For an extremal solution, shifting nu gives another solution, and Harnack bounds it by a multiple of the original. So extremality makes it proportional, and E = nu^a g with g a positive eigenfunction on H^2. The extremal ones there are g = P(tau, xi)^s, with P the Poisson kernel and s >= 1/2 (KNOWN; textbook result, source not opened). The equation then says (7/4)a^2 + a/2 + s(s-1) = 6/7. In canonical variables X = a sqrt(7/2), Y = s sqrt(2), the gradient of log E is a vector of length sqrt(X^2 + Y^2), and (X,Y) lies on the circle

(X + 1/sqrt(14))^2 + (Y - 1/sqrt(2))^2 = 16/7.

The centre is sqrt(4/7) = 2/sqrt(7) from the origin and the radius is 4/sqrt(7). So the gradient is at most 6/sqrt(7). For an average, grad log E is a weighted average of such vectors, so the bound survives. Divide by 6. QED

## IIA, one scalar (conditional on eq. (3.21) of 2506.03253)

That equation is (d_phi^2 + d_phi) E = (3/4) E, so E = a e^{-3 phi/2} + b e^{phi/2}. Positivity at both ends gives a, b >= 0. A uniform lower bound makes both positive. The two limits then have rates 1/sqrt(8), a string limit, and 1/sqrt(72), the rate for an eleventh dimension opening up. So a decompactification limit is *forced*.

Caution: eq. (2.3) of 1009.0743 gives d_phi^2 E = (1/4) E for IIA. The loop term obeys both equations, but the tree term obeys only the first. We have not derived either from supersymmetry.

## Where it stops

- D <= 8: loops spoil the definite sign (2612.37743), and the string coupling is itself one of the moduli, so "tree level only" does not cover all of M. Nothing is claimed.
- The next coefficient, D^4R^4: in D = 10 a loop term of order s log s comes in before it, so its forward positivity is not clean. Not used.
