# Proofs

*26 December 2026. Written by one AI agent. A second AI agent read every proof line by line ([REFEREE.md](REFEREE.md)), rederived the main steps and found them correct. After that, three statements changed: the D = 4 condition under Hypothesis S_k and in Corollary 2, the full conditions in Corollary 1 item 1, and the wording of what Corollary 2 shows. The arguments themselves are as refereed, except the short remark that the graviton pole drops out, which the referee supplied. **No specialist has checked this.***

## Setting

F(s,t) with s + t + u = 0 is the four-graviton amplitude with its supersymmetry factor removed (the full amplitude is roughly s^4 F). At low energy

F = kappa^2/(stu) + g0 + g2 (s^2+t^2+u^2) + g3 stu + g4 (s^2+t^2+u^2)^2 + ...

Tree level with a mass gap M: F is meromorphic, and apart from the massless pole it is analytic for |s|, |t|, |u| < M^2. Its poles at s = m^2 have residues

A_m(t) = sum_J rho_{m,J} P_J(1 + 2t/m^2), with rho_{m,J} >= 0,

and the mirror poles at u = m^2. P_J is the Gegenbauer polynomial for SO(D-1), with P_J(1) = 1, D >= 4 an integer. Each residue is a polynomial in t. Write t = -q^2 and w = s(s+t).

**Rule k.** Divide by w^(k+1) and integrate over a large circle at fixed t. If F/s^(2k) -> 0 the circle drops out, leaving

f_k(t) = sum over states of rho P_J(1+2t/m^2) K_k(m,t), K_k = (2m^2+t) / (m^2(m^2+t))^(k+1).

Here f_k(t) is the coefficient of w^k in the low-energy expansion. The massless pole is -kappa^2/(tw), so it drops out for k >= 0:

f_0 = g0 + 2 g2 t^2 + ..., f_1 = 2 g2 - g3 t + 8 g4 t^2 + ...

These are the published rules (2406.12959, eq. 3.16). At t = 0 rule k would read f_k(0) = sum 2 rho/m^(4k+2). In particular g2 = sum rho/m^6. The question is whether that may be used if the rule is only known for t < 0.

**Hypothesis S_k (smeared rule k).** Let psi(r) = (1-r)^N for r < 1 and zero beyond, with N fixed below. For all small enough eps, the smeared partial sums over m < Lambda_i tend, along some sequence Lambda_i -> infinity, to the smeared low-energy side:

int_0^eps q^(D-3) psi(q/eps) [sum over m < Lambda_i] dq -> int_0^eps q^(D-3) psi(q/eps) f_k(-q^2) dq.

It holds, for example, if F_0/s^(2k) -> 0 at each small t < 0 along circles between the poles, and is bounded there by a constant times q^(-a) with a < D-2. Here F_0 = F - kappa^2/(stu) is F with the graviton pole subtracted. The pole alone has a = 2, so in D = 4 the condition would fail for F itself and its smeared value is infinite. Nothing is lost by subtracting it: as kappa^2/(stu) = -kappa^2/(tw), its circle integral in rule k is exactly zero for k >= 0. For D >= 5 one can use F itself. "F/s^(2k) -> 0, smeared" below has this meaning.

## Theorem A (the forward limit comes for free)

**S_k implies that sum rho/m^(4k+2) converges and equals f_k(0)/2. For k = 1: g2 = sum rho/m^6.**

### Step 1. The spin disappears

Put two unit vectors n, n' on a sphere of radius m/2 in R^(D-1). Their straight-line distance is q = m sin(theta/2), so cos(theta) = 1 - 2q^2/m^2. The argument of P_J is therefore the cosine of the angle between two points at distance q.

Call a function phi(|x-x'|) positive definite on R^n if the double integral of phi(|x-x'|) h(x) h(x') is never negative. Below, phi is an average, with positive weights, of

chi_a(|x-x'|) = volume of the overlap of two balls of diameter a centred at x and x' = int 1_ball(x-y) 1_ball(x'-y) dy.

For such phi, on the sphere, the addition theorem P_J(n.n') = const x sum_i Y_i(n) Y_i(n') with const > 0 gives

int phi(q) P_J(cos theta) sin^(D-3)(theta) d theta >= 0, for every m and every J. (1)

If R^(D-1) sits inside a larger R^n, (1) still holds for phi positive definite on R^n.

### Step 2. Rewrite the smeared kernel

With y = q^2/m^2,

sin^(D-3)(theta) d theta = (2/m)^(D-2) q^(D-3) (1-y)^((D-4)/2) dq.

So

Lambda_eps(m,J) := int_0^eps q^(D-3) psi(q/eps) P_J K_k dq = 2 m^(-4k-2) (m/2)^(D-2) int phi(q) P_J sin^(D-3)(theta) d theta,

phi(q) = psi(q/eps) W(q^2/m^2), W(y) = (1 - y/2)(1-y)^(-c), c = k + D/2 - 1 >= 1.

The Taylor coefficients of W are non-negative: with (c)_n = c(c+1)...(c+n-1), the n-th one is (c)_{n-1}/(n-1)! x [(c+n-1)/n - 1/2].

### Step 3. A one-variable lemma

Let n = D-1 if that is odd and n = D otherwise. Let N = (n+3)/2. (D = 11: n = 11, N = 7. D = 10: n = 9, N = 6. D = 4: n = 3, N = 3.)

**Lemma 1.** There's a delta0(D,k) > 0 such that for 0 <= d <= delta0 the function phi(r) = (1-r)^N W(d r^2), zero for r >= 1, obeys (-1)^j phi^(j) >= 0 on (0,1) for j = 0,...,N.

*Proof.* By Leibniz, (-1)^j phi^(j) is a sum over i of C(j,i) (-1)^i [N!/(N-j+i)!] (1-r)^(N-j+i) (d/dr)^i W(d r^2). The i = 0 term is at least [N!/(N-j)!] (1-r)^(N-j), since W >= 1. Terms with even i are non-negative. Those with odd i are at most C(j,i) [N!/(N-j+i)!] (1-r)^(N-j) w_i(d), where w_i(d) is the value of the derivative at r = 1. It's the largest value, as all Taylor coefficients are non-negative. Each w_i(d) with i >= 1 tends to 0 with d. QED.

`scripts/delta0.py` finds safe values in exact fractions. For D = 11, k = 1 it's delta0 = 1/100, so eps = M/10 will do.

**Lemma 2.** Such a phi is an average, with positive weights, of chi_a on R^n.

*Proof.* Write p = (n-1)/2, an integer, so N = p+2. The overlap volume satisfies chi_a'(r) = -C (a^2-r^2)^p for r < a, with C > 0. Put R = r^2, A = a^2 and G(R) = -phi'(r). Define mu(A) = (1/(C p!)) (-d/dA)^(p+1) G(A). G vanishes at R = 1 with its first p derivatives, since phi has a zero of order N = p+2 there. Taylor's formula with remainder then gives G(R) = C int_R^1 (A-R)^p mu(A) dA. Integrating in r, phi(r) = int chi_a(r) mu(a^2) 2a da.

It remains to see mu >= 0. In terms of r, -d/dR = -(1/2r) d/dr. Say g is in class [j] if (-1)^i g^(i) >= 0 for i = 0,...,j. Lemma 1 says -phi' is in [N-1]. If g is in [j], then -g' is in [j-1], and multiplying by 1/(2r), whose derivatives alternate in sign to all orders, keeps it in [j-1] by Leibniz. After p+1 = N-1 steps the result is in [0], so mu >= 0. Finally phi(0) is finite, so monotone convergence makes the average well defined at r = 0. QED.

By scaling, phi(q) = psi(q/eps) W(q^2/m^2) is the function of Lemma 1 with r = q/eps and d = eps^2/m^2 <= eps^2/M^2. So:

**(2) Lambda_eps(m,J) >= 0 for every m >= M and every J, once eps^2 <= delta0 M^2.** No estimate depended on J.

### Step 4. Let eps go to zero

Let N_eps = int_0^eps q^(D-3) psi(q/eps) dq. For one fixed state, Lambda_eps/N_eps -> 2/m^(4k+2). For any finite set of states, (2) and S_k give

sum over the set of rho Lambda_eps/N_eps <= average of f_k over 0 < q < eps.

Let eps -> 0: the sum over the set of 2 rho/m^(4k+2) is at most f_k(0). So the full series converges, with sum <= f_k(0).

Now |P_J| <= 1 on the interval and K_k <= const x m^(-4k-2) for small q. So the series for rule k converges absolutely and uniformly for 0 <= q <= eps. Its sum is continuous, and its smeared values agree with those of f_k for all small eps. Hence the two agree at q = 0. QED.

*Remarks.* (i) The same proof covers any rule whose kernel is m^(-r) W(q^2/m^2) with W analytic at 0 and W(0) > 0, any continuous positive spectrum above a gap, and any low-energy side whose smeared average stays bounded. It fails for the rule with the graviton pole, as it must: there the average is infinite. (ii) A smearing function that vanishes at q = 0 can't work, because a positive definite function is largest at 0. The code confirms this.

## Theorem B (no smearing, but one more input)

**Suppose rule k holds at each small t < 0 with a little room to spare: for some eta > 0, the sums over X <= m < 2X of |A_m(t)| are at most C X^(4k+2-eta), with C bounded on compact subsets of -t0 < t < 0. Suppose also that for some finite number n, however large, sum of A_m(0)/m^(4n+2) converges and equals f_n(0) and rule n holds on -t0 < t <= 0. Then sum rho/m^(4k+2) converges and equals f_k(0)/2.**

The unsubtracted relation, absolutely convergent and locally bounded for t < 0, says sum |A_m(t)|/m^2 is finite, so it gives room to spare for k = 1 (eta = 4). The second condition says only that F grows no faster than *some* power of s in the forward direction.

*Proof, part 1: growth just above t = 0.* Write P_J(1+2x) = sum_j p_{J,j} x^j with p_{J,j} >= 0, and a_j = sum rho p_{J,j} m^(-4n-2-2j). We show a_j <= C beta^j. This is Martin's classic argument, adapted.

Suppose a_0,...,a_{j-1} are finite. Multiply rule n by the j-th t-derivative of (-t)^((D-4)/2+j) psi_j(q/eps), where psi_j is the smearing function for dimension D+2j. Integrate, and move the derivatives onto the rule. No boundary terms appear, because the weight vanishes to high enough order at both ends. The swap with the sum is fine because rule n converges uniformly for t <= 0. On the state side the j-th derivative of P_J K_n has two parts. Terms with fewer than j derivatives on P_J are bounded by sums of a_0,...,a_{j-1}. The term with all j on P_J is a Gegenbauer polynomial for dimension D+2j, times K_n, times a positive number, smeared with weight q^(D+2j-3) psi_j. That's non-negative for small eps by (2) in dimension D+2j. Taking eps -> 0 as in step 4, a_j is finite.

Now compare Taylor coefficients at t = 0. With m^(4n+2) K_n = sum_l h_l (t/m^2)^l and h_0 = 2, we get 2 a_j <= |f_{n,j}| + sum_{l>=1} |h_l| M^(-2l) a_{j-l}. f_n is analytic at 0 because of the gap, so |f_{n,j}| <= C beta^j for some beta. Take beta large enough that sum_{l>=1} |h_l| (M^2 beta)^(-l) <= 1. Induction gives a_j <= C beta^j. So sum A_m(t1) m^(-4n-2) converges for some t1 > 0.

*Part 2: squeezing.* Let B_X(t) be the sum over X <= m < 2X of |A_m(t)|. For complex |t| <= t1, B_X(t) <= B_X(t1) <= C X^(4n+2), because the p_{J,j} are non-negative. On the segment -b <= t <= -a, B_X(t) <= C_a X^(4k+2-eta). The logarithm of a sum of moduli of analytic functions is subharmonic, so the two-constants theorem applies in the disc with the segment removed:

B_X(0) <= C X^((4k+2-eta)(1-omega) + (4n+2) omega),

where omega is the harmonic measure of the outer circle seen from t = 0. With b fixed and a -> 0, omega -> 0, since the end of a segment is a regular boundary point. Choose a so that the exponent is below 4k+2-eta/2. Summing over X = M 2^i, sum A_m(0) m^(-4k-2) converges. Then |A_m(t)| <= A_m(0) for small t < 0, so the sum is continuous at 0 and equals f_k(0). QED.

## Proposition C (what goes wrong without it)

**For every D >= 4 there are positive couplings with a mass gap, even spins only and finitely many states below any mass, whose g2 rule converges absolutely (level by level) at every small t < 0, has g2 = 0, and diverges at t = 0. There are two kinds:**

- **E1: the unsubtracted sum of |A_m(t)|/m^2 also converges at every small t < 0.**
- **E2: F/s^2 -> 0 at every small t < 0, and the low-energy sides of all rules k >= 1 are analytic at t = 0. It has Regge growth s^(2 + alpha' t).**

*Proof.* Let p = (D-1)/2 and G_L(q) = L^p e^(-L q^2). On R^(D-1) its Fourier transform is a positive constant times e^(-b^2/4L), which increases with L. So G_L - G_L' is positive definite for L > L', and by restriction to the sphere all its Gegenbauer coefficients are positive for every m. Set m_i = 2^(i+12) M and

A_i(t) = m_i^6 [G_{L_i}(q) - G_{L_{i-1}}(q)] for i = 1, 2, ...

As K_1 = m^(-6)(2 + r(y)) with r(y) = O(y), the g2 rule telescopes. For q > 0

sum_i A_i K_1 = -2 G_{L_0}(q) + sum_i { G_{L_i}(q) - G_{L_{i-1}}(q) } r(q^2/m_i^2).

At q = 0 the partial sums are 2(L_i^p - L_0^p), which diverge. The last series is at most C q^2 sum_i L_i^p m_i^(-2), so it tends to 0 with q. The low-energy side therefore tends to -2 L_0^p, *negative*, though every coupling is positive. Add one spin-0 state of mass M with rho/M^6 = L_0^p, and the limit is exactly 0.

E1 is L_i = L_0 + i^2: the terms of the unsubtracted sum fall like 16^i i^(2p) e^(-q^2 i^2). E2 is L_i = L_0 + i, in units of 1/M^2: terms are bounded by 4^(-i) i^p e^(|t| i) near t = 0, so f_1, f_2, ... are analytic there. Define F as w times the convergent sum of A_i (2m_i^2+t)/(X_i(X_i-w)), X_i = m_i^2(m_i^2+t). That sum tends to 0 between the poles. (This F is symmetric under s <-> u only.)

*Even, finite spins.* Keep only even J. That replaces A_i(z) by half of A_i(z) + A_i(-z), and the second piece is of order e^(-L_i m_i^2/2), so its sum is tiny and analytic. Then drop spins above some J_i, chosen so the dropped part at t = M^2/4 is below 2^(-i). Both changes shift the limit by a finite, small amount, which the scalar's coupling absorbs. QED.

*What excludes them.* E1 breaks the last condition of Theorem B: rule 2 converges at t = 0, but its sum isn't analytic there, which a gap forbids. E2 has no room to spare. Neither obeys S_1; smeared partial sums grow without limit (checked in `evader.py`). We haven't made either one symmetric under exchange of s and t. So they show that the g2 rule alone isn't enough. They aren't candidate theories.

## Proposition D (the power 2 can't be relaxed)

X = 1/(1-s) + 1/(1-t) + 1/(1-u) - (s^2+t^2+u^2) is fully crossing symmetric, exchanges one spin-0 state with positive coupling, has g2 = 0, and X/s^2 -> -2 at fixed t. So "F/s^2 -> 0" can't be weakened to "F/s^2 bounded" using four-point conditions alone. (Expand: the geometric series gives s^2+t^2+u^2 with coefficient 1.) QED.

## Corollary 1 (eleven dimensions)

**Take a tree-level theory in flat 11D with full Lorentz symmetry, 32 supercharges, exactly one massless multiplet and a mass gap. By Bossard, Howe and Stelle (1009.0743, section 2) g2 = 0.**

1. **If S_1 holds (F/s^2 -> 0, smeared), no massive state couples to two gravitons.** The same follows from the unsubtracted relation at each small t < 0, absolutely convergent and locally bounded there, plus a forward amplitude bounded by some power of s. (Theorem A, or B with k = 1.)
2. **If the circle integrals themselves vanish, F = kappa^2/(stu) + g0. If F -> 0 as well, F = kappa^2/(stu).** (With no massive poles, F - kappa^2/(stu) is entire in s at fixed t and grows slower than s^2. So it's linear in s, and by s-u symmetry independent of s. By crossing it's a constant.)
3. **If in addition s^2 F -> 0 at even one t < 0, as the literature assumes at every t < 0, then kappa = 0.** (kappa^2/(stu) falls only as 1/s^2.)

So under the literature's own high-energy assumption there's no such theory with gravity in it.

## Corollary 2 (some coupling or mass must depend on a field, 4 <= D <= 11)

**Take a tree-level theory with 32 supercharges in D dimensions, 4 <= D <= 11, one massless multiplet, a mass gap, and at least one massive state coupled to two gravitons. Suppose S_0 and S_1 hold, as they do if F -> 0 in the smeared sense (in D = 4, with the graviton pole subtracted first, as above). Then g0 and g2, measured in Planck units, can't both be independent of the scalar fields.**

*Proof.* Theorem A gives g0 = sum 2 rho/m^2 > 0 and g2 = sum rho/m^6 > 0. By 1009.0743, eqs (2.20) and (2.21), an R^4 term with constant coefficient needs (D-8)(D-11) = 0, and a D^4R^4 term with constant coefficient needs (D-7)(D-12) = 0. No D satisfies both. QED.

So at least one mass or coupling of the massive states must change, in Planck units, as some scalar changes. In string theory the dilaton or another modulus does this. This doesn't show that the weak-coupling dial itself is a field, since a theory could have a second, fixed parameter. D = 11 has no scalars, so there "can't both be independent of the scalars" means that no such theory exists, which is Corollary 1 again.
