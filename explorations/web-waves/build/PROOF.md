# Proofs

Written by the builder, 28 December 2026. **One separate agent has since refereed it**: see [the referee's report](../checks/referee-1.md). A second agent then checked the referee's repairs, filled the gap in one and strengthened another: see [check 2](../checks/check-2.md). Corrections are marked "Corrected" below. Parts marked "new" in check 2 have been checked by nobody. No specialist has read any of this.

**Three conditions apply throughout (added after refereeing):**

- **One route.** The spacetime is globally hyperbolic, and the light ray is the only causal curve from x to y. "No focal points" isn't enough. If there's a second route the interval is thick, F = 0, and the rule gives nothing.
- **Strength on the light cone only.** That's the whole response for a scalar with conformal coupling in flat, de Sitter or any other conformally flat space. An ordinary massless scalar, or a gravitational wave, also has a tail inside the cone in most expanding universes. This rule doesn't give it.
- **High density.** "Exact" means in the limit of infinite density, with a source of compact support.

## 0. Setting

- A web is a Poisson sprinkling of density rho. For x before y, I(x,y) is the set of web points between them and n is their number.
- An **interval rule** gives each pair a weight F that depends only on n and on the order of the points of I(x,y). The response is

      G(x,y) = (sqrt(rho) / 2 pi sqrt 6) * F(I(x,y)),    field(y) = (1/rho) sum over x of G(x,y) J(x).

  The link rule is F = 1 if n = 0, else 0. Units with rho = 1 make this a statement about the web alone.
- Write g_n = Gamma(n+1/2) / (n! sqrt pi), which falls like n^(-1/2). (g_0 = 1.)
- Along the light ray from x to y let lambda in [0,1] be affine length, and let E(t,s) be the 2x2 Jacobi matrix: E'' = -(tidal matrix) E in t, E = 0 and E' = 1 at t = s. Put **b(t,s) = sqrt(det E(t,s))**. In flat space b = t - s. We assume no focal point on the ray, so b > 0.

## 1. The exact mean of any interval rule (PROVED)

**Lemma 1.** Fix a ray and let y - x tend to it, with tau^2 the squared proper time. Then

    volume of I(x,y) -> (pi/24) tau^4 c,   c = 6 int_0^1 b(1,w) b(w,0) / b(1,0) dw,

and given n the points of I(x,y) are n independent points of a fixed plane-wave interval, whatever tau is.

*Why.* Boost along the ray while shrinking the thin directions. The metric tends to the Penrose limit of the ray, a plane wave, which has a scaling symmetry that changes tau and nothing else in the order. In the plane wave the condition "z lies between x and y" at affine position w reads: a quadratic form Q(z_perp) + (null offset) lies in an interval of length proportional to tau^2, with det Q proportional to [b(1,0) / (b(1,w) b(w,0))]^2. This is the composition rule for Jacobi matrices. Integrating over offset and z_perp gives weight b(1,w)b(w,0)/b(1,0). The volume formula is Hamilton's (zenodo 23851814, needle factor c), but Hamilton proves the limit only for small regions. **Corrected:** along a whole ray it needs the one-route condition above and the argument in section 3 of check 2. A determinant formula of this kind for every chain count is in Pellegrin (zenodo 23425395, eq. 3.10) for fixed-polarisation vacuum waves. ∎

**Proposition 1.** As rho grows, the mean response of the rule F tends to delta(tau^2)/(2 pi) times

    c^(-1/2) * sum_n g_n E[F | n],

where E[.|n] is over n independent points of the plane-wave interval. The true response on the cone is Delta^(1/2) delta(tau^2)/(2 pi), with Delta^(1/2) = 1/b(1,0) (van Vleck). So

    **strength = R * sum_n g_n E[F|n],   R = b(1,0) / sqrt(c),   and a right rule needs  sum_n g_n E[F|n] = X := 1/R.**

*Proof.* n is Poisson with mean mu = rho (pi/24) c tau^4, and int d(tau^2) e^(-mu) mu^n / n! = (1/2) sqrt(24/(pi rho c)) Gamma(n+1/2)/n!. The rest is the constant in the link rule. The limit under the integral over x is dominated: |F| is bounded and vanishes for n >= n1, and near y the measure is of order r dr. (**Gap, now filled:** this needs volume >= const * tau^4 for every x in the source at once. See section 3 of check 2.) ∎

For a flat expanding universe b, c reduce to R = a_x a_y / sqrt A. For a straight ray in flat or de Sitter space the plane wave is flat, so **every interval rule fixed in flat space is exactly right in de Sitter space (PROVED).**

## 2. No fixed rule is exact (PROVED)

**Theorem A.** Let F be any interval rule with S = sum_n g_n n sup|F_n| finite. It can't have strength 1 on every ray, even if we only allow flat expanding universes with matter that obeys the null energy condition.

*Proof.* In an expanding universe the n points have density p(w) proportional to w(1-w) a^4 in conformal position w. Change the universe and E[F|n] changes by at most 2 n sup|F_n| times the total variation between the two densities. Take 1/a to be convex and decreasing, equal to 1 for w > d and rising to 2 as w falls to 0. Convex 1/a is the null energy condition. As d -> 0, p tends to its flat value in total variation (the change is O(d^2)), so sum_n g_n E[F|n] -> 1. But X = sqrt A/(a_x a_y) -> 2. ∎

- **How many points it takes. Corrected.** We said that a rule needs n of order 1/d^2 to see a change in the first fraction d of the ray. That's **FALSE**: three points are enough if the weights have size 1/d^2. What's proved is that n times the size of F must reach order 1/d^2.
- **Corollary (PROVED).** In any big-bang universe with a_x -> 0 and A staying finite and positive, a fixed rule with sum g_n sup|F_n| finite has strength at most R times that sum. So it tends to **zero** for sources near the bang. No fixed rule works at every redshift.
- **What this doesn't cover.** Rules that look outside I(x,y), rules whose sum S diverges, and rules whose window grows with something the web can count, such as the number of points in the past of y.

**Weaker condition (added by the second check).** Theorem A needs only sum g_n sup|F_n| finite, and it holds in empty space too. The proof is in [check 2](../checks/check-2.md), and nobody else has read that part.

## 2b. No fixed rule is right at first order in curvature (PROVED)

*Argued by the referee, then proved again in a stronger form by a separate agent. The full proof is Theorem 1 in [check 2](../checks/check-2.md).*

**Theorem D.** Let F be a fixed interval rule with sum_n sup|F_n| finite and strength not zero in flat space. Then there's a u_0 > 0 such that F is wrong at first order in curvature for every thin sheet of matter within a fraction u_0 of either end of the ray. The universes can be smooth, flat and expanding, and obey the null and dominant energy conditions.

*Why.* A sheet at a fraction u along the ray changes the strength needed by an amount proportional to u. Only a fraction 3u^2 of the points lie on its near side, and the rest hardly notice it. By Cauchy-Schwarz the rule's response is at most 2 sqrt(2) M u^2, with M = sum sqrt(n) g_n sup|F_n|. For small u that's too little.

**Read it carefully:**

- It says that each rule has a tide it gets wrong. It doesn't say that one tide beats every rule: for any one tide from ordinary matter, a three-point rule can be right at first order.
- **The condition can't be dropped.** With weights that die away more slowly (only sum g_n sup|F_n| finite), a single fixed rule can be *exactly* right on every ray whose tides are gentle and vary slowly. That's Theorem 3 in check 2. Nobody has checked it, and its noise may be unbounded.

## 3. A fixed rule can be as good as you like (PROVED)

Let p_k be the chance that k random points of the interval, taken in some order, form a chain, divided by the flat value 12^(k-1) 6 k!/(k (2k-1)! (2k+1)!). Given n, the number C_k divided by (n choose k) and that flat value is an **unbiased** estimate of p_k. Products p_j p_k also have unbiased estimates, from disjoint sets of points.

**Lemma 2. The p_k fix X in any spacetime.** Put Phi(m) = sum_k p_k m^k / (2k+1)! (with p_0 = 1). Then

    X = lim 2 sqrt(m) exp(-sqrt(m/c)) Phi(m)  as m -> infinity,

and c is itself read off from the growth rate of Phi.

*Proof.* Repeating the integral of Lemma 1, the mean number of k-chains is proportional to I_k = b(1,0)^(-1) int prod b(w_(i+1), w_i) dw, with flat value 1/(2k+1)!, and p_k = I_k (2k+1)!/c^k with c = 6 I_1. So Phi(m) = Psi(1)/b(1,0) at L = m/c, where Psi(t) = b(t,0) + L int_0^t b(t,s) Psi(s) ds. Since b(t,s) = (t-s) h(t,s) with h smooth, h = 1 and h_t = 0 at t = s, the second derivative satisfies |b_tt(t,s)| <= M(t-s). Differentiate twice: Psi'' = L Psi + b_tt(t,0) + L int b_tt(t,s) Psi ds. **Corrected step:** b > 0 and Psi = b + L int b Psi, so the last two terms together lie between the smallest and largest value of b_tt/b, times Psi. That ratio is bounded because there's no focal point. So Psi'' = (L + O(1)) Psi, with Psi(0) = 0, Psi'(0) = 1, and hence Psi(1) = exp(sqrt L)/(2 sqrt L) * (1 + O(1/sqrt L)). Therefore Phi(m) ~ b(1,0)^(-1) sqrt(c) exp(sqrt(m/c))/(2 sqrt m), and b(1,0)^(-1) sqrt c = X. ∎

(For an expanding universe this is the blind agent's equation psi'' = lam a^4 psi.)

**Theorem B.** Let K be a compact family of rays: tidal matrices bounded and equicontinuous along the ray, no focal points up to and including the ends. For every eps > 0 there's a bounded interval rule, using intervals with n in a fixed finite window and a fixed finite sum of chain counts and products of them, whose strength is within eps of 1 on every ray of K. It's exact in flat and de Sitter space.

*Proof.* X, c and all the p_k are continuous on K. By Lemma 2, two rays with the same p_k for all k have the same X. So X is a continuous function on the compact image of K under (p_2, p_3, ...). Polynomials in the p_k are dense there (Stone-Weierstrass), so some polynomial P(p) has |P/X - 1| < eps, and we can normalise P = 1 in flat space. Take F = w(n) times the unbiased estimate of P given n, with sum g_n w(n) = 1 over a window n0 <= n < n1, n0 at least the total number of points used in P (**corrected** from "the degree of P"). Then sum g_n E[F|n] = P exactly. ∎

There's no bias from non-linear functions of noisy counts, because F is linear in the unbiased estimates.

## 4. Scatter (upper bound PROVED after repair; the fixed ratio PROVED with the referee's lower bound, since checked)

**Corrected.** As first written, three things here were wrong or missing:

- The bound fails for a source that vanishes on the cone but not inside it. J^2 should be its largest value across the thickness, at each time and direction. The limit needs J continuous at the cone.
- Step 3 is false near the observer. L and L' should be times back from y, not distances.
- Two upper bounds say nothing about a ratio. The referee supplied the missing lower bound for links, and check 2 confirmed it with a cleaner proof. So the fixed ratio follows, for a source of a given shape on a dense enough web.

**Theorem C.** In flat space let F be bounded by B and zero for n >= n1, and let J be bounded, supported within duration T. Then

    Var field(y) <= C(F) rho^(-1/2) * int r dr dOmega J^2,

the same power of density, distance and duration as the bound for links. As rho grows, sqrt(rho) Var tends to a quadratic form in J that is homogeneous under stretching J in time. So for a source of any given shape, **the ratio of the two rules' scatter tends to a fixed number that doesn't depend on duration or density**, and for a thin distant pulse it doesn't depend on distance.

*Proof.* The diagonal part is (const/rho) rho int E[F^2] J^2, and int d(tau^2) P(n < n1) = const * rho^(-1/2). For pairs x, x' write I, I' for their intervals to y.
1. If I and I' don't meet and neither contains x or x', the two weights are independent. In general, replacing the shared region by a fresh copy shows |Cov| <= 4B^2 min(1, rho |I n I'|). Also |Cov| <= 2B^2 min(P,P') with P = P(n(I) < n1). So |Cov| <= 4 B^2 (P P')^(e/2) (rho |I n I'|)^(1-e) for any 0 < e < 1.
2. If x and x' are at proper times s, s' with relative rapidity eta, any p in both intervals has p_u <= 2 s e^(-eta/2), p_v <= 2 s' e^(-eta/2) and p_perp^2 <= p_u p_v. So |I n I'| <= 2 pi s^2 s'^2 e^(-2 eta).
3. With distances L, L' and angle theta, cosh eta is at least of order L L' (theta^2 + s^2/L^2 + s'^2/L'^2)/(s s'). Integrate over theta: this converges for e < 1/2. The factors P^(e/2) make the integrals over s, s' converge at the scale rho^(-1/4). What's left is rho^(-1/2) times int int |J J'| (L L' / (L^2 + L'^2))^(1-2e) dL dL'.
4. With h = sqrt(L) J the kernel is homogeneous of degree -1, and Schur's test with weight L^(-1/2) bounds it on L^2. The cases x' in I and x in I' give the kernel L'/L on L' < L, which passes the same test. ∎

**In an expanding universe** the same upper bound holds, with constants that depend on the largest and smallest a on the ray. It doesn't follow that the ratio tends to a fixed number.

**Contrast.** Rules that invert a wave operator chain many steps together. For the smeared operators, R100 shows that the mean square grows exponentially with duration in flat space, so that route fails W4 as written, however good its average is.

## 5. Two short checks of what the blind agent said

- **"All convergent linear chain sums share one wrong ratio" (PROVED for mixtures).** Take F = sum c_k C_k with weights that don't depend on n. If the sum is a mixture over q of the basic sums with mean psi(1; -q^2 rho s^4), and the integrals converge absolutely (**corrected:** they never do; ask for an ordinary limit, plus int |weight(q)| dq/q finite), then rescaling s takes q out of the integral over s^2. What's left is int_0^inf psi(1; -u^2) du, the same for all of them. That number isn't a_x a_y (0.911 instead of 1 at z = 1). **The way out is to divide C_k by (n choose k).** That takes the interval's size out, and the web can do it.
- **"Short hops have R = 1 - O(length^2), so compose them."** In flat space a boost turns any thin interval into any other, so "short" means nothing to a web until it can feel curvature. Any rule that picks out short hops along the cone needs a frame, which W1 forbids. I didn't find a way round this. (Argument, not a theorem.)
