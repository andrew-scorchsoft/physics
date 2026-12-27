# Mean square of the response to a unit source on a 4D sprinkling

## 0. Conclusion

Let rho = 1/eps, 0<eps<1, b not identically zero.

* **Theorem A (mean square, point source).** For *every* eps in (0,1) there are 0 < l1 <= l2 < infinity and c, C > 0 with
  c e^{l1 tau} <= E[phi(x)^2] <= C e^{l2 tau} for all large tau. It is never bounded, never decays, and there is no threshold. For small eps, l1 can be taken >= const*sqrt(eps). Stability of the mean is not used.
* **Theorem B (extended source).** The same holds for phi = J + U phi, with J bounded, compactly supported and not a.e. zero, along every fixed timelike direction.
* **Theorem C (typical values, point source).** For every eps in (0,1), |phi(x)| -> infinity *in probability*: P(|phi(x)| <= M) -> 0 for each M. No rate is proved. For J the weaker statement in section 7 is proved.

Mechanism. In a chain of sprinkled points z_1<z_2<... whose steps each have bounded proper time but large *relative* boosts, the volume of available positions diverges with the boost range (the hyperboloid is non-compact). Position noise at the z_i then adds up in the square, however small eps is. The compensating effect, z_i changing the counts n of links that jump over it, is exponentially suppressed at large relative boost, because such a link has a huge volume. So it cannot cancel there.

## 1. Set-up

c0 = pi/24, V(y,w) = c0 ((w-y)^2)^2, signature (+,-,-,-). f(V) = sum_k b_k V^k/k! e^{-V}. J(y,w) is the open interval. eta is the Poisson process.

(1.1) If N ~ Poisson(rho V) then E U(N) = eps f(V) (thinning; rho eps = 1). Since d/d(lambda) E F(N_lambda) = E[F(N+1)-F(N)], we get **E Delta^s U(N) = eps^{s+1} f^{(s)}(V)**.

(1.2) For fixed q in (1-eps,1): |U(n)| <= C q^n, so |U|<=C and E|Delta^s U(N)| <= C_s e^{-c rho V}, with c = 1-q.

(1.3) |f^{(s)}(V)| <= D 2^s e^{-V/2}, D>=1 (Leibniz: f^{(s)} is e^{-V} times a polynomial of degree <= L-1 whose coefficients are O((1+s)^{L-1})).

phi(x) = sum over chains 0=y_0<y_1<...<y_k<x (y_i sprinkled, k>=0) of the product of U(n(link)). The sum is finite and |phi(x)| <= (1+C)^{N(0,x)}, so all moments are finite at fixed x.

Mean. Open intervals of consecutive links are disjoint and contain no chain vertex, so the multivariate Mecke formula gives E phi(x) = g = eps h, with **h = f + f*h** (convolution over the cone). h depends on a=(x)^2 only, and *not on eps*. The Volterra series converges locally uniformly (|f^{*m}| <= F^m V^{m-1}/(m-1)!), so h is continuous in a. If h=0 then f = h - f*h = 0, which is excluded. Hence there are 0<a_-<a_+ and m_0>0 with

 |h(a)| >= m_0 on S=[a_-,a_+];  put H = sup_{[0,a_+]}|h|.

**Moment upper bound.** For integer p>=1, E|phi(x)|^p <= C_p e^{M_p tau}. Proof: replace U by C and phi^p by a p-tuple of chains. Order the N distinct vertices in time; each is visited by a nonempty subset of the p chains (at most (2^p-1)^N patterns). By Mecke each vertex has measure rho dy. Take x=(tau,0) and give each link the weight u=C e^{-mu Delta t}, at total cost e^{p mu tau}. Integrate the vertices latest first, integrating one incoming link of each and bounding the other links by their sup, C>=1. The result is <= C^p e^{p mu tau} sum_N ((2^p-1) C^{p} kappa(mu))^N with kappa(mu) = rho * int_{cone} e^{-mu t} d^4z = 8 pi rho/mu^4 -> 0. Choose mu large. QED. (p=2 is the upper bound in Theorem A.)

## 2. Exact expected difference operators

D_Z phi is the iterated add-one-point difference for a finite set Z. Write phi(eta+S) as a sum over chains and sum over S with signs. For a given chain, each z in Z must either be a **vertex**, or lie in the open interval of exactly one link (**bypassed**); otherwise the alternating sum is zero. A link with s bypassed points carries Delta^s U. So with (1.1) and Mecke, E D_Z phi(x) is the sum over such structures. Powers of eps: for v marked vertices, s_tot bypassed points (v+s_tot=n) and m free vertices there are m+v+1 links, giving eps^{(m+v+1)+s_tot-m} = eps^{n+1}. Hence

(2.1) **E D_Z phi(x) = eps^{n+1} P_Z(0,x), with P_Z independent of eps.**

For a chain Z: z_1<...<z_n, write z_0=0, z_{n+1}=x, G(p,dq) = delta_p(dq) + h(p,q)dq. A link bypassing z_i,...,z_j (necessarily a consecutive run) goes from y in {z_{i-1}} u J(z_{i-1},z_i) to w in {z_{j+1}} u J(z_j,z_{j+1}), and has the factor f^{(j-i+1)}(V(y,w)). Between two links that bypass, the free part in that segment sums to G. E.g. for n=1

 P_z(0,x) = h(0,z)h(z,x) + int int G(0,dy) f'(V(y,w)) G(w,x), y in [0,z), w in (z,x].

Cutting at the last marked vertex:

(2.2) P_k = P_{k-1} h(z_{k-1},z_k) + sum_{j<=k-2} P_j I_{jk}, P_0=1, where P_k is the quantity for z_0 -> z_k and I_{jk} is the irreducible part in which z_{j+1..k-1} are all bypassed.

**Numerical check** (sim.cpp; b=(-2,1), V(0,x)=4.34). Direct sprinkling against the integral formula:
n=1: -0.375(7) at eps=.4, -0.380(11) at eps=.8, formula -0.368(5) (product of h alone: -0.218).
n=2: -5.670(13), -5.646(18), formula -5.668(6) (product alone: -4.433).
This confirms (2.1), its eps-independence, and the bypass terms, which are *not* small at modest separation.

## 3. Bypass terms are small at large relative boost

**Junction lemma.** Let d,d' be future timelike, d^2=a, d'^2=a' in S, d.d' >= R. Choose null coordinates with d = sqrt(a/2)(1,1), d' = sqrt(a'/2)(e^eta,e^-eta), eta>=0, u.v = u^+v^- + u^-v^+ - u_perp.v_perp. Let kappa = R^{-1/4}<1. Call u in J(0,d) bad if u^- < kappa sqrt(a/2), and v in J(0,d') bad if v^+ < kappa sqrt(a'/2) e^eta. Then
(i) the bad u have volume <= (pi/2) a_+^2 kappa^2, and so do the bad v (boost to the rest frame of d'); u=d and v=d' are not bad;
(ii) if neither is bad and R is large, u.v >= sqrt(R)/8.
Proof. (i) u^- in [0,kappa sqrt(a/2)], u^+ in [0,sqrt(a/2)], |u_perp|^2 <= 2u^+u^- <= a kappa. (ii) |u_perp.v_perp| <= 2 sqrt(u^+u^-v^+v^-), so u.v >= (sqrt X - sqrt Y)^2 with X=u^-v^+, Y=u^+v^- <= a_+/2. Not bad gives X >= kappa^2 sqrt(aa')e^eta/2 >= kappa^2 R/2 = sqrt(R)/2, since sqrt(aa')cosh(eta) = d.d' >= R. For R large X >= 4Y, so u.v >= X/4. QED

Call Z **R-good** if d_i = z_i - z_{i-1} has d_i^2 in S for i=1..n+1 and d_i.d_{i+1} >= R for all i.

**Proposition 1.** There is theta(R) -> 0, depending only on b and S, with |I_{jk}| <= theta^{N} * prod_{i=j+1}^{k} |h(z_{i-1},z_i)|, N=k-j-1, for every R-good Z.

Proof. Take a link (y,w) bypassing s points z_i..z_j, u=z_i-y, v=w-z_j. All products of future vectors are >=0, so, with Lambda = sqrt(R)/4:
s=1: (w-y)^2 >= 2u.v >= Lambda unless u or v is bad (junction d_i,d_{i+1}).
s=2: (w-y)^2 >= 2u.d_{i+1} + 2d_{i+1}.v >= Lambda unless u *and* v are bad (each relative to its own junction).
s>=3: (w-y)^2 >= 2(s-2)R.
Let delta(R) -> 0 be the max of (pi/2)a_+^2 kappa^2, e^{-c0 Lambda^2/2} and e^{-2c0R^2/3} (R>=1, delta<=1). By (1.3) and (s-2)^2 >= s/3, the link factor is at most
 2D(1[u bad]+1[v bad]+delta), 4D(1[u bad]1[v bad]+delta), D 2^s delta^s for s=1, s=2, s>=3.
The integrations live on the segments J(z_{i-1},z_i), of volume <= v=c0a_+^2, with |h|<=H. A segment touched by links has total G-mass <= C1=(1+H)(1+v)^2. If a "bad" restriction sits at its left end, its right end or both, the mass is <= C1 delta (the delta functions at the marked points are not bad; for the diagonal part of G at least one free integration remains, restricted to a bad set). A segment carries at most two restrictions, so each is worth at least a factor delta^{1/2}. So a run of length s contributes at least delta^{s/2} in all cases. Summing over compositions of N into r runs, r+1 touched segments and at most 3 terms per link: |I| <= sum (3D)^r 2^N C1^{r+1} delta^{N/2} <= (12 D C1^2 sqrt(delta))^N. Finally the product of the N+1 factors |h| is >= min(1,m_0)^{2N}. Take theta = 12 D C1^2 sqrt(delta)/min(1,m_0)^2. QED

**Proposition 2.** If theta(R) <= 1/8 then |P_Z(0,x)| >= 2^{-n} prod_{i=1}^{n+1} |h(z_{i-1},z_i)| for all R-good chains, for all n.
Proof. Pi_k = P_k/prod_{i<=k} h satisfies Pi_1=1 and, by (2.2), |Pi_k/Pi_{k-1} - 1| <= sum_{r>=1} theta^r Pi_{k-1-r}/Pi_{k-1}. Induction hypothesis: earlier ratios are >=1/2, so this is <= 2theta/(1-2theta) <= 1/3. QED
(A naive union bound over bypassed sets would fail as n->infinity; the ratio argument is what makes it uniform in n.)

Numerical check (junction.py): the absolute-value majorant of the one-junction bypass term, d^2=d'^2=1.44, falls 1.17, 0.32, 0.020, 7e-4, 2e-5 for eta=0,2,4,6,8, against h*h = 0.092.

## 4. Enough R-good chains

**Two-shell measure.** For D timelike, |D| large, the measure of {z: z^2 in S, (D-z)^2 in S} is int int_{SxS} pi p*/|D| da da', p* being the centre-of-mass momentum; as p*/|D| -> 1/2 it tends to (pi/2)(a_+-a_-)^2, **a non-zero constant** (checked by brute-force integration). The direction of z is isotropic in the rest frame of D.

**Blocks.** Let x=(tau,0), T=tau/K. Let x_0=0, x_K=x, and x_j in B_j = (jT,0)+{|w^0|,|w vec|<=T/8} for 0<j<K, so |B_j| = c1T^4. Then D_j=x_j-x_{j-1} has T^2/2 <= D_j^2 <= 25T^2/16 and velocity <=1/3. In each block choose z_j with z_j-x_{j-1}, x_j-z_j in the shell S and rest-frame direction cosine to the x-axis >= 3/4 (fraction 1/8 of the sphere). For T large this set has measure >= v0 = pi(a_+-a_-)^2/32. The lab momentum differs from the rest-frame one by at most ((gamma-1)+gamma|beta|E*/p*)p* <= 0.42p*, so the first step has x-momentum >= 0.33p* and the second <= -0.33p*.

Junction products: at z_j, (D_j^2-a-a')/2 >= T^2/4 - a_+. At x_j, p.p' = EE'-p_xp'_x-p_perp.p'_perp >= 0.1 p*p'* >= T^2/200 or better (p*>=T/4 for T large). Both exceed any R once T >= T_R. So for T>=T_R the ordered set (z_1,x_1,z_2,...,x_{K-1},z_K), n=2K-1, is R-good, and the measure of these chains is >= v0^K (c1T^4)^{K-1}.

## 5. Proof of Theorem A

phi(x) is in L^2, so by the Last-Penrose Fock-space identity E phi(x)^2 = sum_n (rho^n/n!) int (E D_Z phi(x))^2 dZ, a sum of **non-negative** terms. Keep the single term n=2K-1, restricted to the chains of section 4 (n! labelings cancel 1/n!). By (2.1) and Proposition 2 with theta(R)<=1/8:

E phi(x)^2 >= rho^n eps^{2n+2} m_0^{2(n+1)} 4^{-n} v0^K (c1T^4)^{K-1}
      = [eps^2 m_0^2/(t c1 T^4)] * [t^2 v0 c1 T^4]^K, t = eps m_0^2/4.

Choose T0 >= T_R with t^2v0c1T0^4 >= e. For tau>=T0 put K=floor(tau/T0), so T in [T0,2T0]. Then E phi(x)^2 >= c e^{tau/T0}/e with c>0 independent of tau. This works for **every** eps in (0,1). T_R does not depend on eps, so for small eps T0 ~ eps^{-1/2} and l1 >= const sqrt(eps). The upper bound is in section 1. QED

*Orders of magnitude (heuristic, not proved).* If int h^2 da < infinity, the first chaos tends to eps^3 (pi/2)(int_0^inf h^2 da)^2, a plateau. The chain resummation has Laplace symbol eps*int h^2(a) 2 pi sqrt(a) K_1(mu sqrt a)/mu da ~ 2 pi eps int h^2 da/mu^2. This is infinite at mu->0, so it always crosses 1, at mu ~ sqrt(2 pi eps int h^2 da). That should be the leading small-eps rate. For tau << eps^{-1/2} one sees only the plateau, which could be mistaken for boundedness.

*Other mechanisms.* A threshold would need the per-step weight to be bounded, as for a compact transverse space or a non-relativistic polymer in 3+1 dimensions; the boost volume removes it. Position noise/count noise cancellation is real at bounded relative boost (section 2 numbers) but by Proposition 1 not at large relative boost. Contributions elsewhere cannot subtract, as the chaos terms are squares.

## 6. Extended source (Theorem B)

phi(x) = J(x) + sum_{y in eta, y<x} U(n(y,x))phi(y), J bounded, compact support S_J, |{J != 0}|>0. x goes to infinity in a fixed timelike direction, taken as the time axis; x is outside S_J. Chains now start at any sprinkled y_0, weight J(y_0). The rule of section 2 gives E D_Z phi(x) = eps^n P^J_Z(x) (one link fewer per marked point), where the source plus the first segment is replaced by psi = J + J*h: if z_1 is a vertex the factor is psi(z_1); if it is bypassed the link leaves from y<z_1 with density psi(y)dy. (Mean field = psi.) If psi=0 a.e. then J = psi - psi*f = 0 a.e., excluded. So there is a bounded set E of positive measure with |psi|>=m_1>0 on E.

Take z_1 in E. The set {y<z_1, psi(y) != 0} is contained in J^+(S_J) n J^-(z_1), bounded uniformly for z_1 in E, and psi is bounded there. Junction at z_1: d_2=z_2-z_1 has d_2^2 in S and d_2^+ large, d_2^-=a/(2d_2^+). With u=z_1-y in a bounded set, |u|<=L, call u bad if u^-<kappa, v bad if v^+<kappa d_2^+, kappa=(d_2^+)^{-1/4}. If neither is bad, X>=kappa^2 d_2^+ -> infinity and Y<=L a_+/(2d_2^+) -> 0, so u.v >= X/4 -> infinity; bad volumes are O(kappa). So Propositions 1 and 2 hold with |psi(z_1)|>=m_1 in place of the first |h|. (For runs s>=2 that start at z_1 the same inequalities apply.) In section 4 replace x_0=0 by x_0=z_1 in E, which lies within the T/8 ball for T large. The bound becomes E phi(x)^2 >= c |E| [t^2v0c1T^4]^K/T^4, as before. Upper bound: section 1 with an extra, bounded, integration over starting points. So the conclusion is the same for every eps in (0,1), including when the mean psi(x) -> 0. No J cancels it.

## 7. Typical values

**(a) Easy consequence.** From section 1 with p=4 and Paley-Zygmund, P(phi(x)^2 >= (1/2)E phi(x)^2) >= (1/4)(E phi^2)^2/E phi^4 >= c e^{-C tau}. So exponentially large values occur with probability at least e^{-C tau}. The same is true for J. On its own this says nothing about typical values: exponential growth of a second moment can come from rare events.

**(b) Theorem C: for the point source |phi(x)| -> infinity in probability, for every eps in (0,1).**

Write R(p,q) for the random response from p to q (so phi(x)=R(0,x)). It depends only on eta in J(p,q).

*Step 1, geometry.* Fix m. Choose e<1/2 close to 1/2 and chi=(1-2e)/e=2 sin(omega/2). Let n_i (i=1..m) be distinct points of a latitude circle of S^2 at colatitude alpha, and n'_i the points at the same longitudes at colatitude alpha+omega. Then |n_i-n'_i|=chi and |n_i-n'_k|>chi for k != i. Set zeta_1^i=e(1,n_i), zeta_2^i=(1-e, e n'_i). These give null steps 0 -> zeta_1^i -> zeta_2^i -> (1,0), no two consecutive steps parallel, and all points belonging to different i strictly spacelike, since (1-2e)^2-e^2|n_i-n'_k|^2<0. Let Gamma_i be the set of pairs (z_1,z_2) with z_1^2, (z_2-z_1)^2, (x-z_2)^2 in S and z_a/tau in a small neighbourhood of zeta_a^i. Then |Gamma_i| >= c_m tau^2 (z_1: int d^3p/2E da ~ tau^2; z_2: a fixed fraction of the two-shell measure of x-z_1, whose square is ~(1-2e)tau^2). The sections {z_2: (z_1,z_2) in Gamma_i} and {z_1: ...} have measure <= S0 = (pi/2)(a_+)^2. Consecutive steps have products >= c tau^2.

*Step 2, adding points does not change the law.* Let z^i=(z_1^i,z_2^i) be independent and uniform on Gamma_i, and B_i independent uniform coins in {none, {1}, {2}, {1,2}}; add to eta the points selected, giving eta^+. By Mecke, law(eta+pair) has density N_Gamma(eta)/(rho^2|Gamma|) with respect to law(eta), N_Gamma being the number of ordered pairs of eta in Gamma. Its variance is at most 1/(rho^2|Gamma|)+2S0/(rho|Gamma|) -> 0. Adding only z_1 (density gamma=section/|Gamma| <= S0/|Gamma|) has density sum_{z in eta} gamma(z)/rho, variance <= S0/(rho|Gamma|) -> 0; same for z_2. Adding independent points is a Markov kernel, so total variation errors add: TV(eta^+,eta) -> 0 as tau -> infinity, m fixed.

*Step 3, additivity.* phi(x;eta^+) = phi(x;eta)+sum_i X_i+err, where X_i is one of 0, D_1^i, D_2^i, D_1^i+D_2^i+D_12^i according to B_i, and err collects D_Z phi for Z containing points z,z' from different i. Such z,z' are spacelike with separation^2 <= -c tau^2. In a chain contributing to D_Z they cannot both be vertices, nor one a vertex and the other in a link, nor in different links (each case would order them causally). So both lie in one link (y,w). Then (w-y)^2 >= c' tau^2: otherwise rescale by tau and take a limit by compactness, giving w-y null with y<=z,z'<=w, so z,z' would lie on one null segment, a contradiction. By (1.2) this link contributes E|Delta^sU| <= Ce^{-c tau^4}; the other factors are bounded by C, and the sum over free vertices by Ce^{mu tau} (Laplace weight, as in section 1). So E|err| -> 0.

*Step 4, non-degeneracy.* D_12^i = Pi^i + byp, Pi^i=R(0,z_1)R(z_1,z_2)R(z_2,x). E|byp| -> 0: it is bounded by the integrals of the proof of Proposition 1 with |f^{(s)}| replaced by Ce^{-cV} and h by the resolvent of the positive kernel C rho (locally bounded), and the products of steps are >= c tau^2. The three factors are independent. Each has |mean| >= eps m_0 and bounded second moment (squares <= a_+), so by Paley-Zygmund each exceeds eps m_0/2 in modulus with probability >= c3>0. Put 4l=(eps m_0/2)^3: P(|Pi^i|>4l) >= c2 := c3^3/2>0 (if necessary with > in place of >=).
Let Y_i(eta)=P(|Pi^i|>4l | eta). Its variance is E_{z,z~} Cov_eta(1(z,eta),1(z~,eta)), with z,z~ independent uniform on Gamma_i. The two indicators depend on eta in A(z), A(z~), unions of three thin intervals each. For steps d,d~ with d.d~ >= R, |J(p,p+d) n J(q,q+d~)| <= Ca_+^3/R (null coordinates: the second interval has u^- extent <= sqrt(a/2)e^{-eta}, the first has u^+ and u_perp extent O(sqrt a_+)). All nine products d_a.d~_b tend to infinity in probability: the steps have energies ~tau; for a=b their directions are independent with bounded densities on S^2, hence non-parallel; for a != b the limits are non-parallel by step 1 (zeta_2 is not null, 1-zeta_1 is not null, n_i != -n'_i). So |A n A~| -> 0 in probability, and since the covariance is <= C(1-e^{-rho|A n A~|}), Var Y_i -> 0. So with probability -> 1 (in eta), for all i<=m, P(|D_12^i|>3l | eta) >= c2/4.
Now let Q_i(eta) be the largest conditional probability, given eta, of X_i in an interval of length l, and suppose 1-Q_i<c4 with c4<1/4. As X_i=0 with probability >= 1/4, this interval contains 0, so |X_i|>l has conditional probability <c4. So each of |D_1|, |D_2|, |D_1+D_2+D_12| exceeds l with conditional probability <4c4, and |D_12|>3l with probability <12c4. With c4=c2/48 (<1/4) this contradicts the previous line. So 1-Q_i>=c4 for all i, with probability -> 1.

*Step 5.* Given eta the X_i are independent. By the Kolmogorov-Rogozin inequality, for M+1>=l, sup_a P(a+sum X_i in [-M-1,M+1] | eta) <= C(M+1)/(l sqrt(c4 m)) on that event. So P(|phi(x)|<=M) <= TV + P(|err|>1) + o(1) + C(M+1)/(l sqrt(c4 m)). Let tau -> infinity, then m -> infinity. QED

So the typical value diverges although the mean may tend to 0, and although this argument gives no rate.

**(c) Extended source, typical values.** Let A be the event that exactly one sprinkled point y_0 lies in {J != 0}; P(A)>0. On A, phi(x)=J(y_0)R(y_0,x). Conditioning eta to have no other point in the bounded set {J != 0} has density at most e^{rho|{J!=0}|}, so by (b) and dominated convergence over y_0, |phi(x)| -> infinity in probability conditionally on A. So liminf_tau P(|phi(x)|>M) >= P(A) > 0 for every M: phi(x) is not tight and does not tend to 0 in probability. Full divergence in probability is impossible, as phi=0 when no point falls in {J != 0}. Divergence on the event of two or more source points is expected but **not proved**.

**(d) Not proved.** Exponential growth of *typical* values. For small eps an overlap estimate for two copies of the z-chain (O(eps^2), three transverse dimensions) suggests that E phi^2 is then carried by typical configurations, so the typical size would be ~e^{l tau/2}. That is a conjecture. For eps not small, typical growth might be slower than the mean square suggests.

## 8. Assumptions and gaps

Assumptions: 4D Minkowski; Poisson sprinkling with rho*eps=1; 0<eps<1; finite list b not identically 0; x (and 0) added to the sprinkling independently of it. Theorem B: J bounded, measurable, compact support, not a.e. 0, x -> infinity along a fixed timelike direction (constants depend on it). Stability of the mean is not needed.

Theorems used: multivariate Mecke, Last-Penrose chaos identity for L^2 functionals, Paley-Zygmund, Kolmogorov-Rogozin.

Gaps: no gap known to me in Theorems A and B. Theorem C is complete but longer, its constants are not tracked and it has not been tested by simulation. Not established: the exact exponential rate, or that a limit of (1/tau)log E phi^2 exists; the small-eps constant sqrt(2 pi eps int h^2 da); any rate for typical values; divergence for J on all configurations with source points. The numerical checks cover (2.1), the decay of the bypass term and the two-shell constant, not the long-time growth itself. I did not exhibit a list b with a stable mean (the few I tried all have growing means); the theorems hold either way.
