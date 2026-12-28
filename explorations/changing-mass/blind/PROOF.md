# Proofs

Conventions. D=2 unless stated. u=t+x, v=t-x, tau^2=uv, d^2z = du dv/2, volume of the interval V = tau^2/2. The target solves
G(x,y) = 1/2 - int_{y<z<x} (1/2) mu(z) G(z,y) d^2z, so for constant mu=m^2 it is G_m = J0(m tau)/2. `Data` = positions **and** labels of all
sprinkled points between y and x. A rule may be allowed all of the data, plus extra independent randomness. An order-only rule is a special case, so
lower bounds for data rules hold for order-only rules. Mecke's formula: E sum over ordered j-tuples = rho^j int, with the other points an independent sprinkling.
"Quiet" is as in the question. N(z,x) is the number of points strictly between z and x.

## 1. Exact rules that are quiet

Let k_m(N) = (1/2) L_N(m/(2 rho)), m being a mass squared, L_N the Laguerre polynomial. Since E[N(N-1)...(N-k+1)] = (rho V)^k,
E k_m(N) = (1/2) sum_k (-m V/2)^k/(k!)^2 = J0(sqrt(2 m V))/2 = G. For m>=0, |L_N(s)| <= e^{s/2} (textbook bound), so |k_m| <= C := e^{m_max/(4 rho)}/2.

**Frozen rule.** K(y,x) = k_{mu(x)}(N(y,x)) - (1/rho) sum_{y<z<x} (mu(z)-mu(x)) k_{mu(x)}(N(z,x)) K(y,z).
(If the label of x may not be used, use a fixed reference m0 in place of mu(x) in the outermost step only. The theorem is unchanged: this adds one more factor of at most (range of mu) to each chain.)

**Theorem 1 (exact for everything).** For all bounded measurable mu>=0, E K = G_mu.
Proof. For any constant m, G_mu(x,y) = G_m(x,y) - int G_m(x,z)(mu(z)-m) G_mu(z,y) d^2z (resolvent identity). Put m=mu(x).
In the rule, given z, N(z,x) and K(y,z) depend on the sprinkling in the disjoint sets I(z,x), I(y,z), so are independent, and Mecke's formula turns the sum into the integral.
Iterating gives the same absolutely convergent series on both sides: E sum|...| <= C sum_j (C r/rho)^j (rho V)^j/(j!)^2 < infinity, r = range of mu. QED

**Theorem 2 (quiet for limited variation).** For a diamond let B be the supremum over causal chains x=z_0>z_1>...>z_j>y of sum|mu(z_i)-mu(z_{i-1})|. Then
||K||_{L2} <= C exp(3 (sqrt2 C B V)^{1/3} + 2 (2 C^2 B^2 V/rho)^{1/4}).
So K is quiet on any class with B = o(tau). That includes: a step across the boundary of any future set (B=|b-a|), any fixed number of such steps, and any bounded mu that only rises, or only falls, along causal curves, however slowly or irregularly.
Proof. Iterating, |K| <= C sum_j (C/rho)^j sum_chains prod|mu(z_i)-mu(z_{i-1})| <= C sum_j (CB/(j rho))^j N_j by AM-GM, N_j = number of j-chains.
E N_j^2 counts pairs of chains sharing i points. Bounding the j-i points of the second not in the first by the free chain integral V^{j-i}/((j-i)!)^2,
E N_j^2 <= sum_i binom(j,i) (rho V)^{2j-i} / (j!^2 (j-i)!^2). With l=j-i, X=CBV, Y=C^2B^2V/rho, j^j >= j! >= l! i!, binom<=2^j:
(CB/(j rho))^{2j} * (i-th term) <= 2^{l+i} X^{2l} Y^i / ((l!)^6 (i!)^4).
Use Minkowski's inequality in j and sqrt(sum)<=sum sqrt: ||K|| <= C [sum_l (sqrt2 X)^l/(l!)^3][sum_i (sqrt(2Y))^i/(i!)^2] <= C exp(3(sqrt2 X)^{1/3}) exp(2(2Y)^{1/4}).
With V=tau^2/2 the exponents are of order (B tau^2)^{1/3} and (B tau)^{1/2}, both o(tau) iff B=o(tau). QED

**Theorem 3 (labels only as a list).** Let s_i=mu(z_i)/(2 rho) and K_e = (1/2) sum_k (-1)^k e_k(s_1..s_N)/k!, e_k the elementary symmetric polynomials. If mu(z)=f(u)g(v) with f,g>=0 bounded measurable, then E K_e = G_mu, and |K_e| = O(1+log N), so K_e is quiet.
Proof. E e_k(s) = (W/2)^k/k!, W=int mu. So E K_e = J0(sqrt(2W))/2 for every mu. If mu=f(u)g(v), the coordinates U=int f du, V'=int g dv turn 4 d_u d_v phi = -mu phi into the constant-mass equation, whose solution is J0(sqrt(2W))/2.
For the bound, K_e = (1/2)(1/2 pi i) int_{Re z=S/2} e^z z^{-1} prod(1-s_i/z) dz, S=max s. On that line |1-s/z|^2 = 1-(2 s Re z - s^2)/|z|^2 <= 1. Subtract the product-free term (value 1). Then |prod-1| <= min(2, e^{NS/|z|}-1), and int min(2, e^{NS/|z|}-1)|dz|/|z| = O(1+log N). QED

**Theorem 4 (uniqueness of K_e).** K_e is the only rule depending on the label list alone that is exact for all mu=f(u). No rule depending on the label list alone is exact for all two-valued mu.
Proof. Scaling the diamond with f scaled along changes rho V only, so each n must match separately. Given n the labels are iid with an arbitrary law. A symmetric w with E w=0 for all finitely supported laws has a vanishing multinomial polynomial, so w=0. The second part: a step at u=tau/2 and a step at t=tau/2 give the same law of the label list but different G (second-order terms: chains with both points in the b half have different volumes). QED

## 2. The no-go

**Cell model.** Disjoint cells c, functions phi_c (0<=phi_c<=1) supported in cell c, v_c = volume of {phi_c != 0}, q_c = 1-e^{-rho v_c}. mu_xi = m^2 + A sum_c xi_c phi_c, xi_c=+-1. Let xi be independent fair signs. For a set T of cells let Gh(T)=E_xi[G_{mu_xi}(x,y) prod_{c in T} xi_c].

**Theorem 5 (any D, any data rule).** If E_mu K = G_mu(x,y), with finite E_mu|K|, for each mu_xi, then
E_xi E_{mu_xi} K^2 >= sum_T Gh(T)^2 / prod_{c in T} q_c.
As E_xi G^2 = sum_T Gh(T)^2, the averaged second moment exceeds the averaged signal squared by at least the factor q^{-<|T|>} (all v_c equal), <|T|> = sum|T|Gh^2/sum Gh^2.
Proof. Assume E_xi E K^2 finite. Let h_c=1 if a sprinkled point has phi_c != 0 there, else 0. The hits are independent of xi. The labels show xi_c when h_c=1. When h_c=0 the data carry no information on xi_c. So E[prod_T xi_c | data] = e_T := prod_T h_c xi_c.
Then Gh(T) = E[K prod_T xi_c] = E[K e_T]. The e_T are orthogonal with ||e_T||^2=prod_T q_c. Bessel's inequality gives the first claim. Convexity of p -> q^{-p} (Jensen) gives the second. QED
(Only the unbiasedness on this one family is used, so the family may be as smooth, as slowly varying and as close to constant as one likes.)

**Theorem 6 (D=2, finely chequered mass).** Let M contain, for some m^2>A>0, all mu with values in [m^2-A, m^2+A] that are C-infinity (or all that take just the two end values). Let K be any data rule exact on M. Fix tau and eta>0. Then either sup_M E K^2 = infinity, or some mu in M has |G_mu-G_m|<eta and E_mu K^2 > W(tau)-eta, where
W = g + lam g*W, g=G_m^2 = J0(m tau)^2/4, lam=A^2/rho,
that is W = sum_j lam^j int_{chains} prod G_m(z_i,z_{i+1})^2. Moreover limsup_{tau->inf} (1/tau) log W >= kappa > 0, with
kappa sqrt(kappa^2+4m^2) = A^2/(2 rho), so kappa ~ A^2/(4 m rho) for weak noise.
Proof. (a) Take cells to be a grid of mesh d in (u,v), phi_c=1 on most of the cell, with int phi_c = s v_c, s<1 near 1 (s=1 in the two-valued case). Fix j and cells T with all u- and v-separations above a fixed gap e. In G=(1/2)sum_k(-1/2)^k int_chains prod mu, the average against prod_T xi_c keeps the terms where each c in T is met an odd number of times and every other cell an even number.
Meeting some cell twice costs a factor O(d^2) in volume, uniformly by absolute convergence. So Gh(T) = (-A)^j prod_T(s v_c) [prod G_m along T + o(1)] if T is a chain and o(prod v_c) if not. As q_c<=rho v_c, the sum over such T in Theorem 5 tends to at least (A^2 s^2/rho)^j int_{chains, gaps>e} prod G_m^2. Let d->0, then e->0, s->1, and sum over j<=J, J->infinity. So liminf of the averaged E K^2 >= W(tau).
(b) The same expansion gives E_xi (G_{mu_xi}-G_m)^2 -> 0, so P(|G_mu-G_m|>=eta) -> 0. If sup_M E K^2 is finite these signs contribute o(1) to the average, so some other sign choice has E_mu K^2 > W-eta.
(c) Growth. Let w(t)=int W(t,x)dx, k(t)=int g(t,x)dx, so w=k+lam k*w. Laplace transform: k^(p) = int_0^inf (J0(m tau)^2/4) 2K0(p tau) tau dtau = 1/(2p sqrt(p^2+4m^2)), which decreases from infinity to 0. All terms are non-negative, so w^(p) = sum_j lam^j k^(p)^{j+1} is finite only if lam k^(p)<1, that is p>kappa. If W(tau)<=C e^{r tau} for all tau with r<kappa, then w(t)<=2tCe^{rt} and w^ would be finite below kappa, a contradiction. QED

**Corollary 7 (one background).** For K exact on M (the smooth or two-valued class) with E_mu K^2 finite throughout M, there are one mu in M, disjoint diamonds D_i with tau_i->infinity and r>0 with |G_mu|<=1 but E K^2 >= e^{r tau_i} on D_i. (Put the background of Theorem 6 in each D_i. If the supremum over backgrounds on D_i is infinite, use Theorem 6's proof with a bounded supremum replaced by a background exceeding e^{r tau_i}; then |G_mu|<=1 is not claimed for that diamond.)

**Theorem 8 (the bound is nearly reached).** On random labels (each point independently m^2+-A), the order-only rule K_{m^2}: K(y,x)=k_{m^2}(N(y,x)) - (1/rho) sum_z (mu(z)-m^2) k_{m^2}(N(z,x)) K(y,z) is exact for all mu, and there E K^2 = W~, W~ = g~ + lam g~*W~, g~(tau)=E[L_N(m^2/(2 rho))^2]/4. With positions allowed, replace k_{m^2}(N) by G_m: this rule has second moment exactly W.
Proof. Expand into chains. A cross term of two different chains contains a mean-zero label exactly once, so vanishes. Equal chains factorise over disjoint intervals. QED

**Theorem 9 (step-by-step chain rule).** For constant mu=m^2 the iterated rule K=1/2-(m^2/2rho) sum K has E K^2 = W with lam = m^4/rho, so grows with kappa sqrt(kappa^2+4m^2)=m^4/(2 rho), kappa ~ m^3/(4 rho). For random labels lam=E[label^2]/rho.
Proof. Poisson chaos (Fock space) formula E K^2 = sum_j (rho^j/j!) int (E D_{z1..zj}K)^2, D the add-a-point difference. D_{z1..zj}K is the sum over chains through all of z1..zj, so by Mecke its mean is (-m^2/rho)^j times the product of the j+1 factors G_m along the chain, and 0 if they do not form a chain. For random labels, the factor (m^2)^2 becomes E[label^2]. QED

## 3. Recursions with a local coupling

**Theorem 10.** (a) Every rule K on intervals with K(empty interval)=1/2 can be written K(y,x)=1/2+sum_{y<=z<x} U(I(z,x))K(y,z), K(y,y)=1/2, with a unique U (allow end labels in U if K uses them). So "recursive" and "direct" are not different classes unless U is restricted.
(b) If K is exact for one constant mu>0 (D=2), the mean coupling at volume V is Ubar = -(mu/(mu+2rho)) (1-J0(sqrt(2rho+mu) tau)). It tends to -mu/(mu+2rho), not 0. So no exact rule has a U that vanishes for intervals with more than n0 points, for any n0.
Proof. (a) Solve for U(I(y,x)) by induction on |I|: the z=y term is U(I(y,x))/2 and the rest use smaller intervals. (b) Means give G=1/2+Ubar/2+rho Ubar*G. Transforms (1/2 -> 1/p^2, G -> 1/(p^2+mu)) give Ubar^ = -2mu/(p^2(p^2+mu+2rho)). For the last claim: a cut-off U would make |Ubar| <= const * P(N<=n0) -> 0. QED

## 4. Approximate rules

**Theorem 11 (too weak a notion).** D=2. Let K_c be the chain rule and R(rho)->infinity. K=K_c cut off at +-R(rho) has mean -> G_mu as rho->infinity at fixed x,y,mu (mu bounded), and |K|<=R(rho), so E K^2 is bounded in tau at each rho.
Proof. By the chaos formula Var K_c = O(1/rho) at fixed tau, so K_c->G in L2, and so does the cut-off version. QED

**Theorem 12 (accuracy limit, biased rules included).** D=2, M as in Theorem 6, any data rule K_rho. At fixed tau,
liminf_{rho->inf} sqrt(rho) sup_M (E|K-G_mu|^2)^{1/2} >= 0.31 A (int G_m(x,z)^2 G_m(z,y)^2 d^2z)^{1/2}. For m tau>>1 the integral tends to 1/(32 m^2).
Proof. Colour fine cells with probability of the upper value (1+h(z)/sqrt rho)/2, h continuous, against h=0. As the mesh ->0 the averaged laws tend to iid marking, with chi^2 = exp(int h^2)-1 (mark score has unit variance), and the averaged targets differ by A rho^{-1/2} int h G_m G_m + O(1/rho), while G has vanishing spread. If the root mean square error is at most r under both, |Delta G| <= 2r + r chi. Choose h proportional to G_m G_m with int h^2=x^2, and maximise x/(2+sqrt(e^{x^2}-1)) = 0.317. For the integral use G^2 ~ cos^2/(2 pi m tau): the averages give (1/(16 pi^2 m^2)) int d^2z/(tau_1 tau_2) = (1/(16 pi^2 m^2)) pi^2/2. QED

## 5. Four dimensions

**Theorem 13 (no exact rule, D>=3).** Let D>=3, m^2>0 constant. No rule (function of the finite poset, with E|K| finite at all V in an interval) has E K = G_m for all V in any open interval of volumes.
Proof. E K = e^{-rho V} sum_n (rho V)^n kbar_n/n!, absolutely convergent, so analytic in V in a disc round 0 and up to the interval. G_m is analytic for V>0, so equality on the interval extends to (0,V0). But inside the cone G_m is tau^{2-D} times a power series in tau^2 (D odd), or a power series in tau^2 with all coefficients non-zero (D even), and tau^2 is proportional to V^{2/D}. That is not analytic at V=0. In D=4: G=-m J1(m tau)/(4 pi tau) = -(m^2/8 pi)(1-m^2 tau^2/8+...), tau^2 ~ V^{1/2}. QED

**Theorem 14 (no uniformly accurate rule, D=4).** Let M contain all continuous mu with values in [m^2, m^2+Delta]. For every density rho, every timelike pair and every data rule K, sup_M E|K-G_mu| >= Delta/(16 pi). (The target itself is of size m^2/(8 pi) at small tau and falls after that.)
Proof. The set S where the future cone of y meets the past cone of x is a 2-sphere, of volume 0. Take mu_1=m^2+Delta psi_w, psi_w continuous, 1 on S, supported within w of S. The two data laws differ only if a point falls in the tube, so their total variation distance is at most rho vol(tube) -> 0. The Green function series: at first order G_{mu_1}-G_m -> -Delta int_S-part = -Delta int G_0(x,z)G_0(z,y)d^4z = -Delta/(8 pi), as the product of the two cone delta functions lives on S; every piece with a smooth tail factor vanishes with the tube.
At higher orders two or more tube points are involved. The product of cone measures is a finite measure, and as w->0 its mass tends to that of S x S x..., whose causally related pairs coincide; the cone measure d^3z/(4 pi|z|) gives the coincident point no mass. So these terms vanish, and the series is dominated uniformly. So |G_{mu_1}-G_m| -> Delta/(8 pi). Finally E_0|K-G_m|+E_1|K-G_1| >= |G_1-G_m|(1-TV). QED

**Theorem 15 (noise of the frozen rule, any D).** Let k_m(I) be any functions of intervals bounded by C for m in the range of mu (not assumed exact). The frozen rule built from them satisfies ||K|| <= exp(c (C B V)^{1/(D+1)} + c (C^2 B^2 V/rho)^{1/(D+2)}) times a constant, subexponential in tau if B=o(tau). Its mean solves the frozen integral equation with E k_m in place of G_m.
Proof. As Theorems 1 and 2, with the j-chain volume bounded as follows. Along a chain Delta u_i, Delta v_i>0 and |Delta x_perp|^2<=Delta u_i Delta v_i. Integrating out x_perp gives at most c^j int prod (Delta u_i Delta v_i)^{(D-2)/2} du dv, a Dirichlet integral bounded by c'^j V^j Gamma((j+1)D/2)^{-2} up to fixed powers, that is (c''V)^j/(j!)^D. In Theorem 2 replace (j!)^2 by (j!)^D: the terms become X^{2l}/(l!)^{2D+2} and Y^i/(i!)^{D+2}. QED

## 6. A timelike step: averaging

**Theorem 16.** Class M_time: mu=b right of a timelike curve (v<=h(u) region), a left of it, h any increasing function. Call a b-point a corner if no other b-point is to its left (u smaller, v larger), and likewise an a-point if no other a-point is to its right. Let H be the union of the right-hand quadrants of b-corners and left-hand quadrants of a-corners. Given the corners and the number n of other points, those are iid uniform in H with labels fixed by which part of H they are in, whatever h is.
So the average of any exact rule over (i) fresh uniform positions of the others in H, or (ii) uniformly over all re-matchings of their u-ranks with their v-ranks that stay in H, is again exact on M_time, with no larger second moment. Version (ii) uses only the order, the labels and which of two spacelike points is on the right.
Proof. H lies in the correctly labelled regions because h is increasing, and a configuration with these corners has all others in H and nothing outside. The Poisson density is constant, so the conditional law is uniform on H^n. Given the unordered sets of u-values and v-values the matching is uniform over allowed ones, and allowedness depends only on ranks. Then apply the tower property and Jensen. QED
(That the averaged rule is quiet is NUMERICAL only.)
