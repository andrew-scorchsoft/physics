# k D-instantons on one D3-brane: the k-dependence of the D^4F^4 coefficient (blind calculation)

Status labels: DERIVED (argument below), EXACT (computer algebra), NUMERICAL (Monte Carlo), KNOWN (read in the cited source).
Target: arXiv:2602.21281v1 (Scheinpflug, Wang, Yin = SWY). Only v1 exists (v2 gives 404; no arXiv comment) on 30 Dec 2026.
Two papers of Dec 2026 (2612.27028, 2612.31208) quote its multi-instanton conclusion without questioning it.

## Result
c_k/c_1 = sum_{d|k} 1/d :  k=2: 3/2,  k=3: 4/3,  k=4: 7/4.
SWY publish p(k)/k : 1, 1, 5/4. Two independent changes: one factor of k (measure), and p(k) -> sum 1/d (disconnected part).
The result is what Green-Gutperle conjectured: h = ln|tau_2 eta^4|.

## 0. Conventions
C = C_{D^2} = pi^3 tau_2. U(k) matrices M = M^a t^a, Tr t^a t^b = delta^{ab}, so t_{U(1)} = 1/sqrt(k), and M^{U(1)} = sqrt(k) m for M = m 1.
V = Vol(SU(k)/Z_k), Vol U(k) = 2 pi sqrt(k) V  [U(1) circle: exp(i s/sqrt k), s in (0,2 pi sqrt k), then divide SU(k) by Z_k].

## 1. The U(k) measure
From (hannu): 2^{-8k^2} C^{-4k^2} (2pi)^{-5k^2}. Per generator, d xi_1 d xi^2 -> C/(int dtheta) int dxi^1 e^{C xi1^2/4} = 2 sqrt(pi) C^{1/2}/(int dtheta).
Gives 2^{-12k^2} pi^{-9k^2/2} C^{-7k^2/2} / (4^{k^2} Vol U(k)). Agrees with SWY (instannu). Stretched modes: 2^{-6k} pi^{-2k}. Agrees with (mixannu).

### Cluster check of the full measure (EXACT, code/measure.py)
Instantons far apart: X = U diag(x_i) U^+. Orbit Jacobian per pair R^2; coset volume Vol U(k)/(2pi)^k; Weyl factor 1/k!.
18 transverse real off-diagonal bosons: (16 pi/(C R^2))^{9}; 32 fermions: Pf = (C R/sqrt2)^{16}. All R cancel.
U(k) measure -> (1/k!) prod_i [U(1) measure of instanton i], constant exactly 1 for k=2,3,4. So the measure BEFORE the centre-of-mass split is right.

## 2. Centre of mass: 4 bosons, 8 fermions, one U(1) volume
X, theta: 10+16 U(1) components. The D3 lifts chi^a (6, mass from w) and lambda (8, paired with mu). Left over: x^mu (4) and theta_alpha^A (8).
Vertices depend on x_CM (e^{ikx}) and theta_CM (contour pull with total boundary), where X = x_CM 1 + ..., so
  prod d^4 X^{U(1)} = k^{2} d^4 x_CM ;  d^8 theta^{U(1)} = k^{-4} d^8 theta_CM ;  1/Vol U(k) = k^{-1/2}/(2 pi V).
Product k^{2-4-1/2} = k^{-5/2}, PROVIDED chi^{U(1)}, lambda^{U(1)} stay in the orthonormal t^a basis inside Z_k. SWY say they do
("all the integrals over U(k) adjoint matrices are defined via d^{k^2}M = prod dM^a, M = M^a t^a", App. C) and their sqrt(k) in Z_k requires it.
SWY print k^{-7/2} in the k-instanton measure and in (bigampk), hence k^{-3/2} in (bigbigequation). Redoing every other factor symbolically
(powers of 2, pi, tau_2, alpha') reproduces theirs exactly; log(mine/theirs) = log k. (EXACT)
k^{-7/2} is the right exponent for 10 bosons + 16 fermions in flat 10D: 5-8-1/2 (Sen 2104.15110, eq. enewonenn with A_k). Here it would also follow
if chi_CM, lambda_CM were rescaled too (k^{3-4} = k^{-1}), but then Z_k would have to change by k^{+1}. Either way one k is lost.

## 3. Vertex insertions
Each disk is Tr(wbar sigma w); no explicit k. V_- supplies all 8 theta_CM; 4 insertions can supply at most 8 theta, so none can be a relative theta.
Source J^c Tr(wbar tau^c w): shift D^c -> D^c - iJ^c 1. -2C Tr D^2 gives exp(2 k C J^2) and an FI term, on which Z_k does not depend.
Four derivatives: 2^6 k^2 C^2 (dd+dd+dd). Factor k^{2}. Agrees with SWY. Checked numerically below: <|Tr W|^2> = 24 k C.

## 4. The matrix integral
Z_k = 2^{3k^2+6k-3} pi^{9k^2/2+2k-1} C^{3k^2/2} sqrt(k) V X_k defines X_k. Same prefactor as SWY (maintextZk), including sqrt(k), which comes from Vol U(k).
Then c_k/c_1 = k^{-5/2} k^{2} k^{1/2} X_k = X_k (EXACT powers in measure.py). SWY have X_k = p(k) and an extra 1/k.
Why the prefactor is right: per generator the constraints (D, lambda), chi Gaussian and gauge volume give one constant; cluster factorisation (sec. 1) forces
it to be 1; per 4-dim hyper the measure is 2^{-4}pi^{-2} d^4X d^8Theta, and with any triholomorphic mass v one flat hyper integrates to
2^{-4}pi^{-2} (pi^2/v^4)(2^4 v^4) = 1. So X_k is the Euler (Gauss-Bonnet) integral, normalised to 1 per isolated fixed point.

### X_k is the BULK integral, not the Euler number
SWY insert (eps_1, eps_2, m) and send m -> 0 at fixed eps. Their integrand (Zk3), k=2, residues done exactly (code/loc.py):
  X_2(eps,m) = (4 eps1 eps2 - eps m + m^2)/(2 eps1 eps2) = 2 + m(m-eps)/(2 eps1 eps2),  eps = eps1+eps2.
It is homogeneous of degree 0: the limit eps,m -> 0 depends on the direction. m->0 first gives 2; m->eps1 gives 3/2; m >> eps diverges.
So "the (eps,m) dependence will vanish when we take the limit m->0" does not show that the limit equals the undeformed integral.
Reason: the deformation gives the separated instantons (r ~ 1/eps) a finite contribution, (1/2!) Z_1^2. Undeformed, that region has 8 unsaturated relative
theta and contributes nothing.
Subtract it by the logarithm. With Z_1 = (eps1-m)(eps2-m)/(eps1 eps2),
  [ln sum_k q^k Z_k]_{q^k} / Z_1 = 1, 3/2, 4/3, 7/4 for k=1..4, EXACTLY, for ALL eps1, eps2, m (computed for k<=4; loc.py).
All k (KNOWN): Carlsson-Okounkov 0801.2565, Corollary c_str: str q^N W(L) = prod_n (1-q^n)^{(L,K-L)-e(S)}; on C^2 with weight m the exponent is
-(m-eps1)(m-eps2)/(eps1 eps2) = -Z_1 (my evaluation; it matches loc.py for k<=4). So the connected part is sum_{d|k} 1/d for every k and all eps1, eps2, m.
In particular sum_k p(k) q^k = prod (1-q^n)^{-1}, whose log is sum_k q^k sum_{d|k} 1/d (the m->0 case, all k).
The connected part is constant, so its limit is unambiguous. The connected density decays fast (EH: Riem^2 r^3 dr ~ r^{-9} dr), so limit and integral commute
there and X_k(undeformed) = sum_{d|k} 1/d. The interchange of limit and integral for general k is argued from this decay, not rigorously proved; k=2 is checked directly in (a) and (c).

### Checks not using localisation
(a) k=2: relative moduli space is Eguchi-Hanson. Riem^2 = 384 a^8/r^12, (1/32 pi^2) int Riem^2 = 3/2 (EXACT, measure.py). Euler number 2 = 3/2 + 1/2 (boundary).
(b) KNOWN: Dorey-Hollowood-Khoze hep-th/0011247 eq. (abi): Zhat_{k,1} = sum_{d|k} 1/d, "bulk contribution to the L^2-index"; hep-th/0105090 eqs (ib2),(ib3),(nak):
bulk = sum 1/d, boundary = 1 - sum 1/d, full Euler number = number of partitions, difference is the boundary term.
hep-th/0105090 appendix (amp4scs) already has A = const alpha'^4 I_bulk(k,1), "const ... independent of k". Caveat: they use Green-Gutperle AND the
independent bound-state count (index = 1) to fix I_bulk; the second route, and (a) and (c), do not assume the conjecture.
(c) NUMERICAL: the full 44-dimensional undeformed k=2 integral at zeta=0 with its 72x72 Pfaffian (code/mm.py, ais.py; annealed importance sampling + HMC).
    k=1 calibration (exact value 1): 0.992, 1.012, 1.000, 0.996, each +- 0.008.
    k=2: X_2 = 1.492 +- 0.015 (5600 weighted samples, anisotropic start). Excludes 2 (p(2)) and sqrt(2). C_{D2}=1, absolute normalisation, no fit.
    Mean phase 0.93. Same samples: <|TrW|^2> = 47.6 +- 0.7 (48 predicted), <|TrW|^4> = 3766 +- 115 (3840 = 15*2^6*k^2), <S_B> = 20.13 +- 0.07 (20 by scaling).
    Earlier samplers: per-chain step adaptation (slightly biased; k=1 gave 0.98, 0.96) 1.42 +- 0.06; isotropic start, population step 1.416 +- 0.048.
    Both sit low but within 2 sigma; I tightened the run because 1.416 is close to sqrt(2).

## 5. Do disconnected clusters contribute to D^4F^4?
Physically Gamma_2 = Z_2 - Z_1^2/2. Each cluster needs its own 8 theta zero modes, i.e. at least four F, so Z_1^2 starts at F^8. In the undeformed integral the
subtraction is therefore automatic; with an eps/m regulator it is not, and must be done by hand.

## 6. Comparison with SWY
| item | SWY | here |
|---|---|---|
| annulus/gauge volume (instannu), 2 pi sqrt k V | as printed | agree |
| stretched modes (mixannu) | as printed | agree |
| CM Jacobian, measure after (kaction), (bigampk) | k^{-7/2} | k^{-5/2} DISAGREE |
| insertions | 2^6 k^2 C^2 | agree |
| (bigbigequation) | k^{-3/2} | k^{-1/2} DISAGREE (inherited) |
| Z_k prefactor incl. sqrt k (maintextZk) | as printed | agree |
| Z_k value | p(k) | sum_{d|k} 1/d DISAGREE (p(k) is the regulated value) |
| (multiresult), (ourresult) | p(k)/k | sum_{d|k} 1/d |
| Conclusion: Green-Gutperle ruled out | yes | no: leading k-instanton term equals their own (prop) 4 pi^4 sum_{d|k} 1/d for every k |
Correcting only k gives p(k); correcting only the limit gives sigma_{-1}(k)/k. Neither alone gives the conjecture.
Also: the "4 pi^3 h" just above (prop) should read -2 pi^4 h (tree term 2^5 pi * pi^4/48 = -2 pi^4 * (-pi/3)); (prop) itself is right.

## 7. What is not shown
- k=1 absolute normalisation taken from SWY (I re-did only the w, chi, lambda, mu integrals: 2^6 pi^{11/2} C^{3/2}, agrees).
- Leading order in g_s only. S-duality still does not force h: cusp forms are not excluded by this.
- k=3 is from the exact connected localisation result and DHK, not from direct Monte Carlo.
- One sign in my matrix code was wrong at first (a fundamental Yukawa); it gave X_2 ~ 0.3. I looked for it because 0.3 disagreed with sections 1-4, found it by re-deriving a.sigma, and confirmed it by requiring the fundamental couplings with adjoint
  generators to reproduce the 10D Yang-Mills ones (hypertest.py), a test independent of the answer. Old outputs are in code/wrongsign/.
