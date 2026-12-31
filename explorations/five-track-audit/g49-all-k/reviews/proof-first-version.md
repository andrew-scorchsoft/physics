<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# All-k value of the undeformed centred D(-1)/D3 integral

Status words: PROVED = written proof below (no independent referee yet). KNOWN = cited. NUMERICAL. OPEN.
Everything here is one agent's work and has had no specialist or second-agent check.

sigma(k) := sum_{d|k} 1/d.  n' := k-1.  M_k := Hilb^k_0(C^2) with Nakajima's metric g (level zeta != 0), dim_R 4(k-1).

## 0. Verdict

Theorem A (geometry, PROVED given two cited theorems).  For every k, the Euler form of the Levi-Civita
connection of g is absolutely integrable on M_k and
        int_{M_k} e(g) = sigma(k) = sigma_1(k)/k.
Theorem B (matrix integral, PROVED under H1).  Under H1 below, for every k the undeformed integral Z_k(zeta) converges
absolutely for every zeta in C^3 (zeta=0 included), as do its photon-source moments; it does not depend on zeta; and
        Z_k = 2^{3k^2+6k-3} pi^{9k^2/2+2k-1} C^{3k^2/2} sqrt(k) Vol(SU(k)/Z_k) * sigma(k),
i.e. SWY's (4.23)/(C.28) with p(k) replaced by sigma(k). (2-power beta^k fixed by accepting SWY's k=1 value.)
Corollary C (conditional on SWY sec. 4 except one power of k).  With physical CM coordinates in the vertices, c_k/c_1 = sigma(k).

H1: the integral is over the real cycle printed in SWY (Hermitian X_mu, X_a; w-bar = w^dagger) with bosonic action the
positive ADHM form (V below) and with the fermion bilinear of the D=6 N=(1,0) -> D=0 reduction, i.e. S = C Q Psi as in (C.7) with
Q^2 = gauge transformation by phi. H1 is the *supersymmetric* action. Whether SWY's literal signs/disk amplitudes
give it is a separate question that I did not examine. Convergence (Thm B1) does NOT need the signs, only the coupling pattern.
What this does not give: that string theory's D^4F^4 amplitude is this integral; contributions beyond leading order; the full modular function.

## 1. What was already known (papers opened)

- Dorey-Hollowood-Khoze hep-th/0105090 sec. 4: (4.8) I_bulk(k,1)=sigma(k); (4.9) boundary 1-sigma(k); (4.10) p(k)-sigma(k).
  Rigour: (4.8) is *inferred* by matching the D3 four-point amplitude to Green-Gutperle's h(tau) (App. A, last lines). Used as a test of
  Green-Gutperle this is circular. (4.9) uses free asymptotics plus one D0-D4 bound state per k. k=2 checked by Eguchi-Hanson.
  Coupling/FI independence argued by Q-exactness; no estimate.
- DHK hep-th/0011247 (4.23): "We strongly believe that there is no such discontinuity" at zeta=0, g_0 finite. No proof.
- Hollowood hep-th/0202197 before (5.28): the integral "has not been explicitly evaluated for all k, there are strong indirect arguments".
- Bruzzo-Fucito-Morales-Tanzini hep-th/0211108 (3.34)-(3.36): deformed count p(k), and ln Z = sum q^k sigma(k) as an algebraic log.
- Carlsson-Okounkov 0801.2565 Cor. 1: rigorous product formula. SWY deformed integral / prefactor = Z_k^{def}/c.
- Moore-Nekrasov-Shatashvili hep-th/9803265: pure SU(N), D=10 deformed integral = sum_{d|N}1/d^2; contour prescription assumed.
- Austing hep-th/0103159: absolute convergence for pure D=4,6,10 Yang-Mills integrals. No fundamentals, no FI.
- Carron 0811.3870 Thm B: Nakajima's metric = Joyce's QALE metric. Joyce math/9905043 Def. 2.1 (9): estimates for all derivatives.
- chi(generalised Kummer K_{k-1}) = k^3 sigma_1(k): KNOWN (Debarre alg-geom/9711035 and refs, as cited in the repo; not reopened).
- Repo G49 v4 sec. 5: has the Kummer comparison as a proposal and says "power counting, not a full proof". Theorem A closes that.
Searches run 30 Dec 2026 (four web searches + the papers above): I found no earlier proof of Theorem A or B. This is a short search, not
a full one; Carron's L^2-cohomology papers, Sethi-Stern and Kac-Smilga were not opened. KNOWN as a physics statement; proof status: none found.

LEAD CHECK. "Centred integral = coefficient of the CM volume, i.e. of c in log Z" is the right number but not an argument: Z^{def}_k/c =
sigma(k)+O(c), and c -> 1 (not 0) at m->0, fixed eps, gives p(k). No limit of the deformed integral singles out sigma(k). FALSE as a derivation.

## 2. Theorem A: proof

Notation. A configuration is a k-point multiset x in C^2. Single linkage at height t: join points at distance <= t.
Dendrogram: k-1 merges v with heights s_v. Merges with s_v <= D are "core".

A1. Cluster-exact metrics. *There are thresholds D_1<D_2<... (D_1 as large as we like) and translation-invariant metrics g^0_k on
Hilb^k(C^2), g^0_k = k|dc|^2 + g^0_{k,cent}, such that if supp splits as A|B at distance > D_k then g^0_k = g^0_A x g^0_B.*
Proof. Induct. On W'={some split at distance > D_{k-1}} set g=g^0_A x g^0_B. Well defined: two splits A|B, A'|B' have all four
intersections mutually > D_{k-1} apart, so both products equal the fourfold product by induction. With D_k=D_{k-1}+1, the closure of W={some split > D_k}
lies in W'; glue to any invariant metric of the form flat c + centred by an invariant cutoff that is 1 on W and supported in W'. QED

A2. *int_{M_k} e(g^0_k) = sigma(k), and the integrand has compact support.*
Proof. Off {D_k-connected configurations}, g^0 is locally (flat R^{4j}) x (rest), j>=1, so Pf(curvature)=0. The remaining set is compact in M_k.
Take a flat complex torus T with injectivity radius >> k D_k. Each configuration on T splits into D_k-components that lift to C^2;
the product of the g^0's of the components is a smooth metric on Hilb^k(T) (component splitting is an open condition), and it induces one on
K = fibre over 0 of the sum map. With m>=2 components K is locally C^{2(m-1)} x prod M_{k_i} with product metric, so e=0 there. With one component of centre
c the sum condition is kc=0: k^4 points c, each with a neighbourhood isometric to the connected part of M_k. Chern-Gauss-Bonnet on the
closed manifold K: k^3 sigma_1(k) = chi(K) = k^4 int_{M_k} e(g^0). QED  (No asymptotic estimate is used.)

A3. *int e(g) (limit over balls) = int e(g^0).*
Orthonormal frame for g^0: for each non-core merge v joining X,Y four parallel fields e_a (relative translation of X and Y); core directions.
For v let P_v be the partition {X, Y, siblings met on the path to the root}; all inter-cluster distances are >= s_v, and the e_a are flat directions of
V_{P_v}. Joyce (9) / Carron (3.2), with mu >= s_v, nu >= 1, l=0,1,2:
   g = flat_V + g_Y + O(s_v^{-2}),   g_Y = product of Nakajima metrics,      (*)
in the holomorphic identification, which is the same one used for g^0 (union of subschemes). g^0=flat_V + g^0_Y exactly.
Hence h=(g^0)^{-1}g has the block form 1_V + h_Y + O(s_v^{-2}), with two derivatives. Applying (*) once more to the partition into cores, and compactness of the
cores modulo translation, h, h^{-1} and two derivatives of h are bounded (D large). Put u=h^{1/2}, nabla~ = u nabla^g u^{-1}, a g^0-metric connection with
Pf(nabla~)=Pf(nabla^g), A=nabla~-nabla^0, F_t the curvature of nabla^0+tA. Each of A, F_t, F_0 has its row a (a in v) = O(s_v^{-2}).
So a matrix entry (a,b) is <= C s_a^{-1}s_b^{-1} (core index: s=1). In the transgression T= const int_0^1 Pf(A,F_t,...,F_t)dt every one of the 4(k-1)
frame indices occurs once, so |T| <= C prod_v s_v^{-4}. The region with s_v in given dyadic intervals has volume <= C prod_v s_v^4.
With a cutoff chi_R(rho), |d chi_R| <= C/R, supported where the root height is ~R:
   |int chi_R (e(g)-e(g^0))| = |int d chi_R ^ T| <= C R^{-1}(log R)^{k-2} -> 0. QED

A4. Absolute integrability: from B5 below, |R_abcd| <= C(s_a s_b s_c s_d)^{-1}, so |e(g)| <= C prod_v s_v^{-8}, against volume prod s_v^4. QED

## 3. Theorem B: proof

V_zeta = sum_{a<b}|[X_a,X_b]|^2 + sum_{a,mu}|[X_a,X_mu]|^2 + sum_a|X_a w|^2 + sum_c|F^c(X_mu)+W^c/2-zeta^c|^2 (constants irrelevant), a=1..6, mu=1..4,
X_mu traceless. V_0 is homogeneous of degree 4. l_z(h) = infinitesimal gauge action, L=l*l.

B0. V_0=0 iff w=0 and all X commute.  Rotate to [B1,B2]+IJ=0. Let S = C[B1,B2]I. Since IJ has rank one, J|_S=0 (Nakajima's Prop. 2.8, whose proof
does not use stability). S is invariant; tracing the real equation over S gives |offdiag B|^2+|I|^2=0, so I=0; same for J with adjoints. Then
[B1,B2]=0=sum[B,B*], and sum_{mu<nu}|[X_mu,X_nu]|^2=sum_c|F^c|^2 makes all X_mu commute. The rest is immediate. QED

B1a. One-scale lemma. For |(X,w)|=R and V_0<=eta R^4, compactness and B0 put (X,w)/R within delta of a commuting tuple with w=0. By pigeonhole on finitely
many ratios, the joint eigenvalues in R^10 form clusters with separation >= cR and diameter <= tau R, tau<<c, each "near" (|chi|<=tau R) or "far"
(|chi|>=cR) from the D3. As X_mu is traceless there are p near and q far clusters with (p,q) != (1,0). Choose the slice x_AB.Y_AB=0 (10-dim dot product of centre
difference and off-block). It is transverse (implicit function theorem, uniform by scaling); the Jacobian is homogeneous of degree 2 sum k_A k_B, so <= C R^{that}.
On the slice, with Y'=Y+S(w_A w_B^*) for near-near pairs (S imaginary-quaternion right inverse of size 1/R),
   V_0 >= c[ sum_A V_0^A + R^2|Y'|^2 + R^2|w_far|^2 ].                                  (1)
Reason: T_xY=(chi_x^chi_Y, chi_x a_Y - a_x chi_Y, (a_x^a_Y)^-) vanishes on x.Y=0 only for Y=0, so |T_xY|^2>=c|x|^2|Y|^2. Errors are tau R|Y'|, |Y'|^2<=delta R|Y'|,
tau|w|^2, |w|^4/R^2<=delta^2|w|^2, delta R|w_far|; all are absorbed using V_0^A>=c_{k_A}|w_A|^4 for near blocks, which is
  V_0(X,w) >= c_k |w|^4                                                                 (2)
proved by the same induction (k=1: |W|=|w|^2; if V_0>eta R^4 trivial; else (1) for smaller blocks). Also V_zeta >= V_0/2 - k|zeta|^2, and Re V_zeta likewise for complex zeta.
Far blocks are pure 10-dim su(k_B) problems, treated identically (no w).

B1b. Tree. Iterate until every block has norm r with r<=R_0 or V_0>eta r^4 ("leaf"). Nodes v carry scales s_v>=R_0. Then
V_0 >= c[sum_leaf r^4 + sum_v s_v^2(|Y'_v|^2+|w_far,v|^2)] - C. All off-block entries at v are <= P/s_v, far w are P/s_v, P a polynomial in the rescaled variables.

B1c. Pfaffian weights. In the tree basis give each fermion component a weight: off-block or far mu at v: s_v^{1/2}; block-trace zero modes at v: s_v^{-3/2};
leaf: 1. Every entry of the fermion matrix is <= P x (product of its two weights): off/off same node <= C s_v; different nodes: <= the larger scale
coefficient P/s; a trace mode t at v commutes with everything inside its blocks, so it couples only to off-blocks at u above or at v with coefficient P/s_u <= P s_u^{1/2}s_v^{-3/2},
or (lambda, far) to mu with coefficient w=P/s_v; zero/zero = 0. So |Pf| <= P x product of weights. Counting:
  off-blocks: orbit s^{2}, 18 transverse s^{-18}, 32 fermions s^{16}: 0.   far w,mu: s^{-4}s^{4}: 0.
  near/far node: volume s^{4(p+q-1)+6q}, zero modes 8(p+q-1)+8q: total s^{-8(p+q-1)-6q}, at most s^{-6}.   10-dim node with q blocks: s^{-14(q-1)}.
Dyadic sums converge for every k. Hence absolute convergence for all zeta in C^3, locally uniformly, with any polynomial insertion in w; Z_k(zeta) is entire. No sign of any
coupling was used. Deleting m fermion rows costs at most s^{3m/2}. QED

B2. zeta-independence. d_zeta S = C Q(Tr chi_i) for the three traces chi_R, chi_C^(1); Q S=0; H integrals are Gaussian. int Q(Tr chi_i e^{-S}) is a total
boson derivative plus total Berezin derivatives (Q has zero divergence: QH=[phi,chi], Q psi=[phi,B]). The flux density deletes two rows (times at most |phi| on an off-row), so it decays with total exponent
<= -6+3 per root node and is integrable; hence the flux through |X|=R_j -> 0 along a sequence. So dZ_k/dzeta=0 for real, hence complex, zeta; continuity gives zeta=0.
Rescaling X,w -> C^{-1/4}, Psi -> C^{-3/8} shows Z_k(C,zeta)=C^p Z_k(1,C^{1/2}zeta), so C-independence follows with no second Ward identity.

B3. Moments (general k). From S containing (1/16C)|W-zeta|^2-type square and B2: <exp(eta_c Tr W^c)> = exp(4kC eta^2), so the four-point moment is
64 k^2 C^2 (3 pairings), agreeing with (4.20). With SWY's real source -iJ.TrW/sqrt2 I get exp(-2kCJ^2), not (4.19)'s exp(+2kCJ^2): harmless at fourth order.

B4. Reduction C->infinity at fixed zeta != 0. {V_zeta>eps}: bounded by C^{const} e^{-(C-1)eps} x (convergent integral) -> 0.
{V_zeta<=eps}, eps small: (i) no far cluster and L>=c. By contradiction: bounded sequences limit to a point with nontrivial stabiliser projector P0, P0 w=0,
so |tr P0(mu-zeta)|=|zeta|rk P0; unbounded ones by (1) reduce to smaller blocks, a far block having tr_B(mu-zeta) -> -k_B zeta. (ii) mu has a bounded right inverse there
(<I_c l h, I_d l k> = delta L + O(mu-zeta)), so every point is z+v, z in N:=mu^{-1}(zeta) nearest, v=sum I_c l_z(k_c), |v|<=C sqrt(eps), and |mu-zeta|>=|Lk|/2.
Use N_c=sqrt(C) L k_c, Xi=sqrt(C) L^{1/2}chi. Measures: det L^{-3/2} (normals), det L^{1/2} Vol U(k) (free orbit), det L^{-3} (chi), det L^{4} (heavy fermions): total det L^0.
Tube Jacobian 1+O(|v|), bounded.

B5. Tail on N. L >= c(sum_v s_v^2|h_v|^2+|h_leaf|^2) (same induction). For a trace direction T_a at v, l*T_a is off-block of size 1/s, so the horizontal projection is
e_a=T_a+O(s_a^{-2}). Let C(x,y) be the g x Im-H + g valued form d mu_c(x,y), <l_x h,y>. C(e_a,e_b) is O(1/s_a) on off-blocks at scale >= s_a and O(s_a^{-2}) elsewhere, so
|L^{-1/2}C(e_a,e_b)| <= C s_a^{-2} for every unit horizontal e_b; hence <= C/(s_a s_b). Gauss + O'Neill: R = sum of three pairings of <C,L^{-1}C>, giving A4.
Also (l L^{-1}N)_{off,>=s} = O(|N|/s): test Lk=N with the off-block part of k.
So with zero modes scaled by C^{-1/4} and heavy modes by C^{-1/2}L^{-1/4}: zero/zero entry <= P/(s_a s_b); zero/heavy <= P C^{-1/4}/s_a; heavy/heavy = const + P C^{-1/2}. The normalised integrand is
<= P prod_v s_v^{-8} x vol(prod s_v^4), uniformly in C>=1. Dominated convergence applies and only zero/zero survives.
Volume of N/U(k) = flat Lebesgue volume (omega_C is standard on distinct points).

B6. Local identity. Horizontals = S x E, E symplectic of dim 2n'. K_h(x,y)=omega(x,hy) symmetric. chi exchange gives exp(4C S_{ijkl}psi^1_i psi^2_j psi^3_k psi^4_l), S = sum of 3 pairings of K L^{-1}K
in Sym^4 E. The curvature is K L^{-1}K times invariant tensors of S; as a hyperkahler curvature it lies in Sym^4E, so it is a universal constant times S. With (psi^1,psi^2)=eta, (psi^3,psi^4)=dx both
Berezin integrals are the same: fibre integral = C^{2n'} 4^{n'} Pf(Omega)/vol = C^{2n'}(16 pi^2)^{n'} e. The constant 4 is k-independent; fixed at k=2, and checked at k=2,3 pointwise to 1e-14
with fixed sign +1. The phase is constant on N: with a symplectic basis of E the heavy block has determinant Pf([[0,L],[-L,0]])=det L>0 per SU(4) index.
Assembling: (pi/C)^{9k^2/2}(2C)^{8k^2}C^{2k-2}(16pi^2)^{k-1} beta^k Vol U(k) int e, equal to SWY's prefactor x int e when beta=2^{-6} (its k=1 value). Overall sign relative
to k=1 = SWY's fermion-ordering convention, in which the p(k) answer is positive (deformed and undeformed integrals share this local density). With Theorem A: Theorem B. QED

Consistency: SWY's m->0 result p(k) = chi(M_k) is the equivariant total; the difference p(k)-sigma(k) sits at distance ~ eps^{-1/2}. With no deformation it is absent.

## 4. k-exponents (item e)

Vertices use X=x_CM 1, theta=theta_CM 1; generator k^{-1/2}1. d^4a_{U(1)}: k^{2}; d^8theta: k^{-4}; 1/Vol U(k)=1/(2 pi sqrt k Vol(SU(k)/Z_k)): k^{-1/2}. Product k^{-5/2} (SWY print k^{-7/2}).
Moment k^2 (B3); Z_k contributes sqrt k. Total k^0: c_k/c_1=sigma(k). With k^{-7/2} it would be sigma(k)/k. PROVED as bookkeeping, conditional on SWY's vertices.

## 5. Independent checks run (scripts in this directory)

| check | script | result |
|---|---|---|
| quotient curvature: Ricci=0, Bianchi | t1.py | 1e-15 |
| fibre = 4^{n'}Pf, k=2,3 random points | t2.py | ratio 1.000000000000 |
| int e, k=2 | t3.py | 1.49986 (cut at r=60) vs 3/2 |
| int e, k=3 Monte Carlo, 7338 pts | mc3.py | 1.352 +- 0.049 vs 4/3 (excludes 1 and 3) |
| e_a=T_a+O(s^-2); L^{-1/2}C <= s^-2 | scale.py A | bounded for s to 1000 |
| off-block of l L^{-1}N ~ 1/s | offblock.py | 1.40-1.50 constant |
| log-slope of full Pf, k=1,2,3, all channels | scale.py B | -8; 4,-4,-12; 24,8,0: equals predicted weights |
| fixed points = exp(c sum sigma q^k) | resid.py | symbolic k<=4, rational k<=12 |
| chi(K)=k^3 sigma_1 stratification | resid.py | exact k<=12 |
k=4: value 7/4 not tested numerically by integration.

## 6. Labels and gaps

(a) log-linear formula: KNOWN (Carlsson-Okounkov). (b) convergence all k: PROVED (B1). (c) removing the deformation: no commuting limit exists (FALSE that m->0 gives the undeformed value);
bypassed by B2+B4. (d) Ward/moments: PROVED under H1. (e) exponents: PROVED conditional on vertices.
Remaining:
1. H1 for the string-derived action (signs/reality). If the adjoint/fundamental Yukawa relative sign is not the supersymmetric one, B2 and B6 fail (B1 survives).
2. Proof inputs trusted, not reproved: Joyce's all-derivative estimates + Carron Thm B (A3 only); chi(K). SWY's k=1 constant.
3. Unrefereed. Places a referee should attack first: error absorption in (1) with the shift Y'; the claim (*) uses the same identification for g and g^0; uniform tube (B4 ii); coercivity of L in B5.
4. Search for priority was short.
Falsifier: a k=3 direct evaluation of the undeformed supersymmetric matrix integral differing from 4/3 (SWY normalisation), or a k>=4 bulk Euler integral differing from sigma(k).
