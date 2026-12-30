# Blind derivation A1: adjoint spin-0 spectrum on AdS5 x SU(3)/T^2 (arXiv:2610.08939 family)

Status: NUMERICAL (double precision, residuals ~1e-13), with exact values recognised at (2,2) and (4,4).
Blindness: only papers/dark.tex and papers/martin-reall were read. Nothing in the repo, sibling folders or the web was seen.

## Answer
In the 8 there are exactly 15 physical real scalars (each an octet) at every point tested, all with positive kinetic term and
real m^2. **Exactly one of them is below the BF bound, everywhere on both components of Sigma=0.**

| point (s1,s2) | lowest m^2L^2 | full list (multiplicity in brackets) |
|---|---|---|
| (2,2) KE | **-4.4673758792** = 30-6 sqrt33 | -2.9782505862 (20-4 sqrt33), 0, 1.0217494138 (24-4 sqrt33), 2.5108747069 (14-2 sqrt33), 16, 20, 25.4891252931, 32 [2], 40, 42.9782505862, 46.9782505862, 56, 64.4673758792 |
| (4,4) | **-5.9565011723** = 40-8 sqrt33 | 5.0217494138 [2] (28-4 sqrt33), 16 [2], 24 [3], 40 [3], 50.9782505862 [2], 72, 85.9565011723 |
| p1 (2.87736, 6.65334183596543) | **-5.9551541076** | 5.2533133281, 5.7149883050, 13.8283364053, 14.8375760435, 17.6800190543, 24.4013887340, 26.9313728653, 36.6894895286, 38.4788444421, 41.0095533612, 57.4686145913, 57.6159913186, 67.8108164787, 105.7348077066 |
| p2 (3.55091, 6.34568226173442) | **-6.7735875918** | 10.2855991314, 14.3227079081, 20.9325850242, 25.8467109831, 26.1581811921, 33.0830764455, 40.7043609268, 41.3410746662, 42.7004634040, 48.6756164100, 53.9257483463, 58.6035417993, 62.3885672937, 99.8438350127 |
| triangle (2.85619512872418, 1.5) | **-4.4553237512** | -2.9164519831, -0.9034404099, 1.0831479806, 3.9954556609, 14.9257838731, 18.1028190269, 23.6815797951, 31.2909337740, 31.7984728936, 38.7662092219, 46.1892437053, 50.3185669057, 53.3314678882, 75.7459606238 |
| boomerang (8.3547824603252, 3) | **-6.5944878134** | 8.4536777827, 10.9385848598, 18.8347304758, 19.3610554721, 22.9731492172, 30.2989218142, 37.5797708705, 39.2574387523, 42.7125663795, 44.1259798129, 59.9889358216, 60.9714236268, 66.8216861318, 115.4882212939 |
| boomerang, f1=0 (12.7905422216, 2.43847795305) | -6.92400438 | see special_output.txt |
| triangle, a2=a3, f1=0 (5.78388218142, 1) | -4.85978519 | see special_output.txt |
| boomerang, a1=a2, f3=0 (4.62710574513)^2 | -6.90741642 | see special_output.txt |

p1, p2 polished at fixed s1. Convention used by eq:par of dark.tex: s_a = R^2/alpha_a^2 = alpha_3^2/alpha_a^2. NOTE the sentence just before
eq:par defines s_{1,2} = alpha_{1,2}^2/alpha_3^2, the inverse. Only the eq:par version fits "(2,2) is Kaehler-Einstein"
(alpha_3^2=alpha_1^2+alpha_2^2), so that is what I use. L^2/R^2 = 1/2, 1/3, 0.2905894410, 0.2962965157, 0.4720028781, 0.2613220835.

Scan (scan.py, 15+22 points in the fundamental wedge; S3 symmetry gives the rest). Largest value the lowest mode reaches:
**-4.4527581 on the triangle at (3.2017,1.3986); -5.9479443 on the boomerang at (5.774,3.073)**. A scan, not a proof. NUMERICAL.
On the boomerang all other modes have m^2>0; the next two on the triangle (down to -2.98) are above BF.

## Derivation
Action S = (1/2k^2) int [ sqrt(-g)(R - |G|^2/2) - C^G^G/6 ], G=dC; EOM R_MN = G_MPQR G_N^PQR/12 - g_MN G^2/144 and d*G+G^G/2=0,
as in dark.tex and (up to orientation) Martin-Reall. Orthonormal frame of (Poincare AdS5 as a solvable group) x flag; structure constants from dark.tex,
Jacobi checked. On an equivariant tensor T_a (a in 8) X_i T_b = -T_a rho(T_i)^a_b /alpha; LC connection by Koszul. phi=z^Delta, m^2L^2=Delta(Delta-4).

Linearised equations (all components, no gauge condition used):
 dR_MN = (1/2)(D^P D_M h_NP + D^P D_N h_MP - D^2 h_MN - D_M D_N h) = d[G G/12 - g G^2/144],
 D_M( dG^{MNPQ}(indices up, with -h G terms) + (1/2) h G^{MNPQ} ) + CS = 0.

Ansatz, T^2-invariant tensors with values in the 8: h_{mu nu}: a(2), b(2); h_{mu m}: 6; h_mn: 12; c_mnp: 16; c_{mu np}: 12. N=50.
Left out: c_{mu nu p}, c_{mu nu rho}. PROVED zero: a scalar phi enters an AdS5 p-form's Hodge decomposition only for p=0,1 (phi, d phi),
or p=4,5 through epsilon; the 2- and 3-form parts carry only transverse 1-/2-forms. Equivalently an ISO(3,1)-invariant z-dependent
c_{mu nu .} vanishes. dG_{mu nu rho sigma}=*d phi Y needs m^2 Y=0 and dY=0, impossible in the 8.
CS term: G is internal, and a spin-0 dG has at least 3 internal legs, so G^dG=0 identically (PROVED). It plays no part in this sector.

Gauge directions (m^2-independent): xi_mu=k d_mu phi (2), xi_m=k_m phi (6; dc = i_xi G), Lambda_mn (12), Lambda_{mu m} (6); rank 20 of 26.
They solve every equation for every m^2 (matrix residual <1e-12). The 50x50 matrix pencil is exactly linear in x=m^2L^2 modulo gauge.
Physical = kernel of the 50x50 pencil mod the 20. Eigenvalues: two independent random 50->30 row compressions, keep the common ones, then
check the rank drop of the full pencil. Count: 15 at all 9 points, incl. coincident radii and vanishing flux; agrees with
the dof count nS+n3-n2-n0+1 = 12+16-12-2+1 = 15.
Cross-check of completeness: on the complement (a,h_mn,c_mnp) the symmetric quadratic form has 30 roots = 15 physical + 13 at x=0
+ 2 at x=5; the last 15 solve the reduced form but not the h_{mu m}, c_{mu np}, D_mu D_nu phi equations.

## The sub-BF mode: required checks
(i) At complex Delta=2+i nu every component of the Einstein (11x11x8) and 3-form (11^3x8) equations has residual <1e-13, in a unit where dRic ~1-5.
(ii) Not gauge: orthogonal to the 20-dim gauge space with norm 1. Invariants: d|G|^2 (constant on the background so invariant) has norm
  3.157 (4,4), 6.834 p1, 4.873 p2, 1.372 tri, 9.820 boo. It is 0 at (2,2), where the mode is a primitive (1,1)-form with no scalar part; there and
  elsewhere the diagonal-eigenblock part of d(Ric^m_n) is invariant and has norm 1.197 (2,2), 1.698, 4.073, 3.241, 1.073, 6.124.
(iii) Kinetic sign: quadratic action as symmetric Q(m^2) (asymmetry <1e-10, i.e. the equations do come from one action, fixing the relative h/c
  normalisation). Kinetic coefficient u^T Q'(m^2) u is positive for all physical modes at all points (sub-BF: 0.2206, 0.2338, 0.2546, 0.2407, 0.2288, 0.2671
  for |u|=1). It is a tachyon, not a ghost. (Sign convention: TT graviton and c_mnp are positive. Zero modes at x=0 not evaluated.)
(iv) m^2 real: eigenvalues real to <1e-12; also implied by symmetric Q plus positive kinetic form on 15 modes = the full count.
(v) Flux sign: spectra identical (run at (4,4), p2). PROVED: x^1 -> -x^1 with C->-C maps (g,G)->(g,-G); flipping orientation/CS sign is the same statement.

## Independent sanity checks
1. (2,2) versus Martin-Reall: separately computed Hodge spectrum in the 8 (units c^2): functions 4,6; coclosed 1-forms 8,8; primitive transverse
   (1,1)-forms **9-sqrt33=3.2554373535**, 8, 12, 9+sqrt33. The first lies in their unstable window (2,6). Their formula
   m^2L^2 = 2y+4 -+ sqrt(64y+16) gives -4.4673758792 / 25.4891252931 etc: all 15 of my values are in their table.
2. Singlets: same code, trivial rep, versus a separately written 4-scalar potential: agree to 8 digits at six points (t4_singlet.py).
3. Background Ricci from the homogeneous-space curvature agrees with eq:eoms; q1,q2,q3 of eq:fi-sol and Sigma = -(e3^2)(q3^2-q1q2) confirmed (R=1).

## Mistakes / gaps found in the sources
- dark.tex, "Comments on perturbative stability": the three-scalar truncation drops the invariant axion c_3=chi*psitilde (d psitilde != 0), which
  mixes linearly with the metric scalars through |G+chi d psitilde|^2. So their masses are not the true singlet masses. NUMERICAL, two methods:
  (2,2): they get 8,20,24; correct -4,8,24,36 (one singlet exactly AT the BF bound). (4,4): 8,20.3406,35.6594 -> 8,8,24,48.
  p1: 2.0179,21.2165,42.2083 -> 1.9471,8.2705,25.2954,55.3723. p2: 5.5708,19.2966,44.6196 -> 2.1119,18.4270,27.8652,50.5697.
  boo: .2140,20.5293,48.7425 -> -1.6629,15.7403,25.8744,59.0199. ("They get" = my evaluation of their V and g_ij; they print no numbers.)
  The zero-mass condition at extrema of n12 should survive: the family has chi=0, so its tangent is still a null vector of the bigger Hessian.
- dark.tex says (2,2) lies on a boomerang. Tracing Sigma=0 from (2,2) reaches (5.784,1), i.e. it is on the curved triangle; the upper-right
  boomerang meets s1=s2 at 4 and 4.6271. Conflicting definitions of s_a, see above.
- Martin-Reall: the massless adjoint scalar attributed to each Killing potential (lambda=4c^2, minus branch) is pure gauge: xi_m = alpha(x) d_m Y,
  Z^+=alpha, Q=-alpha, n^- = -2c alpha, S=T=0 satisfies all their equations iff box alpha=0. For lambda=4c^2 grad^+grad^+ Y=0, so
  their gauge B=0 is empty and their eq (00eq3) is absent. Same for the minus branch of the 1-form tower at lambda_1=8c^2 here
  (m^2L^2=8, a pair), where grad^+_(m Y_n)=0. My unfixed count has neither (only one zero, the lambda_(1,1)=12c^2 one). By-hand check for the first; the second
  rests on the count and a numerical check that the kernel is exactly {4,4,8,8}. No effect on stability.

## Not checked / doubts
- Only the 8 (and singlets). Other reps, fermions, vectors, tensors: not looked at.
- Double precision, no interval arithmetic: "below BF along the whole family" is a scan. Margins (>=0.45) dwarf the errors (<1e-9).
- The same derivative routine underlies the equations and the invariants; protection against a common error is the gauge test, Q symmetry, MR and V4.
- Un-walled AdS5 vacuum only; nothing here concerns a bubble wall.

## Files (OMP_NUM_THREADS=1 python3 ...)
background.py; core.py (geometry, linearised equations); modes.py (ansatz, gauge, pencil); analyse.py ke im p1 p2 tri boo (add - to flip flux, e.g. p2-);
t3_martinreall.py; t4_singlet.py; scan.py (~2 min; scan_output.txt); special.py (~2.5 min; special_output.txt).
