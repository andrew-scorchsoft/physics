# Blind derivation: instanton part of the integrated correlator <O2 O2 D Dbar>

**Blindness.** Stayed blind. I did not open anything in the repository, run its tools, or look up arXiv:2603.20083 or the excluded parts of 2403.17263. Sources read: the five files in src/ only. Two things in them are relevant: (i) the supplied set-up text mentions that an SL(2,Z) argument and "(6.10)" exist, but not the formula; (ii) 1912.13365 gives the source-free large-N result for <d_m^2 Z_inst> (K_1 Bessel), which I use only as a check on the 1/sqrt(N) correction. The repository rules are shown to every agent at the start; they mention projects by number, but no result for this observable. After finishing I noticed (section 6) what the answer resembles; that remark was not used.

Labels: PROVED (written proof here), COMPUTED (exact formula or brute force evaluated numerically), KNOWN.

## 0. Answer

C_{k,N}(y) = coefficient of exp(2 pi i k tau) (with the *whole* factor e^{2 pi i k tau}, including e^{-2 pi k y}, removed).

1. Exact, U(N), all N, k, y>0:

   C^U_{k,N}(y) = [ <I_k>_{N+1} - <I_k>_N ] + D_k[ 1 - 2 J_N ],        (A)

   where I_k = d_m^2 Z^{(k)}|_{m=0} is the source-free integrand, <.>_N the N x N Gaussian average with the same y, and

   D_k f = sum_{p<=q, pq=k} { -2(p+q)/(pq(1+delta_pq)) f - 2(p-q)/(pq) (p d_p' - q d_q') f }_{p'=p,q'=q},
   J_N(P,Q) = PQ/(P-Q) int_0^inf dt e^{-(P+Q)t - t^2} sum_{n>N} t^n [(t+P)^n-(t+Q)^n]/n!,   P = p' sqrt(4 pi y), Q = q' sqrt(4 pi y).

   SU(N): C^SU = sum_{r=0}^N (-1/N)^r C^{(r)} / sum_{r=0}^N (-1/N)^r, with C^{(0)}=C^U and C^{(r)} the same as (A) with J_N -> J_N^{(r)} (section 4).

2. Limit N -> infinity, y>0 fixed, each fixed k, both U(N) and SU(N):

   **lim C_{k,N}(y) = D_k[1] = -2 sum_{d|k} 1/d = -2 sigma_1(k)/k**, independent of y.

   k=1: -2; k=2: -3; k=3: -8/3; k=4: -7/2; k=6: -4.
   First correction (KNOWN large-N <I_k> inserted in (A)): -4 sqrt(y/(pi N)) k sigma_{-2}(k) e^{2 pi k y} K_1(2 pi k y) + o(N^{-1/2}).

3. Normalisation: -2 per single box is right. U(1): d_m^2 Z^{(k)} = -2 sigma_{-1}(k) (k=1: -2, from Z^{(1)}=-m^2).

## 1. Fixed points, singularities, sources

Write eps1=1+d, eps2=1-d, a real, chi_s = a_u + i[(i-1)eps1+(j-1)eps2]. Orientation is fixed by BGW (6.13): a pole of the gauge factor at x_j=0 and x_j=-2i with x_j=a_l-a_j, sources evaluated at a_l, a_l+2i, a_l+i. (The opposite relative orientation is inequivalent once a cubic or higher power sum is used; checked in test_pointwise.py.)

**Weight.** The 2kN tangent weights come in pairs (w, eps-w). With the 1912.13365 (B.1) mass convention a pair gives (A^2+m^2)/(A^2-1), A=w-1, where for s in Y_u and each v, A = -i(a_u-a_v) - eps1 arm_{Y_v}(s) + eps2 (leg_{Y_u}(s)+1) - 1. Hence

d_m^2 Z_Y|_{m=0} = 2 prod A^2/(A^2-1) * sum 1/A^2.      (1.1)

**Sources.** By Fucito et al (2.29)-(2.33) and 2303.13195 (2.12), D_{tau'} acting on the k-instanton summand replaces each power sum p_J(a) in the polynomial D by O_{J,Y} = p_J[A_Y], A_Y = {a_u} - sum_s ( {chi_s}+{chi_s+2i}-{chi_s+i eps1}-{chi_s+i eps2} ), a virtual alphabet. p_1 is unchanged and p_2 -> p_2+2k (this is q^k). The derivative of a product source is the product of the O_{J,Y}, all evaluated on the same tuple. So D inserted on Y is D[A_Y]: e_n[A_Y] from Newton's identities in place of e_n(a). Dbar acts on the anti-instanton side, which is trivial at order q^k: at m=0, Z_Y = O(d^{mu(Y)}) with mu>=1, so Z_inst=1 for *all* source values, and no mixed q^{k+j} qbar^j term exists at order m^2.

**Normal-ordered determinant.** With sigma^2=1/(4 pi y), Laplacian D_L e_n = -(N-n+2)(N-n+1)e_{n-2}, so D(a) = exp(-sigma^2 D_L/2) e_N = E_{xi~N(0,sigma^2)} prod_i(xi+a_i) for U(N). For SU(N) sigma^2 -> sigma^2(1+1/N). PROVED (one line; checked: N=2 gives variance of D as 2 sigma^4 and 3/2 sigma^4).

**Which tuples contribute.** KNOWN result (1912.13365 Thm B.1): Z_Y ~ d^{sum mu(Y_u)-2}. Individual tuples *are* singular: e.g. k=2 gives +-4.11e3 at d=1e-4 and +-4.11e4 at d=1e-5 (test_sing.py); k=3 rows/columns likewise, (2,1) vanishes as d^4; ((2),(2)) and ((2),(1,1)) at k=4 are finite and cancel. At d=0 exactly the summands do not exist for p!=q; only the sum is analytic at d=0, because at generic eps it is a contour integral with d-independent non-pinched contour. So: sum first, then d->0.
With sources the theorem still holds because every cancelling partner (transposition of one Y_u, or a partial transposition) preserves the multiset of i+j, hence has the same D[A_Y] at d=0, and those cancelling terms are finite. What survives: one non-empty diagram, p x q rectangle with pq=k or its partial transposes.

**Derivative-of-source cross term: yes, present.** For p!=q the pair has coefficient c_{-1}/d + c_0 and source D[A_Y] at d = W_0+d W_1, so the finite part contains c_{-1}W_1 as well as c_0 W_0. Result, for x_j=a_l-a_j:

I_k^D = D_k applied to sum_l H_l(p',q') D[A_l(p',q')],                                      (1.2)
H_l = prod_{j!=l} (x_j+ip')(x_j+iq')/(x_j(x_j+i(p'+q'))),
A_l = {a} - {a_l} - {a_l+i(p'+q')} + {a_l+ip'} + {a_l+iq'}.

Status of (1.2): k=1 immediate. Any k: a p x q rectangle telescopes to A_l exactly with p'=p eps1, q'=q eps2, and H_l up to O(d^2) (phi^2 versus phi^2+d^2 in the numerators). For q=1 the row has
c(d) = -2 prod_{n=1}^{k-1} (n+(n+1)d)^2/[(n+1)(1+d)(n-1+(n+1)d)] = -((k-1)/(k d)) [1 + d (k+1)/(k-1) + O(d^2)],
so row+column give -2(k+1)/k and -2(k-1)/k, i.e. D_k. Since for prime k nothing else contributes, (1.2) is PROVED for k=1 and k prime (given Thm B.1). For composite k the coefficients (sum over partial transposes) are COMPUTED, not proved: generic meromorphic source, k=1..14, agreement 1e-25 (test_generic_source.py), and e_0..e_5 sources for N=1 (k<=8), 2 (k<=6), 3 (k<=4), 4 (k<=3), all tuples (test_pointwise2.py). With no source (1.2) reproduces 1912.13365 (3.48)-(3.50), which that paper also states as verified to k=20 rather than proved.

Size of the cross term, SU(N) (cross_term.py): zero for N=2 (only p_2 enters, and (p d_p - q d_q)(p'q')=0) and for N=3 (parity); N=4,y=0.5: +0.027641 of C=-1.609124 at k=2, +0.032997 of C=-0.507905 at k=3. Dropping it is therefore an error from N=4, k=2 on.

## 2. Exact reduction for U(N)

Units sigma=1: P=p'/sigma, Q=q'/sigma, S=P+Q. phi_n = He_n/sqrt(n!), g = standard normal density, psi_n(z)=int g phi_n(a)/(z-a) da.

(i) D(a) Delta(a) = det[He_i(a_j)], i=1..N: because E_z prod(z-a_j)Delta(a) = E_z Delta(a,z), and E_z He_i(z)=delta_{i0}. So Dbar turns the filled levels {0..N-1} into {1..N} (hole at 0, particle at N). <D Dbar>=N!.

(ii) Put b(u)=(u+iP)(u+iQ)/(u+iS)=u-PQ/(u+iS) with u=xi+a_l. e_n[A_l] is the polynomial part in xi, so
D[A_l] = E_xi{ Q(xi) b(u) } + PQ Q(xi_0) E_xi 1/(xi-xi_0),  Q(xi)=prod_{j!=l}(xi+a_j), xi_0=-(a_l+iS).     (2.1)

(iii) *Second term.* Q(xi_0) cancels all denominators of H_l except x_j. With w=a_l+iS/2 and mu=w+-i(P-Q)/2,
sum_l ... = (-1)^N oint dw/(2 pi i) P(w+i(P-Q)/2)P(w-i(P-Q)/2)/P(w-iS/2) * E_xi 1/(xi+w+iS/2),
counterclockwise round Im w=S/2. Averaged against Dbar the ratio tends to 1 (times (-1)^N N!) as w->inf. The line above closes upward and gives 1/2; the line below is pushed below Im w=-S/2, giving 1/2 from the arc and minus the crossing of the xi pole. Total 1 - Jbar,
Jbar = E_v J(v), J(v) = (-1)^N <P(v-iP)P(v-iQ)/P(v-iS) Dbar>/N!.
By the Cauchy-Vandermonde determinant with (i),
J(v) = -iPQ/(P-Q) sum_{n>N} psi_n(v-iS)[phi_n(v-iP)-phi_n(v-iQ)].                       (2.2)
With psi_n(z)=i int_0^inf dt e^{-itz}(it)^n e^{-t^2/2}/sqrt(n!) and E_v e^{-itv}phi_n(v-iP) = e^{-t^2/2}(-i)^n(t+P)^n/sqrt(n!), Jbar is J_N of section 0. (The full sum over n>=1 is exactly 1, which fixes the remainder form.)

(iv) *First term.* As a w-contour it is P(w+-i(P-Q)/2)P(z)/P(w+-iS/2) times exactly the Cauchy-Vandermonde prefactor with the extra point z=-xi. Its matrix element is a 3x3 determinant with rows c(eps_1), c(eps_2), phi_0=1 and columns mu_1, mu_2, z; E_z of the last column is (psi_0(eps_1), psi_0(eps_2), 1), and subtracting it turns the determinant into det_{2x2}[K_{N+1}(eps_i,mu_j)], K_N(e,m)=1/(e-m)-sum_{n<N}psi_n(e)phi_n(m). That is the source-free integrand for N+1 colours with the same prefactor. The contour must exclude the pole w=z+iS/2, whose residue is the complex conjugate of Jbar, which is real. So the first term is h_{N+1} - Jbar, h_N=<sum_l H_l>_N.

Subtracting the disconnected h_N: bracket = h_{N+1}-h_N+1-2J_N, and applying D_k gives (A). PROVED, given (1.2). Check: U(1) gives 0 and N=2 agrees with brute force to quadrature accuracy.

h_N is a finite sum, or h_N = (S/PQ) int_R dw/(2 pi) [1-R_N(w)], R_N(w) = <prod_j ((w-a_j)^2+(P-Q)^2/4)/((w-a_j)^2+S^2/4)> in (0,1).   (2.3)

## 3. N -> infinity (proof)

*J_N -> 0.* All terms of the sum over n>N in J_N are positive and the full sum from n=1 converges: int e^{-St}(e^{Pt}-e^{Qt})dt=(P-Q)/(PQ). So J_N decreases to 0; the same holds for P,Q-derivatives by analyticity and local uniform bounds.

*h_{N+1}-h_N -> 0.* Write R_N=E Pi_N, Pi_N=prod(1-g_w(a_j)), 0<g_w=PQ/((w-a)^2+S^2/4)<=1, Pi_N=e^{-F_N}. Realise GUE_N as the corner minor of GUE_{N+1} (same variance), so eigenvalues interlace. Split at |w|=2 sqrt(N)+1 =: L.
 - Inside: the process is determinantal, so R_N=det(1-g_w K_N)<=exp(-int g_w rho_N). Near and inside the edge int g_w rho_N >= c N^{1/4} (KNOWN Hermite density asymptotics), so the integral of R_N, R_{N+1} is O(sqrt N e^{-cN^{1/4}}).
 - Outside: if w>lambda_max, interlacing and monotonicity give F_{N+1}>=F_N, and |Pi_N-Pi_{N+1}|<=|F_{N+1}-F_N|. E[F_{N+1}-F_N]=int f(w-a)phi_N(a)^2 g(a) da, f(u)=-log(1-PQ/(u^2+S^2/4))=O(u^{-2}). Integrating over w>L gives <= int phi_N^2 g(a) C/(1+L-a) da = O(N^{-1/4}) by the arcsine envelope of phi_N^2 g (KNOWN). Events lambda_max>w>L have probability e^{-cN^{1/4}} and are negligible by Cauchy-Schwarz.
 Same for w<-L. Hence the difference tends to 0. For p!=q the D_k derivative replaces f by its first-order variation in (P,-Q), again one-signed, monotone in |u|, O(u^{-4}), with |F'|<=C F, so the same estimate applies.

Therefore lim C^U = D_k[1] = -sum_{p<=q}2(p+q)/(pq(1+delta)) = -2 sigma_{-1}(k). PROVED given (1.2), i.e. fully for k=1 and prime k; for composite k given the two coefficients of (1.2) verified by computer to k=14.
I wrote this proof myself and nobody has refereed it. The weakest written step is the appeal to standard Hermite asymptotics, cited from memory as textbook facts, not re-derived.

*Rate.* The true order is N^{-1/2}: h_{N+1}-h_N is the N-derivative of the known sqrt(N) law (1912.13365 (3.55)). COMPUTED check of (C+2sigma_{-1})/(predicted correction):

| k | y | N | C^U | ratio |
|---|---|---|---|---|
| 1 | 1 | 40 | -2.1881407855216 | 0.99761 |
| 1 | 1 | 160 | -2.0942406059942 | 0.99941 |
| 1 | 1 | 320 | -2.0666577326208 | 0.99971 |
| 1 | 0.1 | 320 | -2.0915277216443 | 1.00071 |
| 2 | 0.3 | 160 | -3.1723641010951 | 1.00033 |
| 3 | 0.3 | 160 | -2.8493939676892 | 1.00118 |
| 4 | 0.2 | 160 | -3.7511364083045 | 1.00174 |

Convergence is not monotone (C overshoots the limit, then returns), and N=10 data would mislead. No uniformity in k or y is claimed; J_N is small only once sqrt(N) exceeds roughly the scale set by P,Q (and at small y the crossover moves to larger N).

## 4. SU(N)

Shift of the trace mode gives: SU(N) numerator = U(N) numerator with (xi,eta) correlated, Cov=-1/N. Expanding in Hermite functions, level r is removed instead of level 0:
C^SU = sum_r (-1/N)^r C^{(r)} / sum_r (-1/N)^r, and steps (i)-(iv) repeat with phi_0 -> phi_r:
C^{(r)} = D_k[h_{N+1}-h_N+1-2J_N^{(r)}],
J_N^{(r)} = E_v phi_r(v) (-iPQ/(P-Q)) sum_{n>N} psi_n(v-iS)[phi_n(v-iP)phi_r(v-iQ)-phi_n(v-iQ)phi_r(v-iP)].
C^{(N-1)}=C^{(N)}=0 (the operators tr a and 1). Consequences:
 - N=2: C^SU/C^U = 1/(1-1/2+1/4) = 4/3 for every k and y.
 - N>=3: the ratio depends on k and y.
 - Source-free <I_k> is the same for U(N) and SU(N) (KNOWN); the difference here comes only from D.
 - Limit: the Mehler bound with parameter 1/8 gives |phi_r(v)phi_r(v-iQ)|<=C 8^r e^{v^2/9+CQ^2}, and |psi_n(v-iS)phi_n(v-iP)|<=C n^{1/8}e^{-Q sqrt n}e^{v^2/4}, so |J^{(r)}|<=C 8^r eps_N with eps_N->0 and the r>=1 terms are O(8/N). Same limit as U(N). PROVED, same conditions as section 3.
 COMPUTED: k=1,y=0.3,N=48: U -2.1907229058490, SU -2.1907338070113; k=2: U -3.3122671941772, SU -3.3123099247205.

## 5. Tables

C_{k,N}(y), from (A). Every digit shown is stable; rows marked by the checks below agree with independent methods.

| k | N | y | U(N) | SU(N) |
|---|---|---|---|---|
| 1 | 2 | 0.1 | -0.2408925127169799 | -0.3211900169559731 |
| 1 | 2 | 0.5 | -0.5187990391265798 | -0.6917320521687730 |
| 1 | 2 | 1 | -0.6104607318470548 | -0.8139476424627398 |
| 1 | 2 | 2 | -0.6717952113640737 | -0.8957269484854316 |
| 1 | 2 | 5 | -0.7161815205102017 | -0.9549086940136023 |
| 1 | 3 | 0.1 | -0.5092044051444512 | -0.6028194722601940 |
| 1 | 3 | 0.5 | -1.015063107850425 | -1.224836220541330 |
| 1 | 3 | 1 | -1.164986283295387 | -1.414764094074082 |
| 1 | 3 | 2 | -1.260194641211007 | -1.537252303908351 |
| 1 | 3 | 5 | -1.326316652001990 | -1.623393899107912 |
| 1 | 4 | 0.1 | -0.7547893998676505 | -0.8233092235149769 |
| 1 | 4 | 0.5 | -1.398727304765455 | -1.539791968322285 |
| 1 | 4 | 1 | -1.571086437510870 | -1.734832257013316 |
| 1 | 4 | 2 | -1.675794634502156 | -1.854362379852619 |
| 1 | 4 | 5 | -1.746236625425423 | -1.935344194930880 |
| 2 | 2 | 0.1 | -0.3450247013935063 | -0.4600329351913417 |
| 2 | 2 | 0.5 | -0.4615594813737785 | -0.6154126418317047 |
| 2 | 2 | 1 | -0.4786401475440086 | -0.6381868633920115 |
| 2 | 2 | 2 | -0.4866554448524234 | -0.6488739264698978 |
| 2 | 2 | 5 | -0.4910959549208406 | -0.6547946065611209 |
| 2 | 3 | 0.1 | -0.7313575308387579 | -0.8652365985909859 |
| 2 | 3 | 0.5 | -0.9927566505142083 | -1.170416674287055 |
| 2 | 3 | 1 | -1.041624880394710 | -1.224646480881644 |
| 2 | 3 | 2 | -1.068489556401471 | -1.253633867672778 |
| 2 | 3 | 5 | -1.085558900081193 | -1.271660583025578 |
| 2 | 4 | 0.1 | -1.087389183106202 | -1.185700491597035 |
| 2 | 4 | 0.5 | -1.476723032473771 | -1.609123645671312 |
| 2 | 4 | 1 | -1.554976942867464 | -1.693096038443895 |
| 2 | 4 | 2 | -1.599279135705549 | -1.740346102015822 |
| 2 | 4 | 5 | -1.627968247404798 | -1.770814327894217 |
| 3 | 2 | 0.1 | -0.1129037346604674 | -0.1505383128806232 |
| 3 | 2 | 0.5 | -0.04422832697291994 | -0.05897110263055993 |
| 3 | 2 | 1 | -0.02473885951503582 | -0.03298514602004775 |
| 3 | 2 | 2 | -0.01313402447958669 | -0.01751203263944892 |
| 3 | 2 | 5 | -0.005453910950045883 | -0.007271881266727843 |
| 3 | 3 | 0.1 | -0.2871051021056443 | -0.3261368326913603 |
| 3 | 3 | 0.5 | -0.2212755332015969 | -0.2256849760651891 |
| 3 | 3 | 1 | -0.2013664458370163 | -0.1960731169623362 |
| 3 | 3 | 2 | -0.1894089194971710 | -0.1783484422352060 |
| 3 | 3 | 5 | -0.1814529172333440 | -0.1665799720800372 |
| 3 | 4 | 0.1 | -0.4916207368856644 | -0.5276432858448698 |
| 3 | 4 | 0.5 | -0.4852647034575374 | -0.5079052148678731 |
| 3 | 4 | 1 | -0.4798063285960760 | -0.4985477630202980 |
| 3 | 4 | 2 | -0.4763803322098987 | -0.4927935084828443 |
| 3 | 4 | 5 | -0.4740687482432482 | -0.4889387713310432 |
| 4 | 2 | 0.1 | -0.2025497954643983 | -0.2700663939525311 |
| 4 | 2 | 0.5 | -0.2052688002224462 | -0.2736917336299283 |
| 4 | 2 | 1 | -0.2055203272857928 | -0.2740271030477238 |
| 4 | 2 | 2 | -0.2057307844172611 | -0.2743077125563481 |
| 4 | 2 | 5 | -0.2059017685625222 | -0.2745356914166962 |
| 4 | 3 | 0.1 | -0.4639075927949335 | -0.5390467107940791 |
| 4 | 3 | 0.5 | -0.4773530645916494 | -0.5527790382659522 |
| 4 | 3 | 1 | -0.4765698640677525 | -0.5522250740324529 |
| 4 | 3 | 2 | -0.4757283954161051 | -0.5515940265248512 |
| 4 | 3 | 5 | -0.4750463306935952 | -0.5510827587617490 |
| 4 | 4 | 0.1 | -0.7407613621205686 | -0.8013230122843829 |
| 4 | 4 | 0.5 | -0.7843299140850523 | -0.8464782841636212 |
| 4 | 4 | 1 | -0.7871436229347911 | -0.8493418680786533 |
| 4 | 4 | 2 | -0.7879726683446174 | -0.8501830599042030 |
| 4 | 4 | 5 | -0.7882345715135543 | -0.8504488688505794 |

**Independent checks.**
 - Raw sum over all coloured tuples at generic eps + direct quadrature over eigenvalues, no use of (1.2) or (A): N=2, k=1..4, y=0.3 and 1, U and SU, agreement to 1e-12 or better (brute_int.py, d=1e-11, 40 digits); N=3, k=1..3 at y=1, k=4 at y=0.5, U and SU, and N=4, k=1,2,3, y=0.5, SU, agreement about 1e-9 (brute_np.py; limited by Richardson in d).
 - One-dimensional integral with an N x N determinant (kernel.py; uses (1.2) but not section 2's contour argument) against (A): 20 digits for eight (k,N,y) incl. k=6; SU(N) 18 digits for five.

**y -> infinity at fixed N (exact rationals, yinf.py).** Scaling a<<P,Q,
h_N = sum_{j=1}^N (-1)^{j+1} C(N,j) C(2j-2,j-1) (pq/(p+q)^2)^{j-1},  J_N = (p^{N+2}-q^{N+2})/((p-q)(p+q)^{N+1}).

| k | N=2 U | N=2 SU | N=3 U | N=3 SU | N=4 U | N=4 SU |
|---|---|---|---|---|---|---|
| 1 | -3/4 | -1 | -11/8 | -27/16 | -115/64 | -327/164 |
| 2 | -40/81 | -160/243 | -800/729 | -104/81 | -32440/19683 | -1446272/807003 |
| 3 | 0 | 0 | -45/256 | -81/512 | -1935/4096 | -5103/10496 |
| 4 | -5151/25000 | -1717/6250 | -118627/250000 | -1376703/2500000 | -39414803/50000000 | -544859139/640625000 |

More (N=5,6; k=6) in a-blind/yinf.txt. Numerical approach at y=20, 80 is O(1/y): k=1,N=2 SU -0.98824, -0.99703; k=1,N=3 SU -1.67091, -1.68332.
Closed form at k=1: C^U_{1,N}(inf) = -2[h_{N+1}-h_N+1-(N+2)/2^N], h_N=2 Gamma(N+1/2)/(sqrt(pi) Gamma(N)); tends to -2 as N->inf, so for k=1 the two limits agree.

## 6. What is proved and what is not

PROVED here (unrefereed): normal ordering; absence of q^{k+j}qbar^j terms; source substitution D[A_Y]; existence and form of the cross term for k=1 and prime k; the exact formula (A) and its SU(N) version given (1.2); the limit -2 sigma_{-1}(k) given (1.2) and standard Hermite asymptotics.
COMPUTED only: the coefficients of (1.2) for composite k (k<=14); all decimal tables; the coefficient of N^{-1/2}.
KNOWN inputs: 1912.13365 Thm B.1 (I read its proof but did not re-derive the combinatorial lemmas); its sqrt(N) law.
Not addressed: uniformity in k or y, growing k, summing over k, 1/N expansion beyond the first term, zero mode, the overall map from C_D to the integrated four-point function.

Remark made only after the derivation, not used: -2 sigma_{-1}(k) in both exp(2 pi i k tau) and its conjugate sums to 2 log|prod_n(1-q^n)|^2, the non-zero-mode part of log(y|eta(tau)|^4). This is what a weight-0 modular completion would contain, so a modular prediction of that form would be consistent with this result. I have not compared it with the paper's formula.

## 7. Scripts ([a-blind](a-blind))
nek.py (fixed points, (1.2)); test_pointwise.py, test_pointwise2.py, test_generic_source.py, test_sing.py; cross_term.py; brute_int.py, brute_np.py (raw); kernel.py; closed.py, closedSU.py (formula (A)); tables.py, check_tables.py; yinf.py, ybig.py; largeN2.py, largeSU.py; fastN.py (double precision scan, reliable to N about 80 only). Needs python-flint (pip install python-flint) besides mpmath, numpy, sympy. An early scan at y=5 with a too coarse trapezoid step gave wrong values (e.g. k=3,N=2 U -0.0192); the step rule was fixed and the table above was recomputed by two methods.
