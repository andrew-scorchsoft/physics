# Ramond sewing wall of the annulus with one dilaton: blind derivation

BLIND STATUS. Nothing in the repository was opened or run. Two limits on blindness: (i) the brief itself
named the value 1/8 and said the wall might be missing; (ii) the system prompt copied in the coordinator's review brief,
which names the topic but no answer. 1/8 is used nowhere, and nothing is fitted.
Sources: Agmon thesis ch. 2 and App. A (printed page numbers; PDF page = printed + 13), 2606.06596 (secs 4, 6, 7).
Labels: DERIVED (calculation here), NUMERICAL (script), UNRESOLVED.

## 1. PCO sections
* Annulus vertex: both PCOs on the closed puncture, every spin structure (p.115 end, (2.92)).
* C(OO), NS neck: (-1,-1)+(-1)+(-1) needs 2 PCOs on the disc, both on the closed puncture (p.112); none in the
  propagator. Same section as the vertex: no jump at q2=1.
* C(OO), R neck: (-1,-1)+(-1/2)+(-1/2)=-3, disc needs -2: ONE PCO, on the NSNS puncture (p.150). The propagator adds one X_0,
  (2.173) p.149. So the annulus section is {one at the closed puncture, X_0 on the neck}: one PCO jumps from the
  (reflected) closed puncture to X_0. Vertical integration (VI) is required along all of q2=1, R neck only.
* Axion: jump exists (X at puncture -> X_0), VI vanishes: (xi-xi_0)V^(-1/2,-1/2) has phi-charge -1 and no eta.
Is it in the thesis? No.
* p.115: the R version is dismissed as "replace the vertex ... and carry out the same sewing procedure".
* p.116: "The PCO placement is identical for the vertex and propagator region corresponding to the C(OO) diagrams".
  True for NS, false for R by the thesis's own (2.173).
* Fig. 2.5 caption and (2.42),(2.94)-(2.98): VI only on u=1/lt, pi-1/lt (lt = lambda-tilde).
* p.122: VI for the C-O-O disc vertex vanishes for kappa^1; that is the beta=1/(2 lt) wall, NS, not q2=1.
* (2.178)-(2.180): VI in the disc dtau-lambda-theta amplitude. A different moduli space; it fixes dV, which is lt-independent.
  The R wall has an lt term, so it is not hidden there.
* Zero? no (sec. 3). Avoidable by using the R section {closed, X_0} in the vertex? Then the R integrand stops cancelling NS
  (Jacobi); the total is the same.
Side remark: (2.91) and the text on p.114 have the t-ranges of C(OO) and CO-(O) interchanged.

## 2. Interface (DERIVED; scripts/sew.py)
(2.86),(2.90): sewing matrix gives v^{1/2}+v^{-1/2}=[2 A^2 b+2 q C D]/(A(1+b^2) sqrt q), A=alpha lt, C=b+lt f, D=1-lt f b. At large alpha
    u = 2 arccot(beta),  T = 2 pi t = 2 ln(alpha lt sin u),  dT = 2 cot u du   (f drops out at O(1/alpha^2)).
Ends beta=1/(2lt), 2lt: T=ln alpha^2, tan(u0/2)=1/(2lt). The wall is curved (T rises by 2 ln lt), not the flat line of Fig. 2.5.

## 3. Form on the wall (DERIVED by BRST, checked NUMERICALLY with graded torus correlators; scripts/torus_stokes.py)
F_t=<B_t(xi~(-u)-xi_0)W>, F_u=<B_u(xi~-xi_0)W>, W=picture-(0,-1) operator. Identity
    Om_A-Om_B = d_u F_t - d_T F_u
verified for nu=2,3,4 at 2 pi t=4.2 for both representatives (1e-5 relative), including sign; spin sum of Om_A = 0 for both.
Boundary orientation then gives wall = + int_{u0}^{pi-u0} (F_t dT + F_u du), the same rule as (2.94).
Long neck, nu=2, units of (2.66):
| dilaton | F_t | F_u | wall | expansion |
|---|---|---|---|---|
| transverse (A.28), e.eta=8/sqrt8 | 4 cot u | 0 | 8 int cot^2 u | 16 lt - 8 pi + 12/lt |
| (A.27), colliding PCOs averaged in the flat strip coordinate | 5 cot u | 4 | int(10cot^2+4) | 20 lt - 6 pi + 7/lt |
| (A.27), averaged in the rotation-symmetric UHP coordinate (z-i)/(z+i) | 6 cot u | 4 | int(12cot^2+4) | 24 lt - 8 pi + 10/lt |
(Ends at exactly u0=1/lt instead change only the 1/lt terms, e.g. 12 -> 32/3.)
For (A.28) the B_u part vanishes by bc zero-mode counting. For (A.27) it does NOT: X acting on c eta gives b-c terms. X(z) c eta(0) also has a
1/z pole, so the (A.27) wall depends on how the colliding PCO is averaged; (A.28) has no such pole.
The Stokes identity was run numerically for (A.28) and for (A.27) with the flat average. For the UHP average the extra term from the moving
averaging coordinate has no b ghost on the wall and was dropped by that count, not by a separate numerical test.
Direct integration at finite alpha: (alpha,lt)=(200,10): 136.0882 vs 136.0673; (500,20): 295.4742 vs 295.4673.
Only the (A.28) number may be combined with (2.66): A_{dtau kappa}=2i in (2.77) uses e.eta=2 sqrt2, i.e. (A.28).
UNITS: X in (2.66) units enters a1 as X/(128 pi) (2.67). (A.28) wall = lt/(8 pi) - 1/16 in a1.

## 4. Sign and normalisation relative to kappa^1 (DERIVED; scripts/disc_sign.py)
p_o-independence (2.111) does not fix the annulus sign relative to C(OO), because the annulus normalisation factors out of it. So
compute graded disc correlators with (A.9),(A.11),(A.12),(1.42):
* kinetic forms: K_kappa=+2 (Q V_kappa=-2 c eta), K_phi=-L0. P_kappa=1/2 (thesis) => P_phi=-1/L0.
* a_kk = 2(1-b^2)^2/(b^2(1+b^2)): reproduces (2.114) with its sign.
* a_phiphi = -(1+b^2)/(2b^2) per mu.
Then (1/2)a_phiphi P_phi gives density +pi/sin^2 u per phi^mu in dt du; the annulus normalised as in (2.94) gives NS massless density
+8 pi/sin^2 u = (10-2) pi/sin^2 u. Exact match in sign and size. So the annulus prefactor is +1 relative to the kappa loop, and
    kappa^1 loop = + int cot^2 u = 2 lt - pi + 3/(2lt) ;  Ramond wall (A.28) = + 8 int cot^2 u.  SAME sign, ratio +8.

## 5. Is the isolated wall universal? No.
Replace w_i^COO by r(beta) w_i (allowed: r->1 at the ends), h=2 ln r: T->T+h and wall -> wall + 4 int cot u h' du = +4 int h/sin^2 u.
E.g. h=eps sin^2 u shifts the finite part by 4 pi eps (NUMERICAL: eps=0.1, lt=10: 1.0973, predicted 1.0973 at that lt).
kappa loop (weight zero) is unchanged. Cancellations:
* R sector (exhibited): Om_B=0 on the massless R neck, so Om_A^R=dF and [R vertex region]+[R wall] has no dependence on T(u).
  Region: -4 int h/sin^2 u.
* NS: Jacobi makes the NS region change by +4 int h/sin^2 u. That leaves it to be absorbed by the NS zero-mode Jacobians
  (phi^mu: 10 shares, ghosts: -2), since the transformation generated by rescaling the COO vertex has trace int h a_phiphi.
  Argued from BV structure and matched for the lt-dependence below; NOT computed for general h (UNRESOLVED).

lt budget, a check and not an input. Massless vertex-region curvature: phi +10 int cot^2=20lt-10pi; ghosts -2 int cot^2=-4lt+2pi; R: -16lt+8pi.
* ghosts: -4 lt + kappa 2 lt + Y 2 lt = 0. OK
* R: -16 lt + wall 16 lt + 16dV (no lt) = 0. OK
* phi: +20 lt needs 10dU to contain -20 lt; the thesis has -10 lt. MISMATCH.
Source: (2.56) multiplies dU by a "symmetry factor of 2". From (2.19) the functional derivative of dU dtau d_nu dtau is
dU(ip+ik), with no 2. Removing it gives 10dU=-10pi-20lt and the phi sector closes. (2.58) keeps dU''=4pi, which is the value WITHOUT a 2, so the
thesis is inconsistent between the two terms.
So adding only the wall to (2.66) gives 8 pi + 10 lt: still regulator-dependent, hence not a physical number.

## 6. What else can enter; does the wall decide a1?
No. Same-order items:
1. dU factor 2 above (changes -6 lt to -16 lt and the constant by -5 pi). (2.55) and (2.172) also disagree on the constant
   (pi vs pi/2); (2.58) follows (2.172).
2. theta Jacobian: with h=1+dV dtau, det h^{-1}=1-16 dV, not + as in (2.31). Also (2.60)-(2.63): the bracket is (1/2)A_2, not A_2
   ((2.181) has 4I, while A_2=8I+...), and A_dtau=-2/pi, implied by the phi sector and by (2.67), then requires N_theta A=+i, not -i.
   With both signs changed 16 pi survives; with one it becomes -16 pi. Needs an independent recomputation.
3. Finite parts of Y (gauge volume) and dU were not recomputed here.
4. kappa^1 exchange through VI at 2 pi t=ln alpha^2 (X(p_o)->X_0): zero by ghost counting, (xi-xi')V_kappa has no b.
5. RR zero modes: the 16 L0=0 R states must be dropped from the R propagator but do contribute to the wall, which is part of the vertex.
6. With (A.27) every NS item must be recomputed; the R walls differ between representatives by non-zero finite terms.
Arithmetic only: items 1 and the wall with the thesis's other constants give 11pi-16lt+16lt-8pi=3pi, lt-independent, i.e. a1=1/32. This is NOT
offered as the value of a1, because items 2 and 3 are unverified. It does not equal the value quoted in the brief, so the wall plus the factor-2 fix is not by itself
a resolution.
Minor: the "2 lt" in (2.97) should be -lt/2 (exact correlator at small u). Harmless, it multiplies the Jacobi identity.

Literature: 2606.06596 discusses only NS open strings in the necks (text search for Ramond/R-sector), puts X X~ on the closed puncture in both (c) and (d), and states no VI on that
interface; it has no Ramond neck, so neither supports nor contradicts the R wall. It does not correct the thesis explicitly.
Scripts: scripts/sew.py, disc_sign.py, torus_stokes.py; output in scripts/output.txt (about 15 s).
No specialist has checked this.
