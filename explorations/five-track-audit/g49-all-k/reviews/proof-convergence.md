<!-- Working report from one AI agent, kept as written apart from its model name. Script paths refer to the agent’s own workspace; the copies are in phase/, ward/, local/, geometry/ and literal/. -->
# Challenge of agentK/report.md B0, B1a-c, B2, B3 (agent W)
VERDICT: correct modulo small fillable wording gaps. I could not break it. Convergence, zero flux and FI independence hold for all k given H1.
Reading: line by line by me. Numerics below are tests, not proofs. Not read critically: Theorem A, B4-B6.

| step | mark | notes |
|---|---|---|
| (1) B0 | VALID | J|_S=0 needs only the complex equation. After I=0 the traced real equation gives -|J|^2=0 directly; no adjoint argument needed. |
| (2) slice, Jacobian | VALID | orbit derivative x_AB g + O(tau R); absolute integrand so finite multiplicity is enough. |
| (2) T_x injective | VALID | chi_x != 0: Y=lambda x, x.Y=0 -> 0. chi_x=0: chi_Y=0 and quaternion a_x conj(a_Y) has zero real and imaginary part. |
| (2) errors | VALID | S: chi_x S <= tau|w|^2, inner X_A S <= tau|w|^2, S w <= delta|w|^2, |Y|^2 <= delta R|Y'| + delta^2|w|^2, far w_B w_B^* and w_A w_far^* <= delta R|w_far|. S perpendicular to x so slice kept. |
| (3) |w|^4 induction | VALID, not circular | lemma at k uses c_{k'} with k'<k only, since (1,0) excluded and far blocks need no w bound. |
| (4) tree | VALID | near child keeps chi trace, drops a centre; far child drops both. Child scale <= const(tau+delta) x parent. Finite depth and finitely many shapes => uniform constants. |
| (5) entry bound | VALID | zero/zero is EXACTLY 0 for any Y: Tr T[X,T']=Tr X[T',T]=0. trace t at v vs off at u above: P/s_u <= s_u^{1/2}s_v^{-3/2} iff s_v<=s_u. far lambda (node u below) vs mu(v): same. off(u)/off(v): third index pair separated at the higher node. |
| (6) counts | VALID | exponents: (0,1) -6, (2,0) -8, (1,1) -14, (0,2) -20, 10-dim q=2 -14: identical to my k=2 list. All <= -6, only finitely many nodes. |
| (7) flux | VALID after rewording | Q psi terms are total Berezin derivatives of the top form: zero pointwise, so |phi| never appears. Current = two deleted rows: <= s^{+3}, exponent <= -3, so it is L^1; cutoff error O(1/L). |
| B3 | VALID | trace Gaussian variance 8kC; |TrW| <= const sqrt(S) gives the exponential moment. |

Wording gaps (all minor)
G1 B1c: say explicitly that lambda-traces of NEAR clusters are weight-1 leaf (or pass down), only theta-relative and FAR lambda traces have weight s^{-3/2}. Otherwise the count 8(p+q-1)+8q looks unmotivated.
G2 B1a: state the order of constants c_{k'} (k'<k) -> tau -> delta -> eta, and that c, tau come from a finite ratio list including |chi_i| (distance to the D3).
G3 B2: delete "times at most |phi| on an off-row"; use L^1 current plus smooth cutoff.
G4 B1c end: "No sign of any coupling was used" is true for fermions only. The relative sign of W and [a,a] is essential: with the wrong sign inf V0/|w|^4 = 0 for k=2,3,4.
G5 B2 relies on H1 for all k. I verified it exactly at k=2,3,4 (below); for all k it is the standard 6D (1,0) reduction.

Tests (cwd agentW, OMP_NUM_THREADS=1)
- treeK.py K seed N: random trees with scales up to ~1e5, all (p,q) and nestings, Higgs/Coulomb mixtures. My pencil equals newmc at k=2 to 5e-16 (ctl.py).
  max |M_ab|/(w_a w_b): k=2 12.0 (400), k=3 12.7 (400), k=4 11.5 (100), no growth with scale. log(|Pf|/prod w) max by scale bin flat (k=3: 160,163,170,142); 2-deleted minors same.
  First run showed ratios up to 1e19: roundoff of exact zeros times s^3, removed by dropping |M|<1e-13 max.
- lemmaK.py: inf V0/|w|^4 = 0.0625, 0.03125, 0.020833, 0.015625 for k=1..4, i.e. 1/(16k) (C=1).
- lemmaK.py one: (1) with exact linearised off-block: min V0/(sum) = 1 - O(e) for splits 1+1, 2+1, 1+2, near and far (0.94-0.95 at e=0.003).
  A run without a bound on the rescaled variables gave ratio 0; that leaves the lemma's hypothesis (small inner fields) and is not a counterexample.
- k3/susy_full.py, k3/trace_check.py (KK=3,4): exactly 8 constant supercharges mod p, same potential 16,-8,32,4,-4,1; Tr lambda -> Tr W.
Limits: trees tested split fully to 1x1 blocks; no exhaustive optimisation for violations; minimisations are local with restarts.
