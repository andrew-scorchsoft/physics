# Referee report: "(F2) does not imply (F3)" (arXiv:2607.05840)

**Verdict: holds, with small fixes.** I could not break it. No earlier explicit statement found, but both halves of a
counterexample were in print by 2014, and the source's author has since written a paper that does not use (F3). Low importance.
Checked by: one AI referee (proof read and repaired, own code). No specialist has checked it.

## 1. What the source says (v1, only version; Definition 2.6; read from the TeX)

- C finite causal set, (M,g) globally hyperbolic, dimension d, **curvature allowed**. lambda = sup_T min(inj(M,h_T), |Rm|^-1/2).
  Parameters rho>0, K_d>0 ("tolerance constant"), dimensional c_* in (0,1). V_M = volume of M. Write L = log(rho V_M).
- (F1) f(x) in J^-(f(y)) iff x <= y, exactly.
- (F2) **every** causal diamond D=J+(p) cap J-(q) with tau(p,q) in [tau_min, c_* lambda],
  tau_min = c_*^-1 rho^(-1/d) L^(2/d), at h-distance >= c_* lambda from the boundary, has
  | |f(C) cap D| - rho Vol D | <= delta_D rho Vol D, delta_D = K_d sqrt(L/(rho Vol D)).
  That is an absolute error K_d sqrt(L rho Vol D). p, q need not be elements; any boost is allowed.
- (F3) for every x<=y in C "whose images lie in a common mesoscopic diamond of proper-time height in the admissible range",
  | l_C(x,y)/(m_d rho)^(1/d) - tau | <= C_d ( tau^2/lambda^2 + L^(3/2)/(rho V_M)^(1/(2d)) ) tau.
- The points need **not** be a sprinkling: the definition is deterministic. Theorem 5.1 says sprinklings satisfy it with
  probability >= 1-(rho V_M)^(-K') "for every sufficiently large dimensional constant K_d".
- Footnote to (F3): "We have been unable to construct a configuration satisfying (F1)-(F2) that violates (F3), which suggests
  that the strong volume control of (F2) may already constrain the longest-chain distances ... Whether (F2) implies (F3) is
  left to future work." So the quoted question is real, and the claim answers the question asked.
- (F3) is used for the scale and for localising anchors (Cor. 2.9 on distances, Lemma 4.10, Prop. 4.16, Thm 4.18).

### Two problems in the source that affect the wording
(F3) **as printed is not met by sprinklings either**, so "F2 does not imply F3" would be true for an uninteresting reason:
1. The height restriction is on the enclosing diamond, not on the pair. Two related points with tau << rho^(-1/d) have l >= 1,
   so the left side is about (m_d rho)^(-1/d), while the right side tends to 0 with tau. Such pairs occur with probability -> 1.
2. Even if the pair's own tau must be in range, the error uses V_M, whereas Prop. 5.3 proves it with V, the diamond's volume.
   In d=2, at tau_min the diamond holds n ~ L^2/(2c_*^2) points. The known mean shift of the longest increasing
   subsequence is a relative -0.89 n^(-1/3), a power of 1/L, far above the allowed rho^(-1/4) L^(3/2) once rho is large.
So state the result against the evident intent, **(F3')**: pairs with tau in [tau_min, c_* lambda], error with V = Vol D.
The counterexamples below violate (F3'), and any version that says l = (m_d rho)^(1/d) tau (1+o(1)).
"m_d" is called the Myrheim-Meyer constant but is used as the longest-chain constant (m_2 = 2). The first
counterexample does not depend on its value.

## 2. The argument, checked

**Diamond count: correct, more generally than claimed.** If a<b are on a future timelike curve inside D(p,q), then
p<=a<=b<=q, so by the reverse triangle inequality tau(p,q) >= tau(a,b) >= proper time along the curve from a to b. A diamond of
height tau holds at most v tau+1 of the added points. True in any spacetime, for any timelike curve, at any boost.

**Thin, nearly null diamonds: no problem in flat space.** Volume there is kappa_d tau^d whatever the boost, so the budget
K sqrt(L rho kappa_d tau^d) depends on tau alone, and so does the bound v tau+1. In curved space a highly boosted
diamond with small tau can be long, and its volume need not be close to kappa_d tau^d. The proof below therefore uses flat space.
One counterexample is enough. A claim for "every spacetime" would need an extra volume lower bound.

**Smallest diamond and powers of the log: correct.** Budget/tau scales as tau^(d/2-1): constant for d=2, increasing for d>=3, so
tau_min is the worst case for every d>=2. Put tau_min in: v <~ rho^(1/d) L^(3/2-2/d).
| d | excess over rho^(1/d) |
|---|---|
| 2 | L^(1/2) |
| 3 | L^(5/6) |
| 4 | L |

**Slack: exists.** Below, for K >= K_0(d) the sprinkling meets (F2) with K/2, with probability -> 1, not merely positive.

### Theorem A (d>=2) and proof
Let M be a bounded flat slab or convex region in d-dimensional Minkowski space (or a short flat torus slab), c_* fixed. There is
K_0(d) such that for each K>=K_0 and rho large there is a finite C in M satisfying (F1), (F2) with constant K, and containing
pairs with l_C >= c(d,K,c_*) L^(3/2-2/d) rho^(1/d) tau, for all tau in [tau_min, c_* lambda] available on the line.
Hence no constant C_d makes (F3') true for all rho.

*Step 1, sprinkling.* Take a net of tip pairs with spacing eta=rho^(-A), size polynomial in rho. Moving both tips by O(eta) in
time sandwiches any D between two net diamonds. tau^2 changes by O(eta diam M), so rho Vol changes by at most 1 for A=A(d) large
(this covers every boost). Chernoff at deviation (K/4) sqrt(L rho Vol) gives failure rho^(-cK^2) per net diamond; relative
deviation at tau_min is O(L^(-1/2)) < 1. Union bound: (F2) holds with K/2 for all D, probability -> 1, once K >= K_0(d).
(The source's net argument uses |dVol| <= C tau^(d-1) uniformly, which fails for large boosts. The finer net repairs this.)

*Step 2, line.* v = (K/4) sqrt(kappa_d) c_*^(1-d/2) rho^(1/d) L^(3/2-2/d). For tau = s tau_min, s>=1:
v tau = s (K/4) sqrt(kappa_d) c_*^(-d/2) L^(3/2) <= half of (K/2) sqrt(L rho kappa_d tau^d) = s^(d/2) (K/2) sqrt(kappa_d) c_*^(-d/2) L^(3/2),
and the "+1" fits in the other half for large L. Added points only raise counts, so the lower bound in (F2) is untouched.

*Step 3.* C is the union with the induced order, so (F1) holds. For two line points at distance tau, l_C >= v tau - 1.
Taking tau -> 0 slowly (e.g. rho^(-1/(2d))) makes tau^2/lambda^2 vanish, so curvature terms cannot absorb it. QED

### Theorem B (d=2): simpler, explicit, for **every** K>0 (found while refereeing)
Take the golden-ratio "Lorentzian lattice" {(a+b phi, a+b phi')} in null coordinates (u,v), scaled to density rho. No added points.
- (F2): multiplying by units (phi^2k, phi^-2k) preserves the lattice, so any null rectangle can be made roughly square. Counting
  along rows is then a rotation by phi, whose discrepancy is O(log) (bounded partial quotients). So |N - rho V| = O(1+log rho V)
  = O(L) for every rectangle at every boost. The budget is at least of order L^(3/2). (F2) holds for any K>0 once rho is large.
- Chains: a nonzero lattice step to the future has u v = |norm| >= 1 (unscaled, density 1/sqrt5). sqrt(uv) is superadditive, so
  l <= sqrt(UV) = (5^(1/4)/2) (2rho)^(1/2) tau = 0.7477 (2 rho)^(1/2) tau. Chains are at least 25% too short at every scale. (F3') fails.
This also covers small K, which Theorem A does not. It removes the "random, with slack" step in d=2.
Theorem B has not been checked by anyone else.

### What (F2) does give (flat, interior pairs)
(F1)+(F2) imply c L^(-2/d) <= l/(rho^(1/d) tau) <= C L^(2-2/d).
Lower: string diamonds of height tau_min along the geodesic; each holds a point. Upper: cut a chain greedily into pieces of proper
time < tau_min; there are at most tau/tau_min+1 pieces, each inside a tau_min diamond holding O(L^2) points.
So the source's hunch is right up to powers of log rho. The failure is logarithmic. The claim should say this.
Also unchecked by anyone else.

### What it does not show
It does not contradict Theorem 4.18 or 5.1's intended meaning, and does not give one causal set with two different geometries.
It says nothing against the Hauptvermutung from (F1)+(F2). At one fixed rho, C_d could be enlarged to hide the effect;
the statement is about constants uniform in rho.

## 3. Numerics (d=2, own C code [Q0062-chains.c](Q0062-chains.c), plus a separate O(n^2) Python check)
K_needed = largest |N-rho V|/sqrt(L rho V) over ~80,000 diamonds (24,000 at rho=1e7): generic, tau_min centred on the line,
near-null on the line, boosted off the line; plus hill climbing over all four edges. c_*=0.5, V_M=1. No boundary clearance
imposed (stricter). Sampling only gives lower bounds on the true supremum. Chain ratio is l/(sqrt(2rho) tau) for line pairs at tau=0.5.
| rho | set | K_needed | chain ratio |
|---|---|---|---|
| 1e4 | sprinkling | 1.2 | 0.96 |
| 1e4 | + line, v = sqrt(L) sqrt(2rho) | 2.9 | 3.13 |
| 1e4 | golden lattice | 0.08 | 0.750 |
| 1e5 | sprinkling | 1.3 | 1.00 |
| 1e5 | + line | 2.9 | 3.50 |
| 1e5 | golden lattice | 0.06 | 0.747 |
| 1e6 | sprinkling | 1.3 | 0.97 |
| 1e6 | + line | 2.6 | 3.78 |
| 1e6 | golden lattice | 0.05 | 0.748 |
| 1e7 | + line (v = 4.0 sqrt(2rho)) | 2.7 | 4.07 |
K_needed stays flat while the chain ratio grows like sqrt(L), as claimed.
Near-null diamonds on the line are the *least* demanding (1.1-1.4). The Python check at n=4000 gave golden 0.743, sprinkling 0.964, with line 2.99.
The budget v tau+1 against the slack was also evaluated for d=2,3,4: at most 50.4% used, for L=20 to 1000.

## 4. Was it already known?
**We found no earlier explicit answer** (26 Dec 2026). But:
- **Saravani & Aslanbeigi, arXiv:1403.6429** (opened): 1+1 Lorentzian lattices "provide a much better number-volume
  correspondence than Poisson sprinkling for large volumes". That is the (F2) half of Theorem B. They do not compute chains.
- **Basu, Sidoravicius & Sly, arXiv:1408.3464** (opened), Theorem 1: a rate-1 planar Poisson process plus a Poisson process of
  **any** rate lambda>0 on the diagonal has lim E L_n/n > 2. This is the same construction in d=2 (a sprinkling with extra points on
  a timelike geodesic), and is the (F3)-failure half. A line of rate eps sqrt(rho) uses a vanishing share of the (F2) budget. So
  the d=2 result follows from a published theorem plus the easy diamond count. Must be credited.
- **Madsen, arXiv:2610.36695** (27 Oct 2026, opened; cites the July paper): reconstructs the full Riemann tensor from order and
  counts under counting conditions (V1),(V2) only. No (F3). It says of chains that "one must establish a uniform two-sided estimate",
  and calls the longest-chain estimator "conditional on its own uniform two-sided accuracy estimate". It does not settle F2 => F3.
- Others opened, no answer: Mueller 2503.01719v4; Bolognesi & Lamb 1407.1649 (longest/shortest paths on irrational grids; cites
  the Lorentzian lattices; no comparison of chain constants); Eichhorn et al. 2605.27514 (measures heights in quasicrystal causal
  sets that keep number-volume; does not draw this conclusion); Mygdalas thesis 2610.09855 (number-volume in 3+1 quasicrystals,
  no chains); Boyle & Mygdalas 2601.07769; Xu 2607.26672 (cites the July paper, no use of it here).
- INSPIRE: the 2 papers citing 2607.05840 and 24 citing 1403.6429 (titles read, closest opened). arXiv title/abstract queries. Web.
- GitHub code search for "2607.05840" and related phrases. Opened: OpenRSI physics-commons PC-3956, trigunino/janus-formal,
  andrewimpellitteri/eternalism (records the footnote as open), lpaiu-cs/causal-spacetime. None answers it. Other hits
  (padln.github.io, elazarg/physical-memory, cdcavell/RCDS, Findeton/isp, listing repos) were **not** opened.
- Brightwell-Gregory 1991 and Bollobas-Brightwell 1992 were not opened.

## 5. How much it matters
Little. It answers a footnote in one preprint, using a standard idea (a clock or defect line is invisible to volume counts but
not to chains). It matters to that author, and to anyone defining "faithful embedding": number-volume at Poisson accuracy does
not by itself make longest chains a clock. The author's October paper already avoids the need by getting proper time from counts,
and counts stay right in both counterexamples. It would not change what most causal-set workers do. It is not a breakthrough or
progress towards unification. A short note or message to the author is the right size.

## 6. Rewording needed
1. State the target as (F3'), and say (F3) as printed fails for sprinklings too.
2. "In flat space", asymptotic in rho, constants uniform in rho, K_d at least the size sprinklings need.
3. "Beats by a power of log rho", and add that (F1)+(F2) still fix chains up to powers of log rho.
4. "With slack": say probability -> 1 for K_d >= K_0(d), and fix the net argument for boosts.
5. Credit 1408.3464 and 1403.6429; mention 2610.36695. Say "we found no earlier statement".
6. Do not suggest that the July paper's theorem or the Hauptvermutung fails.
