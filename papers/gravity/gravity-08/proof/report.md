# Exact compactness constant for stable stars at a sound-speed cap (starsharp). Running log: log.md

> **Corrections, 26 December 2026.** This is the AI's own report, kept as written. Two things in it are out of date. The range printed for C*(1/3) is wrong: the right one is 0.270733651283 < C* < 0.270733651333 (run `quick.sh`). The proof isn't affected, because the range the tiles used contains the true value. The lower values in the table were first checked just above each cap. `low.py` now checks them just below it. The [paper](../how-compact-can-a-star-be-if-sound-is-slow.pdf) has the final wording.

Labels: PROVED means computer-assisted, conditional on the interval codes here; not yet refereed.

## Hypotheses
Static ball in GR (G=c=1), perfect fluid, barotropic p(eps), eps>0, 0<=dp/deps<=s where smooth, density drops allowed, finite radius, finite central values.
Radial perturbations follow the same p(eps) (rapid conversion at density drops). "Strictly stable": lowest omega^2>0. "Marginal": lowest omega^2=0.
eps(p) is monotone, so sigma=k-k0 below is a non-negative measure in x; a drop moves the state along d=(0,0,-wg,X(g-X)) (the k->infinity limit).

## Theorem A (s=1/3). PROVED
C*(1/3) in [0.270733651312, 0.270733651363] is the compactness of the linear star p=(eps-eps0)/3 at its first mass maximum.
Every strictly stable star with cap 1/3 has M/R < C*(1/3). Every marginal one has M/R <= C*(1/3), with equality only for that linear star.

Set-up as in ../starproof/report.md (state v,y,z,X; J=Xz/(g-X); M=J/(J+.6)). Barrier: C=c(M) with vertices (0,C*),(.5,.2595),(1.6,.2269), then a
polynomial in J for J<0. Good={node or X_T<0} u {C_T<=c}. The apex is exactly C*, carried as an interval.
1. Tiles (sharp2.cpp, jobs6, out6, cover.py: 53 tiles, all CERTIFIED, all covered; padded bisection). Going inward with k=k0 from every boundary point,
   P>0 holds until the trajectory leaves the reachable set, or enters a small box W: z in [.0120,.0139], y/z in [.262,.264], v/z in [.329,.3465], X in [.98,1.006].
   Box hits used only y/z in [.2628,.2631], v/z in [.3297,.3380], X in [.9805,1.0060].
2. Lemma C (centre lemma; lemma.cpp verifies the constants with intervals). For v<=.03 let L(y,z) be the linear star state with the same y,z. A reachable state has
   D=v-v_L>=0 and Y=X_L-X>=K D(1-D^2/D0^2), K=1/2, D0=.0099. D=0 only if the interior is exactly linear.
   Proof: D'=-D(1-eta)+sigma w g dv_L/dz, so D>=0. For T=Y-K D(1-D^2/D0^2): at T=0, T'>= D*(positive)+sigma*(positive). Both start at o(r^2),O(1) with decay rates 1 and 3,
   so initial data drop out. Re-entry from a dense core: at v=.03 with v'<=0 one has z<=v, hence D>2D0 roughly and T>0 there.
3. Signs on W (central.cpp W mode, VERIFIED). With Psi_k=C+k M and k=.02246..02248 (the barrier slope) and k^=.031: dPsi/dv<0, dPsi/dX>0 for both;
   along linear stars at fixed z, dPsi_k/dy>0 and dPsi_k^/dy<0. W contains L(y,z) for all its points.
4. Conclusion. Let a reachable S1 in W have terminal data on the boundary (so X_T>=0, M>=0, Psi_k>=C*). By 2 and 3, Psi(S1)<=Psi(L), strict unless S1=L.
   If L lies below the extremal star in y: Psi_k(L)<=C*. If above: Psi_k(S1)<=Psi_k^(S1)<=Psi_k^(L)<C*. So S1=L=extremal star. All other data stay in Good.
   (The extremal star has y/z in [.2628,.2641] on z in [.0120,.0139]: 0<= y_c/z_c - y/z <= .0013 by one line from u'=wg(3u-1)/z.)
5. Start: as r->0, D=o(r^2) and Y=O(1), so the completion tends to the linear star with the same p_c/eps_c (also if k is unbounded at the centre). Linear stars lie in Good:
   c(0-)>0 while C->0 as h->0, the family is continuous and by 4 can touch the boundary only at the extremal star; just past it X_T<0 or Psi_k<C* by 3.
6. First mass maximum: X_T>0 for y/z(z=1e-9) from .002 to .2638 (scan VERIFIED), dX_T/du<0 on [.2637,.26408], sign change inside [.2640713057,.2640713058]; below .002 by hand (X>=s is a barrier).
7. Marginal stars: X_T=J_T=0 is reached at the surface. J_T'=-sigma P with P=O(t), P>=-c t|J_T| near J_T=0 for C>=C*-delta, and int sigma t dx is finite (y/w bounded), so J_T<0 cannot
   reach 0. Hence C_T<=c(M_T) up to the surface. If C=C*, Psi_k is non-increasing near the end (strict tile margins persist nearby), so it equals C* there, and 4 gives the extremal star.
Weakest step: 7 (hand argument, compactness of the margins), then trust in the interval codes.
Note: two different linear stars never meet at the same (y,z), so L is well defined; its slopes are bounded by the invariant region checked in lemma.cpp.

## Lemma C test: 413 random interior states (lemtest.py), smallest D/z and T are 0 to rounding (-4e-8, -8e-8). NUMERICAL check, passed.

## Theorem A' (s=1), cross-check of Maeda (Zenodo 10.5281/zenodo.25156723 v5.0), independent method. PROVED in the same sense
Same argument, barrier (0,C*),(1,.32784),(2.25,.3095), J0=1, W: y/z in [.664,.669], v/z in [.328,.3466], X in [2.93,3.02], k^=.031: tiles jobs5/out5 52/52 CERTIFIED and covered, W check VERIFIED,
Lemma C with K=1, D0=.0075. C*(1) in [.354042488940, .354042490281], which contains Maeda's .35404248958851.

## Theorem B (all s in [1/3,1]). PROVED (same sense)
Let S(s)=sup M/R over strictly stable stars with cap s. A star with cap s also has every larger cap, so S is non-decreasing. Certified pairs (gen.py, sharp3.cpp, outg*, cover.py; lower values: a
validated linear star with X_T>0, low.txt):
| s | sup C >= | C < |
|---|---|---|
| 0.33333 | 0.2707337 | 0.2707337 |
| 0.35 | 0.2752198 | 0.2754200 |
| 0.37 | 0.2802531 | 0.2804530 |
| 0.4 | 0.2871700 | 0.2873700 |
| 0.43 | 0.2934284 | 0.2936290 |
| 0.455 | 0.2982088 | 0.2984090 |
| 0.48 | 0.3026419 | 0.3028420 |
| 0.5 | 0.3059643 | 0.3061640 |
| 0.53 | 0.3106138 | 0.3108140 |
| 0.56 | 0.3149056 | 0.3151060 |
| 0.6 | 0.3201429 | 0.3203430 |
| 0.64 | 0.3248994 | 0.3250990 |
| 0.68 | 0.3292415 | 0.3294420 |
| 0.73 | 0.3341685 | 0.3343690 |
| 0.8 | 0.3402816 | 0.3404820 |
| 0.86 | 0.3449162 | 0.3451160 |
| 0.93 | 0.3497412 | 0.3499410 |
| 1 | 0.3540424 | 0.3542420 |
For s between consecutive rows s_a < s < s_b: (lower value at s_a) <= S(s) < (upper value at s_b), a width of at most .0072. At the rows the two bounds differ by about 2e-4.
Inverse use: a strictly stable star (hypotheses above) with M/R >= the upper value at s_i must have max dp/deps > s_i somewhere inside.
Not a sharp theorem for a continuum of s: sharp only at s=1/3 and s=1. CONJECTURE: S(s)=C*(s) for every s in (0,1] (NUMERICAL support at the grid values).

## Slow phase conversion. Not covered
At a slow drop Xw is continuous, X has no upper bound and this barrier cannot be used. NUMERICAL: at s=.1,1/3,.6,1 a small slow drop anywhere (t<5) in the extremal star lowers Psi_{k*}
(slowP.py), so it is a local maximum there too. Global statement: CONJECTURE.
## Errors found
First proof: 5e-17 gaps between child boxes (referee); its case 4 tile for the second barrier piece reached exactly z=.7765 >= 3*.2588=.7764, fine. Here cover.py found one tile too short after I moved
a vertex; it was rerun with a larger range (last line of jobs6).
Negative control: apex .2706 < C* is not certified (neg.par).
