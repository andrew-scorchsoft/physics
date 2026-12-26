# starre: independent check of V(C0) (progress log)
- Adjoint derived by hand, checked against finite differences (fdcheck.py): NUMERICAL OK (~1e-8 relative).
- Scan (scan.cpp grid up to 1500^2 per region, hunt.cpp log-scale hill climb incl. z_T~1e-13, X~0, J~+-1e-7..1e7): no point with P<=0 before exit; max exit time 2.69 (s=1), 2.41 (s=1/3). Tightest: s=1 J=-0.642,X_T=2.03,z_T=.518: P is 1.4% of the sum of its two |terms| at exit. NUMERICAL
- Structure: P(0)=0 identically; P'(0)=a v^2E + b rho v E^3[2v(1-v)(1-rho)+rho z]; on Sheet I also P'(0)=0, so P~t^2 with P''(0)=v^2E^4(42v^2-60v+20)>0.
- Priority changed by coordinator: rigorous s=1/3 first, s=1 only if budget remains.
- Toolchain: CAPD 6.1 (filib intervals, Taylor + Lohner doubleton), built from CAPDGroup/CAPD. One local patch: filib "division by zero" throws instead of std::terminate (affects only failing tiles).
- Found degeneracy: at z_T->0 with J_T finite (X_T->g) P/|grad| ->0 identically in the (v,y,z,X) chart. Desingularised by X=g+delta*eta, z=delta*D*Z, D=O(J); then P'(0)>=v^2E>0 up to and including z_T=0.
- s=1/3, C0=.27074 (sre2.cpp/prove2.cpp; logs L/k3*): charts I, A, N finished with 0 failed tiles (coverage check cover.py pending); B0,B1 running.
- endcheck.py: P from the rigorous code agrees with -d.grad(Phi) by outward shooting to 1e-6..1e-8 at 14 points across all charts and both s. NUMERICAL
- star.py: along linear-EOS stars X_T=0 coincides with the mass maximum (6-7 digits), C*=.2707337 (s=1/3), .3540425 (s=1): confirms the X equation, and V must fail for C0<C*. NUMERICAL
- Negative control: with C0=.2707 (<C*), Sheet I keeps failing at every depth near the critical star (557 failed tiles at depth 34), while C0=.27074 leaves 0 at depth 36. As it should be.
- s=1: charts I, A, B1 finished with 0 failures; B0, N running. s=1/3: last piece is refinement of 601 B0 tiles near M=0,z=.458 that hit the depth cap.
## s=1/3, C0=.27074: V(C0) PROVED (computer-assisted, CAPD)
All boundary covered: Sheet I C in[.27074,4/9], z in[0,3C]; Sheet II J in(-inf,inf) incl. J=+-inf, J->0+-, z->0, X_T up to 3s. cover.py (exact rational replay): 33,061 leaves, 0 failed, 0 uncovered, 0 unused, 149 tiles discarded, each re-proved outside the domain with exact arithmetic. Longest exit time 3.29.
Kinks of c (M=0,.5,1.6): both one-sided gradients covered (closed tiles in each chart).
- s=1: margin C0-C*=7.5e-6 forces tiles ~1e-6 along the curve of near-critical stars; using a strip chart R (M<=1/16, |z-z*(M)|<=1/512) aligned with that curve. prove3.cpp/sre3. Running: R, N, then rest of B0. I, A, B1 done (0 failed).
- By-hand check of premises: at X=3s>=g one gets X'<= -(g^2+3sg+3swE)+(y-v)E<0 and at X=g, (X-g)'=-(1+2g)Ew<0, so X<=max(3s,g) is indeed invariant. Linear-EOS stars never leave the reachable set, so V itself forces their curve not to cross the boundary; since C->0 for weak stars it stays in Good (numerical margins 6.3e-6 for s=1/3, 7.5e-6 for s=1, at X_T=0). The implication V=>M/R<=C0 was otherwise NOT audited here.
- s=1: strip chart R finished, 0 failed; N shards 0-11 finished, 0 failed; B0 (outside strip) running.
- s=1, C0=.35405: charts I, A, B0, B1, R complete, 0 failed, coverage OK. N: shards 0-14 done, 0 failed; shard 15 (last) running.
- Reproduce: sources prove2.cpp (sre2), prove3.cpp (sre3), prove4.cpp (sre4: same + mean-value exit tests); tiles in L/, summaries L/k1.log L/k3.log; python3 cover.py 3 k3 ; python3 cover.py 1 k1
## s=1, C0=.35405: V(C0) PROVED (computer-assisted, CAPD), subject to cover.out showing OK for all six charts (it does if the last line is ALL OK).
Not certified: the implication V => M/R<=C0 (only partly re-derived), the X equation (NUMERICAL check only), the ODE/adjoint transcription (checked against finite differences, not formally).

# Follow-up: V(C0) for other caps s (prove5/6.cpp, cover5.py, logs G/)
- Barrier parameters copied to par/; cap enclosed as S=[s,s+1e-9], k0=1/S as an interval, all decimals as intervals.
- New chart S: strip |theta-Q(j)|<=w along the curve where the exit through X=3s jumps in time (speeds up N ~10x). N tiles inside the strip are delegated to it; cover5.py re-proves this exactly.
- endcheck6.py: P vs finite differences at s=0.6, one point per chart, agrees to ~1e-6. NUMERICAL
- s=0.4 (C0=.28737, 25,499 tiles) and s=0.6 (C0=.320343, 24,593 tiles): V(C0) PROVED (computer-assisted), 0 failed, coverage ALL OK.
- s=0.8 (.340482; 27,851), s=0.5 (.306164; 23,221), s=0.43 (.293629; 21,719): V(C0) PROVED, 0 failed, coverage ALL OK. Later caps: see G/<s>.cover (ALL OK = proved).
- From s=0.73 on, charts I and B0 use Taylor order 6 (speed only). s=1.0 looser barrier skipped: the tighter .35405 is already proved at s=1 (exact, k0=1).
## Caps certified (V(C0) PROVED, computer-assisted; 0 failed, coverage replay ALL OK)
CAP 0.35 C0=0.27542 tiles=21459 ALL OK
CAP 0.37 C0=0.280453 tiles=22300 ALL OK
CAP 0.4 C0=0.28737 tiles=25499 ALL OK
CAP 0.43 C0=0.293629 tiles=21719 ALL OK
CAP 0.455 C0=0.298409 tiles=22191 ALL OK
CAP 0.48 C0=0.302842 tiles=22640 ALL OK
CAP 0.5 C0=0.306164 tiles=23221 ALL OK
CAP 0.53 C0=0.310814 tiles=23659 ALL OK
CAP 0.56 C0=0.315106 tiles=23970 ALL OK
CAP 0.6 C0=0.320343 tiles=24593 ALL OK
CAP 0.64 C0=0.325099 tiles=27957 ALL OK
CAP 0.68 C0=0.329442 tiles=26184 ALL OK
CAP 0.73 C0=0.334369 tiles=30932 ALL OK
CAP 0.8 C0=0.340482 tiles=27851 ALL OK
CAP 0.86 C0=0.345116 tiles=34897 ALL OK
CAP 0.93 C0=0.349941 tiles=36231 ALL OK
Not certified: V=>M/R<=C0; X equation NUMERICAL only; formula strings checked by finite differences only.
