# Independent check of (H*)

Toolchain: CAPD (github CAPDGroup/CAPD, commit 99f53fd), filib directed-rounding intervals, C0HOTripletonSet (Hermite-Obreshkov
predictor-corrector, rigorous remainder), order 6. One patch: filib throws instead of terminating on a bad operation.

## Statement proved by prove.cpp for every leaf cell (closed box in (s,th))
For all (s,th) in the cell, on 0<rho_s<=rho_end: 1-2v>0, V+sY>0, Zs-V>0, r(t)>0, c P/n<1, c>=0; and at rho_end each star has
Y<0 (whole cell) or t>pi+atan K0 (whole cell). Y>0 and t<T0 near the centre and both are continuous, so the first event is at or before rho_end.
c>=0 everywhere contains (I2). cover.py checks with exact fractions that the leaves tile [0,1]^2.

## Centre
U=(V,Y,t,Om,c), U0=(1/3,th,pi/4,0,1/2), dU/dx=F(rho,U), x=ln r, F(0,U0)=0. Write U=U0+rho W. As rho'=2rho,
W_i' = F_i/rho - 2W_i, and by the mean value theorem on the segment from (0,U0) to (rho,U0+rho W),
F_i/rho lies in dF_i/drho + sum_j dF_i/dU_j W_j evaluated on the hull. The program finds a box for W and checks W_i'<0 on the upper face,
>0 on the lower face, for all 0<rho<=1/128 and all (s,th) of the cell. So the box is forward invariant.
*The regular solution is in it.* Solutions started in the box at x_j -> -inf stay in it; by compactness a limit solution lies in the box
for all rho in (0,1/128], and tends to U0. Only one solution tends to U0: for two of them, with difference D,
DY'=O(rho)|D|, so |DY|=O(rho) sup|D| ; DV'=-3DV+DY ; so sup|D(V,Y)|<=C rho sup|D(V,Y)|, hence 0. Then Dt'=(-1+o(1))Dt, DOm'=(-3+o(1))DOm,
Dc'=(-1+o(1))Dc in turn, each of which is unbounded towards x=-inf unless zero. The functions defined by (14) and Om=-n d_aZ/(Z-v) tend to U0 (PROOF.md s.6).
The conditions are checked on the whole hull over 0<=rho<=1/128, so stars ending inside it (th small) are covered.

## Lemma 10 route (l10.cpp)
Same engine for (V,Y,t) only. With b=2Y+rho nn^2, T1 cos^2 t = s^2 rho { b(2cos^2-a^2 sin^2) + rho nn^2 [2(1-beta) sin cos + sin^2(4a^2-2n^2)] }.
Where P>0, e=rho nn^2/(2Y) is in [0,1) and the bracket is 2Y[A(1+e)+B e], linear in e, so its sign is checked at the smallest e and at e=1.
This proves (I1) without c. It doesn't give (I2).

## Rerun
Clone CAPD to dl/capd-src, replace std::terminate() by throw std::runtime_error in capdExt/filibsrc/interval, cmake into build/, make. Then
`python3 derive.py` (algebra), `bash build.sh`, `bash run_all.sh out` (23 min on 2 cores), `python3 cover.py out`, `python3 summ.py out`,
`python3 numcheck.py`, `python3 cellcheck.py out 60`; `python3 mk10.py; SRC=l10.cpp OUT=l10 bash build.sh`, `./l10 i i+1 64 22 file` for i=0..63 (3 min).
CAPD may silently take a smaller step than setStep asks for (it caps a step at twice the last one). The position used is the state component rho, so this is harmless;
the first full run (out_old/) had it across cells, the second (out/) starts a fresh solver for every cell, so each leaf can be rechecked with ./prove -t.
