# Cold referee notes (running)
- eq (1), X=g crossing, X=3s crossing, drop invariance of J, J' k-free, eq (5): rederived OK (sym.py)
- ** Theorem 1 lower bound 0.270733651312 is WRONG: C*(1/3)=0.27073365130479 (hp.py 30 digits; two z0; DOP853 agrees). Authors' central program with u bracket [.26407130565,.26407130575] at z0=1e-9 gives C in [.270733651291,.270733651342] and X_T sign change.
- Tile apex enclosure [.2707336512,.2707336515] still contains C*, so proof survives.
- W step: Psi_kappa<=C* implies C<=c only for M<=0.5 (second slope .02964>kappa). M_T on W is <=0.02, needs saying.
- table caps, up-C*, 0.0072, 10.9 km, 0.245 OK
- First attack run at step h=.02 printed C-C*=+4.4e-5 at s=1/3: ARTEFACT of my coarse steps; h<=.01 and DOP853 give all of them 7e-6..7e-5 BELOW C*. Rerunning at h=.005.
- Urbano-Veermae eq (22) states the linear-EoS conjecture for EVERY cap omega and says rigorous proof is missing; Zhao-Lattimer Table II lists beta_max .3542 .3429 .3279 .3060 .2708 .2209 at s=1,5/6,2/3,1/2,1/3,1/5. Paper does not say this (attribution gap).
- Maeda 25156723 v5: bound under psi>0; layer 6: NOT proved for every star stable under own EoS (needs p'/rho' bounded below near centre). First proof whole class: v4.0, 12 Dec (v5 13 Dec).
- W hits lie in paper box; central W with kappa .02246/.031 n=16 VERIFIED by me; lemma.cpp VERIFIED.
- Clean attack (event bug fixed, h=.005): s=1/3 81 runs, s=.5 83 runs: none above C* beyond 5e-11 noise.
- All par c(0-) >=0.0548: "stays above 0.05" OK.
- Corrected rigorous bracket (authors' central, z0=1e-10): X_T>0 at u=.2640713057, <0 at .2640713058, C in [.270733651283,.270733651333].
- Marginal-star integral: with sigma=0, rho'=(1+k0) g rho, rho=1 at surface => t<=log(1/rho)/((1+k0)min g) exactly; "up to bounded terms" would break finiteness since int g sigma diverges when w->0. Exact: (1+k0)(y/w) g sigma = (1+k0) rho g dx - d rho.
- Lemma 4 random test: 92 states, D/z, T, XL-X >= 0 to 3e-9.
- c piecewise-linear part runs through M=1 to M=1.6 (J<=-1.6), not only J>=0.
VERDICT: no fatal error; false digits in Theorem 1 and 4 textual/attribution fixes.
