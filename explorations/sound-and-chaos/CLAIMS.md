# Claims ledger
Notation is in `notes/00-setup.md`. n is the number of flat boundary directions, x = mu rho/(Ts), v_B the butterfly velocity, c_s the speed of sound at fixed s/rho.

| # | Claim | Status | Support | Weak points |
|---|---|---|---|---|
| 1 | v_B^2 >= (n+1)/(2n) - ((n-1)/n) x, for homogeneously stable, unsourced states | PROVED (AI-checked) | Gravity 05; rederived by the proof agent | Superseded by 2 |
| 2 | **Exponential bound:** v_B^2 >= (n+1)/(2n) exp[-2a/(1-a)], a = (n-1)x/(n+1) < 1, for states stable to homogeneous neutral-scalar perturbations | PROVED, passed a fresh AI referee | `agent-sharp.md`, `agent-referee-sharp-bound.md`, rechecked by hand | Always give the full stability condition |
| 3 | Claim 2 is the exact infimum for that one stability test | PROVED (AI-checked), smoothing argument in the referee's report | as above | **FALSE for physically stable branes.** States near the bound have negative charge susceptibility, so charge clumps |
| 4 | No positive floor in x alone once x >= (n+1)/(n-1) | PROVED for the same test only | Sharp, global and referee agents | Unknown once local thermodynamic stability is required |
| 5 | **Exact sound identity:** n c_s^2 = 1 + (E[zeta] - Q[zeta e - psi])/(n C_0), zeta(0)=1, any fixed relevant source | PROVED (AI-checked), NUMERICAL n=2,3 | `agent-sound.md` (repaired derivation), `notes/03` | Needs positivity for ALL source-preserving perturbations. Refereed for neutral branes (`agent-referee-sound-and-chaos.md`) |
| 6 | **Sound sets the minimum chaos speed.** v_B^2 >= (n+1)/(2n) exp[2-2(n+1)/(n(2-S))], S=(1-c_s^2)(eps+P)/(Ts) < 2. Neutral: S = 1-c_s^2 | PROVED (AI-checked). 789 stable flows, no violations | `agent-sound.md` | Two-derivative gravity, neutral scalars, fixed relevant source. Empty once S >= 2 |
| 7 | **c_s^2 <= v_B^2 - (n-1)/(2n) <= 1/n** for neutral stable flows, and c_s^2 <= (1-u_h)/n | PROVED, passed two fresh AI referees, the second reading the finished paper | `agent-sound.md`, `agent-referee-sound-and-chaos.md` | The shortcut in `notes/03` is wrong with a source. Lucas did not claim v_B > c_s for large-N holographic models |
| 8 | Stability energy is the second variation of mass at fixed area and charge | PROVED; mostly KNOWN | `agent-proof.md`, `agent-lit.md` | Neutral mass formula published by Folkestad 2209.00013 |
| 9 | Stability energy equals quantum Fisher information | CONDITIONAL | `agent-proof.md` | Reinterpretation. Adds no constraint |
| 10 | Floor on v_B from temperature, horizon size and scalar excursion | Derived | `agent-global.md` section 4 | Weak at high charge. Novelty unchecked |
| 11 | Neutral source-free hair is never the energy minimum | PROVED; conclusion KNOWN | `agent-global.md`, `agent-lit.md` | |
| 12 | The least v_B for locally thermodynamically stable branes is strictly above claim 2 | PROVED (AI-checked); its value is OPEN | Referee; form in `notes/04` | Lowest found (ratio to neutral): 0.799 at n=2, a=0.2, against 0.607 from claim 2 |
| 13 | **Claim 6 is the exact lower envelope for neutral flows with a source**, -1 < c_s^2 <= 1/n | PROVED (AI-checked), rebuilt potentials come within 0.1 to 0.7% | `agent-sound.md` | Finite-momentum stability of the extremal flows untested. They need tuned potentials |
| 14 | The neutral solutions of 1702.00017 with c_s^2 up to 0.47 (n=3) are unstable | NUMERICAL, 12 of 12 tested | `agent-referee-sound-and-chaos.md` | Mixed boundary conditions |
| 15 | Exact criterion (T) for local thermodynamic stability with charge | PROVED (AI-checked), unrefereed | `agent-full-stability-charged.md` | Conformal, unsourced states only |
| 16 | Every state found near the bound in claim 2 is thermodynamically unstable | PROVED for the piecewise family, NUMERICAL for smooth ones | `agent-full-stability-charged.md` | Not proved for every possible sequence |
| 17 | Fully tested charged branes at n=2 reach v_B^2 = 0.678, 0.539, 0.402, 0.228 at x = 0.3, 1, 2, 5, below Reissner-Nordstrom (0.698, 0.600, 0.500, 0.333) | NUMERICAL | `agent-full-stability-charged.md` | Upper estimates only. The true minimum is OPEN |
