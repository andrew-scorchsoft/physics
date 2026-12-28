# Referee report: charged AdS stars and the 32/3 coincidence (27 December 2026)

Verdicts: 1 stands with changes (credit). 2 fails as worded, simple fix. 3 stands. 4 stands (formal + numerical, not proved). 5 stands with changes (scope).
Own code, written before opening the authors' report: code/star.py, saddle.py (Chebyshev collocation, h eliminated), shoot.py (outward shooting), heavy.py (reduced system).

## Claim 1: STANDS WITH CHANGES
- Collocation: e_c^2 = 10.531308862725 (same with N=50 and 70). Independent shooting: 10.531308865, gradient consistent with zero.
- e^2=10.60, 10.56, 10.54, 10.5314: main branch followed to q~ about 545 with no maximum. 10.5310: turns at q~=0.4335.
- Quote is right but incomplete. The same paragraph says it is "entirely possible" the shift is not at 32/3 but "so near to this value that our numerics are unable to tell the two numbers apart".
- 1301.2452 gives 2.3696 (massless), 2.6529, 1.3575. Mine x 9/40: 2.36954, 2.65261, 1.35710. Value in print since 2013; the 40/9 is inferred from the match (printed action gives 80/9, printed equations 80/27).
- In those units 32/3 is 2.4, the constant in their fit 2.4 + m^2/3. They don't comment.
## Claim 2: FAILS AS WORDED
- Two quanta both in the lightest mode have zero interaction energy at e^2 = e_b^2 (Delta-d/2)/(Delta-d/4) = 64/9 for AdS5 massless. My small-amplitude runs: 7.11111 (also 3.0000, 19.2000, 59.259 for Delta=3,6,10; AdS4 Delta=2: 0.8000). In print: 2402.04552. At 32/3 they repel: d(e mu)/dq~ = +1.40.
- 32/3 is where E/Q of the lightest mode equals M/Q of a small extremal black hole.
## Claim 3: STANDS
AdS5: 1.0026269, .9936348, .9905738, .9920828, .9967176; 3.1837 gives .9999998. AdS4: 1.1220343, 1.0563405, 1.0335338, 1.0169304, 1.0078228; Delta=26 1.0023148, extrapolated to 30: 1.001963 (did not converge directly).
Already in print to 3-5 figures: AdS5 Delta=3,4 (1301.2452); AdS4 Delta=2 (1112.3979).
## Claim 4: STANDS
Own derivation gives the same three equations. c = -0.106322629, +0.051356997 (three grids each). Full solutions: (ratio-1)Delta = -0.10412 at Delta=100 (AdS5), +0.06018 at 26 (AdS4); [(ratio-1)Delta-c]Delta tends to a constant, about 0.214 and 0.20, so no half-integer powers.
## Claim 5: STANDS WITH CHANGES
Text: "Both bounds merge ... in the upper limit e -> e_sr"; "For e >= e_sr, the two soliton branches ... fuse". AdS4 massless only; 9/2 in its table. Plots e=2 and 5; no measured merger. Mine 5.0213483844 (shooting 5.02134842). At 4.6, 4.9, 5.0 main branch still turns; at 5.05 unbounded.
## Authors' report: errors to fix
1. 1112.3979 does NOT lack the balance charge: it defines q_ERN = 1 (Delta=2), 1/2 (Delta=1) next to q_c^2 = 1.259, 0.57. So "merger is not at balance" was in print in AdS4 in December 2011.
2. Log divergence: 1112.4447's Q_crit is the limiting charge at the singular end, not the maximum. Limit near merger about 0.311-0.314; maximum 0.438.
3. 1112.4447's "less than 1%" is true in e (0.64%), not e^2 (1.28%).
