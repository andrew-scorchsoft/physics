# Two synthetic forecasts before testing

30 December 2026. The lead saw the unextended graph search and the proposed analytic single-flag law. No extended graphs or split nonlinear controller results were available. These tests use no measured data. A separate tester codes each after this commit is public. Retain any misses.

## P67 · Split the controller

Use the units and reference of [BUDGET](BUDGET.md), no hopping. Let $V_1=-w|o\rangle\langle o|$, $V_2=hX_{om}$ on open and closed pairs. The design control uses one spin with $V=V_1+V_2$. The withheld architecture uses **two** spins, adding the following operators for $V_i$ on the same matter space and their respective spins, with no refit.
$$
 L(V,u)=4I+V-(V+4\sin u)X-\sqrt{16I-V^2}\cos(u) Z .
$$
Here the first X in the definition of $V_2$ mixes channels. The X and Z in L act on the flag only. Separated singles have no V. Add $10(1-\sin u)$ to both pair and separated energies, one copy of each empty flag and the same dial baseline. Reference gap $1-\sin u$. Compare the lowest branch at fixed u before sourcing the field. Use all nine settings $w=1,1.5,2$ and $h=0.5,0.75,1$. Also set $h=0$ as a commuting control with w unchanged.

Forecast the single-flag and commuting controls have absolute binding error below $10^{-8}$. On the nine split settings require positive binding between 0.8 and 5, isolated lowest level (gap above 0.1), and **maximum** $|Q_{sep}-Q_{bound}-B|/B>10^{-5}$. Separate rotations need not align for noncommuting interactions. Rival exact factorisation gives zero. Verify the full matrices by source expectation and a centred energy derivative (step $10^{-5}$, agreement $10^{-7}$ absolute), empty curvature below $10^{-5}$ by a centred difference at $10^{-3}$. Test static response only. Any missed requirement fails.

## P68 · Long extensions

Seed vertices 0 through 9, edges 01, 23 and 78. Neighbours in 0 through 3 of vertices 4 through 9 respectively are 03, 03, 02, 01, 12, 01. Switch by replacing each list with its complement in 0 through 3. Add a path of exactly 24 and then 124 **additional** vertices to A=4, with first edge from A. B=5. Use $J=\hbar=1$, hopping $-M$ and on-site energy $+4$ on coincident states. Start with both at A. Read both at B at time 5. Budget $t\le N$. Forecast an absolute probability difference **above 0.005 at each length**. The longer path should approximate a half-line on this time scale. No sign forecast. Rival inference from one-body equivalence predicts zero.

Require exact one-body equivalence and full rank (symbolic extension argument or certified matrix tests), no port relabelling, pair probabilities equal to $10^{-9}$ at zero interaction and under a port-fixing relabelling. Adding two extra leaves at A must produce an invisible mode. Check the two interacting probabilities by a second method to $10^{-8}$ absolute. One miss fails. These two numerical cases alone do not settle growth. Seek a separate exact bound for every path length from 124 onwards at the same time. If the forecast fails, keep the original threshold and report any weaker bound separately.
