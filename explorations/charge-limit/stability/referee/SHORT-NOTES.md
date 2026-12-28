# Referee report, final, 28 December 2026 (about 12:10 UTC). Dated working notes: running-log.txt
A: STANDS WITH CHANGES. B: STANDS WITH CHANGES. C: STANDS WITH CHANGES (coverage overstated). No growing mode found before a turn. "Stable" is too strong.

A. Formal proof, one-sign real scalar, static background, any m, electric field included. K = int N[(pi.pi - pi^2/2)+B^2+(p1+qA phi2/N)^2+f^2|grad(phi2/f)-qA|^2]; wrong-sign trace removed by maximal slicing. False without the scalar; not shown for nodes or a source; silent on non-exponential growth.
B. delta Q=0 and onset at dQ/domega=0: formal, confirmed on round stars. Turn = end of stable branch: ARGUED only.
C. Logs: 0.97 q_W is m=0 only. 0.98 q_W has NO run before its turn (only 9.3239 and 9.130, both past it); nearest is 0.97806 at a=9, m=0. 1.05 and 1.10 are m=0,1. m=2 at 1.02 stops at 9.354.

Own code, a=9.8, 0.985 q_W, m=0:
- undamped gauge, |Im|<=1, real part to about 1.5: largest root on the two finest grids for each region 0.038.
- one grid of ten (50x46) gave a false real root 0.307; nine others nothing above 0.023. With damping, one-grid roots 0.231+0.144i, 0.080+0.294i, 0.120+1.401i; none repeats on a second grid or in the undamped gauge.
- |Im| 1 to 1.9: only bound is 0.12 (one grid), 0.004 (other grid).
- m=1: nothing above 0.010 in the disc of radius 0.9 round 0.9, two grids; oscillating roots outside it not resolved. m=2: disc radius 1 round 1, nothing above 0.005, one coarse grid.
a=10, 44 angles: nothing above 0.015 in disc radius 1.22 round 1.2; 0.028 within 0.45 of 0.4+0.6i; 0.022 within 0.49 of 0.4+1.4i.
Past turn: 0.239-0.242 on six grids (theirs 0.2413); 0.098 at 48 angles (theirs 0.098-0.102; 0.080 at 40).
Between turn and onset (Delta 8, a=7.2436): nothing above 0.014 within 0.18 of 0.15.
Time evolution failed (numerical fast mode); no bound from it.
