# P44 · predictions before implementation

29 December 2026. [Fixed menu and hold-out](MENU.md). D230 prices the reversal of the geometric modular premise used in R285. These predictions concern a designed clock, not a field measurement.

* On each row the scaled peak $n\max r/(SAEe^S)$ lies between 0.1 and $3\pi/2+10^{-8}$. At fixed $(S,E,A)$ the maximum decreases strictly with $n$. The upper bound comes from a sine clock with an exact eigenvector correction. The lower cut and strict improvement are bets on this grid, not a consequence of an asymptotic lower bound.
* Calibration residual below $10^{-9}$, endpoint leakage above 0.99. A change of reference with trace distance at most $e^{-16}+10^{-12}$ gives peak residual above 0.7. With zero boost the peak exceeds 1. The high frequencies should be lost to the floor.
* Separate implementations must agree to $10^{-8}$ absolute on the reported quantities, except $10^{-7}$ on log condition numbers. Any failure including either hold-out fails the conjunction. Keep errors, state the cause if found and retain the original verdict. Use the same fixed tests, no searches over parameters. The finite grid checks signs, scaling and conventions. It cannot establish the uniform theorem.

Before revealing predictions to implementers, give them only the menu. No results seen at registration.

**Number change only.** Frozen as P43 in [80ad03d0](https://github.com/andrew-scorchsoft/physics/commit/80ad03d0a86795c8c8a47892d65349376c7674d4). The parallel D229 branch had published that number in f7045d4e about two minutes earlier, before our refresh saw it. Moved this entry to P44. No prediction or test changed.
