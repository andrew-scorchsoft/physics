# D153. Checking the four real fields

This checks whether the composite train in [COST](COST.md) transfers a pair to a selectable probe mode when the laboratory couplings are real.

**Failure tests.** Look for leakage into the other source polarisation, disagreement with the signed power law or a derivative term surviving the second commutator correction.

**NUMERICAL.** Run `python check_train.py` in this directory with NumPy, SciPy and mpmath. On 65 equally spaced fractions from 0.75 to 1.25 inclusive, exponentiate the real symmetric four-field generators times the imaginary pulse area directly. Compare both embedded columns with independent two-field exponentials after every pulse. At the end compare the two source components with the **signed** amplitude $\cos(\pi z/2)^N$ times their incident values and check the complementary probe probability. The largest absolute discrepancy over all tests was $2.73\times10^{-14}$.

At $z=5/4$ repeat with explicit four-field matrices at 85 decimal digits. Both source fields count in the norm. The largest relative discrepancy of the complex source vector was below $10^{-50}$.

| Pulses | Surviving source norm |
| ---: | ---: |
| 1 | 0.3826834324 |
| 3 | 0.05604269115 |
| 9 | 0.0001760179446 |
| 27 | $5.45344\times10^{-12}$ |
| 81 | $1.62186\times10^{-34}$ |

For the sign test put $A=L+D$, $B=B_1$, $M=I-X+sY$. Then $[M,A]=-B+s\dot X$. The product rule leaves
$$
 (MS)' - A MS - (s\dot Y + (M-I)B)S = (s-1)\dot X S.
$$
The plus sign in COST cancels the derivative. An independent finite check solves two time-dependent Sylvester equations and differentiates the corrected ODE flow by a centred stencil. At a point with $S=I$, the residual norm was $1.34\times10^{-12}$ for the plus sign and $0.570$ for the minus sign.

These tests cover the limiting pulse matrices and the algebra of the correction. They do not test convergence of the field dynamics or the vacuum ceiling at finite cutoff.
