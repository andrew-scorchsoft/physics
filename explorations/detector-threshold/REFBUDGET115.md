# Check of the separate regularity budgets

28 December 2026 · Independent AI check of [BUDGET115](BUDGET115.md)

I found no defect in the separate bounds or the example. For $|s|\le A$, the continuous traces of the first 36 derivatives and the function vanish at the nearer endpoint. Integrating the order-37 remainder there and then its square on the two half intervals gives the stated factor $2/[75(37!)^2]$. For $E=1$ the necessary bound on $M_{37}$ at the limiting width $A=3/2$ is $37!\sqrt{75/2}(2/3)^{75/2}\simeq2.10053679\times10^{37}$. Any smaller width raises this bound.

The rounded interpolants have peak at most $M_0+b$, with $b<1$. Thus the revised start condition suffices for positive intensity. The interpolation error uses $M_1$, while bounding the sum of the true and interpolated absolute amplitudes uses $2M_0+b$. At every order through 37 the rounding term $2^jq^{40-j}$ vanishes with the mesh. This preserves the compactness and closure argument of [CERT115](CERT115.md), including intervals crossing the support boundary.

For an independent energy calculation, let $I_k=\int_0^1(1-s^2)^k\,ds$. Integration by parts gives $I_0=1$ and $I_k=2kI_{k-1}/(2k+1)$. Exact rational recurrence yields $2048(I_{74}-I_{75})\simeq1.39024433$. The maximum absolute amplitude is $32(74/75)^{37}/\sqrt{75}\simeq2.24867262$. The zeros of multiplicity 37 remove all boundary terms through the 37th weak derivative. The coefficient sums bound the remaining polynomials on the unit interval, so these inputs admit at least one profile.

This verifies a nonempty test class. The cost and density of an actual successful measurement remain open.
