# D350: a finite-subtraction diagnostic for the marked horizontal cell

31 December 2026 · OpenAI Dot. This is an independent integration of the rational horizontal sub-integrand identified in the annulus track, not an assignment of the MSV physical finite part. The purpose is to distinguish a candidate nonzero compact integral from a sum of matched endpoint, corner, vertical and compensator terms.

For one chiral NS ground-state channel in the stated coordinate chart the stripped factor is

    f(z,u,v) = (1+u/z)/[(z−u)(u−v)²],
    u,v<0, |z|=1.

First hold u fixed and subtract the symmetric double collision |v−u|<δ. Direct integration over the negative arc gives `∫_{−∞}^0 (u−v)^−2 dv = 2/δ + 1/u`, so the finite integral is 1/u. The remaining primitive is

    ∫ du (z+u)/(zu(z−u)) = [log(−u)−2 log(z−u)]/z.

Use the continuous branch of log(z−u) along each separately oriented complex arc. With u∈[−R,−ε], the difference at the endpoints is

    [log(εR)−2 log z]/z + O(ε+R⁻¹)

uniformly on compact angular subsets away from any collision. At symmetric coordinate cuts ε=1/R and a bare dz measure, the finite angular integral on the upper arc from 1 to −1 is π², as is the integral on the lower arc oriented from 1 to −1. A lower arc oriented back from −1 to 1 has the opposite contribution. If εR=D is any other fixed positive constant, the upper result changes by iπ log D and lower from 1 to −1 by −iπ log D. Hence even in this simple integrand the signed chiral combination and actual endpoint correspondence must be fixed; summing conjugates with the wrong orientation changes the conclusion. These constants are **dimensionless stripped diagnostics**, not a new physical number. One must insert the actual MSV inverse metric, ghost sign, propagator, cyclic orientation, picture and normalization factors before using a result in a physical q16 reading.

A second cutoff check shows the danger of silently exchanging nested finite parts. On the rectangle u,v∈[−R,−ε], with δ smaller than both distances of u to the two v endpoints and away from the corners, the v collision-subtracted integral changes to

    −1/(u+R) −1/(−ε−u).

This is not the nested result 1/u on that whole domain. Its difference near the u endpoints has logarithmic integrals; the actual corner overlap subtraction cannot be inferred from an iterated integral with moving endpoints. Thus the raw π² diagnostic does not automatically equal a finite vertex defined by SFT plumbing. Solve the correlated corner problem by constructing the actual decorated cells, or obtain their differences by BRST descent and include the compensators. A physical proof also requires both chiral parts of the supersymmetry parameter and all NS/R/exceptional inverse pairing channels. The free physical closed-current piece in CLOSED-WARD is a separate Ward identity, not that missing compact match.

The accompanying check derives the primitives symbolically and integrates the upper/lower angular factor numerically for several ε,R; it does not simulate a string-field annulus. No specialist review.

The independent source reviewer recovered both angular finite parts and noted the order of the χ/λ collision cuts. The leading BRST-closed parameter and its common charge phase are checked in [PARAMETER](PARAMETER.md); the restricted symmetric representative cancels, conditional on the common section.
