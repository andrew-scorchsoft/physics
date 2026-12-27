# G15 power-tail finite-element test

Run `cd tail-scan && python scan.py` with NumPy and SciPy. Reference output in `results.txt`. The test uses only the power-law tail of G15 with its asymptotic scaling. It does not test the joined solution or its physical boundary condition.

## Normalisation and form

Set x=b/h. Use K for G12 spatial momentum divided by h², k for the G15 exponent, q and v for the original q and v divided by h³, S for h² times the original S, u for −C_x, and t²=uq. Then d=3−k, J=2/d−1/(d+1/2), C=2−√x, q=Jx^k, v=q−x³[2/d−√x/(d+1/2)], S=4k/x². This sets the G15 tail discrepancy E₀ to zero. Put m=K²/q, H=m+xC and D=qH. Take the three G12 masters as h⁻¹(√S y,t z/K,g) and write w=(K²g−xt²z)/D. Here H is G12's rescaled Δ.

After integrating the product derivative (b v_original S_original y²)′, the b term in the first square cancels the corresponding terms of M and of N₁₃. The derivative contributes nothing at a zero left endpoint trial and a bounded horizon trial. The scaled form integrated in dx is

    v[S(y′+w/2)² + t²/K²(z′+w−xK²Sy/(2D))²
      +(g′+t²z/D+qCg/D+K²Sy/(2D))²]
    + [(1+2k)u+E] y² + u z² + H w²
    + 2(k−1/2)u y z + (x² S C−x S² m v/(4H)) y w,

    E=S m[1−x³ S C/(2H)−v S/H
                +S v(x² m S+2x² u+2m)/(8H²)].

## Discretisation and limitations

Continuous piecewise-linear y,z,g on 256 geometrically spaced elements from 10⁻⁷ to 1, with all three left values zero and bounded free right values. A bounded regular horizon trial can be cut off at vanishing form cost using a logarithmically slow taper in 1−x. Use two-point Gauss quadrature on each element, diagonal rescaling by reciprocal square root of absolute diagonals and double-precision band Cholesky (768 unknowns). The exponent grid has values 0.24, 0.1, 0.03, 0.01, 0.001, 10⁻⁵ and 10⁻⁸. For each exponent K ranges over 101 logarithmically spaced values from 10⁻⁵ to 10⁵ inclusive. None of 707 matrices failed Cholesky. This is exploratory, with no bound on quadrature, rounding, basis or truncation errors. It proves no sign statement for the continuum. Freeing the left trace would omit the prefix energy and the dropped endpoint term and is not an admissible test of the original problem.
