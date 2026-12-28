# Checks fixed before running the code · 28 December 2026

These are internal mathematical controls. There are no data, no proposed sky test and no physical apparatus calibration.

* On a finite order use all predecessor counts n, population standard deviation s, amplitude weights w=max(1/(1+N),exp(−λ n/s)), or 1 if s=0. Form the positive part of w iΔ w and undo both weights. Require positivity and the exact antisymmetric part within 10⁻⁹ relative error. Check by an independent real singular-value calculation and relabelling. Use seeds 132 and 88132.
* In de Sitter radius units put u=−η in [T^(−b),T] and |x|<R+u, R=T^100. For λ=1/3 the prediction is convergence of each fixed smooth compact smear to the conformal Bunch–Davies value for both b=1 and b=2. For λ=1/6 the normalised time Gram anisotropy at fixed k=1 should instead approach b/(1+b). For λ=1/12 it should tend to one. Check the continuum time integrals at T=10², 10⁴, 10⁶. Compare λ=1/3 against a 0.01 upper threshold at T=10⁶ and λ=1/6 against 0.06 absolute tolerance there. These are tests of the limiting calculation, not simulations of a web of that size.
* Secondary check. Try a conserved transverse stress at a frequency with the wrong sign of work in R222. A cancellation by the full massless propagator, or damping for every passive probe, would invalidate an instability argument based on the filter phase alone.
