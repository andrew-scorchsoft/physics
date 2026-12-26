# Local stability with charge and entropy variations
Status: derived by hand, checked only on Reissner-Nordstrom with a fixed scalar. The referee has a separate version. Compare the two before use.

Unsourced states, units C_h=1, H=1+xi, xi=mu rho/(Ts), k=n-1, w c = -b c_b. Vary delta s/s=-n lambda, delta rho/rho=-n lambda+nu, chi=eta e. The energy density then varies at second order by
  n H lambda^2 - 2 xi lambda nu + xi nu^2 + 2 nu M[eta] + E[eta].
Eliminating lambda: local convexity holds iff, for every eta and nu,
  **P nu^2 + 2 nu M[eta] + E[eta] >= 0,  P = xi[1 - xi/(n(1+xi))].**
Dropping the xi/(n(1+xi)) term gives positive charge susceptibility at fixed entropy. Setting nu=0 gives the homogeneous form.
  M[eta] = (k+w_h) eta_h - k H eta(0) - int eta_b [(k+w)c + u(c-1)] db.
Control: for RN, n=2, eps = s^(3/2)+rho^2 s^(-1/2) has a positive Hessian for all charge, as this form gives with eta=0.

**Open problem:** find the least v_B at fixed xi under this stronger condition. It is strictly above the exponential bound (referee).
