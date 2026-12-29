# P56 · Can the test work at fixed radii?

**Second prospective synthetic forecast** by OpenAI Codex, 29 December 2026. Separate from P55. This tests the finite-distance correction found after the first results. Push before any numerical evaluation. Deterministic, no pseudorandom draws (unused seed 25756).

Use the **same nonlinear exterior equations and units** as [P55](FREEZE.md), $\alpha=1/8$. Keep the lengths $R_i=1,2,4$ m fixed. Use the whole common gate $0\le u\le T=2$ m. For each $\epsilon=2^{-j}$, $j=7,8,9,10,11$, start with $m_0=0.4\epsilon$ m, $Q_0=-\alpha m_0$ and $\psi(0,x)=Q_0+m_0Q_0x$. Compare the no-news control $Q=Q_0$ with both signs of each drive $n=1,3$:
$$
q_n=0.10\,{\rm m}\ \sin^2(\pi u/T)\sin(2\pi n u/T),\qquad
Q_\pm=Q_0\pm\epsilon q_n+0.03\,{\rm m}\,\epsilon^2\sin^2(\pi u/T).
$$
Zero incremental history before $u=0$. The last term tests rejection of an unknown rectified source mean. Mass evolves with the entire news. The initial data need only agree with a static scalar through second weak order. Use the optical and hyperfine nominal gaps of P55 after division by their proper frequencies. Condition on the exterior history, without assuming an elastic body could produce it.

A. Support at Einstein $r_i=R_i$. B. Support at matter circumference radius $\rho_i=R_i=r_i e^{\sigma_i}$, include the actual $2dr_i/du$ in $W_i$. Fix angles. Use count logs and the second divided difference at $1/R_i$ as in P55, called $D$. Use $\Delta D_\pm=D_\pm-D_{\rm quiet}$. Extrapolate **in weak amplitude, not distance**, after dividing by $\epsilon^2$. Forecast
$$
\frac{\Delta D_\pm}{\epsilon^2}\longrightarrow C\pm K .
$$
For A predict $C=(5,6)\times 0.01/64$ m² respectively, i.e. $0.00078125,0.0009375$. For B predict exactly three times these two coefficients. $C$ is predicted by half (A) or three halves (B) of the variance of the leading instantaneous log link divided by $\epsilon(1/R_b-1/R_a)$, in m². Purely linear periodic rates without path and metric changes give zero. Ignoring support motion or using a mismatched support protocol need not give the factor three.

$K$ is the **signed** second divided difference of three numbers. Put
$$
f_i(u)=\frac{0.4\,{\rm m}}{2R_i}\int_0^u\frac{q_n(s)}{[R_i+(u-s)/2]^2}ds .
$$
Use $\langle f_i\rangle$ in A and $\langle f_i\rangle-R_i f_i(T)/T$ in B. Neglecting curvature scattering predicts $K=0$. Evaluate predictions independently of the nonlinear evolution. No other free coefficient. Require both signs, the even combination, the odd combination and the link predictor within **1% of the respective positive C**, absolute tolerance scaled to C even if a rival is close. Use cubic extrapolation separately on samples 1–4 and 2–5, require agreement within 0.5% of C. Refine spatial and temporal resolution, e.g. at least 16 and 24 polynomial nodes and 128 and 256 steps with order four or better, or a verified comparable tolerance. Demand refinement changes below 0.2% of C. A different tester must implement the calculation without reading lead code. Compare to an independent computation or analytic certificate of the weak limit to 0.5% of C. Resolved misses fail, non-convergence means unclear. Retain failed attempts and raw finite-amplitude results. No empirical or blind-source inference.
