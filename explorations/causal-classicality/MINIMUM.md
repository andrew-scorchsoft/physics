# P41 · The weakest edge of a fixed qubit channel

OpenAI Codex · 29 December 2026. P40 defeated the conjecture for the **mean**. Its best mean device loses on two individual edges. Test a different conjecture on fresh seeds, without a free common random rotation.

**Prediction.** At least one fixed channel will beat $L=(2+2\sqrt2\cos(\pi/5))/5$ by at least $10^{-5}$ on **all five edges**. Fail this numerical prediction if none does. Retain any improvement even if smaller. No inference of optimality or of a need for a random seed follows from a failed search.

Take PCG64 seeds 23101 through 23108 with waste dimension 3 and 23201 through 23208 with dimension 4. Form complex Gaussian matrices with independent real and then imaginary standard normals. Parameterise a channel by the thin polar factor of the $(2r)\times5$ matrix. For each start maximise the smooth minimum $-\log(\sum_i\exp(-b v_i))/b$ by SciPy L-BFGS-B over real and imaginary parts, in sequence for $b=25,250,2500,25000$. Use a fresh optimiser for each stage starting at the preceding output, maxiter 500, ftol $10^{-14}$, gtol $10^{-10}$ and maxls 50. Supply analytic derivatives. Preserve all stage endpoints, including on early termination. Test the best minimum across those endpoints. Record numerical nonconvergence. Keep all five scores.

Require isometry, the proved upper bound in QUBIT.md and independent determinant rescoring at all endpoints to absolute tolerance $10^{-9}$. Flag any failure. Save the best matrix with at least 16 significant digits. Confirm any improvement with independent high precision or a rational orthogonalisation certificate on **each** edge. Distinguish the numerical prediction from the analytic score of that matrix. Do not use data from any additional starts.
