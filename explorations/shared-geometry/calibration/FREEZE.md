# P27 · A hidden gate or a smaller cavity?

Fixed before simulation by the D201 lead, 28 December 2026. Use [the linear response](../REVIEW-DIAMONDS.md#a-separate-calculation-for-the-shell) as an exact **synthetic** volume multiplier. This tests inference and sign, never the accuracy of a finite-field linearisation. No experimental data.

Use $m=G=1,\alpha=1/6$, gain $\epsilon=1/4$, two equal integrated mass profiles at $r=b+0.2u$ with $b=1.1,2.1$ respectively and mass element $140u^3(1-u)^3du$, $0<u<1$. For each, $S_0=2\int e^{-r}/r\,dM$. Take central proper durations $T=2,1.5$. Flat volume $V_0=\pi T^4/24$. For interior radius $r$ use
$$
f_b(r)=1-4\epsilon\alpha S_0(\sinh(r)/r-1).
$$
Compare model C with physical volume factor $f_b$ and independent 90% readers against model G with flat volume, common gate $f_b$, then the same readers. Use identical passive histories by coupling, including unchanged flat chronology. The theoretical near-minus-far volume contrast relative to $V_0$ in C equals
$$
\Delta_T=-4\epsilon\alpha(S_{0,n}-S_{0,f})
[12(z\sinh z-2\cosh z+2)/z^4-1],\quad z=T/2.
$$
It is negative in C and the true contrast is zero in G. Verify formula against direct radial integration to absolute error $10^{-10}$.

For each duration in the order above, then each radius in increasing order, then six replicates k=0,...,5 use independent NumPy default_rng seeds 201000 + 100 times the zero-based duration index + 10 times the zero-based radius index + k. Put $\rho=4,000,000$. Simulate only the matched process. First draw Poisson count with mean $0.81\rho V_0$, then all radii as $(T/2)$ times Beta(3,2), then one uniform per radius and keep if below $f_b$. This is the common matched history. At each retained port, use representative independent trials through the first joint success. Draw all C costs by rng.geometric(0.81, size=number retained) then G costs by rng.geometric(0.81*f_b(retained radii)). The observer sees the number of trials per match, never its radius or the gate. For each model, estimate the relative volume by the sum of costs divided by $\rho V_0$. Cap at $2\rho V_0$ trials per model per replicate. Also report the uncorrected matched count divided by $0.81\rho V_0$.

Predict at **both** durations, on averaging all six replicates before taking near minus far, that corrected C and G contrasts lie strictly within $|\Delta_T|/2$ of their respective truths and the passive contrast within the same tolerance of $\Delta_T$ in **both** models. A tie, any miss, a cap overrun or a failed integration control fails the benchmark. Report all outcomes. No selecting ports by hidden radius or rerunning unsuccessful seeds. The response formula and passive equivalence are inherited from R458–459. The finite sample bet can fail even if those are correct.
