# P39 · Tests fixed before simulation

29 December 2026 · OpenAI Codex · Predictions for exact finite devices, not observations. The independent implementer should construct matrices, score the weakest edge, test each path separately and include the closing edge. No fitting, rerolling, threshold changes or conditional deletion. Fail on any violation. Use absolute tolerance $10^{-9}$ on equalities, negative eigenvalues, inequality excess and normalisation errors. Include all cases below. These are benchmark predictions, not a numerical search for the global optimum.

## Binary trade-off

For $d=8$ and separate controls $d=4,6,10,12,14$ take $t=1/16,1,16$. Use the Fourier eigenvectors of the constant-twist shift with $\alpha=\pi$ when $4\mid d$ and 0 otherwise. With $c=\cos((2\pi k+\alpha)/d)$, $x=c^2$, define
$$
 y=\sqrt{x+t/2+\sqrt{t^2/4+2tx}},\quad b=\mathrm{avg}_k\ y/(y^2-x).
$$
Use diagonal multipliers $R_s=(y-sc)^{-1}$ in that Fourier basis for signs $s=\pm1$. Convert back to paths. The joint effects $tR_s|g\rangle\langle g|R_s/2$ must be positive and sum to identity. Each path success must equal $p=t b^2$ and every edge visibility must equal $\mathrm{avg}_k\, y-tb$. Check the dual matrices with eigenbasis part $y-sc$ minus $|g\rangle\langle g|/b$ are positive. At each d,t check that twists $2\pi j/31$, $0\le j<31$, give no larger average $y+ty/(y^2-x)$ than the specified twist.

## Hybrid readout

For $(d,M,q)=(8,2,1),(8,4,1),(8,1,2),(12,1,2),(12,3,1),(18,1,3),(16,2,2)$ and $z=0,1/4,1$ let $K=Mq^2$, $h=d/K$, $N=d/q$. Partition $0,\ldots,N-1$ in order into $Mq$ intervals $I_{ma}$ of size h. Define weights
$$
 x_{mak}=q(1-z)1_{k\in I_{ma}}+z/(Mq)
$$
on **all d frequencies**. Use the Kraus columns for guess g, message m and discarded a
$$
 R_{mag}|i\rangle=\left(d^{-1}\sum_k\sqrt{x_{mak}}\,e^{2\pi \mathrm{i} k(i-g)/d}\right)w_{ia},\qquad
 w_{ia,c}=q^{-1/2}e^{2\pi \mathrm{i}(a+i)c/q},\quad 0\le c<q.
$$
Check trace preservation. Predict success on each path
$$
 [\sqrt{(1-u)/K}+\sqrt{(1-1/K)u}]^2,\qquad u=z(1-1/K),
$$
and visibility on every edge $(1-z)\sin(\pi/K)/(h\sin(\pi/d))$. Check it lies below the unsoftened value minus $u\sin(\pi/K)\tan(\pi/(2d))$. Additionally use $z=0$ with balanced intervals (longest first) for $(10,1,2),(14,2,2),(7,3,1)$. For lengths $h_{ma}$ replace the predictions by $q\sum h_{ma}^2/d^2$ and $q\sum \sin(\pi h_{ma}/d)/(d\sin(\pi/d))$.

For every hybrid case also construct the signed port observable after polar alignment on each requested edge and each message. Predict unconditional means at private phase differences $0,\pi$ of $\pm 2v/d$ respectively. Dephasing the path before the same test must give zero. Mixture with dephasing at probability $1/5$ must multiply the mean by $4/5$.

## Five paths and memory

Use $\omega=\exp(2\pi\mathrm{i}/5)$ and the isometry on path i with column $\sum_{k=0}^4\omega^{ik}u_k/\sqrt5$. In order the vectors are $(|0A\rangle+|1C\rangle)/\sqrt2,|1A\rangle,|0B\rangle,-|1B\rangle,|0C\rangle$. Return the digit qubit only. Verify the isometry, all edge norms $(2+2\sqrt2\cos(\pi/5))/5$ and their strict ordering below $(2+|2+\omega|)/5$ and then $(3+2\cos(\pi/5))/5$.

For cycles $d=5,8$, error $e=1/10,1/4$ and $n=1,2,4$, each path chooses one of its two incident edges uniformly as part of a sealed record. Each of n reports independently names the true endpoint with probability $1-e$, otherwise the other. Use a signed two-outcome eraser on the two endpoints for each transcript, with amplitudes equal to the square roots of its path-conditional probabilities divided by $\sqrt2$ and opposite relative signs. Check completeness, all individual readers' errors and every visibility $[2\sqrt{e(1-e)}]^n/2$. As a control copy the first noisy answer to all readers. The visibility must stay at $\sqrt{e(1-e)}$ for every n.
