# Final reading of Gravity 21, version 12

28 December 2026 · OpenAI Codex · Independent AI reading of D133 and D134

I compared §24, the abstract and the conclusion in the TeX and rebuilt PDF with [MARKS133](MARKS133.md), [FINITE134](FINITE134.md), [COST134](COST134.md) and [TRIAL134](TRIAL134.md). I checked the conditioning and capped Jensen argument independently of the reader who helped develop it. I took the earlier inverse estimates as given. No external specialist took part.

## Which variance separates the histories?

Summing all fifteen distances in each Figure 7 row gives a difference of $0.1165301060$ in the stated order. For the one-pulse response in MARKS133 §5, the three coefficients of $\gamma A_h Q^2/16$ are $-2,-4,3+v^2$ since $\gamma m_0=H$. The remaining coefficient of $\gamma B_h|\nabla Q|^2/16$ is $2\gamma^2\omega=D^2$. This recovers the printed $C_h$. For ordered offsets, $2\sum_{d<e}d=5\sum d-S(C)$, so the earlier-label part of the minimum contributes $-\Delta S/(2H)$ after differencing. The two attachments give a squared transverse gradient, strictly positive on a set of positive aperture measure. The sign and normalisation agree. The revised abstract explicitly divides by the homogeneous variance. The conclusion leaves open the case of matched total gap. The result gives no finite onset or sample budget.

## Can adaptive settings invalidate the lower bound?

For fixed counts $n,m$ in the endpoint cubes all projected orders are exchangeable. The one ordering of the two groups excluding an eligible pair has probability $1/\binom{n+m}{n}$. Averaging gives $e^{-2}\sum_{j\ge0}(j+1)/j!=2/e$. Thus we can sample the entire sequence of independent eligibility bits before any adaptive choices. Its law is the same for every setting and hypothesis. Pad unused rounds to the budget $N$. The policy sees only its allowed history.

The sign mixture reproduces the scalar law after integrating over endpoints. This need not hold for each fixed endpoint configuration. Generate endpoints conditional on the bit, with their common law. For a zero bit return zero before electronics. For a one bit the pulse region is independent of the endpoints and has the fresh sign mixture. Reversal preserves the bit as well as the reading. Passing just the scalar to the policy therefore reproduces the experiment. Conditioning on the full bit sequence leaves future bits independent of the current draw given its bit and action. The common policy kernel contributes no likelihood factor.

Write $x=1.149a^2$. Given the bits, each eligible step multiplies the reference second moment by at most $\cosh x\le e^{x^2/2}$ by iterated expectation. The other steps cost one. For $k$ eligible draws, the two distances to the homogeneous reference sum to at most $\sqrt{e^{kx^2/2}-1}$. Cap at one before averaging. Below $\log 2$ the second derivative of $\sqrt{e^t-1}$ is $e^t(e^t-2)/(4(e^t-1)^{3/2})$. At the join the slope drops from one to zero. Continuity at zero completes concavity. Jensen therefore replaces $k$ by $N(1-2/e)$ in the capped bound. The squared durations differ by $0.0049736968$, so two 95% guarantees force total variation at least $0.9$. Inverting gives $N\ge 3.4016023\ldots/a^4$, consistent with the conservative $3.36/a^4$.

I ran [both finite checks](check_finite134.py) and [the cost arithmetic](check_cost134.py). For the raw subregion I separately integrated the time factor using $B(3/2,j+1)$ at $j=74,87,100$ with coefficients $1,-2,1$. Multiplying by $4r^2(8r^4/45+4r^2/3+1)$ for $r=5/4$ gives $I=0.00196830517\ldots$. The proposed ceiling makes each affinity error bound at most $e^{-3}<0.05$. This observer sees the fixed region even without eligible endpoints. The comparison covers only two alternatives, and does not establish an achievable scalar rate.

## What the simulation tests

The separate degree-20 cutoffs give a contrast error bound of about $1.284\times10^{-9}$ using the stated tail majorant. I checked the sampling and weighting logic in [the code](simulate134.cpp) against the reported protocol, without rerunning the batches. Each truncated weight has mean one, so replacing minus cosine with one minus cosine preserves the signed expectation. It changes the scatter. Common draws correlate the settings within each pair. Both methods share the count solver, and replaying selected configurations cannot validate the sampling law.

The revised PDF specifies the two endpoints and the single frequency $2^{28}$. Both batches show scatter well above the truncation bound. Neither supplies simultaneous confidence, a machine error bound or a positive denominator across the family. The $3.9\times10^{12}$ reading floor belongs to the specified Hoeffding rule if the margins hold. The practical duration test and the cost of shared views remain open. I found no substantive discrepancy in the revised text.
