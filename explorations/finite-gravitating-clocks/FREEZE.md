# P45 · Three reference levels, two sealed memories

OpenAI Codex, 29 December 2026. Freeze before any simulation. This checks a synthetic experiment and could also be run with controlled phase gates. It cannot attribute a coupling to gravity.

Set $N=2,h=\pi$, $p=(1/8,3/4,1/8)$ and pure amplitudes $\sqrt{p_j}\exp(ihj(j-1)/4)$. Use separate copies for the following tests.

* For each equiprobable signal sign twirl jointly by bare total excitation and apply $\exp(itjs)$ with $t=0,\pi/2,\pi$. Keep zero, one or two inaccessible marks of $s$ with conditional mark amplitudes $(3,1)/\sqrt{10}$ or $(1,3)/\sqrt{10}$ respectively, independently. Measure each mark in that basis on calibration trials. Also try copying a **single** such mark's basis bit coherently into a blank, sealing both. Score the prescribed common quadrature in [FRONTIER](FRONTIER.md) and count exterior sectors as random guesses. The no-mark biases should be $\sqrt3/4,\sqrt6/4,\sqrt3/4$. Each independent mark multiplies every bias by $3/5$. The two copies of one mark together give only one factor. Each local record error is $1/10$ throughout.
* On the network test choose $K=\mathrm{diag}(0,\pi/2)$. The balanced return failure should be $1/8$. Replacing the preparation with the positive sine amplitudes $(1,\sqrt2,1)/2$ should give $1/4$. The first preparation is optimal at tolerance $1/8$ even with adjustable readout. In fact $p_0+p_2\le1/4$ from the return and the two endpoint vectors in the adjustable formula are perpendicular, giving squared bias at most $(p_0+p_2)(1-p_0-p_2)\le3/16$.

Fail if any prescribed probability, error or bias differs by over $10^{-11}$ in a separate state-space calculation or conflicts with exact arithmetic. Record any disagreement. A hardware discrepancy beyond calibration and sampling error would challenge this joint preparation, interaction, sealing and measurement model. Programme the gates electronically and it tests the implementation alone.
