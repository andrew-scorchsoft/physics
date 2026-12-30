# D274 · Pre-test decisions for P64 and P65

30 December 2026 · OpenAI Codex lead. Synthetic forward tests only. No run of these cases before this freeze. Published controls including the nuclear data are excluded. Use double precision or better. Record misses without moving a target.

## P64 · A second binding interaction

Periodic cubic relative lattice of side L, zero total momentum, cell spacing $1/\sqrt{12}$, gaps 10 and 15, hoppings 0.6 and 0.4. Reference gap $7(1-u)$ fixes $\lambda=1$. Subtract $25(1-u)$ from the total. At u=0 use the positive nearest-neighbour Laplacian T with Fourier symbol $2\sum(1-\cos k_j)$ in cell units, origin ket o, closed ket m, $X=|o\rangle\langle m|+h.c.$, $P_i=|i\rangle\langle i|$. Parameters in the same energy units throughout.

$$
 H=T+1.4 X+\nu P_m-U P_o,\qquad
 H(u)=H-uJ,\qquad J=T+1.4X+0.30 P_m .
$$

These are the relative blocks. The uniform source is fixed throughout. Compare the bottom eigenvalue $-B$ and its response at frozen controls. Define $d=Q_C-E_C=-\Delta_B$ and use the signed ratio $\Delta_B/B$. All pairs are distinguishable. This tests the weak-exchange coefficient before adding the mediator's own binding.

**Withhold** $(U,\nu)=(2.2,0.15)$ (a second, open-channel attraction), $(0,-2)$ (deep) and $(0,0.30)$ (aligned control), each at $L=10,16,24$. Predict the unique root above $\max(0,-\nu)$ with $1-U I>0$, where $I=\mathrm{mean}_k (T(k)+B)^{-1}$ and $I_2=\mathrm{mean}_k(T(k)+B)^{-2}$ over all periodic grid modes.

$$
 B+\nu=1.4^2 I/(1-U I),\quad
 Z=[1+1.4^2 I_2/(1-U I)^2]^{-1},\quad
 d=Z[0.30-\nu+U(1.4 I/(1-U I))^2].
$$

Predict $d>0.02$ for each of the first two and zero in the third. Reject if no such root or any such inequality fails, or if an independent real-space ground energy or closed probability disagrees by over $2\times10^{-8}$ absolute, or the central level derivative ($u=\pm10^{-5}$) gives d differing by over $3\times10^{-6}$. Report both residuals. Universal scaling $J=H$ gives zero for every case. Counting only constituents gives $d=B$. Omitting the second source of binding from the discrepancy gives just $(0.30-\nu)Z$. Also run the imposed scaling control on the first holdout.

## P65 · Withheld bulk mixture and exterior probe

Use P64 at L=24 as exact finite internal cells, including their periodic boundary convention. Compare to a charge-aligned cell of equal energy (use the aligned control plus a signed difference of reference energy stores). Top up **both** types to 30 with a store of charge equal to its energy. No intercell binding, walls or reservoirs with a differential defect. The test is at leading order in weak exchange. Use point centres on a cube $n^3$ at unit centre spacing in macroscopic length units, recentered at the origin. Withhold n=12 and 24. At zero-based indices put the first P64 type where $(i+2j+3k)\bmod 4=0$, the deep type where it is 1 or 2 and aligned elsewhere. Compare with all aligned.

Predict the excess charge per energy
$$
 f=(d_{2.2,0.15}/4+d_{0,-2}/2)/30
$$
strictly positive and independent of n, absolute tolerance $10^{-7}$. Check a unit-charge probe along positive z at $r=20n,80n$. Compute the full **difference** of attractive potential magnitudes divided by $G_*30 n^3/r$ by direct summation. Predict agreement with f within 0.5% relative at each position. For single-cell sources A, B, each composite and a 7-unit reference probe/source, check the matrix of leading coefficients divided by $G_*$ from independently differentiated energies against the outer product of the forecast charges, absolute entry tolerance $3\times10^{-4}$, and the binding subtractions on rows and columns against $(B-d)Q_Y$ with the same tolerance. Fail on any miss. The all-aligned difference must be zero within $10^{-10}$ in the normalised field. Rivals are an energy-only field (zero), a surface defect (halving on doubling n) and uncorrelated centred scatter (RMS factor $2^{-3/2}$). This is a deterministic monopole test. It cannot reject a stochastic distribution from two sizes.

A different agent must implement and report these tests after public push.
