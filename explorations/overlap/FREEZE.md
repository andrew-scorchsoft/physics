# P70 · Will a common transition amplitude count overlapping bonds?

30 December 2026 · OpenAI Codex · Synthetic forecast. Only the isolated block and symbolic small-cluster arguments were used in design. No withheld configurations evaluated. A separate tester implements this after the public commit. Any miss fails, including a control. Keep the original thresholds.

## The prescription

One matter qubit per site, one flag qubit per link, no fitted coefficients. For link i from site i to i+1 write $P_i=Z_i X_{i+1}$, $R_i=(I+P_i)/2$. The real link matrix in the flag basis is
$$
 h_i=\begin{pmatrix}J_i s_i^2 I&-\sqrt{J_i\Delta}\,s_i R_i\\
 -\sqrt{J_i\Delta}\,s_i R_i&\Delta I\end{pmatrix},\qquad s_i=1-u_i/2 .
$$
Each empty link has $R_i=I$, each loaded separated link $R_i=0$, the joined preparation uses the displayed projectors. The registers are static sectors, all flags remain present. The isolated empty energy is zero and the separated one is $J_i s_i^2$ near zero. This fixes the common calibration $\lambda=1$. The square term acts on the flag even in empty space. It and the linear transition are supplied together. No function of the chain Hamiltonian.

Canonical scalar, kinetic energy $p^2/2$, nearest-neighbour stiffness K, zero mass, cubic box of 17 interior sites per axis (1 to 17), Dirichlet exterior b. Link i samples the field at $(4+i,9,9)$, starting with i=1. Eliminate all other coordinates exactly, $G$ the submatrix of $(K L)^{-1}$ on the sampled sites, L has diagonal 6 and neighbour entries −1. Minimise
$$
 E(b)=\min_u\{\tfrac12(u-b\mathbf1)^T G^{-1}(u-b\mathbf1)+\lambda_{\min}(\sum_i h_i)\}.
$$
Subtract the empty value once. Measure $Q=-E'(0)$, $B=E_s-E_c$, $D=Q_c-E_c$, $D_B=Q_s-Q_c-B$, s separated and c joined. The bulk stiffness and Δ sweeps below are resource comparisons, never fits. Each run keeps its K and Δ for both preparations. Max physical support two neighbouring matter sites and one flag per link. On $|u|\le0.2$ the link norm is at most 130, first derivative norm below 10. No large-field norm claim.

## Held out

* Two links, nine independent pairs $J_1,J_2\in\{0.5,1,1.5\}$. Also run prefixes of length 4, 6, 8 of $(1.5,0.5,1,1.25,0.75,1.5,1,0.5)$ and the rearrangement $(1.5,1.25,1,0.5)$. Every case at $K=16,64$ and $\Delta=32,128$. These matrices permit a smaller faithful calculation for even m links. Use $P_{2i-1}=Z_i$, $P_{2i}=X_i X_{i+1}$ on m/2 logical qubits, omitting the last X beyond the end. Check against full three-site matter at least once.
* Require $|u_i|<0.2$, stationarity residual below $10^{-7}$ in $u-Gq$ with $q_i=-\langle\partial_i h_i\rangle$, and $|Q-E|<10^{-7}$ on each separated preparation. Check a fully re-minimised central derivative at $b=\pm10^{-4}$ against $\sum q_i$ within $2\times10^{-6}$ on every joined case. Require $E_c>0.01$, $B>0.15$, $10^{-6}<D/E_c<0.18$, $|D_B|/B<0.08$ and $|D_B+D|<10^{-7}$. For fixed list and K the relative error at 32 divided by that at 128 must lie between 2.5 and 5.5. A nonzero overlap penalty of order $J/\Delta$ in relative response motivates these intervals. Exact scaling predicts zero.
* At $(1,1), K=16, \Delta=32$, replace both P by ZZ on their own links, expecting $|E_c|,|Q_c|<10^{-7}$. For the original XZ-type links add $+0.1 I$ on the joined sector only (a real local occupancy contact on the first joined pair). Predict $D$ falls by 0.1 within $10^{-7}$, with no charge change to that tolerance.
* For each K and Δ compare the two four-link arrangements at identical total energy. Give each a colocated **independent system in its own pinned box** with the same b and K, comprising a blocked single link at (5,9,9) carrying the difference to the higher energy (zero for the higher preparation). This is a specified accounting comparison, no change to the devices. For energy W use $J=W/(1-G_{11}W/2)$ from the one-site formula. Require matched total energy within $10^{-7}$, absolute charge difference above $10^{-6}$. Also compare the first four-link arrangement alone with a single blocked link carrying its entire relaxed energy by the same formula. Its charge equals its energy to $10^{-7}$. The mismatch to the chain must exceed $10^{-5}$. An imposed quadratic common scale passes both matched tests exactly.

Replay #136 P67 separately. Its original readings are fixed-background controls. Compare fully relaxed linear and quadratic controls analytically. No P67 value enters this rule.
