# Removing the restriction on how fast the distance grows

D43 · Supplement to [the fixed experiment](FIXED.md) · 27 December 2026

Use exactly the two cubes, smooth profiles, unit conventions and fixed signed count sequence of FIXED. The one-bend construction also gives, for each fixed $m>0$,

$$
\lim_{\rho\to\infty}\sup_{R\ge4}\sup_{a\in\mathbb R}
\Pr\{|Z_R-a|\le(\rho R)^m\}=0 .
$$

This is a supremum of probabilities for predetermined experiments. It is not a simultaneous statement about scanning over detectors on a single realisation. The fixed-density statement for arbitrary windows is separate in [RECURSIVE](RECURSIVE.md). We give the details that must be uniform in $R$ to apply FIXED.

## 1. Replace the cap width and gap

Continue to write $r=\rho^{1/4}$. Use the same tilted scores, now with

$$
h=\max(r^{-2},1/(r R^{1/4})),\quad
g=h r^{-1/10},\qquad T_0=2r\sqrt R .
$$

The deficit is the sum of four inward distances with coefficients comparable to $1,1,R^{-1/2},R^{-1/2}$, uniformly for $R\ge4$. Thus the volume below deficit $s$ is comparable to $s^2\min(1,s\sqrt R)^2$ for small $s$. Bound each distance separately for the upper estimate and require each summand at most a quarter of the budget for the lower estimate. As $\rho h^2\min(1,h\sqrt R)^2=1$, the mass of a cap of width $Kh$ is between $cK^2$ and $CK^4$ for fixed $K\ge1$ and sufficiently large $r$.

In the two-point insertion integral the mass is at most $C K^8$. The expected number of competitors within score gap $g$ of an inserted point is at most $C_K\rho g h\min(1,h\sqrt R)^2=O_K(r^{-1/10})$ by integrating time first. As in FIXED, discard the vanishing face event. In the caps longitudinal and time deviations from the corners are $O_K(h)$ and transverse deviations are $O_K(\min(1,h\sqrt R))$.

## 2. Compare the two rest frames

Let $B_0$ map the ideal corner rest frame to the lab, a boost along $e_1$ of speed $b_1$ and factor $\Gamma=(R+1)/(2\sqrt R)$. After applying $B_0^{-1}$ to the actual endpoint separation **before dilation**, it differs from $(2\sqrt R,\mathbf0)$ by $O_K(h\sqrt R)$ in each component. Therefore $T=T_0(1+O_K(h))$ and the actual dilated rest frame maps to the lab by translation and $r^{-1}B_0 C$ where $C$ is a boost differing from the identity by $O_K(h)$. This choice of axes fixes the transverse vector $w$ even for a tilted pair.

Take the same box as FIXED §3 at $(T/2,\sqrt{T^2/4-H^2}\,w)$. All its marks lie between the windows in longitudinal position for large $r$. Indeed the midpoint has longitudinal coordinate $R/2+O_K(h)$, the leading transverse offset has zero longitudinal coordinate under $B_0$, and the remaining shifts are $O_K(R(h+H/T))=o(R)$ uniformly. This leaves positive clearance even at $R=4$.

For either step $y$ in the actual dilated rest frame, with the corresponding sign of $w$, the transverse error of $Cy$ relative to the axis $\pm w$ is $O_K(H+hT)$. Its squared proper time is $O(H^2)$ and its large null component along that axis is comparable with $T$. Multiplying the two null components gives the squared proper time plus the squared transverse error. Hence

$$
(Cy)^0\mp w\cdot\mathbf{(Cy)}
 =O_K(H^2/T+h^2 T).
$$

Here the spatial part is understood in the dot product. The original linear score $s_\pm(t,x)=t-n_\pm\cdot x$ satisfies $s_\pm(B_0 z)=(z^0\mp w\cdot\mathbf z)/\Gamma$. The laboratory score consumed by either step is at most

$$
C_K (T^{-1.32}+h^2)=o(g).
$$

Indeed $r\Gamma$ is comparable with $T$, $Th$ is bounded below, $T\ge c r$ and $h\le 1/r$. By monotonicity of these scores the first and last mark (the same point here) exclude every other emitter and receiver on the required rank and gap event.

## 3. All remaining estimates

The one-box volume, tip, separation, child and antichain estimates in FIXED are in unit-density rest coordinates and depend only on $T$ and the fixed sequence. They are uniform since $T\ge cr$. The full windows have time spans bounded by $O(T)$ in this frame since the boost is $O(\sqrt R)$ and the rest-frame separation is $T$. Hence the untruncation error has the same uniform bound as there. Finally $\rho R=O(T^4)$, so the guaranteed slopes still dominate the target powers. First let $r$ grow at fixed $K$, then let $K$ grow. This proves the assertion under the same G13 inputs.

For comparison, [DIRECT](DIRECT.md) and FIXED §5 give recovery by the direct massless link rule when $\rho^{3/2}/R\to\infty$. Use subsequences with $R\to\infty$ or $R$ tending to a finite value in $[4,\infty)$. For this positive pulse the distance-scaled continuum comparison value is bounded away from zero along either type of subsequence. The comparison concerns convergence of the measured signal. It does not assume a common mean for the two propagators.
