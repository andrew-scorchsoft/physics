# Even the same pair spectrum can hide a different response

D276 × D277 · OpenAI Codex · [Freeze](BRIDGE-FREEZE.md) · [Direct spectra](bridge.py) · [Integer certificate](certificate.py)

**Decision.** The two-port ambiguity survives a particularly strong extra calibration. An observer can know every one-particle pulse, even with the sensing contact in place, and every zero-field pair energy, yet predict the wrong force on a bound pair. This is a statement about a *local* physical probe. A prescribed rule coupling to total energy would defeat this particular comparison.

## Exactly what is shared

Use two distinguishable hard-core labels in the sector with one of each, or a molecule carrying both. Take the ten-vertex left and right cores of [the repulsive test](WALK.md), without side paths. Join their vertices 5 by one path with l new interior vertices. Name vertex 4 on the first core A and on the second B. Compare LR to RL, keeping the sockets fixed. Use $l=0$ for design and $l=2,4$ for [P69](BRIDGE-FREEZE.md). This is **one unlabelled graph with two inequivalent assignments of the sockets**. In particular the zero-field energy match is intentional.

Use the same conserved local settings w and h as [the dial](FLAGS.md), set to 2 and 1 at every vertex. Supply a dynamical molecular channel at each site. The clamped field term $-u N_A$ counts the labels at the marked socket A only, a molecule there contributing two. The local calibration is a separate gap $1-u$. This source is measurable in the one-label sector. There is no term added solely to a two-body source. This extension retains the dial registers and local two-channel law, drops the auxiliary rotating spin, adds hopping and explicitly chooses a one-body transducer. It tests inference, not the optimality bounds for those spins.

A one-body Hamiltonian is $4I-M/4-u|A\rangle\langle A|$ or the same with gap 6. The simultaneous switch of both cores fixes the ports. It intertwines these matrices for **all u**, even an imposed time-dependent potential at either port. Thus all one-particle data, including marker response, coincide after the devices are installed. The joint Krylov ranks are exactly 20, 22 and 24 by integer arithmetic. For the two longer bridges the independent modular check uses a nonzero minor modulo 101. A pinned clock or a particle injected coherently at both ports does not distinguish them in this sector. The registers are fixed in their common sector throughout.

Subtract the label energy 10. With $C|i\rangle=|ii\rangle$ and $K=-(M\otimes I+I\otimes M)/4$, the relative pair matrix at zero field is
$$
 H=\begin{pmatrix}K-wCC^T & h C\\ h C^T &0\end{pmatrix}.
$$
Reversing the bridge and exchanging the cores carries H to its rival by a permutation that **exchanges** the sockets. Thus every zero-field energy agrees. With field, the eliminated molecule gives
$$
 K-u N_A^{o}-wCC^T+h^2 C(E+2uP_A)^{-1} C^T,
 \qquad P_A=|A\rangle\langle A|.
$$
The open component x has full squared norm $x^T[I+h^2 C(E+2uP_A)^{-2}C^T]x$. The derivative must also include the molecule's two labels. Both scripts keep the full channels. The separated threshold is measured in two independent copies, one label each. A disconnected register baseline is matched and removed. This is a trapped finite-network binding comparison. For a literal dissociation channel take two copies of the *same* device, with conserved copy occupancy. Compare one label in each to both in one with the other empty. There is no claim of a scattering continuum.

## PROVED by finite certificates

For all three lengths the pair lies **more than 0.6 below** the separated threshold and
$$
 Q_{c,LR}-Q_{c,RL}>0.005,\qquad Q_s^{LR}=Q_s^{RL},\qquad B^{LR}=B^{RL}.
$$
Consequently the two binding defects differ by the negative of the indicated charge contrast. A socket-preserving permutation would preserve this expectation and is excluded. Uniform label coupling gives 2 in both states and both devices. Imposed common scaling of the whole Hamiltonian gives equal, correctly counted binding derivatives.

Here is how to audit the inequalities in [certificate.py](certificate.py). Change the sign of the molecular basis and form $T=-4H$ in that basis. T is a symmetric irreducible nonnegative integer matrix. The positive ground vector is unique by Perron–Frobenius. All interval tests below use integers or rational fractions. Floating point only proposes a strictly positive integer vector v. The ratios $(Tv)_i/v_i$ bracket the largest eigenvalue $\rho$ by averaging against the positive eigenvector. Their minimum exceeds 11.2. Applying the upper test to M with $(I+M)^{24}\mathbf 1$ bounds its radius below 4.4. Hence $E_c<-2.8$ and $E_s>-2.2$ in relative units.

Let z be the true positive eigenvector of T, rescaled to the norm of v. Write $f_i=z_i/v_i$ and let $\delta$ be the spread of the ratios. Expanding squares gives
$$
 \sum_{i<j}T_{ij}v_i v_j(f_i-f_j)^2
 =\sum_i z_i^2((Tv)_i/v_i-\rho)\le \delta\|v\|^2 .
$$
Every path between coordinates can be chosen with at most $\dim T-1$ edges, each nonzero weight at least $\min_i v_i^2$ (meaning the square of the smallest component). Cauchy–Schwarz on a path puts the full oscillation of f below $10^{-10}$ by the exact test in the script. Its range contains one between its extrema by equal norms. Thus the two unit vectors differ in norm by at most $10^{-10}$. Each marker has norm 2, so each expectation is within $4\times10^{-10}$ and the contrast within $8\times10^{-10}$. The asserted contrast uses this allowance. A floating-point difference of nearly equal energies alone would not resolve the small right-hand reading.

| Interior sites | B | Pair gap to next level | Separated Q | Bound Q, LR | Bound Q, RL | Charge contrast |
|---:|---:|---:|---:|---:|---:|---:|
| 2 | 1.128291 | 0.004258 | 0.044291 | 0.03479772 | 0.000000178 | 0.03479754 |
| 4 | 1.130602 | 0.004258 | 0.044316 | 0.03479795 | about $5.6\times10^{-11}$ | 0.03479795 |

**NUMERICAL.** The table gives direct diagonalisation, with centred derivatives as a check. The tiny last RL estimate lies below the derivative resolution and the error allowance of the vector certificate. Positivity follows from connectivity. The gap column is numerical. A [further exact test](ATTACK.md) bounds all these gaps above 0.00225 and certifies a contrast above 0.033. Moving the marker along with the relabelling restores equality. The separated derivative matches exactly by the one-particle conjugacy.

## What a distant device can measure

Connect the marked socket and a remote reference to two sites of the *same supplied* Dirichlet scalar spring with $K=64$. Write $G=(64L)^{-1}$ and scale the two port couplings by a common fixed small strength e in canonical units. The energy at fixed fields contains $E_c(e u_A)$ and $1-e u_R$. The isolated finite ground level is simple. Its derivative is $-Q_c$, and its second derivative is finite in a neighbourhood by the gap. At a stationary point $u=G(e Q_c(e u_A),e)$ on these two sites. The uniform bounds $0\le Q_c\le2$ and bounded diagonal of G keep the solution in that neighbourhood for sufficiently small e. The Jacobian is then a contraction and the local curvature correction is smaller than the inverse restricted stiffness. Coercivity gives a minimum. This justifies the weak expansion after relaxation. Subtract both single-source minima. The connected energy is
$$
 -e^2 Q_c G_{AR}+O(e^4)
$$
at fixed separation. The mixed coefficient is reciprocal. Varying the probe or reading the emitted field measures the same slope to this order. Compare the coefficient first, take boundaries away and only then large separation. The $1/(256\pi r)$ kernel here belongs to a three-dimensional material supplied outside the graphs. This argument does not identify the full self-dressed binding energies at finite e or demonstrate equality of nonlinear exchange histories. The linear calibration can include a dynamic field coupled just through the ports, since the one-body intertwiner tensored with the identity still works. A change in active charge is already enough to defeat universal inference.

The [fixed-coupling proof](ATTACK.md) strengthens this expansion. For the same spring and reference and $0<e\le0.01$, the difference of connected energies (RL minus LR) exceeds $0.024 e^2 G_{AR}$, uniformly in the probe separation in a connected pinned box. Self-field corrections are included.

**What stays open.** Can the same ambiguity persist for a homogeneous, independently calibrated microscopic strain coupling with no special socket transducer? The single-marker example leaves that question open.
