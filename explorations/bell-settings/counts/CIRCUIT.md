# Implementing Bob's binary measurement

The cubic observable in [SPIN](SPIN.md) need not be diagonalised. This is a small application of the established polynomial transformation method of [Gilyén et al.](https://arxiv.org/pdf/1806.01838), implemented here directly. We count ideal gates, with controlled phases of fixed angles available, all-to-all connectivity and clean local workspace on Bob's side. Alice still uses only the blurred counter.

For Bob's choice of sign $b=\pm1$, set $C=(A+bB)/2$, $F=(A-bB)/2$. Then $C^2+F^2=I$ and $CF=-FC$. All matrices $A,B$ are real symmetric for the $x,z$ axes, so the transpose of the target polynomial is itself. Prepare one selector qubit in zero and use
$$
 R=(H\otimes I)\operatorname{diag}(A,bB)(H\otimes I)
   =\begin{pmatrix}C&F\\F&C\end{pmatrix},
 \qquad P=\operatorname{diag}(e^{i\phi},e^{-i\phi}),\quad\phi=\pi/6,
$$
where $H$ is the Hadamard. The zero-to-zero block of $U=e^{-2i\phi} R P R P R$ is
$$
 C^3+e^{-2i\phi}(CF^2+F^2C)+e^{-4i\phi}FCF
 =C^3+(2e^{-2i\phi}-e^{-4i\phi})C(I-C^2).
$$
Its Hermitian part is $C^3+\tfrac32 C(I-C^2)=(3C-C^3)/2=D_b$ exactly. Use a second qubit in the plus state to control $U$ and measure that qubit in the $X$ basis. The expectation is the real part of the block expectation on any input, so both outcome probabilities are correct. Include the scalar phase on the controlled branch.

Choose an integer period $L$ with $L/(\pi n^{1/4})\to1$ and $t=2\pi/L$. The trace proof is unchanged since $nt^2\to\infty$, $nt^4\to16$ and $\limsup ts\le0.1$ in the stated regime. A basis rotation and a reversible sum of plus bits implement each reflection. For Hamming count $k$ of plus bits use the centred count $k-n/2$, so a comparison of $4k-2n$ modulo $4L$ with $L,3L$ determines the sign, with a fixed tie convention. Apply a sign and reverse the arithmetic and rotation. A balanced binary tree adding pairs of partial counts uses $O(n)$ gates and workspace, since at level $r$ it uses $O(n/2^r)$ additions of $O(r)$ bits. Even a sequential table of $O(n)$ equality checks on the final register uses only $O(n\log n)$ gates. Controlling a constant number of these reflections and rotations preserves this polynomial bound. This does not account for gate errors or geometric routing.

## What remains open

Can this be done reliably with shallow geometrically local circuits?
