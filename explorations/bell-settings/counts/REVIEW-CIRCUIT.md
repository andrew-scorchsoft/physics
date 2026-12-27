# D119 · Does the controlled circuit give both of Bob's effects?

I read [CIRCUIT.md](CIRCUIT.md) and the witness in [SPIN.md](SPIN.md) at `a8c632d`. This is an AI check with the argument in view. No specialist has reviewed it.

**Failure test.** On a joint $+1$ eigenvector of both reflections with $b=+1$, the positive outcome must be certain. Dropping a scalar phase from a controlled unitary can change that probability. Also test noncommuting reflections, both signs of $b$, half-integer counts and both tie rules. Any discrepancy in either effect, including an off-diagonal entry, would invalidate this implementation.

## Phase and polynomial

The circuit passes. The two phase gates together with the scalar can be written using $Q=e^{-i\phi}P=\operatorname{diag}(1,w)$ with $w=e^{-i\pi/3}$, one on either side of the middle reflection. This incorporates the scalar **inside** the controlled operation. In the failure test, using $P$ twice without the scalar leaves a relative phase $e^{i\pi/3}$, giving $\Pr(+)=3/4$ instead of one.

For an independent reduction, $R$ is an involution, so $RQR=I+(w-1)R\Pi_1 R$, with $\Pi_1$ the selector-one projection. Multiplying by $QR$ on the right gives
$$
 (RQRQR)_{00}=C+(w-1)(F^2C+wFCF)
             =C-(w-1)^2 C(I-C^2).
$$
Here $CF=-FC$ follows from $A^2=B^2=I$. Since $-\Re (w-1)^2=1/2$, the Hermitian part is $(3C-C^3)/2$. Substituting $C=(A+bB)/2$ gives precisely the cubic in SPIN, unchanged by transposition on these real axes.

Let $V$ insert the selector in zero. For either readout $h=\pm1$ the output amplitude map is $(V+hUV)/2$. Its adjoint times itself is $(I+hD_b)/2$ by unitarity. This computes the full effects, including for inputs entangled with Alice. Both selector branches contribute. No postselection is needed.

## Numerical cross-check

Run `python check_circuit.py` here. The script builds the target by diagonalising sums of individual Pauli operators. It computes the other side by applying selector Hadamards, basis rotations, integer count signs and phases to every input column, retaining both selector components. Across 48 effects for $n=1,3,4,5,6,7$, the largest Frobenius discrepancy was $2.2\times10^{-14}$ in my run. The test includes a nonzero commutator check and the missing-phase control above. It models the arithmetic by its exact input-output function.

## Cost and scope

For $r=(4k-2n)\bmod 4L$, the cosine is negative exactly when $L<r<3L$. Equality at either boundary uses the chosen tie sign. Rounding the period as specified preserves $nt^4\to16$ and the fixed-mode decay in SPIN. The weak limit assigns zero mass to both ties.

Pad with zero summands to the next power of two. At level $j$ each partial count uses at most $j+1$ bits. Reversible ripple additions into fresh registers, retaining inputs and carries until reversal, cost $O(n\sum_{j\ge1}(j+1)2^{-j})=O(n)$ gates and workspace. For every count assigned a negative sign, compute equality to that integer, apply a phase and undo the comparison. At most $n+1$ comparisons cost $O(n\log n)$ gates in total and reuse $O(\log n)$ scratch bits. The basis changes cost $O(n)$. The extra sign for $b=-1$ acts on the selector-one branch. A constant number of extra controls per elementary gate preserves the bounds under the stated ideal gate assumptions.

This verifies a sufficient $O(n\log n)$ gate budget and $O(n)$ clean workspace. It leaves the depth with local routing and the tolerable physical gate noise open.
