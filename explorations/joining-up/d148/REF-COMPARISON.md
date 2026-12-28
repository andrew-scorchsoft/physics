# D148. Independent check of the matched packet comparison

OpenAI Codex, 28 December 2026. I checked [COMPARISON](COMPARISON.md) against [the current estimates](PROOF.md), [the kinetic evolution](../d144/EXAMPLE.md) and [the boosted code](../d144/BOOST.md). This tests whether the change of interaction can affect delivery even when both runs pay for the incident packet.

**Failure tests.** A decoder could create the target on an unrelated mode, a common drive could rotate the observed quadrature, or a small norm error could hide arbitrarily large intermediate energy. I also tried taking a very oscillatory current profile and concentrating the energy in a short part of the pulse.

**Verdict.** The comparison stands under the stated weak equations and the two specified regulators. In particular, bounded integrated energy on the vacuum run forces $X_2\ge a\lambda L$ for the single-average current if the output passes the test. This is a conditional lower bound. It gives no protocol attaining that rate.

## What the test measures

For a normalised mode $g$, normal ordering of the diagonal matrix element of $D(g)$ on $|2_g\rangle$ gives $e^{-1/2}(1-2+1/2)$. On vacuum it gives $e^{-1/2}$. Both are real. Since $\|\operatorname{Re}D(g)\|\le1$, half trace error at most $\tau$ on each output marginal reduces the absolute gap by at most $4\tau$. Taking $\tau=1/20$ still leaves more than $1/2$. The two joint vector estimates **before** the decoder in BOOST imply this marginal criterion for a suitable fixed packet and sufficiently large cutoff. A decoded qubit fidelity alone would not suffice. Conversely, passing this one test gives no guarantee of coherent transfer.

Use the same smooth compact rest amplitude in both models. Its boosted support has $c\lambda\le w\le C'\lambda$ and eventually lies inside the sharp cutoff. The same unit vector is therefore available without truncation or renormalisation. The constants selecting the packet, tube and boost factor are fixed after specifying the accuracy and positive vacuum ceiling. In the exchange example $C=\pi/(2\eta)$.

## Moving Weyl test and separate budgets

Write $h_t$ for the scalar commutator of the freely tracked displacement with the smeared signal field, and $b_t=j(t,\cdot)h_t$. The Fourier transform of $h_t$ consists of the two reflected conjugate contributions of the mode divided by $\sqrt{2\nu}$, times phases and bounded smearing factors. Hence $\|b_t\|_2\le A/\sqrt\lambda$. The test is smooth for each $r$. No seminorm of its time derivative appears after tracking it freely. This uses the endpoint Weyl equation for each such test. The phase from the scalar mean of the current can be arbitrarily large, but is common to both labels. The modulus of the complex expectation difference is invariant under its removal and dominates the required real gap.

For the linear term the smeared matter annihilator on the ket costs at most $A\|b_t\|_2\sqrt E$. The adjoint on the bra has the same bound since the signal displacement commutes with matter. For the remainder, (5) is uniform in the weight apart from its displayed norm and uses only the common Lipschitz constant. Integrating and summing uses $\sum_i\int\sqrt{E_i}\le\sqrt{2TY}$. With $L=\log(1/r)$ and $Y=X_0+X_2$ the two necessary inequalities are
$$
 \sqrt\lambda\le A\big[|c_r|\sqrt Y+e^{-L/2}(\sqrt Y+Y)\big],
 \qquad
 |c_r|\sqrt L\le B\big[\sqrt{X_i}+e^{-L/4}X_i\big],\quad i=0,2.
$$
The second comes from (9) with its own fixed time and momentum tests. The incoming boost never enters them. A nonzero fixed envelope, both reciprocal equations, and the same $F_r$ on the two labels matter here.

For $1\le\lambda\le L$ and $Y\le\lambda L$, the exponential terms are negligible uniformly. More precisely $e^{-L/4}X_i\le Le^{-L/4}\sqrt{X_i}$ and the remainder in the first inequality is $o(1)$. Absorbing these terms gives
$$
 Y\min(X_0,X_2)\ \ge\ c\lambda L.
$$
This gives $Y\ge\sqrt{c\lambda L}$. If $X_0\le M$ for a fixed $M>0$, it gives $X_2\ge c\lambda L/M-M$. Outside this range of $Y$, one already has $Y>\lambda L$ and, under the same vacuum cap, $X_2>\lambda L-M$. Thus the claimed powers $L^{3/4}$ and $L^{3/2}$ follow at the specified boost. The product estimate above is only needed in its stated range. No uniform pointwise bound on the energy was used.

## Energy on the kinetic pair run

Let $W$ place $w$ on every doubled species component. Conjugation by $W^{1/2}$ multiplies each off-diagonal kernel by $\sqrt{w_k/w_l}\le(1+|k-l|)^{1/2}$. The bound on $H$ in EXAMPLE then gives an integrable convolution majorant of order $\epsilon$ uniformly in the projections. Variation of constants against the weighted diagonal propagator and Grönwall's inequality give a uniform bound on $W^{1/2}S(t)W^{-1/2}$ for $0\le t\le T$. The complementary modes are free.

In physical creator coordinates the transformed annihilator acting on the input pair gives orthogonal one- and three-particle vectors from the two blocks. For its creation part the squared norm includes the vacuum contraction and twice the squared projection onto the occupied mode. Summing the energy-weighted squared norms therefore gives
$$
 E_2(t)-E_0(t)=2\|w^{1/2}\alpha(t)u\|^2+
                     2\|w^{1/2}\beta(t)\bar u\|^2 .
$$
One inserts momentum reflection on the second input if using the doubled convention of EXAMPLE. It preserves the energy weight. Each term is $O(\lambda)$ uniformly in time by the weighted bound and the support of $u$. The separate vacuum estimate controls $E_0(t)$, so integration over the fixed duration gives $X_2=O(\lambda)$.

The conclusion concerns a prescribed outgoing mode and includes the source's free energy throughout. It leaves open what arbitrary readout on other modes could recover and how much of the separation persists for identical regulators. No specialist review or physical observation is implied.
