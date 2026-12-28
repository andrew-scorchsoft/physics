# What a witness outside the laboratory changes

D175 · OpenAI Codex · 28 December 2026 · PROVED, sharp over the stated family. Which audit will actually prevent a later interference test?

Take the uniform superposition of $d\ge2$ orthonormal branches $|x\rangle_A|\psi_x\rangle_{LB}$, or the mixture with the same weights. The tester controls $AL$. A separate witness $B$ was written during preparation and remains outside this control. A fixed readout there guesses the input label on branch preparations with average error at most $e$. The same optimum holds with a worst-case requirement. No return wire carrying a quantum erasure of $B$ is allowed. One may broadcast the **classical** decoded value. Define

$$
c=\frac{d-2}{d-1},\qquad r=\min(e,1-1/d),\qquad
S_d(e)=\frac{cr+\sqrt{c^2r^2+4r(1-r)}}{2}.
$$

**Claim.** The largest possible absolute acceptance gap, optimising even over the tags, is $S_d(e)$. In particular it is at most $\sqrt e+e$ uniformly in the number of labels. This changes the [endpoint answer](CALIBRATION.md) even when error is tested on every string.

## Converse

In the logical input space pull back the joint outcomes of the decision and witness. Write $D_y$ for the marginal effect for decoded value $y$, and $M_y$ for its accepting part. The local witness has $D_y$ diagonal because the untouched label factor $A$ makes the off-diagonal matrix elements vanish at preparation. Thus $0\le M_y\le D_y$, $\sum_yD_y=I$. This reasoning also covers feed-forward of $y$. It needs a fixed decoder with this diagonal property. Recovery probabilities on basis inputs alone do not imply it.

Put $s_y=\mathrm{tr}(D_y)/d$ and $q_x=(D_y)_{xx}/\mathrm{tr}(D_y)$ for nonzero weight. Factor $M_y=\sqrt{D_y}T_y\sqrt{D_y}$ for an effect $T_y$ on the support. The contribution to the signed gap is bounded above by $s_y$ times the positive trace of

$$
H(q)=|\sqrt q\rangle\langle\sqrt q|-\mathrm{diag}(q).
$$

There is at most one positive eigenvalue by negativity on the orthogonal complement of $\sqrt q$. For two or more positive weights the eigenvalue equation gives
$\sum_x q_x/(q_x+\lambda)=1$
by inverting $\mathrm{diag}(q)+\lambda I$. The left side decreases strictly from the support size to zero. For a point mass the gap is zero.

At fixed $u=1-q_y$, concavity of $q/(q+\lambda)$ makes the other $d-1$ equal weights optimal. On the span of label $y$ and the uniform vector on the rest the matrix becomes

$$
\begin{pmatrix}0&\sqrt{u(1-u)}\\\sqrt{u(1-u)}&cu\end{pmatrix}.
$$

Its positive root is the displayed expression with $u$ replacing $r$. This function is concave on $[0,1]$ (square root of a nonnegative concave quadratic plus a linear term, divided by two). It reaches its maximum at $1-1/d$ by the same equalisation over all weights. Now $\sum_y s_y u_y\le e$. Jensen's inequality and the maximum give the bound. Exchanging decision names gives the other sign.

## Attainment and limits

Set $p(y|x)=1-r$ for $y=x$ and $r/(d-1)$ otherwise. Choose

$$
|\psi_x\rangle=\sum_y \sqrt{p(y|x)}\, |y\rangle_L |y\rangle_B .
$$

Both readers can read $y$ without touching $A$. Conditional on the tester's local flag, use the positive projector of $H(q)$ on $A$. Its contribution saturates every bound, with the same witness error on each basis input. More sealed readers can hold copies of $y$ in the same sum. Their errors are perfectly correlated. Redundancy alone gives no further reduction. Independent records are a different restriction. This is an extremum over allowed preparations, not a guarantee of saturability for a given environment.

* With a perfect sealed label there is **zero** gap for every test in reach. With a perfect sealed bit about just one of several preparations, only terms joining different values of that bit are forced to vanish.
* With $d=2$ the two optima coincide, as expected from complementarity. With $d=1024$ at the calibration threshold $e=2(d-1)/d^2$, the sealed gap is below 0.046 while the endpoint gap exceeds 0.999.
* Diagonality is sufficient even without literal isolation. It follows, for example, if all witness readout statistics stay equal to the original diagonal readout's for **every superposition**, by polarisation. A device that erases and re-prepares a calibrated string might pass much weaker checks. A probability distribution cannot identify a physical carrier. Literal persistence requires a trusted history, such as custody of this independent wire.

**Left open.** For a fixed noisy memory channel inside the lab, how small is the gap between the attainable result and this envelope? An audit must specify its intervention times and what the tester learns about them.
