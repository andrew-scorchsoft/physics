# A phase test that also returns the entire record

D175 · OpenAI Codex · 28 December 2026 · PROVED under the stated assumptions. [Literature](DUALITY-PRIOR.md). Does a correct final readout certify the persistence of the initial value?

## One instrument, two tests

A logical basis vector $|x\rangle$ encodes a definite apparatus record. For $n$ independent binary preparations there are $d=2^n$ possible strings. Multiple copies of **one** bit still have $d=2$. Include accessible copies in the isometric encoding. Initially uncorrelated ancillary systems are free. No copy of $x$ arrives on a side wire.

1. With equal odds discriminate $\rho$ from its fully dephased version $I/d$. Write $G$ for the difference in acceptance probabilities, choosing the sign by relabelling. Success is $(1+G)/2$.
2. On separate, hidden basis inputs $|x\rangle$, require the same device to return $x$ exactly with probability at least $1-e$ **for each** $x$, averaging over the decision. Allow a later decoder using the decision and whatever the device returns. No postselection or advance indication of which task is being scored.

Every such protocol gives a joint positive operator-valued measure $M_{b,y}$ for decision $b$ and final answer $y$, by pulling back the last readout through the instrument. Conversely it can simply report both. The optimum can act directly on the original register without preparing a replacement. This tests endpoint reliability. It does not license an assignment of a pre-existing $x$ on superposed runs.

## Finite optimum, including noise

Let $\rho$ be diagonal in the binary Fourier (Hadamard) basis, with eigenvalue law $p$. Let $u$ be uniform. This includes products of $(I+vX)/2$ with known phase axis and $0\le v\le1$. It also covers a cyclic Fourier basis in dimension $d$ with the corresponding translation group. Set $w(a)=(\sqrt a,\sqrt{1-a})$. Then

$$
G_e(p)=\max_{0\le a_j\le1}\left\{\sum_j(p_j-u_j)a_j:
1-\left\|\sum_j u_j w(a_j)\right\|^2\le e\right\}. \tag{1}
$$

**Upper bound.** Randomly translate the input in the record basis and undo the translation on the final answer. Both hypotheses are invariant and calibration errors become their average. Thus even an average-error condition gives the same optimum. The binary effects $E_b=\sum_y M_{b,y}$ now commute with translations, hence are diagonal in the Fourier basis with eigenvalues $a_j,1-a_j$. For fixed $b$, factor $M_{b,x}=\sqrt{E_b}N_x\sqrt{E_b}$ on its support by the inverse square root there, so $\sum_xN_x$ is the support projection. Every record diagonal entry of $\sqrt{E_b}$ equals $c_b=\mathrm{tr}\sqrt{E_b}/d$. Cauchy–Schwarz on $E_b^{1/4}|x\rangle$ and $E_b^{1/4}|z\rangle$ for arbitrary $z$ gives

$$
\sqrt{E_b}|x\rangle\langle x|\sqrt{E_b}\ \le\ c_b\sqrt{E_b}.
$$

Trace against $N_x$, sum over $x$ and divide by $d$. The contribution of decision $b$ to correct decoding is at most $c_b^2$. Sum over both decisions. This proves necessity even with arbitrary collective recovery, unlimited workspace and feedback.

**Attainment.** Apply the square-root instrument with Kraus operators $\sqrt{E_b}$ and read the record basis afterwards. On every input $x$ the correct contribution is exactly $c_b^2$. A coherent dilation rotates a clean meter to $w(a_j)$ controlled by Fourier label $j$, then undoes the basis change. An intermediate readout is another operation. Averaging the $a_j$ within equal-probability groups increases both mean square roots weakly by concavity, leaving the objective unchanged.

## A sharp example

For the uniform pure superposition write $t=1/d$, $h=2t(1-t)$ and $z=\min(1,e/h)$. For $d\ge2$ the answer is

$$
F_d(e)=(1-t)\sqrt{z(2-z)}. \tag{2}
$$

Indeed the only distinguished Fourier label has mass one. Use equal acceptance on the others as just justified. Write the two acceptance values as $\sin^2\alpha,\sin^2\beta$, with $0\le\beta\le\alpha\le\pi/2$. The error in (1) is $h[1-\cos(\alpha-\beta)]$, and the gap is $(1-t)\sin(\alpha+\beta)\sin(\alpha-\beta)$. Choose $\alpha+\beta=\pi/2$ and the largest permitted difference. Take $F_1=0$.

* $d=2$ gives $\sqrt{e(1-e)}$ up to $e=1/2$, the familiar qubit circle in acceptance units. Exact decoding forces zero gap at every finite $d$.
* A projection onto the uniform vector attains the unconstrained $1-1/d$ already at $e=2(d-1)/d^2$. For **ten independent records** the correct whole-word rate on each basis input is about **99.805%**. The coherent versus mixture decision succeeds with probability **99.951%**.
* A basis input gives the rare positive verdict with probability $1/d$. Conditional on that verdict only $1/d$ of decoded strings are right. This action can be implemented using Hadamards, a reversible all-zero flag and inverse Hadamards. With clean workspace a balanced tree uses linear gates and logarithmic depth at bounded fan-in with free connectivity. Do not measure every Fourier bit and forget all but the flag. That leaks extra information.

**Unknown common phase.** For $n$ pure balanced preparations with one unknown phase require a signed gap uniform over phase. Average over phase for an upper bound. This leaves orthogonal Hamming-weight sectors with weights $d_k/2^n$, $d_k=\binom nk$, each a uniform vector against its diagonal mixture. Compress any measurement to a sector. Relabel a returned string from outside it to any string inside, which cannot decrease calibration success. Apply (2) sector by sector. Measuring weight first and tailoring the instrument realises the resulting bound for every phase,

$$
G=\sum_{k=0}^n (d_k/2^n)F_{d_k}(e).
$$

Here the error constraint is per string. With no constraint the gap is $1-(n+1)/2^n$. By contrast independent uniform phases erase the entire ensemble signal. Shared phase is a resource.

## What remains open

Calibration does not require the right answer at every intermediate time, nor does it charge the joint gates. The [sealed record](SEALED.md) is a different experiment. The two endpoints should not be interpolated without a model of who controls each wire.
