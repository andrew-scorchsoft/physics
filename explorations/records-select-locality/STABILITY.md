# Inferring influence when one phase reference is missing

D211 · OpenAI Codex · 29 December 2026. **PROVED for labelled qubits.** An extension of the [independent derivation](BLIND.md). This asks when approximate knowledge of complementary observables can support a bound that stays useful in a large system.

Let the two sets of qubit algebras contain the same labelled Z pointers with one-dimensional joint eigenspaces. After choosing phases and aligning these labels, the algebras of the second description are $W\mathcal A_kW^\dagger$ with $W|x\rangle=w(x)|x\rangle$, $|w|=1$. Define
$$
 d_k=\operatorname{diam}\{w(1_k,r)/w(0_k,r):r\text{ a spectator string}\}
$$
in complex modulus. If the X of the first description is within operator norm $\eta_k$ of a single-site operator in the second, $d_k\le2\eta_k$ by comparing the off-diagonal entries at two spectator settings. This is uniform calibration, not a bound on a mean reading error.

For a fixed physical evolution U write
$$
 C(i,j)=\tfrac12\sup_{\|A_i\|,\|B_j\|\le1}\|[U A_i U^\dagger,B_j]\|
$$
with operators in the respective site algebras. This is the commutator criterion of BLIND, not the replacement distance of [the echo](ECHO.md).

## Local bound

Allow one completely uncalibrated site j. Suppose every evolved input contraction at $i\ne j$ in the first chart is within norm $\tau$ of a contraction on the same region $L$. **No locality assumption is needed on the second chart.** Then
$$
 |C'(i,j)-C(i,j)|\le d_i+\sum_{k\in L\setminus\{j\}}d_k+2\tau. \tag{4}
$$
Use the reverse evolution for the opposite direction. For two calibrated endpoints the simpler $d_i+d_j$ of BLIND suffices. For two missing endpoints even an exact statement can fail.

**Proof.** First replace the twisted input ball by the original one, paying $d_i$. Indeed fixing the spectator phase ratio at one reference setting is a local rotation parametrising the original ball. Only the two off-diagonal entries change, each by at most $d_i$ in absolute value. The factor two in the commutator estimate cancels the normalisation. Approximate each evolved input by the same chosen local contraction in both suprema, paying $2\tau$.

The twisted test at j has off-diagonal entries rotated by its spectator phase ratio. If spectator k flips, the change of that ratio in modulus of the difference is at most $d_k$. This follows by dividing the two k-ratios at opposite j values, using unit modulus. Freeze all spectator bits in $L\setminus\{j\}$ to zero in this ratio, paying the sum in (4) by a telescoping path. Keep the exterior bits arbitrary. The resulting test acts on j with a phase controlled entirely from outside $L\cup\{j\}$. For each exterior sector the input approximation is identical while the test ranges over the entire original j ball, rotated by a fixed phase. The operator norm is the maximum over these sectors. Taking the supremum over tests commutes with that maximum. If j lies outside L both commutators after freezing vanish. This proves (4), including its lower comparison. In particular a possibly large variation of phases far outside the region cannot be substituted for a large local error.

For a circuit of depth $t$ on disjoint pair layers, the forward support has at most $2^t$ sites and $\tau=0$. The volume dependence cannot generally be discarded. Spread a classical source into blank targets by a binary tree of XORs, with m leaves and bounded degree. Give a separate bit j a controlled phase of $\pi/m$ with every leaf in the change of chart. Every calibrated leaf has $d_k\le\pi/m$, and the other calibrated ratios are constant. On the sector where all tree bits except the root were initially zero the product of the phases is $(-1)^{x_j x_{\rm root}}$. Hence the root flip and the pulled-back j flip anticommute on that sector. The contrast rises from zero to one in logarithmic depth. One can give j its own independent writer as in BLIND. This lower example does not require the second description to have bounded-degree dynamics.

## Continuous time, with the graph supplied

Here is a conservative truncation estimate in units $\hbar=1$. In the first chart let H be a finite sum of one- and two-site terms with sum of incident norms at each site at most J. On the graph of the two-site terms use the radius R ball about i. For either time direction one can take
$$
 \tau_R\le 4\sum_{m>R}\frac{(4J|t|)^m}{m!}.
$$

For clarity, the argument is the usual Lieb–Robinson path expansion and conditional expectation. For a unitary B at k let $F_B(X,t)$ be the supremum norm of the commutator of an evolved contraction on X with B. For positive time it is bounded by
$$
 2\,1_{k\in X}+2\sum_{Z:Z\cap X\ne\varnothing}\|h_Z\|\int_0^t F_B(Z,s)\,ds .
$$
Indeed differentiate the commutator. Only terms initially meeting X contribute to the derivative of the evolved input. Jacobi splits off a commutator of the evolving quantity with the sum of those evolved terms, which generates a norm-preserving rotation. The remaining term obeys the displayed estimate. The sign of H is immaterial. Iteration from $X=\{i\}$ sums overlapping paths of supports. The first sum of weights is at most J, subsequent sums at most $2J$ and the tail remainder vanishes by the factorial and $F_B\le2$. A path terminating at k outside the ball has length greater than R. Summing the resulting bounds over k charges at most two endpoints to each path. Averaging the evolved contraction over independent one-qubit unitary conjugations outside the ball gives a contraction supported inside it. The error is bounded by this same sum of commutator bounds, by telescoping the product of those unitaries. This proves the stated estimate with slack.

For degree bounded by a fixed $\Delta$, ball size is at most $1+\sum_{r=1}^R\Delta^r$. At fixed $J|t|$ and any target error, first choose R for the tail, then choose a sufficiently small uniform $\eta$ on the calibrated sites. Both choices are independent of total size. This restores stability in a class with **supplied** propagation constraints. It gives no claim that records induce those constraints. The bound uses a known phase-sensitive locality promise at all but one site, not a procedure for obtaining it from Z alone.

## Theorem 4. Many weak interactions do not spoil short-time stability

The ball estimate loses information on a dense graph. The following stronger result came out of the [independent derivation](CONE-CHECK.md), sections on compression and linear stability. The [fresh check](DENSE-REVIEW.md) specifies the cyclic shift convention and rederives both sides and the constants. [Comparison with prior work](DENSE-PRIOR.md).

Under the labelled qubit hypotheses above assume **only in the first description** a static Hamiltonian with terms on at most two sites and a sum of incident operator norms at most $J$ at each site. There is no bound on the number of neighbours. Leave site $j$ completely uncalibrated and put $\delta=\max_{k\ne j}d_k$. For every finite system, $i\ne j$ and every real $t$, in units $\hbar=1$,
$$
 |C'(i,j)-C(i,j)|\le\min\{1,d_i+7\delta\exp(4J|t|)\}.
$$
This also holds with the endpoints exchanged by reversing the evolution. In particular, if each calibrated X is within $\eta$ in operator norm of acting on that site alone in the second description, the bound is at most $16\eta\exp(4J|t|)$. For a gap $\gamma>16\eta>0$ to be ambiguous one therefore needs
$$
 J|t|\ge\tfrac14\log\big(\gamma/(16\eta)\big).
$$

**Why the size drops out.** Match the input as in (4). The remaining change at j is a rotation controlled by a diagonal unitary V on the other bits. V need not be close to a scalar. But it changes slowly when one bit flips. For any evolved input contraction X the first and second commutators with V have norm at most $e$ and $8e^2$ respectively, where $e=\delta\exp(4J|t|)$. The two estimates follow by differentiating and summing the incident interaction strengths, twice for the second one. A bound on only the first commutator would leave a weaker estimate in this proof.

The full proof replaces the controlled phase by a shift of an auxiliary label. In the shift eigenbasis each sector just rotates the allowed test ball. Compressing with a symmetric cosine profile of width m cancels the first difference of X. The two compression errors enter once as a product. For $e>0$ take $m=\lfloor1/\sqrt e\rfloor$. The three costs are at most $4e$, $\pi e/2$ and $\pi^2 e/8$ in either direction. Their sum is less than $7e$. For zero error take the limit. This auxiliary register is a mathematical device and costs no experimental control.

The tree example uses a sequence of driven layers. It illustrates coherent accumulation over increasing depth. It does not establish optimality of the time dependence for a static generator. The theorem controls a difference of strengths under a calibration promise. In particular it gives no inference of a tiny nonzero edge, of the underlying metric or of a method to obtain the promise from archive readings.
