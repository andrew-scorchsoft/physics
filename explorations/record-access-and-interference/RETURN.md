# What can a signal from the detector bring back?

D219 · OpenAI Codex · 29 December 2026 · PROVED in a finite channel model

## One preparation, many later questions

Prepare a path register S and a detector E in
$$
 |\Psi_\theta\rangle=d^{-1/2}\sum_{i=0}^{d-1}e^{i\theta_i}|i\rangle_S |i\rangle_E,\qquad d\ge2 .
$$
An ideal path marker made this state by a controlled copy. Assume stable path labels and phase references. Vary the phases privately. The test should track them, ruling out a device that just prepares a known fringe. The rival dephases S in the path basis. Locally the two states of S are both $I/d$. Nobody has to read E for that to happen.

A detector station performs an arbitrary channel $\Phi$ on E **before** learning the requested pair. By the deadline it can return one of M classical labels and a quantum register of dimension q. This means a direct sum of M matrix algebras of size q. A clock signal, loss flag or label carried by silence also counts. Include every outcome. There is no pre-shared entanglement with the reader, side channel, extra copy or input from S. The channel can keep arbitrary inaccessible waste. This is a one-way, single-preparation problem. The reader retains S coherently. Score each externally selected pair across the whole ensemble, without sorting requests by the message or a random seed. The paths and ports, the return channel and its deadline are physical inputs. No spacetime is derived.

For any two paths i,j the observer can now apply a relative unitary to the returned register, controlled by the path and classical label, then interfere just those paths. The other paths are scored as zero in the signed port difference. Define
$$
 B_{ij}=\Phi(|i\rangle\langle j|),\qquad v_{ij}=\|B_{ij}\|_1,\qquad K=Mq^2 .
$$
For one relative unitary U the signed mean is $2/d$ times the real part of $e^{i(\theta_i-\theta_j)}\operatorname{Tr}(U B_{ij})$, up to convention. Maximising the fringe amplitude independently for this question gives **$2v_{ij}/d$** by polar decomposition in each classical block. For the rival it is zero. In particular $v_{ij}$ is a normalised visibility and the underlying probability of reaching that two-path comparison is $2/d$. No trial has been discarded. A known pair admits unit visibility with one classical bit, by measuring the symmetric and antisymmetric tag states for that pair and assigning the orthogonal complement to either result.

For a pure dilation $|i\rangle\mapsto |u_i\rangle$ of the channel, $v_{ij}$ is also the root fidelity of the two states of the inaccessible waste. Indeed maximising the overlap of the two purifications over unitaries on the returned register gives that fidelity. Block diagonal unitaries already attain the maximum because $B_{ij}$ is block diagonal. This standard identity gives $0\le v_{ij}\le1$, with equality at one exactly for identical waste states. For classical returns the score reduces to the known sum of moduli of the off-diagonal entries of the measurement effects. See [the prior work](PRIOR-ACCESS.md) and [the exact source comparisons](PRIOR-CYCLE.md).

## 1. How many different questions can survive?

For each fixed path i,
$$
 \sum_{j=0}^{d-1}v_{ij}^2\le K,\qquad
 \min_{i\ne j}v_{ij}\le \min\{1,\sqrt{(K-1)/(d-1)}\}. \tag{1}
$$
The diagonal contributes one. Thus at most $(K-1)/a^2$ other paths can have visibility at least $a>0$ against any given path.

**Proof.** Write $C_m=[B^m_{ij}]$ for the positive Choi matrix of branch m, where $B^m_{ij}$ is the m block. We have $\sum_m\operatorname{Tr}_Q C_m=I_d$ and $\sum_m\operatorname{Tr}C_m=d$. Also $C_m\le qI$. Indeed an eigenvector of norm one and eigenvalue $\lambda$ contributes a positive reduced operator with trace $\lambda$ and rank at most q, dominated by $I_d$. Thus
$$
 \sum_j v_{ij}^2\le Mq\sum_{m,j}\operatorname{Tr} B^m_{ij} B^m_{ji}
 =Mq\sum_m\operatorname{Tr}(C_m^2)_{ii}
 \le Mq^2\sum_m\operatorname{Tr} B^m_{ii}=K.
$$
The first inequality is Cauchy–Schwarz on the at most Mq singular values. Convexity also permits a public, query-independent random choice of protocol, averaging the scores.

**Which questions can all have perfect answers?** Put edges on exactly those pairs the later observer might request. A single fixed return suffices for unit visibility on each requested edge if and only if every connected component has at most K vertices. Indeed, equality of waste states is transitive, so (1) applies to the whole component. Conversely, encode the component label into the waste and use the following scheme separately within each component. It also proves the perfect threshold for all pairs.

Number the paths in one component by distinct $a<K$, and take $q^2$ orthogonal maximally entangled states $|\beta_r\rangle$ on Q and F. For instance apply the q cyclic shifts and q equally spaced phase ramps to one half of a maximally entangled pair. In the r index use $a\bmod q^2$ and put $s=\lfloor a/q^2\rfloor$. Use the isometry
$$
 |a\rangle \longmapsto \frac1{\sqrt M}\sum_{m=0}^{M-1}
 e^{2\pi i ms/M}|m\rangle_{\rm out}|m\rangle_{\rm waste}|\beta_r\rangle_{QF}. \tag{2}
$$
Orthogonality follows from the Bell states and the Fourier sum. The waste, including F, is independent of a within a component. In fact, conditional on m, a path-controlled inverse on Q and a phase adjustment align the full component coherently, without knowing any input phases. The Bell pair here is created **at the detector**. Only Q travels. This capability does not transmit an arbitrary d-level state through a smaller wire. The observer already holds S.

## 2. The sharp answer for a ring of possible comparisons

Suppose the observer can request any adjacent pair on a cycle of d paths, including the closing edge. This is a graph of **questions**, with no assumed spatial distance. For $1\le K\le d$ write $d=KL+r$, $0\le r<K$. Every return satisfies
$$
 \min_i v_{i,i+1}\le \frac1d\sum_i v_{i,i+1}
 \le \frac{(K-r)\sin(\pi L/d)+r\sin(\pi(L+1)/d)}
 {d\sin(\pi/d)}
 \le \frac{K\sin(\pi/K)}{d\sin(\pi/d)}. \tag{3}
$$
Indices are cyclic. For **every classical return budget** ($q=1$) the middle expression is attained on every edge. For **every hybrid budget with $K\mid d$** both upper bounds are attained on every edge. For $K\ge d$ use (2). The [extension](RING-EXTENSION.md) settles further hybrid budgets. For $K<d$ the middle bound is attained exactly when q divides d. The optimum when q fails to divide d remains open.

**Proof of the bound.** In block m choose a unitary $U_{mi}$ for each edge making $\operatorname{Tr}(U_{mi}B^m_{i,i+1})$ real and maximal. Let
$$
 T_m=\sum_i |i+1\rangle\langle i|\otimes U_{mi},\qquad H_m=(T_m+T_m^\dagger)/2 .
$$
Then $\sum_i v_{i,i+1}=\sum_m\operatorname{Tr}(C_m H_m)$. This choice allows a different interferometer for each later question. No common simultaneous measurement is required.

By changes of basis at the consecutive sites, all but the last weight of the cyclic shift can be set to identity. The last is unitarily equivalent to the product around the cycle. Diagonalise it. Each eigenphase $\alpha$ gives a list of d eigenvalues of $H_m$ of the form $\cos((2\pi j+\alpha)/d)$, $j=0,\ldots,d-1$. There are q lists per classical block.

In these eigenbases the diagonal weights of $C_m$ are in $[0,q]$ and sum globally to d. Replace each slot by q copies of capacity one. The resulting $K=Mq^2$ lists need hold a total weight d. Dropping the partial-trace constraint can only increase the maximum. A linear objective over these slots has an integral maximiser by filling the d largest entries. If a list gets h entries, the top h equally spaced phases nearest zero are consecutive, allowing either tie. Their real sum is at most the modulus of their geometric sum, $\sin(\pi h/d)/\sin(\pi/d)$, including h equal to 0 or d. Concavity balances the integer loads at L and $L+1$. This proves the middle bound. The last follows by concavity again without integrality.

**Classical attainment.** Measure E in the d-point Fourier basis. Report which of M consecutive frequency bins contains the result. Give the bins sizes L or $L+1$ as evenly as possible. The off-diagonal on every adjacent pair in each effect has modulus $\sin(\pi h/d)/(d\sin(\pi/d))$, including the wrap-around. Sum over the bins and choose the appropriate phase offset at readout.

**Hybrid attainment when $d=KL$.** Use (2) with $a=i\bmod K$ and append a further waste state
$$
 |f_i\rangle=L^{-1/2}\sum_{\ell=0}^{L-1} e^{2\pi i\ell i/d}|\ell\rangle .
$$
Inputs with different residues have orthogonal first factors. For the same residue the added states are orthogonal by the L-point Fourier sum. This is an isometry. The new waste state is the old common state tensor $|f_i\rangle\langle f_i|$. Every adjacent root fidelity equals $\sin(\pi/K)/(L\sin(\pi/d))$ including the last-to-first transition. This proves attainment without a free random seed or initial entanglement across the link.

## 3. What the bounds mean

At fixed K and d tending to infinity along multiples of K the cycle optimum approaches $\sin(\pi/K)/(\pi/K)$. This tends to one with deficit $\pi^2/(6K^2)+O(K^{-4})$ as K grows. At the same fixed K some pair among **all** possible questions has visibility tending to zero by (1). Thus high visibility for every neighbouring comparison need not provide high visibility for an arbitrary pair. Conversely perfect visibility on a connected family forces perfect visibility for *all* pairs. The distinction is quantitative and depends on the allowed future comparisons.

Two detector labels can recover a specified fringe completely. For a late choice among eight cyclic neighbours, the best one-bit score is $1/(4\sin(\pi/8))$. A single returned qubit with a controlled readout instead gives $\sin(\pi/4)/(2\sin(\pi/8))$. Both returns allow communication. The original eight-path marginal remains unchanged if the return is ignored.

If a truly inaccessible second orthogonal tag remains, tracing it annihilates all off-diagonals between the corresponding words, even with an unlimited return from the first tag. A phase error on the return can also spoil a fringe. A missing fringe cannot tell these mechanisms apart by itself.

## Scope and errors

The score can be tested with a pair-selected signed observable of norm one, or by logging all ports, the message and the chosen phase. An earlier completed measurement cannot be rerun on a new pair in the same trial. Keeping S coherent until the choice is a substantive resource. Estimating the normalised visibility on actual d-path trials has a statistical cost. At a known aligned phase the signed score has second moment $2/d$, so the variance of the mean after multiplying by $d/2$ is at most $d/(2N)$ on N independent trials. Two quadratures or independent calibration data are needed for unknown offsets. Scanning many pairs needs more trials. An additive TV error $\nu$ on the entire outcome law changes a signed mean by at most $2\nu$ and the corresponding normalised component by at most $d\nu$.

The channel cost counts one return before the choice. A perfect link carrying b classical bits and h qubits by the deadline has $K=2^{b+2h}$ when fully used. A physical implementation also pays for the original d paths, the marker, phase storage, delivery time, setting and controlled readout. The constructions use local Fourier transforms, a labelling isometry and waste in the detector's laboratory. They make no claim about the least circuit depth or the optimum with feedback, pre-shared entanglement, lost storage or cross-trial compression. The bounds are statements about what experiments remain possible. They select no unique actual history.
