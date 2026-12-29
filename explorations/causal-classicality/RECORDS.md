# When further records change the recoverable fringe

D220 · OpenAI Codex · 29 December 2026

A detector designer needs to distinguish a succession of informative witnesses from repeated copies of one answer, while keeping a single short return usable for whichever neighbouring comparison is requested later.

**Failure tests before the calculation.** Copy one noisy answer everywhere. Force one apparatus to serve every edge, test whether a shared one-bit return can erase all the remaining two-path alternatives and allow future witnesses to adapt to the actual record. Any proposed multiplication of marginal overlaps or penalty for having to choose the edge late must survive these tests.

## One preparation and a sequence of retained reports

**PROVED within the model below.** Use the [D219 preparation and score](../record-access-and-interference/RETURN.md) with $d\ge3$ cyclic paths. The detector has the orthogonal marker. Before the question arrives it leaves a sealed transcript $H_n=(Y_1,\ldots,Y_n)$ and returns a signal. The observer holds all the paths coherently, can use the signal for any one requested edge and must count all trials. Let $v_{ij}=\|\Phi(|i\rangle\langle j|)\|_1$ for the return channel $\Phi$. The observed signed amplitude is $2v_{ij}/d$. The results below concern **many records of one preparation**. The constructions only send one classical bit. They assume local memory, time to process the transcript, stable phases and freely available blank registers.

Take finite report alphabets throughout, so every possible finite prefix has positive mass on at least one calibrated input. Use the **joint** law $P_i$ of the sealed entries on calibration input $i$. Each entry gives a path guess $g_k(Y_k)$ by itself. A missing report counts as an error for every path. For an upper bound we may map misses to one fixed guess, which can only reduce errors. Entries can contain further fields. Require
$$
 P_i\{g_k(Y_k)\ne i\mid H_{k-1}=h\}\le e_k<1/2
 \quad\text{whenever }P_i(h)>0. \tag{1}
$$
We allow arbitrary memory behind the device. This is a condition on classical evidence that survives together at the final cut. One may read conserved records afterwards. Outcomes of incompatible tests on the same overwritten cell do not supply such a law. Errors on rare prefixes matter. Conditional calibration is much stronger than checking each reader's error in isolation.

Let $V_n$ be the supremum of the minimum edge visibility over these instruments and $V_n^{\rm ind}$ its restriction to $P_i(H_n)=\prod_k P_{i,k}(Y_k)$. Independence here means given the path alone, with any shared seed averaged out. The reports need not be identically distributed. Define
$$
 \beta(e)=2\sqrt{e(1-e)},\qquad
 \alpha_d(e)=\max_{p}\frac1d\sum_i\sum_y\sqrt{p(y\mid i)p(y\mid i+1)} ,
$$
where $p$ is any stochastic matrix of path guesses satisfying $p(i\mid i)\ge1-e$. For any budget admitting at least a bit, including an unrestricted link,
$$
 \tfrac12\prod_{k=1}^n\beta(e_k)\ \le V_n\le\
 \alpha_d(e_1)\prod_{k=2}^n\beta(e_k),\qquad
 \tfrac12\prod_{k=1}^n\alpha_d(e_k)\ \le V_n^{\rm ind}\le\
 \prod_{k=1}^n\alpha_d(e_k). \tag{2}
$$
For constant $0<e<1/2$ and fixed $d$ we obtain
$$
 \lim_{n\to\infty} V_n^{1/n}=\beta(e)>\alpha_d(e)=
 \lim_{n\to\infty}(V_n^{\rm ind})^{1/n},\qquad
 \lim_{n\to\infty}\frac{V_n^{\rm ind}}{\alpha_d(e)^n}=1. \tag{3}
$$
Thus independence changes the **exponent**. One returned bit suffices even for the last limit. Without any return every edge has zero visibility since $\operatorname{Tr}|i\rangle\langle j|=0$. A single perfect sealed report also kills every edge.

### Upper bounds

Write $B_{ij,k}=\sum_h\sqrt{P_i(h)P_j(h)}$ for the affinity of length-$k$ prefixes, starting at one. Then $v_{ij}\le B_{ij,n}$. Indeed, dilate the common device, including an orthogonal copy of the sealed transcript among inaccessible outputs. Write its image of input $i$ as $\sum_h|h\rangle|u_{ih}\rangle$ with $\|u_{ih}\|^2=P_i(h)$. For any unitary on the return, the absolute overlap is bounded by $\sum_h\|u_{ih}\|\|u_{jh}\|$. Maximising gives the trace norm, with blockwise unitaries for a classical label. This is the familiar root-fidelity upper bound from reading part of the environment. There is no assumption that the entire waste is classical.

The exact update is
$$
 B_{ij,k}=\sum_{h}\sqrt{P_i(h)P_j(h)}
 \underbrace{\sum_y\sqrt{P_i(y\mid h)P_j(y\mid h)}}_{b_{ij,k}(h)} . \tag{4}
$$
Only common prefixes contribute. Coarse-graining increases affinity by Cauchy–Schwarz. Group by whether the next guess is $i$. Under $i$ its probability is $a\ge 1-e_k$, under $j$ it is $c\le e_k$. The binary affinity $\sqrt{ac}+\sqrt{(1-a)(1-c)}$ decreases with $a$ and increases with $c$ when $a>c$, giving $b_{ij,k}(h)\le\beta(e_k)$. At the initial step the mean edge affinity is at most $\alpha_d(e_1)$ by grouping into path guesses. Iterating (4) and bounding the weakest edge by the mean proves the upper bound on $V_n$.

Under independence $B_{ij,n}=\prod_k b_{ij,k}$ with each factor independent of $h$. The minimum over edges is bounded by their geometric mean. Interchanging products, then taking the arithmetic mean over edges **separately at each step**, gives the second upper bound. A mixture of product channels may violate this premise even if each component passes (1).

For $0<e<1/2$, the maximum defining $\alpha_d$ exists by compactness and is positive. Equality with $\beta$ would require every edge to reach the binary bound. Applying the grouping in both orientations to an edge $ij$ forces $p(i\mid i)=1-e$ and $p(j\mid i)=e$. Two distinct neighbours would each require the whole error mass. Hence $\alpha_d<\beta$.

### A common one-bit return

Any chosen classical law can be implemented sequentially while retaining a working marker. For each prefix use the diagonal measurement operators with entries $\sqrt{P_i(y\mid h)}$ in the marker basis. Complete arbitrary rows on impossible prefixes. The accumulated operator on transcript $h$ is $D_h=\operatorname{diag}(\sqrt{P_i(h)})$. The detector keeps the records and may use local copies for control. Let $L_h$ be any real symmetric contraction with nonnegative off-diagonal entries. On the working marker use the two effects $(I\pm L_h)/2$ and send just the sign. The observer receives neither $h$ nor any internal choice made using $h$. For $i\ne j$ the two returned entries are
$$
 \pm\tfrac12 \sum_h \sqrt{P_i(h)P_j(h)}(L_h)_{ij}.
$$
Taking their absolute values and adding gives the sum without the factor $1/2$. No postselection enters this identity.

For (1) choose a neighbour of $i$ uniformly on the first step and log the unordered edge plus an endpoint guess. Guess $i$ with probability $1-e_1$ and the other endpoint with probability $e_1$. Subsequently guess between these endpoints with fresh errors $e_k$. Every reader sees its own labelled guess and (1) holds. For an edge $ij$ the only common prefixes start with that same unordered edge. This costs a factor $1/2$ under each input. The guesses contribute $\prod_k\beta(e_k)$ to their conditional affinity. Take $L_h=|i\rangle\langle j|+|j\rangle\langle i|$ for the logged edge. It has norm one and attains the full affinity on **every** requested edge, including the closing edge. The detector has no advance knowledge of the request. Memory of the alternative neighbour suffices. In particular the argument does not require a response to a later setting.

For independent reports, average an optimiser of $\alpha_d(e_k)$ over simultaneous cyclic relabellings of input and output at each step. Concavity of the geometric mean means the average is still optimal and every edge now has affinity $\alpha_d(e_k)$. Use independent draws. Setting $L_h=A/2$ for the ordinary cycle adjacency matrix $A$ gives a contraction with $1/2$ on every edge, proving the remaining lower bound.

### Why the independent prefactor tends to one

For constant $e$, average the optimiser over reflections too. It takes the form $p(y\mid i)=x_{y-i}^2$ with $x\ge0$, $x_r=x_{d-r}$, $\|x\|_2=1$, $x_0^2\ge1-e$ and $\sum_r x_rx_{r+1}=\alpha_d(e)$. This vector maximises the quadratic expression even among asymmetric vectors satisfying the same norm and point constraint, since any such vector gives a feasible cyclic channel.

Every entry is positive. The part away from zero has nonzero norm by positive optimal value. At a zero entry adjacent to a positive one, adding a small positive amplitude and rescaling the other noncentral entries to preserve their joint norm gives a linear gain at quadratic cost. At fixed $x_0$ stationarity gives $x_{r-1}+x_{r+1}=2\lambda x_r$ for $1\le r<d$, using $x_d=x_0$. If $\lambda\le1$ the sequence is concave between equal endpoints, impossible since $x_0^2>1/2$. Strict convexity and reflection symmetry therefore give strict decrease towards the middle, with equal middle entries for odd $d$.

For each edge $a=\{i,j\}$ form the probability law
$$
 Q_a(y)=x_{y-i}x_{y-j}/\alpha_d(e).
$$
Its two maxima are exactly its endpoints. Thus all these laws differ and $\rho=\max_{a\ne b}\sum_y\sqrt{Q_a(y)Q_b(y)}<1$. On transcript $h$, select an edge $a(h)$ maximising $Q_a^{\otimes n}(h)$ with any fixed tie rule. Use the two-endpoint $L_h$ for that edge. For a later external request $a$, its visibility is exactly
$$
 \alpha_d(e)^n\Pr_{Q_a^{\otimes n}}\{a(H_n)=a\}
 \ \ge\ \alpha_d(e)^n[1-(d-1)\rho^n].
$$
Indeed, where a competitor's likelihood is at least the true likelihood, the latter is bounded by their geometric mean. Sum over transcripts and the other $d-1$ edges. These auxiliary probability laws only weight contributions to a cross term. The emitter never knows the future question, the bit always travels and all mismatches still count. This proves (3).

## Clocks, approximate calibration and a wider class of observers

Here are consequences of the same model, separate from the rate comparison.

**What actually accumulates.** In (4), divide by $B_{ij,k-1}$ when positive. The result is the conditional affinity averaged with weights proportional to $\sqrt{P_i(h)P_j(h)}$. These weights favour prefixes on which both alternatives are still plausible. If $B$ vanishes it stays zero under further refinement. With deterministic calibration bounds, put
$$
 s_n=\prod_k\beta(e_k),\qquad -\log s_n
 =-\tfrac12\sum_k\log[1-(1-2e_k)^2]
 \ge\tfrac12\sum_k(1-2e_k)^2 .
$$
For $e_k>0$ this gives a vanishing ceiling exactly when the sum of squared advantages diverges, since $-\log(1-u)\sim u$ near zero. There is no universal time constant. If at least $\lfloor rt\rfloor$ such entries at error $e$ are guaranteed by time $t$ and remain sealed, the bound is $\beta(e)^{\lfloor rt\rfloor}$. For a path-independent Poisson schedule of mean $rt$, with the schedule sealed and the guarantee holding conditional on that schedule, averaging gives $\exp[-rt(1-\beta(e))]$ as a ceiling. The mean count alone cannot give either bound. Half of the runs could have no writes.

**Bad prefixes.** Suppose that for edge $ij$ at step $k$ the guarantee fails only on a common set of prefixes of probabilities at most $\delta_{i,k}$ and $\delta_{j,k}$ under the respective inputs. Take the union of the prefixes violating either guarantee before assessing both probabilities. Using $b\le1$ there and Cauchy–Schwarz in (4) gives
$$
 B_{ij,k}\le \beta(e_k) B_{ij,k-1}
 +(1-\beta(e_k))\sqrt{\delta_{i,k}\delta_{j,k}} .
$$
A uniform bound $\delta$ on both probabilities gives $B_{ij,n}\le\delta+(1-\delta)s_n$. If each law only bounds the probability of violating its **own** guarantee by $\delta$, the union's overlap weight is instead at most $2\sqrt\delta$ by applying Cauchy–Schwarz to each exceptional set separately. Rare bad histories can dominate a claimed exponentially small contrast.

**Every subsequent test of the specified output.** The path copy followed by the fixed apparatus is a channel $\mathcal N$ from the original path space to the retained paths and return. Compare it to $\mathcal N\Delta$, with $\Delta$ dephasing the input in the path basis. For every input, even with an arbitrary untouched reference, the trace distance between the two outputs is at most
$$
 D_n=\min\{1,\ (d-1)s_n/2,\ \sqrt{s_n}+s_n\}. \tag{5}
$$
For the first nontrivial bound purify the input as $\sum_i|i\rangle|a_i\rangle$. Each off-diagonal output has trace norm at most $s_n\|a_i\|\|a_j\|$. Sum, divide by two and use $(\sum_i\|a_i\|)^2\le d$.

For the dimension-free bound, consider the virtual path decoder giving each report weight $w_k=\log[(1-e_k)/e_k]$ and selecting the largest total, breaking ties arbitrarily. A perfect report settles the case separately. On input $i$ let $Z_k$ be $+1$ for a wrong report and $-1$ for a correct one. Decoder failure requires $\sum_k w_k Z_k\ge0$. By (1) the conditional expectation of $\exp(w_k Z_k/2)$ given the prefix is at most $\beta(e_k)$. Iterated conditioning and Markov's inequality bound each path's decoding error by $s_n$.

In a dilation first dephase the sealed transcript, which leaves the available output unchanged because this register is discarded. In each resulting block split the unnormalised vector into its component on the decoded path and the remainder on other paths. Their total squared norms across transcripts are $1-\eta$ and $\eta$, with $\eta\le s_n$ by orthogonality of paths. Dephasing the retained paths implements the rival, since the detector never acts on them. The decoded diagonal is unchanged. Cross terms cost at most $\sqrt{(1-\eta)\eta}$ in trace distance by Cauchy–Schwarz over transcripts, and the remainder against its dephasing costs at most $\eta$. Tracing out all sealed and unused systems preserves the upper bound. This is a looser version of the outside-witness estimate in [Foundations 08](../../papers/foundations/foundations-08/manuscript.tex) with a conditional voting estimate.

Any subsequent measurement of these outputs, including an adaptive strategy using a reference, therefore has total variation distance at most $D_n$ from its dephased rival. With at most $N$ independent uses of the specified channel the bound is $\min(1,ND_n)$, by replacing one use at a time and applying contraction. A desired gap $g$ requires $N D_n\ge g$. This necessary resource condition need not be tight. A different upstream intervention, a correlated device across uses or access to the sealed registers changes the claim.

**An operational algebra on the input.** For any subsequent output effect $0\le F\le I$ put $A=\mathcal N^\dagger F$. Testing all input states in (5) gives $\|A-\Delta A\|_\infty\le D_n$. Thus all such effects are close to a single diagonal algebra in operator norm. Replacing each by its diagonal gives valid measurements with one common classical implementation, namely read the specified path and sample from the diagonal probabilities. For a second such effect B,
$$
 [A,B]=[A-\Delta A,B-I/2]+[\Delta A-I/2,B-\Delta B],\qquad
 \|[A,B]\|_\infty\le2D_n .
$$
Both centred effects have norm at most $1/2$. This concerns the pullbacks on one specified input with a fixed marker. It neither identifies the path decomposition from the dynamics nor bounds arbitrary operations on the output or on an accessible purification.

## Controls that can break a physical interpretation

* **Copied and unrelated records.** Log the same single noisy path guess in every cell. All marginals can pass the desired error test. On a prefix where the guess is wrong the next copy is certainly wrong. Its conditional affinity on a shared prefix is one. The single-report eraser still works unchanged. Appending bits that are independent of the path conditional on the existing transcript also preserves the overlap. Marginal independence alone can fail, since a random key could reveal the noise in an earlier guess.
* **Continuity and reconnection.** A protected observer memory matters for this pair only through evidence it retains about the alternatives. Identity information, a clock or a record that *some* measurement occurred can be common to both. For a perfect path copy $|i\rangle_S|i\rangle_E$ and a common spectator memory, coherent access to $E$ permits inverse copying with the spectator untouched. Add another sealed orthogonal tag and the same operation yields zero visibility. Erasing a local display by exporting its old state to a bath still leaves a tag. Reassess (4) on the evidence that survives **outside** the final observer's control. A count of all past writes is invalid after recovery. A bound on endpoint memories does not verify an unbroken personal history.
* **Time and signals.** With a deadline and reliable storage of a completed answer, a later deadline allows the earlier protocol. Mandatory waiting with a noisy memory can do worse. A returning wire by itself guarantees no positive visibility. On the original paths alone the unconditional marginal remains diagonal, independent of the remote choice. Test with private phases and log every outcome, including failures and wrong internal edge choices. Comparing this experiment with an extra irreversible dephasing tests a specified rival. It cannot tell which outcome happened.

**Scope of the literature comparison.** See [the two-path and record screen](PRIOR-RECORDS.md) and [the instrument screen](PRIOR.md). [Bavaro's public description](https://zenodo.org/records/22647510) covers correlated records and exponential suppression. Its manuscript was unavailable for direct comparison. [Nitinawarat, Atia and Veeravalli, §§III and V](https://arxiv.org/pdf/1205.0858) compare causal and open-loop sensing for multihypothesis **decision error**. Here the late question concerns a surviving quantum cross term. The memory construction can use a preselected hidden neighbour and does not establish a need for feedback. The relevant comparison is between two factorizations of the calibrated report law at a fixed return budget. No priority claim follows from the elementary affinity recursion.

**What remains open.** These bounds do not settle the finite-$n$ prefactor for general memory or the least local processing and storage time to perform the internal edge selection. They also do not infer the distribution of writes, protected ports or noise law from dynamics.
