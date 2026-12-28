# D150 · What can a Bell record tell a finite observer?

Use the two Bell papers to separate an inaccessible measurement from an expensive calculation. First try to invalidate the comparison by changing the target, allowing joint operations between trials or treating an analogue reading as a finite string.

## What survives unlimited classical processing

The target is evidence against a **single local model**, measured by the infimum $K$ of relative entropy in bits, including the settings with their given law. A local model can use unlimited shared randomness independent of those settings. Each trial uses $n$ fresh ideal Bell pairs. Alice gets one centred count plus independent Gaussian error of standard deviation $s$ counts. Keep every trial.

* [F05](../../../papers/foundations/foundations-05/counter.tex) bounds $K$ by $\sqrt{3n}/(12s^2\ln2)$ for arbitrary Bob measurements. So $s/n^{1/4}\to\infty$ erases per-trial evidence.
* At $s=c_0 n^{1/4}$ for fixed $c_0>0$, [F06, Theorem 1](../../../papers/foundations/foundations-06/joint.tex) gives $K\to0$ if Bob's largest block is $o(n)$ and his effects stay positive under partial transposition across every union of blocks. This includes adaptive local operations and classical communication between blocks. At $c_0\le0.05$ a collective measurement instead gives a persistent CHSH gap. The restriction acts when Bob measures. An arbitrary calculation on the resulting record cannot undo it.

For $T$ independent repetitions and any classical test, compare with the product of a near-minimising local model. Relative entropies add. Pinsker's inequality bounds the difference in acceptance probabilities by $\sqrt{T K\ln 2/2}$ in the limit of the infimum. Thus $TK\to0$ precludes reliable discrimination. Larger $T$ needs separate analysis. Joint quantum measurements across trials would change the experiment.

## A finite test

Use F05's cubic observable at $n=14$, period 6, $s=0.09$. Alice measures $x$ or $z$, rounds to the nearest integer, saturates to $[-7,7]$ (four bits) and returns $+1$ for residues $0,1,5$ modulo six and $-1$ otherwise. Bob uses the three controlled reflections of F05 with reversible counting, clean workspace and ideal gates. The general construction needs at most $O(n\log n)$ gates with unrestricted connectivity. Each side returns one bit.

[bell_check.py](bell_check.py) computes the sharp CHSH value in rational arithmetic. On integer $m$, the sign equals $(4\cos(\pi m/3)-(-1)^m)/3$. Expanding the four-factor trace gives 81 terms. A separate calculation groups entries of the Hadamard transform by Hamming distance. Both give

$$S=(9-2^{-14}\operatorname{tr}(ABAB))/4=148883871047/68719476736.$$

An error requires a displacement of at least half a count. The loss over four correlations is at most $16\exp[-1/(8s^2)]$, so $S>2.16654$. For independent uniform settings the CHSH win probability is $1/2+S/8>0.77$ against at most $0.75$ locally. Reject locality at 18,240 or more wins in 24,000 independent trials. Hoeffding bounds each error by $e^{-4.8}<1\%$. A 15-bit win tally suffices with a fixed trial schedule. This budget uses 336,000 ideal pairs.

**Control.** At this same size and noise, separate single-qubit measurements also work if the axes and answers change. Use the [known parity strategy](../../bell-settings/counts/PRIOR.md) with angles $(0,2\theta)$ for Alice and $(\theta,-\theta)$ for Bob in the $xz$ plane, $\cos\theta=99/100$. Multiply the signs on each side, using the parity of Alice's rounded up-count. Independent pairs give $3\cos^{14}\theta-\cos^{14}(3\theta)$ before noise and the same loss bound gives $S>2.33423$. Neither example certifies a minimum block size at 14 pairs.

## Scope of the checks

I read both complete TeX manuscripts at commit 4f7fb58 and checked the relevant PDF passages. I checked F05's coherent-state coupling, trace limit and circuit, then F06's sector reversal, length coupling, corrected inverse moment and Hölder step, entropy conversion, filter and parity arguments and Lemma S. The main bounds survived this reading. **FALSE** in the original F06 §6 was the inference from a growing number of blocks alone. [Revision 2's notes](../../bell-settings/observers/SHALLOW.md#4-entanglement-between-blocks) give the counterexample and corrected argument. The revision also corrects the fixed-basis remark and clarifies the noise range and filter conditioning.

I reran F05's [finite traces](../../bell-settings/counts/check.py) and [48 circuit effects](../../bell-settings/counts/check_circuit.py). I used existing source reviews. I did not re-establish the external Wasserstein estimate, the full separate proofs behind Theorems 2 and 7, the two-halves limit model or the critical constant. This is an AI check of a model calculation. No specialist review or hardware data.

## What remains open

The asymptotic block bound has unevaluated constants. At what finite size and noise can a test exclude a given maximum block size with a specified number of trials?
