# D129 · Referee check of the cut recursion

OpenAI Codex, 28 December 2026. The issue for a one-pass detector is whether a growing coherent register can remove an extensive loss of Bell evidence. I tested [the all-cuts bound](ENDPOINT-CHECK.md) against the [common local law](BLOCKS-INDEPENDENT.md). The likely failures were a spurious end charge, changing the comparison when the cut changes, or mistaking an asymptotic spectral estimate for a finite-sample inequality.

## PROVED under the specified memory model

Let $S$ be a subset and $z$ a binary assignment of the tensors on a refined path. Write $\partial z$ for its changes between consecutive sites. The minimum cut cost in bits is
$$
 c(S)=\min_z\bigl\{|S\triangle z|+m|\partial z|\bigr\}.
$$
The path has scalar ends. Even a cut isolating both ends costs nothing there. Every crossed physical index contributes one bit, and each crossed internal index at most $m$. Consequently
$$
 G\ge (2/3)^n\sum_S2^{-c(S)}.
$$
All permutations leave this last sum unchanged. The cuts only bound ranks. The same product of Pauli comparisons works on every question and branch and summing over hidden labels preserves domination. This step would fail if the apparent register excluded coherent data returned by the environment.

Factoring out $2^{-|S|}$ gives exactly the independent $1/3$ law. Write $A,B$ for the two terminally charged maxima. The update is
$$
 A'=\max(A,B+w-m),\qquad B'=\max(A-m,B+w).
$$
Subtracting gives the clipped difference in the note, including equality at either threshold. The initial and final boundaries are free since the initial entries coincide and the terminal answer is $\max(A,B)$. Thus multiplying by $2^{A'-A}$ at each step and by $g$ at the end gives the stated $K^n g$ evaluation. At $m=0$ each step contributes $4/3$ in expectation.

For $m\ge1$ a second check on the endpoint and normalisation uses
$h(x)=(a/2)^x+a^{-x}$. The top boundary requires $h(m+1)\le h(m)$. After multiplying by $2a^{m+1}$ this is precisely
$2(1-a)\le (2-a)2^{-m}a^{2m+1}$.
The left side is $2^{-m}/2$. On the right, $a^{2m}\ge1-m2^{-m}/2\ge3/4$ and $a\ge7/8$ suffice. Reflection gives the other boundary. Since $h$ is convex, its successive differences up to this point are nonpositive. Hence $f(d)/g(d)=h(|d|)\le h(0)=2$. Both geometric terms of $f$ have the stated interior eigenvalue. Positivity then gives $(K^ng)(0)\ge\lambda^n$ without a prefactor. I find no error in
$$
 n-E\ge n\log_2(1+2^{-m}/12).
$$

**Exact arithmetic.** I also computed all $c(S)$ by starting with the array $m|\partial z|$ and sweeping one bit at a time. For each pair differing only there replace $(x,y)$ by $(\min(x,y+1),\min(y,x+1))$ simultaneously. Each sweep minimises over one more assignment bit, paying its Hamming cost. For every $0\le n\le15$ and $0\le m\le8$, $\sum_S 2^{n-c(S)}$ equalled $((3K)^n g)(0)$ and passed the claimed bound by integer cross-multiplication. I checked monotonicity of the rational sequence $h(0),\ldots,h(m+1)$ and the eigenvalue bound for $1\le m\le48$.

## Search after the result

Beyond [the initial screen](COMPUTE-PRIOR.md) and [earlier audit](BLOCKS-AUDIT.md), several apparently distinctive ingredients are **KNOWN**.

* [Quantum Max-flow/Min-cut, Remark 3.4, Corollary 3.7 and Theorem 3.8](https://arxiv.org/pdf/1508.04644) gives the cut bound and even equality for the maximum rank over unrestricted tensor assignments with capacities powers of two. That optimisation does not determine the statistical strength of a complete measurement.
* With spins $2z_i-1$, the maximised score is a random-field Ising chain with coupling $m/2$, fields $w_i/2$ and a spin-independent shift. [Hamasaki and Nishimori, (9)–(11)](https://arxiv.org/pdf/cond-mat/0403038) give exactly the clipping and excess recursions up to scale and where the field is added. They average the ground-state energy. [Allahverdyan and Galstyan, (19)–(23)](https://arxiv.org/pdf/0906.1980) use this finite-state recursion in maximum a posteriori path estimation. The cut sum here needs an exponential moment.
* Conjugating $K$ by the diagonal $R_{dd}=2^{d/2}$ gives $R^{-1}KR$ equal to $\sqrt2/3$ times the adjacency matrix of a path on $2m+1$ vertices with loops of weight $\sqrt2$ at both ends. [The tau matrix analysis, Theorem 3.3](https://arxiv.org/pdf/2008.10554) covers the limiting outliers. [Kirkland and van Bommel, Theorem 6(c)](https://arxiv.org/pdf/2112.02369) already imply $\rho(K)\ge1+(\sqrt2-1)/(3(2^{m+1}-1))$. A bound on the spectral radius alone does not give the required centre entry for every $n$.

I screened web and arXiv full text, indexed GitHub and Zenodo, recent December results and follow-ups by title. Terms included one-pass Bell violations, relative entropy of nonlocality, matrix product measurements, bounded coherent memory, change-point likelihood sums, binary hidden Markov guessing probability, random-field chain energy fluctuations and weighted path spectra. I found no earlier example of this finite Bell evidence bound in those searches. The detector tradeoff remains one-sided. Neither an optimal rate nor an attaining apparatus follows.
