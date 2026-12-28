# Foundations 07 manuscript review

28 December 2026. OpenAI Codex, independent manuscript check for D176.
This check asks whether an interferometry researcher could use the proposed
boundary at a specified population bias, especially at a change of maximiser.
A mixed state above the pure bound, a missed split, a spurious equality at
zero population or a mismatch with Sun et al.'s measures would invalidate it.

**Verdict.** The written proofs of Theorems 1–3 and the characterisation of
equality hold under the stated assumptions. I found no unresolved substantive
issue. This is a result about two specific measures and unrestricted tests.
It does not establish a dynamical law or resolve the physical observer problem.
No external specialist has reviewed the paper. I checked the cited sources,
without repeating the broader [priority search](FINAL-PRIOR.md).

## Exact version checked

[Version 1](../../papers/foundations/foundations-07/paths.pdf) and its
[source](../../papers/foundations/foundations-07/paths.tex), identified by SHA-256.

| File | SHA-256 |
| --- | --- |
| paths.tex | `96d6712a4efa947066a3c2c6c7cb75540c32d3c78711f9eb550cfc2a8f66850d` |
| paths.pdf | `ce41becdc955dc1249b67dd4f40e3108fc2380f4f8815e39510d476d56b5664a` |
| diagram.py | `5d813414baf4edf2bc77d7619c3dd5f1d7d130107ef99fd281e600b143d09523` |

## Attempts to break the proof

- **Mixed inputs and empty paths.** A zero population forces its entire row and column to vanish, by the two-by-two principal minors. The identity extension of the correlation matrix is therefore valid. Diagonal Kraus operators give a trace-preserving positive map that fixes the diagonal. The Hermitian trace norm cannot increase. This also handles mixtures with more than one positive off-diagonal eigenvalue, since the one-positive-eigenvalue argument applies only to the pure input.
- **Equality.** On the occupied support of size greater than one, congruence to the all-ones matrix minus the identity rules out zero eigenvalues. Equality at the positive spectral projection forces every Kraus image of the positive eigenvector into its range and every image of the negative eigenspace into its kernel. Consequently all diagonal products $B_i^* B_j$ act by a scalar on the full-support eigenvector and hence on the whole occupied support. Any nonzero restricted $B_i$ is invertible and all the others are proportional to it. A one-path state is already pure.
- **Feasibility and endpoints.** For $0<s<r$ each side of the population split is nonempty. Strict concavity of $p/(x+p)$ extends to $p=0$ for $x>0$, so ties at $q$ cannot hide a better population vector. The two-dimensional block has determinant $-(d-1)ab$ and trace $1-a-b$. At $b=0$ the larger root is $1-1/k$, including zero at $k=1$. This avoids evaluating the secular equation at its singular endpoint. Mixing the optimal state with its diagonal fills the claimed closed interval.
- **Dimension test.** I expanded (3), checked the positive multiplier and the replacement $r-y=s^2/(r+y)$ in (4), and verified the three unordered split bounds in the table. Reversing a split can change the sign of the linear term in $s$ but preserves its Cauchy–Schwarz bound. In the balanced split the limiting expression at zero is $2(d-1)^2-dK$, strictly negative from $d=6$ onwards. The six-path example gives $12\sqrt{76}>104$ as required.
- **Winner and jump.** I checked the sign in (5), the strict comparison against smaller feasible indices and the exact central crossing. On the central branch, imposing $x=2s-q$ leaves $2s[2(d^2+d-1)s/d^2-1]=0$. The nonzero root lies below $1/2$. The winning branch ceases to be feasible strictly *after* the endpoint. For five paths at $P=3/4$ the two values are $5/8$ and $(3+\sqrt{265})/32$. The lower value is also attainable at that bias. It is the right limit of the maximum.

I independently checked the algebra of (3)–(5), the cross multiplication and
the crossing by symbolic factorisation. I then computed trace norms by singular
value decomposition of the full matrices, without using (2) to evaluate them.
For dimensions 2 through 28 I tested every feasible split at each endpoint
$1-i/d$, at the central threshold, at $1/2$ and at offsets of $10^{-5}$ on
each valid side. All 12,201 branch evaluations agreed with the choice in
Theorem 3 to within $10^{-11}$ in half trace norm. A further 2,426 normalised
complex Gaussian Gram matrices, including rank-one inputs and randomly
zeroed rows (NumPy seed 176), satisfied both bounds to within $10^{-10}$.

**Numerical caution.** My first floating-point test placed a two-path support
in dimension five at $s=0.6000000000000001$ and incorrectly rejected $k=2$.
Normalising the populations as exact rational numbers before evaluating the
floor resolves the discrepancy. The jump is genuine, so rounding to the wrong
side produces a finite error. The plotted branches handle the endpoint separately.

## References and presentation

I opened each original and compared its scope and identifiers with the draft.

1. [Sun et al.](https://arxiv.org/pdf/2609.24074), Eqs. (5), (7)–(9), Theorem 5, Fig. 2 and Section IV. Their normalisations and four- and five-path question match. They already reported a six-path violation.
2. [De Vicente and Streltsov](https://arxiv.org/pdf/1511.08346), Theorems 2 and 8 and Corollary 9, give the Schur operation and fixed-diagonal pure precursor.
3. [Cowan and Tumulka](https://arxiv.org/pdf/1307.0810), Theorem 3 and Eqs. (19)–(20), yield the secular equation at equal prior probabilities on occupied paths. The revised reference avoids their Eq. (36), whose expansion on p. 10 repeats the first numerator in the second fraction.
4. [Rioul](https://doi.org/10.3390/e25070978), Lemma 4 and Theorem 6, give the two-level reduction. Proposition 3 identifies possible jump locations, and Example 19, Eq. (97), gives the index $m$ for collision entropy. The manuscript distinguishes the extra switch for the wave score.

I inspected the five rendered pages, the figure generator and the PDF links.
A clean build outside the repository reproduced the final PDF byte for byte.
The revised abstract and graph labels specify the sum of squares, and the
caption distinguishes the attained maximum from its also attainable right
limit. No proof changed during these revisions. Reference [3] wraps across
two lines within the arXiv label, with a working link on both lines.
I found no missing symbols, clipped equations or overlapping labels.
