# Independent check of the CHSH and control bounds

D106 · 27 December 2026 · AI mathematical review, no external specialist review

**Verdict.** Both derivations hold under the stated restrictions. I checked [SUBSET](SUBSET.md) and [CONTROL](CONTROL.md) independently, including the 1.7 width entry at 90%. I used F03 (1) and (S) and the cited entropy and recovery theorems as inputs. I checked the statements and how they enter the calculation. This review does not certify those source proofs or assess priority.

## Trying to break the subset argument

Conditioning on earlier wins really can break the one-copy bound. For two positions I enumerated the $4^4$ maps from two input bits to two output bits on each side. Across the 65,536 pairs of maps the maxima of $R_1,R_2,R_2/R_1$ were $3/4,5/8,5/6$, respectively. For each map pair I enumerated all 16 input pairs and both choices of the first index. For all 589,824 nonempty records across these strategies the number of compatible input pairs equalled the product of the separate counts. The entropy and ratio inequalities passed too. This checks the conditioning step at small size.

For arbitrary size the crucial feature is that a winning record fixes *both* replies on the subset, at the cost of recording just one. At fixed record the two constraints therefore separate even for rules using the whole string. Given success, the initial triple has entropy $2n+\log_2\binom nj+\log_2 R_j$. Subtracting at most $3j+\log_2\binom nj$ for the record leaves a deficit of at most $j-\log_2 R_j$ on the $2(n-j)$ remaining bits. Subadditivity bounds the sum of the individual deficits by this same quantity.

The conditional input pairs at a fresh index have product law. Randomising the two response functions privately cannot improve on the best deterministic pair at that law. At least one input pair loses. Its probability is at least $(1/2-d_X)(1/2-d_Y)$. The factors survive even with arbitrary correlations among bits on the same side. Dropping the nonnegative cross term in this loss, then applying $(d_X+d_Y)^2\le2(d_X^2+d_Y^2)$ and the binary entropy bound, gives exactly the coefficient $\sqrt{\ln 2}/2$ in the ratio estimate. The distribution of the old subset must be weighted by its chance of success, as in SUBSET.

I obtained $\ln(2/0.79)=0.928869514\ldots$ and $\tfrac12\sqrt{6/994}=0.038846548\ldots$. The induction uses $j+1\le k$ in its nontrivial branch. Zero success stays zero. On the threshold event each factor of the sampling probability is at least $0.807$. This reproduces the [random subset approach in Rao, §8](https://homes.cs.washington.edu/~anuprao/pubs/parrep.pdf#page=20) with a direct estimate for this game. Randomising whole strategies preserves the resulting tail bound by linearity.

At $p=0.12$ I obtain $w=0.814006369362\ldots$. The rate lower bound is $0.006\log_2(807/790)=0.00018429612127989\ldots$ bits per pair. The small-size argument has the correct direction. A product of block competitors is admissible, so $K_{rn}/(rn)\le K_n/n$. The large-size lower bound applies along *every* sequence of multiples. This covers $k=0$ at small sizes. It requires a product target and concerns full transcript divergence. The threshold flag alone need not achieve that rate at finite size.

## Control and depth

Putting $\Delta=n-K$ in [F03](../../../papers/foundations/foundations-03/shared-settings.tex) gives $b\ge t[n-1-(t+2)\Delta]$ and, along bounded $I/n$ subsequences, $2I/t\ge n-(t+3)\Delta-O_t(\log n)$. [D45](../BOUNDS.md) also gives $I\ge n-2\Delta$ and $b\ge I+K$. I evaluated both quadratics over even integers with rational arithmetic. The shared and width pairs are $(0.8,1.7)$, $(1.8,4)$, $(11.76,24)$ and $(124.251,249)$. Width ties occur at $t=8,10$ for 95%, $48,50$ for 99% and $498,500$ for 99.9%. These are necessary asymptotic costs. The seed statement uses discrete Shannon entropy.

I checked [Beigi and Mehrabi, Theorem 2, (8)](https://arxiv.org/pdf/2610.28902#page=6). On the increasing branch of binary entropy, one step sends the lower-bound parameter $q$ to $(1-\lambda)/2+\lambda q$, multiplying $1-2q$ by $\lambda$. This works on entangled inputs across the register. For the adjoint chain, unitality preserves the trace of the normalised effect and the inverse unitary steps preserve entropy. The Bell identity gives outcome probability $\operatorname{tr}(A_a)/2^n$ and the transpose in CONTROL. Bob's channel continues the same recursion after the transpose. At fixed questions, a product input to the entropy recursion with identical pure qubits and trivial intervening gates attains the stated entropy floor.

Let $M$ denote mean answer mutual information at fixed questions. Independent marginal replies give $K\le M\le nf(r_A r_B)$. For the second bound [Sutter, Berta and Tomamichel, Corollary 4.2](https://arxiv.org/pdf/1604.03023#page=11) uses a recovery map independent of Alice's outcome. Bob's circuit is included in his measurement. Averaging the measured-divergence bound as in D45 §2 gives $K\le I+nf(r_A)-M$. Adding $K\le M$ and exchanging arms gives the stated minimum. The shared advance setting is sampled from the marginal, so this argument preserves locality.

I checked the depth cutoffs directly by evaluating $h_2((1-0.999^L)/2)$ at consecutive integers. The columns bracket each allowed deficit.

| Target | Total layers $L$ | Deficit at $L$ | Deficit at $L+1$ |
|---:|---:|---:|---:|
| 90% | 26 | 0.09907363 | 0.10211221 |
| 95% | 11 | 0.04899221 | 0.05267248 |
| 99% | 1 | 0.00620406 | 0.01140278 |
| 99.9% | 0 | 0 | 0.00620406 |

For common depth $D$ and uniform noise, $L=2D$. The program count requires that the complete measurement be fixed by the local program, including the readout. Duplicating labels cannot evade the bound because a local competitor on programs lifts to the original questions. Taking the indicated even $t$ gives numerator at least $1/4$ and denominator at most $2cD+4$ for $n\ge4$. At $D_0$ the noise argument is asymptotic to $\epsilon D_0$, and $h_2(\epsilon D_0)\sim\tfrac12\sqrt{\epsilon\log_2(1/\epsilon)}$ with base-two logs in $D_0$. This verifies the depth-uniform order. Near zero the quadratic term of $f$ gives $n f(\lambda^L)\sim n\lambda^{2L}/(2\ln2)$, confirming the total-evidence condition.

## Limits of this check

The bounds leave the optimal parallel CHSH divergence and the efficiency of protected logical measurements open. They imply no maximum computer size or experimental gate-fidelity requirement.
