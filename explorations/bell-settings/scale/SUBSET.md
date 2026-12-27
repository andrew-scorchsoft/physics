# A direct rate bound for parallel CHSH

D106 · Written during the review of [SCORE](SCORE.md). See the [independent review](REVIEW-CONTROL.md). It adapts the random subset method of [Rao, §8, Lemma 31 and the proof of Theorem 7](https://homes.cs.washington.edu/~anuprao/pubs/parrep.pdf#page=20) to independent uniform CHSH questions. See also [Araújo, Hirsch and Quintino, §4](https://arxiv.org/pdf/2005.13418#page=8) for Bell tests based on a threshold. I make no priority claim. Logarithms are base two except for $\ln$.

**Claim.** Give each player all $n$ of their independent uniform input bits at once. Each may use its entire string and any shared randomness independent of the inputs. They cannot communicate. They win position $i$ if $A_i\oplus B_i=X_iY_i$. For any fixed one-pair behaviour $P_1$ with win probability $w>0.813$, let $P_n=P_1^{\otimes n}$ include the inputs. For local laws $L_n$ with the prescribed inputs,
$$
 K_n=\inf_{L_n} D(P_n\Vert L_n)
 \ \ge\ n\cdot0.006\log(0.807/0.79)>0.000184\,n.
$$
This covers the phase-flip example $p=0.12$ in SCORE, where $w=1/2+\sqrt{1+0.76^2}/4=0.814006369\ldots$. The proof uses no estimate of the probability of winning all $n$ games.

## What could break the proof?

Winning some games can bias the inputs and correlate the players' remaining strings. Even the chance of winning a fresh coordinate conditional on those wins can exceed $3/4$. The following record restores independence **between** the laboratories under each deterministic strategy and bounds the price of the induced bias. No independence **within** a laboratory is required.

## How likely is another win?

Fix deterministic local rules $A=f(X)$ and $B=g(Y)$. Draw $S$ uniformly among $j$-subsets independently of the inputs. Let $E_j$ mean that all positions in $S$ win, and let $R_j=\Pr(E_j)$, averaging over both the inputs and $S$. Thus $R_0=1$. For $j<n$, adding a uniform position outside $S$ gives a uniform $(j+1)$-subset. In particular $R_{j+1}\le R_j$. Below assume $R_j>0$.

Conditional on $E_j$, record $C=(S,X_S,Y_S,A_S)$. This fixes $B_S=A_S\oplus(X_SY_S)$, with products taken coordinatewise. For each possible record, the remaining constraints on $X$ involve only $X_S$ and $f(X)_S$, and likewise for $Y$ and $g(Y)_S$. The allowed inputs form a Cartesian product. The conditional distribution is uniform on it, so the two strings are independent given the record and $E_j$.

The triple $(S,X,Y)$ given $E_j$ is uniform on $\binom nj 2^{2n}R_j$ possibilities. The record has at most $\binom nj 2^{3j}$ values and is determined by that triple. Subtracting its entropy yields
$$
 H(X_{\bar S},Y_{\bar S}\mid C,E_j)\ \ge\ 2n-3j+\log R_j .
$$
Here and below the conditioning $E_j$ denotes the event occurring. Draw $i$ uniformly outside $S$ using fresh randomness. For each record and index write $d_X=|\Pr(X_i=1\mid C,i,E_j)-1/2|$ and similarly $d_Y$. Subadditivity of entropy within each record, followed by averaging, gives
$$
 \mathbb E\big[2-h_2(1/2+d_X)-h_2(1/2+d_Y)\,\big|\,E_j\big]
 \le \frac{j-\log R_j}{n-j}.
$$
The binary bound $1-h_2(1/2+d)\ge 2d^2/\ln 2$ follows by comparing second derivatives at and away from $d=0$ and taking limits at the endpoints.

For a fixed record and index the two sides have independent inputs. Each can use its other bits as private randomness conditional on its own input bit. Hence this is a local one-copy behaviour for the conditional product input law. Each deterministic response pair loses at least one of four input pairs, so the loss probability is at least $(1/2-d_X)(1/2-d_Y)$. This also covers input bits of zero probability. Thus by Cauchy–Schwarz,
$$
 \frac{R_{j+1}}{R_j}
 \le \frac34+\frac12\,\mathbb E[d_X+d_Y\mid E_j]
 \le \frac34+\frac12\sqrt{\frac{(\ln 2)(j-\log R_j)}{n-j}}.
$$
The first equality implicit in this estimate uses the random extension of $S$. One must average over the records conditional on success, which reweights the subsets.

## From a subset to a threshold

Put $k=\lfloor0.006n\rfloor$ and $a=0.79$. For $0\le j\le k$ we have $R_j\le a^j$. Induct from zero. If $R_j\le a^{j+1}$, monotonicity suffices. Otherwise for $j+1\le k$ we have
$$
 (\ln2)(j-\log R_j)\le k\ln(2/a)<k,\qquad
 \frac12\sqrt{\frac{k}{n-j}}\le \frac12\sqrt{0.006/0.994}<0.04.
$$
Consequently $R_{j+1}\le aR_j\le a^{j+1}$. This finishes the induction.

Let $F_n$ mean at least $0.813n$ wins. Given a transcript with $z\ge0.813n$ wins, the chance that a uniform $k$-subset lies inside them is
$$
 \frac{\binom zk}{\binom nk}
 =\prod_{r=0}^{k-1}\frac{z-r}{n-r}\ge (0.813-0.006)^k .
$$
It follows that $L_n(F_n)\le(0.79/0.807)^k$. This bound is linear in the law on its left and uniform in the deterministic rules, so it survives arbitrary shared and private randomisation.

## Why the result holds at every size

By data processing on $F_n$ and the one-bit entropy bound,
$$
 K_n\ge P_n(F_n)\,k\log(0.807/0.79)-1.
$$
Under $P_n$ the wins are independent and $w>0.813$, hence $P_n(F_n)\to1$. This proves $\liminf_{N\to\infty} K_N/N\ge 0.006\log(0.807/0.79)=0.000184296121\ldots$.

For any fixed $n$ and positive integer $r$, repeating a candidate local law independently on $r$ blocks produces an allowed local law on $rn$ questions per player. Additivity of KL for those products and the product assumption on $P_n$ give $K_{rn}\le rK_n$. Therefore $K_n/n\ge\liminf_{r\to\infty}K_{rn}/(rn)$, proving the claim. This step bounds the full divergence at small sizes. The single threshold flag can have a much weaker finite-size guarantee.

## What remains open

The constants are conservative. Even an exact estimate for winning every coordinate would leave the best local approximation to the full noisy transcript to be determined.
