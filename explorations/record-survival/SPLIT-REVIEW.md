# Referee check of the optimal split and the jumps

D176 · OpenAI Codex · 28 December 2026

A path count inferred from two scores would be useless if a state with
fewer bright paths could imitate it. I tried to defeat the count with
populations exactly at the uniform threshold, zero populations, competing
splits at their last feasible bias and complex mixtures.

**PROVED.** I found no error in the extensions in [SPLIT.md](SPLIT.md)
using the scores in [PATHS.md](PATHS.md). This is an independent
mathematical check of written arguments. No specialist has checked it.

## A separate way to compare splits

Write $T=x+q$ at a trial $x>0$. Expanding each summand about $q$ with an
exact remainder gives

$$
\sum_i\frac{p_i}{p_i+x}
=\frac1T-\frac{x}{T^2}\sum_i\frac{(p_i-q)^2}{p_i+x}.
$$

For $s>0$, take $k$ entries strictly above $q$ and put all ties in the other group.
Cauchy–Schwarz in each group bounds the final sum below by

$$
\frac{s^2}{kT+s}+\frac{s^2}{(d-k)T-s}.
$$

Both denominators are positive, even at a vanishing lower population.
Equality requires each group to be flat since
$(p-q)/(p+x)$ is strictly increasing. The two denominators sum to $dT$.
Their product is largest for a feasible integer nearest to
$d/2-s/T$. At a candidate root this tests every rival, since each
secular sum decreases in $x$.

At $x=\lambda_k$ for $2\le k\le m$, the centre exceeds $k-1/2$.
Indeed $x\ge 1-1/k$ and $s\le 1-k/d$ give

$$
(d-2k+1)T-2s\ge(d-2k+1)(1-1/k)-t\ge1/d.
$$

Thus no smaller label can tie while $k$ is feasible. Labels above
$d/2$ lose to their reflections since the centre lies below $d/2$.
For $d=2n\ge4$, the centre at $x=\lambda_n$ moves strictly downwards
through $n-1/2$. Substituting $T=2s$ in the secular equation gives
$2(d^2+d-1)s=d^2$ for positive $s$. This also checks $d=4$, where
the switch at $8/19$ precedes the loss of feasibility at $1/2$.
Dimensions two and three need only label one. A point mass gives the
zero root directly.

## Shape, saturation and path counts

- Differentiating the root with the displayed discriminant gives the
  stated second derivative. At the even crossing the sign of
  $\lambda_n'-\lambda_{n-1}'$ is that of $\lambda_n'-2$, strictly
  negative. Losing a winning label at $s_k$ leaves a strict gap by
  the $1/d$ estimate above. For fixed $k$, the surviving branch tends
  to $1-1/(k-1)$ there, even for $k=2$ where both limiting roots vanish.
- On occupied support of size at least two, the pure input's
  off-diagonal matrix has no null space.
  This makes its optimal effect unique. An output effect that saturates
  the contraction must pull back to the positive eigenprojector. Its
  diagonal is fixed by the Schur map. Nonnegative two-by-two principal
  minors then force every correlation modulus to equal one. This
  argument works even if the output has several positive eigenvalues.
  Omitting the zero-population rows is essential for uniqueness.
- During the second stage of the pure-state interpolation the bright
  entries stay at $(1-q)/(k-1)$ and the remaining entries share $q$,
  so none of the latter contributes any excess. The endpoint has
  $d-k+1$ entries equal to $q/(d-k+1)$. Continuity suffices to fill
  the vertical segment, even without proving monotonicity along it.
- With $r$ strict excesses their total population is $rq+s$. Hence
  $s>s_{k+1}$ excludes $r>k$. For $r<k$ the largest achievable score
  is at most $\lambda_{k-1}(s)$ by the split comparison. The strict
  score threshold matters. At $d=5$, $s=3/5$, the pure population
  $(4/5,1/20,1/20,1/20,1/20)$ attains exactly the right limit
  $W=(3+\sqrt{265})/32$ with only one excess. The wall top has two
  occupied paths and $W=5/8$. Permutation symmetry prevents the two
  scores from identifying the bright paths.

**NUMERICAL.** For $5\le d\le12$ I enumerated all nonincreasing
nonnegative integer $d$-tuples of sum $3d$, divided by $3d$ and kept
the strips $s_{k+1}<s\le s_k$, $2\le k\le m$. This gave 9,123
populations, 2,902 with a uniform entry. I used half the sum of singular
values of the full off-diagonal matrix for each pure state and for
the comparison split. Of 866 above the threshold by more than
$10^{-10}$, all had the required count and residual mass, including
261 at a jump. An equal mixture of the positive-amplitude state and
its phase rotation by $e^{2\pi i j/d}$ on path $j$ strictly reduced
the score in every case. Of these mixtures, 202 still passed the count
test. At 21 equally spaced samples on each interpolation stage (840
checks including endpoints) the largest bias discrepancy was below
$3\times10^{-16}$. The proofs above cover the continuum.

## Priority check on the final statement

**KNOWN antecedents.** [Rioul, Fig. 5 and Proposition 3, Eq. (89),
p. 23](https://perso.telecom-paristech.fr/rioul/publis/202306rioul.pdf)
already gives possible jump discontinuities for upper Pinsker bounds.
His $M=d$, $\Delta=s$ and $R=t-s$ put his grid $R=j/M$ at
$s_{j+1}$. Example 19, Eqs. (97)–(98), even gives
$\min(\lfloor d/2\rfloor,\lfloor d(1-s)\rfloor)$ as an optimal
label for collision entropy. This comparison credits the mechanism.
For even $d\ge4$ the collision-entropy choice stays feasible and
optimal to $s=1/2$, whereas the trace-distance choice changes earlier.
Here the secular equation decides exactly which grid points have
strict jumps, their heights and which states attain them.

[Sun et al., Eqs. (7)–(9), Fig. 2, §IV and Appendix A](https://arxiv.org/pdf/2609.24074)
supply the score definitions and secular equation. Their six-path
example concerns the circle. [Chen et al., §I](https://arxiv.org/pdf/1601.06269)
minimise over the reference diagonal in their trace-distance coherence
measure. Here the reference diagonal must equal the state's populations.

I supplemented [FINAL-PRIOR.md](FINAL-PRIOR.md) with searches for
switching and discontinuous boundaries, the source identifier, fixed
uniform reference distributions, sharp Pinsker bounds, collision
entropy, skew triangular discrimination and trace distance to dephasing.
Coverage included arXiv full text, indexed GitHub and Zenodo pages and
recent results since late November 2026. We found no earlier example of
the precise switch and strict jump set for these two scores. This check
cannot exclude unindexed work or a result expressed in different terms.

**Left open.** The count implication assumes ideal scores. Which
restricted measurements can certify that the score is above the
threshold without implementing the full optimal binary test?
