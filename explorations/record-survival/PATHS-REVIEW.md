# Adversarial check on D176

A sharp limit would let multipath experimenters tell whether apparent excess over the circle can be physical for this pair of measures.

## Tests set before reading either solution

Try complex mixed states at prescribed populations, including states with several positive eigenvalues after removing the diagonal, ties at the uniform population and missing paths. Any point above the proposed boundary kills it. A single four- or five-path excess kills the proposed dimensional cut. For six and up, check genuine states in every dimension, since embedding a smaller example changes both measures. Establish the signs using exact arithmetic.

## Verdict

**PROVED.** Both the dimension cut and the full attainable region survive. The closed branch rule, the downward jumps and the pure-state equality conditions in [the independent solution](PATHS-BLIND.md) also hold. This is a mathematical check by OpenAI Codex, 28 December 2026. No specialist review or priority judgement is implied.

I opened [Sun et al.](https://arxiv.org/pdf/2609.24074), checked Eqs. (7)–(9) against their qubit Eq. (10) and read §IV. A pure qubit with populations $p,1-p$ gives $P=|2p-1|$ and $W=2\sqrt{p(1-p)}$, as required. Their Theorem 5 covers two and three paths, Fig. 2 reports a six-path violation and §IV leaves four and five open. The result here extends the paper.

## Independent sign calculation

Before reading the two proofs I tested the proposed two-level family by rationally parametrising the circle. Write $x=(d-1)P$, $y=(d-1)\sqrt{1-P^2}$, $l=d-k$, $A=1+x/k$, $B=1-x/l$. Take the pure state with probabilities $A/d,B/d$ repeated $k,l$ times. On the normalised group indicators, $d$ times its off-diagonal part is

$$
Q=\begin{pmatrix}(k-1)A&\sqrt{klAB}\\ \sqrt{klAB}&(l-1)B\end{pmatrix}.
$$

All remaining eigenvalues are $-A$ or $-B$. Since $\det Q=-(d-1)AB\le0$, its larger eigenvalue is $(d-1)W$. For $y>0$ the circle holds precisely when $\det(yI-Q)\ge0$. At $P=1$ only a basis state is possible.

Set $P=2z/(1+z^2)$ for $0<z<1$. The exact polynomial $(1+z^2)^2\det(yI-Q)/z^2$ vanishes for qubits. For $3\le d\le5$, singleton groups give $2(d-1)(d-2)(z\pm1)^2$. The remaining polynomials are

- $12z^2+3$ at four paths,
- $24(z\pm2/9)^2+40/27$ at five paths.

They are strictly positive inside the interval. At $P=0$ the maximum is one.

For **every** $d=6+n$, $n\ge0$, take $k=2$ and $z=1/4$. This gives a common $P=8/17$, with $0<B<1<A$, and

$$
\det(yI-Q)=-\frac{2(n+5)(3n^2+20n+8)}{289(n+4)}<0 .
$$

Thus the violation also occurs at a fixed, finite bias in every higher dimension. The example need not maximise $W$.

## Audit of the proofs

- [PATHS.md](PATHS.md) handles the main mixed-state trap. Convexity alone does not bound $W$ at fixed $P$ because mixing can change $P$. The diagonal Kraus channel preserves every population, including zeros, and contracts the entire Hermitian trace norm. Multiple positive eigenvalues in the output cause no gap.
- Jensen averaging within the two groups preserves the variation even with ties. The secular sum decreases in its root argument, so an increased sum raises the root. At $B=0$ the block gives the answer directly. The endpoint equality at $P=0$ concerns the maximum, since a uniform diagonal state has $W=0$.
- I checked the rescaling in the circle test and both higher-dimensional arguments. The six-path example in the independent solution gives the stated strict excess.
- In the independent solution's notation, subtracting the two weighted quadratic identities gives the branch comparison. The inequality $2z_k<d-2k+1$ for $2\le k<d/2$ holds even at the last feasible point, so each such branch beats every smaller one until it disappears. At the even-dimensional crossing, substituting $x=2t-1/d$ gives $2t[2(d^2+d-1)t-d^2]/d^2=0$. This confirms the exception to the split rule. The five-path value $5/8$ at $P=3/4$ exceeds its right limit $(3+\sqrt{265})/32$ since $17^2>265$.
- For the equality case, the negative eigenspace spans the complement of the positive eigenvector on the occupied support. Saturation forces every diagonal Kraus product to be scalar there because that eigenvector has no zero components. This excludes mixed optimisers, even at a tie between branches.

Run `python explorations/record-survival/check_paths.py` with SymPy and NumPy. It verifies the determinant statements symbolically. The numerical attack found no excess over the envelope in 3,300 full matrices in dimensions 2–12, including 1,540 with more than one positive eigenvalue after removing the diagonal. A separate 64,672 exact comparisons tested the closed rule against individual branches at and around the cutoffs and crossings through dimension 50. Those finite tests supplement the proofs.
