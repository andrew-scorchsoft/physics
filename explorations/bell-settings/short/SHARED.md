# The questions must also share superlinear information

D50 · 27 December 2026 · AI-assisted extension to [the main proof](PROOF.md). No specialist review.

Let $I=I_\mu(X;Y)$ be the mutual information of the two questions, in bits. Keep all assumptions and notation from the main proof. **Even unlimited private randomness at each lab cannot compensate for $I=O(n)$.** This concerns the correlation between the settings. The settings remain independent of the devices and of any hidden variable in a local model.

For every even $t\ge2$, put $a=I+1/(e\ln 2)$ and $h=\log_2(e(a+1))$. Then

$$
 E\le 1+h+\frac{2(a+1+h)}{t}+(t+2)(n-E).                 \tag{S}
$$

In particular $I\le Cn$ implies $\limsup E/n\le 1-(1-2C/t)/(t+3)$ for every fixed even $t>2C$. Hence $E=n-o(n)$ requires $I/n\to\infty$. For $n-E=O(\log n)$, $I=\Omega(n^2/\log n)$. To see the last statement, it suffices to treat $I<n^2$, when $h=O(\log n)$. Choose $t$ even just below $n/[4(n-E+1)]$ in (S).

If the setting generators start with a discrete shared seed $S$ and draw independently conditional on it, $I(X;Y)\le H(S)$ by data processing. Thus the same necessary growth applies to that seed. There is no claim that mutual information suffices to synthesise an arbitrary setting law.

## Proof

First suppose the input distribution satisfies $\mu(x,y)\le 2^r \nu_X(x)\nu_Y(y)$ for any fixed pair of probability laws $\nu_X,\nu_Y$. They need not be its marginals.

Use the main proof with $b_t=2+4/t$ throughout, including the powers of the score. Equations (3) through (7) still hold, since no value of $b_t>0$ was required for those steps. The tilted path measure $P$ is invariant under reversal. The reference path starts from Alice's marginal, alternates via Bayes adjoints, and ends on Alice's side for even $t$. The endpoint weight is symmetric, and all edge scores use the original Alice–Bob order. In particular the expectations of $\log F_0$ and $\log F_{t-1}$ agree.

In averaging (5), omit edge zero and count the final edge twice. The left side stays the same. All the bounds by $2D_0+k$ still apply. We only need to reprice the two nonnegative setting terms. Their sum over edges $1,\ldots,t-1$ before doubling the last edge is at most

$$
 I_P(Z;X_1)+2\sum_{i=1}^{t-1} I_P(Z;X_{i+1}|X_i)
$$

by the same telescoping as before. Here $Z=X_0$. Write $D_1=D(P_{Z X_1}\Vert\mu)$. The chain rule against the reference **setting** walk bounds the sum of the forward conditional informations by $D_0-D_1$, since the initial pair costs $D_1$. Also

$$
 I_P(Z;X_1)\le D(P_{Z X_1}\Vert\nu_X\nu_Y)\le D_1+r.
$$

Hence the reweighted sum of the two setting terms is at most $2r+4D_0$, even if the entire cost came from the last edge. Thus (8) holds with $\log m$ replaced by $2r$ and the revised $b_t$. Cancelling as in §5 and taking the optimal score proves

$$
 E\le 1+2r/t+(t+2)(n-M).                              \tag{A}
$$

For a general input law write $\ell(x,y)=\log(\mu(x,y)/(\mu_X(x)\mu_Y(y)))$ on its support and $J=\lfloor\max(0,\ell)\rfloor$. Its mean is at most $a$. Indeed $\mathbb E_\mu\ell=I$ and the negative part has mean at most $1/(e\ln 2)$ by integrating $-u\log u$ for $u=2^\ell<1$ against the product law. Thus $H(J)\le h$ by the geometric comparison in the main proof.

Conditional on class $j$ of probability $p_j>0$, (A) applies with $r_j=j+1+\log(1/p_j)$ and the **original** product law. This is why the comparison laws were arbitrary. The players need not know the class of their actual edge. A local mixture chooses a class independently with weights $p_j$ and follows its conditional local competitor. As in §5 the cost of this comparison is at most $H(J)$. Average (A), use $\sum p_j r_j\le a+1+h$ and $\sum p_j M_j=M\ge E$ to get (S). Refinement and convexity extend the result as in the main proof.

## The uncertainty left over can stay linear

The contrast with **conditional** entropy is sharp to leading order. There are tests with $E=n-o(n)$ in which both $H(X|Y)$ and $H(Y|X)$ are at most $n$. By [D45 §3](../BOUNDS.md) each must also be at least $E$. The construction below uses [F01, Theorem 10](../../../papers/foundations/foundations-01/conspiracy.tex) as an input. The negative result above is independent of F01.

Use the standard edge sampling idea from [Dinitz, Kortsarz and Raz, Lemma 2.1](https://arxiv.org/pdf/1203.0224). Their argument controls all classical labellings at once. Here we sample with replacement and also preserve one fixed quantum strategy.

Write $d=2^n$ and $m=2^d/d$. In F01 each side has $m$ questions, uniform marginally since each coset is a uniform translate. There are $d$ answers per question. Let $v(x,y,a,b)\in[0,1]$ be the conditional probability of acceptance, averaging over the referee's hidden choices. The specified quantum strategy wins with probability $w=1-o(1)$ and the classical optimum $\omega$ is at most $2^{-n+o(n)}$.

Draw $N=md/8$ independent pairs of questions from that law, for $n\ge3$. Fix the resulting list publicly, and use a uniform entry of it as the referee's question pair. Keep $v$ unchanged. The players receive only their questions. Three estimates show that suitable lists exist.

* At any given question the occurrence count is binomial with mean $d/8$. Its probability of reaching $d$ is at most $(e/8)^d$ by the binomial tail bound. A union bound over $2m$ questions gives at most $(2/d)(e/4)^d=o(1)$. Every question that occurs then has at most $d$ possible partners.
* For any fixed local deterministic strategy the $N$ scores are independent in $[0,1]$ with mean at most $\omega$. Set $\tau=64n\max(\omega,1/d)$. The probability their average exceeds $\tau$ is at most $(e\omega/\tau)^{N\tau}\le \exp(-N\tau)$ for large $n$. This follows from exponential Markov and $e^{\lambda v}\le1+v(e^\lambda-1)$ for $\lambda>0$, with the zero-mean case immediate. Since $N\tau\ge8mn$ and there are at most $d^{2m}$ deterministic strategies, the union probability tends to zero. Randomising cannot beat the best deterministic rule.
* The empirical mean success of the fixed quantum strategy is at least $w-1/n$ except with probability at most $n^2/(4N)$ by the variance bound.

Thus both conditional entropies are at most $\log d=n$ and the local optimum is at most $\tau\le2^{-n+o(n)}$. Passing the complete transcript through the same acceptance channel under the quantum and local laws gives $E\ge(w-1/n)\log(1/\tau)-1=n-o(n)$ by binary relative entropy.

This saves uncertainty given the other question. The full questions still come from enormous alphabets. The list is an existence proof and need not be practical to store.

## What remains open

Can a single family approach the minimum shared information cost while keeping both conditional entropies at $n+o(n)$? The sampling argument gives the latter alone.
