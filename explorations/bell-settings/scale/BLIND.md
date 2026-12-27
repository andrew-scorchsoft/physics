# Exact half-overlap with a random Pauli on Bob's side

Independent calculation for D106. I use the question law and classical bound
in [F01, Corollary 7](../../../papers/foundations/foundations-01/conspiracy.tex).
All logarithms are base two except for $\ln$. No specialist has checked this
calculation. It makes no priority claim.

**What would kill the argument?** An unrecorded error could leave structure
in the answers beyond the disagreement pattern, so a small divergence for
that pattern alone would give no upper bound for the full experiment.
Also, a local strategy might predict a shifted pattern far better than it
predicts agreement. The projector calculation below tests the first risk.
A fixed local relabelling tests the second. Finally, the claim that only
the Shannon entropy of the error matters for arbitrary noise fails for a
mixture of two sources with different information rates.

## Full answers and the local comparison

Take $n=2m\ge2$ Bell pairs. The referee draws an ordered pair of maximal
commuting Pauli spaces $x,y$ uniformly subject to $\dim(x\cap y)=m$.
Write $M=x\cap y$. Alice measures $x$, Bob measures the transposes of $y$,
and they report the two eigenstate labels $a,b$. Before measurement Bob
suffers a Pauli $E$ with law $p_e$, independent of the questions. Ignore
global phases. The recorded transcript is $(x,y,a,b)$, with no error label.

Write $V=\mathbb F_2^{2n}$ for Pauli labels, $[e,P]$ for the commutation
form and $h_M(e)(P)=[e,P]$ for the resulting element of $M^*$. The product
of the two reported signs on $M$ defines $z\in M^*$ by
$(-1)^{z(P)}=s_a(P)s_b(P)$. Products of the signs cancel the common Pauli
multiplication phases.

For $d=2^n$, a rank-one stabiliser projector is
$A_a=d^{-1}\sum_{P\in x}s_a(P)P$, with $B_b$ defined likewise on $y$.
The identity $\langle\Phi|A\otimes B|\Phi\rangle=d^{-1}\operatorname{tr}(A B^T)$
and Pauli orthogonality give
$$
 \Pr(a,b\mid x,y,e)
   =d^{-2}\sum_{P\in M}s_a(P)s_b(P)(-1)^{[e,P]}
   =2^{m-2n}\mathbf 1\{z=h_M(e)\}.
$$
Each fibre has $2^{2n-m}$ pairs of answers. Put
$q_M(u)=\Pr(h_M(E)=u)$. For the full law $P$ and the local law $U$
of independent uniform answers with the same questions,
$$
 \frac{P}{U}=2^m q_M(z),\qquad
 F:=D(P\Vert U)=m-H(h_M(E)\mid M).
$$

Let $K=\min_L D(P\Vert L)$ over local laws with the prescribed questions.
Write $\omega$ for the actual classical value of the noiseless game and
$C=2^m\omega$, so $1\le C\le6$ by uniform guessing and F01.
For any fixed $e$, Bob can relabel his answer by multiplying the signs on
all of $y$ by $(-1)^{[e,P]}$. This is a legal permutation of his basis
labels, independent of Alice's question. Thus every local law satisfies
$L\{z=h_M(e)\}\le\omega$. For any such $L$,
$$
 \mathbb E_P[L/U]=2^m\sum_e p_e L\{z=h_M(e)\}\le C.
$$
Jensen's inequality applied to $\log(L/U)$ now gives
$$
 \boxed{\max(0,F-\log C)\le K\le F.}
$$
The same result holds for every error law, including a law conditioned on
a subset of error labels fixed independently of the questions.

One can even restrict the local minimisation to the syndrome. Give both
parties a common uniform Pauli $v$ and let them shift their answers by
its commutation signs. For fixed questions the shift map
$v\mapsto(h_x(v),h_y(v))$ has kernel
$(x+y)^\perp=x\cap y$ of dimension $m$. Its image therefore has
$2^{2n-m}$ elements, exactly all shifts preserving $z$. This local random
operation preserves $P$ and makes $L$ uniform within each fibre without
changing its law of $(x,y,z)$. Data processing in both directions yields
$K=\min_L\mathbb E_{x,y}D(q_M\Vert L(z\mid x,y))$.
The admissible syndrome laws here must come from local answers.

## Bounds directly from the error law

Define
$$
 J=\sum_{p_e>0}p_e[m+\log p_e]_+,\qquad
 B=\sum_e p_e\log(1+(2^m-1)p_e).
$$
Call an error heavy if $p_e>2^{-m}$. Let $w$ be their total probability
and $t=1-w$. Then
$$
 \boxed{\max\{0,J-w\log C+t\log t\}\le K\le F\le B\le J+1.}
$$
Use $0\log0=0$. In particular $K\ge J-\log 6-1/(6\mathrm e\ln 2)$
by maximising $-t\log(6t)$, with $\mathrm e$ Euler's number.

For the lower bound, condition on the heavy flag $A$. Write $P_H,P_T$
for the heavy and light conditional transcript laws. The chain rule gives
$$
 D(P\Vert L)=wD(P_H\Vert L)+tD(P_T\Vert L)-I(A;X,Y,a,b).
$$
Bound the mutual information by $h_2(w)$ and drop the light divergence.
The heavy divergence is at least $m-H(E\mid A=1)-\log C$, since the
syndrome is a function of the error and the questions. Multiplication by
$w$ gives $J-w\log w-w\log C$. Subtracting $h_2(w)$ proves the bound,
with empty branches omitted. Dropping the $t\log t$ term without further
argument would be unsafe.

For the upper bound, $M$ is uniform on isotropic $m$-spaces. Indeed the
question law is symplectically invariant, and any isotropic basis extends
to a symplectic basis, so these spaces form one orbit. The same argument
makes all nonzero vectors equivalent. For $e'\ne e$ the chance of a
collision is therefore
$$
 \Pr_M(h_M(e')=h_M(e))
    =\Pr_M(e'-e\in M^\perp)
    =\frac{2^{2n-m}-1}{2^{2n}-1}<2^{-m}.
$$
This counts the nonzero elements of $M^\perp$ and divides by the number
in $V$. Condition on the true error and use concavity of the logarithm,
$$
 F=\sum_e p_e\mathbb E_M\log(2^m q_M(h_M(e)))
 \le \sum_e p_e\log(2^m p_e+1-p_e)=B.
$$
Finally $\log(1+u)\le1+[\log u]_+$ for $u>0$.

**FALSE for arbitrary noise.** The expression $[m-H(E)]_+$ can miss a
linear contribution. Give half the probability to the identity and divide
the rest equally among all nonidentity Paulis. Then
$H(E)=1+\tfrac12\log(4^n-1)>m$, yet $J=(m-1)/2$ and
$K=n/4+O(1)$. The positive part belongs inside the expectation.

## Independent phase flips

Let each pair have a $Z$ error with probability $p$. A fixed Pauli on all
qubits interchanges $p$ and $1-p$ by a local relabelling, so take
$0\le p\le1/2$. For $0<p<1/2$ put
$$
 b=\log((1-p)/p),\qquad a(q)=-\log(1-p)+bq,\qquad
 W\sim\mathrm{Binomial}(n,p).
$$
An individual string of weight $k$ has probability $2^{-na(k/n)}$.
Thus $J=\mathbb E[n(1/2-h_2(p))-b(W-np)]_+$, where $a(p)=h_2(p)$.
The bounded additive errors above and the law of large numbers give
$$
 \boxed{\lim_{n\to\infty,\ n\ \mathrm{even}}K/n=[1/2-h_2(p)]_+.}
$$
Write $p_c$ for the lower root of $h_2(p)=1/2$ (about $0.110028$).

* Below $p_c$, $K=n(1/2-h_2(p))+O(1)$. The positive-part correction to
  the mean is exponentially small because clipping requires a fixed
  upward deviation of $W/n$ from $p$. This follows by applying Markov's
  inequality to $2^{s(W-np)}$ with small fixed $s>0$. For $p=0$ the
  earlier full-law bound gives $m-\log C\le K\le m$ directly.
* At $p_c$ the total evidence still grows. The central limit theorem gives
  $K=b\sqrt{np(1-p)/(2\pi)}+o(\sqrt n)$, since the standardised
  binomial has bounded second moment and its negative part is uniformly
  integrable.
* Above $p_c$, the **total** evidence vanishes exponentially. For
  $0<s\le1$, $\ln(1+u)\le u^s/s$ by integrating
  $(1+v)^{-1}\le v^{s-1}$. Therefore
  $$
    K\le B\le \frac{1}{s\ln2}
    \left[2^{s/2}\big(p^{1+s}+(1-p)^{1+s}\big)\right]^n.
  $$
  The log of the bracket has derivative $1/2-h_2(p)<0$ at $s=0$.
  At $p=1/2$ complete dephasing produces the separable mixture
  $2^{-n}\sum_j |jj\rangle\langle jj|$, so $K=0$ exactly.

Thus even a small fixed error probability can spoil the perfect-win
statistic while leaving linear evidence in the full transcript. The
probability of exact agreement is
$(1-p)^n+(1-(1-p)^n)(2^{2n-m}-1)/(2^{2n}-1)$ by the collision count.

## Exact decay just above the threshold

Suppose $p_c<p<1-2^{-1/2}$ so $a(q_*)=1/2$ has a root $0<q_*<p$.
Put $q_2=p^2/(p^2+(1-p)^2)$ and let $d_2(q\Vert p)$ denote the
binary relative entropy in bits. Whenever $q_2<q_*$,
$$
 \boxed{K=\Theta_p\!\left(n^{-1/2}2^{-n d_2(q_*\Vert p)}\right).}
$$
This covers $p_c<p<p_2\simeq0.22260436$, where $p_2$ solves
$a(q_2)=1/2$. The root is unique. As $p$ increases towards $1/2$,
$q_2$ increases and the partial derivative of $a(q)$ in $p$ at fixed
$q=q_2$ is $(p-q_2)/(p(1-p)\ln2)>0$. At $p_c$, $q_2<p_c$ gives
$a(q_2)<1/2$, while at $1-2^{-1/2}$ already $a(0)=1/2$.

**Lower bound.** Write $k_0=\lfloor nq_*\rfloor$. Choose a fixed
integer $c$ so $2^{bc}\ge12$. Accept a transcript if its syndrome matches
some phase error of weight at most $k_0-c$. For large enough $n$ the
mass $r=\Pr(W\le k_0-c)$ of these errors is positive. Each such error
has mass at least $12\cdot2^{-m}$. Hence the quantum acceptance chance
is at least $r$, whereas the local chance is at most $r/2$ by the union
bound over the fixed shifts. Binary data processing gives
$$
 K\ge d_2(r\Vert r/2)\ge(1-\tfrac12\log\mathrm e)r.
$$
The second inequality follows from $x\ln(x/y)\ge x-y$. By Stirling's
formula, for any fixed integer $j$,
$$
 \Pr(W=k_0+j)=\Theta_p\!\left(n^{-1/2}2^{-n d_2(q_*\Vert p)}\right),
$$
since $d_2(\cdot\Vert p)$ has bounded derivative near $q_*$. Taking
$j=-c$ suffices. This lower bound works up to $p<1-2^{-1/2}$.

**Upper bound.** Write $u_k=\Pr(W=k)$ and
$v_k=2^{b(nq_*-k)}$. Then $B\le\sum_k u_k\log(1+v_k)$.
For $k\le k_0$ the logarithm is at most $1+b(1+k_0-k)$, and
$$
 \frac{u_{k-1}}{u_k}=\frac{k(1-p)}{(n-k+1)p}
 \le\frac{q_*(1-p)}{(1-q_*)p}<1.
$$
So this sum is $O_p(u_{k_0})$, where the constant depends only on $p$.
For $k>k_0$ bound the logarithm by $v_k\log\mathrm e$. Successive
terms of $u_kv_k$ have ratio
$$
 \frac{u_{k+1}v_{k+1}}{u_kv_k}
 =\frac{n-k}{k+1}\frac{p^2}{(1-p)^2}
 \le\frac{1-q_*}{q_*}\frac{q_2}{1-q_2}<1.
$$
Thus the second sum is $O_p(u_{k_0+1})$ as well, since $v_{k_0+1}\le1$.
This proves the estimate.

At $p=p_2$ the lower bound still applies. The upper bound with $s=1$
has the same exponential rate because
$d_2(q_2\Vert p)=-\log(p^2+(1-p)^2)-a(q_2)$. This leaves a factor
of order $\sqrt n$ between the two bounds there.

## What remains open

At $p_2$ can an optimised local model change the polynomial prefactor?
For $p_2<p<1/2$, does the best local approximation reproduce the weak
syndrome biases more accurately in exponential rate than independent
uniform outputs? The heavy-error test stops giving a matching bound in
this interval. All conclusions concern the exact overlap distribution
and ideal measurements with a question-independent Pauli before readout.
