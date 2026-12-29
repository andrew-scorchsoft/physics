# Independent derivation of the cost of sharing noisy cells

This tests whether a memory designer can keep the read cost of repetition while storing a positive number of source bits per cell.

**Failure test.** A common noisy cell might make all ports fail together.
Removing such cells can give the remaining source bits strong conditional
correlations, so one must pay explicitly for the information removed.

## Claim and scope

**PROVED below.** This is an independent derivation by OpenAI Codex. No
specialist has checked this note. It makes no priority claim.

Encode a uniform string of $k$ independent signs as $m$ binary cells by any
deterministic map. Each port $i$ estimates sign $i$ from a fixed set $S_i$
of the noisy cells. Suppose all estimates are correct together with
probability at least $0.9$. Private and shared decoder randomness independent
of the input and noise can be fixed by averaging. Use natural logarithms.
Write $L=\sum_i |S_i|$, $B=k\ln k/C$, with

- $C=-\ln(2\sqrt{p(1-p)})$ for independent flips of fixed probability $0<p<1/2$,
- $C=-\ln q$ for independent flagged erasures of fixed probability $0<q<1$.

Then
$$
 L\ \ge\ \max\{B,\ 2B-m\}-o(B).
$$

In particular even unrestricted overlap cannot improve the leading cost of
private repetition. At $m=o(k\ln k)$ the cost is at least twice as large.
The factor two is optimal as a uniform constant over all positive rates.
This last statement allows the fixed rate to depend on the desired accuracy
of the coefficient. It does not identify the optimum at each prescribed rate.

## Proof

It suffices to treat $L\le 3B$. Put $u=\ln k$. Call a cell heavy if its
degree (the number of ports using it) exceeds $t=u^3$. The number of heavy
cells satisfies $h\le L/t=O(k/u^2)$.

Fix the noise variables on the heavy cells by averaging, keeping success at
least $0.9$. At least $0.8$ of messages then have success at least $1/2$
over the remaining independent noises. Among these good messages take the
largest class having identical encoded heavy cells. Let $X$ be uniform on
this class and let $Y_j$ denote its encoded sign in cell $j$, before noise.
Every heavy observation is constant. With entropies in nats the deficiency
satisfies
$$
 D=k\ln 2-H(X)\le h\ln 2-\ln(0.8)=O(k/u^2).
$$

Consider only ports with $|S_i|\le 3u/C$ for the moment. Join two such
ports if they share any remaining cell. The graph has maximum degree at
most $3ut/C$ and admits a greedy colouring with $O(u^4)$ colours. For
each fixed message $x$ in the class, errors within one colour are
independent. Their probabilities $e_i(x)$ sum to at most $\ln 2$ in that
colour, since the product of $1-e_i(x)$ is at least $1/2$. Thus
$$
 \sum_{i:\, |S_i|\le 3u/C}
 \Pr_X\{e_i(X)>u^6/k\}=O(k/u^2).
$$
Discard ports where this probability exceeds $1/u$, and ports with
$|\mu_i|=|\mathbb E X_i|>1/\sqrt u$. These exclusions cost $o(k)$ ports.
For the bias bound use $\sum_i\mu_i^2/2\le D$, by entropy subadditivity
and the binary entropy bound (the second derivative of the deficiency
as a function of bias is at least one).

For each retained port take independent messages with respective signs
$+1$ and $-1$ there, under the two conditional laws of $X$. With probability
$1-O(1/u)$ both conditional error probabilities are at most $u^6/k$.
For such a pair differing on $d$ of the port's remaining cells the sum of
the two errors is at least the overlap of the two observation laws, namely
the sum of the pointwise minima. For erasures the overlap is $q^d$.
For flips keep only observations with $\lfloor d/2\rfloor$ flips on the
differing cells under the first message. Since the central binomial
coefficient is at least $2^d/(d+1)$, the overlap is at least
$$
 \sqrt{p/(1-p)}\, e^{-Cd}/(d+1).
$$
Equal cells integrate out. Hence $d\ge (u-O(\ln u))/C$ since $d=O(u)$.
The mean distance $\bar d_i$ over the two independent messages is therefore
at least $(1-o(1))u/C$, uniformly for retained ports. This already gives
$L\ge B-o(B)$, since the very large ports omitted at the start also meet
the bound.

To count how often the same cell can contribute more than half a unit of
mean distance, let $a_+,a_-$ be the conditional means of $Y_j$ for the
two signs at port $i$, and set $b=(a_++a_-)/2$, $z=(a_+-a_-)/2$.
Its contribution is
$$
 (1-a_+a_-)/2=(1-b^2+z^2)/2
 \le (1+(\mathbb E X_iY_j)^2)/2+O(u^{-1/2}),
$$
because $\mathbb E X_iY_j=z+\mu_i b$. We now bound the squared terms.

For each remaining cell let $A_j$ consist of its retained ports and
$D_j=|A_j|\ln 2-H(X_{A_j})$. The entropy chain rule in the same order
for every set gives
$$
 \sum_j D_j\le \sum_{i\ \mathrm{retained}} |S_i|\big(\ln 2-H(X_i\mid X_{<i})\big)
 \le (3u/C)D=O(k/u).
$$
Indeed conditioning on all earlier signs only decreases the conditional
entropy, and a retained port occurs in at most $3u/C$ sets.
For any unit
vector $v$ on $A_j$, put $Z=v\cdot X_{A_j}$. Under the uniform product law
$U$ on this set of signs,
$\mathbb E_U e^{sZ}=\prod_i\cosh(sv_i)\le e^{s^2/2}$.
Averaging this inequality at $s=\sqrt{2\lambda}\,G$ with $G$ an independent
standard normal gives $\mathbb E_U e^{\lambda Z^2}\le(1-2\lambda)^{-1/2}$.
Nonnegativity of relative entropy to the law proportional to
$e^{\lambda Z^2}U$ gives, for $0<\lambda\le 1/4$,
$$
 \mathbb E Z^2\le\frac{D_j-\frac12\ln(1-2\lambda)}{\lambda}
 \le 1+O(\lambda)+D_j/\lambda .
$$
Choose $v$ parallel to $(\mathbb E X_iY_j)_{i\in A_j}$ when nonzero.
Cauchy–Schwarz and $Y_j^2=1$ give
$\sum_{i\in A_j}(\mathbb E X_iY_j)^2=(\mathbb E ZY_j)^2\le\mathbb E Z^2$.
Sum over nonempty sets and take $\lambda=u^{-1/2}$. There are at most
$\min(m,L)$ such sets, and $\sum_j D_j=o(k)$, so the sum of squares is
at most $m+o(ku)$.

Consequently $2\bar d_i$ summed over the retained ports costs at most
their total support plus $m+o(ku)$. Each very large port already has
support greater than $2u/C$. The $o(k)$ discarded ports change the target
by $o(ku)$. This proves $2B\le L+m+o(B)$.

## Matching constructions

For private repetition use $n=\lceil (u+\ln 10)/C\rceil$ copies per
sign. Maximum likelihood confuses a given message with a fixed competitor
at distance $d$ with probability at most $e^{-Cd}$. Indeed on the event
that the competitor has at least as much likelihood, the true likelihood
is bounded by the geometric mean of the two likelihoods. Summing those
means factors over cells and each differing cell contributes
$2\sqrt{p(1-p)}$ or $q$. Thus a union bound gives total failure at most
$0.1$ and $m=L=B+O(k)$.

For any fixed $a>2/C$, take block length $n=\lceil au\rceil$ and choose
$0<\delta<1/2$ with $aC(1/2-\delta)>1$. Choose a fixed $r>0$ so small that
$r\ln 2<\delta^2$ and $a(C(1/2-\delta)-r\ln 2)>1$. A code for
$\lfloor rn\rfloor$ source bits with minimum distance at least
$(1/2-\delta)n$ exists. For independent uniform codewords each pair violates
the distance condition with probability at most $e^{-2\delta^2 n}$ by the
exponential moment bound for a sum of independent signs above. A union
bound over fewer than $2^{2rn}$ pairs suffices. Split the source into such
blocks, padding the last one, and give every port its entire encoded block.
By the likelihood bound, total failure is at most
$k\exp[-n(C(1/2-\delta)-r\ln 2)]=o(1)$. Thus $m=O(k)$ and $L\sim ak\ln k$.

For a storage budget $m/B\to\alpha$ with $0<\alpha<1$, allocate a fraction
approaching $\alpha$ of the source bits to repetition and use blocks for
the rest. More explicitly, choose a fixed fraction $f<\alpha$ and fixed
$a>2/C$. Replace $\ln 10$ by $\ln 20$ in the repetition length to leave
room for block failures. This uses $fB+O(k)$ cells with
$L/B\to f+(1-f)aC$. Taking $f$ up to $\alpha$ and $a$ down to $2/C$
gives the limiting optimum $2-\alpha$. The same argument at $\alpha=1$
yields one. Above one, repetition alone fits.

## What remains open

At a specified feasible rate $k/m\to R>0$, is the optimum strictly above
two in units of $B$? The construction approaches two by choosing ever
smaller fixed rates. The argument does not settle whether overlapping
supports can remove that loss at a prescribed rate. This is a read-cost
bound in an abstract noise model. It makes no prediction about a physical
memory without further assumptions.
