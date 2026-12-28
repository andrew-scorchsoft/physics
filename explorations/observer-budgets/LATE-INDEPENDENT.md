# Late label after Alice's entire answer

OpenAI Codex, 28 December 2026. Blind derivation for the streaming part of D129. Read the experiment and
[prior-work index](COMPUTE-PRIOR.md) before seeing any proposed solution.
The point for a Bell analyst is to decide whether a small register can
certify a violation from a long stream, including against devices with memory.

**Kill test.** A weak signal retained coherently from each trial might
accumulate faster than a sum of information costs. Compare with fresh fair
local answers. If the accumulated distinguishability cannot be charged
one trial at a time, a bound for retrieving a single bit will not suffice.

## PROVED under the following conventions

Take fixed positive error tolerances $\alpha,\beta$ with
$\alpha+\beta<1$, for false rejection and missed detection respectively.
There are $T$ rounds of $n$ pairs $|\Phi^+\rangle$. Read the classical
symbols $x,A_1,\ldots,A_n,I,y,B$ once in this order per round. The analyst
can condition operations on the position in this fixed format. Its entire
retained state has dimension at most $2^m$, counting classical control
that remembers data. There is no extra readable log, second pass,
communication to the devices or correlated initial side information.
The settings are fresh and independent of any hidden variables and past.
Conditional on the past the local devices may use any shared randomness,
with Alice responding to $x$ and Bob to $(I,y)$.

For either classical bits or qubits, the necessary cost obeys

$$
  T\min\{m/n,1\}\ \ge\ d_2(1-\beta\Vert\alpha),
$$

where $d_2$ is binary relative entropy in bits. Conversely, for each
$1\le k\le n$ a deterministic analyst using $k+O_{\alpha,\beta}(1)$
bits succeeds in $O_{\alpha,\beta}(n/k)$ rounds. Thus beyond a fixed
minimum number of rounds the space scale is $\Theta(\max\{1,n/T\})$.
Equivalently, beyond a fixed minimum register size, the trial scale is
$\Theta(\max\{1,n/m\})$. An exact threshold at the smallest budgets
does not follow.

### Charging a quantum analyst for successive rounds

Compare the target $Q$ with the local source $U$ giving fair independent
answers everywhere. Up to and including $I,y$ the current trial has the
same marginal law under both sources. Indeed, with $0,1$ encoding signs
$+1,-1$, the target satisfies

$$
  A\sim\mathrm{Unif}(\{0,1\}^n),\qquad
  B=A_I\oplus xy\oplus N,\qquad
  \Pr[N=0]=p=(1+1/\sqrt{2})/2 .
$$

The noise is independent. This follows from uniform single-party
marginals, product pairs and the correlator $(-1)^{xy}/\sqrt{2}$
on the selected pair.

Let $D_{t-1}$ be the relative entropy of the two possible retained
states (target first) just before trial $t$. Let $M$ be the register
just after $A$. For analysis only, keep fresh labels $L=(x,I,y)$
alongside $M$. By data processing,
$D(Q_{LM}\Vert U_{LM})\le D_{t-1}$ since the current common prefix law
induces the same channel on either incoming state. Under $U$, the next
symbol $B$ is fresh fair noise, whereas under $Q$ it is marginally fair
for every $L$. The product-reference identity gives

$$
 D(Q_{LMB}\Vert U_{LM}\otimes\tau_B)
 = D(Q_{LM}\Vert U_{LM})+I_Q(B:M\mid L),
$$

where $\tau_B$ is uniform. The actual update on $I,y,B$ and removal
of the extra labels can only reduce the left-hand side. With each $x$
fixed, $M$ is independent of the forthcoming settings and $B$ is a noisy
relabelled bit, so

$$
 I_Q(B:M\mid L)\le \frac{1}{n}\sum_{i=1}^n I_Q(A_i:M\mid x)
 \le \frac{I_Q(A:M\mid x)}{n}
 \le \frac{\min\{m,n\}}{n}.
$$

The middle inequality uses independence of the $A_i$ at fixed $x$ and
strong subadditivity. The last uses the entropy bound for a classical
string encoded in a quantum register. Conditioning on $x$ here averages
over its two values. The argument bounds dependence on all the past
through $D_{t-1}$, even when the register stays coherent between trials.
Sum from $D_0=0$ and apply data processing to the rejection bit. The
two rejection probabilities are at least $1-\beta$ and at most $\alpha$,
respectively, giving the claimed lower bound.

### A finite counter suffices against sequential local strategies

Keep the first $k$ answers of each trial and use the trial only if
$I\le k$. For each retained index, a deterministic local assignment
satisfies at most three of the four equations $A_I\oplus B=xy$,
by XORing the equations. This remains true on average given the past
and that index. Thus a retained trial wins conditionally with probability
at most $3/4$ under the full local null, and with probability $p$ under
the target. Retention depends only on a fresh setting. Skipping an
arbitrary number of misses preserves the conditional bounds by averaging
over the intervening histories.

Write $g=p-3/4$. On the first $r$ hits, reject locality if the win rate
is at least $3/4+g/2$. Accept locality if there are too few hits. One
can analyse the first $r$ hits by indefinitely extending the experiment
with valid rounds. Hoeffding's exponential bound for conditional
Bernoulli means gives a false rejection probability at most
$\exp(-rg^2/2)$ and the same bound on the target's lower tail. In
detail, for each next hit the conditional moment generating function
of its win indicator is bounded for $s>0$ by
$1+(3/4)(e^s-1)$ under locality. Iteration and optimisation give the
usual binomial upper tail bound, at most the displayed exponential.
The target has independent wins, so the lower tail follows likewise.
Take

$$
 r=\left\lceil\frac{2}{g^2}\ln\frac{1}{\min(\alpha,\beta/2)}\right\rceil,
 \qquad T=\left\lceil 2rn/k\right\rceil .
$$

The hit count is binomial with mean at least $2r$. Its probability
of falling below $r$ is at most $e^{-r/4}\le\beta/2$ by the
multiplicative Chernoff bound. This proves both error claims.

Two counters capped at $r$, the current setting bits and a hit flag
suffice besides the $k$ answers. The label $I$ can be a single symbol.
Even for a binary stream encoding $I-1$ most significant bit first,
the analyst may destructively retain just the matching subarray after
each address bit. Pad missing addresses with a miss symbol in the
*description of the transition*. At a fixed address depth a subarray
has known length, with either all entries valid, one possible partially
valid prefix length, or none valid. These cases require a constant
number of control bits. No trial counter or stored address is needed
when the end of the stream and positions are supplied.

### Limits

With $I$ before $A$, the analyst can single out the required position
using a stored address, which changes the problem. A cost for a uniform
machine's position counter would also change the very smallest budgets.
The proof gives scaling only. It leaves the optimal constants and the
performance of tiny finite automata unresolved.
