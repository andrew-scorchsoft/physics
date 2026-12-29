# How much reading can a shared memory save?

D216 · 29 December 2026. This is the stronger question raised by the [independent proof](BLIND.md). The obvious way to beat private banks is to use blocks of logarithmic length, each carrying many logical bits. That does save physical cells. We ask what it does to the number of noisy inputs needed at separate outputs. A positive-rate scheme below twice the private leading coefficient would kill the proposed separation. The two closest comparisons are [Lu, He and Tang](https://arxiv.org/pdf/2612.37062) on polynomial degree and [Tanabe](https://borowiecki.dev/pdf/2611.35518) on disjoint decoders. See the search record for differences.

**Scope update.** This is the original small-advice proof. The [prefix argument](SHARING-CHECK.md), [independent check](PREFIX-CHECK.md) and [paper](shared-storage.pdf) now cover arbitrary b with n = k − b growing. There linear storage means O(n).

## Result

**PROVED within model.** Send $k$ independent fair bits through an arbitrary binary encoder and a single fresh independent binary symmetric or erasure channel on each written cell. Output $i$ has a fixed set $S_i$ of noisy inputs that can influence it. Joint encoding, arbitrary overlap, common logic and any Boolean functions on the sets are allowed. All extra protected information together has at most $2^{o(k)}$ values, chosen before noise. No feedback within the use. Public coins are independent. Let $m$ count distinct noisy cells used and $L=\sum_i|S_i|$ count dependencies. Use fixed supports, or worst-case bounds on each of m and L for independent public designs. Keep p fixed as k grows. Put

$$
A=-\ln p\quad\text{for erasure probability }0<p<1,\qquad
A=-\ln(2\sqrt{p(1-p)})\quad\text{for flip probability }0<p<1/2,\qquad
H=k\ln k/A.
$$

If the chance of **every** bit being correct stays bounded below by a positive constant, then

$$
\boxed{L+m\ge(2-o(1))H.}
$$

Thus $L\sim H$ requires $m\sim H$ since $m\le L$. Conversely, at **any** positive storage rate ($m=O(k)$), and even for $m=o(H)$, the necessary leading coefficient for $L/H$ is at least **two**. This says nothing about doubling energy, time, the number of unique reads or gates. It is a constraint on simultaneous fan-in across the storage boundary. One central processor with those output dependencies pays it too.

More precisely, for any $0\le u\le1$ and storage allowance $uH+O(k)$ with a sufficiently large linear term, the infimum asymptotic coefficient is $2-u$ as that linear allowance may vary. At $u=0$ this is an infimum over positive rates. We do not assert equality at any prescribed positive rate. The result also applies to a fixed prearranged stack of independent uses with fresh messages by replacing k by the total message length and counting distinct cell-time pairs. Do not count a reused device as several physical devices.

## Proof

**1. Get many messages on which nearly every port is very reliable.** Write $h=\ln k$. We need only consider $L\le 2H$. Fix independent coins including any random encoder seed to retain success at least a constant $\sigma>0$. With a miss treated as a wrong answer, one may fill in a default output. Fix the faults on cells used by more than $D=\lceil h^2\rceil$ ports to values retaining at least that same success. There are $O(k/h)$ such cells. This choice is independent of the message. Residual faults remain independent. At least a constant fraction of messages now have conditional success at least $\sigma/2$.

For each such message the sum of residual marginal error probabilities is at most $D\ln(2/\sigma)$. Indeed the simultaneous success probability is at most the product of the individual success probabilities to the power $1/D$, by integrating each independent fault with Hölder's inequality as in [the two elementary bounds](BLIND.md#two-elementary-bounds). Thus at most $O(k/h^2)$ rows have error larger than $h^4/k$. Record their identities in $o(k)$ bits (a padded list costs $O(k/h)$ bits). Record also the protected information and all true high-use cell contents in $o(k)$ bits. Pigeonholing leaves a set $G$ of at least $2^{k-o(k)}$ messages with one common record. This groups messages by their **probabilities** of error, before seeing the residual faults.

**2. Force large distances even after deleting those cells.** Take $X$ uniform on $G$, now writing its source bits as signs $X_i$. Write the noiseless cells in signs too, as functions $Y_j(X)$. Let $R_i$ be the residual set at port i. For any unlisted i and any two messages in $G$ with different targets i, the Hamming distance t of their encodings restricted to $R_i$ satisfies

$$
 t\ge s=(h-O_p(\ln h))/A .
$$

In fact the same fixed decoder with the same revealed data has error at most $h^4/k$ on both. With equal prior probabilities the best possible test has error at least $c_p e^{-At}/(t+1)$ by the binary repetition test in [BLIND](BLIND.md). If $t>2h/A$ there is nothing to prove, otherwise take logarithms. Constants are uniform over pairs. This is the step that a bound on just one average bit error cannot replace.

**3. A single cell has limited correlation with nearly independent targets.** Uniformity on the full cube has been lost. To repair this, let $a_i=\mathbb E[X_i\mid X_1,\ldots,X_{i-1}]$. By the entropy chain rule and $1-h_2((1+x)/2)\ge x^2/(2\ln2)$ (twice differentiate),

$$
\sum_i \mathbb E a_i^2\le 2\ln2\,(k-\log_2|G|)=o(k).
$$

Discard the listed rows and $o(k)$ more so that $\|a_i\|_2=o(1)$ uniformly on the remaining index set I, using a threshold tending to zero slower than the root mean square. In particular each remaining sign has mean $\mu_i=o(1)$. The functions
$V_i=(X_i-a_i)/\sqrt{1-\mathbb E a_i^2}$ are orthonormal on $G$ by conditioning on the earlier signs, and $\|V_i-X_i\|_2=o(1)$ uniformly. Hence for any cell with residual multiplicity $d_j$ among I,

$$
\sum_{i\in I:j\in R_i}(\mathbb E X_iY_j)^2
\le\sum_{i\in I:j\in R_i}(\mathbb E V_iY_j)^2+o(1)d_j
\le 1+o(1)d_j .
$$

The last step is Bessel's inequality. Multiplicity is essential here. The accumulated approximation costs $o(L)$, even if some cells feed very many ports.

**4. Count opposite pairs.** For a fixed remaining row, draw two independent words uniformly from the two opposite target classes in $G$. Write $u,v$ for the means of a cell $Y_j$ in those classes. Its chance of disagreement is $(1-uv)/2$. Since
$-uv\le ((u-v)/2)^2$ and
$\mathbb E X_iY_j=(u-v)/2+\mu_i(u+v)/2$, this is at most
$(1+(\mathbb E X_iY_j)^2+o(1))/2$ uniformly. Every pair has at least s disagreements in that row. Summing over I and applying step 3 gives

$$
( k-o(k))s\le \tfrac12(L+m+o(L)).
$$

This proves the claim. In particular, along a sequence a fixed fraction below the trade-off, success tends to zero. The argument uses no geometric placement, additive charge, equilibrium assumption or critical point.

## Attainable frontier

Private repetition uses $(m,L)=(1+o(1))(H,H)$, with whole-block error tending to zero by adding $O_p(\ln\ln k)$ copies per bit. Here is an explicit low-rate construction for the other endpoint. Its exponent is the familiar zero-rate bound. The contribution being tested is the **converse across overlapping sets**.

Fix any $\epsilon>0$. Use groups of $a=\lfloor c d\rfloor$ bits and $d=\lceil(2+\epsilon)\ln k/A\rceil$ cells per group. Choose $0<\delta<1/2$ near enough to one half and then $c>0$ small enough that

$$
c<1-h_2(\delta),\qquad (2+\epsilon)(\delta-c\ln2/A)>1 .
$$

Take a binary code with $2^a$ words at minimum distance at least $\lceil\delta d\rceil$. Greedily select the first remaining word and remove all words at smaller distance. Each ball removes at most $2^{d h_2(\delta)}$ words, proving existence. At logarithmic d this generator takes polynomial time in k. Pad the last group. Decode each whole group by maximum likelihood, ignoring flagged erasures in the distance comparison. Against a fixed rival differing at t positions, the chance of a tie or loss is at most $e^{-At}$ by erasing all differences or by the binomial bound. For every message the run error is at most
$\lceil k/a\rceil 2^a e^{-A\delta d}=o(1)$.
Thus $m=O_\epsilon(k)$ and $L\le kd$. A polynomial parallel circuit computes distances to all $2^a$ codewords and chooses a closest word by a comparator tree, with deterministic ties. This lists codewords independent of the challenge, never a table of responses to all received words. Charge $O(\lceil k/a\rceil 2^a d^2)$ gates and stored bits including fan-out and constants, a further logarithmic factor for addresses, and $O(\log^2 k)$ depth. Constants chosen with strict slack can be rational with integer rounding and conservative bounds. The code rate can become very small as the proposed coefficient approaches two. This construction is efficient in the polynomial sense only.

Split off a fraction u of the bits to private banks with $d'=\lceil(\ln k)/A\rceil$ copies and fixed extra copies to make failure less than 0.05. The rest use these groups. Then $m\le uH+O_\epsilon(k)$, $L/H\le u+(1-u)(2+\epsilon)+o(1)$ and success exceeds 0.9 eventually. Let $\epsilon$ decrease **after** the large-k limit. For a required higher fixed success probability, increase the constant number of private copies.

## Boundary and use

A hardware designer could measure the union of noisy inputs and the individual support sizes and rule out an asymptotic budget. Retries that depend on data still count their whole possible input sets. A cheap central wire that can reveal an uncharged protected answer, or a shared fault pattern repeated through time, changes the problem. The price at a **specified** positive rate is open. The subsequent prefix argument settles the leading trade-off with protected information as well.
