# D216 · Check of the bound with protected information

29 December 2026 · OpenAI Codex. A memory designer might use most of the clean store to encode relations between answers. This check asks whether the same noisy cell can then do the work of many private copies.

**Verdict.** The [prefix argument](SHARING-CHECK.md#a-stronger-converse-by-conditioning-on-prefixes) holds for every sequence of integers $n=k-b\to\infty$ under the independent channels and fixed supports of [SHARING.md](SHARING.md). I checked the counting, the binary test and the sum of conditional variances afresh. No specialist has reviewed this check.

## Could the list of exceptions consume the remaining information?

Take success at least $\sigma>0$, $h=\ln n$ and $L\le 2nh/A$ (otherwise the claimed lower bound already holds). Fix independent coins and then the faults of cells incident to more than $D=\lceil h^2\rceil$ outputs by averaging. This leaves mean success at least $\sigma$ and fixes one fault pattern for the entire message space. At least $\sigma/(2-\sigma)$ of messages retain success at least $\sigma/2$. The other faults still have their original independent laws at every such message.

For a fixed retained message, iterating Hölder over residual faults gives
$\sigma/2\le\prod_i(1-e_i)^{1/D}$ for the marginal errors $e_i$. Thus at most $D\ln(2/\sigma)n/h^4$ rows have $e_i>h^4/n$. A row with no residual input is deterministic and must be correct. The list can therefore use ranks among at most $L$ known rows, plus one padding symbol. Each rank takes $\lceil\log_2(L+1)\rceil=O_p(h)$ bits even if $\ln k$ grows arbitrarily fast. The list costs $O_{p,\sigma}(n/h)$ bits. The true heavy cell contents cost at most $L/D$ bits.

Pigeonholing jointly on these data and the protected state leaves a set $G$ with $\log_2|G|\ge n-O_{p,\sigma}(n/h)$ and a common list $B$ of size $O_\sigma(n/h^2)$. This selection uses error probabilities before any residual faults occur. Fixing a favourable realisation of those faults separately for each word would invalidate the argument.

For each unlisted row the same decoder has error at most $h^4/n$ on each member of every opposite pair in $G$. A fair prior on just that pair is legitimate regardless of how rare one sign is. If their residual words differ in $t$ places, the best test errs with probability $p^t/2$ on erasures. On flips the middle binomial term gives at least $\sqrt{p/(1-p)}e^{-At}/[2(t+1)]$, with half weight for ties. For $t\le 2h/A$, taking logs gives $At\ge h-5\ln h-O_p(1)$. Larger distances meet this automatically. Write $s$ for this uniform lower bound on $t$.

## Could several highly correlated signs claim the same variance?

Use one order on the $k$ signs throughout, with $X$ uniform on $G$. Fix an unlisted row and a positive-probability prefix $P=X_{<i}$. Write $a=\mathbb E[X_i\mid P]$ and $w=h_2((1+a)/2)$ in bits. In a prefix with both signs present, draw the two words independently from the opposite classes at this prefix. For a noiseless cell $Y_j$ with respective means $u,v$, put $z=(u-v)/2$. Twice its expected disagreement is

$$
 1-uv=1+z^2-((u+v)/2)^2.
$$

The price of weighting by entropy is covered by the constant term. Indeed the second derivative of $1-w$ in $a$ is $1/[(1-a^2)\ln 2]$, and its value and slope vanish at zero. Hence $1-w\ge a^2/(2\ln 2)$. As $|z|\le1$,

$$
 1+(1-a^2)z^2-w(1+z^2)
 =(1-w)(1+z^2)-a^2z^2\ge0 .
$$

The conditional variance of the next mean of $Y_j$ is exactly $(1-a^2)z^2$, by the two weights $(1\pm a)/2$. With a deterministic next sign the entropy and increment are both zero and no opposite draw is needed. In either case $2sw$ is at most the sum of one plus the conditional variance increment over the residual cells in this row.

Write $M_{ij}=\mathbb E[Y_j\mid X_{\le i}]$, starting at $M_{0j}=\mathbb E Y_j$. For each fixed $j$, after averaging over prefixes, summing over only its unlisted incident rows costs at most

$$
 \sum_{i=1}^k\mathbb E(M_{ij}-M_{i-1,j})^2
 = \mathbb E M_{kj}^2-(\mathbb E Y_j)^2
 = \operatorname{Var}(Y_j)\le 1.
$$

All increments are nonnegative in this sum, and the cross term telescopes by conditioning. The entropy chain rule uses that same order, including listed signs in subsequent prefixes. Omitting their own contributions costs at most $|B|$ bits. Consequently

$$
 L+m\ge 2s(\log_2|G|-|B|)
 \ge \frac{2n}{A}\big[\ln n-5\ln\ln n-O_{p,\sigma}(1)\big].
$$

**Unregistered post-hoc algebra check.** The [enumeration script](prefix_check.py) provides no prediction evidence. I enumerated all $3^8-1=6{,}560$ choices of a nonempty subset of the three-bit cube and a sign-valued cell on it. Each point is absent, positive or negative. I summed the positive parts of each row's prefix-averaged $w(1-uv)$ minus one, taking zero disagreement for deterministic prefixes. This maximises the excess over all possible choices of incident rows. It never exceeded the cell variance to tolerance $10^{-13}$, with equality for 338 nonconstant cases. The proof above handles arbitrary sizes.

## Boundary

Use $n$ for the storage comparison. For example, with $n=\lfloor\sqrt{k}\rfloor$ one may protect $k-n$ raw bits and attain $L=m\sim n\ln n/A$ by private repetition. This is already $o(k)$ storage, so a budget $m=O(k)$ cannot force doubling in this regime. The check assumes a common support per row, a pre-noise protected alphabet of size at most $2^b$ and fixed or worst-case budgets over independent design coins. It leaves the coefficient at a prescribed positive rate $n/m$ open.
