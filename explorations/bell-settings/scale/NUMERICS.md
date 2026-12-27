# How much evidence at finite size?

D106 · NUMERICAL · Synthetic checks of [the half-overlap calculation](BLIND.md) and [the score comparison](SCORE.md). We used no device data. No specialist has checked these numbers.

**At 12% independent phase flips, a single CHSH win flag already beats the whole half-overlap record at 10,156 pairs.** At 100,000 pairs the half-overlap upper bound falls below $1.111\times10^{-22}$ bits. The same individual pairs give a very different result if they all share a single random flip. In that case the half-overlap lower bound is $n/2-h_2(0.12)-\log_2 6$, over 49,996 bits at 100,000 pairs. The two error models agree on each pair's reduced state.

## Bounds in bits for the entire run

Here $K$ measures the expected log likelihood ratio against the best local model. The referee keeps both settings and both complete answers. With $m=n/2$, we use the lower bound $L=\max(0,J-w\log_2 6+t\log_2 t)$ and the upper bound $B$ in [BLIND](BLIND.md), where $w$ is the probability of an error string heavier than $2^{-m}$ and $t=1-w$. The table rounds the numerical bounds outwards. The script uses floating point arithmetic without formal interval certification.

| Pairs | $L$, 5% | $B$, 5% | $L$, 12% | $B$, 12% | Conditional CHSH lower, 12% |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 100 | 18.8055 | 21.4538 | 1.12124 | 2.53920 | 0.0117005 |
| 1,000 | 211.0180 | 213.6031 | 1.80069 | 2.42905 | 0.117005 |
| 10,000 | 2,133.4454 | 2,136.0305 | 0.0153149 | 0.0182757 | 1.17005 |
| 100,000 | 21,357.7193 | 21,360.3043 | $9.48498\times10^{-23}$ | $1.11045\times10^{-22}$ | 11.7005 |

At 5% and 1,000 pairs, keeping only the perfect agreement flag loses almost everything. Its quantum success probability is $5.292\times10^{-23}$ to four significant figures. Comparison with independent uniform answers bounds the flag's evidence by $d_2(\Pr(\text{agreement})\Vert 2^{-m})<2.247\times10^{-20}$ bits. The full record retains over 211 bits.

## CHSH comparisons at 12%

The CHSH axes in [SCORE](SCORE.md) give a mean win probability $u=0.814006369362\ldots$. Projecting the entire parallel test to one coordinate's win flag guarantees $d_2(u\Vert 3/4)=0.016815625800\ldots$ bits **in total**, for every size. This argument allows arbitrary dependence between a local player's answers.

The paper uses the stronger [direct subset bound](SUBSET.md), over 0.000184 bits per pair at every size. The table’s last column here is **conditional** on the classical all-win estimate used in [SCORE](SCORE.md). We have not independently established the multiplicativity step behind that estimate. Under that assumption the product score gives $n d_2(u\Vert (1+\sqrt5)/4)=0.00011700512806\ldots\,n$ bits. Direct evaluation of the two-qubit density matrix and numerical maximisation of the expected log score check the arithmetic for both comparisons.

The separate [random subset argument](SUBSET.md) proposes a stronger lower bound of $0.006n\log_2(0.807/0.79)\simeq0.000184296121n$ bits without using the all-win estimate. The script checks its numerical premises. We scanned even sizes from 2 through 10,200 and recalculated $B$ on both sides of each crossing at 55-digit precision.

| CHSH comparison | Last size before crossing | Half-overlap $B$ there | First size with CHSH lower above $B$ | Half-overlap $B$ there |
| --- | ---: | ---: | ---: | ---: |
| One coordinate | 10,154 | 0.0168225715 | 10,156 | 0.0168044781 |
| Conditional product score | 4,034 | 0.4722356465 | 4,036 | 0.4717141309 |
| Direct subset bound | 3,480 | 0.6414715383 | 3,482 | 0.6407630249 |

These are crossings of sufficient bounds. The optimal evidence could separate earlier.

## Thresholds and numerical checks

* Solving $h_2(p_c)=1/2$ gives $p_c\simeq 0.11002786443836$. At that rate the bounds on $K/\sqrt n$ narrow from approximately $[0.17145,0.39083]$ at 100 pairs to $[0.37084,0.37652]$ at 100,000. The predicted limit is $0.376500266201\ldots$.
* At 12% the predicted exponential rate is $d_2(q_*\Vert p)\simeq 0.00073095811036$. Multiplying $[L,B]$ by $\sqrt n\,2^{n d_2(q_*\Vert p)}$ gives approximately $[243,290]$ and $[303,354]$ at 10,000 and 100,000 pairs. The large change since 100 pairs, where the scaled interval is about $[12,27]$, warns against fitting an exponent from small registers.
* The upper-bound calculation changes regime at $p_2\simeq 0.22260436036579$. Put $g=\sqrt2(p^2+(1-p)^2)$. At $p_2$, $B/g^n$ decreases from 0.8473 to 0.7259 over the four sizes. At 24% it rises from 1.2467 to 1.4427. The script also checks the list test in [BLIND](BLIND.md). At 24% and 100,000 pairs its lower bound times $\sqrt n/g^n$ is about $4.27\times10^{-234}$. These checks leave the high-noise decay of the optimum unresolved.

Run `python explorations/bell-settings/scale/check_scale.py` from the repository root with assertions enabled, NumPy, SciPy and mpmath.

1. Enumeration gives 7 collisions among 15 intersections at two pairs and 1,323 among 5,355 at four pairs, for every nonzero error difference. At two pairs direct amplitudes in conjugate eigenbases agree with the syndrome rule to within $10^{-13}$ over 90 ordered setting pairs, 16 Pauli errors and 16 answer pairs each.
2. A 55-digit recurrence starts at weight zero and sums every binomial weight. A separate calculation uses SciPy probabilities and truncated binomial moments. For $p=0.05,p_c,0.12$ both bounds agree within $3\times10^{-9}$ relative error. Computing $t\ln t$ with `log1p(-w)` when $w$ is tiny matters at 100,000 pairs.
3. At $p_2$ and 24% the raw probabilities can underflow. The second calculation evaluates the list probability in log space and checks $B/g^n$ by summing under the tilted binomial with parameter $q_2=p^2/(p^2+(1-p)^2)$. This follows by absorbing a factor of the individual error probability into the binomial weights.

**What remains open?** Can a local model improve on the exponential rate of the uniform comparison for $p>p_2$? The numerical tests evaluate bounds without optimising over that model class.
