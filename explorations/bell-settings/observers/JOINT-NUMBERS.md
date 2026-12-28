# Trying to break the joint-block claim numerically

D120 · 27 December 2026. AI-assisted, no specialist review. Status: NUMERICAL, except where a line says PROVED.

**Claim under test.** Alice reads one total count with noise $s=c\,n^{1/4}$. Bob measures disjoint blocks of $k$ qubits, with product, LOCC, separable or PPT measurements across blocks. Then the best CHSH value tends to at most 2 when $k/n\to0$.

**Verdict.** Nothing found contradicts the claim. The numbers support it, and the fall is faster than $\sqrt k/s^2$ suggests: roughly exponential in the number of blocks. But the noise is essential. **With $s$ below about 0.34 counts the matching statement is FALSE for LOCC and for PPT, already at $k=2$.** A counterexample is below.

Run [check_joint.py](check_joint.py) (about 20 seconds). It reproduces every number here except those marked (search). Those came from longer see-saw searches over Alice's responses.

## What was computed

CHSH is $\sum_\pm\max_B\tau[(A_0\pm A_1)B^T]$, with $A_0=\mathbb Ef$, $A_1=\mathbb Eg$ and $\tau$ the normalised trace. Alice's two axes are perpendicular throughout. For PPT, $B$ and all its block partial transposes must lie between $-1$ and $1$. This contains every LOCC and separable strategy. Each PPT number has a feasible $B$ (lower bound) and a dual split of $A_0\pm A_1$ (upper bound). An independent semidefinite solver agreed to $10^{-5}$ on five torus cases (each one sign of $A_0\pm A_1$).

Any CHSH value of 2 is trivial, since both sides can ignore the questions. Fixed responses can score below 2.

## 1. Scaling limit with two or three blocks

In the limit $e^{iX_i},e^{iZ_i}$ obey a commutation relation with phase $\theta_i$. At $\theta_i=2\pi p_i/q$ they are finite clock and shift matrices. Alice uses square waves of $\sum X_i$ and $\sum Z_i$, averaged over the central phases, with no noise.

| $q$ | $(p_1,p_2)$ | one joint block | PPT across blocks | sign-flip bound |
|---|---|---|---|---|
| 8 | (1,1) | 2.6131 | 2.0000 | 2.0000 |
| 8 | (2,2) | 2.8284 | 2.0000 | 2.0000 |
| 8 | (3,3) | 2.6131 | 2.0000 | 2.0000 |
| 8 | (1,2) | 2.6796 | 2.3692 | 2.4024 |
| 8 | (1,3) | 2.8284 | 2.4586 | 2.6131 |
| 8 | (1,4) | 2.6796 | 2.6796 | 2.6796 |

**Why equal blocks give exactly 2 (PROVED for these matrices).** Transposing one block keeps PPT effects positive, keeps $X_i$, and turns $\theta_i$ into $-\theta_i$. So the PPT value is unchanged by any choice of signs. It is therefore at most the unrestricted value at total phase $\sum_i\epsilon_i\theta_i$, for the best signs $\epsilon_i$. If the signs can cancel, $A_0$ and $A_1$ commute and CHSH is at most 2. This is the same idea as the reversal step in [JOINT.md](JOINT.md). It was found here separately, before that file was read.

The same test with random sign patterns for $f$ and $g$ in place of square waves, at $q=2$ to 6 (up to 60 pairs each), also gave 2 for equal phases, within $2\times10^{-4}$. Three equal blocks at $q=5$ gave PPT 2.391 against a sign-flip bound of 2.491 (search).

## 2. Sign-flip upper bound for $m$ equal blocks

Here $\theta_i=t^2h_i$, with $h_i$ Gaussian of variance $1/(4m)$. The table is $\max_t\mathbb E_h\min_\epsilon J(\sum\epsilon_i\theta_i)$, where $J$ is the unrestricted value for square waves of period $2\pi/t$. It bounds PPT, but only for this family of responses. Sampling error is a few parts in a thousand.

| $c=s/n^{1/4}$ | $m=1$ | 2 | 4 | 6 | 8 | 10 |
|---|---|---|---|---|---|---|
| 0 | 2.519 | 2.421 | 2.213 | 2.078 | 2.022 | 2.005 |
| 0.05 | 2.368 | 2.272 | 2.110 | 2.029 | 2.007 | 2.002 |
| 0.10 | 2.280 | 2.180 | 2.048 | 2.008 | 2.002 | 2.000 |
| 0.20 | 2.089 | 2.027 | 2.006 | 2.002 | 2.001 | 2.000 |

The excess falls about as fast as the smallest signed sum of the $h_i$. That is exponential in $m=n/k$, not $m^{-1/2}$. The row $c=0$ means the scaling limit is taken first. It does not describe a perfect counter at finite $n$ (see section 5).

## 3. Exact finite $n$

These use the full spin sectors, with no scaling limit. The values below are the best found over Alice's responses, so they are lower bounds on the true maximum. The value for each given response is certified.

| $n$, $s$ | one block | two halves (PPT) | smaller blocks (PPT, search) |
|---|---|---|---|
| 8, 0.4 | 2.136 (search) | 2.086 | (3,3,2): 2.067; (2,2,2,2): 2.061 |
| 8, 0.5 | 2.028 | 2.000 | (3,3,2): 2.000; (2,2,2,2): 2.000 |
| 12, 0.4 | 2.146 (search) | 2.094 (search) | |
| 12, 0.5 | 2.054 | 2.013 (search) | |

A value of 2.000 means that nothing better than the trivial strategy was found. At $s=0.6$ no case we ran gave more than 2, including one joint block at $n=8$ and 12. The PPT values are not always reached by LOCC. For (6,6) at $s=0.4$ PPT gave 2.094 and the best one-way LOCC strategy found gave 2.058 (search). So two half-size blocks do keep a real violation. That is allowed, because $k/n$ is fixed.

These sizes are too small to test the limit $k/n\to0$ at fixed $c$. At $n=12$, $c=0.2$ means $s=0.37$, which is still at the scale of single counts.

## 4. One qubit at a time, $s=0$

Bob measures each qubit separately at fixed angles and keeps every result. Alice's binary response to her count and Bob's angles are optimised by see-saw.

| $n$ | 1 | 3 | 5 | 7 | 21 | 81 | 161 |
|---|---|---|---|---|---|---|---|
| CHSH | 2.8284 | 2.4749 | 2.3105 | 2.2423 | 2.1279 | 2.0633 | 2.0447 |
| (CHSH − 2)$\sqrt n$ | 0.828 | 0.823 | 0.694 | 0.641 | 0.586 | 0.569 | 0.567 |

Even $n$ behaves the same way: 2.2897 at $n=2$, 2.1635 at 10, 2.0624 at 80 (search). Up to $n=40$ the best response found was always the majority vote. Beyond that only majority was tried. Two groups of qubits with different angles gave no gain for $n\le7$ (search). At $n=3$ and 5 a dense $2^n$ calculation agreed to $10^{-9}$.

So a perfect counter still shows a violation at every finite $n$ tried, but it fades like $0.57/\sqrt n$. With majority and noise the coefficient is 0.54 at $s=0.2$, 0.09 at $s=0.4$ and below zero at $s=0.5$ ($n=161$, search). These are lower bounds. Adaptive measurements do better at small size: 2.323 at $n=2$ for one-way LOCC, against 2.290 without adaptation. We have no upper bound for adaptive one-qubit measurements at large $n$.

## 5. Counterexample at small noise: blocks of two, odd $n$

Alice reports the parity of her count, so $A_0\propto\sigma_x^{\otimes n}$ and $A_1\propto\sigma_z^{\otimes n}$. On two qubits $\sigma_x\sigma_x$ and $\sigma_z\sigma_z$ commute. Bob makes a Bell measurement on each of $(n-1)/2$ pairs. He learns both parities of all the pairs at once, with signs $a$ and $b$. One qubit is left. He measures it along $(a\,\sigma_x\pm b\,\sigma_z)/\sqrt2$. This gives exactly

$$
{\rm CHSH}=2\sqrt2\quad\text{for every odd }n,\ k=2,\ s=0\qquad\text{(PROVED by this construction).}
$$

With noise, Alice reports the nearest-integer guess and

$$
{\rm CHSH}=2\sqrt2\cdot\frac4\pi\sum_{j\ge0}\frac{(-1)^j}{2j+1}e^{-(2j+1)^2\pi^2s^2/2},
$$

which exceeds 2 for $s$ below about $0.344$, for every odd $n$. The dense matrices give 2.8284 at $n=3$ and 5, and 2.288 at $s=0.30$, $n=5$.

- The last basis depends on the pair outcomes. So this is one-way LOCC, which JOINT.md allows. It is outside the rule in [BLOCKS.md](../counts/BLOCKS.md), which bans adaptation between blocks. With a fixed last basis the value is only 1.414.
- It does not contradict JOINT.md or BLOCKS.md. Their bounds are large when $s$ is of order one.
- It fails at $k=1$. For product states $|\langle\sigma_x^{\otimes n}\rangle|+|\langle\sigma_z^{\otimes n}\rangle|\le1$ when $n\ge2$, so parity then gives at most 2.
- For even $n$ the PPT value also approaches $2\sqrt2$ at $s=0$: 2.518, 2.570 and 2.602 at $n=4,6,8$ with blocks of two (search). We do not know if LOCC reaches this.

So the claim should always carry a condition on the noise. A resolution finer than about a third of a count restores a full violation with two-qubit measurements and classical messages.

## What this does not show

- PPT upper bounds are certified only for the listed responses. The search over $f$ and $g$ is not exhaustive.
- Only CHSH with perpendicular axes was tested, not every Bell test, and not the relative entropy.
- Section 2 takes the scaling limit first. It says nothing about the error of that limit at finite $n$.

## What remains open

- For $s$ between about 0.34 and $n^{1/6}$, can small blocks with LOCC keep a violation that does not fade? We found none, but the sizes are small.
- For even $n$ and $s=0$, does LOCC on blocks of two give a violation that survives as $n$ grows?
- Is $0.57/\sqrt n$ the true optimum for one-qubit measurements, or do adaptive ones do better at large $n$?
