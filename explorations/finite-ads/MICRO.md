# How much does the choice of microstate probe matter?

D166 · 28 December 2026 · A controlled test of access to half-BPS state labels. The question is whether a copy threshold could be intrinsic to the states. One extra observable kills that interpretation.

## The labels and an exact failure

Use the free-fermion description of the $U(N)$ half-BPS sector, retaining the centre of mass. A basis vector occupies $N$ distinct non-negative oscillator levels $f_i$ in increasing order. Reversing the list $f_i-i+1$ for $i=1,\ldots,N$ gives a Young diagram. The commuting data are $M_k=\sum_i f_i^k$. See [the oscillator dictionary, §2.1, (1)–(5)](https://arxiv.org/pdf/hep-th/0602263#page=2) and [the $U(N)$ charge problem, §§2,4](https://arxiv.org/pdf/1911.11649). We use the explicit level model without a tracelessness projection.

Set $m\ge2$ integral and $M=2^m=2N$. Promise one of two Slater states. Occupy precisely the integers $0\le f<M$ with **even** binary digit sum, or precisely those with **odd** sum. For $N=4$ these are $0,3,5,6$ and $1,2,4,7$. Both have sum 14 and sum of squares 70.

**KNOWN.** The difference of the two level polynomials is

$$
 P(z)=\sum_{f=0}^{M-1}(-1)^{\mathrm{digitsum}_2(f)} z^f
      =\prod_{j=0}^{m-1}(1-z^{2^j}).
$$

Expand by binary digits. Applying $(z\partial_z)^k$ at one gives identical moments through $m-1$ and difference $(-1)^m m!2^{m(m-1)/2}$ at $m$. Thus both have $N$ particles and the same energy above the filled sea, $N^2/2$ in oscillator units. Every effect that is a function solely of the common moments has the same probability. This persists on copies if the effects use only those moments on each copy. Conditioning on any common history also leaves the next distributions equal.

**FALSE** that all probes face this ambiguity. Measuring occupation of level zero separates the pair perfectly in one shot. So does an ideal measurement of $M_m$. These observables may be costly. Neither is assumed to be a simple local boundary operator.

## A bandwidth and sample law

**PROVED in the following instrument model**, as an application of known Fourier and testing estimates. Each query returns one sign with mean

$$
 a_F(t,\phi)=\frac{\eta}{N}\sum_{f\in F}\cos(ft+\phi),\qquad 0<\eta\le1.
$$

The two effects are $(I\pm A)/2$ where $A$ is diagonal with these bounded eigenvalues. Equivalently average a one-particle phase probe over the normalised one-particle density matrix and release only the sign. A projective reading of $A$ would be a different experiment. Each call uses a fresh preparation, or a fresh independent meter that preserves an eigenstate. Permit classical adaptation and unlimited processing, with calibrated visibility $\eta$, arbitrary phase and $|t|\le T_r=2\pi/(3\cdot2^r)$ for an integer $0\le r\le m$. This bounds phase change per level. It would bound interrogation time for a specified controlled one-particle rotation of known frequency. Free evolution of the whole state supplies no such signal.

For each error probability at most $1/3$, the minimum worst-case number of calls satisfies

$$
 n_*\asymp (\eta B_r)^{-2},\qquad
 B_r=(\sqrt3/2)^{m-r}\prod_{k=1}^r\sin\!\left(\frac{\pi}{3\cdot2^k}\right).
$$

Constants are absolute. At fixed visibility, $r=0$ costs order $(2N)^{\log_2(4/3)}$. At $r=m$, $\log_2 n_*=m(m+1)-2m\log_2(\pi/3)+O(1)$ since the log corrections from $\sin x/x$ are summable. Restricting to $t=0$ erases everything.

### Proof

For fixed $t$, the largest gap of the two plus probabilities over $\phi$ is

$$
 \eta |P(e^{it})|/(2N)=\eta D(t),\qquad D(t)=\prod_{j=0}^{m-1}|\sin(2^jt/2)|.
$$

At $T_r$ this equals $\eta B_r$, by doubling $\pi/3$ in the last $m-r$ factors. Align $\phi$ to cancel the argument of $P$. Repeat and threshold the empirical plus frequency at the known midpoint. Its variance is at most $1/(4n)$ so $\lceil 3/(\eta B_r)^2\rceil$ calls suffice. This uses a counter of $O(\log n)$ bits and a precomputed threshold. No cost for state preparation or synthesising the meter is included.

The first $r$ factors are maximised at $T_r$ on the permitted band. For the tail put $x=\sin^2 u$, $x'=4x(1-x)=\sin^2(2u)$ and $V(x)=3/2+x$. Then

$$
 (3/4)V(x)-xV(x')=(4x+2)(x-3/4)^2.
$$

Multiplication telescopes to $D(t)\le\sqrt{5/3}\,B_r$. We need a little more for ideal visibility, because a rare sign can be more informative than a mean gap suggests. For $M|t|\le1$, all factors are increasing in $|t|$ up to $T_m$. Bound the first by $|t|/2$ and use $\sin(T_m/2)\ge 2/(3M)$. This gives $D(t)\le(3/4)M|t|B_m\le M|t|B_r$.

Write $p,q$ for the plus probabilities, $\mu=p+q-1$. Their midpoint uses all $M$ consecutive levels. Thus

$$
 |\mu|\le |M^{-1}\textstyle\sum_{f=0}^{M-1}e^{ift}|=L,\qquad
 1-L^2\ge \tfrac1{80}\min(1,M^2t^2).
$$

Indeed when $M|t|\le4$, average $1-\cos((f-g)t)\ge (f-g)^2t^2/12$ over the full square of levels. The inequality follows from decreasing $\sin x/x$ on $[0,2]$, and the mean of $(f-g)^2$ is $(M^2-1)/6$. Otherwise the geometric sum gives $L\le\pi/(M|t|)<\pi/4$.

The squared Hellinger distance $h^2=1-\sqrt{pq}-\sqrt{(1-p)(1-q)}$ is at most $(p-q)^2/(1-\mu^2)$, by rationalising both square-root differences. At $t=0$ it vanishes directly. Hence every query has $h^2\le b=(400/3)\eta^2 B_r^2$. For adaptive queries condition on the same past and any common random seed. Summing the square roots of the two path probabilities over the next sign decreases their total affinity by at most $b$ each step. Pad early stops. After $n$ steps total variation is at most $\sqrt{2nb}$ by Cauchy–Schwarz. The required pair of errors needs total variation at least $1/3$, giving $n\ge1/(18b)$. This includes $\eta=1$.

An unknown additive bias bounded by $\epsilon$ per plus probability leaves the threshold test valid with gap $\eta B_r-2\epsilon$ when positive. If $2\epsilon\ge\sqrt{5/3}\,\eta B_r$, adversarial biases can return the same midpoint at every setting. These statements allow different biases under the two alternatives.

## What this establishes

These are genuine orthogonal labels in the specified sector. No argument assigns each a distinct smooth metric, establishes typicality, or predicts black hole entropy, thermalisation or a horizon. [LLM, introduction](https://arxiv.org/pdf/hep-th/0409174) distinguishes the semiclassical droplet description. Coherent access to an implementation, shared quantum processing across preparations or exposing the sampled level changes the resource problem.

Search on 28 December 2026 supplemented the shared microstate review with power-sum collisions, moment probes, query complexity, Prouhet partitions, radar nulls, Fourier maxima, diffraction and binary testing. Web searches included arXiv, recent work and indexed GitHub and Zenodo pages. We make no priority claim.

* [Nguyen, Theorem 3](https://arxiv.org/pdf/1411.6168) gives the equal-power construction. [Generalised dominance, §5](https://arxiv.org/pdf/2305.06768) treats shifted power sums. [Quantum detection of projectors, §§2–3](https://arxiv.org/pdf/2303.12154) permits controlled unitaries and phase estimation.
* [Doppler tolerance](https://arxiv.org/pdf/1406.2076) uses related nulls. [Thue–Morse scaling, §3, Lemma 3.7 and Remark 3.8](https://arxiv.org/pdf/1810.06949) covers the global exponent. The telescoping estimate above suffices here. [Simple binary testing, §2](https://arxiv.org/pdf/2403.16981) gives the statistical context. Our calculation specialises these ingredients to a restricted sign meter with a variable band and a check at ideal visibility.

Run [micro.py](micro.py) for finite checks. What remains open here is whether local CFT probes can realise this meter at controlled cost, and whether any comparable law survives in an ensemble with a verified gravitational interpretation.
