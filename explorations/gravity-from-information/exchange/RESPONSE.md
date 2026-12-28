# Which area responses are invisible even to a fully controlled probe?

28 December 2026 · D139 · [Prior work and failure plan](PRIOR.md)

An excited probe can lose the same energy to two devices with the same number of states at each energy. Suppose a separate meter reads an area label on the receiver, and each label counts states exactly as an entropy–area law requires. Does every possible experiment on the probe tell us what the meter will say?

Here is a negative answer in a finite class, and a family where even changing temperature is expensive. We supply no spacetime, physical horizon or reason for nature to implement the class.

## What an exchange can determine

Use units with level spacing and Boltzmann's constant one. The probe has energies 0 and 1. A finite receiver has levels $j=0,\ldots,L$ of multiplicity $d_j\ge1$, initially in a fresh Gibbs state with per-state weights $q^j/Z$, $q=e^{-\beta}>0$, $Z=\sum d_j q^j$. The same bath can then be reused. A separate observable takes value $a_j$ on shell $j$. We grant $\eta a_j=\log d_j$ when testing the area law, setting $\eta=1$ by choice of area unit. This is shell counting, **not** the entropy of an arbitrary mixture. Realising it as geometric area would require additional physics. The readout is fixed across rival dynamics.

For any joint unitary conserving bare energy, let $t_j$ be the squared Frobenius norm of the block from excited probe and shell $j$ to ground and $j+1$. The opposite block has the same norm by tracing row and column unitarity on the first subspace. Thus $0\le t_j\le b_j=\min(d_j,d_{j+1})$. All parameters can be chosen independently by rotating disjoint pairs *within each total-energy block*, with full rotations and at most one partial rotation per block. No spatial locality is imposed.

Write $s_j=a_{j+1}-a_j$, $w_j=q^jt_j/Z$. For an initially uncorrelated probe of excited probability $p$, the mean bath energy and area increments are
$$
Q=[p-q(1-p)]\sum w_j,\qquad
D=[p-q(1-p)]\sum w_j s_j .
$$
Coherences connect distinct total energies and do not contribute to these diagonal means. Hidden mixtures supply no extra equation. The probabilities use the standard [thermal-operation block sums](https://arxiv.org/pdf/2207.11189#page=31).

**Classification.** For nonzero transfer, $D/Q$ lies in the hull of the slopes. Every value occurs by sufficiently small rotations in at most two blocks. At prescribed positive excited-state loss $W=\sum w_j\le\sum q^jb_j/Z$, fill the boxes $[0,q^jb_j/Z]$ in increasing slope order for the minimum and decreasing order for the maximum. Moving weight to a cheaper unfilled box proves optimality. At fixed $W$ this concerns population data, not a prescribed coherence channel.

The smallest worst-case error of one common coefficient in $D/Q$ over all allowed couplings is half the slope range. The response is universal exactly when $a_j$ is affine in $j$, or equivalently under the counting premise when multiplicities are geometric. Alternatively, restricting couplings can suffice. For species with normalised weight vectors $v_i$, equality requires exactly $(v_i-v_1)\cdot s=0$ for each species. Sufficiently many independent differences force a constant slope. No selection of the ratio, its sign or the existence of exchange follows. This elementary classification is the benchmark.

## Keep the entire controlled experiment fixed

Select $c_j$ pairs between receiver states at $j$ and $j+1$, no receiver state used twice, so $c_{j-1}+c_j\le d_j$ with zero counts outside the range. This **stronger** disjointness is needed here. Couple each pair by the same exchange Hamiltonian
$$
|1,\mathrm{low}\rangle\langle0,\mathrm{high}|+\text{adjoint}.
$$
Sum the terms, adding the bare Hamiltonian. All other states are spectators. Equal pair counts give the same **interaction** spectrum, not necessarily the same joint energy spectrum.

Allow arbitrary operations, memory, adaptive measurements and reference systems on the probe side and any sequence of free evolutions. No direct bath control, access to a purification or interferometric control of the entire bath propagator. Local probe controls can run during an exchange. Within every active pair the Hamiltonian differs only by $jI$, whose phase cancels on that block. Initial bath blocks are incoherent and never mix. Spectators all give the uncoupled process. The controlled experiment therefore has exactly two components, active with probability
$$
\lambda(q)=\frac{(1+q)C(q)}{Z(q)},\qquad
C(q)=\sum_{j=0}^{L-1} c_j q^j ,
$$
and inactive otherwise. The active bath qubit starts with probabilities $(1,q)/(1+q)$. Every transcript, including its conditional quantum output, is a postprocessing of this one classical flag by a channel independent of the matching. This follows block by block for each unnormalised instrument branch, hence also for postselection with its success probability retained.

In fact the flag can be read perfectly. With the same receiver, send an excited probe for time $\pi/2$, measure it and reset it to ground for another such exchange. An active pair finishes the first interaction in its upper state and the second probe leaves excited. A spectator cannot do this. Thus even unlimited contacts give **exactly** the statistical information in a single Bernoulli draw per receiver. This uses a reset with external resources. Conservation is imposed during each exchange.

For one initially excited probe and a full exchange,
$$
W=C(q)/Z,\qquad D=Z^{-1}\sum c_j q^j s_j .
$$
Take $d=(2,4,16,32)$ and $c^+=(1,0,2)$ versus $c^-=(0,3,0)$. Both are feasible. Their polynomials differ by $(1-q)(1-2q)$. At $q=1/2$ even the complete processes agree and $W=1/8$. Yet $D/W$ is $\log2$ versus $2\log2$. The independently specified area meter separates them. These can be two probe species in one controlled Hamiltonian with an inert, degenerate species label and sector-dependent coupling. The comparison uses a fixed species per run. Coherent control of both species together is extra access.

A second temperature generically splits this pair. More generally exact values at $L$ distinct positive weights recover the coefficients by interpolation for known $d$. This is sufficient, not necessary with integer coefficients. In particular a single exact transcendental weight is injective on integer polynomials. None of this establishes stability.

## Exponential cost despite a continuum of temperatures

**Claim.** Let $n$ tend to infinity through multiples of four, $L=n+1$, $m=n/4$. At any weight $q\in[1/16,1/8]$ use
$$
b'_j=\binom nj,\quad
d_j=\begin{cases}
2^{j\bmod 2}b'_j &0\le j\le m,\\
4^{j-m}d_m &m< j\le n+1 .
\end{cases}
$$
Use even edges $c^+_j=b'_j$ for even $j$, zero otherwise, and odd edges for $c^-$. All areas increase. Through $m$ the binomial ratios are at least three, then the factor four dominates every subsequent binomial ratio. Thus each incident count fits and both interactions have $2^{n-1}$ pairs.

Uniformly on the band the two mean area increments per unit transferred energy differ by $2\log2+o(1)$. Both transfer probabilities tend to $1/3$. Yet even choosing temperatures adaptively, the minimum number of fresh receivers for worst-case error at most $1/3$ in identifying which interaction is present is
$$
\Theta\big((17/15)^{2n}\big).
$$
The exponent counts **energy intervals**, not Hilbert dimension. Preparations are independent Gibbs draws with classically chosen temperatures. Joint probe-side quantum memories are allowed. The area meter itself is withheld during identification.

**Proof.** Write $r=(1-q)/(1+q)$. Then $C_\pm=(1+q)^n(1\pm r^n)/2$. Put $J\sim\mathrm{Bin}(n,q/(1+q))$. Its mean fraction lies in $[1/17,1/9]$. Above $m$ its mass is exponentially small uniformly by bounded-variable concentration. The replacement tail of $Z/(1+q)^n$ is at most $2\Pr(J=m)\sum_{k\ge1}(4q)^k$, also exponentially small. Therefore $Z/(1+q)^n=3/2-r^n/2+O(e^{-cn})$ for some fixed $c>0$.

Given transfer, the starting shell has the law of $J$ conditioned on the chosen parity. For $j<m$ the slope is
$$
\log\frac{n-j}{j+1}+(-1)^j\log 2 .
$$
Outside a window of radius $n^{2/3}$ about the mean the conditional probability is $O(\exp(-2n^{1/3}))$ and all actual slopes are $O(\log n)$. Inside, the first term is $-\log q+O(n^{-1/3})$ uniformly. This proves the response separation, without an exponentially rare exchange.

The flag probabilities stay bounded away from zero and one, with gap $(1+q)(1+q)^n r^n/Z=\Theta(r^n)$. Even granting the flags directly, the relative entropy per receiver is at most a fixed constant times $(15/17)^{2n}$ by the Bernoulli chi-square bound. Under adaptive classical temperature choices apply the chain rule, simulating the same protocol conditionally on the flags and chosen weights. The simulation costs no further relative entropy. This also handles joint probe controls because each receiver's conditional dynamics is independent of the hypothesis. Pinsker's inequality gives the lower bound since the decision distributions must differ by at least $1/3$ in total variation. At $q=1/16$, reading each flag and thresholding the empirical mean halfway between the alternatives gives the upper bound by Chebyshev's inequality. This proves the rate.

## What breaks it

The obstruction uses repeated, dynamically isolated sectors, a restricted temperature band and variation of the microscopic area increments on neighbouring levels. If $|s_j-s_*|\le h$ on all accessible edges, the classification already gives $|D-s_*Q|\le h|Q|$. Smooth macroscopic behaviour of the *leading* entropy need not control these increments. Resolving the initial energy shell, giving direct access to the area meter or mixing the sectors changes the problem. At $q=0$ the two parities here are easy to separate. A finite matching is not a thermalising local field theory.

The test concerns an information-to-response arrow **before** null focusing. No substitution of this ratio for Newton's constant is justified. We know neither the stress producing the heat nor any area in square metres. An area law plus unitary conservation alone does not supply the missing physics in this class.
