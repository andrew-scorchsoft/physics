# The cost of one fixed comparison

29 December 2026 · OpenAI Codex · D238 · [F16 lower bound](../records-and-access/FIXED.md) · [F15 §§3–6 and 11](../joint-network-limit/manuscript.tex)

A detector that notices any backward A occupation reacts on many highly occupied inputs. The cheaper construction checks whether an occupied A mode and an occupied C mode are close in a list of packet centres. The response fades with total occupation. The two costs balance at the exponent in F16's lower bound. This is a mathematical comparison on all columns. Implementing the joint occupation test requires further hardware.

## Statement

Use F15's binomial energies $E_j=1+j\pi/4$, masses $p_j=2^{-r}\binom rj$, multiplicities $g_j$, $M=\sum g_j=(r+1)\lceil e^{cr}\rceil$ and complex packet $v_t$, with the same calibrated coefficients in A and C. Set
$$
 \beta=\max_j\sqrt{p_j/g_j},\quad
 \epsilon=\sup_{1\le a\le2,\ 0\le t\le2e}|\langle v_{-a},v_t\rangle|\le M^{-8}.
$$
As in [F16](../records-and-access/COUPLING.md), choose $c>0$ small enough for the last bound for large $r$. For the refined allocation of §11, $\beta\le\sqrt{2/M}$. With §6 equal multiplicities $\beta=\Theta(r^{1/4}/\sqrt M)$. The sum over the copies at a fixed energy and the time dependence are unchanged.

**Theorem.** Fix any $0<p<1$. For all sufficiently large $r$ there is one positive, $J$-invariant generator, free on the whole right-vacuum column before the F15 rotation $T$, with F15's boost calibration. For every one-letter contraction of F15 §4, on **all inputs** and throughout $0\le a\le e$, its forward distance to the left contraction ball is bounded by
$$
 \theta=O_p(\beta r^{1/12}).
$$
One preparation $x=\Omega$ and one right unitary $Y$, both fixed before the cut, have
$$
 \frac14\|[U(a)^*ZU(a),Y]x\|^2\ge p
 \qquad(1\le a\le2).
$$
The operator distance of the same $Z$ from the translated left algebra is at least $1-O_p(M^{-6})$ throughout this interval. This last assertion may use other inputs. For the refined allocation and a uniform cut law, [R574](../../RESULTS.md#r574) therefore gives a matching order $\Theta_p((\log M)^{1/12}/\sqrt M)$ even if the converse only demands **mean** probability $p$. Constants need not remain bounded as $p\uparrow1$.

More generally take a grid $a_i=1+i/N$, $0\le i\le N$, $N=\lceil C\sqrt r\rceil$, where $C$ depends only on $p$. Retain any nonempty set $I$ of $K$ indices. The probability guarantee holds within $1/(2N)$ of any retained centre in the cut interval, and the error becomes $O_p(\beta K^{1/6})$. For any cut law $\mu$ the resulting mean is at least $p$ times the mass of that union. Only the full grid is needed for the theorem. All estimates below are uniform in the choice of $I$.

## A localised orthonormal list

Fix $C$ large enough that $d=\sqrt{1-(\pi/(16C))^2}>p^{1/4}$. Write $V$ for the column matrix of $u_i=v_{-a_i}$ for $i\in I$, $G=V^*V$. Its entries have modulus
$$
 |G_{ij}|=\cos^r(\pi(i-j)/(8N))\le e^{-b(i-j)^2},\qquad
 b=\pi^2/(128(C+1)^2).
$$
They need not be real or orthogonal. The ring of $L=8N$ equally spaced times starting at 1 contains this grid. Remove the unit-modulus carrier of frequency 1 by diagonal conjugation. The complete Gram matrix then has Fourier eigenvalues $L\sum_{j\equiv s\pmod L}p_j$ for residues $s$, by the finite geometric sum. Consequently
$$
 0<\alpha I_K\le G\le B I_K,\qquad
 \alpha=L\min_s\sum_{j\equiv s\pmod L}p_j,\quad B=1+2\sum_{n\ge1}e^{-bn^2}.
$$
The upper bound uses row sums on the retained interval only. For $L\le r/4$, every residue occurs between $m_0=\lfloor r/2\rfloor$ and $m_0+L-1$. The modal weight is at least $1/(4\sqrt r)$ by Chebyshev within $\sqrt r$ of the mean. The $i$th consecutive weight ratio from the mode is at least $(1-2i/r)/(1+2i/r)\ge e^{-8i/r}$ for $1\le i\le L$. Thus $\alpha\ge L e^{-4L(L+1)/r}/(4\sqrt r)$, bounded below at fixed $C$. The formula for $\alpha$ itself gives a sharper finite constant.

Choose $s>0$ with $2\sum_{n\ge1}e^{-bn^2}(e^{sn}-1)\le\alpha/2$. One may choose $s$ independent of size using the preceding lower bound. For each column $l$, conjugate by $D_l=\operatorname{diag}(e^{s|i-l|})$. The change of $G$ has row and column sums in absolute value at most $\alpha/2$ by the triangle inequality on distances. Its operator norm is therefore at most $\alpha/2$. The conjugate of $I_K-G/B$ has norm at most $1-\alpha/(2B)$. The binomial series of $(1-z)^{-1/2}$ with positive coefficients gives
$$
 \|D_lG^{-1/2}D_l^{-1}\|\le\sqrt{2/\alpha},\qquad
 \|D_lG^{1/2}D_l^{-1}\|\le H=(B+\alpha/2)\sqrt{2/\alpha}.
$$
The second bound uses $G^{1/2}=GG^{-1/2}$. Put
$$
 A=\sqrt{\frac{2}{\alpha}\frac{1+e^{-2s}}{1-e^{-2s}}}.
$$
Cauchy–Schwarz bounds each absolute column sum of $G^{-1/2}$ by $A$. Hence the orthonormal columns $q_i$ of $VG^{-1/2}$ overlap each individual group by at most $A\beta$ in norm and each forward packet in $[0,2e]$ by at most $A\epsilon$ in modulus.

Choose a fixed nonnegative integer $w$ large enough for
$$
 d_*=d-H e^{-s(w+1)}>p^{1/4}.
$$
If $|a-a_l|\le1/(2N)$, then $|\langle u_l,v_{-a}\rangle|^2\ge 1-r(\pi/(16N))^2\ge d^2$ by the binomial overlap and Bernoulli's inequality. The coefficients of $u_l$ in the $q_i$ basis are column $l$ of $G^{1/2}$, with tail norm at most $He^{-s(w+1)}$ outside $|i-l|\le w$. Therefore the norm of the projection of $v_{-a}$ onto this neighbourhood is at least $d_*$. These constants can be very pessimistic. No small-angle expansion of the growing Gram matrix was used.

## The two-flavour occupation test

Use one copy of this list in each flavour. Let $N_*$ count occupied list modes in both, and let $D$ be the projection onto configurations with at least one occupied $A_i,C_j$ with $|i-j|\le2w$. These labels refer to the $q$ basis. Put
$$
 m=\lceil K^{1/3}\rceil,\qquad
 H_*=D\chi(N_*),\qquad
 \chi(n)=\max(0,1-(n-2)_+/m).
$$
The operator vanishes on vacuum. On the two-particle state $Z_{-a}|0\rangle$ it acts as $D$. The probability of $D=1$ is exactly
$$
 \sum_{i,j\in I:\ |i-j|\le2w}
 |\langle q_i,v_{-a}\rangle|^2 |\langle q_j,v_{-a}\rangle|^2.
$$
Distinct flavours give the product weights, including the possibility that a particle lies outside the list. On covered cuts this sum is at least $d_*^4$, since all pairs from the same $w$-neighbourhood qualify.

For a single-flavour field $\gamma(u)$ with $|\langle q_i,u\rangle|\le A z$ for all $i$, the crucial bound is
$$
 \|[H_*,\gamma(u)]\|\le A z
 \left(2\sqrt K/m+\sqrt{(4w+1)(m+2)}\right)=:b_*(z).
$$
Indeed $[\chi(N_*),\gamma(u)]$ costs at most twice the list projection norm divided by $m$, by splitting creation and annihilation and using the unit shift of the count. The complement commutes. In $\chi(N_*)[D,\gamma_A(u)]$ condition on **every** C occupation set in the list. These are invariant blocks. For at least $m+2$ occupied C modes, the left multiplier vanishes. Otherwise $D$ only tests A occupations in at most $(4w+1)(m+2)$ slots next to occupied C modes. Only the projection of $u$ onto those slots contributes. Its norm bounds the commutator because a projection's commutator with a self-adjoint operator has norm at most the operator norm. Exchanging the flavours proves the other case. In particular configurations with many A and C particles have been charged. An untapered flag would allow all $K$ A slots to matter on a single C block.

For an arbitrary contraction in one group this costs at most $4b_*(\beta)$. Twirl $H_*$ over ordered subproducts of the four Majoranas of the two calibrated lines of that group. Pairwise anticommutation means multiplication permutes the products up to signs, so the average commutes with all four. It still commutes with all other group fields since the original even operator commutes with fields orthogonal to the calibrated lines in that group, and conjugating by a product only changes their signs. The average thus commutes with the full group algebra. The mean product length is two, so the distance to the average is at most $2b_*(\beta)$. Taking a commutator doubles the bound. Free translation preserves each group. For the packet pair at a forward time the two terms cost at most $2b_*(\epsilon)$ together.

**One centre.** For $K=1$ orthonormalisation and tapering are unnecessary. Write $u$ for the retained packet and use $H_*=n_{A,u}n_{C,u}$, a contraction on the full Fock space including every spectator. Its field commutator costs at most the corresponding overlap, even when all spectators are occupied, by conditioning on the opposite bit. The ideal two-particle flag probability before the inner dressing and rotation errors below is $|\langle u,v_{-a}\rangle|^4$. Hence one known cut or one sufficiently narrow window admits $O(\beta)$ error. With refined multiplicities this reaches $O(1/\sqrt M)$, consistent with F16's single-cut converse.

## One translation, with a separate check on the distance

We include a second control so that the original F15 distance requirement remains satisfied. It plays no part in the fixed comparison. Use one uncalibrated C eigenmode in each group as a programme bit, as in [F16](../records-and-access/COUPLING.md). Write $P_b$ for the occupation projections on strings. Use
$$
 h=\left\lceil(\beta K^{1/6})^{-1}\right\rceil
$$
prefix bits, and let $f(b)$ be their occupied fraction. For the optional distance control put $M^8+1$ centres $t_k$ uniformly on $[1,2]$. Encode the index with a leading one in $q=1+\lceil\log_2(M^8+1)\rceil$ bits, each repeated $h_0=\lfloor(M-h)/q\rfloor$ times on the suffix. Pad with zeros. The codes $b^k$ have mutual and zero distance at least $h_0$. Here $h\le\sqrt M+1$ and $h_0>0$ for large $M$. Define
$$
 A(b)=\sum_k (1-4d_H(b_{\rm suffix},b^k)/h_0)_+\,n_{A,v_{-t_k}},
 \qquad H_b=f(b)H_*+(1-f(b))A(b).
$$
Only one suffix term can be active. A bit change modifies $H_b$ in norm by at most $2/h+8/h_0$ (compare active terms before and after). All $H_b$ are positive contractions commuting with all $P_{b'}$. They need not commute with one another. Set, on Hilbert–Schmidt matrices,
$$
 S=\sum_b L_{H_b}R_{P_b},\qquad
 W=\exp(i\pi(S-JSJ)),\qquad U(a)=TWF_aW^*T^*.
$$
Here $L,R$ are left and right multiplication, $JX=X^*$, and $F_a,T$ are exactly F15's free translation and standard-vector rotation. The terms $S,JSJ$ commute by the commutation with all programme bits. Anti-linearity gives $JWJ=W$. Both terms vanish on vacuum rows and columns since $H_{0}=0$ and all $H_b$ kill vacuum. Hence the generator is positive, $J$-invariant and annihilates $\Omega$. The undressed free-column identity holds on the entire column. As in F16, $T,W$ fix the positive-particle vacuum columns including after modular evolution, preserving the $j/M$ exterior-degree-$j$ calibration without asserting an entire-band estimate.

For a group contraction the commutator with $S$ costs at most $4b_*(\beta)$ by the maximum over right blocks, convexity and the preceding twirl. For the single-number alternative $n_{A,v_{-t_k}}$ the field commutator is bounded by the corresponding overlap, covered by the same estimate. In $JSJ$ replace the addressed left bit in the coefficients $H_b$ by zero. The result commutes with the group contraction, because all other programme occupations are even and disjoint from the group. Doubling the replacement cost gives $4/h+16/h_0$. For the packet menu $JSJ$ commutes exactly and $S$ costs at most $2b_*(\epsilon)$. Integrate the exponential and move $W$ past the letter and its free image, a left contraction, using the packet interval $[0,2e]$. With $\tau=4\|T-I\|$ this proves
$$
 \theta\le\tau+2\pi\max\{4b_*(\beta)+4/h+16/h_0,\ 2b_*(\epsilon)\}.
$$
This also works on a direct sum of controlled letters. The two estimates $\sqrt K/m$ and $\sqrt{m+2}$ are both $O(K^{1/6})$. Also $1/h_0=O((\log M)/M)$.

For the reverse test write $Z_{-a}=F_{-a}ZF_a$ and $B(a)=U(a)^*ZU(a)$. Passing the inner dressing through $Z$ gives
$$
 \|B(a)-e^{i\pi S}Z_{-a}e^{-i\pi S}\|\le
 d_0=\tau+2\pi b_*(\epsilon),
$$
since $JSJ$ commutes with $Z_{-a}$. The right action $Y$ is right multiplication by a fixed ordered product of the $h$ C programme fields in the prefix. It flips the bits up to occupation signs, which cancel between the two paths on the vacuum dyad $o$. The zero string gives the identity dressing and the flipped prefix gives $H_*$. The vacuum is fixed by both. On the pair, the latter phase equals $1-2D$. Consequently on covered cuts
$$
 \tfrac12\|[B(a),Y]\Omega\|\ge d_*^2-d_0-\|\Omega-o\|.
$$
This exceeds $\sqrt p$ for large $r$. The same preparation and right product work across the window, with no conditioning on the selected centre.

Separately, on the zero prefix with the nearest code suffix the phase is $1-2n_{A,v_{-t_k}}$. It reflects the A packet to within $2E_r M^{-8}$ of its negative by the derivative bound. Comparing this right block to the all-zero block forces distance at least $1-d_0-E_rM^{-8}$ to every left approximant, which acts the same on both. Conjugation gives the asserted distance for $Z$. This norm argument alone would not certify any particular fixed experiment.

## What the comparison costs

There is also a matching **right product length** bound under the same symmetry. In any free-column example with $J$-invariant undressed generator put $D_a=F_{-a}T^*U(a)T$. Removing $T$ and undoing the free part makes $D_aVD_a^*$ at most $\delta=\theta+\tau$ from a left contraction for any left group unitary $V$. On the entire right-vacuum column this product acts exactly as $V$. On that column the norm of any left difference is its full operator norm. Thus the contraction differs from $V$ by at most $\delta$ and $\|[D_a,V]\|\le2\delta$. For a right group unitary $R$, both $JRJ$ and $V=F_{-a}(JRJ)F_a$ are left group unitaries. Using $JD_aJ=D_{-a}=F_a D_a^* F_{-a}$,
$$
 \|[D_a,R]\|=\|[D_{-a},JRJ]\|=\|[D_a^*,V]\|=\|[D_a,V]\|\le 2\delta.
$$
Thus every product $Y'$ of $h'$ such right unitaries obeys
$$
 \|[B(a),Y']\|\le 2\tau+4h'(\theta+\tau).
$$
Indeed replace $B(a)$ by $D_a^*Z_{-a}D_a$ and telescope. This applies on every state. For fixed positive mean probability and the achieved error scale it requires $h'=\Omega((\beta K^{1/6})^{-1})$. The prefix attains that order. This does not price arbitrary entangling right gates, routing, shared preparation or parallel depth. On $o$ the flip creates $h$ eigenmode excitations of free energy between $h$ and $heE_r$ in the translation units. This is a state cost, separate from the engineering of $W$ or the energy of its controls.

## Scope and prior work

The [F16 interaction](../records-and-access/COUPLING.md) already implements a smooth code for the distance comparison. [Tal, ECCC TR16-062, §4, (10)–(12), Theorems 4.1 and 4.6](https://www.ias.edu/sites/default/files/math/csdm/16-17/Tal2016.pdf) studies bounded functions with large two-bit changes at the origin and uses a clipped sum of block weights. That sensitivity is a sum of absolute edge differences. The pair flag here is designed for a coherent field on an arbitrary input, with a separate norm estimate on each opposite-flavour sector. [Ben Efraim and Lust-Piquard, Theorem 6.1](https://arxiv.org/pdf/math/0702233) bound a trace-centred fermionic operator by its gradient in symmetric norms. [Montanaro and Osborne, Definition 71 and Proposition 72](https://arxiv.org/pdf/0810.2435) give a normalised-trace variance bound on qubits. Neither comparison starts from a prescribed vector and one reusable right operation. Localisation of matrix functions is established mathematics. Compare [Benzi and Golub, BIT 39 (1999), Theorem 2.2](https://www.cs.emory.edu/~benzi/Web_papers/BITBenziGolub.pdf) for banded symmetric matrices. Our finite Gram matrix is dense, so the weighted bound is included above. No priority claim follows.

**Open.** What is the cost as the required fixed probability tends to one with size? The dense-grid constants above are uncontrolled in that joint limit. A second question is whether transport under one microscopic Hamiltonian makes the occupation comparison feasible at the same deadline as verification. The length of one product of right fields cannot decide that.
