# D155 · Independent check of the Bell example and the F06 corrections

The question for a finite observer is whether any calculation on a saved record can replace a joint measurement. An incorrect noise scale, an implicit high-precision record or a local strategy winning the same test would spoil the comparison.

I checked the changes to [F06](../../../papers/foundations/foundations-06/joint.tex) and [SHALLOW](../../bell-settings/observers/SHALLOW.md) against commit 4f7fb58, and reran [bell_check.py](bell_check.py). This is an AI review of the changed arguments and the [finite example](BELL.md). I did not repeat the full proof of either paper, audit circuit synthesis or check external sources.

## Fourteen pairs

I tried a third exact calculation using spin sectors. For spin $j=0,\ldots,7$ the multiplicity is $\binom{14}{7-j}-\binom{14}{6-j}$, taking the second term as zero at $j=7$. In the symmetric power of $d=2j$ spins use the unnormalised sums of strings of each weight as a basis. The change of basis has entries

$$
U_{rw}=2^{-j}\sum_a(-1)^a\binom ra\binom{d-r}{w-a}.
$$

I checked $U^2=I$ in each sector, set $B_{rr}=\operatorname{sign}\cos(\pi(r-j)/3)$ and $A=UBU$, and formed $C_\pm=A\pm B$. The cubic response $(12C-C^3)/16$ has spectrum in $[-1,1]$ since the polynomial increases on $[-2,2]$ and takes values $\pm1$ at the endpoints. Summing the two traces of $(12C_\pm^2-C_\pm^4)/16$ with the multiplicities and dividing by $2^{14}$ gave

$$
S=\frac{148883871047}{68719476736},\qquad
2^{-14}\operatorname{tr}(ABAB)=\frac{5734951609}{17179869184}.
$$

Both calculations in the script agree. For the separate parity control, the four angle differences are $-\theta,\theta,\theta,3\theta$. Each ideal pair contributes a cosine and the fourteen pairs are independent. Even $n$ removes the sign difference between up-count parity and the product of the spin signs.

Rounding and clipping recover the exact count whenever $|sZ|<1/2$, including the two endpoints of the count range. Each of four correlations can lose at most twice the complementary probability. At $s=0.09$ the total loss is below $0.00000318$. The code bounds the exponential in the safe direction by truncating the positive series for its reciprocal. Both claimed lower bounds survive. The smaller win probability exceeds $0.7708$, while $18240/24000=0.76$. With independent trials and fresh independent uniform settings, both one-sided errors are at most $e^{-4.8}<0.01$. The 15-bit tally counts wins, assuming the fixed trial schedule. It excludes the apparatus and temporary workspace.

## Bounds that depend on block size

**FALSE in the earlier draft.** The number of blocks can grow while one block still carries the signal. With $N=n-\lfloor n^{1/4}\rfloor$ and $t=2N^{-1/4}$, each fixed nonzero integer harmonic $k$ of the large block's phase has modulus at most $|\cos(kt/2)|^N\to0$. Hence its noisy phase tends to uniform on the circle. The omitted phase has variance $(n-N)/\sqrt N\to0$, so a sign change has vanishing probability by first excluding a fixed neighbourhood of the two boundaries. The phase noise tends to $0.08$. In the cubic limit the four-factor term averages $e^{-2k^2l^2}$ over nonzero odd harmonics with nonnegative weights of total mass at most one. Thus the limiting score is at least $[9(1-0.08(2/\pi)^{3/2})-e^{-2}]/4>2.124$.

With $k=o(n)$ uniformly, the replacement argument works. Test the effective effect against any positive input matrix. Moving the partial transpose across the trace transposes the full effect and the reference state on matching blocks. The resulting trace of two positive operators is nonnegative. The replacement therefore falls under Theorem 1. Write $D(P\Vert Q)=D(P\Vert P')+\mathbb E_P\ln(P'/Q)$ in nats with the settings included. The first term is at most $\ln(1+\epsilon)$. In the second, keep only the positive part before using domination. Restoring the negative part under $P'$ costs at most $\int_{P'<Q}(Q-P')=\mathrm{TV}(P',Q)$. This proves the stated bound even for continuous counts. For uniform CHSH settings $S=8p_{\rm win}-4$, so multiplying the replacement win bound by $1+\epsilon$ gives $2+6\epsilon+o(1)$ for bounded $\epsilon$.

The lattice correction keeps every bit. The full output projector is dominated by the product of the selected interior projectors, which is the direction needed for (1). Complete cubes cover a fraction tending to one for fixed dimension and side $o(n^{1/D})$. With $o(\sqrt M)$ clean ancillas one can also omit every cube containing an ancilla, losing $o(M)$ cubes. The count for arbitrary connectivity uses the distinct scale $\sqrt n/2^{10d}$. I re-read the revised hardware table, which now states the block-size and noise conditions. The proposed feedback circuit remains unchecked.

## Other corrections

* In §3, $k\le c''n/\ln n$ gives $e^{-cn/k}\le n^{-1/6}$ for sufficiently small $c''$. The displayed $s^{-2}$ estimate uses $0<s\le n^{1/4}$. Adding independent Gaussian noise gives the vanishing conclusion above that range. The spin-zero vector block vanishes by rotational invariance. The squared length identity uses the good sectors, where the positive-part truncation is inactive.
* In Lemma 4(b), $\cos(\xi\cdot w)$ can be negative. The quadratic lower bound is valid everywhere. On the event $\Gamma\ge cMh\,I$, the remaining product is at most $\exp(-cMh|\xi|^2/2)$ on the low-frequency ball, so the correction is $O(R^3|w|^2(Mh)^{-5/2})$. In (c), all $L\ge M/2$ normal factors give the Gaussian integral $O((Lh)^{-3/2})$ near zero. Above $\alpha|\xi|=1$, keep four factors for integrability and gain $e^{-(L-4)/6}$ from the rest. Four alone would lose the power of $M$. If $z\varepsilon_M>1$, the trivial squared Hellinger bound of 2 suffices.
* In §5, the product of spin signs equals $(-1)^{n-\#\mathrm{up}}$. At odd $n$, negating Bob's last result is necessary for the stated parity convention. With the fixed $x$ basis and correction $-\alpha$ both $x$ correlations are one, while the $z$ terms cancel. The score is exactly 2 at zero noise. The unbounded rounding formula crosses 2 at approximately $0.344317$ counts. The finite test above uses clipping and a tail bound instead.

## The filter and noise constant in §4

I flagged the units of the $x$ shift and the averaging of Gaussian mixtures during review, then checked the revised text. The $tJ_x$ readings are already phases, so only the $J_z$ readings need another factor of $t$. Conditioning on a filter outcome weights the normalised trace by $G_\alpha^2$. For even filters the two signs of the limiting charge have equal weights within a bin. For fixed real frequencies the commutator rotation has leading angle of order $t^2$ and remainder $O(t^3)$. The cross term in the logarithm of the trace is $O(\bar n t^5)=o(1)$.

For eigenvalues $x,x'$ of $tJ_x$, the overlap of the two square-root Gaussian densities with variance $k_i/2$ equals $\exp(-(x-x')^2/(4k_i))$. Thus averaging the reading gives a random rotation with angle $tZ/\sqrt{2k_i}$. In the filtered commutator limit the resulting phase error at charge $h_i$ has variance $h_i^2/(2k_i)\le k_i/2$. The expressions for $r,u$ hold component by component. Averaging those values preserves the bound. Substituting one overall variance into the exponential would generally fail.

With $H=2/\sqrt m$, $t=2n^{-1/4}$, so $\nu=\lim ts\le2c$ along any convergent noise subsequence. Equality holds at $s=c n^{1/4}$. The gain coefficient is $g=1/4-(9/4)(2/\pi)^{3/2}\sqrt{0.02}=0.08837159\ldots$. For $c\le0.0193p_m$,
$$
g p_m-\tfrac92(2/\pi)^{3/2}c
\ge [g/0.0193-\tfrac92(2/\pi)^{3/2}]c
\ge 2.293c .
$$
This leaves the claimed $2c$ after allowing $0.29c$ error. The revised text uses the full coefficients, which matters at this precision.

## Verdict and scope

I found no remaining error in these corrections or the two finite score bounds. For $T$ independent trials the Pinsker estimate in BELL follows by comparing to a product of near-minimising local laws and converting bits to nats. Neither example certifies joint measurement at fourteen pairs. Excluding a specified maximum block size with a finite sample still requires a quantitative bound at the chosen $n,s$.
