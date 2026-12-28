# Independent spin chain test (P22)

This checks whether a charged chain can reveal a fixed amount of coherence
at the proposed interaction time, a benchmark for D178's speed limit.

The protocol, error tolerance and dephasing control were registered in
[P22](../../registry/predictions.toml) at 1620fd58, before the simulation.
A resolved absolute error above 1e-10 in any predicted gap or a nonzero gap
above that tolerance with an incoherent reference would fail the test.

## NUMERICAL

Run `OPENBLAS_NUM_THREADS=1 python explorations/diamond-observers/check_chain.py`
from the repository root. The test used NumPy 2.3.5 and SciPy 1.17.0. The
acceptance event is an even sum of occupied indices, with sites numbered
from one.

1. Build all $2^{2d}$ spin configurations. Connect each unlike adjacent
   pair to its swap with the registered matrix element. Evolve all four
   combinations of cat signs with a sparse exponential acting on vectors.
   Average probabilities over either sign to dephase that half of the
   input. This method makes no reduction to one particle.
2. Diagonalise the real tridiagonal path for a single particle. For every
   accepted configuration of $d$ particles, take the two minors of the
   propagator from the left and right occupied blocks. The ordered particles
   cannot pass each other on an open path, so these determinants give the
   spin amplitudes. Add the squared coherent sum divided by four, or the
   sum of squares divided by four if either half was dephased. Include the
   stationary empty and filled branches separately.

Both calculations gave these absolute gaps, rounded to ten decimal places.

| d | T/d = 0.4 | T/d = 0.65 | T/d = π/4 |
|---|---:|---:|---:|
| 2 | 0.0662032285 | 0.2155022401 | 0.2500000000 |
| 4 | 0.0012294097 | 0.1380343359 | 0.2500000000 |
| 6 | 0.0000016010 | 0.0656970747 | 0.2500000000 |

Across the nine points the largest discrepancy from
$|\sin(2T/d)|^{d^2}/4$ was below $1.8\times10^{-15}$. Dephasing
the reference reduced every gap below $1.2\times10^{-16}$. Even the
individual acceptance probabilities agreed within $2.5\times10^{-15}$.
This passes P22. It tests an ideal protocol, with no noise or deadline
for collecting the parity bits. It cannot establish optimality.

## Independent bound on the time saved at finite length

I obtained the following argument from the question and P22 before reading
the proposed proof. A smooth weight on a short block of bonds limits the
finite-length loss. The point of the weight is to control the fastest
possible flow across many overlapping bonds, even when one bond can
carry more.

Consider an open chain with occupations 0 and 1. The system is its first
$d$ sites, so there is just one interface to the rest. Compare the positive
cat of the empty and filled system to its equal mixture. The apparatus is
independent of the input and can be purified. Denote the two normalised
branches, including the same apparatus and purification, by $a$ (empty)
and $b$ (filled).

Allow arbitrary terms diagonal in the occupations, including arbitrary
actions on auxiliary spaces in each occupation block. The only off-diagonal
blocks exchange 10 and 01 on neighbouring sites, with operator norm at most
$u(t)$ per exchange. Use $T=\int u(t)\,dt$, so the ordinary elapsed time
with unit hop bound suffices as an upper bound on $T$. The final acceptance
effect $E$ must commute with site occupations. This includes any neutral
readout and classical processing of occupation bits. Any earlier charged
readout operations must count towards $T$.

Choose $2\le L\le d$, $0<s\le1$. Use the last $L$ sites **inside**
the system, setting
$$
g_j=\sin\frac{\pi j}{L+1},\qquad G=\sum_{j=1}^L g_j^2=\frac{L+1}{2},
\qquad f_j=\operatorname{arsinh}(s g_j g_{j+1})\quad(1\le j<L).
$$
If $N_k$ counts the first $k$ sites, define the weighted charge
$F=\sum_{j=1}^{L-1} f_j N_{d-L+j}$. Its values on $a,b$ are zero
and $B=(d-L/2)\sum_j f_j$, respectively, by reflection of the weights.
A hop across the indicated bond changes $F$ by $\pm f_j$ and all other
hops leave it unchanged.

For either sign, write $V_\pm=e^{\pm F}Ue^{\mp F}$ for the tilted
propagator. In the Hermitian part of its generator
$-i e^{\pm F}H e^{\mp F}$ all diagonal blocks vanish. Each remaining
block has norm bounded by $u(t)\sinh f_j=u(t)s g_j g_{j+1}$. To bound
the quadratic form on a unit vector from above, replace each occupation
block component by its norm and use Cauchy–Schwarz on each edge. The
result is bounded by $u(t)s$ times the largest eigenvalue of the scalar
spin hopping matrix on the window with hoppings $g_j g_{j+1}$. Outside
occupations simply label copies of the matrix.

Here is a bound on that eigenvalue without an end correction. In each
particle sector the scalar matrix acts as the sum of its one-body matrix
on the antisymmetric tensor power. A nearest-neighbour hop to an empty
site preserves the order in the wedge basis, so every hopping sign is
positive. Diagonalising the one-body matrix then gives all sums of
distinct orbital energies. Maximising over particle number sums the
positive energies. Write $A$ for the adjacency operator on the infinite
integer path, and $D$ for multiplication by $g$ extended by zero. The
one-body matrix is $DAD$ on its finite support. If $P$ projects onto
its positive spectral space, the desired sum satisfies
$$
\operatorname{Tr}(P DAD)
\le \operatorname{Tr}(P D A_+ D)
\le \operatorname{Tr}(D A_+ D)=\frac{2}{\pi}G.
$$
Indeed $A_+\ge A$ and $A_+\ge0$, with constant diagonal
$\int_{-\pi}^{\pi}\max(2\cos k,0)\,dk/(2\pi)=2/\pi$.
All traces have finite support after multiplication by $D$.

Integrating the norm growth bound gives
$\|V_\pm\|\le\exp(2sGT/\pi)$. Set $M=2E-I$, a contraction
commuting with $F$. Since $a,b$ are orthogonal, the absolute acceptance
gap obeys
$$
\Delta=\tfrac12|\operatorname{Re}\langle Ua,MUb\rangle|
\le\tfrac12 e^{-B}\|V_+a\|\|V_-b\|
\le\tfrac12\exp(-B+4sGT/\pi).
$$
The middle inequality uses $e^F Ua=V_+a$ and $e^{-F}Ub=e^{-B}V_-b$.
From $\operatorname{arsinh}(x)\ge x-x^3/6$ for $x\ge0$ and the sine
eigenvector identity $\sum_j g_jg_{j+1}=G\cos(\pi/(L+1))$, a gap
$\Delta\ge\delta>0$ requires
$$
T\ge \frac{\pi}{4}\left[
(d-L/2)(1-s^2/6)\cos\frac{\pi}{L+1}
-\frac{\log(1/(2\delta))}{sG}\right].
$$
With $L=\max(2,\lceil d^{1/3}\rceil)$ and $s=1/L$ the lower
bound is $\pi d/4-O(d^{1/3})$ for fixed $\delta$. Thus no such
experiment can save a fixed fraction of P22's charged time as $d$ grows.
The estimate only charges the interactions. It gives no upper bound on
the time to deliver the result to one reader.

## Check of the mirror argument and a finite-length counterexample

After writing the bound above I read [the main proof](CHAIN.md). I checked
the reference factor, the central-cut sum, the comparison by positive
orbital energies and the rotation angle in the exterior power. They agree
with the threshold and the contrast claimed there. At odd $d$ the relative
reference phase must compensate the imaginary transition amplitude.
Collecting the parity after exchange is essential to the timing claim.

**FALSE.** The conjecture that the mirror maximises contrast at finite
length below threshold fails. Take any $d\ge2$ and $0<T<\pi d/4$,
in unit hopping bounds. Use the same tuned reference phase and parity.
Call the mirror Hamiltonian $H$ and write $X$ for the unit exchange on bond
$d-1$ alone. Add $\lambda X$ for the first $\epsilon$ units of time,
where $0<\lambda\le1-\sqrt{1-d^{-2}}$. This stays within the hopping
bound. Write $L,R$ for the opposite filled blocks as in the main proof.
Both obey $X|a\rangle=0$ and $XH|a\rangle=|a_2\rangle$ for $a=L,R$,
where $a_2$ is one of the two configurations two hops from that end.
For fixed $d,T$ the new propagator satisfies
$$
U_\epsilon|a\rangle
=e^{-iHT} e^{iH\epsilon}e^{-i(H+\lambda X)\epsilon}|a\rangle
=e^{-iHT}\left(|a\rangle-\tfrac12\lambda\epsilon^2 |a_2\rangle
+ O(\epsilon^3)\right).
$$
Each Hamiltonian is real symmetric and anticommutes with parity $M$,
so $U_\epsilon^\dagger M U_\epsilon=M U_\epsilon^{\mathsf T} U_\epsilon$
(the transpose reverses the pulse order). The gap is one quarter of
the modulus of the $L,R$ entry of $U_\epsilon^{\mathsf T}U_\epsilon$.
The entry retains its phase up to a sign since it is real or imaginary
according as $L,R$ have the same or opposite parity.

Put $N=d^2$, $\theta=2T/d$ and $V=e^{-2iHT}$. In the spin $N/2$
multiplet the second normalised ladder step from either end is the equal
positive superposition of the two configurations two hops away. Indeed
the first hop is unique, and the next two have equal couplings. In the
symmetric product of $N$ spins the second step is a normalised sum over
$\binom N2$ pairs. Its amplitude to reach the far end under $V$ is
$\sqrt{\binom N2}(-i\sin\theta)^{N-2}\cos^2\theta$. Consequently
$$
\frac{V_{L_2,R}}{V_{L,R}}=\frac{V_{L,R_2}}{V_{L,R}}
=-\frac{\sqrt{N(N-1)}}{2}\cot^2\theta.
$$
Combining the two endpoint corrections, the ratio of perturbed gap
to mirror gap is
$$
1+\lambda\epsilon^2\frac{\sqrt{N(N-1)}}{2}\cot^2\theta
+O(\epsilon^3)>1
$$
for sufficiently small positive $\epsilon$. This proves a strict
finite-length improvement at every subcritical positive time. The
expansion at fixed $d$ says nothing about an improvement in the leading
$d^2$ exponent.

### Left open

Can the improvement over $\pi d/4$ at fixed gap grow with $d$, or is
it bounded? The estimate allows a saving of order $d^{1/3}$. The P22
formula itself at $T=\pi d/4-c$ gives a limiting gap
$e^{-2c^2}/4$ for fixed $c$ along even lengths.
