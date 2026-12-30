# Reading a continuous phase in one of N bins

OpenAI Codex derived the bounds and local coefficient before opening the
frozen prediction. After reading it I corrected a missing output phase in
the witness and added the finite example below. The question for clock
metrology is how much timing information can escape while the clock still
works. The first possible failure is a
hidden record in discarded systems. Keep the full purifying environment.

## Exact upper boundary

Let $R_i=|r_i|$, zero off the finite support, and let
$h_d=\sin(\pi d/N)/(\pi d/N)$, with $h_0=1$. The clock labels $b,c,k$
run from $0$ to $N-1$. Take the squared pure-state fidelity, averaged over
uniform phase and all outcomes. Assume all ancillary systems besides the
specified battery start in a definite energy, set to zero.

For an energy-preserving dilation write $v_{kbi}^j$ for the vector left
after taking output clock component $k$ and pointer component $j$ on input
$|b,i\rangle$. Its energy is $b+i-k$. Put
$x_{kbi}=(\sum_j\|v_{kbi}^j\|^2)^{1/2}$, setting invalid terms to zero.
Then $\sum_k x_{kbi}^2=1$ for every input. The following bounds hold.

$$
p\le P(x)=\frac1{N^2}\sum_{q,b,c,k}R_{q-b}R_{q-c}h_{b-c}
 x_{kb,q-b}x_{kc,q-c},
\qquad
F\le G(x)=\frac1{N^2}\sum_{i,d}R_i^2
\left(\sum_b x_{b+d,b,i}\right)^2 .
$$

For the date, tracing out the other outputs forces the same total energy
$q$ on both sides. Integrating each bin gives $h_{b-c}$ and the centre
phase. Apply Cauchy–Schwarz over the pointer and garbage. For fidelity,
the return amplitude contains harmonics $d=k-b$. Phase averaging leaves
equal $d$ only, and the garbage energy $i-d$ then forces equal $i$.
The triangle inequality gives $G$.

Both bounds are attained at once by taking

$$
v_{kbi}^j=N^{-1/2}x_{kbi}\exp(2\pi\mathrm i j(b-k)/N-\mathrm i\arg r_i)
|i+b-k\rangle .
$$

Choose arbitrary phases at zeros. The phase $-2\pi jk/N$ matters.
Omitting it preserves the date but prevents alignment at fixed $d$ for
the return test. Different $q$ sectors are orthogonal.
At fixed $q$ the pointer Fourier sum annihilates the overlap of distinct
inputs. Complete this isometry within each total energy. The available
battery margins suffice. Thus the exact maximum with $F\ge f$ is the
maximum of $P$ subject to $G\ge f$ and the stated column norms. In the
variables $x^2$ both objectives are concave sums of geometric means and
linear terms. This also gives a finite second-order cone programme.

## Maximum date need not imply a unique survival score

The scalar products over $k$ in $P$ are at most one. All equal one if
$x_{kbi}=y_k$ for any nonnegative unit vector $y$, so the unrestricted
date optimum for a uniform battery of length $L$ is precisely the
[P63 prediction](FREEZE.md). A shift by $d$ leaves $\max(0,L-|d|)$
overlapping levels. Counting the shifts which include both $k$ and
$\ell$ in $G$ gives

$$
G=y^\top T y/N^2,\qquad T_{k\ell}=N-|k-\ell|.
$$

For $N=5$ the frozen flat $y$ gives $0.68$. Choosing instead
$y=(15,18,19,18,15)/\sqrt{1459}$ gives $25061/36475>0.687$ with the
same date score at every $L$. This is a feasible improvement. Optimising
at fixed maximum date can also use dependence on $q$. In particular at
$L=1$ simply leave the clock alone and guess.

## Sharp limit for small disturbance

Write $S_{di}=\sum_b x_{b+d,b,i}$ and sum over $0<|d|<N$ below. For
$F\ge1-\epsilon$, Cauchy–Schwarz on the $N-|d|$ entries gives

$$
N^2\epsilon\ge N^2(1-G)=\sum_{i,d\ \mathrm{including}\ 0}R_i^2
\left(N\sum_b x_{b+d,b,i}^2-S_{di}^2\right)
\ge \sum_{i,d\ne0} R_i^2\frac{|d|}{N-|d|} S_{di}^2 .
$$

The same middle expression bounds the sum of the weighted off-diagonal
squares from above. In $P$ the equal-input terms give $1/N$. Products of
two off-diagonal entries contribute $O(\epsilon)$ by Cauchy–Schwarz,
and the remaining gain is bounded by
$2N^{-2}\sum_{i,d\ne0} R_i R_{i-d} h_d S_{di}$. Hence for fixed battery

$$
p_{\max}(F\ge1-\epsilon)=\frac1N+\frac2N\sqrt{A\epsilon}+O(\epsilon),
\quad
A=\sum_{i:R_i>0}\sum_{0<|d|<N}
 R_{i-d}^2 h_d^2\frac{N-|d|}{|d|}.
$$

Indeed choose $x_{b+d,b,i}=t h_d R_{i-d}/(|d|R_i)$ on the support for
each allowed nonzero shift, normalising with $x_{bbi}$. This makes the
off-diagonal inequalities equalities to leading order.
$1-G=t^2 A/N^2+O(t^4)$ and $P-1/N=2tA/N^2+O(t^2)$. If $A=0$ no pair
can interfere and the date is always random. The expansion need not be
uniform as an occupied battery amplitude tends to zero.

## What leaks out

Absorb the battery into the isometry $V$. Let
$u_d=N^{-1}\sum_b\langle b+d|V|b\rangle$ be vectors in the full
environment, pointer included. Then $F=\sum_d\|u_d\|^2$.
Cauchy–Schwarz gives
$\sum_{d\ne0}\|u_d\|^2\le (N-1)(1-\|u_0\|^2)/N$, since at most
$N-1$ entries contribute to each and the diagonal entries consume at
least $N\|u_0\|^2$ of the total squared norm $N$. So
$1-\|u_0\|^2\le N(1-F)$. With $e$ the unit vector along $u_0$ (arbitrary
if zero), the phase-averaged squared overlap with $|\psi_\phi,e\rangle$
is at least $\|u_0\|^2$. Contractivity under partial trace and concavity
of the square root give

$$
\mathbb E_\phi\,\tfrac12\|\rho^{\rm out}_{E,\phi}
-|e\rangle\langle e|\|_1\le\sqrt{N(1-F)} .
$$

Perfect return precludes any phase record even in the joint environment.
It permits a perfect record that an interaction happened, for instance a
degenerate flag flipped independently of the phase. Fidelity alone cannot
bound the change relative to a specified untouched environment. The
sharp finite-disturbance external trace-distance bound remains a separate
question.
