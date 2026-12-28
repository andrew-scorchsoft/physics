# D117. Independent check of the serial construction

**Verdict. PROVED under the ideal port assumptions in [SECOND.md](SECOND.md).** I tried to force a large energy excursion with a pair outside the operator domain of the Hamiltonian, a nearly luminal mode, a truncation at the top register level and a growing number of carrier copies. None breaks the stated claim. The packet is fixed and known, the amplitudes in the code are unknown, and the bound is on mean free energy. There is no uniform rate over packets.

## What happens to an energetic tail?

Let $d$ equal $\lambda$ on each dyadic shell. Then $d\le\omega\le2d$ as one-particle forms. A selected mode need not be an eigenvector of $\omega$, but it is an eigenvector of $d$. Multiplying the three position shears gives diagonal entries $1-ab=\cos\theta$ and off-diagonal entries $-b=-\sin\theta$ and $2a-a^2b=\sin\theta$. The momentum matrix is the same rotation. Thus every completed triple preserves both total number and $d\Gamma(d)+\sum_j\lambda_j N_j$ exactly. This works even for coherent superpositions with an arbitrary unselected tail. After the last rotation the register receives the original field annihilator with positive sign. A common phase on vacuum and the transferred pair has no effect.

The two active oscillators have mean sum of squared quadratures at most six on entry to a triple. Each shear has matrix norm at most two. Thus even the crude bound $6\cdot 2^6$ suffices for the second moment of the quadrature entering any of its shears. With $0\le\chi\le1$, the actual source gives

$$
\|\sqrt\omega w_\tau\|\le
2\|\eta\|_1\sqrt{2\lambda}+\|\eta'\|_1/\sqrt\lambda .
$$

Here $\dot h=-g$ and the derivative of the bump must be retained for partial pulses. Multiplication by the small shear angle gives a constant. Only three increments to the square root of the ideal field energy need to be counted before the shell bound applies again. For the physical circuit one compares each incoming state with the corresponding ideal state, without adding a fixed allowance at each step.

For endpoint convergence, the discarded spatial tails have $L^2$ norm $O_n(T^{3/2-N})$ for any sufficiently large $N$, after integrating the squared nonstationary phase bound in three dimensions. Complex conjugation reverses the momentum support and keeps the same speed bound. One spatial derivative of the source costs a bounded factor for each fixed prefix, since it either differentiates the cutoff or multiplies a compact Fourier amplitude by momentum. This gives the required uniform bound on $\|\omega w_\infty\|$ at that prefix. Neither argument needs a speed gap uniform in the prefix.

## Does finite compression hide a loss of energy control?

Take $K$ on the field and the $n$ primary oscillator spaces only. Temporary copies have already been uncomputed at each corrected endpoint. For $P_L$ the oscillator level projection, $[N,P_L B P_L]=P_L[N,B]P_L$. No top-level commutator of two compressed quadratures is required. In particular $B_L$ and $[N,B_L]$ have uniform bounds from the number form domain. The field and register factors commute, so the product estimate follows from
$\sqrt{(N_{\rm field}+1)(N_j+1)}\le K$
in their joint spectral representation. In the commutator expectation each factor can act on a different side. This proves the graph and form estimates used in the note.

One domain detail is worth making explicit. Interpret $[K,G]$ initially on finite-particle smooth vectors and then as its graph-continuous extension. Testing against vectors in the range of $P_D=1_{K\le D}$, by graph density, gives the commutator of $K$ with $P_D G P_D$ as the bounded compression of this extension. The range can have infinite dimension. The differential inequalities for the compressed evolution are therefore legitimate. On vectors of total occupation at most $r$, $G$ has norm at most $C(r+2)$ and raises the cutoff by at most two. Iteration gives analytic vectors and hence a core for the self-adjoint generator. On this core $P_D G P_D\to G$ by graph convergence of $P_D$ on $D(K)$. Separately, $G_{L,T}\to G_{\rm ideal}$ there by norm convergence of the one-particle smears and eventual agreement of the register matrices on every fixed finite sector. These two strong resolvent limits can be taken in sequence. Lower semicontinuity passes the uniform graph and form bounds to the uncompressed evolutions.

For a fixed product and $\psi\in D(K)$, its vector error $e$ satisfies $\|K^{1/2}e\|^2\le\|e\|\,\|Ke\|$, with the second factor bounded. Approximation in the form norm and the uniform form bound then cover every finite-mean-energy input, even with infinite energy variance. At a shear entrance the additional comparison is

$$
\|B_L\psi_{L,T}-B\psi\|
\le C\|K^{1/2}(\psi_{L,T}-\psi)\|+\|(B_L-B)\psi\| .
$$

The last term tends to zero by finite-sector density in the number form domain. This avoids a factor growing like $\sqrt L$ multiplying a bare vector error. At each prefix there are finitely many entrances and two code basis vectors. Convergence on these vectors gives operator norm convergence on the code, also after tensoring with a reference. The estimates hold jointly for sufficiently large $L,T_1$, so one can fix a finite $L$ and then allow every sufficiently large radius.

## What is physically assumed?

On each equal-label branch the cell sources add before the displacement norm is taken. The phase correction must include cross terms between cells, as it does for the full source in the note. Orthogonal labels remove cross terms between branches in the field energy. During the copying, transport, reversal and correction gates the free field energy is unchanged. A speed $u>v/v'$ leaves $(v'-v/u)T_i$ of slack on each leg before fixed overheads. This suffices with the assumed arbitrary central gates and unpriced parallel carriers. Noncommuting access to a label during its extended coupling would invalidate the causal argument.

The $1/n$ target applies only to implementation error. For example, with modes in the lowest shell at a sparse subsequence of indices $j_k\ge 2^k$, a normalised sum of double occupations with coefficients proportional to $1/k$ has bounded energy and projection error of order $k^{-1/2}$ at $n=j_k$. The final comparison needs only convergence of that tail in norm. The normalised projected pair and vacuum are orthogonal register vectors for large $n$ and $L\ge2$, which suffices for a single unitary decoder with identical residual state.

The unresolved physical question is whether microscopic matter with its own free energy included can implement these commuting sources, carrier copies and central gates. The proof gives no resource bound for that apparatus or useful dependence of accuracy on radius.
