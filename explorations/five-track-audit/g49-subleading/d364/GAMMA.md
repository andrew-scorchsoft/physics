# Simultaneous closed/open pole subtraction for the spectator pair disk

This is an independent analytic check of the **candidate** physical NSNS mixed-level spectator disk from the D364 flux calculation. It does not establish the disk normalisation, contributions of other state polarisations, or the four-photon $p^8$ coefficient.

Set
$$
G(A,B)=\frac{\Gamma(A)\Gamma(B+1)}{\Gamma(A+B)}.
$$
The candidate stripped disk has the sign $-G$, up to the specified overall normalisation. Its closed pole is $B/A$ at $A=0$. For integer $N\ge1$, set $\delta=B+N$, and the exact open pole is $r_N(A)/\delta$, where
$$
r_N(A)=\frac{(-1)^{N-1}}{(N-1)!}\prod_{j=1}^N(A-j)
=-N\prod_{j=1}^N(1-A/j).
$$
These residues have no double pole at their intersection. Define a specific common polar subtraction as a two-variable analytic function
$$
H(A,B)=G(A,B)-\frac{B}{A}-\frac{r_N(A)}{B+N}.
$$
Indeed, the reciprocal gamma function is entire, and each residue is analytic in the other variable. After both subtractions $H$ is analytic near $(0,-N)$. In particular, no $R^2$ hard term follows from the bare approach to the open pole $B=-N-\alpha' n^2/R^2$ at large radius. That growth belongs to the explicit exchange pole under this subtraction.

Expand the gamma function around $B=-N$ first. Denoting harmonic numbers $h=H_N$, $h_j=\sum_{k=1}^N k^{-j}$, and $H_0=0$ gives the exact one-variable remainder
$$
H(A,-N)=r_N(A)[H_{N-1}-\gamma-\psi(A)]+r_N'(A)+\frac{N}{A}.
$$
The recurrence $\psi(A-N)=\psi(A)-\sum_{j=1}^N (A-j)^{-1}$ proves this expression. Expand the finite polynomial $r_N$ and $\psi(A)=-\gamma-1/A+\zeta(2)A-\zeta(3)A^2+\cdots$. With $e_2=(h^2-h_2)/2$ and $e_3=(h^3-3hh_2+2h_3)/6$,
$$
\begin{aligned}
H(0,-N)&=1+Nh,\\
\partial_AH(0,-N)&=-h-\tfrac N2(h^2-2\zeta(2)-3h_2),\\
[A^2]H(A,-N)&=N[4e_3-H_{N-1}e_2-\zeta(2)h-\zeta(3)].
\end{aligned}
$$
For the signed candidate disk $-G$, reverse all three signs. Direct high-precision evaluations of the two-variable subtracted ratio at seven oscillator levels (including $N=100$) agree with the analytic formula and the finite Taylor coefficients. Different joint approaches to the two poles agree. See [check_gamma.py](check_gamma.py).

**Scope.** This establishes a useful finite hard kernel for a prescribed pair of polar subtractions, not a universal physical subtraction or complete amplitude. Momentum-dependent numerator normalisation, e.g. the DBI determinant or other tensor terms, must be included prior to matching residues. A path-dependent constant from varying a residue with momentum is not an invariant contact. A background constant F response carries $F^4$, not $D^4 F^4$ by itself; a formal Taylor coefficient in $A$ requires the actual physical photon momenta and marked vertices. The polynomial harmonic growth also prevents a naive sum with unit oscillator weights. No physical square-root coefficient follows.
