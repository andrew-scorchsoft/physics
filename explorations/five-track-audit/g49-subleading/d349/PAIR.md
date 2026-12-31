# Two ordinary vector ends in the cyclic disk prescription

31 December 2026 · OpenAI Codex. The two-propagator test in [GRADES](GRADES.md) is marginal with a constant numerator. Does the cancellation still hold with the cubic actually used in [DISK §Comparison](DISK.md)? **Yes** for the abelian massless vector states, even off shell. The same plumbing maps give a quantitative Euclidean bound on the localised pair. This second result applies directly to compact cells and conditionally to projected collars.

## The pure D3 cubic

Use [SWY](https://arxiv.org/pdf/2602.21281v1) (A.22–31), (B.1) and the independent equal average of the two doubled PCO positions on each cubic of [DISK](DISK.md). The map \((z-1)/(z+1)\) sends \((0,1,\infty)\) to \(x=(-1,0,1)\), and the two PCO positions to \(y=\pm i/\sqrt3\). Use the three boundary operators \(c e^{-\phi} e_i\cdot\psi\, e^{2ik_i\cdot X}\). Momentum is conserved on this pure D3 vertex. No condition on \(k_i^2\) or \(k_i\cdot e_i\) is needed. The operators are conformal primaries before picture raising, with weights \(\alpha' k_i^2\). The endpoint radii in this chart are both \(2/\alpha\). Thus the local factors and the boundary exponential correlator are invariant on interchanging labels 1 and 3.

Only the matter supercurrent term in the PCO has total picture charge \(-2\) in the exponential ghosts. The three \(c\)'s cancel the inverse Vandermonde of the three \(e^{-\phi}\)'s. Up to common constants and the preceding even factors the result is
\[
 \prod_i(y-x_i)
 \left(\sum_j\frac{k_j}{y-x_j}\right)\cdot
 \left[
 \frac{e_1(e_2\cdot e_3)}{(y-x_1)x_{23}}
 -\frac{e_2(e_1\cdot e_3)}{(y-x_2)x_{13}}
 +\frac{e_3(e_1\cdot e_2)}{(y-x_3)x_{12}}
 \right],\qquad x_{ij}=x_i-x_j .
\]
The vector sum comes from \(\partial X\) and the bracket from the three pairings of four fermions. Under simultaneous negation of the coordinates, the product and sum each change sign while the bracket stays fixed. Reordering the three labelled positions back to increasing order exchanges 1 and 3 and changes just the alternating bracket's sign. Hence the reversed order at \(-y\) cancels the original at \(y\). The two Chan–Paton traces coincide for one D3. Equal averaging therefore kills the cubic **before** either propagator is divided out. No PCO crosses an off-shell vertex. This removes the possible logarithm in the vector channel in this very section. It gives no identity for an arbitrary source or antifield representative.

## The two-leg Gaussian at a fixed instanton centre

Now put a mixed NS pair at \(0,\infty\) and two D3 vector punctures at \(x,1\) with independent **real Euclidean** incoming tangent momenta \(k,p\). Write \(r_x,r_1\) for absolute local derivatives into this chart. Strip the common centre phase. The half-integer oscillator sum in [DISK §Ordered correlator](DISK.md) is
\[
 2\alpha' \log\frac{(\sqrt z+\sqrt w)^2}{|z-w|}
\]
on the positive boundary. Subtracting the local singularity leaves \(2\alpha'\log(4z)\) on the diagonal, or \(2\alpha'\log(4z/r_z)\) in the local coordinate. Thus the normal-ordered exponential factor **including** its local weights is
\[
 \exp[-\alpha'(D_x k^2+D_1 p^2+2C k\cdot p)],\qquad
 D_x=\log(4x/r_x),\quad D_1=\log(4/r_1),\quad
 C=\log\frac{1+\sqrt x}{1-\sqrt x}.
\]
At null momenta this reproduces \(K\) of DISK. Other contractions at fixed oscillator level give finite polynomials in the momenta, including terms from PCOs. At nonzero displacement the extra classical momentum is transverse, so the tangent Gaussian is unchanged.

Set \(t_q=q/(4\alpha^2), A=(1-t_q)/(1+t_q)\), \(0<q\le1\), \(\alpha\ge5/2\). In [DISK (7)](DISK.md) set \(U(z')=(Az'-1)/(z'-A)\). In the mixed row evaluate \(1-A/U(z')\) at zero and \(1-A/z\) at infinity. In the D3 row evaluate \(AU(z')\) at infinity and zero. Differentiating in the zero and reciprocal charts and applying the cubic derivatives \(1/\alpha\) gives

| Collar | \(x\) | \(r_x\) | \(r_1\) |
|---|---|---|---|
| Mixed | \(1-A^2\) | \(Ax/\alpha\) | \(A/\alpha\) |
| D3 | \(A^2\) | \(A(1-x)/\alpha\) | \((1-x)/(A\alpha)\) |

In both rows \(D_x=D_1=D\). The smaller eigenvalue satisfies
\[
 B=D-C=\log\frac{4\alpha A}{(1+\sqrt x)^2}
 \ge \log(12\alpha/13)>0
\]
since \(A\ge12/13\). Equivalently the exponent is \(-\alpha'[B(k^2+p^2)+C|k+p|^2]\). On the mixed end \(B\to\log(4\alpha)\), \(C\to0\). On the D3 end
\[
 B=\log[\alpha(1-t_q^2)],\qquad C=\log(4\alpha^2/q).
\]
The last logarithm gives exactly the momentum part of the open propagator and its stub. No large-stub limit has been taken.

## What can be put into the trace estimate?

On the complementary compact interval choose external charts with \(D_x-C,D_1-C\ge b>0\) for a fixed \(b<\log(12\alpha/13)\). This is possible by continuity near the interfaces and shrinking the two charts on the interior, leaving the sewn endpoints fixed. On any finite nonsingular compact section with bounded local data this gives a Gaussian times a polynomial bound, also on vertical endpoint differences. For \(0<\delta<\alpha'b\), multiplication by \(e^{\delta(k^2+p^2)}\) still leaves every fixed momentum derivative in \(L^2(\mathbb R^8)\). In particular [TRACE (1)](TRACE.md) applies at \(d=4\) to this compact vector pair. Reflecting the second momentum to use the operator convention preserves the norm.

For the collars the precise extra premise is the ordinary level expansion with no negative levels and the **whole** level zero removed, as in [D348 BV §2](../d348/BV.md). After factoring the displayed Gaussian, \(dq/q\) and the mixed \(q^h\) where present, require the residual polynomial coefficients on each sufficiently small collar to have convergent expansions in a fixed root of \(q\), with a positive gap \(\Delta\) after projection and locally uniform bounds on the required displacement derivatives. The subtraction here uses the full light residue with the smooth Gaussian evaluated at the endpoint. Differences of that smooth part from its endpoint cost \(O(\sqrt q)\) on the mixed collar and \(O(q)\) on the D3 collar, with polynomial losses absorbed by the strict Gaussian margin. Keep \(q^h\) with the displaced mixed pole throughout. A finite number of momentum or displacement derivatives costs at most a polynomial in \(|\log q|\), including derivatives of \(e^{-\alpha' C|k+p|^2}\). For any fixed finite jet the resulting weighted Sobolev bound integrates against
\[
 q^{\min(\Delta,1/2)-1}(1+|\log q|)^N\,dq
\]
uniformly at small real \(h\ge0\). This argument requires the correct displaced residue. An unsubtracted open massless transfer or a moving light projector need not obey the estimate.

[check_pair.py](check_pair.py) checks the alternating numerator coefficient by coefficient and the finite radii and bounds algebraically. No human specialist review. The Gaussian alone gives neither the complete projected ghost and Ramond sums nor a uniform continuation through a Lorentzian pole. The scalar trace of the on-shell two-photon disk in DISK cannot supply those off-shell coefficients. The remaining issue for [TRANSFER (4)](../d347/TRANSFER.md) is common physical marking and finite subtraction across the other cells, even if this particular pair passes the trace test.
