# Q0243 · A uniform inverse for both examples

[Overview](README.md) · [Prior work](prior-work.md) · [Source](https://arxiv.org/abs/2612.35637)

**Claim.** Assumption (A) after (B.39) holds for all four classical series
of maximally supersymmetric Yang–Mills theory (SYM) and for the unequal
ranks in Laufer's theory, on both sheets. We fix the parameters strictly
inside (B.16), with $\Im\omega>0$, and let $N$ grow. The constants may
depend on these parameters. The claim concerns sufficiently large ranks.
It gives no lower bound uniform up to a wall.

We also obtain a convergent product for the determinant of the normalised
Jacobian, including at the nearby solution of the equations. This matters
because bounding each eigenvalue separately would still allow a correction
linear in rank to the logarithm. Everything below concerns one branch.

## 1. Conventions and test

Use the maximum coordinate norm in (B.32), on the zero-sum subspace
at each unitary node. Extending by the identity on the constant modes
leaves determinants on those subspaces unchanged. Write $t=u_{\rm basic}/\omega$, $P=\gamma h^\vee$,
$Q=\exp(-2\pi i/\omega)$ and $y_I=\tilde y_I$ of (B.6). Thus
$|y_I|,|Q/y_I|<1$. Set $z_I=y_I$ for $\eta=-1$ and $z_I=Q/y_I$
for $\eta=+1$. A weight $w$ adds, in row $j$ on node $a$, the following
term to $F'(0)-I$, by differentiating (B.10) in (B.32),

$$
\frac{w_j w_k}{P_a}
\sum_{m\ge 1}
\frac{z_I^m e^{2\pi i m\eta w(t)}-(Q/z_I)^m e^{-2\pi i m\eta w(t)}}
     {1-Q^m}.
$$

Project unitary inputs and outputs to zero mean in this correction. All coefficients decay geometrically.
All tails beyond $M$ cost $O(e^{-b M})$ in maximum row sum for some $b>0$,
since only $O(P_a)$ weights touch each coordinate. The same holds in
maximum column sum by bounded rank ratios and the projection bounds.
We use $M=\lfloor N/4\rfloor$ for large $N$. Polynomial factors in a
geometric error can always be absorbed by reducing $b$.

## 2. The classical series

Put

$$
c_m=\frac{\sum_{I=1}^3(z_I^m-(Q/z_I)^m)}{1-Q^m},\qquad
\lambda_m=1-c_m=\frac{\prod_{I=1}^3(1-z_I^m)}{1-Q^m}.
$$

The last equality uses $\prod z_I=Q$ from (3.11) and (B.16).
Each $\lambda_m$ is nonzero and they tend to one, so
$\sum_m |c_m/\lambda_m|<\infty$. This scalar factor already occurs
in [Mamroud's unitary computation](https://arxiv.org/abs/2212.11925).

For $A_{N-1}$ the $N$ points $t_j=(N+1-2j)/(2N)$ form a full grid
modulo one. At frequencies $1\le m\le M$ the pair of opposite roots
gives $-c_m$ times the sum of the projections onto frequencies $m,-m$.
Indeed the term from $e_j-e_k$ and its negative has kernel
$2c_m\cos(2\pi m(t_j-t_k))$ multiplying the difference of input
coordinates, divided by $N$. The cosine has zero row sum. Both projections
have maximum row sum one and preserve the zero-sum space.

For $B,C,D$ use $j=1,\ldots,N$ and the following data. Write
$x_j=2\pi m t_j$, $s_j=\sin x_j$, $C_m=\sum_j\cos x_j$.

| Type | $P$ | $Pt_j$ | $2C_m$ for $0<m<P$ | extra pair of roots |
| --- | ---: | ---: | ---: | --- |
| B | $2N-1$ | $N-j+1/2$ | $(-1)^m$ | $\pm e_j$ |
| C | $2N+2$ | $N-j+1$ | $-1-(-1)^m$ | $\pm2e_j$ |
| D | $2N-2$ | $N-j$ | $1+(-1)^m$ | none |

These sums follow by reflecting the grid about zero. The full periodic
grid has zero sum, and only the endpoints at zero or one half are
duplicated or missing. Sines vanish at either endpoint. Hence for
$m,n\le M$ the vectors $s_m=(\sin(2\pi m t_j))_j$ have
$s_m^T s_n=P\delta_{mn}/4$ by full-grid orthogonality.

At frequency $m$, the roots $\pm e_j\pm e_k$ give off-diagonal
entries $-4c_m s_j s_k/P$ and diagonal entries
$4c_m\cos x_j(C_m-\cos x_j)/P$. Including the last column of the table
therefore gives

$$
F'(0)=T+D+E,\quad
T=I-\sum_{m=1}^{M} c_m \Pi_m,\quad
\Pi_m=4s_m s_m^T/P,
$$

$$
D_{jj}=\frac1P\sum_{m=1}^M c_m
\left[4 C_m\cos x_j-4\cos(2x_j)
+2\,{\bf1}_B\cos x_j+8\,{\bf1}_C\cos(2x_j)\right].
$$

Here $E$ is the tail. In particular $\|D\|_\infty=O(1/N)$ and
$\operatorname{tr}D=O(1/N)$, the second by the table at $m$ and $2m$.
Each projection has maximum row sum at most $4N/P$. In type A take
$\Pi_m$ to be the sum of the two Fourier projections and $D=0$.

Orthogonality gives the actual inverse of the leading matrix,

$$
T^{-1}=I+\sum_{m=1}^M (c_m/\lambda_m)\Pi_m.
$$

It is bounded in maximum row sum uniformly in $N$. Multiplication by
$D+E$ costs $O(1/N)$ in that norm. A geometric series proves (A) and
$F'(0)^{-1}=T^{-1}+O_\infty(1/N)$. This step avoids any inference
from eigenvalues alone.

In particular the common $B,C,D$ limit of the norm in the source is

$$
1+\max_{0\le x\le1/2}\int_0^{1/2}
\left|4\sum_{m\ge1}\frac{c_m}{\lambda_m}
          \sin(2\pi m x)\sin(2\pi m y)\right|\,dy .
$$

The error is $O(1/N)$. The kernel is Lipschitz by geometric decay,
so the row sums and the maximum are Riemann approximations with that
error. Separating the identity changes the diagonal contribution by
at most twice the kernel bound divided by $P$.

## 3. Laufer's two different ranks

Here $P_1=N$, $P_2=2N$. Use the two full unitary grids and choose the
weight of $B$ as in (E.7), namely $e_j^{(1)}-e_k^{(2)}$, with the opposite for $A$.
Exchanging the labels transposes the unscaled off-diagonal coefficients.
Put $z=\exp(2\pi i\eta(\omega-\eta/2)/(4\omega))$.
The charges in §3.2 give

$$
Q=z^8,\qquad z_\Phi=z^2,\qquad z_\Psi=z^3,\qquad z_A z_B=z^4.
$$

At frequency $m$ write $v=z^m$, $a=z_B^m$, $b=z_A^m$. Use the
vectors $e^{2\pi i m\eta t_j}$ on each node. With coefficients in
this unnormalised basis the matrix of the low modes is

$$
L_m=
\begin{pmatrix}
1 & -2(a-v^8/b)/(1-v^8)\\
-(b-v^8/a)/(2(1-v^8)) &
1-(v^2+v^3-v^6-v^5)/(1-v^8)
\end{pmatrix}.
$$

Indeed, diagonal sums over the other grid vanish. For the first row
the coefficient of $e^{2\pi i m\eta(t_j-t_k)}$ comes from the first
exponential of $B$ and the second of $A$. Summing over $2N$ points
and dividing by $N$ gives the factor two. The reverse sum gives one
half. Only the second node has adjoints. For opposite frequency
interchange $a,b$ in the off-diagonal entries. No complex conjugation
of the parameters is involved.

Since $ab=v^4$, the determinant on either sign reduces to

$$
d_m=1-\frac{v^2+v^3-v^6-v^5}{1-v^8}
      -\frac{v^4}{(1+v^4)^2}
    =\frac{(1-v^3)(1-v^7)}{(1+v^2)(1+v^4)^2}.
$$

It is independent of the baryonic potential and nonzero since $|v|<1$.
The inverse itself can still depend on that potential. On the omitted
modes the truncated matrix is the identity. Each coefficient extraction
is an average against a unit phase and each reconstruction has norm one.
Consequently the sum over signs and frequencies of the maximum row norms
of $L_{\pm m}^{-1}-I$ bounds the correction to the identity in the
physical norm. This sum converges by geometric decay. Adding back the
tail proves (A) for the unequal ranks, without requiring a common
finite Fourier basis for the two grids.

## 4. Determinant on the nearby solution

In the notation of (B.32) let $\delta$ be the Newton solution on the
branch with zero logarithmic right-hand side. Proposition B.1(ii) now
applies. In scaled coordinates $d=\delta/\omega=O_\infty(1/N)$.
For Laufer the error in the starting equations involves only frequencies
at least $N$, since both grids are full. The uniform inverse and the
Lipschitz estimate (B.35) then give $d=O_\infty(e^{-bN})$. In type A
the starting solution is exact.

For $B,C,D$ let $U=F'(\delta)-F'(0)$. Both row and column sums of
absolute values are $O(1/N)$ by (B.35) and symmetry under transpose.
Also $\operatorname{tr}U=O(1/N)$. Here is the extra cancellation.
At any scaled points $p_j$, put $C_m(p)=\sum_j\cos(2\pi m p_j)$.
The trace at mode $m$ after subtracting the identity is

$$
\frac{c_m}{P}\left[
4C_m(p)^2-2N-2C_{2m}(p)
+2\,{\bf1}_B C_m(p)+8\,{\bf1}_C C_{2m}(p)\right].
$$

This follows by summing the diagonal entries before extracting
$\Pi_m$. At $p=t+d$ and $m\le M$, $|C_m(p)|+|C_{2m}(p)|=O(1+m)$
by the table and the displacement bound, allowing complex $d$.
The $-2N$ cancels on subtraction and the weighted polynomial is summable.
Beyond $M$, the exponential from the imaginary shifts is at most
$e^{O(m/N)}$, absorbed by geometric decay.

In all cases write $F'(\delta)=T+V$ with $T$ the truncated leading
operator above. For Laufer $V$ is exponentially small, as it is for A.
For $B,C,D$, $V=D+E+U$ has both operator and maximum row norms
$O(1/N)$ and trace $O(1/N)$. Here and below the unqualified operator
norm is Euclidean. $T^{-1}-I$ has bounded trace norm by its summable
rank-one decomposition (the two grid sizes differ by at most a factor
of two). Thus $\operatorname{tr}(T^{-1}V)=O(1/N)$. Terms of order
two and higher in $\operatorname{tr}\log(I+T^{-1}V)$ sum to
$O(N\|T^{-1}V\|^2)=O(1/N)$. We obtain at both $\delta$ and zero

$$
\det F'(\delta)=\big(1+O(1/N)\big)
\begin{cases}
\prod_{m\ge1}\lambda_m^2 & A,\\
\prod_{m\ge1}\lambda_m   & B,C,D,\\
\prod_{m\ge1}d_m^2       & \text{Laufer}.
\end{cases}
$$

All products converge to nonzero limits because their factors differ
from one by a summable sequence. In particular the logarithm stays
bounded modulo $2\pi i$. We have used the exact rank in each grid
throughout. Passing directly to a continuous spectrum could have missed
the trace of a diagonal correction.
