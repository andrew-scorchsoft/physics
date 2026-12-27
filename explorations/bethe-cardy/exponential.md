# Why the three series agree so quickly

[Large-rank formula](limit.md) · [Orbit identity](cancellation.md) · [Inverse bound](inverse.md)

**Claim.** Under the fixed interior hypotheses of [the limit](limit.md)
for B, C and D, the complex remainder in (3.12) differs from (2) of
that note by at most $C e^{-\delta P}$ modulo $2\pi i$ for all sufficiently
large ranks. Here $P=\gamma h^\vee$ is $2N-1,2N+2,2N-2$ respectively.
Both $C$ and $\delta>0$ may depend on the chemical potentials and
$\omega$. In particular there are no further algebraic corrections in
$1/N$ to this orbit. This is an asymptotic claim and allows differences
at every finite rank. It says nothing about the other orbits.

The individual estimates in the earlier calculation allow a term of
order $1/N$. Two facts remove it and all higher powers. The actual
points are the image of a full periodic grid under an analytic change
of coordinate, with a few endpoint corrections. And the diagonal
part of the logarithmic Jacobian cancels the diagonal entries needed
to sum the sine product on that grid.

## 1. A change of coordinate with uniform bounds

We use $p=t+d$, $X_m$, $b_m$, $x_m$, $c_m$, $\lambda_m$, $h_m$,
$u_m$, $\sigma$ and $g_N$ as in [the limit](limit.md). In particular
$\sigma=1$ for B and D and $-1$ for C. Put $\beta={\bf1}_B$ and
abbreviate $g_N$ by $g$ within this note. At a fixed solution its
character coefficients are held constant when differentiating $g$.
The exact equations are

$$
g(y)=-\sum_{m\ge1}\frac{c_m}{\pi m}
       [X_m\sin(2\pi m y)-\sigma\sin(4\pi m y)],\qquad
t_j=\psi(p_j),\qquad \psi(y)=y-g(y)/P.
$$

By the strict inequalities on the fugacities we can fix $a>0$ such
that $|c_m|+|u_m|\le C e^{-am}$. The already proved
$\max_j|d_j|\le C_0/P$ and the undeformed grids give

$$
|X_m|\le C(1+m)e^{2\pi m C_0/P}.
$$

Indeed at $t$ a nonzero full-grid sum requires $m\ge P$, and the
change in each exponential costs at most
$(2\pi m C_0/P)e^{2\pi m C_0/P}$. Fix a width
$0<w<\min(1,a/(256\pi))$. For $P$ large enough that $C_0/P<w$,
$g$ and any fixed number of its derivatives are uniformly bounded on
$|\Im y|\le4w$, by termwise geometric majorants.

For $|\Im x|\le2w$ write $\phi(x)=x+v(x)$, where
$v=g(x+v)/P$. On $|v|\le w$ the right side is a contraction into
that disc for large $P$, uniformly in $x$. Iterating from zero proves
holomorphy and gives $\phi(x)-x=O(P^{-1})$ and
$\phi'(x)=1/\psi'(\phi(x))=1+O(P^{-1})$. Thus $p_j=\phi(t_j)$,
$\phi(x+1)=\phi(x)+1$, $\phi$ is odd, and it fixes $0,1/2$.

In integrals below we change variables $y=\phi(x)$ as if the map
were a real circle diffeomorphism. For holomorphic periodic
integrands this follows also by shifting the integration contour.
Here is a justification that works for the logarithmic ratios too.
Write $g=g_1+i g_2$ with $g_1=(g+g^\#)/2$,
$g_2=(g-g^\#)/(2i)$, $g^\#(z)=\overline{g(\bar z)}$. Both functions
are real on the real line. Replace $g$ by $g_1+\tau g_2$ for
$|\tau|<2$, keeping the coefficients fixed. The bounds and contraction
just given hold uniformly after enlarging the fixed constants. For
real $\tau$ the change of coordinate is real and increasing. All
identities between holomorphic integrals and their transformed
expressions then continue to $\tau=i$ by the identity theorem. We
check the analytic extension for the sine ratios in section 4. This
parameter argument concerns integration only. The deformed functions
need not solve the Bethe equations.

## 2. The grid, characters and quadratic term

Write $G$ for the grid $(j+\nu)/P$ modulo one, $0\le j<P$,
with $\nu=1/2$ in B and zero otherwise. The doubled list
$D=\{t_j,-t_j:1\le j\le N\}$ has the following counting measure,
including repeated points,

$$
D=G+(\sigma-\beta)\delta_0+\sigma\delta_{1/2}.
$$

This follows from the three rows of the grid table in
[the inverse calculation](inverse.md). A sum over the grid can be
replaced with $P$ times the period integral. For a periodic function
bounded by $L$ and holomorphic on a neighbourhood of $|\Im x|\le w$,
the absolute error is at most

$$
2PL\, e^{-2\pi wP}/(1-e^{-2\pi wP}).
$$

Shifting the Fourier integral to the two edges gives coefficients
bounded by $L e^{-2\pi w|k|}$ and the grid keeps only frequencies
divisible by $P$. The shift $\nu$ changes phases only. Iterating the
estimate in two variables costs $O(P^2 L e^{-2\pi wP})$.

Below, $\mathcal E$ denotes a quantity bounded by $C e^{-\delta P}$
with constants independent of rank and of the indicated mode indices.
To make the margins explicit put $M=\lfloor P/16\rfloor$. On the strip
of width $w$, $|\Im\phi|\le2w$. An exponential of frequency at most
$2M$, or a product of two sine factors of frequencies at most $M$,
costs at most $e^{8\pi w M}$ in the quadrature bound. Thus even with
polynomial factors the quadrature errors are exponentially small.
Tails past $M$ of the above geometrically weighted sums, including
$X_m^2$ or $X_{2m}$, are bounded by a polynomial in $P$ times
$e^{-aM/2}$, by the chosen width. One can take, for example,
$\delta=\min(\pi w/4,a/128)$ in the final result by absorbing all
polynomial factors into these margins. In the intermediate estimates
we keep the larger exponents until after any polynomial losses.

Write $g(y)=\sum_{m\ge1} g_m\sin(2\pi m y)$. For $1\le m\le 2M$,
endpoint counting followed by the change of variable gives

$$
\begin{aligned}
X_m&=\sigma b_m+\sum_{x\in G}e^{2\pi i m\phi(x)}\\
   &=\sigma b_m+P\int_0^1 e^{2\pi i my}
                    (1-g'(y)/P)\,dy+\mathcal E\\
   &=\sigma b_m-\pi m g_m+\mathcal E .
\end{aligned}
$$

The Jacobian in this integral is exactly linear in $g'$. Inserting the
defining series gives

$$
\lambda_m X_m=\sigma(b_m-2{\bf1}_{2\mid m}c_{m/2})+\mathcal E,
\qquad X_m=\sigma x_m+\mathcal E,\qquad
g_m=\sigma h_m+\mathcal E ,
$$

where the half-index term is absent for odd $m$. We used
$\inf_m|\lambda_m|>0$, as proved in the inverse calculation.
Consequently the term $U+V$ in (1) of the cancellation argument is
$\sum_{m\ge1} u_m(x_m^2-x_{2m})/2+\mathcal E$ by splitting at $M$.
The coefficient differences for $g$ can also be summed with any
fixed polynomial weight, using the estimates above for their tails.

Since $g$ vanishes at both endpoints,

$$
\begin{aligned}
K(d,d)
 &=\frac1{2P}\sum_{x\in G}g(\phi(x))^2\\
 &=\frac12\int_0^1 g(y)^2(1-g'(y)/P)\,dy+\mathcal E
 =\frac14\sum_{m\ge1}h_m^2+\mathcal E .
\end{aligned}
$$

The apparent correction integrates to zero because $g^2g'$ is a
periodic derivative. Squares here and below are bilinear.

## 3. Separate the diagonal contribution to the determinant

Let $J=F'(\omega d)$ in the notation of (B.32) and define
$L=\operatorname{diag}(\psi'(p_j))$. The scaled equation is
$p_j-t_j-g(p_j)/P=0$. When differentiating it with respect to the
positions, the dependence of $X_m$ on every position contributes
$\partial X_m/\partial p_k=-4\pi m\sin(2\pi m p_k)$. Thus exactly

$$
J=L-\frac4P\sum_{m\ge1}c_m s_m s_m^T,\qquad
(s_m)_j=\sin(2\pi m p_j).
$$

There is no conjugation in the transpose. Take $W$ with columns
$2s_m/\sqrt P$ for $m\le M$ and $C_M=\operatorname{diag}(c_m)_{m\le M}$.
The omitted tail has Euclidean operator norm $\mathcal E$ by
$\|s_m\|_2^2\le N e^{4\pi m C_0/P}$. Now

$$
\begin{aligned}
(W^TL^{-1}W)_{mn}
 &=\frac2P\sum_{x\in G}\phi'(x)
            \sin(2\pi m\phi(x))\sin(2\pi n\phi(x))\\
 &=2\int_0^1\sin(2\pi my)\sin(2\pi ny)\,dy+\mathcal E
 =\delta_{mn}+\mathcal E .
\end{aligned}
$$

Indeed the integrand in the sum is even and the endpoints contribute
zero. In operator norm the entrywise error costs at most a further
factor $M$. The determinant lemma now gives

$$
\frac{\det(L-WC_M W^T)}{\det L}
=\det(I-C_M W^TL^{-1}W)
=\left(\prod_{m=1}^M\lambda_m\right)(1+\mathcal E).
$$

For detail, factor out the diagonal matrix of $\lambda_m$, whose
inverse is uniformly bounded. The remaining perturbation has norm
$\mathcal E$, so its trace logarithm costs at most twice its norm
times the matrix size. The matrix $L-WC_M W^T$ has inverse

$$
L^{-1}+L^{-1}W(I-C_M W^TL^{-1}W)^{-1}C_M W^TL^{-1}.
$$

This costs at most $O(P)$ in operator norm since the middle inverse
is bounded and $\|W\|_2$ is at most its Frobenius norm $O(\sqrt P)$.
Restoring the omitted tail therefore gives another relative error
$\mathcal E$ by the same trace-log estimate. Extending the product to
infinity has exponentially small cost as well. Hence

$$
\log\det J\equiv \log\det L+
                   \sum_{m\ge1}\log\lambda_m+\mathcal E
                   \pmod{2\pi i}.
$$

Only the diagonal factor still needs to be combined with the vectors.

## 4. The sine factors, including the endpoints

On the periodic square define

$$
\Psi(x,y)=2\log\frac{\sin\pi(\phi(x)-\phi(y))}
                          {\sin\pi(x-y)} .
$$

The ratio extends across $x-y\in\mathbb Z$ by taking the derivative.
It is $1+O(P^{-1})$ uniformly on the product of strips of width $w$.
Indeed, translate one argument by an integer to put
$|\Re(x-y)|\le1/2$. Integrating $\phi'-1$ along the segment bounds
the change in the sine argument by $O(|x-y|/P)$, and
$|\sin\pi(x-y)|\ge c|x-y|$ there for a fixed $c>0$. We use the
holomorphic log near one, also in the parameter continuation of
section 1. In particular

$$
\Psi(x,x)=2\log\phi'(x),\qquad
\Psi(x,0)+\Psi(x,1/2)=\Psi(x,-x),\qquad \Psi(0,1/2)=0 .
$$

The second identity is the double-angle formula with
$\phi(1/2)=1/2$. It holds at the endpoints by continuity.

Put $T=\log(S(p)/S(t))$, using the small logarithms of the ratios
for each root. Expanding the ordered double sum over the doubled list
counts the sum and difference roots four times, and also includes
diagonal pairs and pairs with the reflected point. Subtract the former
and adjust the latter for the long roots in C. The short roots in B
give the final term. This yields

$$
T=\frac14\sum_{x,y\in D}\Psi(x,y)
 -\frac14\sum_{x\in D}\Psi(x,x)
 -\frac{\sigma}{4}\sum_{x\in D}\Psi(x,-x)
 +\frac{\beta}{2}\sum_{x\in D}\Psi(x,0).
$$

The sums count labels even when two endpoint labels coincide. The
diagonal term with its minus sign is exactly $\log\det L$ since
$\psi'(p_j)=1/\phi'(t_j)$. Substituting the grid measure of section 2
in the remaining terms gives the exact cancellation

$$
T-\log\det L
=\frac14\sum_{x,y\in G}\Psi(x,y)
 +\frac{\sigma}{4}\sum_{x\in G}\Psi(x,-x).
$$

In fact the mixed terms from the double sum and the short roots leave
$\sigma/2$ times the sum of $\Psi(x,0)+\Psi(x,1/2)$ over $G$.
Combining with the reflected pairs leaves $\sigma/4$ as displayed.
The pure endpoint coefficient of $\Psi(1/2,1/2)$ vanishes and that of
$\Psi(0,0)$ is $\beta(\sigma-\beta)/4=0$.

## 5. Evaluate the two integrals

Write $\ell(y)=\log(4\sin^2\pi y)$ on the real circle. First make
the change of variables for a real increasing map as in section 1.
The integrable singularities of $\ell$ cause no difficulty because
the Jacobian is bounded above and below. The average of $\ell$ is
zero. For the double integral the constant and both linear terms
therefore vanish, and for the reflected integral just the linear
term survives. Explicitly, with integrals over unit periods,

$$
\begin{aligned}
P^2\iint \Psi(x,y)\,dx\,dy
  &=\iint\ell(x-y)g'(x)g'(y)\,dx\,dy,\\
P\int \Psi(x,-x)\,dx&=-\int\ell(2x)g'(x)\,dx.
\end{aligned}
$$

These identities continue to complex $g$ by section 1. The left sides
are holomorphic in $\tau$ by the uniform ratio estimate, the right
sides are polynomials in $\tau$. We never need a branch of $\ell$ at
complex arguments.

Use $\ell(y)=-2\sum_{m\ge1}\cos(2\pi my)/m$ in the integrals. For
example, expand $2\log|1-r e^{2\pi iy}|$ for $0<r<1$ and take
$r\uparrow1$. For $r\ge1/2$ an integrable majorant follows from
$|1-r e^{2\pi iy}|^2=(1-r)^2+4r\sin^2\pi y$. As
$g'(y)=2\pi\sum m g_m\cos(2\pi m y)$, the integral evaluations
and the quadrature estimates now give

$$
\begin{aligned}
T-\log\det L
&=-\frac{\pi^2}{2}\sum_{m\ge1}m g_m^2
   +\sigma\pi\sum_{m\ {\rm even}} g_m+\mathcal E\\
&=\sum_{m\ge1}\left(
   -\frac{\pi^2m}{2}h_m^2+\frac{\pi b_m}{2}h_m
   \right)+\mathcal E .
\end{aligned}
$$

Adding the remaining determinant, character and quadratic terms from
sections 2 and 3 in the exact orbit identity gives (2) of
[the limit calculation](limit.md) with the claimed exponential error.

## What remains open

The width used here is deliberately conservative. What is the leading
exponent and coefficient of the finite-rank difference between D and
the other two series? The argument bounds the error without identifying
which Fourier terms survive. It also does not explain whether B and C
give identical values at finite rank.
