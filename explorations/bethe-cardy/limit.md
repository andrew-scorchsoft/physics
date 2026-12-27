# The finite term shared by B, C and D

[Overview](README.md) · [Full cancellation](cancellation.md) · [Source](https://arxiv.org/abs/2612.35637)

In §3.1.4 the authors report the same remainder across three series.
Here is an explicit formula for the **large-rank limit**. It involves
only the chemical potentials. It uses the displaced solution, even though
each individual displacement tends to zero.

Use the fixed interior parameters, equal angular fugacities, notation and
Newton branch of [the inverse calculation](inverse.md) for maximally
supersymmetric Yang–Mills theory. Put $\sigma=1$ for B,D and $-1$ for C.
Keep $\lambda_m=1-c_m$, and define

$$
b_m=1+(-1)^m,\qquad x_{2k}=\frac{2\lambda_k}{\lambda_{2k}},
\quad x_{2k-1}=0,\qquad h_m=\frac{b_m-x_m}{\pi m}.
$$

Let $u_m$ be the coefficient of the adjoint character in $U+V$ of
[the cancellation argument](cancellation.md), explicitly

$$
u_m=\frac{\sum_{I=1}^3[A_{Im}y_I^m-A'_{Im}(Q/y_I)^m]-2Q^m}
             {m(1-Q^m)} .
$$

Here $y_I$ is the original (B.6) on **both** sheets. The coefficients
are in the source's footnote 37 and in [the code](check_modular.py).
The remainder in (3.12), after subtracting the exact dimension term
and $\log\Gamma_Z$, tends modulo $2\pi i$ to

$$
\boxed{\displaystyle
\sum_{m\ge1}\left[
u_m\frac{x_m^2-x_{2m}}{2}
-\log\lambda_m
+\frac{\pi i\eta}{4}h_m^2
+\frac{\pi b_m}{2}h_m
-\frac{\pi^2 m}{2}h_m^2
\right].} \tag{2}
$$

All series are absolutely convergent with logarithms chosen near zero
for large $m$ (that is, $\log\lambda_m\to0$). The squares are ordinary
complex squares. The sign $\sigma$ drops out. We will take the limit
of each term of (1) in the cancellation argument.

## 1. From the root sums to a displacement profile

Write $X_m=2\sum_j\cos(2\pi m p_j)+{\bf1}_B$ for the character of
the defining representation at the **true** positions $p=t+d$.
The adjoint character is $(X_m^2-\sigma X_{2m})/2$. This is the
exterior square for B and D and the symmetric square for C.
Differentiating both sides with respect to $p_j$ gives

$$
\sum_{\alpha>0}\alpha_j\sin(2\pi m\alpha(p))
=X_m\sin(2\pi m p_j)-\sigma\sin(4\pi m p_j).
$$

Pair opposite roots in (B.32), use (B.10) and divide the equation
by $\omega$. With $P=\gamma h^\vee$ the result is $P d_j=g_N(p_j)$,
where

$$
g_N(y)=-\sum_{m\ge1}\frac{c_m}{\pi m}
   [X_m\sin(2\pi m y)-\sigma\sin(4\pi m y)] .
$$

The character estimate in section 2 of the cancellation argument
bounds the tails geometrically on a fixed sufficiently narrow complex
strip for large $N$, also after any fixed number of derivatives.
In particular $P d_j=g_N(t_j)+O(1/N)$ uniformly.

For fixed $m$ the table in the inverse calculation gives
$X_m(t)=\sigma b_m$ at large $N$. Taylor expansion now gives

$$
X_m=\sigma b_m-\frac{4\pi m}{P}\sum_j
       g_N(t_j)\sin(2\pi m t_j)+O_m(N^{-1}).
$$

The sine orthogonality used for the inverse extracts the coefficient
of mode $m$ exactly up to an exponentially small tail. For instance
truncate the sum defining $g_N$ at $\lfloor N/8\rfloor$ before applying
orthogonality, so its doubled frequencies are still in range.
The coefficient comes from $m$ and, for even $m$, $m/2$. Hence

$$
(1-c_m)X_m=\sigma(b_m-2\,{\bf1}_{2\mid m}c_{m/2})+O_m(N^{-1}),
$$

where the half-index term is omitted for odd $m$. Thus
$X_m\to\sigma x_m$ and $g_N\to\sigma f$ with
$f(y)=\sum_{m\ge1}h_m\sin(2\pi m y)$. The tail bound gives convergence
with two derivatives on a smaller strip. This also proves the limit
of $U+V$ by dominated convergence. The determinant gives the second
term of (2) by the product in the inverse calculation.

For the remaining terms it is useful to write $P d_j=G_N(t_j)$
exactly. The equation $G_N(y)=g_N(y+G_N(y)/P)$ has a unique bounded
solution for all sufficiently large $P$ by contraction on a fixed
ball containing the range of $g_N$ on a slightly wider strip.
It is odd, periodic and converges to $\sigma f$ in $C^1$ on the real
circle by the derivative bound and implicit differentiation. It
agrees with the given displacements by uniqueness. Consequently

$$
K(d,d)=\frac1P\sum_j G_N(t_j)^2
\longrightarrow \int_0^{1/2} f(y)^2\,dy=\frac14\sum_m h_m^2 .
$$

## 2. The change in the sine product

Expand $\log(S(t+d)/S(t))$ to second order. The cubic remainder is
$O(1/N)$ by (2) of the cancellation argument, since there are $O(N^2)$
roots with relative changes $O(1/N)$.

**Linear term.** At any interior point $t_j$ the sum of cotangents
multiplying $2\pi d_j$ is exactly $\sigma\cot(2\pi t_j)$.
To check this start with the full reflected grid, whose sum is zero.
Remove the reflection of the point itself, subtracting $\cot(2\pi t_j)$.
For B add the duplicate half endpoint and the short root at $t_j$.
For D add the two duplicate endpoints. Both adjustments add
$\cot(\pi t_j)+\cot(\pi(t_j-1/2))=2\cot(2\pi t_j)$.
For C remove both endpoints and add $2\cot(2\pi t_j)$ from the long root,
so the adjustment is zero. Velocities at the endpoints themselves vanish.
The convergence in $C^1$ permits division by the distance to either
endpoint. The limit of the linear term is therefore

$$
2\pi\int_0^{1/2}\cot(2\pi y)f(y)\,dy
=\pi\sum_{m\ {\rm even}} h_m .
$$

Indeed the integral of $\cot x\sin(mx)$ on $[0,\pi]$ is $\pi$ for
positive even $m$ and zero for odd $m$, by the finite cosine sum for
$\sin(mx)/\sin x$.

**Quadratic term.** Each term is bounded by $C/P^2$. Thus the extra
individual roots, the self-pairs and duplicated or omitted endpoints
cost only $O(1/N)$ in total. Doubling to a full periodic grid counts
the difference and sum roots twice as unordered pairs, hence four
times as ordered pairs. The quadratic term tends to

$$
-\frac{\pi^2}{4}\int_0^1\!\!\int_0^1
\frac{(f(x)-f(y))^2}{\sin^2(\pi(x-y))}\,dx\,dy
=-\frac{\pi^2}{2}\sum_{m\ge1}m h_m^2 .
$$

The divided differences converge uniformly by the $C^1$ estimate,
with the square extending continuously across the diagonal.
For the last equality, integrate first at fixed difference $s=x-y$.
Orthogonality leaves $\sum_m h_m^2(1-\cos(2\pi m s))$ in the
numerator. The integral of $\sin^2(\pi m s)/\sin^2(\pi s)$ over a
period equals $m$ by squaring a finite geometric sum in modulus.
This proves (2).

## 3. The unequal-rank case

There is a simpler limit for the unitary quivers of [the block test](quivers.md)
when their blocks are nonsingular. At each fixed nonzero frequency
a full grid has zero defining character for sufficiently large rank.
The displacement is exponentially small, so bifundamental characters
tend to zero and each adjoint character tends to $-1$. The quadratic
and sine-displacement terms vanish. For the latter one may even
bound each cotangent by $O(N)$ since spacings are at least a constant
times $1/N$. The remaining character sums admit exactly the domination
used above. Thus for Laufer use (1) with $X_\Phi=X_\Psi=-1$,
$X_A=X_B=0$, $X_{\rm ad}=-2$ for both signs of every frequency, and
subtract $2\sum_m\log d_m$ for the two signs of the determinant in
[inverse.md](inverse.md#3-laufers-two-different-ranks).

## How fast the limit is reached

The limit does not imply exact equality at finite rank. In particular
the [two numerical evaluations](README.md) separate D from B and C
at small ranks. The separate determinant and sine estimates allow inverse powers of
rank. A [second derivation](exponential.md) treats them together and
gives an exponentially small error for B, C and D. It leaves the
leading exponential and its coefficient open.
