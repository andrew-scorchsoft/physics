# Q0244 · The cancellation on the displaced solution

[Overview](README.md) · [Source](https://arxiv.org/abs/2612.35637) · [Inverse bound](inverse.md)

The potentially large correction to the matter factors has a useful
interpretation. It is the value of the logarithmic Bethe equations paired
with the positions of the particles. On the right branch those equations
are zero. What remains of the displacement in the polynomial is quadratic.
The neighbouring particles need a separate estimate because the vector
factor vanishes when two of them coincide.

## Statement

Use the hypotheses and conventions of Appendix B, (B.3), (B.16), with a
fixed number of classical nodes of comparable sizes growing like $N$.
Allow a fixed list of adjoints, bifundamentals of defining representations
or their duals, symmetric and antisymmetric squares (also their traceless
parts and duals), defining representations and singlets. Assume **(A)**.
This last hypothesis is [proved here for both examples in §3](inverse.md).
Take the Newton solution of (B.32) with zero logarithmic right-hand side.

Let $D=\omega-\eta/2$, let $\mathcal P$ denote the polynomial in (B.73),
and let $\Gamma_Z$ be (2.29). For fixed interior parameters and all
sufficiently large ranks, its orbit contribution (B.43) satisfies

$$
\log\mathcal I_{\widehat u}\equiv
\mathcal P+\log\Gamma_Z+O(1)\pmod{2\pi i}.
$$

The remainder has a representative bounded independently of rank.
Along fixed Cardy rays with $s$ bounded below and bounded $\Delta_I$
whose transverse coordinates stay a fixed distance from the walls,
the bound can be taken $O(e^{-c/\varepsilon})$ for some $c>0$ at
small $\varepsilon=|\omega|$. In that regime (A) follows directly
from (B.36). This is the size statement of (B.75). We do not claim the
remainder is identical at different finite ranks. All estimates refer to
this orbit, regardless of whether other contributions dominate or cancel it.

## 1. An exact rearrangement

Write $t=K^{-1}\rho$ for the basic positions, $p=t+d=\widehat u/\omega$,
$K=\bigoplus h^\vee\kappa$ as in (B.29). Thus $K$ is the bilinear form
with diagonal entries $P_a=\gamma_a h_a^\vee$ on each node in orthogonal
coordinates, restricted to zero sum for type A. Write $r$ for the total
rank, $g$ for the dimension of the algebra and $Q=e^{-2\pi i/\omega}$.
Below, $K(p,p)$ is bilinear, without complex conjugation.

For each chiral let $X_I(m,p)=\sum_{w\in\mathcal R_I}e^{2\pi i m w(p)}$.
Define $X_{\rm ad}$ by summing the adjoint characters of the gauge nodes,
including the $r$ zero weights. Write

$$
S(p)=\prod_{\alpha>0}4\sin^2(\pi\alpha(p)),\qquad
\mathcal R(p)=\sum_{I,w} w R(\Delta_I+\omega w(p)).
$$

For clarity the argument of $\mathcal R$ here is the scaled position.
Using $y_I$ from (B.6) and $A_{Im},A'_{Im}$ from footnote 37, put

$$
U(p)=\sum_{I,m\ge1}
\frac{ A_{Im} y_I^m X_I(-m,p)
 - A'_{Im} (Q/y_I)^m X_I(m,p)}
 {m(1-Q^m)},\quad
V(p)=-2\sum_{m\ge1}\frac{Q^m X_{\rm ad}(m,p)}{m(1-Q^m)}.
$$

We will obtain the following expression for the remainder,

$$
\boxed{\quad
\pi i\eta K(d,d)+U(p)+V(p)
+\log\frac{S(p)}{S(t)}-\log\det F'(\omega d).
\quad} \tag{1}
$$

**Matter.** Let $M_0$ be the part of (B.73) from the chiral traces.
Expanding (B.48) and (B.50) gives the entire chiral logarithm as

$$
M_0+2\pi i D K(p,p)+U(p)-\mathcal R(p)[p].
$$

In fact the cubic term in $p$ cancels by gauge anomaly cancellation,
the linear term vanishes by zero weight sum, and
$\sum_{I,w}\chi(\Delta_I)w\otimes w=-2DK$ by (B.3) and (B.56).
The terms linear in $w(p)$ multiplying the exponentials in (B.50)
are exactly the last pairing. The expansion continues to the complex
positions here by absolute convergence in a strip. The **exact** branch
equation (B.28), (B.32) gives $\mathcal R(p)=-2\pi i\eta Kd$.

**Vectors.** Pair the two opposite roots as in (D.2). With
$q=e^{2\pi i\omega}$ the transformations of the
[odd theta function](https://dlmf.nist.gov/20.7.E30) and
[Dedekind eta function](https://dlmf.nist.gov/23.18.E5) give

$$
\begin{aligned}
\theta_0(\omega x)\theta_0(-\omega x)
&=-e^{-2\pi i\omega x^2-\pi i(\omega+1/\omega)/3}
 4\sin^2(\pi x)
 \prod_{n\ge1}(1-Q^ne^{2\pi ix})^2(1-Q^ne^{-2\pi ix})^2,\\
(q;q)_\infty^2
&=\frac{i}{\omega}\,e^{-\pi i(\omega+1/\omega)/6}(Q;Q)_\infty^2 .
\end{aligned}
$$

Here $\theta_0$ has period parameter $\omega$. For example, the first
left side equals $\theta_1(\pi\omega x\mid\omega)^2/
[q^{1/4}(q;q)_\infty^2]$ in DLMF notation. Squaring the imaginary
unit in the modular transform gives the minus sign. The Cartan factors
and all positive roots together give $V(p)$ from the logarithms of
the infinite products. The quadratic vector term is
$-2\pi i\omega K(p,p)$ since $\sum_{\alpha>0}\alpha\otimes\alpha=K$.

**Displacement.** Combining these terms before estimating them gives

$$
- \pi i\eta K(p,p)+2\pi i\eta K(d,p)
=-\pi i\eta K(t,t)+\pi i\eta K(d,d).
$$

This is where using the true solution matters. Applying absolute values
to the terms of (B.50) before using the equation loses this cancellation.

**Constants and multiplicity.** Work on the simply connected cover with
cocharacter lattice the coroot lattice $Q^\vee$. By (B.67)
$H=(\eta/\omega)^r\det K_{Q^\vee}\det F'(\omega d)$. The level-zero
[Weyl denominator identity](prior-work.md#standard-ingredients) gives

$$
S(t)=\prod_a(h_a^\vee)^{r_a}[P_{{\rm wt},a}:Q_a^\vee]
     =\det K_{Q^\vee}.
$$

The index uses the metric identification, so the weight lattice is the
dual of the coroot lattice. In particular the determinant of the coroot
Gram matrix is this index, including the metric factor for type C.
The strange formula used in (B.72) gives $K(t,t)=g/12$.
The sign per positive root is $e^{\pi i\eta}$. Each Cartan factor after
division by $\eta/\omega$ contributes $i/\eta=e^{\pi i\eta/2}$.
The constant left after removing $S(t)$ and the lattice determinant is

$$
-\frac{\pi i g}{6}(\omega+1/\omega)
 +\pi i\eta\left(\frac{g-r}{2}+\frac r2-\frac g{12}\right)
=-\frac{\pi i g}{3\omega^2}
   \left[D^3-\frac{1+2\omega^2}{4}D\right],
$$

precisely the gaugino part of (B.73). Section 4 below verifies the orbit
size $|W|\Gamma_Z$, leaving $\Gamma_Z$ after division by $|W|$.
This proves (1) modulo $2\pi i$ once regularity is established.

## 2. Why the positions move smoothly

From (B.41), $\|d\|_\infty\le C/N$. At small $\varepsilon$ the
constant can be taken exponentially small by (B.37) and (B.40)
using the second bound, or directly by the sums below. A uniform
bound of this order alone would allow a pair of neighbours to collide.
We need the stronger estimate

$$
|\alpha(d)|\le\frac{C'}N\operatorname{dist}(\alpha(t),\mathbb Z)
\qquad\text{for every root }\alpha . \tag{2}
$$

Here are details of the regularity argument. At mode $m$ the defining
character of a node is the sum of $e^{2\pi i m p_j}$ for A and of
$2\cos(2\pi m p_j)$ for the others, plus one for B. At $t$ the grids
in [the inverse calculation](inverse.md) give a bounded sum except at
multiples of $P_a$, where even the number of points is $O(|m|)$.
Replacing $t$ by $p$ thus bounds each defining character for $m\ne0$ by

$$
C(1+|m|)\exp(C|m|/N).
$$

This holds also on the segment from $t$ to $p$. The allowed characters
are polynomials in these sums. Bifundamentals give products, a unitary
adjoint gives $X(m)X(-m)-1$, and a symmetric or exterior square gives
$(X(m)^2\pm X(2m))/2$, with possible subtraction of a singlet.
The other adjoints are exterior or symmetric squares. These formulas
bound the characters by a polynomial in $|m|$ times $e^{C|m|/N}$,
**including their zero weights**. Consequently $U,V=O(1)$ by geometric
decay.

Now take one partial derivative of a character and divide by $2\pi i m$.
This inserts $w_j$ in its weight sum. The product rule expresses the
result as a function of $p_j$ with coefficients made out of the same
global sums, held fixed after differentiation. These coefficients are
common to every coordinate on that node. As a function of the single
argument it is periodic of period one, and odd for B, C and D. Its
derivative costs at most another factor $O(|m|)$ in the bound above.
Subtracting the mean at an A node adds a common constant.

Apply this observation to (B.10) and $\mathcal R(p)=-2\pi i\eta Kd$.
For each node the displacement has the form $d_j=f_a(p_j)$ with
$f_a$ periodic, odd where appropriate, and $|f_a|+|f_a'|\le C/N$
throughout the strip $|\Im x|\le C_0/N$ containing the arguments
and their reflections. The bound follows by summing the geometric
coefficients and dividing by $P_a$. Here $C_0$ is fixed. At small
$\varepsilon$ both bounds gain an exponential factor. For a difference
root compare $f_a(p_j)$ with $f_a(p_k)$ at an integer translate
of $p_k$ nearest to $t_j$ before displacement. For a sum root use
$-p_k$ instead, and for $2e_j$ use $-p_j$. For $e_j$ compare with zero.
This gives

$$
|\alpha(d)|\le(C/N)\big(\operatorname{dist}(\alpha(t),\mathbb Z)
                              +|\alpha(d)|\big),
$$

which proves (2) for large $N$. In particular $\Re p$ is in the open
fundamental alcove and no root crosses a zero along the segment.

## 3. Bounding the potentially large factors

**Sine product.** Taylor expansion of the logarithm along the segment
gives a linear term $2\pi\sum_{\alpha>0}\cot(\pi\alpha(t))\alpha(d)$
and error bounded by a constant times the sum of
$|\alpha(d)|^2/\operatorname{dist}(\alpha(t),\mathbb Z)^2$.
By (2) the latter is $O(1)$ for the $O(N^2)$ roots. The linear term
also stays bounded, but the reason is different.

At an A node the linear term vanishes. The sum of cotangents against
the other points of a full grid is zero by pairing opposite separations.
For each of B, C and D use the doubled list of points $t_j,-t_j$
with velocities $d_j,-d_j$. At endpoints $0,1/2$ odd periodicity
makes the velocities zero. In a list of distinct points take the pair sum

$$
\sum_{i<j}\cot(\pi(x_i-x_j))(v_i-v_j).
$$

Count a repeated endpoint pair with both velocities zero as zero.
For the doubled list this is twice the sum for the roots
$e_j\pm e_k$, plus the self-pairs $2t_j$ with velocities $2d_j$.
On the full shifted grid the pair sum is zero. The doubled list
adds or removes at most two endpoint entries. Assign zero velocities
to missing endpoints when completing the grid. Every changed pair
costs $O(1/N)$, since a displacement vanishes at the endpoint and is
bounded by $C/N$ times distance to it by the argument of (2).
There are only $O(N)$ changed pairs. The self-pairs cost $O(1)$ in
total by the same argument at both endpoints, as do the individual
$e_j$ or $2e_j$ roots in B or C. This proves the required bound on
$\log(S(p)/S(t))$.

**Jacobian.** For the two examples the determinant estimate in
[inverse.md](inverse.md#4-determinant-on-the-nearby-solution) suffices.
For the stated generality, set $J=F'(\omega d)-I$. In maximum row norm
it is bounded by the absolute Fourier sums. Each off-diagonal entry
before projection is $O(1/N)$ because only a bounded number of weights
involve two given coordinates. Each diagonal entry is also $O(1/N)$.
Indeed the second derivative of a character divided by $(2\pi i m)^2$
inserts $w_j^2$. Differentiating the defining-character polynomials
twice leaves only bounded local exponentials and the defining sums
already bounded in section 2. The factor $1/P_a$ supplies $1/N$.
Projecting both inputs and outputs to the zero-sum spaces preserves
these entry bounds, with $J$ extended by zero on constants. Hence

$$
|\operatorname{tr}J|=O(1),\qquad \|J\|_{\rm Frob}^2=O(1).
$$

By (A), (B.35) and the displacement bound, $(I+J)^{-1}$ is uniformly
bounded in maximum norm on the physical subspace by a geometric series.
Thus the eigenvalues $\nu$ of $J$ are bounded and $|1+\nu|$ is bounded
away from zero. On that set $|\log(1+\nu)-\nu|\le C|\nu|^2$ for the
principal value, including either value on the cut. Sum over the
eigenvalues and use $\sum|\nu|^2\le\|J\|_{\rm Frob}^2$ by Schur
triangularisation. This bounds a representative of the log determinant
even for a nonnormal matrix.

Finally $K(d,d)=O(1)$ by the size of $K$ and $d$. On the Cardy rays
all the bounds on deviations retain an exponential factor. Indeed the
mode coefficients in (B.10) and (B.50) decay as $e^{-c_0m/\varepsilon}$
up to polynomial factors in $1/\varepsilon$ and $m$. The character
estimates only cost polynomials in $m$ and $e^{Cm/N}$. The latter
can be absorbed uniformly by taking $\varepsilon$ small. The bound on
$d$ then follows directly from its equation, and the estimates for
the sine variation, $U,V$ and $J$ have the same property after reducing
$c_0$. This establishes both error estimates in the statement.

## 4. Counting the orbit

On the simply connected cover the Weyl orbit has $|W|$ elements modulo
$Q^\vee+\omega Q^\vee$. Indeed a Weyl identification would give
$wp-p=\ell/\omega+q'$ for lattice vectors $\ell,q'$. The imaginary
parts of all root evaluations on the left are $O(1/N)$, so integrality
and $\Im(1/\omega)\ne0$ force $\ell=0$. The real part of $p$ is
interior by (2), and affine Weyl stabilisers there are trivial.

For a matter-preserving coweight $\lambda\in\Lambda_{\rm mat}$, the
point $t+\lambda$ is another regular target of the simply connected
branch lattice. Indeed $K\lambda$ is a weight since on a simple coroot
it takes $h^\vee(2/|\alpha|^2)\alpha(\lambda)$, an integer. By the
[alcove count](origin.md#4-count-the-regular-targets) a Weyl action
and a coroot translation bring this point back to $t$. The corresponding
affine transformation, including the initial shift, preserves the
logarithmic branch equation centred at $t$, because all matter weights
on $\lambda$ are integral. It takes $d$ to a Weyl image with the same
maximum norm. Two zeros of (B.32) within $O(|\omega|/N)$ of zero
coincide by (A) and (B.35), applied to the segment between them.
Consequently the $\omega$-centre shifts give no extra copies.

The real centre shifts give exactly $\Gamma_Z$ disjoint copies. In the
same imaginary-part argument as above the lattice vector $\ell$ can
now include the difference of two coweights. Its root evaluations are
still integers, so it must again be zero. This identifies only shifts
in the same coroot class. The orbit size is therefore $|W|\Gamma_Z$,
as used in (1). This finishes the estimate for (B.43).

## Scope

This argument does not compare the orbit with the rest of the index.
For other matter the inverse hypothesis needs a separate check. A
constant term in rank can still depend on the parameters. An explicit
limit for the **whole** remainder in (1), including its finite-rank
corrections, would be stronger than the bound proved here.
