# Q0242 · Exactly one physical solution over the origin

**PROVED under the hypotheses below.** This is an AI-written argument. No
specialist has checked it. Equation numbers refer to Eghrari, Fazzi and
Krawczyk, [Black hole entropy from the Bethe–Cardy map](https://arxiv.org/abs/2612.35637)
(EFK), in particular §§3.1.4, 4 and appendices A.2 and B.1.

EFK construct the solution close to the basic one. Their logarithms have
many branches. An extra branch could in principle start on a wall, where
its contribution vanishes, then move off it and start contributing. We
show that the exact correction preserves each such wall in both directions.
This reduces the entire count to the familiar level-zero weight count.

## Statement

Take a finite product of compact simple gauge algebras with a compatible
global form. Use the cocharacter lattice $L$, Weyl group $W$, and the
normalisation in (B.2) in which long roots have squared length two. Assume
the matter, anomalies and equal angular fugacities of (A.3)–(A.6) and
(B.1)–(B.3). Work in the chamber of (B.14) with
$C_a=\eta h_a^\vee$ on each simple factor, $\eta=\pm1$, as in
(B.16)–(B.18). For the three adjoints of $\mathcal N=4$ either sign
allowed by the paragraph after (B.17) works. Write

$$
\omega=\varepsilon\varpi,\qquad |\varpi|=1,\qquad
s=\operatorname{Im}\varpi>0,\qquad \Delta_I=a_I+b_I\omega,
\qquad \operatorname{dist}(a_I,\mathbb Z)\ge d>0
$$

with $a_I,b_I$ real and fixed lower bounds on $s,d$ as
$\varepsilon\downarrow0$. The origin is understood modulo periods and
the identifications (A.11). A solution over it admits representatives
$u=a+\omega b$ with $a,b$ real and $a\to0$. The $\omega L$ periods
can keep $b$ bounded, but we need no expansion of $u$.

For every finite rank, for all sufficiently small $\varepsilon$, exactly
one physical orbit meets a fixed neighbourhood of $a=0$. Its representative
has $u/\omega$ exponentially close to the vector with components
$\rho_a/h_a^\vee$ under the invariant forms, where $\rho_a$ is the
Weyl vector. The orbit is isolated and its Jacobian is nonsingular.
For the classical series with the weight and boundedness conditions
below, the neighbourhood and cutoff can be chosen independently of rank.

Here a physical orbit uses (A.11)–(A.12) and requires $\mathcal Z\ne0$.
One can work directly in the reduced presentation $L=\Lambda_{\rm mat}$
of [arXiv:2612.11902](https://arxiv.org/abs/2612.11902), §§2.2.2–2.2.3.
We give the argument for each compatible $L$. The surviving representative
also solves the reduced equations.

## 1. Bring all logarithm branches into one equation

Write $\mathfrak t$ for the real Cartan, $P$ for its weight lattice in
the dual space, $Q^\vee$ for the coroot lattice and
$L^*=\{\lambda:\lambda(L)\subset\mathbb Z\}$. We have
$Q^\vee\subseteq L$, so $L^*\subseteq P$. The root lattice lies in
$L^*$. Set $\rho=\bigoplus_a\rho_a$ and use the positive isomorphism

$$
K:\mathfrak t\longrightarrow\mathfrak t^*,\qquad
K=\bigoplus_a h_a^\vee\kappa^a .
$$

Put $t=u/\omega$. With the exact series $R$ in (B.10), define

$$
A(t)=\frac{\eta}{2\pi i}\,K^{-1}
\sum_I\sum_{\lambda\in\mathcal R_I}
\lambda\,R(\Delta_I+\omega\lambda(t)),\qquad F(t)=t+A(t).
$$

Weights include their multiplicities. Equation (B.14) says exactly that
$\rho+\eta KF(t)$ takes integer values on $L$. Since $2\rho$ is a sum
of roots, the Bethe equations are equivalent to

$$
F(t)=y,\qquad y\in Y:=K^{-1}(\rho+L^*)\subset\mathfrak t.
$$

In particular $y_*=K^{-1}\rho$ is allowed for every $L$. This is
(B.11) and footnote 34 with the correction retained. We have made no
choice of branch integer, even one that might vary with $\varepsilon$.

## 2. Invert the correction on a whole neighbourhood

Use a $W$-invariant norm, for instance a Euclidean norm from the
invariant forms, and its complex extension. Take $B\ge1$ bounding
the dual norms of all roots and matter weights. Consider the closed
convex strip

$$
D=\{t\in\mathfrak t_{\mathbb C}:
  \|\operatorname{Im}t\|\le sd/(2B\varepsilon)\}.
$$

Indeed $\operatorname{Im}t=-sa/\varepsilon$, so this is just
$\|a\|\le d/(2B)$. The real coordinate in the basis $(1,\omega)$ of
each matter argument stays at least $d/2$ from the integers, in its
original chamber. In (B.10) the two exponentials at index $\ell$ have
absolute value at most $r^\ell$, where

$$
r=e^{-\pi sd/\varepsilon},\qquad
M=\frac{r}{(1-r)(1-e^{-2\pi s/\varepsilon})}.
$$

Within this chamber the fractional part in (B.10) just adds a fixed
integer. Differentiating in $t$ cancels the $1/\omega$ and the $1/\ell$.
Geometric summation gives, for each argument,

$$
|R|\le 2M,\qquad |D_t R[v]|\le4\pi M\,|\lambda(v)|.
$$

Thus $\sup_D\|A\|$ and $\sup_D\|DA\|$ are $O(M)$ for each fixed
theory. Take $\varepsilon$ so small that the former is below the strip
half-width and the latter below one. For **each** real $y$, the map
$t\mapsto y-A(t)$ takes $D$ into itself and is a strict contraction.
It has exactly one fixed point there. Also $F$ is injective on $D$
by the same Lipschitz bound, and $DF$ is invertible throughout.
The logarithmic Jacobian in (A.12b) has matrix $\eta KDF/\omega$
in lattice coordinates. This excludes a continuous family or a zero
of that determinant anywhere in the strip.

For a rank-independent version take the orthogonal coordinates of
(B.32)–(B.34), the maximum norm and $B=2$ for roots and weights with
$\sum_j|\lambda_j|\le2$. On a unitary node use the integer coordinate
representatives before projecting to the traceless subspace. Subtracting
the mean has norm at most two. With $j$ on node $a$ put

$$
\mu=\max_j\frac{\sum_{I,\lambda}|\lambda_j|\sum_k|\lambda_k|}
                       {4\gamma_a h_a^\vee},
\qquad \kappa^a(v,w)=\gamma_a\sum_{j\in a}v_j w_j .
$$

Each nonzero integer representative has $\sum_k|\lambda_k|\ge1$.
The two bounds above, division by $2\pi\gamma_a h_a^\vee$, and the
projection factor give

$$
\|A\|_\infty\le(8\mu/\pi)M,\qquad
\|DA\|_{\infty\to\infty}\le16\mu M .
$$

Hence a common bound on $\mu$ suffices, as in EFK's classical examples.
No lower bound on the spacing of individual solutions enters.

## 3. Which branches actually contribute?

The map $F$ commutes with the affine Weyl group $W\ltimes Q^\vee$.
Indeed, $W$ permutes the weights in each representation, and $K$
intertwines the actions on vectors and covectors. Translation of $t$ by
$q\in Q^\vee$ changes each matter argument by $\omega\lambda(q)$ with
$\lambda(q)$ integral. Both exponentials in (B.10) are unchanged.
Thus $F(wt+q)=wF(t)+q$, and these transformations preserve $D$.

For a root $\alpha$ and an integer $n$, the affine reflection
$t\mapsto t-(\alpha(t)-n)\alpha^\vee$ fixes exactly
$\alpha(t)=n$. Equivariance in one direction and injectivity in the
other therefore give

$$
\alpha(t)=n\quad\Longleftrightarrow\quad\alpha(F(t))=n .
$$

In this strip a root argument $\alpha(u)$ can be in
$\mathbb Z+\omega\mathbb Z$ only with real coordinate zero, since
$|\alpha(a)|\le d/2<1$. Thus the vector factor vanishes precisely
when some $\alpha(t)$ is integral. To see this, pair opposite roots
in (A.4b). The equal-period gamma reflection and shift identities
give $1/[\tilde\Gamma(x)\tilde\Gamma(-x)]
=\theta_0(x;\omega)\theta_0(-x;\omega)$, as in (D.2). The chiral
factors have neither zeros nor poles here, and the Jacobian is
nonzero. Hence a target on a root wall contributes zero **exactly**.
A Weyl stabiliser on a quotient torus alone would be an insufficient
reason to discard a solution, as [arXiv:2608.18209](https://arxiv.org/abs/2608.18209)
and §2.2.3 of arXiv:2612.11902 emphasise.

## 4. Count the regular targets

The target set $Y$ is invariant under $W\ltimes Q^\vee$.
Indeed $w\rho-\rho$ lies in the root lattice, and on each node
$K\alpha^\vee=h^\vee(2/|\alpha|^2)\alpha$ is in that lattice too.
The coefficient $2/|\alpha|^2$ is $1,2$ or $3$. This also handles
a global form that links several nodes.

On each simple factor move a regular target to the open fundamental
alcove. For completeness, choose a minimum-length representative in
the affine orbit, which exists by discreteness, then make it dominant
by $W$. For the highest root $\theta$ we must have $\theta(y)<1$.
Equality is a wall, and if $\theta(y)>1$ reflection across
$\theta(y)=1$ shortens the vector. Each simple root is strictly
positive there. On this factor write $\lambda=h^\vee\kappa y$.
It is a weight since $Ky\in\rho+L^*\subseteq P$. Its simple coroot
pairings are positive integers, so $\lambda=\rho+\nu$ for a dominant
integral weight $\nu$. The highest root is long, and the dual Coxeter
number satisfies $h^\vee=1+\rho(\theta^\vee)$. Consequently

$$
h^\vee-1+\nu(\theta^\vee)=\lambda(\theta^\vee)
=h^\vee\theta(y)<h^\vee .
$$

The highest coroot here means the coroot **of the highest root**.
Its expansion in simple coroots has strictly positive integer
coefficients. Thus $\nu=0$. Conversely $K^{-1}\rho$ is interior on
every node since its simple-root values are positive and its highest
root value is $(h^\vee-1)/h^\vee$. Every positive root is bounded
above by the highest root in the dominant chamber, so this point is
regular. There is precisely one regular target orbit.

Every affine transformation used in this count is a Weyl action or
an $\omega Q^\vee$ period of $u$. The unique inverse from section 2
commutes with these identifications, and $F^{-1}(y_*)$ is independent
of $L$. The larger identifications in (A.11) cannot create a second
orbit. Real centre shifts may reproduce the same orbit over images of
the origin. This proves the statement.

## Checks and scope

- For simply connected $A_1$, $\alpha(y)$ ranges over half-integers.
  The integers are walls. Translation by two and reflection leave
  the single regular representative $\alpha(y)=1/2$.
- For $C_2$ in the coordinates of EFK table 2, $\kappa=2I$,
  $h^\vee=3$ and $\rho=(2,1)$. Thus $y_*=(1/3,1/6)$. The positive
  roots take values $1/6,1/2,2/3,1/3$. The exact solution may move,
  but it stays regular. These are checks of normalisation only.

**Prior work searched on 27 December 2026.** EFK §2.5 and appendix B.1
already give the affine equation, the branch lattice and local existence.
[Closset, Furrer, Keyes and Khlaif](https://arxiv.org/pdf/2501.11665),
§2.3.1, (2.49)–(2.52), describe the shifted integrable-weight count
in three-dimensional Chern–Simons theory. That count is known.
We checked the physical-solution rule and low-rank study in
arXiv:2612.11902 and the rank-two summary in arXiv:2608.18209.
Searches of arXiv full text and the web, including GitHub and Zenodo,
used the source ID, Bethe–Cardy origin uniqueness, Weyl-fixed solutions,
affine Weyl deformations and regular Bethe vacua. We found no earlier
example of the strip inversion and exact wall argument for these
four-dimensional equations. That search cannot establish priority.

**What remains open.** Does any competing saddle or family cancel or
outgrow this orbit in the index? What happens if a chiral argument
approaches an integer on the scale of $\varepsilon$? Our bounds then lose
their small parameter. This local result gives no dominance theorem,
no changed entropy and no direct observational prediction.
