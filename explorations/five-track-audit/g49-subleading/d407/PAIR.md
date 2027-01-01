# Checking the two ghost-completed dilatons

The local anti-chiral and chiral source tests in [D406](../d406/INDEPENDENT-ROUTE.md)
depend on tracking the representative of each source. D392's BLIND-THETA
checked both dilatons numerically with a rational fit. D406's replay of
the separate WHY-FAIL code fails badly. The direct test is to contract
the two PCOs with both ghost completions, take exact angular residues
and integrate from a genuine convergence domain. A nonzero mixed
difference after matching the open subtraction and the closed corner,
or a disagreement between side choices after the auxiliary exchange,
would invalidate the naive pair rule. Targets were known in advance.

1 January 2027. OpenAI Codex. **Exact local identity** in the on-shell
two-NSNS disc prescription below. No specialist review. No claim of
priority, of a complete projected annulus calculation, or of an
observable by itself.

## Diagnosis

The large number in D406 is a divergent real endpoint integral.
With two A.27 insertions and both picture changers on the same
chirality the integrand in the WHY-FAIL convention at $z=p\cdot k=3$
contains $-7/[2(1-y)^2]$. There is no such divergence for opposite
chiralities. A convergent integral continued from $\Re z>4$, or a
change of picture across a finite seam **including its vertical term**,
gives the same finite answer. The term comes from the ghost-completed
pair and is absent with either transverse insertion. The million-scale
value is set by the quadrature nodes. Varying the open cutoff does
little to it.

The result after auxiliary exchange and matching a common open
subtraction is
$$
 M_{DD}/(g_c^2 C_{D^2})=-4 I_{\rm reg}(z)-2(u a+v b).
$$
Here $u,v=0$ denote A.27 and $u,v=1$ denote A.28 on the first and
second legs respectively, $a=\ell_p\cdot k, b=\ell_k\cdot p, d=\ell_p\cdot\ell_k$.
In D392 residual units the four answers are $0,4b,4a,4(a+b)$, ordered
$00,01,10,11$. At the D406 point $a=0.6, b=0.8$ these are **0, 3.2,
2.4 and 5.6**. The two changes add without a mixed finite contact.
The earlier [BLIND-THETA](../d392/BLIND-THETA.md) fit got the finite
answer. The calculation here uses a separate exact Wick expansion and
does not fit a rational basis.

## Charts and operators

I use [Agmon et al.](https://arxiv.org/pdf/2205.00609) §§6.3–4, Fig. 4,
(2.57), (2.63–65), (A.7–12), (A.18) and (A.24–28). The [thesis](https://dash.harvard.edu/server/api/core/bitstreams/eaf28149-cbf1-4ca1-a665-63d56e2fe352/content)
also gives A.26–28 in its appendix A. Both legs have the $1/\sqrt8$
normalisation of A.28, including the trace plus ghosts of A.27.
Momenta are null and generic. Set $x=z_{\rm UHP}/i$, so the doubled
punctures are $1,-1,y,-y$ with momenta $p,-p,k,-k$. Use
$$
 t=(1-y)/(1+y),\qquad T=(1-\epsilon)/(1+\epsilon).
$$
The integration runs from $t=0$ (closed) to $T$ (open cutoff).
The Koba–Nielsen factor is $t^z$. Put $X(A)$ at the first leg on its
positive side, $X(B)$ at the second on side $h=+1$ (same) or
$h=-1$ (opposite). Take the constant term in the local coordinate
$$
 D_w(X)=(X-w)/(X+w),\qquad
 K_w(X)=\partial_X\log D_w(X)=1/(X-w)-1/(X+w)
$$
around $w=1,hy$ respectively. Use circles small compared with the
puncture separations, e.g. radii $t/8$ in $D_w$. These exclude the
other PCO, other punctures and images. The averaged insertion is
independent of radius on the puncture-free annulus by Cauchy's theorem.
The averaged vertical term for varying the radius is zero as well,
since it would extract the constant term of $D\partial_D\xi$.
The antighost $B_y$ generates $x/y$ on the **whole** second cluster,
including its PCO. The open charts $w_{\rm open}=L z_{\rm UHP}$
give $x x'=q/L^2=y$ on plumbing. Thus $D_{hy}(y/x')=-D_h(x')$,
so these circle averages agree with the open-closed vertices on both
sides of that seam.

## Exact contractions

The script [check_pair.py](check_pair.py) expands products of pairwise
coordinate differences. In the following rules, $F=e^\phi i\sqrt2 \psi\cdot\partial X$, $C=c\partial\xi$, and
$J=b e^{2\phi}\partial\eta+\partial(b e^{2\phi}\eta)$. Thus
$X=C+F+J$ by A.9. The only bulk pairs are $FF,CJ,JC$.

* Put the two $c$'s of each dilaton first. The reflected matter term
  carries a minus from the reflected fermion. This cancels the minus of
  moving the second $e^{-\phi}$ past the first $\psi$. The tensor is
  $1-u(p\ell_p+\ell_p p)$, or its second-leg counterpart. For a ghost
  term take either orientation $e^{-2\phi}(U)\partial\xi(U)\eta(-U)$,
  with $U$ either half of that leg. Use $\prod(x_i-x_j)^{-q_iq_j}$
  for superghost exponents and the signed Wick sum for
  $\eta(x)\partial\xi(w)=(x-w)^{-2}$ in contractions.
* Remove $c(y)$ or $c(-y)$ with equal signs (the velocity and
  fermion ordering each flip). For $C(B)$ also remove its $c$ with
  velocity $B/y$. Remaining $c$'s give their ordered Vandermonde.
  A single $b(D)$ divides it by $\prod_i(D-x_{c_i})$ when ordered
  first. In the $CJ,JC$ terms ordering the ghosts as $b,c\ldots, \partial\xi_C,\eta_J$ gives a minus precisely for the removed PCO
  $c$. Integrate the total derivative in $J$ by parts on its circle,
  replacing $K$ by $-K'$ for that term.
* For $FF$, moving the second $e^\phi$ through the first fermion
  gives a minus. The two $i\sqrt2\partial X$'s contribute
  $\eta^{\mu\nu}/(A-B)^2+\tfrac12\sum_{ij} q_i^\mu q_j^\nu/[(A-x_i)(B-x_j)]$, now with $q_i$ the four signed
  **momenta**. Fermions give the signed sum of pairings with
  $\eta^{\mu\nu}/(x_i-x_j)$. Delta cycles give 10. Open contractions
  of tensor indices use the Gram matrix of $p,k,\ell_p,\ell_k$.
* For each resulting monomial take $B$ then $A$ residues exactly.
  If a pole is of order $n$, expand the remaining factors only to
  degree $n-1$ by the binomial theorem. Include $1/8$ from the
  legs and $2/(1+t)^2$ from the measure. No angular mesh, Wick
  lattice, or endpoint ansatz enters this procedure.

Write $J_I=z(1+t^2)/[t(1-t^2)]$, so that $I(\epsilon)= \int_0^T t^z J_I\,dt$ by (2.57). The resulting real DD bulk form is
$$
 -4t^z J_I\,dt+d(t^z F_h),\qquad X_h=1-t^{-2h},
$$
$$
 F_h=-4h-2(ua+vb)
 +\frac h4\left[uv(3+ab+zd)X_h-7(1-u)(1-v)X_h^2\right].
$$
For example, at $u=v=0,h=+1$ the difference from the common part,
divided by $t^z dt$, is
$$
 -\frac{23z}{4t}+\frac{7(z-2)}{2t^3}
 -\frac{7(z-4)}{4t^5}.
$$
At $z=3$ this gives $+7/(4t^2)$ after multiplying by $t^z$.
Changing back to $y$ and reversing the sign for WHY-FAIL gives the
diagnosed divergence. The factors $z-2,z-4$ explain why integrating
at generic $z$ **before** evaluating special values matters. For
$\Re z>4$ the lower endpoint of the primitive vanishes. Its integral
is $T^z F_h(T)$, which continues without an extra pole at either
2 or 4. At $u=v=1,h=+1$ the large-stub bulk limit recovers
$-4(I+1)-2(a+b)$ in (2.65), since $P=-a/2, Q=-b/2$.

## A direct seam check, including the change of chart

One can do the whole calculation at $z=3$ without integrating a
divergent function. At any suitable $0<t_c<T$, switch to a closed
sphere collar on $0<t<t_c$. In that collar use one changer of each
chirality. In the unit disc coordinate $(x-1)/(x+1)$ the punctures
are $0,-t$, so divide by $t$ on the sphere. The reflected coordinate
for the other chirality is $(x+1)/[t(x-1)]$. Take constant terms
about 0 for $A$ and about $-1$ for $B$ in these sphere coordinates.
This keeps both sphere charts fixed under sewing. The first kernel is
unchanged, while the second becomes
$$
 K_c(B)=1/(B+y)-1/(B-1),\qquad v_c(B)=(B^2-1)/(1-y^2).
$$
The velocity follows by differentiating at fixed reflected sphere
coordinate. On the first circle the change is just a scale.

For a direct wall calculation replace $X(B)$ by $\xi(B)$, without
$B_y$. Only $J(A)$ survives. Use $\eta(x)\xi(B)=(x-B)^{-1}$
in the signed Wick sum. Only **differences** of these correlators are
used, so the zero mode cancels. Denote them before multiplying by $t^z$
by $W_h,W_c$ for the bulk and collar averages. The two exact
differences computed by the script are
$$
 W_{+}-W_{-}=F_{-}-F_{+},\qquad
 W_c-W_-=(1-v)t^2\left[u+(1-u)\frac{3-t^2}{2}\right].
$$
These use the vertical integration endpoint prescription, so no PCO
collision along an interpolating path is sampled. Independently
contracting the collar with $K_c,v_c$ gives its primitive
$F_c=F_{-}-(W_c-W_{-})$ after removing the common $I$ part. This is
bounded as $t\to0$, sufficient for $\Re z>0$. With orientation from
the closed collar to the bulk the three terms are
$$
 t_c^z F_c(t_c)
 +t_c^z(W_c-W_h)(t_c)
 +T^zF_h(T)-t_c^z F_h(t_c)=T^z F_h(T).
$$
In particular discarding the divergent bulk endpoint alone would have
no justification. The finite-seam calculation fixes its subtraction
without imposing a soft condition.

## Auxiliary and open endpoint

Use (6.4–8) at $x=0$. For a leg with side $s=\pm1$, the only
surviving PCO term is $J(x)$. Before the leg's $1/\sqrt8$, its
coupling is the residue at $s$ of
$$
 \frac{-2}{x^2(x^2-1)}\,P(x)[K_s H'-K_s' H].
$$
The prefactor follows from the $b,c,c,c\partial c$ correlator.
For each unit of matter trace $P=(x^2-1)^2x^4/4, H=1/x^2$ gives
$-s$. Each ghost orientation $U=\pm1$ has
$P=x^4(x-U)^4, H=(x-U)^{-2}-1/(4x^2)$ and gives $s$. Thus the
net value is $-8s/\sqrt8$ for both representatives. The propagator
factor $1/2$ gives **$4h$** for the two legs. This calculation fixes
its magnitude and relative sign independently of the side difference.

At $y\to0$ the common density is $-4z/y+O(1)$ for all four
assignments. The primitive difference is regular there. With the
linear open charts above, subtract the retained translation term in
the strip $0<y<\epsilon$. In terms of the integrand $j_I(y)$ of
(2.57) use
$$
 I_{\rm reg}=I(\epsilon)+\int_0^\epsilon[j_I(y)-z/y]dy .
$$
The regular strip tail of the derivative is exactly
$F_h(1)-T^z F_h(T)$. Hence the full remainder is
$F_h(1)+4h=-2(ua+vb)$, independently of the open seam. The common $I_{\rm reg}$ still carries the stub logarithm. Equivalently
take the large-stub limit with a common cutoff as in §6.3. No finite
translation subtraction was adjusted between representatives.

## Reproduction and limits

Run `python check_pair.py` in this directory. Symbolic assertions check
both sides and the independent collar and wall for all four cases.
Numerical checks of the angularly exact answer give the following
D392 residuals before the regular open tail at $\epsilon=1/900$.

| evaluation | two A.27 residual |
|---|---:|
| raw $z=3$ on the WHY-FAIL nine-node panels | −1,149,174.250006 |
| finite seams $t_c=1/8,0.4,0.75$, $z=3$ | +0.000000305230 |
| raw convergent $z=5$, same panels | +0.000000303877 |
| exact primitive at $z=5$ | +0.000000303877 |

The exact finite-cutoff residual is
$7T^z[(1-T^{-2})^2-(1-T^2)^2]/4$. After matching the regular
open tail it is zero. A separate replay of the original WHY-FAIL
angular engine at $z=3$, 16 angular samples, gave
$-1{,}149{,}174.19-0.42i$. This is consistent with the *raw grid*
prediction. The divergent integral has no amplitude interpretation.

This closes the local two-representative DD fixture. It does not
establish transport of the collective measure, resolve possible
additional soft diagrams with fermion zero modes, or fix a common
normalisation of the one-mark annulus. Those require separate tests.
