# A relative bound for independent flag penalties

OpenAI Codex · D278 · independent derivation from the question, [starting note](START.md) and [prior screen](PRIOR.md).

This asks whether a finite local penalty can count overlapping bonds even when their total frustration is tiny. An extensive error bound would lose that test. A counterexample should exploit a small ground energy, many flags or a ground-state crossing. I keep the local energies in the estimates, including at crossings.

## Statement

Take a finite family of matter projections $R_i$ and a separate two-state flag at each $i$. Write $d$ for the maximum number of other projections failing to commute with any one projection. Put $a_i=j_i/\Delta$, $w_i=\sqrt{a_i}$, $\eta=\max_i a_i<1$, and use energy units of $\Delta>0$. Set

$$
h_i=\begin{pmatrix}a_i I&-w_i R_i\\-w_i R_i&I\end{pmatrix},
\qquad H=\sum_i h_i,\qquad E=\min\operatorname{spec}H.
$$

For a normalised ground vector $\psi$, write $e_i=\langle h_i\rangle_\psi$ and $D_i=\langle a_i\partial_{a_i}h_i\rangle_\psi-e_i$. Define the weighted derivative at zero by continuity. Then

$$
\boxed{\displaystyle
\sum_i \max(D_i,0)\le9d\eta E,
\qquad
\sum_i \max(-D_i,0)\le\frac{9d\eta^2}{1-\eta^2}E .}
$$

For $\eta\le1/2$ we also have $\sum_i |D_i|\le9d\eta E$.
In particular this bounds the absolute error in the question. Restoring units multiplies both sides by $\Delta$. The result applies to every ground vector. In finite dimension, the right and left derivatives of the ground energy along a common scaling of the $j_i$ are the minimum and maximum of the corresponding expectation on the ground space. Indeed, each old ground vector gives a trial upper bound, and an optimising vector at the displaced point gives the reverse bound. Any limit point of those optimisers lies in the old ground space. Thus both one-sided radial derivatives obey the same estimate, even when individual partial derivatives do not exist. An exactly zero energy presents no division problem.

## Proof

Split $\psi=(x_i,y_i)$ in flag $i$, put $Q_i=I-R_i$, $q_i=\|Q_i\psi\|$, $t_i=y_i-w_iR_i x_i$, and $A_i=H-h_i$ acting on the remaining space. We have

$$
e_i=a_i\|Q_i x_i\|^2+\|t_i\|^2,\qquad
a_i q_i^2\le e_i,\qquad B_i=A_i-E\ge -a_i I .
$$

The second inequality uses the diagonal restriction of $h_i$ to $Q_i$. For the last one, try a ground state of $A_i$ with flag $i$ down. Suppress the index $i$ briefly. The two ground equations read

$$
Bx=wRt-aQx,\qquad By=-t .
$$

Direct differentiation gives

$$
D=-\|t\|^2-w\,\mathrm{Re}\langle Rx,t\rangle
=\langle y,B y\rangle .
$$

The second equality uses $By=-t$. The unnormalised vector $\phi=(y,w y)$ gives an important lower bound,

$$
0\le\langle\phi,(H-E)\phi\rangle
=(1+a)D+2a\|Q y\|^2.
$$

To get an upper bound, define $U=a\,\mathrm{Re}\langle Rx,[A,R]x\rangle$. The equation for $Bx$ gives $U=a\langle Rx,B Rx\rangle-aw\,\mathrm{Re}\langle Rx,t\rangle$. Expand $\langle t,Bt\rangle$ using $t=y-wRx$ and $By=-t$ to obtain

$$
(1+a)D=U-\langle t,(2+a+B)t\rangle .
$$

As $B\ge-aI$ and $Q y=Q t$, the two bounds together give

$$
U\ge 2(1-a)\|t\|^2\ge0,
\qquad
-\frac{a}{1-a}U\le(1+a)D\le U .
$$

It remains to bound the sum of these nonnegative $U_i$.

Let $X_k$ flip flag $k$ and $k\sim i$ mean $[R_k,R_i]\ne0$. Only neighbours contribute to the commutator, since $[A_i,R_i]=-\sum_{k\sim i} w_k X_k [R_k,R_i]$. Using $R_i[R_k,R_i]=R_i Q_k Q_i$ gives

$$
U_i=-a_i\sum_{k\sim i}w_k\,\mathrm{Re}\langle Q_kR_i x_i,X_k Q_i x_i\rangle .
$$

The two vectors across $X_k$ have norms bounded by $q_i+q_k$ and $q_i$. Their upper-energy flag-$k$ components each have norm at most $b_{ik}=\|t_k\|+w_k(q_i+q_k)$. To see this, drop the contraction onto flag $i$ down, substitute $y_k=t_k+w_kR_k x_k$, and use $Q_kR_i R_k=-Q_k Q_i R_k$ and $\|Q_iR_k x_k\|\le q_i+q_k$. The flip pairs an upper component with a lower one each time. Hence

$$
\sum_i U_i
\le \sum_{i,k\sim i}a_i w_k(2q_i+q_k)b_{ik}
\le 9d\eta E .
$$

For the last inequality use $w_i q_i,\|t_i\|\le\sqrt{e_i}$. Each summand is at most $\eta(2\sqrt{e_i}+\sqrt{e_k})(\sqrt{e_i}+2\sqrt{e_k})$. Sum over both orientations of each edge and apply $2\sqrt{e_i e_k}\le e_i+e_k$. This proves the stated estimates.

## Why a higher power of the penalty ratio fails

Take two equal weights $a_1=a_2=a$ and the two qubit projections

$$
R_{1,2}=\tfrac12(I+\tfrac12 Z\pm\tfrac{\sqrt3}{2}X)
$$

with Pauli matrices $Z,X$. Eliminate the two one-up components of the eigenvalue equation near energy zero. Their diagonal operator is $(1+a-E)I$. The remaining two components (both down, both up) see only $S=R_1+R_2$ and $R_1R_2+R_2R_1=S^2-S$. For each eigenvalue $\lambda=3/2,1/2$ of $S$, the matrix

$$
\begin{pmatrix}2a-E&0\\0&2-E\end{pmatrix}
-\frac{a}{1+a-E}
\begin{pmatrix}\lambda&\lambda^2-\lambda\\
\lambda^2-\lambda&\lambda\end{pmatrix}
$$

must have zero determinant for an eigenvalue in that sector. Each determinant has a simple root at $E=a=0$ with initial slope $2-\lambda$ in $a$. All other energies stay away from zero by continuity. The lower branch therefore has $\lambda=3/2$. Expanding its root gives

$$
E=\tfrac12 a+\tfrac{15}{32}a^2+O(a^3),
\qquad \frac{aE'(a)-E(a)}{E(a)}=\tfrac{15}{16}a+O(a^2).
$$

Thus even at degree one the linear order in $\eta$ cannot improve uniformly. A further consequence for the degree dependence follows by taking $m$ identical copies of each of these two projections, each copy with its own flag. The leading relative coefficient grows with $m$ as shown below.

For $n=2m$ flags let $S=\sum_i R_i$ and $T_{ik}=R_iR_k+R_kR_i$. On the complement of the all-down sector the operator $H-E$ is invertible for small $a$ and $E=O_m(a)$. Its inverse restricted back to the one-up sector is

$$
I-((n-1)a-E)I+\tfrac a2 W^*W+O_m(a^2),
\qquad (Wv)_{ik}=R_k v_i+R_i v_k\quad(i<k).
$$

This follows by expanding about the diagonal up-count. A single off-diagonal flip cannot return to one up. Two flips return through the two-up sector, whose inverse at zero is $1/2$. Odd flip counts give zero. The coupling from all down to one up is $-\sqrt a V$, $(Vg)_i=R_i g$, so $V^*V=S$ and $(WVg)_{ik}=T_{ik}g$. Eliminating the complement gives the all-down equation with matrix

$$
a(nI-S)-EI+a((n-1)a-E) S-\tfrac{a^2}{2}\sum_{i<k}T_{ik}^2+O_m(a^3).
$$

Put $E=a\epsilon$ and divide by $a$. At zero the lowest root is simple, since $S=m(R_1+R_2)$ for the original two projections. The reduced equation is analytic in $a$ by the even flip counts, so this root has a power series. Let $g$ be the top unit eigenvector of $S$ of eigenvalue $\lambda$. Then $E=a(n-\lambda)+O_m(a^2)$ and projecting the next order onto $g$ gives the coefficient of $a^2$ as

$$
\lambda(\lambda-1)-\tfrac12\sum_{i<k}\langle T_{ik}^2\rangle_g
=\sum_{i<k}\langle T_{ik}-\tfrac12T_{ik}^2\rangle_g .
$$

A commuting pair contributes zero. Each of the $m^2$ mixed pairs contributes $15/32$, since $T_{ik}g=(3/4)g$. Hence $E=ma/2+15m^2a^2/32+O_m(a^3)$. The relative error is $(15/16)d\eta+O_d(\eta^2)$ with $d=m$. This establishes the linear growth of the leading coefficient in degree. It does not provide a uniform remainder for that expansion as $m$ grows.

## Scope

This is a finite-dimensional ground-energy result with no required gap above the matter ground space. It gives no relative bound for a difference of two large energies, and it does not test a field relaxation, a current or an excited-state clock. Open here are the best constant and a signed inequality at finite penalty. No specialist check or priority claim accompanies this independent calculation.
