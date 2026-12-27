# Freezing one damped visit

D80 · Local estimates for the cube

Use the smooth extensions $A(v,y),q(y)=A(y,y)$, $m=1+s q$ and the inverses of [QUADRUPOLE §1](QUADRUPOLE.md). In this note $A$ with no subscript denotes the diamond average. Use $U=|s|$, $X=T/L$ and damping $d=\lambda/L$ with $\lambda$ in a compact subinterval of $(0,\infty)$. All estimates hold for sufficiently small $U$, in particular uniformly for $s=b/X$ with bounded $b$. They also hold in reverse time with time displacements measured in that direction.

The calculation allows any fixed transverse polynomial $Q(\zeta)=c_0+\ell\cdot\zeta+\zeta^\top H\zeta$ of degree at most two, $H$ symmetric. With $w=v-y$ the bracket inside the two cutoffs in $A$ is then
$$
 Q((v+y)_\perp/(2T))+
 \frac{w_\perp^\top H w_\perp}{20 T^2}
 +\frac{w^2\operatorname{tr}H}{30 T^2}.
$$
Here $w^2$ is the Minkowski square. This is the centred second moment formula in QUADRUPOLE, retaining the trace term. The bounds there for $D_s=P(K_s m-K)$, the changed edge operators and the tilted inputs apply unchanged. They require smooth separated factors, the diagonal identity and the same bounds on the input derivatives. A fixed smooth transverse gain multiplying the receiver also preserves these input bounds.

The main issue is the order of integration. A small error in each column separately need not give a small error after taking the supremum over its starting point **inside** the displacement integral. We prove this stronger estimate. We also keep the spatial frequency saving on consecutive operations with a count change.

## 1. Column estimate

Write $R(w)=e^{-dw^0}r(w)$, $P=I+R*$, $P_s=(I-K_s m)^{-1}$ and
$$
 R_{s,y}(w)=(P_s K_s)(y+w,y),\qquad
 R^{\rm f}_{s,y}(w)=e^{-dw^0}r(m(y)^{1/4}w).
$$
The second kernel holds the density constant at its starting value. Indeed dilation of each internal vertex cancels one factor of the constant density and leaves the total damping unchanged. There is no vertex factor at either fixed tip.

For a column family $H_y(w)$ put
$$
 \|H\|_{(p)}=\left\|e^{c w^0/L}\sup_y|H_y(w)|\right\|_{L^p_w},
$$
where $c>0$ is sufficiently small. We take the continuous representative in $y$ at fixed $w$. It comes from the causal series on each finite time slab. At fixed displacement, translating every variable leaves the integration domains unchanged and the bounded factors give locally uniform convergence by time ordering. There is a real translation invariant column $G(w)$ with $\|G\|_{(2)}\le CL$ such that
$$
 \begin{aligned}
 \|R_s-R-s q(y)G\|_{(2)}&\le CL(U/X+U^2),\\
 \|R^{\rm f}_s-R-s q(y)G\|_{(2)}&\le CLU^2 .
 \end{aligned}                                                   \tag{1}
$$
Thus the same estimate as on the first line holds for the freezing error. The estimates persist under any fixed finite number of $T\partial_y$ derivatives at fixed $w$.

### A small commutator

For $M_\eta H(w)=e^{i\eta\cdot w/T}H(w)$, write $C_\eta=P M_\eta P^{-1}$. Then
$$
 \|C_\eta-M_\eta\|_{2\to2}\le C X^{-1}|\eta|(1+|\eta|)^2.        \tag{2}
$$
Indeed the symbol $p(\xi)=(1-F(Z))^{-1}$, $Z=(d+i\xi_0)^2+|\boldsymbol\xi|^2$, satisfies
$|\nabla p|/|p|\le C/d$. To see this, $|ZF'(Z)|\le C\min(1,|Z|)$ by the series at zero, continuation beyond each lip and Cauchy's estimate at large radius in [MEAN §2](../smearing-limit/MEAN.md). Also $|1-F(Z)|\asymp\min(1,|Z|)$ and $|\nabla Z|/|Z|\le C/d$ by the two-factor identity in QUADRUPOLE. Integrate along the frequency segment of length $|\eta|/T$, dividing by $p$ at its start. The ratio along the whole segment is bounded by $C(1+|\eta|)^2$ by QUADRUPOLE (2). Plancherel proves (2).

### Expanding at a moving origin

Use $f_n$ of QUADRUPOLE, with radial part $V^n k^{(n)}(V)/n!$, and $h_n=f_n-(-1)^n I$ as convolution kernels. For a kernel $h$ write $h[B]$ for its product with a smooth function of the two tips, evaluating on the diagonal for a delta. Translate both tips by the same $y$ and denote $A_y(v,u)=A(y+v,y+u)$, $q_y(u)=q(y+u)$, $m_y=1+s q_y$. The translated operator $D_y$ corresponding to $P(K_s m-K)$ is exactly
$$
 D_y=sP h_0 q_y+\sum_{n\ge1}s^n P h_n[A_y^n]m_y .
$$
Here a single-variable function on the right denotes multiplication. The delta terms cancel since $m_y\sum_{n\ge0}(-s q_y)^n=1$. The translated column is
$$
 R_{s,y}=(I-D_y)^{-1}
  \left(R+\sum_{n\ge1}s^n P f_n[A_y^n]\delta_0\right).             \tag{3}
$$

We detail the uniformity of this series. Expand $A_y^n$ by Fourier inversion in both rescaled tips. Each term has a scalar phase $e^{i(\eta+\theta)\cdot y/T}$ and factors $M_\eta,M_\theta$ at the output and input. The total variation of the coefficient measure weighted by $(1+|\eta|+|\theta|)^j$ is at most $C_j^{n+1}$ for each fixed $j$. This follows from smooth compact support for $n=1$ and convolution for the powers. The same applies to $q_y$ with a single frequency, and constants use a point mass. Thus a factor in the operator series uses
$$
 P M_\eta h_n M_\theta=C_\eta(P h_n) M_\theta,
 \qquad \|P h_n\|_{2\to2}\le C^{n+1}
$$
by QUADRUPOLE (3). A factor in the starting column uses $C_\eta P f_n\delta_0$. Here $\|P f_n\delta_0\|_2\le C^{n+1}L$ by the cone bound for $f_n$, its bounded multiplier and $\|R\|_2\le CL$.

For each product, integrate the norms of its operator factors and its final column against **absolute** Fourier coefficients. This bounds the $L^2_w$ norm of the supremum over $y$ by Minkowski, since only the scalar phases still depend on $y$. One can first take the supremum on a countable dense set, so equality of the column formulas almost everywhere in $w$ for each fixed $y$ is enough. The same argument with a polynomial weight gives translated derivatives by submultiplicativity. The integrated operator series for $D_y$ costs $O(U)$ and the starting column costs $O(L)$, so the terms of degree at least two in (3) cost $O(LU^2)$ by the geometric series. These estimates also hold with the exponential weight in (1). Each product is causal and damping multiplies along its displacements, including the identity terms. Reducing $\lambda$ by $c$ therefore gives the weighted estimate. We can reduce it further by a fixed amount to pay for any fixed power of $|w|/L$, since $|w|\le\sqrt2 w^0$ on the cone. These damping identities follow first for finite products on bounded time intervals and then by convergence.

### The term of degree one

Its coefficient is
$$
 P f_1[A_y]\delta_0+P h_0 q_y R+P h_1[A_y]R .
$$
Freezing all multipliers at the origin in the translated variables gives $q(y)G$, with
$$
 G=P f_1\delta_0+P(h_0+h_1)R.
$$
In each Fourier term of the last two summands the freezing difference, apart from the scalar phase, has the form
$$
 (C_\eta-M_\eta)(P h_n) M_\theta R
 +(M_\eta-I)(P h_n)R
 +M_\eta(P h_n)(M_\theta-I)R .
$$
The first term costs $O(L/X)$ times a polynomial in the frequencies by (2). For the others use $|e^{i\eta\cdot w/T}-1|\le |\eta||w|/T$ and the displacement moment just proved for $(P h_n)R$ and $R$. For the atom term omit the third term and use $P f_1\delta_0$ in the other two. Integrating the bounds proves the first line of (1). The same series for a constant density uses no modulations, giving the second line, including derivatives of $q(y)$ in the frozen series.

## 2. Squared and mixed step measures

Write $\beta^2(\lambda)=L^{-2}\int R^2$ and $a=L^{-2}R^2$. Compare the actual column with the surrogate $m(y)^{-1/4}R$, assigning the isometry factor $m(y)$ to the starting visit. The two squares and their mixed product have densities
$$
 a_{k,y}(w)=L^{-2}m(y)^{1-k/4} R_{s,y}(w)^{2-k}R(w)^k,
 \qquad k=0,1,2 .
$$
The middle one may be signed. For all three,
$$
 \begin{aligned}
 a_{k,y}&=a+s q(y)\,g_k+E_{k,y},\\
 g_k&=(1-k/4)a+(2-k)L^{-2}RG,\\
 \|g_k\|_{(1)}&\le C,\qquad \|E_k\|_{(1)}\le C(U/X+U^2),\\
 \int g_k&=\tfrac12\beta^2(\lambda)+O(L^{-1}).
 \end{aligned}                                                    \tag{4}
$$
In particular $\|a_k-a\|_{(1)}\le CU$, the error in the squared frozen kernel measured by $\|L^{-2}m(R_s^2-(R_s^{\rm f})^2)\|_{(1)}$ is $O(U/X+U^2)$, and the same bounds control integration at fixed **arrival** since the start can be chosen as a function of $w$. The first three lines follow by (1), Taylor expansion and Cauchy–Schwarz. The estimates hold with a fixed exponential weight, hence also with any fixed polynomial displacement moments in units of $L$.

For the mass, first use a constant multiplier $M$ in the frozen square. Substitution $v=M^{1/4}w$ gives exactly
$$
 L^{-2}M\int e^{-2dw^0}r(M^{1/4}w)^2\,dw
     =\beta^2(\lambda M^{-1/4}).
$$
By [REDUCTION](REDUCTION.md), $\beta^2(\lambda)=\lambda_*^2/\lambda^2+O(L^{-1})$ with the same approximation after differentiating in $\lambda$. Indeed the radial replacement error $|\sqrt{t^2-u^2}\,\mathbf1_{u<t}-t|\le u$ at proper time $u$ still gives $O(L^{-1})$ with an extra $2t/L$ in the time integral. Differentiating at $M=1$ gives $\int g_0=-(\lambda/4)(\beta^2)'=\beta^2/2+O(L^{-1})$ by the frozen line of (1). Since $g_2=a/2$ and $g_1=(g_0+g_2)/2$, this proves (4). The shape of $g_0$ need not agree with $a/2$.

## 3. Consecutive operations involving a count change

Use the operators of [DENSITY §2](DENSITY.md), initially without mark factors. Set $\Lambda=\log(2L)$ and let $Z_L(H)$ be the norm after applying the spatial Fourier weight
$$
 \omega(\boldsymbol\xi)=\min(1,(L|\boldsymbol\xi|)^{-1/2})
$$
in the ordinary coordinate, integrating all other marks as parameters. We claim
$$
 \begin{aligned}
 \sup_y Z_L(R_{s,y})&\le C\sqrt\Lambda,\\
 \|B_{1,s}H\|_2&\le CL\sqrt\Lambda\, Z_L(H),\qquad
 \|B_{1,s}H\|_2\le CL\|H\|_2,\\
 Z_L(B_{1,s}H)&\le C\Lambda^{3/2}\|H\|_2 .
 \end{aligned}                                                    \tag{5}
$$
The same estimates for the differences from their homogeneous counterparts gain $U$.

First, modulation $M_\eta$ costs at most $C(1+|\eta|)^{1/2}$ in $Z_L$, since $L/T\le1$ and $\omega$ is comparable to $(1+L|\boldsymbol\xi|)^{-1/2}$. The operator $C_\eta$ costs at most $C(1+|\eta|)^{5/2}$ by the multiplier ratio in §1. All convolution multiplier bounds on $L^2$ hold in $Z_L$ as well. Thus $D_s$ costs $O(U)$ in this norm by the same absolutely integrated expansion, and $(I-D_s)^{-1}$ costs $1+O(U)$.

For the first line use (3). The $Z_L$ norm of $R$ is $O(\sqrt\Lambda)$ by [COUNTS §5](../typical-smearing/COUNTS.md). The same bound times $C^{n+1}$ holds for $f_n$ since the absolute Gaussian bound gives the same low-frequency estimate by COUNTS §3. Explicitly its radial envelope has bounded integral in squared proper time, so the squared norm below spatial frequency $q$ is $O(C^{2n+2}qL)$. Use the weight one below $L^{-1}$, dyadic shells up to $L$, then the full norm with weight at most $L^{-1}$. For $P f_n\delta_0=f_n+f_n*R$ the second term uses the bounded multiplier of $f_n$ on $R$. This proves the claim for the column.

For the ordinary count change first leave $P$ after the edge. Its radial Taylor coefficients, with damping understood, are
$$
 u_n(p)=V^n k^{(n+1)}(V)/n!,\qquad V=\pi p^2/24 .
$$
They obey $|u_n(p)|\le C^{n+1}e^{-c' p^2}$ and $\int_0^\infty p^2 u_n(p)\,dp=0$ by dilation of the zero moment, as in QUADRUPOLE §2. With no multipliers at the tips, COUNTS §§2–3 and 5 give the last two lines of (5) times $C^{n+1}$. Indeed their proofs use only this absolute envelope and moment for the changed profile. In particular the incoming squared multiplier bound is $C^{2n+2}\min(L^2,L\Lambda/|\boldsymbol\xi|)$ and the outgoing squared norm below frequency $q$ is bounded by $C^{2n+2}qL\Lambda^2$ times the squared input norm.

The earlier tip carries $M_\theta m$ on the input and the later tip gives $C_\eta$ on the output after moving its modulation through $P$. Their costs grow at most polynomially in the Fourier variables in both norms. Sum the coefficients against $s^n$ and apply $(I-D_s)^{-1}$. This proves (5), including the gain for differences by subtracting the degree-zero term.

Now give each mark at $z$ its factor $L^{-1}\sqrt{m(z)}$, denoting these operations by bars. Multipliers on integrated marks are bounded independently of the ordinary coordinate. Thus $Z_L(\bar V_s H)\le C L^{-1}\sqrt\Lambda\|H\|_2$ by the first line of (5), integrating the fixed starting visit against the squared input. It follows that
$$
 \|\bar B_{1,s}\bar V_s\|\le C\Lambda/L,\qquad
 \|\bar B_{1,s}^2\|\le C\Lambda^2/L .                              \tag{6}
$$
All these compositions use the full space, with ordering supplied by causal support. For $j\ge2$ the ordinary $\bar B_{j,s}$ costs $C^j\Lambda L^{1-j}$, and for $j\ge1$ the visit followed by an edge from that atom $\bar C_{j,s}$ costs $C^j\Lambda L^{-j}$ by QUADRUPOLE §2. These latter bounds also hold for the direct and propagated parts separately. Indeed the direct part is bounded separately in COUNTS §4 by absolute values, and subtraction from the full operator bounds the rest. In particular the reversed two-count edge with only $P_s-I$ after it still costs $O(\Lambda/L)$ including its two marks.

## 4. Bounds at both ends

Use the tilted pulses $J_*,W_*$, longitudinal squared mass $M_L$ and norms $N,N_\perp$ in [LOCATION](LOCATION.md). Put $h_{J,s}=L^{-2}P_s J_*$, and use the reversed inverse on $W_*$ for $h_{W,s}$. The unscaled endpoint kernel is
$$
 A_s(z,x)=R_{s,z}(x-z)h_{J,s}(z)+(B_{1,s}h_{J,s})(x;z).
$$
Define $B_s(q,p)$ in reverse time in the same way, with $q$ the mark nearest the receiver. No mark density has been included here. In particular the direct part of $B_{1,s}$ is present at both ends.

For $E=A_s$ or $B_s$ write $E_w(z)$ in mark and displacement variables as in LOCATION, with $x=z+w$ for $A_s$ and $p=q-w$ for $B_s$. Set $\mathcal D=(L\partial_{z_\parallel},T\partial_{z_\perp})$ at fixed $w$, using $q$ in place of $z$ for $B_s$. For $|\alpha|\le3$,
$$
 \|\mathcal D^\alpha E_w(z)\|_{L^2_{z,w}}\le CLT\sqrt{M_L}.          \tag{7}
$$
The difference from the homogeneous kernel gains $U$. In fact the scaled derivative bound of [QUADRUPOLE §3](QUADRUPOLE.md) gives $O(T\sqrt{M_L})$ for the inputs. Its face calculation works at the actual $\lambda$ in a compact positive interval using $M_L$ at that damping. The fields obey the same bound by $\|P\|=O(L^2)$ and the bounded inverse correction, with gain $U$ for their differences. A derivative in (7) translates the mark and output together, so the translation invariant parts of the operators commute with it. In the other parts translate all integration variables too. Each derivative then acts on the field or on the Fourier phases of the smooth coefficients, at a cost bounded by a polynomial in the sum of the absolute frequencies. The proof of (1) and the ordinary $L^2$ bound of (5) absorb these weights, still gaining $U$ on the operator differences. This proves (7) without differentiating a cone indicator.

Consequently
$$
 \begin{aligned}
 N(E)+T N_\perp(E)&\le CLT\sqrt{M_L},\\
 \sup_x\int |A_s(z,x)|^2\,dz+\sup_p\int |B_s(q,p)|^2\,dq&\le C M_L .
 \end{aligned}                                                    \tag{8}
$$
Differences gain $U$ in the first bound and $U^2$ in the second when squaring the differences. For the first use scaled transverse Sobolev embedding at each fixed displacement and longitudinal position. For the second bound each integral by $\int\sup_z|E_w(z)|^2\,dw$. The four-dimensional $H^3$ embedding at scales $L,L,T,T$ divides the squared derivative bound by $L^2T^2$. The same estimates apply with additional factors $m$ to fixed real powers at either end, including their changes from one in the difference argument.

With damping halved the second line is at most $CT^2$, since the longitudinal squared mass there is at most $CT^2$. For the original damping, restricting to $x^0\ge DT/4$ or $DT-p^0\ge DT/4$ in the respective endpoint gives an extra factor $O(e^{-c'' X})$ in (8) for some $c''>0$. Indeed all damping from the pulse to that end combines to $e^{-d x^0}$ or $e^{-d(DT-p^0)}$. Retain half and apply the half-damping bounds to the rest. The ratio $T^2/M_L\le e^{O(\log^2 X)}$ by the face estimate, so the exponential saving persists.

These are local estimates. The signed first variation in (4) controls the mass of a single step. A variance equivalent still requires control of the longitudinal overlap after summing paths.
