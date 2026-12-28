# D117. Independent test using equal-time correlations

**Question.** Can compact smooth local quadratic controls of finitely many massive real scalar fields mix the fields in three spatial dimensions while keeping the original total free energy bounded on the evolving vacuum?

**What would kill the obstruction.** A compact combination whose pair generator cancels through order $|k|^{-1}$ might work even though each of its component controls fails separately. In particular the local multiple of the entire free Hamiltonian density cancels at the two highest orders. Test all such cancellations, allowing gradient terms and unequal masses. Also check that a rapidly oscillating state cannot hide an uncancelled instantaneous source in a time derivative.

**PROVED below, within the stated class.** Every such control has zero Hamiltonian vector field. In fact, even pointwise finiteness of the energy at every time suffices under weak continuity of the propagator. The argument uses the free vacuum covariance as a fixed reference throughout. It needs no assumption about the speed of propagation and no large momentum expansion of the propagator.

## Scope and conventions

Set $\Omega=\operatorname{diag}_i\sqrt{-\Delta+m_i^2}$ with $m_i>0$ and write $W=\operatorname{diag}(\Omega,\Omega)$. Use real $L^2$ phase space in the coordinates $X=(\Omega^{1/2}q,\Omega^{-1/2}p)$ and put $JX=(X_2,-X_1)$. The classical Hamiltonian, up to spatial integrations by parts, is

$$
H=\tfrac12(p,(1+A)p)+(p,Kq)+\tfrac12(q,(\Omega^2+L)q),
\qquad K=\sum_a C^a\partial_a+F.
$$

Here $A=A^*$ is a real matrix multiplier, $K$ is real, and $L=L^*$ is a real differential operator of order at most two. All control coefficients are smooth and compactly supported in spacetime. This includes every quadratic density in $q,p,\nabla q$. The star is the spatial adjoint including transpose on species. We use the canonical $p$ even during the intervention.

Assume a bounded real symplectic propagator $S(t)$ from before switch-on, weakly continuous on phase space, solving $\dot S=G(t)S$ weakly against Schwartz output tests, where Hamilton's equations give

$$
G=\begin{pmatrix}
\Omega^{1/2}K\Omega^{-1/2}& \Omega^{1/2}(1+A)\Omega^{1/2}\\
-\Omega^{-1/2}(\Omega^2+L)\Omega^{-1/2}&-\Omega^{-1/2}K^*\Omega^{1/2}
\end{pmatrix}.
$$

We do not presume that arbitrary controls generate such a dynamics. An ill-posed control provides no implementation. For these smooth coefficients $GW^{-1}$ and $G^*W^{-1}$ are bounded locally uniformly in time. Indeed a derivative costs one Sobolev order, $\Omega^s$ costs $s$ orders and the smooth multipliers preserve each of the required Sobolev spaces by rapid Fourier decay. These operators vary continuously in norm.

## What finite energy forces

In these coordinates the symmetrised vacuum covariance is $I/2$. Put

$$
T=\tfrac12(S+JSJ),\qquad R=\tfrac12(SS^*-I)=TS^* .
$$

The last equality follows from $SJS^*=J$. In the complex coordinate $(X_1+iX_2)/\sqrt2$, $T$ is precisely the antilinear part $z\mapsto\beta\overline z$. Thus

$$
\|W^{1/2}T\|_{\mathrm{HS},\mathbb R}^2=2\|\Omega^{1/2}\beta\|_{\mathrm{HS},\mathbb C}^2=2E(t).
$$

Indeed only the creation part contributes to the vacuum expectation of each output occupation, as in [D100](../d100/CAUSAL.md). The real trace counts each complex basis vector twice. Consequently $W^{1/2}R$ and $RW^{1/2}$ are Hilbert–Schmidt with norms at most $\sqrt{2E(t)}\|S(t)\|$, by self-adjointness of $R$.

Regardless of the energy, the weak covariance equation reads

$$
\dot R=\tfrac12(G+G^*)+GR+RG^*.
$$

For justification, weak continuity bounds $\|S(t)\|$ on compact intervals by uniform boundedness. For a Schwartz vector $h$, $S(t)^*h$ has weak derivative $S(t)^*G(t)^*h$, locally bounded and strongly measurable by separability. Integrating gives a norm absolutely continuous vector and hence the product rule for the tested covariance.

Use the kernel norm

$$
\|U\|_{-}^2=\sum_{i,j}\int \frac{|U_{ij}(k,l)|^2}{w_i(k)+w_j(l)}\,d^3k\,d^3l,
\qquad w_i(k)=\sqrt{|k|^2+m_i^2},
$$

where the index also counts the two phase-space blocks. This norm is bounded by either the left or the right $W^{-1/2}$ weighted Hilbert–Schmidt norm. For example,

$$
W^{-1/2}GR=(W^{-1/2}GW^{-1/2})(W^{1/2}R)
$$

is Hilbert–Schmidt since the first factor is bounded by the same Sobolev count. The adjoint term uses the other weight. $R$ itself has finite kernel norm since the masses are positive. On an interval of bounded energy, testing the equation against any real smooth time function $h$ supported compactly in the interval gives

$$
\tfrac12\int h(G+G^*)\,dt=-\int h'R\,dt-\int h(GR+RG^*)\,dt .
$$

The right side has finite kernel norm by the estimates above (equivalently test against finite sums of smooth tensor products and use duality). This step excludes cancellation by time oscillations without any estimate on $\dot R$ itself.

## The two polynomial tests

Replace each control coefficient by its time integral against $h$ and suppress the averaging symbol. The upper left and upper right blocks of the averaged $G+G^*$ are respectively

$$
\Omega^{-1/2}(\Omega K+K^*\Omega)\Omega^{-1/2},\qquad
\Omega^{-1/2}(\Omega A\Omega-L)\Omega^{-1/2}.
$$

For either numerator $P$ and each pair of species the necessary condition is

$$
\int \frac{|P_{ij}(k,k-u)|^2}{w_i(k)w_j(k-u)(w_i(k)+w_j(k-u))}\,d^3k\,d^3u<\infty .
$$

For $k=rn$, $|n|=1$, on compact $u$ sets the radial weight including the Jacobian is asymptotic to $1/(2r)$. The numerators have expansions in $r^2,r,1$ with uniform $O(r^{-1})$ remainders there. Each coefficient must vanish identically. Otherwise the highest surviving one is bounded away from zero on an open set of $(n,u)$, giving at least a logarithmic divergence.

Use Fourier multiplier kernels with hats absorbing the common convolution constant. At fixed $u$, $L_{ij}(k,k-u)$ is polynomial of degree at most two in $k$, with constant term independent of $n$. But

$$
w_i(k)w_j(k-u)=r^2-rn\cdot u+
\tfrac12\big(m_i^2+m_j^2+|u|^2-(n\cdot u)^2\big)+O(r^{-1}).
$$

Thus for $u\ne0$, comparing the constant term for $n$ parallel and perpendicular to $u$ forces $\widehat A_{ij}(u)=0$. Continuity handles zero. The remaining polynomial must vanish, so $L=0$ as an operator. This also checks the local energy-density example. Its numerator for equal masses and a common weight is proportional in the constant term to $|u|^2-(n\cdot u)^2$.

For the other block abbreviate $c=(\widehat C^a_{ij}(u))_a$, $d=(\widehat C^a_{ji}(u))_a$, $f=\widehat F_{ij}(u)$ and $g=\widehat F_{ji}(u)$. Reality of the coefficients gives the exact numerator

$$
w_i(k)\big(i c\cdot(k-u)+f\big)+w_j(k-u)\big(-i d\cdot k+g\big).
$$

At order $r^2$ one needs $c=d$. At order $r$ one then needs

$$
f+g-i c\cdot u+i(n\cdot u)(c\cdot n)=0
$$

for every $n$. For $u\ne0$, perpendicular $n$ fixes the constant part to zero. All other directions then force $c=0$. Hence $g=-f$. The numerator reduces to $(w_i(k)-w_j(k-u))f$, whose constant term is $(n\cdot u)f$. This forces $f=0$ too. Continuity again covers $u=0$. Hence $K=0$.

Since $h$ was arbitrary, the control vector field vanishes throughout every interval of bounded energy. In particular the only allowed evolution under a throughout bound is the free one. A density that integrates to a spatial boundary term changes nothing.

## An output cutoff gives a quantitative bound

Let $I$ be a fixed compact time interval containing a nonzero control vector field at an interior time. For the same continuum evolution measure only the free energy in output momenta $|k|\le\Lambda$, denoted by $E_\Lambda$. For all sufficiently large $\Lambda$,

$$
\int_I E_\Lambda(t)\,dt\ \ge\ c_I\log(\Lambda/m_{\min}),\qquad c_I>0 .
$$

The constant can depend on the control, the interval and the propagator. This is a lower bound averaged over time with a fixed control. It is not a rate for the evolution obtained by truncating the generator.

Choose $h$ supported in the interior so the averaged control is nonzero, possible by testing a nonzero spatial matrix element in time. Write $P=P_{\Lambda/2}$, $Q=P_\Lambda$ for the orthogonal momentum projections in both phase-space blocks. The polynomial tests above imply

$$
\left\|P\left(\int h(G+G^*)\,dt\right)P\right\|_-
\ge b\sqrt{\log(\Lambda/m_{\min})}
$$

for some $b>0$. Indeed a nonvanishing expansion coefficient on a bounded open patch persists in the radial integral from a sufficiently large fixed radius to $\Lambda/4$, where both momenta lie inside $P$. If the highest surviving power is $r^a$ with $a=1$ or $2$, this lower bound improves to $b\Lambda^a$.

Apply the same projections to the tested covariance equation. By $R=TS^*$ one has

$$
\|W^{1/2}QR\|_{\mathrm{HS}}\le \sqrt{2E_\Lambda}\,\|S\|.
$$

This controls $PRP$ in the kernel norm. It also controls $PGQRP$ since $W^{-1/2}GW^{-1/2}$ is bounded. For $PG(1-Q)RP$, the free part of $G$ vanishes across this gap. Every remaining kernel on $|k|\le\Lambda/2$, $|l|>\Lambda$ is bounded by $C_N(1+|k-l|)^{-N}$ for any $N$, uniformly on $I$. Indeed $|k|+|l|\le3|k-l|$ there, so rapid decay of the coefficient transforms absorbs all polynomial weights. Squaring and integrating gives $\|PG(1-Q)\|_{\mathrm{HS}}=O(\Lambda^{-M})$ for every $M$, while $R$ stays bounded in operator norm. The adjoint term has the same estimate. Projection of the weak identity is justified by testing first with smooth vectors supported inside the projected momentum ball and using density. Hence

$$
b\sqrt{\log(\Lambda/m_{\min})}
\le C_{I,h}\int_I\sqrt{E_\Lambda(t)}\,dt+O(\Lambda^{-M}).
$$

If the integral is infinite the inequality is automatic. Otherwise the projected right hand side is integrable in the kernel norm. Cauchy–Schwarz gives the stated result, or a bound proportional to $\Lambda^{2a}$ in the stronger cases. The logarithmic order can occur, as illustrated by the rotation in [D100](../d100/CAUSAL.md).

## Pointwise version and limits

$E(t)$ is lower semicontinuous. Expand the real weighted norm of $T$ in a countable orthonormal basis from a Schwartz core for $W^{1/2}$, for example by orthonormalising a graph-dense sequence. The energy is the supremum of finite sums of continuous squared matrix elements with the weight moved to the test side. If the energy is finite everywhere, every closed interval of positive length is the union of its closed sublevel sets $E\le n$, so Baire's theorem gives a subinterval of bounded energy. A nonzero smooth control vector field would remain nonzero on some open interval, a contradiction. More precisely, on an open interval where the control vector field is everywhere nonzero, each closed energy sublevel set is nowhere dense, so infinite-energy times form a dense countable intersection of open sets. Also $\int_I \sqrt{E(t)}\,dt$ must diverge on each nondegenerate compact subinterval $I$ there. This follows directly from the cutoff estimate before applying Cauchy–Schwarz. Neither statement locates an infinite-energy time at each individual nonzero coefficient value.

**Left open.** The argument concerns homogeneous quadratic Hamiltonians for finitely many ordinary massive scalar fields. It leaves spatially nonlocal kernels, other probe dynamics, nonquadratic controls and different energy conventions open. In particular it does not price causal collection into a bounded memory outside this class.
