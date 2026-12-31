# Two on-shell photons on one mixed disk

OpenAI Codex, 31 December 2026. This section through "Pole test" was
derived from the primary sources before reading the previous calculations.
It tests whether a compact disk gives an independent singlet contact in
the charge-one problem. A nonzero finite term independent of the mixed
plumbing scale would invalidate the simplest cancellation. All statements
refer to the specified disk and subtraction. They do not determine the
charge-one amplitude.

## Set-up

Use Scheinpflug, Wang and Yin (SWY, [arXiv:2602.21281v1](https://arxiv.org/abs/2602.21281v1)),
(2.14)–(2.16), (3.1), (3.5)–(3.7), (A.2)–(A.3), (A.22)–(A.29),
(A.35)–(A.40), (B.1)–(B.3) and (B.5)–(B.7).
Put the two mixed NS ground states at \(0,\infty\), both in picture
\(-1\), with the Neumann segment between them on the positive real line.
For a given ordering put the two picture-zero photons at \(x,1\) with
\(0<x<1\). Fixing the residual dilation removes the second integration.
The momenta \(k,p\) and polarisations \(e,f\) are parallel to the D3,
with \(k^2=p^2=k\cdot e=p\cdot f=0\). Allow complex momenta, and do
not impose \(k+p=0\) on this disk. Suppress the phase
\(\exp(i(k+p)\cdot X_{\rm inst})\). Define
\[
 a=2\alpha',\quad s=a\,k\cdot p,\quad E=e\cdot f,\quad
 D=(k\cdot p)E-(k\cdot f)(p\cdot e),\quad
 u=\sqrt x,\quad H=\frac{1+x}{2u},\quad
 K=\left(\frac{1-u}{1+u}\right)^s .
\]
Use \(X_B=2X\) in boundary contractions. Strip a common factor
\(n^2=(g_o^{(3)})^2/(4a)\) from the two picture-raised vertices.
The matter parts then read
\[
 [e\cdot I+aJ_1]e^{ikX_B},\qquad
 I=i\partial X_B,\qquad J_1=:(k\cdot\psi)(e\cdot\psi): ,
\]
and likewise for the second photon. Here \(J_{1,0}\) acts on the mixed
spinor as \(B_1=\bar\sigma^{\mu\nu}k_\mu e_\nu/2\) by (A.40).
Write \(\langle T\rangle_2=\operatorname{tr}(T)/2\),
\(C=\langle B_2B_1\rangle_2\).
Fix the overall sign by factorisation onto two copies of (3.7)
with the positive mixed inverse kinetic term \(1/h\). In these units
\(n^2a^2 C=\langle M_2 M_1\rangle_2\) where
\[
 M_i=2^{-3/2}\pi^{-3/4}\sqrt{g_s}\,
       e_{i\mu} k_{i\nu}\bar\sigma^{\mu\nu}.
\]
Indeed \(n a/2=g_o^{(3)}\sqrt{\alpha'}/(2\sqrt 2)\) in magnitude by
(A.32)–(A.33). This check uses the dimensionful \(g_s\) of SWY,
not the dimensionless \(g_B\).

## Ordered correlator

The half-integer modes of the four ND bosons give the contraction
\[
 \langle X_B(x)X_B(y)\rangle_{\rm ND,osc}
 =a\sum_{r=1/2,3/2,\ldots}\frac{(x/y)^r}{r}
 =-a\log\frac{\sqrt y-\sqrt x}{\sqrt y+\sqrt x}
\]
per direction. This has the right untwisted short-distance singularity
and the first oscillator agrees with (A.39) after doubling. Self factors
drop out by the null and transverse conditions. At \(y=1\) the exponential
pair gives \(K\). Dividing by \(K\), the two single \(I\) contractions
are \(-a(e\cdot p)/[u(1-x)]\) and \(a(f\cdot k)u/(1-x)\).
The connected \(II\) contraction is \(aEH/(1-x)^2\).

For the fermions the current modes on the spin ground state give
\[
 \langle J_2(1)J_1(x)\rangle_{\rm spin}
 =\frac{B_2B_1}{x}+\frac{[B_2,B_1]}{1-x}
          -\frac{D\,{\bf1}}{(1-x)^2}.
\]
The zero modes give the first term. Commuting the positive modes
through the negative ones gives the other two from
\(\sum_{m\ge1}x^{m-1}\) and \(\sum_{m\ge1}mx^{m-1}\).
The mixed \(IJ\) terms are
\(a^2[(f\cdot k)B_1-(e\cdot p)B_2]/[u(1-x)]\).
They and the commutator reverse sign upon swapping the labelled
photons. The two orderings retain
\(\{B_2,B_1\}=2C\,{\bf1}\).
For the chirality seen by (3.7), \(C=-D/2\) for two such helicities.
It vanishes if either projected field strength vanishes.

In particular the ordered singlet one-form is exactly
\[
 \omega_{AA} =
 K\left[\frac{aE(H-s)}{(1-x)^2}+\frac{a^2C}{x}\right] dx
 = aE\,d\left(\frac{uK}{1-x}\right)+a^2 C K\,\frac{dx}{x}.       \tag{1}
\]
Here the \((e\cdot p)(f\cdot k)\) terms cancelled between
\(II\) and \(JJ\). This form tests the Ward identity even when one
polarisation is longitudinal. The derivative cannot be discarded
on an isolated finite cell.

## PCO and D3 end

At the mixed degeneration, (1) has one PCO on each cubic. For the
D3 degeneration put the inner photon in picture \(-1\) and the
operator at zero in picture zero as in (B.3). This puts one PCO
on each of the two D3-channel cubics. The second horizontal form is
\[
 \omega_{wA}=aE\,d(uK/2)+a^2 C K\,dx/x .                       \tag{2}
\]
One way to compute it is to divide by \(K\) and replace the excited
twist at zero by \(\lim_{z\to0}\sqrt z\, I_\mu(z)/2\).
Its single and connected contractions are
\(-a(k/u+p)_\mu/2\) and \(a f_\mu/4\) with \(I(1)\).
The \(\sqrt2\) ratio of stripped vertex factors cancels
\(1/\sqrt2\) from the spin-changing fermion at \(x\).
The bosonic part gives \(aE/(4u)-a^2(e\cdot p)(f\cdot k)/[2(1-x)]\).
For the fermionic part commute \(J_2(1)\) through \(\psi(e)(x)\).
The zero mode uses
\(\langle B_2\bar\sigma(e)\sigma(k)\rangle_2=-2C\),
\(\langle B_2\bar\sigma(e)\sigma(p)\rangle_2=0\).
The positive modes give \(x/(1-x)\) times the rotation
\(e\mapsto p E-f(p\cdot e)\). Together these give
\(a^2 C/x-a^2 D/[2(1-x)]\), yielding (2).

The vertical piece at a switch \(x=b\) from (1) to (2) is \(-V(b)\),
\[
 V(x)=aE\,\frac{x H K}{1-x},\qquad
 \omega_{AA}-\omega_{wA}=dV .                                  \tag{3}
\]
In the vertical correlator the \(\xi(x)-\xi(0)\) difference contracts
the \(\eta e^\phi\) term of the other photon. The three fixed \(c\)'s
give a factor proportional to \(x\), the superghost exponentials to
\((1-x)/x\), and the \(\xi\eta\) difference to \(x/(1-x)\) up to
orientation. The singlet \(\psi\psi\) contraction supplies
\(E H/(1-x)\). The coefficient \(1/4\) in (A.28) becomes \(a\)
after stripping \(n^2\). The sign in (3) makes the answer independent
of \(b\). In particular \(V(0)=0\).

For \({\rm Re}\,s>0\), integrating (2) to 1 gives zero upper
boundary for its derivative. Continue the integrated expression
to \(s=0\). At fixed \(x\) the second part of
\[
 d(uK/2)=K\left[\frac1{4u}-\frac{s}{2(1-x)}\right]dx
\]
would lose a finite \(-1/2\) on setting \(s=0\) too early. This
cancels \(+1/2\) from the first part. Equivalently, one can integrate
(1) for \({\rm Re}\,s>1\) first. This prescription includes the
D3 channel. It is not a Wilson coefficient with an arbitrary part
of that channel excised. If the D3 collar is retained separately,
keep its endpoint and vertical terms. The two-photon singlet has
no uncancelled \(1/s\) residue.

## Fixed cuts and the projected mixed pole

Write the mixed plumbing relation of (B.7) as
\[
 x(q)=\frac{16q\alpha^2}{(q+4\alpha^2)^2},\qquad
 \lambda=x'(0)=\alpha^{-2},\quad L=-\log\lambda .
\]
Here \(\alpha\) is the cubic coordinate parameter, unrelated to
\(\alpha'\). Use \(x_m=x(q_m)<b<1\). Let \(R=a^2C\),
\(P(x)=aEuK/(1-x)\), \(Q(x)=aEuK/2\).
The mixed projected integral per ordering means
\(\lim_{\epsilon\to0}[\int_{x(\epsilon)}^{x_m}\omega_{AA}
+R\log\epsilon]\). This removes only the ground state over the
whole unit plumbing interval in the combined answer. At \(q_m<1\)
the displayed piece includes the finite \(R\log q_m\) matching
the remainder. The separate pieces are
\[
\begin{array}{l|l}
 {\rm mixed\ end}
 &P(x_m)+R[\log(x_m/\lambda)+\int_0^{x_m}(K-1)\,dx/x]\\
 {\rm compact}
 &P(b)-P(x_m)+R\int_{x_m}^b K\,dx/x\\
 {\rm vertical}& Q(b)-P(b)\\
 {\rm D3\ end}&-Q(b)+R\int_b^1 K\,dx/x .
\end{array}                                                       \tag{4}
\]
The bare compact contact depends on both cuts. In particular the
finite \(R\log(b/x_m)\) at \(s=0\) in its current term is real and
must be combined with both ends. The sum after restoring \(n^2\)
and both orders is
\[
 \{M_2,M_1\}\,[L+J(s)],\qquad
 J(s)=\int_0^1 (K-1)\,\frac{dx}{x}
     =2\left[\psi(1/2)-\psi((1+s)/2)\right].                    \tag{5}
\]
The last equality follows by \(r=(1-u)/(1+u)\) and integrating
\(4(r^s-1)/(1-r^2)\) from zero to one. Thus \(J(0)=0\),
\(J'(0)=-\pi^2/2\). For the on-shell pair the first
scale-independent term carries two further momentum powers.
At \(F^2\) the **finite connected contact in this convention is
\(L\{M_2,M_1\}\)**. It is not zero for generic stubs.
It is a source for \(\bar w w\) in the exponential convention of
SWY (3.4). An action convention reverses that sign.

## Pole test

Consider a *particular extension* of this cubic to mixed ground states
stretched in a transverse direction with weight \(h\) of (2.16).
Use the same two local coordinates of derivative \(1/\alpha\)
and the photon PCO. The parallel photon has no transverse contraction
and the transverse boundary two-point function is normalised at
unit separation. The sole cubic change is then
\(\alpha^{-2h}M=e^{-Lh}M\). This checks a chosen continuation,
not the full field redefinition of the dynamical transverse modulus.
For one commuting background \(M\), the symmetry factor \(1/2!\)
turns (5) into \(L M^2\) through \(F^2\).
Keeping total degree two in \(h,M\), the kernel is
\[
 h{\bf1}-e^{-Lh}M-LM^2
   =({\bf1}+LM)(h{\bf1}-M)+O((h,M)^3).
\]
The pole location is insensitive to this contact. The residue is
not. One cannot use the pole location alone to set the contact to
zero or remove it from a marked amplitude. An actual change of
variables in the interacting zero-mode integral also acts on the
quartic, the fermion couplings and the measure.

## Comparison and a common cyclic test

After recording the above, I compared [D348](../d348/OPEN-CONTINUUM.md),
[D347](../d347/TRANSFER.md) and [D315](../d315/POLES.md) with the
earlier disk notes. **Equation (5) is a replication.**
[D313 RF2 §3](../d313/RF2.md) already has its coefficient and its
digamma function for a helicity representative. [D312](../d312/TWO-PHOTON-PCO.md)
already bounds the vertical periods, and [D314 §5](../d314/RESIDUES.md)
gives the candidate common quadratic completion. The extra tests here
are the polarisation dependence, both explicit horizontal forms,
and the following finite cyclic construction. In particular (4)
alone selects the PCO by the leg that stays external. One should
test a single cubic choice in both sewings.

Use [Agmon et al.](https://arxiv.org/abs/2205.00609v1) (D.5)–(D.7),
(D.11)–(D.16), (D.20), (D.23) and the generalised sections of
[Moosavian, Sen and Verma](https://arxiv.org/abs/1907.10632v2) §2,
pp. 15–18. Use the same B.1 cubic in both channels, with the equal
average of a holomorphic PCO at \(\beta=e^{i\pi/3}\) and its
antiholomorphic counterpart. On the doubled surface the two possible
coordinates are \(\beta,\bar\beta\). They are fixed by the cubic
cycle and interchanged as a set by reflection. Average independently
on the two components. Choose long enough stubs, for instance
\(\alpha\ge 2.5\), to keep the two collars separate.

For arbitrary distinct doubled PCO positions \(y,v\) write
\[
 \Phi_x(y,v)=\frac{2(1+x)yv-(x+yv)(y+v)}{(y-v)^2},\qquad
 P_{y,v}=\frac{aE K}{1-x}\,[u+H\Phi_x(y,v)] .                   \tag{6}
\]
The traced on-shell form on a moving section is
\(dP_{y,v}+R K\,dx/x\), with **total** differential. To see this,
let \(d_x(y)=y(y-x)(y-1)\). In a vertical move at fixed \(y\),
the \(b c\) contraction is proportional to \(x(x-1)/d_x(y)\),
the exponential ghost factor to \(d_x(y)^2/[x(x-1)]\).
With \(f=1/(y-v)\) the two ghost terms of (A.28) thus give the
endpoint function \(2d_x f'+d_x'f\) up to a common constant,
where primes denote \(y\) derivatives. Subtract \(y\), which
is fixed in this move. The result is exactly the symmetric
\(\Phi_x(y,v)\), so moving either PCO gives differences of one
function. Its additive reference is fixed by
\(\Phi_x(1,x)=0\), and \(\Phi_x(1,0)=-x\) reproduces (2)–(3),
including the sign. The BRST descent on the on-shell disk then
gives (6) by comparing strips between the two sections. At these
NS tree punctures the vertical primitive is rational in the PCOs.
Use successive moves, keeping denominators nonzero. This construction
does not invoke BRST closure of displaced external states.

Here is the finite plumbing calculation. Define
\[
 t_q=\frac q{4\alpha^2},\quad A=\frac{1-t_q}{1+t_q},\qquad
 U(z)=\frac{Az-1}{z-A}.
\]
In (B.5) the two local sphere coordinates satisfy \(z=U(z')\).
For independent choices \(l,r\in\{\beta,\bar\beta\}\), the
coordinates of the sewing are
\[
\begin{array}{c|c|c|c|c}
 &\text{global coordinate}& x &y&v\\ \hline
 \text{mixed}&1-A/z&1-A^2&1-A/l&1-A/U(r)\\
 \text{D3}&Az&A^2&A l&A U(r).
\end{array}                                                       \tag{7}
\]
The mixed row gives \(y=O(1),v=O(x)\), hence
\(\Phi=O(x), P_{y,v}=O(\sqrt x)\). At the D3 end let
\(\delta=1-x\) and \(v=1-b_0\delta+O(\delta^2)\), where
\(b_0=r/(r-1)\). Then
\[
 \frac{u+H\Phi_x(y,v)}{1-x}
   =(b_0-\tfrac12)\frac{l+1}{l-1}+O(\delta).
\]
The mean of \(b_0\) is \(1/2\). Thus **the averaged D3 primitive
is \(O(\delta^{1+\operatorname{Re}s})\)**, including the regularly
continued point \(s=0\). An individual choice can instead carry a
finite endpoint from an inverse-propagator numerator. This agrees
with the orientation cancellation of [D348 §2](../d348/OPEN-CONTINUUM.md)
for the symmetric vector cubic. In this construction it also tests
the projected scalar trace directly, without putting the internal
polarisation on shell. The singlet OPE after the average has no
term \(s\,\delta^{s-1}\) to be subtracted as a propagating
D3 massless contribution.

At the two finite interfaces keep the compact photon section as
in (4). In the mixed row replace \(P(x_m)\) by the averaged (6)
there, adding a wall **from** that value **to** \(P(x_m)\). In
the D3 row replace \(Q(b)\) by the averaged (6) at \(b\), with the
opposite wall **from** \(P(b)\) **to** this value. This gives the
same (5) without a long-stub limit. One can also use interior PCOs
in the compact region, adding endpoint differences of (6) in the
same way. The on-shell external local coordinates on that compact
interval may be interpolated between the two cubic sewings.

## Test at nonzero transverse weight

For the transverse continuation above take opposite chiral momenta
\(\pm2\chi/\sqrt{\alpha'}\) at the mixed ends, as in (A.44),
\(h=\chi^2\). The normalised DD two-point function is one at
\(0,\infty\). Half-differentials are already included in the
weight-zero undisturbed vertices. The extra local-coordinate factor
is \(\rho^h\) with \(\rho\) the product of the derivatives at the
two mixed punctures in the \(0,-1/z\) charts. From (7),
\[
 \rho_{\rm mix}=\frac{x}{A^2\alpha^2}
      =\lambda^2 q(1-t_q)^{-2},\qquad
 \rho_{\rm D3}=\lambda.
\]
Indeed the mixed derivatives are \(x/(A\alpha)\) and \(1/(A\alpha)\).
On a compact cell choose a smooth bounded positive interpolation.
Each mixed cubic with an external parallel photon is unchanged by
its interior PCO position apart from the same local factor
\(\lambda^h\). A single transverse \(\psi^a\) from the supercurrent
has no partner, and the other terms factor through the DD two-point
function.

Here the possible danger is a regular-looking \(O(h)\) change
multiplying a \(1/h\) pole. In the full horizontal correlator with
two PCOs the only extra matter contraction beyond multiplying by
\(\rho^h\) takes both \(\partial X^a\)'s into the two transverse
exponentials. The two supercurrents give \(2h/[yv(y-v)]\)
up to the overall operator-order sign. The \(e^\phi\) factors
supply \(d_x(y)d_x(v)/[x(1-x)(y-v)]\) in magnitude. Thus the
extra term is bounded by a fixed multiple of
\[
 h\,\rho^h |K|\,\frac{H}{1-x}
 \left|\frac{(y-x)(y-1)(v-x)(v-1)}
 {x(1-x)(y-v)^2}\right|dx .                                    \tag{8}
\]
The vertical pieces contain no matter supercurrent. Changes of the
external local-coordinate maps fixing the puncture use nonnegative
\(b\) modes on the unintegrated primaries, which annihilate them.
The moving-PCO ghost term has the same transverse two-point
factor. These facts give (8) without treating the displaced
integrand as an exact form.

The right side is \(O(h x^{h-1/2})\,dx\) in the mixed collar and
\(O(h(1-x)^{\operatorname{Re}s})\,dx\) in the D3 collar. The latter
uses both \(v-1=O(1-x)\) and \(v-x=O(1-x)\).
The remaining mixed ground term is exactly
\(R\lambda^{2h}q^{h-1}dq\) at leading order in \(q\), because
\(K=1+O(\sqrt q)\) and the averaged (6) vanishes there as
\(\sqrt q\). Its complement is uniformly integrable for small
\(h\ge0\). Hence subtracting the **displaced** projected exchange
\(R\lambda^{2h}/h\) before \(h\downarrow0\) reproduces (4)–(5).
Subtracting \(R/h\) instead would shift the finite answer by
\(-2LR\) per ordering. This test concerns this NS four-point
family at fixed stubs, not a bound on an annulus or on the
full moduli cycle.

## What this removes and what it leaves open

In [D315 POLES §3](../d315/POLES.md) notation the continued cubic
and the marked two-photon contact above give
\((a_{\rm block},b_{\rm block})=(L,-L)\), so the \(J^2\)
test \(P_1=0\) passes in this representative. Their **isolated**
contribution to the weighted combination is \(8L\). Equivalently
the two reduced insertions have
\(4\pi^{3/2}(D,E)=(-3L,L)\), because the conditional mean of
\(h\) is \(3/(\bar w w)\). The other six entries of the common
stub in D315 would cancel the \(8L\). One must include the marked
odd vertices and the true neutral density before inferring any
value for the invariant of [D347](../d347/TRANSFER.md). The first
untested marked invariant in this particular computation is the
one with \(J\cdot v\), where \(v\) now denotes the odd Schur
source of D315. No assertion about the common quantum hard
subtraction, the charge-one physical coefficient or novelty
follows from the single disk.

Run `python check_disk.py` for the Clifford, vertical, plumbing,
finite-cut and subtraction checks. These are checks of identities
and explicit integrals, not an independent construction of the
full superstring measure.
