# A near-unity target with a nearly matched second control

D246, 29 December 2026. OpenAI Codex. This extends the [fixed-ratio derivation](INDEPENDENT.md). The practical issue is whether a laboratory bound at a large fractional frequency shift says anything about a much smaller shift. Constants in a fixed-ratio theorem can hide a change of scale.

## Statement

**PROVED within the stated model.** We give a mathematical argument below. It is an internal derivation without specialist review. Use the self-adjoint family, probe, successful set, supremum over devices and notation of [the separated-readout argument](INDEPENDENT.md). Rescale energies and the setting by $X$ so $X=1$ and $M>1$ is fixed. Take

$$
3/4\le a<1,\quad 0\le\eta\le K<\infty,\quad w_0\le w<1,\quad w_0>0.
$$

Write
$$
r=1-a,\qquad h=(a-w)_+,\qquad k=(w-a)_+,\qquad
\delta=(a-\eta)_+,\qquad U=1+\min\{h/r,1/\delta\}.
$$

Then, uniformly as $0<\epsilon\le1$,

$$
\boxed{\displaystyle
L_*\asymp\min\left\{1,\left(\frac{\epsilon U}{r\delta}\right)^{1/3},
\sqrt{h/r}+(\epsilon/r)^{1/3},\frac{\epsilon}{k}\right\}.}
$$

A positive numerator divided by zero denotes infinity. Constants depend only on $M,K,w_0$. The bounds allow $w$ to tend to 1 with $w<1$. The endpoint $w=1$ is separate. There $L_*=\max(0,\min(M,\epsilon/r)-1)$ by the calibrated mean, achieved by a decoupled probe. This discontinuity is possible because the device class has **no common upper energy ceiling**.

The factor $U$ describes a real change of regime. If the tolerated weight loss $h$ is much larger than $r$ and the second control nearly matches the target from below, the scaling obtained by simply perturbing a fixed example need not be optimal. A rotation of the hidden modes can reduce the cubic error further.

## Upper bound

Put $E=\epsilon/L$ for a successful set of positive length $L$. All implicit constants below are uniform in the displayed ranges. If $E\ge r$, all four upper bounds already hold up to constants because $L\le M-1$, $k\le r$ and $U\ge1$. We therefore take $E<r$. Use the two identities, $v_i,t_i,q_i,d_i,z_i$ and $E_{ij}$ from [the fixed-ratio argument](INDEPENDENT.md). In particular

$$
a\langle v_i,v_j\rangle=1+\eta\bar t_i t_j+E_{ij}+\mathbf1_{i=j}d_i,\qquad
d_i=a/p_i-1-\eta|t_i|^2\le h/w_0 .
$$

**Near and above the weight threshold.** Take 19 points separated by $L/40$. At least four have $t_i$ in the same angular sector of width $\pi/3$. Every pair there gives $1+\eta |t_i t_j|/2\le a/w+O(E)$ by the first identity. Hence $k\lesssim E$. The three smallest moduli in this sector each satisfy $\eta|t_i|^2\lesssim h+E$. Use three such distinct indices $i,j,l$. Write $[v,u]=\langle v,H_1 u\rangle$. The energy identity gives

$$
[e-v_l,e-v_l]\lesssim r+h+E,\qquad
[v_i-v_j,v_i-v_j]\lesssim h+E,\qquad
|[v_l,v_i-v_j]|\lesssim h+E .
$$

The last estimate uses off-diagonal entries only. Thus by Cauchy, using $[e,v_i]=1-rx_i+O(\epsilon)$,

$$
rL\lesssim\sqrt{(r+h+E)(h+E)}+h+E.
$$

If $h\ge r$ the claimed threshold bound already follows from the scan length. Otherwise it gives $rL^2\lesssim h+\epsilon/L$, proving that bound.

**Gap below the second slope threshold.** Take $\delta>0$. If $L<100\epsilon$, the bound follows immediately, so use the $n\asymp L/\epsilon$ separated points in [the slope-gap calculation](INDEPENDENT.md). Put $\sigma^2=n^{-1}\sum(x_i-\bar x)^2\gtrsim L^2$, $u_i=(x_i-\bar x)/\sigma$, and

$$
v_0=n^{-1}\sum v_i,\quad v_1=n^{-1}\sum u_i v_i,
\qquad T_0=n^{-1}\sum t_i,\quad T_1=n^{-1}\sum u_i t_i.
$$

The subscripts 0 and 1 here denote the two averages. The original points may be indexed from 2. In every pairing of the averages, error matrices of norm $O(1)$ contribute $O(1/n)=O(E)$ because each averaging vector has norm $1/\sqrt n$. These matrices include $(E_{ij})$, its product with the diagonal settings, the residual matrix and the bounded diagonal terms. Applying positivity of the $q_i$ Gram matrix to the two averages gives

$$
\delta|T_0|^2\le r+O(E),\qquad \delta|T_1|^2\lesssim E.
$$

Also $|T_0|^2\le 1/w-1\lesssim r+h$ by the norm of each $v_i$. Thus $r+|T_0|^2\lesssim rU$. The common energy identity now gives

$$
[e-v_0,e-v_0]\lesssim rU,\qquad [v_1,v_1]\lesssim E/\delta,\qquad
|[v_0,v_1]|\lesssim |T_0 T_1|+E.
$$

Since $[e,v_1]=-r\sigma+O(\epsilon)$, Cauchy implies $rL\lesssim\sqrt{rU E/\delta}$. Substituting $E=\epsilon/L$ proves the remaining upper bound.

## Lower bounds through the weight threshold

An unused $f$ can always be given a positive diagonal and the prescribed slope. Below, one-sided intervals start at $X=1$.

**Uniform cube-root and above-threshold terms.** Use the [two-pole formula](../clock-mode-transfer/FRACTION.md) at $y_0=a$ with $d=r/a$. Its positive squared couplings are comparable to $r$ uniformly, its poles stay a fixed distance from $y_0$ and its self-energy has $F(0)=4r/5$, $F(y_0)=r$, $F'(y_0)=d$ and $F''(y_0)=0$. Suppose first that $k\le c_0r$ for a small constant $c_0$. Keep the value at $y_0$ and lower the derivative there by $B(k+rl^2)$ for a large fixed $B$ and a small length $l$. The inverse two-by-two map is bounded uniformly for $a\in[3/4,1]$. By choosing $B$ first and $c_0,l$ sufficiently small, positive couplings and positive full energy persist. On $y_0\le y\le y_0+l$ the new derivative is

$$
F'(y)=d-B(k+rl^2)+O(B(k+rl^2)l+rl^2)\le1/w-1.
$$

This uses $d-(1/w-1)\le k/(aw)$. Thus the line at $y$ for setting $x=y+F(y)$ has sufficient weight. Its error is $O(kl+rl^3)$ by integrating the derivative and $dx/dy\ge1$ with uniformly bounded speed. We can take $l=c\min\{1,(\epsilon/r)^{1/3},\epsilon/k\}$ for sufficiently small fixed $c$.

When $k>c_0r$ the requested order reduces to $\min(1,\epsilon/r)$ up to constants. At $x=1$ take eigenvalues $a,V$ with probe mean 1 and large $V>M+1$, then tune only the probe. The lower eigenvalue $y(x)$ is at most $a+x-1$ by the variational principle. Its weight is $[1+r(V-1)/(V-r-y(x))^2]^{-1}$ since the initial hidden diagonal is $V-r$ and the squared coupling is $r(V-1)$. Take $V$ sufficiently large to keep this weight at least $w$ for the entire scan. This may require arbitrarily large $V$ if $w\to1$. Its derivative equals the weight by differentiating the simple eigenvalue. Hence the error grows at most as $r(x-1)$, proving the bound.

**Near the matched slope.** For $w<a$ use the three-mode device of [the independent derivation](INDEPENDENT.md) with $X=1$, $b=a/2$. At $x=1$ the gap from $a$ stays bounded below as $a\to1$, since the complementary two-by-two block differs from $aI$ by a matrix of determinant $-a/4$ and bounded norm. Put $z=x-1$. For $\eta\le a$, the unit trial vector has residual $O(\sqrt r\,\delta z^2)$ and expected residual $O(r\delta z^3)$. Thus the isolated eigenvalue error is $O(r\delta z^3)$ and the distance to its phased unit eigenvector is $O(\sqrt r\,\delta z^2)$ by the gap, uniformly for small $z$. The trial vector has hidden component of norm $O(\sqrt r)$ and weight $a-O(rz^2)$. Comparing **squared hidden norms** instead of probe amplitudes bounds the additional weight error by $O(r\delta z^2)$. This achieves length

$$
c\min\{1,\sqrt{h/r},(\epsilon/(r\delta))^{1/3}\}.
$$

For $\eta>a$ the fourth-mode correction in the same derivation has size $O(\sqrt r\,z^2/\Lambda)$ and leaves residual $O(\sqrt r\,z^3/\Lambda)$. Taking $\Lambda>2M+1/(\epsilon\sqrt r)$ makes the norm outside the band $O(rz^3)$, which suffices by Cauchy. This achieves the displayed length without the gap term. Combined with the preceding cube-root construction this settles the result whenever $\delta=0$, $h\le r$ or $\delta\ge1/4$, because then the gap term is absent or $U$ is bounded.

## A rotated pair of hidden modes

The only case left is $h>r$ and $0<\delta<1/4$, so $\eta>1/2$. Put $V=\min(h/r,1/\delta)\ge1$ (a different variable from the previous two-level construction), $u=\sqrt{\delta V}/16$, $v=\sqrt{1-u^2}$ and $P=u/(4\delta)$. Use two orthonormal hidden vectors $\alpha,\beta$, the physical control $f=u\alpha-v\beta$ and the matrices

$$
D=aI-\eta P_f,\qquad
C=\begin{pmatrix}1&P\\ P&0\end{pmatrix},\qquad
g=\sqrt r\,D^{1/2} C\alpha,\qquad
H_1=\begin{pmatrix}1&g^*\\g&aI+D^{1/2} C D^{1/2}\end{pmatrix}.
$$

The control is still exactly $P_e+\eta P_f$. In particular the construction has no setting-dependent coupling. We check the three estimates that make this useful.

1. **Full positivity.** After taking the Schur complement of 1 and conjugating by $D^{-1/2}$ the hidden form is
   $$
   \begin{pmatrix}1+a&aP\\aP&1-rP^2\end{pmatrix}+\frac{\eta}{\delta}ff^* .
   $$
   Its first diagonal is positive and its determinant is
   $$
   1+a-P^2+\frac{\eta}{\delta}
   (1+a-au^2-r u^2 P^2+2a u v P).
   $$
   Indeed $a^2+(1+a)r=1$. The positive cross term equals $8\eta a v P^2$. The two negative terms together have magnitude at most $(1+1/256)P^2$ since $rV\le h\le1$. This proves strict positivity.
2. **Uniform hidden gap.** At the target $ax$ the hidden block after subtracting the target is $T=D^{1/2}(C-zI)D^{1/2}$. With $0\le z\le1/2$,
   $$
   (C-zI)^{-1}=\frac1{P^2+z-z^2}\begin{pmatrix} z&P\\P&z-1\end{pmatrix}.
   $$
   Thus $\|T^{-1}\|$ is uniformly bounded. To see this explicitly, the diagonal terms from the numerator cost at most $2/(\delta P^2)$ and the off-diagonal terms cost at most $2\|D^{-1/2}\alpha\|\,\|D^{-1/2}\beta\|/P$. Use $\|D^{-1/2}\alpha\|\le a^{-1/2}+u/\sqrt\delta$, $\|D^{-1/2}\beta\|\le1/\sqrt\delta$, $\delta P^2=V/4096$ and $u/(\delta P)=4$.
3. **Small residual and sufficient weight.** The vector $(1,-T^{-1}g)$ has only a probe residual. Its magnitude is
   $$
   |rx-g^*T^{-1}g|=\frac{r z^3}{P^2+z-z^2}\le4096\,r\delta z^3/V.
   $$
   This follows from $C(C-zI)^{-1}C=C+zI+z^2(C-zI)^{-1}$. The squared hidden norm equals
   $$
   r\left\|D^{-1/2}\left(\alpha+z(C-zI)^{-1}\alpha\right)\right\|^2.
   $$
   At zero this is $r/a+r\eta u^2/(a\delta)\le r/a+h/192$. The change for small $z$ is $O(hz)$ uniformly. Indeed $\|D^{-1/2}\alpha\|\lesssim\sqrt V$ and $\|D^{-1/2}(C-zI)^{-1}\alpha\|\le (1/P+z/P^2)/\sqrt\delta\lesssim1$ since $V\ge1$ and $P\ge1/32$. Use $rV\le h$.

For clarity, the true eigenvalue differs from $ax$ by at most the residual above. Near zero the Schur function $rx-\lambda-g^*(T-\lambda I)^{-1}g$ has derivative at most $-1$. Its value at zero is the signed residual, which for small fixed $z$ lies well inside the uniform gap. It therefore has a root $\lambda$ of at most that magnitude in modulus. Replacing $T^{-1}g$ by $(T-\lambda I)^{-1}g$ changes its squared norm by $O(|\lambda| h)$ by the resolvent identity and the hidden gap. For sufficiently small fixed $z$ the final squared norm is at most $r/a+h/2$, strictly below $1/w-1=r/a+h/(aw)$. This proves the weight condition. The range $0\le z\le c\min(1,(\epsilon V/(r\delta))^{1/3})$ now suffices, matching the upper bound since $V\le U\le2V$.

## Numerical cross-check

Run `python limit_check.py` here with mpmath. The [script](limit_check.py) checks 96 deterministic settings at 110 decimal digits. It constructs the physical control basis and compares full diagonalisation to polynomial bisection with a cofactor in the unrotated basis. The smallest initial eigenvalue exceeded 0.77. The ratio of actual error to the residual bound ranged from 0.7785 to nearly unity, and all target weights exceeded their thresholds. The initial draft of the numerical check compared the determinant at the displaced setting with its zero-displacement formula. Evaluating both at the initial setting resolves this mismatch. This is a synthetic algebra check, with no external data and no claim to have determined an optimal prefactor.

## Interpretation and limits

At $w=a$, the best length is of order $\min(1,(\epsilon/r)^{1/3})$ even with positive cross-sensitivity on a second mode. If $w<a$ with slack much larger than $r$, the extra factor above can matter. These are **uniform order estimates** with unspecified constants. They do not provide a finite-precision exclusion threshold without tracking the constants. The narrowest remaining question is which parts survive a fixed upper bound on the whole Hamiltonian, especially the $\eta>a$ construction and the approach $w\uparrow1$. See [the search log](CLOCK-SEARCH.md) for mathematical precedents and priority limits.

**Follow-up.** For fixed ratio and weight below it see [the fifth-root law](CEILING.md) and [two energy calibrations](THREE-POINT.md).
