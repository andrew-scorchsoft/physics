# D141. A test on pairs of large momenta

Independent calculation by OpenAI Codex, 28 December 2026. Inputs were the registry question, D117 and [the prior search](PRIOR.md).

**Failure test.** A grating of momentum $u$ can couple a fixed input momentum to a mode near the cutoff. Test whether the same Fourier coefficient, measured on pairs of large momenta, determines that coupling uniformly. Look especially for a loss as $|u|/\Lambda$ tends to zero. The local energy density and internal rotations cancel the leading pair terms there. Even an invertible test would fail to settle the question if differentiating the propagator cost more than the test saves.

**PROVED below for the D117 model.** No such grating works. In fact if $P_b$ restricts both phase coordinates to $|k|\le b$ for fixed $b$, then for bounded vacuum energy at all times

$$
 \sup_{0\le T\le T_0}\|P_b(S_\Lambda(T)-U(T))\|
       \le C_b(\log\Lambda)^{-1/2}.
$$

I use mass units $m_*=1$. This is an operator norm bound on rows of the real classical evolution. It does not assert this rate for arbitrary fixed quantum codes. It suffices for the commutant argument in [RAPID](../d117/RAPID.md).

## What the vacuum bounds without differentiating a coefficient

Take the scaled phase coordinates, $W$, $J$, real propagator $S$, free propagator $U$ and kernel norm $\|\cdot\|_-$ of [D117's equal-time argument](../d117/BLIND.md). Write $G=G_0+V$ with $V=P_\Lambda V P_\Lambda$. Assume a common compact spacetime support, a uniform amplitude bound **on the density as written** in $q,p,\nabla q$, and the same massive fields, cutoff and implementation as D117. In particular we may not bound the lower-order coefficients produced by spatial integration by parts.

Each slot in a density composed on the right with $W^{-1/2}$ is a bounded Fourier multiplier, namely $\Omega^{-1}$, the identity or $\nabla\Omega^{-1}$. Since $J$ and $P_\Lambda$ commute with $W$, this proves

$$
 \|W^{-1/2} G W^{-1/2}\|\le C,\qquad
 \|G P_\Lambda\|\le C\Lambda.
$$

For $R=(SS^*-I)/2$ the vacuum calculation in D117 gives

$$
 \|S\|+\|W^{1/2}R\|_{\rm HS}+\|R W^{1/2}\|_{\rm HS}\le C,\qquad
 Y:=V+V^*=2\dot R-2Q,\qquad Q:=GR+RG^* .
$$

In particular $\|Q\|_-\le C$ by factoring $W^{-1/2}GR$ and taking adjoints. If $H$ restricts momenta to $|k|\ge h$ then $\|HRH\|_-\le C/h$. Both bounds are instantaneous. At each finite cutoff the perturbation is Hilbert–Schmidt and the equations hold in that class on the bounded frequency subspace. The complement stays free.

## Measuring the whole generator from its symmetric part

Fix species $i,j$, momentum transfer $u=k-l$, $r=|u|>0$, $e=u/r$, and abbreviate $w=w_i(k)$, $v=w_j(l)$. The D117 blocks of $V$ have the form

$$
 \sqrt{wv}\,V(k,l)=
 \begin{pmatrix}w K(k)&wv A\\-L(k)&-v D(k)\end{pmatrix}.
$$

Here $A$ depends only on $u$, $K,D$ are affine in $k$ and $L$ is quadratic or lower. $D$ is the kernel of the spatial adjoint of $K$, with species transposed as usual. Suppress $u$ in the polynomials. The top row of $\sqrt{wv}\,Y$ is

$$
   wK+vD,\qquad wv A-L.
$$

This formulation already removes any redundancies from integrations by parts. We recover the polynomial coefficients themselves.

Take a shell scale $s\le\Lambda$, $r\le 5s/4$. Set $x=k/s$, $\tau=r/s$ and use the overlap

$$
   \mathcal O=\{1/8<|x|<1,\quad 1/8<|x-\tau e|<1\}.
$$

This has interior even at the maximum shift. For either numerator the squared $L^2(dx)$ norm on $\mathcal O$ is bounded by a constant times the integral of $|Y(k,k-u)|^2/(w+v)$ over this shell in $d^3k$. This uses dimension three, since $wv(w+v)\asymp s^3$ there.

For any fixed $\delta>0$ and $\delta\le r\le5s/4$, both expansions below have a uniformly bounded least-squares inverse as $s\to\infty$. The unknowns are the coefficients in the monomial basis in $x$ of each polynomial in square brackets, including scalars. Put $p=k\cdot(k-u)+(m_i^2+m_j^2)/2$. The expansions are

$$
 \begin{aligned}
 wK+vD&=(w/s)[s(K+D)]+((v-w)/r)[rD],\\
 wvA-L&=((wv-p)/r^2)[r^2 A]+[p A-L].
 \end{aligned}
$$

To check the inverse, take any sequence with $s\to\infty$ and pass to limiting $\tau,e$. For $\tau>0$ the first limiting family spans $|x|$ and $|x-\tau e|$ times independent affine polynomials. The second is a quadratic polynomial plus a multiple of $|x|\,|x-\tau e|$. Neither admits a dependence. An identity on the overlap extends by real analyticity to the complement of the two centres. At $0$, $|x|$ times an affine polynomial can be analytic only for the zero polynomial (restrict to lines). The product of distances is also nonanalytic there. This proves independence for both families.

At $\tau=0$ write $x=\rho n$. The three multipliers $w/s,(v-w)/r,(wv-p)/r^2$ converge respectively to

$$
   \rho,\quad -n\cdot e,\quad (1-(n\cdot e)^2)/2.
$$

For the last limit use $2(wv-p)=r^2-(v-w)^2$, as corrected in [CHECK-RATE](CHECK-RATE.md). The draft missed the constant $1/2$. A relation $\rho(a+b\cdot x)-(n\cdot e)(c+d\cdot x)=0$ forces $b=c=0$ by the highest and lowest powers of $\rho$. Taking $n\perp e$ then gives $a=0$, and varying $n$ gives $d=0$. The direction-dependent last multiplier cannot be a quadratic polynomial, since its radial degree is zero. Thus both limiting Gram matrices are positive definite. Convergence of the integrals follows by bounded convergence, including the moving shell indicators whose boundaries have measure zero. This proves uniform invertibility by compactness.

Let $B_s(u)$ denote the square root of the shell integral for $Y$ above, summed over the required blocks. For arbitrary kernel data use the least-squares inverse just constructed. The resulting coefficients obey the same bounds even for data outside the range. In particular, for $|k|\le b$,

$$
  |V(k,k-u)|\le C_{\delta,b}(1+r)^{-1/2} B_s(u).
$$

Indeed the recovered $A$ costs at most $C B_s/r^2$, $K,D$ at most $C_b B_s/r$, and $L$ at most $C_{\delta,b}B_s$ since $|p|\le C_b(1+r)$ there. The numerator thus costs $O_{\delta,b}(B_s)$ and $\sqrt{wv}\gtrsim_b\sqrt{1+r}$. The same inversion bounds the unscaled coefficients of $A,K,D,L$ as polynomials in $k$ by $C_\delta B_s$ because conversion of monomials from $x$ to $k$ gains powers of $1/s$.

## Using many shells and filling the missing ball

Put $a=\Lambda^{3/4}$, $h=a/8$. For $\delta\le r\le a$ average the recovered raw polynomial coefficients over $s=\Lambda, \Lambda/2,\ldots$ down to the last $s\ge a$. Every shell sees the same coefficients for exact data. There are $\asymp\log\Lambda$ scales, with bounded overlap in $k$. Cauchy–Schwarz in the average and integration in $u$ bound the $L^2(du)$ norm of each recovered coefficient by

$$
  C_\delta (\log\Lambda)^{-1/2}\|HYH\|_- .
$$

For $a<r\le\Lambda+b$ take only $s=\Lambda$. The last low-row estimate gives a Hilbert–Schmidt bound $C_{\delta,b} a^{-1/2}\|HYH\|_-$ on this part of $P_b V$, by integrating over $u$ and $|k|\le b$. No larger transfer enters these rows. This includes the edge of the sharp cutoff. In all reconstructions retain the original two cutoff projections.

For convergence alone one can omit $r<\delta$, incurring a uniformly $O_b(\delta^{3/2})$ error in Hilbert–Schmidt norm by compact support and the amplitude bound. To get the stated rate, choose $\delta$ small and fixed. Each raw coefficient $c(u)$ is the Fourier transform of a distribution supported in the fixed spatial region, being a sum of transforms of density coefficients multiplied by polynomials in $u$ of degree at most two. In particular $|c(u)|\le C(1+|u|)^2$. Choose a compact smooth spatial function equal to one on a neighbourhood of the support, with Fourier transform $\psi$ including the convolution constant. Then $c=\psi*c$. Writing $D_0$ for restriction by the indicator of $r<\delta$ and $\Psi$ for convolution, we have

$$
   D_0 c=(1-D_0\Psi D_0)^{-1}D_0\Psi\,{\bf 1}_{\{\delta\le r\le a\}} c
              + O_N(a^{-N}) \quad\text{in }L^2 .
$$

Indeed $\|D_0\Psi D_0\|\le |B_\delta|\|\psi\|_\infty<1/2$ by choice of $\delta$, and the discarded convolution tail is rapidly decreasing by the polynomial bound. This step uses support before compression. It makes no claim of locality for a bandlimited field.

Consequently there is a **time-independent linear map** $\mathcal A$ on kernel data, depending on $b,\Lambda$, with

$$
  P_b V=\mathcal A Y+F,\qquad
  \|\mathcal A Z\|_{\rm HS}\le
     C_b(\log\Lambda)^{-1/2}\|HZH\|_-,\qquad
  \|F\|_{\rm HS}=O_N(a^{-N}).
$$

It is enough to apply the small-ball reconstruction only to the averaged coefficients from the middle range. Outside the ball the inversion is exact on $Y$. The operator from coefficients to the low rows on bounded $r$ is bounded by direct integration, and the factor $(1+r)^{-1/2}$ controls the rest. One may take the real part with respect to the real phase-space structure at the end, since the true rows are real.

## The time derivative and the signal

Set $Z=2\mathcal A R$. The covariance identity now yields

$$
 P_b V=\dot Z-2\mathcal A Q+F,\qquad
 \|Z\|_{\rm HS}\le C_b/(a\sqrt{\log\Lambda}),\qquad
 \|\mathcal A Q\|_{\rm HS}\le C_b/\sqrt{\log\Lambda}.
$$

The potentially dangerous term is $ZG$ after integration by parts. Its crude bound using $\|G P_\Lambda\|\le C\Lambda$ would grow. For this term retain the extra half power of $1+r$ in the row estimate. On $|k|\le b$, $v^{1/2}\le C_b(1+r)^{1/2}$. Thus the very same construction gives $\|(\mathcal A Z')W^{1/2}\|_{\rm HS}\le C_b\|HZ'H\|_-$ for any kernel $Z'$, without a logarithmic gain on the outermost transfers. As the reconstructed rows vanish on columns above the cutoff,

$$
 \|ZG\|\le\|ZW^{1/2}\|\,\|W^{-1/2}GW^{-1/2}\|\,
          \|W^{1/2}P_\Lambda\|\le C_b\sqrt{\Lambda}/a .
$$

Finally
$$
 P_b(S(T)-U(T))=\int_0^T U(T-t)\,P_b V(t)\, S(t)\,dt .
$$

Insert the decomposition and integrate the $\dot Z$ term by parts. The endpoints and the derivative on $U$ cost $O_b(1/(a\sqrt{\log\Lambda}))$ since the rows have bounded frequency. The derivative on $S$ costs $O_b(\Lambda^{-1/4})$ by the preceding estimate. The remaining terms give the claimed rate. The argument permits arbitrary time dependence within the stated smooth cutoff model. It does not replace a time-ordered evolution by the exponential of its average.

Taking adjoints and using density plus the uniform bound on $S$ gives strong convergence on every fixed phase-space test. Pulled-back source Weyl unitaries and their adjoints therefore converge strongly to their free counterparts. Every weak operator cluster point of pulled-back probe contractions commutes with those source unitaries, so acts as the identity on the source tensor factor tensored with a probe operator. With a fixed independent probe input, compression to a fixed finite code thus approaches scalar matrices uniformly over probe contractions, by the subsequence argument in [RAPID](../d117/RAPID.md). Trace duality on the finitely many code matrix units excludes even a cutoff-dependent optimal readout with a reference.

**Left open.** The row bound alone gives no uniform rate over all fixed codes. The shell inversion uses the local polynomial structure and the full three-dimensional phase volume. It does not settle nonlocal quadratic kernels, changing the number of species or growing the support with the cutoff. This is a model-specific exclusion, with no direct observational prediction.
