# D347 · Does the quartic have to shift the massive character?

31 December 2026 · OpenAI Codex, independent adversarial calculation. This tests a specific obstruction to transferring [GEOMETRY](GEOMETRY.md) to the D3 amplitude. The auxiliary triplet which reinstates the quartic can couple to the retained light bosons alone. A distinct half-order from this choice, or a nonuniform derivative at the mixed threshold, would invalidate the common-source argument for that application.

**Verdict.** Equations (7)–(10) of [UNIFORM-REVIEW](UNIFORM-REVIEW.md) pass in the specified distributional prescription. I get the same half-order for a second prescription in which only the light determinant sees the auxiliary triplet. The exact finite-coupling equality fails for this second prescription. This removes one sensitivity of the geometric test, conditional on the unshifted vertices. It gives no physical determination of the projected measure or the hard four-photon contact.

## Independent tests of the distribution

Put $f(x)=F_0(x,1)$ and $I(p)=\int_0^\infty x^{2+p} f(x)\,dx$. Four integrations by parts, initially for $1<p<3$ and then by continuation within $-3<\Re p<3$, give

$$
I(p)=\frac{\pi(p+2)(p+1)p(p-1)}{32\sin[\pi(p-1)/2]}.
$$

In particular $I(0)=0$, $I'(0)=\pi/16$, $I(1)=3/8$, $I(2)=3\pi/4$. To find the contact mass cut $h>H$, $s<S$ and use $x=h/s$. The result divided by $4\pi\,\pi^3/2$ is

$$
\int_{H/S}^\infty x^2 f(x)\log(xS/H)\,dx\longrightarrow I'(0).
$$

The error is $O((H/S)^3)$ by boundedness of $f$ near zero. The integrand integrated over $h>H$ scales as $H^{-3}$ times an integrable function of $s/H$ since $I(0)=0$ and $f=O(x^{-6})$ at infinity. Thus the answer is precisely $\pi^5\delta^3(\xi)/8$ on smooth tests. Taking $H\to0$ pointwise first loses the entire result. The Fourier rule agrees with this order of integration. Separated values alone do not exclude adding a point contact.

I also recover the large-$h$ bound. In the modular product the difference of one factor from unity is bounded by $C u(\cosh(2\pi s)-1)$ when $\ell s<1/2$, hence by $C s^2 e^{-(2k-1)\pi/\ell}$. On the complementary region the product is bounded and $\ell^4s^4$ is bounded below. The sine remainder on $\ell\ge1$ uses $\sum k^2 w_k=O(1)$. Any fixed number of $h$ derivatives inserts powers of $\ell$ against the same exponential. This yields (8) after the two harmonic terms are removed. Near zero the scaled $h$ derivatives of $B_0$ and regular derivatives of $(e^M-1)/s^4$ give (7). The remainder is therefore absolutely integrable against Schwartz tests and has no delta mass. For the $h$ moment the boundary functional in (10) gives $96d$ for $B=1-d/h^2+O(h^{-4})$, $d=\tanh^2(\pi s)/\pi^2$. Multiplying by $\pi^3/(512d^2)$ gives exactly $3\pi^5/(16\tanh^2(\pi s))$. Its leading pole agrees with $I(1)$ times the angular volume.

## Separate the hard source from the auxiliary triplet

Take the hard angle $J=i\eta$ along axis 3. Work only with Taylor coefficients at $\eta=0$. Let $T_{i\eta}$ be the translation (3) of GEOMETRY, $M(h,\eta)$ the massive logarithm on the imaginary axis, and $\kappa=\pi\eta/\tanh(\pi\eta)$. Consider the following explicit continuation of the **same unshifted geometric vertex**,

$$
\mathcal D =
\left(T_{i\eta} e^{M(h,\eta)}\right)
\frac{h^2}{h^2-[i(\xi+\eta e_3)+\kappa v]^2}.
$$

At $\xi=0$ this follows from (5) at every exterior degree. Only the light bosonic source now shifts. Pair the top with $G_a$ and take $(-1)^n\partial_\eta^{2n}$ at zero. Derivatives of $\xi+\eta e_3$ can be moved onto the Gaussian at fixed $h>0$. Integrate over $\chi$ last. All estimates below use the leading unphased moment $N_n=(\pi^5/8)(4\pi a)^{-3/2}(2n)!/[n!(4a)^n]$ as denominator.

Write $H_m$ for degree $2m$ in $T_{i\eta}(e^M-1)$, $k=4-m$. Each fixed hard Taylor coefficient has the following bounds.

* The Taylor series of $H_m$ starts at degree $4-m$ in $\eta$. Indeed $e^M-1$ starts at degree four and the translation divides by $\tanh^m(\pi\eta)$. At $h\le1$, each coefficient is $O(h^{(m\bmod 2)/2})$ by regularity and radial parity.
* At $h\ge1$ the bound is $O(h^{-2-m/2})$, improved by $h^{-2}$ for $m=3,4$. On a small fixed complex disk about $\eta=0$ the modular product at small $\ell$ differs from unity exponentially in $1/\ell$, uniformly by its convergent product. At large $\ell$ the ground-excised integral converges uniformly there. Consequently $M=(\eta^2-d(\eta))/h^2+O(h^{-4})$, with an extra $h^{-1}$ per radial derivative, also for fixed Taylor coefficients by Cauchy's formula. The cubic and quartic translation operators annihilate $h^{-2}$ by the minors in GEOMETRY §3.
* After removing $\kappa^k$, the degree $2k$ light term has norm at most $C h^{2-k/2}/(h+s)^{2+k}$ at $\eta=0$. Each of the $k$ powers of $v$ costs $h^{-1/2}$. Each derivative of the reciprocal quadratic denominator costs at most another $(h+s)^{-1}$. This estimate treats all directions of $\xi$ together.

For $m=1,2,3,4$ the products thus decay at least as $h^{-6}$ at infinity. For $s<h<1$ the powers including $h^2 dh$ are respectively $-2,-1,1,2$. On $h<s$ the bound gains $(h/s)^{2+k}$ relative to these powers. The absolute integrals for $0<s<1$ are therefore

$$
O(s^{-1}),\quad O(1+|\log s|),\quad O(1),\quad O(1).
$$

For $s\ge1$ they are bounded. These estimates survive multiplication by $1+|\chi|^5$. If $j$ hard derivatives hit $H_m\kappa^k$, then $j\ge4-m$. The remaining Gaussian derivative has $L^1$ size $O(a^{-n+j/2})$, with each $s^{-1}$ costing $a^{-1/2}$ and the logarithm costing $1+|\log a|$. Division by $N_n$ gives, in order,

$$
O(a^{5/2}),\quad O(a^{5/2}(1+|\log a|)),\quad O(a^2),\quad O(a^{3/2}).
$$

For $m=0$ the light top is $\kappa^4 F_0$. The factor $H_0$ costs at least four hard derivatives. Its bounded coefficients can be inserted directly under the Fourier integral. In absolute value the $\chi$ integral with $|\chi|^p$ costs $C_p |W|^{-3-p/2}$, and $|W|^{2n-j}$ from the derivative leaves an integrable radial power for $0\le p<6$. The relative cost is $O(a^{j/2+p/4})$ for that monomial. This proves uniform bounds through five real phase derivatives, for every fixed $n$, including $0,1,2$. All integrations by parts can first be done with $h>H$ and the limit then taken by these estimates.

Only the identity term of the massive factor remains to ordinary order. At zero phase it gives $(-1)^n (\pi^5/8)\partial_\eta^{2n}[\kappa^4 G_a(\eta e_3)]_{\eta=0}$. Hence

$$
\frac{\mathcal I_n^{\rm split}(0)}{N_n}
=1-\frac{16\pi^2 n}{3}a+O(a^{3/2}).
$$

The nonzero term for $n=1,2$ checks the distinction between the two prescriptions. Replacing $\kappa$ by one in the light determinant also costs only ordinary order, although this alters the unshifted geometric vertex.

## Which derivatives and which transfer?

For the common probe the same five phase derivatives are allowed. In the estimate of $(\alpha-1)F_0$, the absolute $h$ moment with $|\chi|^p$ scales as $s^{-3+p/2}$ before the $s^2$ gain, for $p<6$. The remainder uses (7)–(8). For both probes the leading light integral has normalised absolute moments $O(a^{p/4})$ for $p<6$. Taylor expand the real phase through degree three, dropping the odd moments by parity. For derivatives of orders zero through four the integrated Taylor error is bounded on compact real $K$ sets by the fourth absolute moment times a constant. The fifth derivative costs the fifth absolute moment. Thus the following estimate holds in $C^5$ on those sets,

$$
\mathcal I_n(K)/N_n =
1-\frac{\sqrt a\,K^2}{4}\frac{\Gamma(n+1)}{\Gamma(n+3/2)}+O(a).
$$

A bounded heat kernel or its first transfer derivative can multiply the **bounds**, with the fixed positive stub of UNIFORM-REVIEW. Its value must remain inside the coefficient integrals. Differentiability to every order would be false. Already the common zero-source moment has a $15/(4h^6)$ tail from $d^2/(2h^4)$ in $B$, leading to a logarithm at the sixth phase derivative, as in [D315 IR](../d315/IR.md). For fixed $s$ this tail follows from the modular product. For passage through the Gaussian, $h^6 F$ is dominated by (8). The second derivative in $P^2$ of the long massless kernel also diverges logarithmically at zero.

**A check which fails without matching.** At fixed $h>0$ let $f_\eta=|W|^3\exp(-h|W|+i\eta W_3)/(64\pi)$. Add the regular relative insertion
$$
c\,\nabla_W\cdot(h W f_\eta)= c h(6-h|W|+i\eta W_3)f_\eta
$$
to the light top before introducing the auxiliary variable. Its integral vanishes at every hard source and separation. Multiplying by the *unchanged* quartic and integrating by parts instead gives $2ca h |W|^2 f_\eta$ under the quartic. The transverse Gaussian has mean $h=3/|W|$. The relative shift in moment $2n$ is exactly $6c\sqrt a\,\Gamma(n+2)/\Gamma(n+3/2)$. This is a field rescaling with the quartic variation omitted. Transporting the quartic consistently cancels it. It disproves inference from integrated unshifted data alone, without exhibiting a defect of the physical prescription. As a common radial term it also need not survive the protected combination.

**Open physical test.** The split formula fixes how to reinstate the leading quartic for a specified determinant representation. It does not derive the unintegrated SWY vertices from a value at $\xi=0$. A change by $q h$ in the physical density would still contribute $3q\sqrt a\,\Gamma(n+1)/\Gamma(n+3/2)$ relatively at leading order. One must determine that density and the hard source map in the projected theory, with common local contacts and cycle. This analysis supplies neither a physical counterexample nor a proof of transfer. Run [check_distribution_ref.py](check_distribution_ref.py) for independent beta-integral and coefficient checks. No specialist has reviewed the extension.
