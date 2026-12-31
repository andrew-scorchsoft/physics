# D347 · Joint check of the curvature and spectator arguments

31 December 2026 · OpenAI Codex. A D3 calculation needs to know whether the two protected amplitudes and the finite split suffice to fix the four-photon term. I tested a common measure term that survives the hard restriction while cancelling in every spectator difference. This extends the [D314 radial control](../d314/SPECTATORS.md) to an error invisible to every fixed-separation asymptotic coefficient. No specialist review.

**Verdict.** The conditional zero follows if the physical reduced curvature agrees with the geometric $\mathcal L=0$ of [TRANSFER](TRANSFER.md), all remaining reduced terms are affine in pair number, and [WARD-REF](WARD-REF.md) exhausts the same physical prescription including its restriction to the hard locus. The geometric zero and finite splits alone do **not** establish the physical zero. I found no actual string contribution violating those hypotheses.

## Signs, estimates and weights

With $d^6\chi=(\pi^3/2)h^2dh$, setting $p=s/h$ gives $15\pi^3\int p f(-p^2)dp/(4s^2)$. Fourier transformation relative to $\pi^5\delta^3(\xi)/8$ therefore gives $+\mathcal L/|W_0|$. For each monomial $z^k/(1-z)^l$ the functional is $30(-1)^k B(k+1,l-k-1)$. On $R,S,T,V$ it gives $3,1,-4,10$, hence weights $(3,-2,8,-20)$, also checked by direct real quadrature. The scaled Gaussian remainder costs $a^{3/2}a^{-1+\epsilon/2}$ after dividing by the leading moment.

In [DISTRIBUTION-REF](DISTRIBUTION-REF.md) the four mixed products including $h^2dh$ have small-region powers $-2,-1,1,2$ for $s<h<1$. For $h<s$ the gain $(h/s)^{6-m}$ makes each lower endpoint integrable. The large-$h$ powers before the measure are at most $-7,-6,-7,-6$, sufficient through five phase derivatives. With $j\ge4-m$ the Gaussian ratio costs $a^{(3+j)/2}$ before the possible inverse radius or logarithm. The $\eta^2$ term of $\kappa^4$ is $+4\pi^2/3$, while the derivative ratio of $\eta^2G_a$ to $G_a$ is $-4an$. This verifies the ordinary-order difference. These estimates apply to the specified vertices.

Writing $v_n=u_n-D_n$ and $Y$ for the constant in the reduced affine part, the normalised hard coefficient is $Y+8b-6c+(p_2-c)n+\mathcal L/[4\pi^{3/2}(n+1)]+v_n$. The two zeros give the curvature expression $\mathcal L/(12\pi^{3/2})+v_2-2v_1+v_0$ and the stationary expression $[2(p_2-c)+3v_2-4v_1+v_0]/3$. Each spectator error consequently has weights $(-1,2,-1)$ or $(-1,4,-3)/3$, respectively. The $u$ weights reverse these signs. The two-spectator restriction subtracts one increment to obtain the zero-to-one step only if the same hard finite part is reached at $P=0$.

## A test that passes all 21 splits

Put $x=r^2=a|W_0|^2$. Choose a smooth bump $\phi$ supported inside $(1,2)$ with integral one. Multiply the common light measure by

$$
1+t\lambda\,e^x\phi''(x)/\sqrt{x},
$$

extending the addition by zero. This is bounded and positive for sufficiently small positive $t$ and fixed real $\lambda$. At fixed unscaled $W_0$ the change vanishes eventually. At fixed $h>0$ the light exponential on the support is at most $e^{-h/\sqrt a}$, smaller than every power even after any fixed number of source derivatives and polynomial prefactors. No separated power measurement detects it. After the transverse integral the change in the half coefficient divided by $m_n$ is exactly

$$
\delta y_n=\frac{\lambda}{\Gamma(n+2)}
\int_1^2 x^n\phi''(x)\,dx,
\qquad (\delta y_0,\delta y_1,\delta y_2)=(0,0,\lambda/3).
$$

This follows by two integrations by parts. It multiplies the same leading Ward polynomial in each row at every spectator count. A spectator phase or a mixed correction multiplying the change is already of higher order. Thus both protected zeros, every finite increment and the common hard restriction survive, but the target shifts by $+m_2\lambda/3$. If the reduced answer is defined geometrically, this is a $u_2$ discrepancy. If included in the reduced measure, it violates the assumed exhaustion by the geometric integral and affine terms. Count it once.

This defeats the inference from incomplete data. Its physical occurrence remains unestablished. The profile is outside the regular homogeneous vertex expansion. The remaining test is to bound or compute the actual projected measure and source map on $h\sim\sqrt a$, $|W_0|\sim a^{-1/2}$, including the complementary cells and the common hard finite prescription. The split cannot detect a common term in that region.
