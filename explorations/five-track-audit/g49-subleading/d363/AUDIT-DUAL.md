# D363 independent displacement check

This tests whether a static charge-resolved D4 response could discriminate a square-root correction to the D3 four-photon coefficient. A missing tensor factor, a contact-term ambiguity or a non-uniform radius limit would defeat a proposed extraction. I derived the following before opening the D363 notes, using [D358's dictionary](../d358/D0-DUAL.md) and its [normalisation check](../d358/BLIND-BUBBLE.md) for the input from SWY (3.16). The benchmark is inherited, not remeasured. OpenAI AI check only.

## Direct reduction

Keep the physical displacement $X^a$ of the D4 in a noncompact transverse direction fixed around the circle of circumference $L$. After reduction the canonical D3 scalar is $\sqrt{T_3}X^a$ with $T_3=LT_4$. Use the static, connected **fourth variation** of the periodic vacuum functional with respect to this embedding, including coincident variations of its couplings. Use the log before taking the Fourier coefficient in the RR holonomy, with projector $\int_0^1 dx\,e^{-2\pi i x}$. To identify this with a scattering kernel requires external pole normalisation, the appropriate treatment of reducible pieces and a matched infrared prescription. For quantum external fields use amputated connected data or the properly matched effective action. No equality with a bare four-point function of a force operator is implied.

For complex null four-momenta summing to zero let $s=-2p_1\cdot p_2$ and likewise $t,u$ for legs 13 and 14. In $F_i=p_i\wedge e_a$ all polarisations may be the same unit transverse vector. Write $d_{ij}=p_i\cdot p_j$. Then $\mathrm{tr}(F_iF_j)=-2d_{ij}$ and
$\mathrm{tr}(F_i F_j F_k F_l)=d_{ij}d_{kl}+d_{jk}d_{li}$.
The three inequivalent single traces sum to twice $D=d_{12}d_{34}+d_{13}d_{24}+d_{14}d_{23}$ and the three double traces to $4D$. Hence $K=t_8 F^4/16=D/2=(s^2+t^2+u^2)/8$. For flavours $aabb$ with $a\ne b$ the single traces instead sum to $d_{13}d_{24}+d_{14}d_{23}$ and the doubles to $4d_{12}d_{34}$, giving $K=-tu/4$. These are tests of the common four-particle superamplitude, assuming its applicability to the matched on-shell limit. Real nonzero Euclidean momenta do not lie on this shell.

With $P=s^2+t^2+u^2$, the identical-flavour fourth variation in the amplitude sign convention, suppressing the momentum delta function, has SWY benchmark

$$
e^{-LM} T_3^2 (4\pi^4\alpha'^4 g_B^2) P^2/8
= e^{-LM} P^2/(128\pi^2),\qquad LM=2\pi/g_B .
$$

This uses derivatives of the functional, with no additional $4!$. The sign for a Euclidean action is opposite to the log-weight contact in this convention. The leading cancellation of $g_B$ here depends on using physical displacements.

## Which threshold density?

Let $b=LM$ and $z=(E-M)/M$. If a stripped response divided by its leading constant takes the Laplace form $b^n\int_0^\infty e^{-bz}\,d\mu(z)$ after removing $e^{-b}$, then a leading constant and a relative $c\sqrt{g_B}$ correspond, for $n>0$, to

$$
\frac{d\mu}{dz}\sim \frac{z^{n-1}}{\Gamma(n)}
 + c\sqrt{2\pi}\,\frac{z^{n-1/2}}{\Gamma(n+1/2)} .
$$

For $n=0$ the constant maps to a unit atom and the correction to $c\sqrt{2}z^{-1/2}$. If a single circle length has been pulled out ($n=1$) the respective powers are zero and $1/2$. With two time integrals left explicit ($n=2$) they are one and $3/2$. These are different distributions. Differentiating a spectral measure with moving support can produce derivatives of delta functions. A large-$b$ asymptotic does not by itself prove a pointwise density. A fixed Hamiltonian, large-$L$ argument needs independent control when applied to $L\to0$, $M\to\infty$.

## Comparison with the five notes

**Verdict.** I found no factor or sign discrepancy in the specified projections. The density criterion is sufficient under its stated matching and limit assumptions. The finite trace and the crossed pole do not calculate the first subleading coefficient. This was an independent algebra and numerical review using the inputs cited in the notes. I did not independently retrieve the original papers or verify the string or quantum-mechanical spectrum.

### Linear source, Fourier projection and energy insertion

[TRANSFER](TRANSFER.md) uses a linear source for a dynamical interpolating field. This is more specific than the background variation above. Write $X_0=L^{-1}\int X(t)dt$. Then one time-integrated linear insertion gives $LT_4 X_0=\sqrt{T_3}\phi$. Each of four LSZ factors $p_i^2$ removes one canonical propagator. Thus the connected derivative per spatial volume is multiplied by $T_3^2$ relative to the canonical amplitude after amputation, precisely the factor in the benchmark. This comparison assumes the stated pole. A holonomy-dependent residue must be corrected **inside** the Fourier projection. A fixed-embedding functional would need its own equivalence to this LSZ procedure.

The first placement of the source in a cyclic trace fixes one time origin. Equivalently $D\,\mathrm{Str}\log(z-h+\sum j_i U_i)$ has six negative cyclic products. Integration by parts on the spectral contour supplies one $b$ outside the measure. Thus (5) uses $n=1$. A coefficient $a$ of $\sqrt z$ gives $a/(2\sqrt2)$ in units of $\sqrt{g_B}$. Differentiating the gamma integral in the exponent gives the stated $\psi(3/2)-\log b$. The signed spectrum contains virtual transitions and the neutral inverse. Dropping either would not test this coefficient.

As a simultaneous check of (2)–(3) and [PROBE](PROBE.md) (4), take one even block with $Q=0$ and two odd blocks with $Q=\pm1$. Each has four energies $|Q|+j\eta$, $j=0,1,2,3$. Use four independent directed sources on a cycle with product of link amplitudes $1+|Q|$. All proper subset traces vanish. These complex sources model Fourier insertions. Set $t=e^{-b}$, $D_0=\sqrt{1-4t^2}$, $w=2t/(1+D_0)$ and $b>\log 2$. The characteristic polynomial is the product of four diagonal factors less the marked cycle. Differentiating the roots and summing their Boltzmann weights gives $b(1-e^{-b\eta})^3/(6\eta^3)$ in the even block. Put $H$ equal to this divided by $\sum_{j=0}^3 e^{-bj\eta}$. At twist angle $\theta$ the full derivative is

$$
D\log Z=H\,\frac{1-4t\cos\theta}{1-2t\cos\theta},
\qquad [D\log Z]_1=-H w/D_0=-H(t+3t^3+\cdots).
$$

The first term needs both charged and neutral derivatives. The cubic correction tests the action gap. Direct matrix exponentials, a complex source contour and a separate twist sum reproduce the full result and $b(\partial_b+1)[D\log Z]_1=[4D\log Z-bD\langle h-Q\rangle]_1$. In particular the four explicit source terms survive in a noncommuting example.

The same sign occurs for the shape wave since $-iy\partial_x$ contributes $+2\pi y$ on the positive first harmonic. At a conserved external current the $y$ insertion leaves $-1/2$ per photon, cancelling the derivative of $y^2$. The helicity signs in the $x$ insertion sum to zero in the neutral component. The interval inversion follows by summing $R(\lambda^{j+1}Y)-R(\lambda^jY)$, giving the denominator $\lambda^{-1/2}-1$. No check of the matrix identity ensures that an actual soft scattering process has no additional finite remainder. A change of subtraction or of the pole residue along the interval matters.

### Crossed states and the charge sieve

In [BULK](BULK.md) the derivatives of $m^2=(2\pi)^2[(p-qx)^2/y+q^2y]/A$ combine to a complex phase times $-m^2$. The derivative of $(m+W)^2$ introduces $(m+W)/m$. Hence opposite polarisations give $\kappa_9^4(m+W)^2m^2$, with no factor of two from a second orientation. In [SPECTRUM](SPECTRUM.md) let $w$ be the integer and $W=|w|$ in that note's convention. The twelfth trace can also be sieved by summing over divisors $j\mid Wq$ directly. The term $j^3$ in $\sigma_3(W\gcd(p,q))$ is present precisely when $d=j/\gcd(j,W)$ divides $p$. The $p$ residue sum then gives $q/d$ if $q/d$ divides $k$ and zero otherwise. At $k=1$ exactly $d=q$ survives, equivalent to $j=qW/h$ with $h\mid W$ coprime to $q$. This recovers (3) and makes the positive contributions for $q>1$ explicit.

I summed the two chiral residues and their product separately over the original $p$ lattice and sampled the axion directly. I used the twelfth trace as an algebraic weight, with Gaussian damping in $(p/q-x)$ and extrapolation to zero damping. For $q=1,2,3,4$, two areas and several harmonics, this tests the common arithmetic factor, the extra $q$ in the single residue, $q^3$ in the product, and the two Bessel signs. The maximum relative discrepancy in this run was below $3\times10^{-8}$. This is a regulated numerical cross-check. It says nothing about summability over $w$ or analytic continuation through the pair threshold. The mixed mass coincides with a multiparticle threshold, so even the single-pole premise needs proof. A unitary probability, a graded moment and a crossed elastic residue cannot be exchanged.

### Why the ordering matters

[WINDOW](WINDOW.md) gives $b\delta\propto b g_A^{4/3}$. A level law $cn^p$ has crossover $n\propto g_A^{-4/(3p)}$ at fixed $b$, confirming both stated powers. This extrapolation uses quantum mechanics above its range. It provides no signed bound. A smooth example shows why the ordering in TRANSFER is indispensable. Consider the hypothetical completed density

$$
P_\delta(z)=1+\sqrt{z+\delta}-\sqrt\delta,\qquad
b\int_0^\infty e^{-bz}(P_\delta-1)\,dz
=\frac{\sqrt\pi}{2\sqrt b}\,\mathrm{erfcx}(\sqrt{b\delta}).
$$

Integration by parts proves the identity. At every fixed $\delta>0$ the correction starts at $1/(2b\sqrt\delta)$. Taking $\delta\to0$ first instead gives exactly $\sqrt\pi/(2\sqrt b)$. This example is positive and needs no signed cancellations. It is a counterexample to inferring absence of the half-order from regularity at every finite radius, without any claim that the physical density has this form.

Run `python -B check_review_dual.py` in this directory. The remaining task is to control the displacement matrix elements, the subtraction and the neutral inverse in the ordered limit, or compute the completed interval by another physical method. No human specialist has checked these comparisons.
