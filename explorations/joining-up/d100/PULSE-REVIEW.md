# D100. Independent check of the transfer pulse

27 December 2026. AI proof check of [CAUSAL](CAUSAL.md). I received the claim including its proposed coefficient. I found no flaw for the two massive real fields, the specified smooth scaled profiles and the canonical free energy. No specialist has checked this review.

## Attempts to break the bounds

* **A sign or a missing interaction.** The Legendre transform gives the free Hamiltonian plus $\int A(p_2q_1-p_1q_2)\,d^dx$. The $A^2$ term cancels. The prescribed $+\pi/2$ rotation sends the first incident field into the second output, including its momentum. Backwards propagation from the receiving ball uses radii at most $(1+\delta)R$ during the pulse. This checks the construction directly in the convention of CAUSAL. [Fewster, §§2–4](https://arxiv.org/pdf/2508.21426) labels the map on probe observables in (7) by $-\pi/2$.
* **An error accumulated over the long pulse.** On the energy space the difference from the block diagonal rotation and free propagation contains $(w_k-w_l)/(2w_l)$ in every block. Its Schur norm with the multiplication kernel is $O(R^{-2})$ using $w_l\ge m$. The order-one rotation over time $\delta R$ therefore leaves only an $O(R^{-1})$ error in operator norm. This test alone cannot bound the vacuum energy, which sums over all modes.
* **A lost power of momentum in the pair estimate.** With the notation of CAUSAL, differentiating $(1-X-Z)S$ cancels $B$ against $[L,X]$ and $[D,X]-\dot X$ against $[L,Z]$. The least decaying product $XB$ is already in $R^{-4}K_3$. With one full output weight $w$, the squared radial tail of $K_3$ is bounded by a constant times $r^{d-5}$, integrable even for $d=3$. The remaining $X$ has an integrable unweighted square in all three dimensions, but its energy tail scales as $r^{d-4}$. The integration over one pulse length costs one power of $R$ in the source term. This gives the two stated powers of $R$ in the square-root energy bound. Both endpoint corrections vanish after switch-off.
* **A hidden continuity or input-state assumption.** The Hilbert–Schmidt continuity of the pair block and strong continuity of the diagonal block and its adjoint suffice. In [Bruneau and Dereziński, Theorem 3.2](https://arxiv.org/pdf/math-ph/0511069), $K=QP^{-1}$ varies continuously in Hilbert–Schmidt norm because the inverse diagonal blocks and their adjoints are uniformly bounded and strongly continuous. The vacuum formula then gives continuous vacuum vectors, and Weyl translates give strong continuity. For arbitrary normal inputs the normally ordered creation term uses the complex conjugate of the pair kernel, up to momentum reversal. Its weighted operator norm is unchanged. Even destructive interference with the input cannot remove the divergence. With an output cutoff, the norm of the creation part is at least the square root of the cutoff vacuum energy by the canonical commutator, while the norm of the annihilation part is at most $e^{C/R}\sqrt{E_{\rm in}}$. The reverse triangle inequality suffices.

## A second calculation using two-body phase space

I checked the logarithm by integrating at fixed total four-momentum. This avoids a large-momentum expansion in the direction of either outgoing particle. Fix the time and $R$ in $d=3$. Let $k,p$ be spatial momenta, $u=k+p$, $W=w_k+w_p$ and $a(u)$ the Fourier kernel of CAUSAL. In the canonical current above, the vacuum-to-pair matrix element is $i(w_p-w_k)a(u)/(2\sqrt{w_kw_p})$ for one particle of each species. Dividing by the energy gap gives, up to phase, the kernel

$$
C(k,p)=\frac{(w_k-w_p)a(u)}{2\sqrt{w_kw_p}\,W}.
$$

This is a kernel calculation, with no assumption that the instantaneous current creates a Fock vector. After reversal of the second momentum, the two off-diagonal species entries of $X_{+-}$ have precisely this modulus. The reduction to $X_{+-}$ is exact up to bounded energy errors. The cross term with $T$ uses $\|X_{+-} S_{--}\|_{\rm HS}\|wT\|_{\rm HS}$, and $S_{--}S_{--}^*-1$ is trace class by symplecticity. Hence no small-angle approximation enters this check.

Write $L_\Lambda=\sqrt{\Lambda^2+m^2}$. Summing the two species gives the weight

$$
w_k\,{\bf1}_{w_k\le L_\Lambda}+w_p\,{\bf1}_{w_p\le L_\Lambda}
$$

against $|C(k,p)|^2\,d^3k\,d^3p$. There is one distinguishable pair. The weight already counts both particles. Temporarily replace it by $W{\bf1}_{W\le2L_\Lambda}$.

For $P=(W,u)$, $K=(w_k,k)$, $Q=(w_p,p)$ and $s=W^2-|u|^2\ge4m^2$, put $v=\sqrt{1-4m^2/s}$. In signature $(+---)$ the identity needed is

$$
\int\frac{d^3k\,d^3p}{4w_kw_p}\,
\delta^{(4)}(P-K-Q)(K-Q)^\mu(K-Q)^\nu
=\frac{\pi}{6}v^3(P^\mu P^\nu-s g^{\mu\nu}).
$$

Indeed $d^3k/(2w_k)$ is the restriction of $d^4K\,\delta(K^2-m^2){\bf1}_{K^0>0}$. In the rest frame the scalar integral is $\int d^3k\,\delta(\sqrt{s}-2w_k)/(4w_k^2)=\pi v/2$. The difference has zero time component and squared spatial length $sv^2$. Angular averaging gives the displayed tensor. Its $00$ entry in the laboratory frame is $\pi v^3|u|^2/6$.

The energy with the replacement weight thus equals

$$
\frac{\pi}{6}\int d^3u\, |u|^2|a(u)|^2
\int_{\sqrt{|u|^2+4m^2}}^{2L_\Lambda}
\left(1-\frac{4m^2}{W^2-|u|^2}\right)^{3/2}\frac{dW}{W},
$$

with zero contribution for an empty interval. Put $b=\sqrt{|u|^2+4m^2}$. Replacing the parenthesis to power $3/2$ by one costs at most $\log 2$ on $[b,2b]$ and a bounded integral of $O(m^2/W^3)$ above $2b$. The remaining integral differs from $\log(\Lambda/m)$ by at most $O(1+\log(b/m))$ for $\Lambda\ge m$.

The output cutoff gives the same coefficient. The two weights can differ only for $|W-2L_\Lambda|\le |u|$ because $|w_k-w_p|\le |u|$. Their difference in absolute value is at most $W$. On this shell the integral of $dW/W$ above threshold is at most $\log 3$, since $W\ge\max(b,2L_\Lambda-|u|)$. All errors are integrable against $|u|^2|a(u)|^2$ by smooth compact support of $A$ in position space. Parseval now gives

$$
\frac{\pi}{6}\int |u|^2|a(u)|^2\,d^3u
=\frac{\|\nabla A(t,\cdot)\|_2^2}{48\pi^2}.
$$

The coefficient scales as $R^{-1}$ at fixed scaled time. It stays positive at every finite $R$ with $f(t/R)\ne0$. This rules out a cutoff-independent bound throughout this particular pulse in three dimensions. A different causal coupling, the cost of collecting the probe and the cost of its decoding still require separate arguments.
