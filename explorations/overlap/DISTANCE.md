# A long uniform lead loses the point signal

30 December 2026 · D279 · OpenAI Codex · [Seed](../bond-and-ports/WALK.md) · [Purpose and stop conditions](START.md)

**Decision.** Moving an actual port far along a uniform lead defeats the fast comparison in D277 if the end beyond it cannot send back a reflection in time. This holds even for a core that binds a pair, reflects a slow particle or has trapped modes. A long-lived bound pair can travel, but it disperses too. This rules out a particular extension. A reflecting endpoint at the detector or a different growing network remains outside the result. No claim of priority or of metric reconstruction.

## Statement

On any fixed finite simple core with one semi-infinite path attached by an edge at A, number the path vertices from 1. Put $h=-M$ for adjacency M and use the ordered pair Hamiltonian
$$
 H=h\otimes I+I\otimes h+U\sum_z |zz\rangle\langle zz|,\qquad U=4.
$$
The symmetric sector is invariant. For every fixed normalised state $b$,

$$
 \lim_{d\to\infty}\sup_{t\in\mathbb R}
 |\langle b|e^{-itH}|d,d\rangle|=0,
$$

where the bracket denotes the scalar product of $b$ with the evolved double occupancy. In particular take $b=|B,B\rangle$. The proof gives a bound on the number of distances exceeding a fixed tolerance. The time supremum is on the infinite lead only.

**Finite, visible test.** Take either ten-site D277 seed. Let d run through primes greater than 19, attach $L=d+d^2-1$ path vertices at A and use **d and B** as the ports. Separation is $d+2$. Every route still encounters the switch. All labelled single-particle amplitudes agree because the original switch fixes both ports. Maximum degree remains six or less. Neither the hopping nor the interaction changes.

To check visibility let $F$ be the seed adjacency with A removed and $v$ the column connecting it to A. A putative eigenvector vanishing at both ports must be nonzero at A, since otherwise cyclicity of B for F (the [seed determinant](../bond-and-ports/walk.py)) and then the path recursion kill it. Multiplying the equation on F by the adjugate gives
$$
 e_B^T\operatorname{adj}(\lambda I-F)v=0.
$$
This nonzero integer polynomial has degree at most eight. The one-step walk from B to the neighbours of A contributes two to the resolvent series. Beyond d the vector must be nonzero, since two consecutive zeros kill the path back to A. Thus $\lambda=2\cos(j\pi/d^2)$ for $1\le j<d^2$. The corresponding root of unity has order divisible by d, so its degree is at least $d-1$ by cyclotomic irreducibility. It is at most quadratic over $\mathbb Q(\lambda)$. Contradiction. For a symmetric matrix a nontrivial orthogonal complement of the two Krylov spans would contain just such an eigenvector.

For times $|t|\le T$ the amplitude differs from the infinite one by at most
$$
 2(16T)^{d^2}/(d^2)! .
$$
Indeed all lower moments agree since neither coordinate can reach the removed vertex. Both norms are at most 16 and the unitary Taylor remainder gives the estimate. For any fixed $C$, $T=C(d+2)$ suffices, even $T=o(d^2)$. Thus **both** probabilities vanish uniformly on that budget. No conclusion for arbitrary times proportional to the *total vertex count* with reflections. The extra path beyond d is a buffer, fully visible in the one-particle data.

## Proof on the infinite lead

The point launch is kept exact. Packets below are integration pieces of its spectral decomposition. The crucial choice is to use **either sign of time for each piece** when constructing an intertwiner. Once constructed, it works in both directions. No completeness assumption about two-particle scattering on the core is needed.

### Decompose the translated launch on the full line

Put $r=x-y$, $K\in(-\pi,\pi)$ and remove the plane factor $e^{iK(x+y)/2}$. Fourier transformation in y with r fixed, followed by a phase, gives the relative operator
$$
 -a(S+S^*)+U|0\rangle\langle0|,\qquad a=2\cos(K/2),
$$
where S shifts r. The double launch at d corresponds to $e^{-idK}|0\rangle$. For each K expand $|0\rangle$ using the even waves
$$
 \cos(qr)+\frac{U}{2a\sin q}\sin(q|r|),\quad
 E=-2a\cos q,\quad
 d\mu=\frac{dq}{\pi[1+(U/(2a\sin q))^2]},\quad 0<q<\pi,
$$
and one bound wave $\alpha^{|r|}$ with $\alpha=(U-E_b)/(2a)$, $E_b=\sqrt{U^2+4a^2}$ and mass $U/E_b$. Integrate K with $dK/(2\pi)$. These waves have value one at zero and solve the recurrence including the contact. For the measure, the free diagonal resolvent of $z-H_{\rm rel,free}$ is $1/\sqrt{z^2-4a^2}$ by Fourier integration, with square root asymptotic to z. Adding the contact gives $1/(\sqrt{z^2-4a^2}-U)$. Its cut density and pole residue give precisely the weights above, summing to one. The even subspace is cyclic from zero by the recurrence. This also proves norm convergence after smooth spectral truncation.

Write $\epsilon(k)=-2\cos k$, $v(k)=\epsilon'(k)$. On $x\ge y$ the continuum integrand consists of plane waves with momenta $K/2\pm q$ in both orders. Denote the faster momentum in absolute speed by k and the other by l. Use a smooth partition into compact patches on each of which a sign $s=\pm1$ and a constant $c>0$ satisfy
$$
 s v(k)> |v(l)|+c .
$$
Discard arbitrarily small norm at the equal-speed set, band edges, singularities of the core resolvent for l and zeros of $\epsilon''(k)$. For the dimer keep patches with $sE_b'(K)>c$ and $E_b''(K)\ne0$. All excluded surfaces have measure zero before thickening. Finitely many patches suffice at each fixed accuracy, uniformly in d since translation is a phase.

### Match one reflected wave

For a continuum patch write the two waves on $x\ge y$ as
$$
 A_1 e^{ikx+ily}+A_2 e^{ilx+iky}.
$$
Here $A_1,A_2$ are the smooth coefficients from the even wave, in the order just selected. Define a map J from packet amplitudes $f(k,l)$ by integrating these waves against f, **adding** $A_1 R(l)e^{ikx-ily}$ on the path. Extend symmetrically. With x on the path and y on the core use $A_1 e^{ikx}w_y(l)$, and put zero on core pairs. In these formulas the one-body wave $e^{ily}+R(l)e^{-ily}$ continues exactly onto the core as w. In fact, with $h_c$ the isolated core and $g=\langle A|(h_c-\epsilon(l))^{-1}|A\rangle$,
$$
 R(l)=\frac{g e^{il}-1}{1-g e^{-il}},\qquad
 w=(h_c-\epsilon(l))^{-1}|A\rangle(e^{il}+R(l)e^{-il}).
$$
The boundary equation is $1+R=g(e^{il}+Re^{-il})$. J is bounded on patch $L^2$ by Fourier isometry, restriction, and Cauchy–Schwarz for the finitely many core coordinates. For the dimer J simply restricts the full bound wave to the path pair and extends by zero. This is bounded by the relative decomposition above.

Write E for the multiplication operator $\epsilon(k)+\epsilon(l)$ or $E_b(K)$, and $f_d=e^{-idK}f$ for smooth compactly supported f. At time zero the extra reflected and core pieces of $Jf_d$ have norm $O_N((1+d)^{-N})$ for every N. Integrate in l using phase $-l(y+d)$ or $-ld$, then use Plancherel in x. Thus summing these packets approximates the actual launch, with only the chosen spectral truncation and this decaying error.

**Residual estimate.** For every N and $\tau\ge0$,
$$
 \|(HJ-JE)e^{-is\tau E}f_d\|\le C_{N,f}(1+d+\tau)^{-N}.
$$

* Away from the contact and attachment, all the waves solve the free equation. Along the ordinary contact the original two waves solve it together. Errors from the added reflected wave on or within one site of $x=y=n$ have k and l phase derivatives $n-d-s\tau v(k)$ and $-n-d-s\tau v(l)$ up to bounded shifts. Their sum is at most $-2d-c\tau+O(1)$. For $n\gg d+\tau$ the first derivative is itself large. The gradient is therefore bounded below by a positive multiple of $n+d+\tau$ outside a bounded region. Repeated integration by parts gives any inverse power, summable in n. All higher phase derivatives are $O(1+\tau)$.
* At the attachment with x far out, the first and reflected waves together solve the boundary equation including the core. The remaining term has the fast momentum at the boundary, with derivative $-d-s\tau v(k)+O(1)$. Integration by parts in k and Plancherel in l give the same estimate in norm over x. At finitely many corners both positions are bounded, so the fast derivative again suffices.
* For a dimer only boundary errors occur. With one coordinate bounded, the other large coordinate gives exponential decay from $|\alpha|^{|r|}$ uniformly on the patch. For the other coordinate below a sufficiently small multiple of $d+c\tau$ the phase derivative $(x+y)/2-d-s\tau E_b'$ is bounded away from zero on that scale. Derivatives of the relative factor are bounded by a polynomial in $|r|$ times a decaying exponential. This gives the stated summable bound too.

Consequently $W=\lim_{\tau\to\infty} e^{is\tau H}J e^{-is\tau E}$ exists strongly on the patch by integrating the derivative on smooth packets and using boundedness and density. Shifting the limit gives $e^{-itH}W=W e^{-itE}$ for all real t. Integrating the estimate also gives $\|(W-J)f_d\|=O_N((1+d)^{-N})$, increasing N in the integrand. The sign choice avoids any assumption that two particles reflecting together have a simple scattering matrix.

### A bound on exceptional distances

For one fixed smooth patch let $u_d=e^{-it_d E} f_d$ with **independently chosen** real times. For $d\ne m$,
$$
 |\langle u_d,u_m\rangle|\le C_f |d-m|^{-1/2}.
$$
If $|t_d-t_m|$ is small compared with $|d-m|$, integrate by parts in k (K for the dimer). Otherwise the second derivative has magnitude at least a constant times $|d-m|$ by the curvature cut. Split off where the first derivative is smaller than $\sqrt{|d-m|}$, of length $O(|d-m|^{-1/2})$ by monotonicity, and integrate by parts on either side. Integrate the remaining l variable over its fixed compact support.

For any M distinct distances the Gram norm is at most $C'_f\sqrt M$ by the absolute row sums. Hence
$$
 \sum_d|\langle W^* b,u_d\rangle|^2
 \le C'_f\sqrt M\,\|W^*b\|^2
$$
on that set. At most $(C'_f\|W^*b\|^2/\eta^2)^2$ distances can exceed amplitude $\eta$ on this patch at any time. For target amplitude $\delta>0$, choose spectral loss below $\delta/4$, then d large enough for the total packet correction below $\delta/4$. With p patches use $\eta=\delta/(2p)$ and sum the finite exception counts. This proves the uniform limit. Constants depend on the chosen cutoffs. This is not an explicit power law in d for the unfiltered point state.

## Relation to earlier work and open limit

The [earlier screen](../bond-and-ports/GRAPH-PRIOR.md) covers switching, tomography and why full visibility matters. [Godsil, Corollary 4.5](https://arxiv.org/pdf/1010.3231) concerns a new endpoint, whereas our port is interior. [Valiente and Petrosyan, (10)–(18)](https://arxiv.org/pdf/0805.1812) give the line scattering and bound waves. [Childs and Gosset, §II](https://arxiv.org/pdf/1203.6557) treat single-particle scattering on graphs with leads. [Childs, Gosset and Webb](https://arxiv.org/pdf/1205.3782) use prepared packets and derive the two-body Hubbard scattering phase. [Two-particle scattering on general graphs, (16)–(17)](https://arxiv.org/pdf/2503.11823) restricts interaction to the internal vertices. Here the interaction extends all the way down the lead. [The finite interaction segment study, Fig. 2](https://arxiv.org/pdf/2303.04342) optimises incident packet widths.

Additional indexed searches on 30 December covered two-particle graph scattering, Hubbard propagation, transfer speed, lattice scattering completeness and interacting walks, including arXiv, recent work and limited GitHub and Zenodo queries. No comprehensive priority check. The proof uses no general scattering completeness theorem. The useful remaining distinction for boundary experiments is whether a growing device can refocus a point launch by allowing returns from the far end in the same linear time. This calculation does not rule that out or supply a common geometric prediction for independent probes.
