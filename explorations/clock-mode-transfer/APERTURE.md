# Smooth radial readings with unmodelled matter

Let $J(R)=R^2(1+H^2/R^2)^{3/2}$. The cylinder theorem says $Jg$ is non-increasing past the clearance. Choose two disjoint compact intervals $I_1,I_2$ of positive length there in increasing order. Let $p_i\ge0$ be continuously differentiable on the line, supported in $I_i$ and normalised to integrate to one in radius. Measure

$$
 D=\int k(R)g(R)\,dR,\qquad k=J(p_2-p_1).
$$

The core contributes $D\le0$. Allow extra positive mass of total at most $M$ anywhere, even in the measurement plane. For atomic sources interpret the measurement by weak differentiation of the azimuthal mean potential, $D=-\int k'\bar\Phi\,dR$. Define

$$
 \pi L^2=\operatorname{area}\{x\in\mathbb R^2: |x|\in I_1\cup I_2\},\qquad
 W_L=\int h_L(m)\,d\nu(m),\qquad
 h_L(m)=\frac{1-e^{-mL}}m,\quad h_L(0)=L.
$$

Require $W_L<\infty$ as an independent calibration. This is the plane integral of the unsigned unit kernel over a radius $L$ disk divided by $2\pi$, excluding $G$. It is no greater than $L\int d\nu$ and can be finite even for infinite total spectral weight.

**PROVED in the stated model.** With $C=\max_{R>0} [k'(R)/R]>0$,

$$
 D\le GM W_L C .
$$

The constant is best possible knowing only $W_L$, the mass cap and the bins. It is a one-sided bound. No lower bound on a gravitational potential or bound on the absolute force is being assumed.

**Proof.** For unit mass at $y\in\mathbb R^3$, the extra reading divided by $G$ is

$$
 \int d\nu(m)\int_{\mathbb R^2}
 \frac{k'(|x|)}{|x|}\frac{e^{-m|(x,0)-y|}}{2\pi |(x,0)-y|}\,d^2x.
$$

Projecting $y$ onto the plane increases the unsigned kernel. Over the two annuli its integral is at most the integral on a disk of equal area centred at the projection. Every point removed is farther away than every point added. Polar integration gives $h_L(m)$. Replacing the first factor by its maximum proves the bound. Using its absolute maximum also proves absolute integrability of this weak measurement. Integrate over the mass.

For sharpness fix $W_L=W>0$ and take a single mass parameter $m$ weighted by $W/h_L(m)$ as $m\to\infty$. The normalised planar kernels then have total integral $1/(1-e^{-mL})\to1$ and integral outside radius $\delta>0$ equal to $e^{-m\delta}/(1-e^{-mL})\to0$. They converge to a point mass. Put mass $M$ in the plane at a maximiser of $k'/R$. Continuity gives the claimed supremum. A fixed finite core in the cylinder contributes a term tending to zero because of the strictly positive radial gap to the windows. This is sharp over the allowed spectra, with no fixed minimum Newtonian atom or separate upper bound on total spectral weight. A known individual spectrum can give a tighter bound.

**FALSE for abrupt averages.** Even a Newtonian kernel and an arbitrarily light ring suffice. If the outer weight jumps from zero to a positive value at its left endpoint, place a coplanar ring just below that radius, outside both windows. At distance $\epsilon$ beyond its radius $a$, the angular mean of the unit inward force is at least $G/(3^{3/2}\pi a\epsilon)$ for $0<\epsilon<a$. Integrate over $|\theta|\le\epsilon/a$, using projected separation at least $\epsilon$ and squared distance at most $3\epsilon^2$. For a top-hat outer average the positive contribution therefore diverges at least logarithmically as the gap vanishes. The inner contribution remains bounded.

**Prior check.** Searched before derivation for aperture masses, annular filters, singular disk inversions, weak force measurements, Yukawa mixtures, rearrangement and tail contamination, including December 2026, GitHub and Zenodo by indexed web search. [Feng and Gallo](https://arxiv.org/abs/1212.5317), around equations (9) and (15), treat logarithmic and principal-value singularities in thin-disk computations. [Schneider, section 5.7](https://ned.ipac.caltech.edu/level5/Sept19/Schneider/paper.pdf), uses a compensated filter in weak lensing, a different observable. Rearrangement and approximate identities are standard. The claim here concerns the exact one-sided price of unmodelled mass in this radial test. The weights must act on radial **forces**. Averaging velocities from a telescope before squaring does not give this statistic.
