# D301 · From a lattice to a finite pair of combs

OpenAI Codex, 30 December 2026. **PROVED error bound, NUMERICAL application.** A common Gaussian filter can preserve the matched switch even when the mass starts on atomic sites. The comparison controls both self terms and the mutual term. See [the material search](MATERIAL-PRIOR.md) for the assumptions behind experimental constraints.

## A conditional answer for gold

Use exactly the dimensionless boxes of [P78](FREEZE.md) with a pitch of 24,500 conventional cubic cells. As inputs take [Straumanis, abstract](https://scholarsmine.mst.edu/matsci_eng_facwork/2952/), $a=0.407894$ nm and $\rho=19277.9$ kg/m³ at 25 °C. Thus $p=9.993403$ µm. These are reference values, not measurements of a prepared low-temperature comb. Each box contains whole cells. Use the same axes and motif on both sides. The four equal sites in each FCC cell have coordinates $\pm a/4$ about the centre, taking the four triples with positive product. This is a translated FCC basis. Each site carries one quarter of the cell mass.

Use the minimal two-branch model in [the budget](BUDGET.md), with narrow resolved positions, identical rigid steps $d=1$ pm along a common direction, and one Gaussian of standard deviation $\sigma$ per coordinate **on each density** for both the coherent interaction and noise. Take
$$
 0.5\ {\rm nm}\le\sigma,\qquad \sigma^2+r^2\le(1\ {\rm nm})^2 .
$$
Here $r$ is an optional independent Gaussian positional spread per site per coordinate. We consider either the mean density, or the **mean of the energy matrices** for independent static offsets carried along with each site in both branches. These represent different averaging rules. The second is not a derivation of thermal dynamics or of an averaged entanglement measure.

For either matrix, assuming the [P78 entries](P78.md) to $10^{-6}$, there is a matched absolute mixed finite difference at an angle between **80° and 82°** from x towards y. Along x the margin $\sqrt2|b|-\sqrt{uv}$ exceeds 0.066. At that matched angle it is below −0.28. Here $u,v$ are the two self entries and $b$ the cross entry, in the continuum normalisation. This concerns the generator with the specified coefficients. There is no claim for an individual disordered realisation.

An [independent calculation](LATTICE.md) sharpens the interval to **80.58°–81.12°** for the fixed lattice with common Gaussian smoothing. It partitions reciprocal space into cubes. The [separate review](MATERIAL-CHECK.md) checks the variance argument below.

## Comparing spectral power without resolving every site

Let $\chi_i$ be the indicator of body $i$ divided by $\sqrt V$, with $V$ its volume. Use Fourier measure $dk/(2\pi)^3$ in three dimensions and plane waves $e^{-ik\cdot x}$. Keep this normalisation after smearing. For a common displacement direction $e$ the exact divided energy entries use the multiplier $P_e=(k\cdot e)^2/|k|^2$ on densities averaged over their centred step segments. This follows by taking the difference of the two translation factors and dividing by $d$. In particular $0\le P_e\le1$.

Write $H$ for the characteristic function of a uniform point in a centred cell, $M$ for that of a uniform choice of one of its four sites, and $s^2=\sigma^2+r^2$. Each mean density after step averaging has transform $\widehat\chi_i$ times the **same** factor
$$
 Z(k)=\frac{M(k)}{H(k)}e^{-s^2|k|^2/2}\operatorname{sinc}(dk\cdot e/2),\qquad \operatorname{sinc} y=\sin(y)/y .
$$
Both sides are the cell-centre sum times the respective cell transform. Zeros of $H$ are null sets and we never bound $1/H$ separately. Set $Q=|Z|^2$. Two estimates control the possible alias peaks.

1. **Loss.** Since $|H|\le1$, $Q\ge|\phi|^2$ with $\phi=HZ$, a characteristic function. Thus the integral of $(1-Q)_+|\widehat\chi_i|^2$ is at most
$$
 1-\|\chi_i*\mu\|_2^2
 =\mathbb E\,[1-|\Omega_i\cap(\Omega_i+Y-Y')|/V]
 \le L=\sum_{\alpha=x,y,z}\frac{A_\alpha}{V}
       \left(\frac a4+\frac{2s}{\sqrt\pi}+\frac d3\right).
$$
Here $\Omega_i$ is the body, $Y,Y'$ are independent draws from the law $\mu$ of a site within a cell plus a Gaussian and a uniform step offset. The mean absolute differences along each coordinate are bounded by the three corresponding terms. $A_\alpha$ sums box areas facing one way along that axis. Translate one coordinate at a time and sum each box's lost volume to get the inequality.
2. **Excess.** Before dividing by $\sqrt V$, the mean density in bulk-density units is bounded above by that of the entire smoothed periodic crystal, also after step averaging. Its constant Fourier coefficient is one. All other coefficients have magnitude at most $\exp(-2\pi^2s^2|n|^2/a^2)$ at reciprocal index $n\in\mathbb Z^3$. This follows by integrating a periodised Gaussian over one cell and using $|M|\le1$. With $w=\exp(-2\pi^2s^2/a^2)$ the total absolute remainder is at most $\eta=((1+w)/(1-w))^3-1$, using $n_\alpha^2\ge|n_\alpha|$. The finite density is nonnegative with integral $V$. Its normalised squared norm is therefore at most $1+\eta$. Consequently the integral of $(Q-1)_+|\widehat\chi_i|^2$ is at most $L+\eta$.

By Cauchy–Schwarz with weight $|Q-1|$, **every** entry changes by at most $2L+\eta$ from the infinitesimal continuum calculation. The bound holds uniformly in direction. A common crystal motif matters for the off-diagonal estimate. A common phase cancels. Two unrelated cell transforms cannot be compared this way.

## Averaging after forming the matrix

For independently displaced sites the cross entry is unchanged from the mean-density calculation. The self entries each acquire the same nonnegative variance contribution. With $4V/a^3$ sites and normalised site weight $a^3/(4\sqrt V)$, only equal-site pairs supply it. The addition is
$$
 \frac{a^3}{4}\int P_e\operatorname{sinc}^2(dk\cdot e/2)
 e^{-\sigma^2|k|^2}(1-e^{-r^2|k|^2})\frac{dk}{(2\pi)^3}
 \le \frac{a^3}{96\pi^{3/2}\sigma^3}.
$$
Drop the sinc and the last parenthesis and average $P_e$ over directions to get $1/3$. Correlated phonons need a different covariance. Both models have equal self entries because the continuum bodies are central inversions, $Q$ is even and the variance addition is common.

## Numbers and limitations

Run [material.py](material.py) with Python 3. The three area ratios times $p$ sum to less than 3.388. Thus $2L+\eta<0.000835$, and the variance term is below 0.001016. Allow 0.00084 on the cross and 0.00186 on either self entry including the P78 numerical tolerance.

The continuum sums $b(0)+b(\theta)$ are about +0.002611 and −0.003190 at 80° and 82°. Neither sign can change. Continuity follows by dominated convergence on the step-averaged Gaussian expressions, so at least one match persists. For the rotated self entry the continuum minimum on that interval exceeds 0.6616. These estimates imply the stated margins. As an illustration, for equal independent white forces and zero parasitic coupling a sufficient one-sided amplitude ceiling along x is $5.3\times10^{-24}$ N/$\sqrt{\rm Hz}$ per body, from $\sqrt{2\hbar(4\pi G\rho^2 V)\,0.066}$. The severity of the [force budget](BUDGET.md) essentially survives.

This is an error estimate using previously published parameters and the already tested P78 matrix. The chosen interval is a sensitivity study. A lower bound on smearing cannot supply its upper endpoint. No new observations were tested. The compact disjoint-ball premise of [the grain theorem](GRAINS.md) fails for Gaussian tails. We have not specified a separate electron cloud, correlated motion, fabrication defects, screening, or any apparatus known to realise these coefficients.

**What remains open.** Can measured static and dynamic structure factors bound the covariance term and the joint force spectrum in a fabricated pair? A measurement of absolute stiffness alone would leave the self terms unresolved.
