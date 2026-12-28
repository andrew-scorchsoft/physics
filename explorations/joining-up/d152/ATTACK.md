# D152 numerical attack on shell recovery

A receiver designer could try a momentum grating at an unusually transparent frequency of the interaction legs. If it evades the source measurement used in G35, its response needs a separate bound.

**Kill test, specified before computation.** At fixed transfer look for a large low row relative to the weighted symmetric source. Optimise over both polynomial families of G35. Try an ordinary Gaussian, a smooth compact spatial profile with Fourier zeros, and a compact profile modulated to put a satellite peak well outside the nominal shell. Compare a shell of the transfer radius with a shell on the low side. A large ratio on just one shell would challenge that choice of inverse. A large ratio even using all useful shells would matter more. Neither outcome alone is a dynamical counterexample.

**NUMERICAL — OpenAI Codex, 28 December 2026.** A compact smooth grating caused a ten-order-of-magnitude problem for the transfer-sized shell. Moving one leg to a lower shell removed it in this example. No test produced a persistent gain that would threaten the moving-band order.

## What was optimised

Run `python attack.py` here with NumPy and SciPy. I used masses 1 and 2, $u=r e_z$, $l=k-u$, $b=\sqrt{\log\Lambda}$. At each transfer I maximised

$$
 \frac{s}{b\sqrt r}
 \frac{(\int_{|k|\le b}\|V(k,l)\|_F^2\,d^3k)^{1/2}}
 {(\int_{\mathcal S}\|Y_{\rm top}(k,l)\|^2\,d^3 k/(w+v))^{1/2}}.
$$

Here $V$ includes both leg multipliers. The two entries of $Y_{\rm top}$ use the sums $wK+vD$ and $wvA-L$ of G35, including the same multipliers and denominator $\sqrt{wv}$. The low norm keeps the four terms separate. I allowed all affine $K,D$, scalar $A$ and quadratic or lower $L$ independently at this transfer. This can give the attacker more freedom than actual controls. QR followed by a singular value calculation picks the worst coefficients. A single transfer samples the centre of a control grating. It says nothing about its finite bandwidth or its time evolution.

Both shells require $s/8<|k|<s$. The transfer shell takes $s=r$ and requires $s/8<|l|<s$ too. The lower shell takes $s=\Lambda^{7/8}$ and leaves the far leg alone. The prefactor tests the trial cost $b\sqrt r/s$ separately for each shell. For the transfer shell this is G35's $b/\sqrt r$. Compare the raw ratios by multiplying the displayed gains by their respective trial costs.

## Profiles and results

In scaled momentum $q=k/\Lambda$ the Gaussian is $\exp(-|q|^2/2)$. For the compact examples, convolve a normalised smooth unit bump proportional to $\exp[-1/(1-|x|^2)]$ inside the unit ball with three normalised uniform balls of radius two. Call the spatial result $g$. The zero test averages two copies shifted by $\pm(\pi/4)e_z$, giving a cosine factor in the Fourier transform. The grating multiplies $g$ by $1+\cos(24x_z)$ and renormalises. All these spatial kernels are nonnegative. The grating has sizeable Fourier lobes at $\pm24e_z$.

| Profile at $\Lambda=2^{16}$ | $r/\Lambda$ | Transfer shell | Lower shell |
|---|---:|---:|---:|
| Gaussian | 1 | 11.99 | 6.50 |
| Gaussian | 4 | 2.12 | 6.34 |
| Gaussian | 12 | $1.16\times10^{-12}$ | 4.38 |
| Gaussian | 24 | $1.64\times10^{-58}$ | 1.48 |
| Zero | 2 | 0.0000394 | 0.00129 |
| Zero | 6 | 0.00233 | 0.00336 |
| Grating | 24 | $1.28\times10^{10}$ | 7.00 |

For the last line the **unscaled** ratios are about $3.4\times10^7$ and $1.8$. The transfer shell omits both regions where one leg sees the central peak and its partner sees a satellite. The Gaussian instead strongly favours sharing the transfer between the legs. At a zero, replacing the far-leg multiplier by its value at $-u/\Lambda$ would erase a nonzero low norm.

I also narrowed all three grating lobes by convolving 1,024 copies of $g$ before modulation. This deliberately increases the fixed spatial support constant. At $r/\Lambda=24$ the lower-shell gain fell from 22,297 to 328, 38.0, 11.6 and 8.00 as $\log_2\Lambda$ ran through 16, 24, 32, 40 and 48. A single cutoff can be misleading even on this shell.

**Checks.** The main integration used radius and polar cosine with separate azimuthal harmonics. A second calculation used the full Cartesian polynomial basis, two distances and a five-point azimuth rule on the transfer overlap, and scrambled Sobol points on the low ball and the lower shell. It evaluated the compact profile by direct quadrature with a trigonometric ball transform, independently of the spline and spherical Bessel evaluation. Each table entry and the largest narrow-lobe gain agreed to within 0.2% relative error. An early Sobol estimate on the transfer overlap itself missed about 14% of the grating gain, prompting the two-distance check. These are numerical comparisons without certified error bars.

## Left open

A large fixed gain does not disprove an asymptotic bound whose constant depends on the profile. This test leaves arbitrary sequences of increasingly remote lobes within one fixed profile, the derivative on the full evolution and the energy budget during a pulse to the analytical argument. It supplies no detector counterexample or observation.
