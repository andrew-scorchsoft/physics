# Linear acoustic-ruler stress test for the compressed DESI distances

A modified gravitational perturbation history could change the phase of the matter oscillations even when the background drag horizon is fixed. We measured this effect in the released model implementation using two independent summaries of its oscillatory scale. These are theory-template comparisons. None fits the DESI galaxy or Lyman-alpha catalogues.

## Numerical result

At the six-parameter reference CMB profile point the main isotropic Fourier estimator finds a fractional shift $\alpha_k-1=-0.0113\%$. At the weak-branch CMB profile point it finds $-0.0100\%$. At each point **both** perturbation theories use identical cosmology, Hubble parameter, drag history and primordial spectrum. Thus the comparison measures a shape change separate from actual differences between the fitted cosmologies' distances or drag horizons. The three redshifts are 0.295, 0.934 and 2.33. The template convention is $P_\mathrm{ref}(k/\alpha_k)$: negative shifts correspond to a feature at slightly smaller $k$.

| Test | Range of apparent scale shifts |
| --- | ---: |
| Matter, 72 Fourier-template variants | −0.01319% to −0.00078% |
| Same test with finer CLASS integration and sampling | −0.01326% to −0.00104% |
| Baryon-density transfer, 72 Fourier variants | −0.01417% to −0.00153% |
| Correlation-space peak, constant amplitude, 54 variants | −0.01564% to −0.00745% |
| Correlation peak with amplitude tilt, 12 injection-qualified variants of 54 | −0.05456% to −0.00742% |

For the main Fourier fit the rms residual in log power is 0.000102–0.000108, approximately 0.4% of the rms oscillatory contrast, even though the raw weak-branch power at the same cosmology is roughly 5–8% lower across most of the fitting interval. The result concerns the oscillatory scale after allowing the smooth amplitude to vary.

The smallest quoted DESI DR2 fractional diagonal distance error in the 13-point combined galaxy/forest vector is 0.74983%. At the measured mean vector $d$, a uniform rescaling has fractional standard deviation $(d^TC^{-1}d)^{-1/2}=0.27698\%$. The largest shift in the constant-amplitude peak cross-check is about 0.056 of this common-scale uncertainty. The largest in the injection-qualified tilt stress is about 0.20. These comparisons are dimensionless size comparisons, without refitting the DESI likelihood. Full anisotropic redshift-space fitting, scale-dependent tracer bias, nonlinear evolution, reconstruction, survey window, forest physics and production covariance can change the template response. The measured range is not a survey systematic-error bound.

The figure shows the two matter spectra's residual oscillations at the weak-profile cosmology and $z=0.934$ on the left. The right shows ranges over the stated specifications. The asterisk denotes the tilt fits passing both injection checks. Markers give medians of the diagnostics, without a likelihood interpretation.

## Fourier fit

The modified and standard perturbation branches come from the same patched CLASS v3.3.4 build. The linear matter power sources combine baryon density and the gravitating pressureless component; the separate native baryon transfer check uses $P_b\propto k^{n_s-4}d_b^2$. Each pair uses the same $h$, so its native $k$ in $h\,\mathrm{Mpc}^{-1}$ is physically identical. Sampling was 280 points per decade and the perturbation integration tolerance $2\times10^{-6}$. Refining to 480 and $5\times10^{-7}$ changes the main shift by at most 0.000207 percentage points.

The main fit uses $0.04<k<0.28\,h\,\mathrm{Mpc}^{-1}$. For each trial $\alpha_k$, fit $\log P_w(k)-\log P_r(k/\alpha_k)$ with a degree-four Chebyshev polynomial in rescaled $k$ and a reference oscillatory amplitude correction linear in $k$. Construct the guide for that amplitude nuisance by subtracting a smooth turnover and a cubic spline of residual log power with 0.075 $h\,\mathrm{Mpc}^{-1}$ knot spacing. The dilated reference spectrum itself contains the full oscillations and broadband. The main squared-residual weight is proportional to $k^2\exp[-(4k)^2]$. The alternatives use several $k$ ranges, degrees 3–5, amplitude degrees 0–2, knot spacings 0.060–0.100 and uniform weights. These weights approximate neither the exact DESI covariance nor its window. A zero-shift control and artificial ±0.5% full-reference dilations, including smooth amplitude offsets, recover $\alpha$ to $6.6\times10^{-9}$. Injecting only the reference oscillations into the real weak spectrum, which leaves the mismatch and its broadband in place, recovers the added shift to within 0.0125 percentage points (2.5% of the injected change).

## Independent configuration-space check

Numerically transform the full linear $P(k)$ into $r^2\xi(r)$, using Gaussian damping lengths 3, 5 and 8 $h^{-1}$ Mpc and a common smooth high-$k$ cutoff. Fit the shifted reference peak, a free amplitude and degree-two or three additive broadband terms over 75–130, 80–122 or 82–120 $h^{-1}$ Mpc. With reference injections of ±0.5%, removing the null bias and dividing by local injection response accounts for the fixed taper's effect. Constant-amplitude responses range from 0.871 to 0.998.

An additional multiplicative tilt in the peak amplitude can absorb a dilation, especially in short windows. We report all 54 resulting stress fits. Only 12 recover both ±0.5% mock shifts within 0.05 percentage points of the input. For the other 42, the injection response falls as low as 0.128 and apparent shifts after dividing by that response range from −1.225% to +0.336%. This failure is material: arbitrarily flexible broadband or shape assumptions can make a ruler estimate unstable. The 10% injection check is an analyst-chosen diagnostic; it does not represent an official DESI criterion or a statistical coverage argument.

## Reproduce

The numerical diagnostics use Python 3 with NumPy and SciPy. First generate the three intermediate spectra with the patched CLASS executable in the [solver directory](../boltzmann/README.md). The repository includes the input configurations and fitted output tables.

```sh
python generate.py --binary /path/to/class-ward
python generate.py --binary /path/to/class-ward --sampling 480 --tolerance 5e-7 --output matter-refined.npz
python generate.py --binary /path/to/class-ward --baryons --output baryons.npz
python fit_ruler.py
python fit_ruler.py --spectra matter-refined.npz --output refined
python fit_ruler.py --spectra baryons.npz --output baryons
python configuration.py
python summary.py
```

To recreate the figure with Matplotlib, run `MPLBACKEND=Agg python plot_ruler.py`.

The source inputs `full_reference.ini` and `full_weak.ini` are the CMB profile fits' original parameter files. Generation requests matter power or baryon transfers and changes output and sampling settings, preserving the cosmological inputs. All-tracer means and covariance are pinned to Cobaya's public data mirror at commit `bb0c1c9009dc76d1391300e169e8df38fd1096db` and checked by SHA-256. [DESI DR2 BAO measurements](https://doi.org/10.1103/tr6y-kpc6) · [DESI BAO modelling and extraction](https://academic.oup.com/mnras/article/534/1/544/7750629) · [Dedicated DESI phase-template analysis](https://doi.org/10.1093/mnras/staf394) · [Distance data mirror](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db).
