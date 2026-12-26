# Linear temperature, polarisation and lensing spectra for the reconstructed weak branch

The compressed text files `reference_Dl.csv.gz` and `weak_Dl.csv.gz` can be opened with `gzip -dk *_Dl.csv.gz`. The tables contain lensed temperature and E-mode spectra, their cross-spectrum, and the lens potential for the weak branch and a matched flat reference, for $2\leq\ell\leq3100$. Each file has columns **ell, TT, TE, EE, Cl_phiphi, Cl_kappakappa**. The first three spectra are $D_\ell=\ell(\ell+1)C_\ell/(2\pi)$ in $\mu{\rm K}^2$. The last two are raw dimensionless $C_\ell$, with $C_\ell^{\kappa\kappa}=\ell^2(\ell+1)^2 C_\ell^{\phi\phi}/4$.

| Multipole | TT relative change | EE relative change | $\Delta TE/\sqrt{TT\,EE}$ | Lensing-power relative change |
|---:|---:|---:|---:|---:|
| 100 | +1.764% | −0.534% | −0.770% | −4.757% |
| 220 | +1.305% | +2.147% | +1.967% | −5.894% |
| 1000 | +0.520% | +0.880% | −0.282% | −7.407% |

The physical phase abundance is $\Omega_{\theta0}=0.265$, with $\Omega_{c,\mathrm{ref},0}=0.265/0.999$, $x_0=\chi_0/M_{\rm Pl}=64$ and $b/M_{\rm Pl}=0.999x_0$. Both spectra use $h=0.674$, $\Omega_{b0}=0.049$, $A_s=2.1\times10^{-9}$, $n_s=0.965$ at $0.05\ {\rm Mpc}^{-1}$, optical depth 0.0544, helium mass fraction 0.2454, $T_{\rm CMB}=2.7255$ K and $N_{\rm ur}=3.035$ massless neutrino equivalents. The last choice gives $\Omega_{r0}=9.19602062\times10^{-5}$. Setting $N_{\rm ur}=3.03821872263$ recovers exactly the reconstruction's rounded $9.2\times10^{-5}$ and changes the matched relative response by at most $3.70\times10^{-5}$ over multipoles 30–2500. The background expansion matches exactly within each model–reference pair.

## Einstein–Boltzmann implementation

The standalone patch starts from upstream CLASS 3.3.4 and retains its photon/baryon/neutrino evolution, recombination, line-of-sight temperature/polarisation sources, and lensing remapping. The positive radial variable, decreasing in cosmic time on this branch, obeys $x=b(1+s^2)$ and $ds/d\ln a=-\sqrt{3\Omega_{c,\rm ref}(a)}/[2b\sqrt{1+s^2}]$. We tabulate $s$ backwards from $s_0=\sqrt{1/F_0-1}$. In reduced Planck units define $\rho=\rho_{c,\rm ref}/(1+s^2)$, $\dot x=-s\sqrt{\rho}$, $U=\rho_\Lambda+\dot x^2/2$ and $U_x=\ddot x=(\rho/x-3H\dot x)/2$. All quantities in the C solver use conformal distance in Mpc. CLASS stores densities divided by $3M_{\rm Pl}^2$, accounted for in the perturbation stress. Because $\rho+\dot x^2=\rho_{c,\rm ref}$ and the combined pressure equals $-\rho_\Lambda$, using the reference background integrator is exact for this designer construction.

In Newtonian gauge, with $ds^2=a^2[-(1+2\Psi)d\eta^2+(1-2\Phi)d{\bf x}^2]$, evolve phase number contrast $n$, velocity divergence $\theta$, radial perturbation $q=\delta x$ and proper momentum $P=q'-x'\Psi$. Primes in the following equations denote $\eta$ derivatives, $\mathcal H=aH$.
$$
 n'=-\theta+3\Phi',\qquad
 \theta'=-(\mathcal H-x'/x)\theta+k^2(\Psi-q/x),
$$
$$
 q'=P+x'\Psi,\qquad
 P'=-2\mathcal H P-[k^2+a^2(U_{xx}+2\rho/x^2)]q
       +3x'\Phi'-a^2(U_x-\rho/x)\Psi+a^2\rho n/x.
$$
The total dark density perturbation is $\rho(n-q/x)+x'P/a^2+U_xq$, pressure perturbation $x'P/a^2-U_xq$, momentum divergence $\rho\theta+k^2x'q/a^2$ and anisotropic stress zero. These enter the relativistic Einstein equations at every $k$. The radial scalar has its canonical pressure perturbation. At last scattering about 98.72% of the reference cold density remains in the phase component. The split changes the perturbations despite equal expansion. We compute spectra from linear sources with standard remapping. Nonlinear matter corrections, astrophysical lensing/baryonic feedback, massive neutrinos and phase isocurvature require different modelling.

## Initial modes and physical domain

The regular adiabatic mode is a shared time shift applied to all species. In CLASS's initial synchronous-to-Newtonian transformation with conformal time shift $\alpha$, the initial scalar is $q=x'\alpha$ and $P=a^2\ddot x\,\alpha$. The number contrast has the ordinary conserved-number transformation, and the initial phase velocity is $k^2\alpha$. At leading order in radiation domination $\alpha\simeq\eta\Psi/2$, $q=x'\eta\Psi/2$ and $P=-3x'\Psi/4$. We omit independent entropy modes and subleading synchronous intrinsic scalar terms when initialising. Halving the two starting thresholds empirically tests the finite initial-time approximation.

For an example phase mass $m_0=10^{-20}$ eV, the high-$k$ primary-relevant interval $k\leq0.3\ {\rm Mpc}^{-1}$ starts with $m/H\geq182$ and $k/(aH)\leq0.070$. The solver additionally samples lensing-tail wavenumbers up to $4.031\ {\rm Mpc}^{-1}$. The very largest would initialise at $m/H\simeq1$, where the periodic phase cannot be rigorously averaged. Retiming all starts to $z\leq2.65\times10^6$ ensures $m/H>101$, but its highest $k$ then starts at $k/(aH)=0.705$. This stress test changes the matched lensing response by at most $3.18\times10^{-7}$ of the reference on $30\leq\ell\leq2500$; the matching change to TT and EE is below $2.53\times10^{-9}$. A middle starting floor at $m/H>16.8$ gives the same conclusion. The wave-pressure estimate $[k^2/(2am\mathcal H)]^2$ at initialisation is at most $6.1\times10^{-6}$ on this mode grid. These sensitivity checks do not solve the full oscillating phase perturbations through the onset. A separate homogeneous microscopic evolution tests the background matching.

## Independent numerical checks

- The disabled model recovers a separately built pristine CLASS spectrum exactly at native file precision. A direct finite-difference test of the summed dark energy and momentum conservation identities on random instantaneous field/velocity initial states gives maximum normalised residuals $5.0\times10^{-10}$ and $3.0\times10^{-10}$.
- Halving the mode-start thresholds changes the matched TT, TE, EE and lensing responses by at most $2.39,2.12,2.25,0.735$ times $10^{-5}$ of the reference over multipoles 30–2500. TE uses $\sqrt{TT\,EE}$ to remain well-defined at a sign crossing. Tighter ODE tolerances and angular sampling give maxima of $1.18,1.22,2.43,7.57$ times $10^{-5}$.
- With $x_0=128$ and $(F_0^{-1}-1)$ divided by four, the least-squares response relative to the $x_0=64$ curve is 0.252 for TT/TE/EE and 0.259 for lensing. This continuity test holds the reference densities fixed. It is a statement about this family of potentials and initial data.
- The tables predict the spectra of an illustrative completion. Assessing whether the data favour a coupling requires separate likelihood analysis and parameter refitting. The reference uses the same massless-neutrino and thermal settings as the model; it does not stand in for the Planck best fit.

## Reproduction

Use Python 3.12+, NumPy, SciPy, make, gcc and g++. Matplotlib is needed only for the figure. In a fresh directory containing these files, run

    python rebuild.py
    python run_spectra.py reference
    python run_spectra.py weak

The builder verifies SHA-256 **35f2599f0eaa680d2f8198ddb7f70099df7c00a6c04f239c142cd8f3c420545c** for the pinned upstream tarball. Passing its path to rebuild.py works offline. The ordinary and patched CLASS executables share the pristine background and thermodynamics modules. The primary outputs are runs/reference/Dl.csv and runs/weak/Dl.csv. To repeat all checks, run

    for n in native half early_reference early_weak precise_reference precise_weak exactrad_reference exactrad_weak ic_trace floor2650000_reference floor2650000_weak floor6500000_reference floor6500000_weak
    do
        python run_spectra.py "$n"
    done
    python validate.py
    python plot_spectra.py

Use WARD_THREADS to select the number of CPU threads. The patch accepts WARD_MODEL=weak, WARD_X0 and WARD_F0 for additional closed-branch models. The supported use here is flat Newtonian-gauge scalar CMB/lensing with adiabatic initial conditions, standard radiation, baryons, a reference dust density and positive cosmological constant. The supplied daughter model has no uncoupled cold component. This extension targets these spectra; auxiliary per-species CLASS transfer columns should be audited before separate use.

[CLASS 3.3.4 source](https://github.com/lesgourg/class_public/tree/v3.3.4) · [CLASS overview](https://arxiv.org/abs/1104.2932) · [CLASS approximation schemes](https://arxiv.org/abs/1104.2933)
