# How a bound galaxy inherits its velocity

This calculation tests two v10 expansion histories against the BOSS CMASS and LOWZ measurements of gravitational lensing per unit coherent galaxy velocity, $E_G$. Both histories have the expansion rate of the same flat $\Lambda$CDM model. An isolated halo built from the model's baryons and phase matter conserves total canonical momentum during assembly under internal forces. Its luminous centre can still move differently from its bulk for a finite time.

## Bound-halo momentum

Write $a$ for the scale factor, $N=\ln a$, $h=H'/H$ and $d=(\ln m)'$, with primes denoting $N$-derivatives. For a halo containing fixed baryonic rest mass $M_b$ and a fixed number $N_c$ of phase particles of mass $m$, define $M_h=M_b+N_c m$ and $q=N_c m/M_h$. Then $M_h'/M_h=qd$ and $q'=q(1-q)d$. Take a long-wavelength mode whose acceleration is uniform across the halo. The physical peculiar velocity $\mathbf u_h$ obeys
$$
 \frac{d(aM_h \mathbf u_h)}{dt}
   =aM_h(\mathbf g+q\mathbf g_5),
 \qquad M_h\mathbf u_h=\sum_j m_j\mathbf u_j .
$$
Here $\mathbf g$ is the external metric acceleration and $\mathbf g_5$ is the extra acceleration of an unscreened phase particle. Internal forces cancel in the sum. We assume nonrelativistic particles, negligible binding-energy and field-momentum corrections, homogeneous scalar mass drift over the object, and negligible tidal gradients. The bulk velocity denotes total momentum per unit instantaneous mass. If constituent centroids separate, the derivative of a mass-weighted position also contains a changing-weight term. Neither quantity automatically equals the velocity of the stellar light.

Let $V=-\nabla_x\cdot\mathbf u/(aH)$, with a common initial mode amplitude divided out. The metric and phase-force sources are $S=\tfrac32(\Omega_bD_b+\Omega_c D_c)$ and $F=3\Omega_cD_c/x^2$, where $x=\chi/M_{\rm Pl}$ and $D_c$ is the **number** contrast. On linear scales well inside the Hubble and scalar-force ranges and above the phase wave-pressure length,
$$
 V_b'+(2+h)V_b=S,\quad V_c'+(2+h+d)V_c=S+F,\quad
 V_h'+(2+h+qd)V_h=S+qF .
$$
The last equation follows from momentum balance. On the chosen trajectories $d<0$, so mass drift reduces velocity damping. Direct substitution gives a particular solution $V_*=(1-q)V_b+qV_c$. At any epoch following formation at $a_f$,
$$
 V_h(a)=V_*(a)+\left(\frac{a_f}{a}\right)^2
          \frac{H_f}{H}\frac{M_{h,f}}{M_h}\,[V_f-V_*(a_f)] .
$$
If constituents come from their respective free flows and the assembly parcel is closed, changing the formation epoch leaves the bulk result invariant. Internal binding and virialisation cannot reset coherent momentum. Accretion at peculiar velocity $\mathbf u_{\rm in}$ and mass rate $\dot M_{\rm in}$ adds $(\dot M_{\rm in}/M_h)(\mathbf u_{\rm in}-\mathbf u_h)$ to the bulk acceleration; ejecta carry the analogous signed flux. Selecting a different initial coherent flow, losing momentum to ejecta, screening the halo or changing its scalar response requires additional physics.

## Measurements and thresholds

We take $\Omega_{b0}=0.05$, $\Omega_{c,\mathrm{ref},0}=0.25$, $a_i=0.25$, $H^2/H_0^2=0.3a^{-3}+0.7$ and $x_i=1.2,1.8$, on the increasing-$x$ branch, with $m\propto1/x$. Initial number contrasts equal unity and their logarithmic growth rates equal the reference growing-mode rate. The illustrative reference halo composition is $N_c m(x=1)/M_b=5$. Its instantaneous phase fraction $q=5/(x+5)$ changes across epochs. This choice is illustrative; BOSS halo fractions remain undetermined. For a linear tracer with coherent velocity $V_g$, $E_G=[\Omega_{b0}D_b+\Omega_{c,\mathrm{ref},0}D_c/x]/V_g$. The effective-redshift and deterministic linear-bias approximations inherit the survey's redshift-space templates and window compression. A full survey likelihood needs validation of the templates under these modified dynamics.

| Trajectory and sample | Halo phase fraction | Inherited bulk $E_G$ | Observed median [central 95%] | Minimum coherent speed reduction for entry |
|---|---:|---:|---:|---:|
| 1.2, CMASS ($z=0.555$) | .715 | .197 | .344 [.254, .460] | 22.3% |
| 1.2, LOWZ ($z=0.316$) | .700 | .220 | .433 [.277, .691] | 20.5% |
| 1.8, CMASS | .639 | .202 | .344 [.254, .460] | 20.5% |
| 1.8, LOWZ | .627 | .228 | .433 [.277, .691] | 17.8% |

A general formation seed is $V_f=V_{b,f}+s(V_{c,f}-V_{b,f})$. Momentum inheritance gives $s=q_f$. Setting $s=0$ supplies a counterfactual threshold for an unknown momentum source. In CMASS/LOWZ order, the largest formation redshifts entering the marginal 95% intervals are 1.43/1.38 for $x_i=1.2$, and 0.93/0.98 for $x_i=1.8$. At $s=0.25$ these drop to 0.82/0.76 for the former. The latter stays below the intervals for all formation epochs in the domain. At $z_f=0.8$ it requires $s\le0.052/0.070$ while $q_f=0.652$. These are fixed-model interval crossings, with no inferred posterior for $s$ or $z_f$.

In a population with one exactly baryon-tracing subset and an inherited-bulk subset, both driven by the same long mode, the linear redshift-space velocity coefficient is the selected-number-weighted mean. Under these two endpoint assumptions the weight in the baryon-tracing subset needed to reach the lower measured edge is at least 56%/51% and 79%/67% respectively. Different velocity, selection or stochastic-bias models change these figures.

## A conserving luminous-centre counterexample

A spectroscopic galaxy can trace its luminous centroid. We model two initially coincident extended centroids whose initial velocities equal their respective free-flow velocities. Let $Y$ denote the relative comoving displacement convergence, $Y'=V_{c,h}-V_{b,h}$. A restoring force and relative-velocity damping supply
$$
 K=(\omega/H)^2Y+2\zeta(\omega/H)(V_{c,h}-V_{b,h}),\quad
 V_{b,h}'+(2+h)V_{b,h}=S+qK,\quad
 V_{c,h}'+(2+h+d)V_{c,h}=S+F-(1-q)K .
$$
The internal force makes equal and opposite total momentum contributions. The external $S,F$ come from the freely growing cosmological fluids. The luminous tracer uses $V_{b,h}$. A uniform-density overlap at $200\rho_{\rm crit}$ motivates the illustrative restoring frequency $\omega^2=4\pi G\rho/3=100H^2$. The damping ratio, zero initial offset, onset of binding and density profile are illustrative. The linear restoring approximation assumes the external mode is weak enough for the centres to remain within the region where the restoring force grows linearly with separation.

With $\omega/H=10,\ \zeta=0.5$ and reference composition, the luminous tracer stays inside the observed central 95% only for these recent binding epochs.

| Trajectory | CMASS formation redshifts | CMASS elapsed time | LOWZ formation redshifts | LOWZ elapsed time |
|---|---|---:|---|---:|
| 1.2 | 0.555–0.629 | ≤0.47 Gyr | 0.316–0.387 | ≤0.61 Gyr |
| 1.8 | 0.555–0.588 | ≤0.22 Gyr | 0.316–0.361 | ≤0.40 Gyr |

Elapsed times use $H_0=70\,\mathrm{km\,s^{-1}\,Mpc^{-1}}$ and scale as $H_0^{-1}$. They measure time since the onset of coherent restoring forces. Windows for $\omega/H=5$ or 20 are about twice or half as long. Fixing the **physical** frequency at $10H_f$ changes these fiducial windows by less than 3%. The output also includes critical damping and an undamped limit. Quasistatic differential forces may displace the luminous system while the composite translates together. Internal profiles, assembly histories and population selection determine how often galaxies exhibit coherent transients. The construction establishes physical possibility without estimating prevalence in BOSS.

## Reproduction and validation

Run the following offline with Python 3, NumPy and SciPy. The first script writes the closed-halo results. The second imports its solver and writes the luminous-centre results.

    python halo_memory.py
    python luminous_centre.py

The compact outputs are halo_results.json and luminous_results.json; the two files ending in _examples.csv contain the full model grids. The two input files named wenzl_*.csv reconstruct Wenzl et al.'s published Figure 16 vector probability-density curves. The accompanying extract_wenzl.py can reproduce them from arXiv:2405.12795v2 using PyMuPDF 1.26.6 and NumPy 2. The input PDF's SHA-256 is cd068e0555f7f1dc3a65ecae728ae26400a24cfd58965fd7ca9301b105fc9664. Its medians and central 68% intervals reproduce the published combined measurements to the quoted precision. The two bins are evaluated separately. These calculations reuse the BOSS observations in the preceding lensing/velocity comparison.

The direct bulk Euler and analytic memory solutions agree to relative error below $7.0\times10^{-11}$. The weighted two-centre momentum reproduces the independently calculated inherited bulk to $8.2\times10^{-11}$. The reference-composition inherited predictions remain below both measured lower edges across a nine-point grid varying the initial phase contrast by ±20% and both species' initial logarithmic growth rates by ±30%. These variations address initial data only.

## Literature and data

- Wenzl et al. (2025). ACT DR6 and Planck PR4 CMB lensing with BOSS CMASS/LOWZ. Figure 16 and Table II provide marginal constraints. https://doi.org/10.1103/PhysRevD.111.043535
- Gleyzes et al. (2016). Galaxy velocities with non-universal dark-matter coupling. https://doi.org/10.1088/1475-7516/2016/02/056
- Grimm, Bonvin and Tutusaus (2025). Cosmological Euler test and a weighted-velocity alternative in the supplemental discussion. https://doi.org/10.1038/s41467-025-65100-8
- Baldi et al. (2010). Hydrodynamic simulations illustrate baryon segregation and altered halo fractions in other coupled dark-energy models. https://arxiv.org/abs/0812.3901
- Guo et al. (2015). BOSS CMASS small-scale clustering permits central/satellite motion relative to the halo core. The inferred internal velocity dispersion and a coherent long-mode response are distinct quantities. https://doi.org/10.1093/mnras/stu2120
- Desmond et al. (2018). Differential external forces can displace the mass components of a bound galaxy, illustrating the distinction between stellar centroid position and common acceleration. https://doi.org/10.1103/PhysRevD.98.064015
