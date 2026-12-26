# Galaxy velocity and gravitational lensing pilot

Run with Python 3, NumPy 2 and SciPy. The included summaries allow an offline default run.

    python eg_pilot.py > eg_results.json

The growth solver is imported from the previous pilot's weyl_growth.py. This calculation uses its background and perturbation ODEs only. It does not read the DES Weyl measurements. The matched reference control equals Ωm0/f at both BOSS redshifts. The solver check independently integrates a conserved-composite tracer's Euler equation and compares it with its mass-weighted constituent velocities. plot_eg.py (Matplotlib) generates eg_tracer.pdf and eg_tracer.png. eg_section.tex contains equations, results, limitations and four citation keys.

## Inputs and attribution

- Wenzl et al., The Atacama Cosmology Telescope: DR6 Gravitational Lensing and SDSS BOSS cross-correlation measurement and constraints on gravity with the E_G statistic. Phys. Rev. D 111, 043535 (2025), https://doi.org/10.1103/PhysRevD.111.043535 . Figure 16 in https://arxiv.org/pdf/2405.12795v2. The two CSV files are normalised vector-path reconstructions of published probability-density plots, each with ACT, Planck and combined results. They are an approximation to the underlying posterior. To reproduce, run "python extract_wenzl.py act.pdf" using PyMuPDF 1.26.6 or similar and NumPy 2. The extractor checks SHA-256 cd068e0555f7f1dc3a65ecae728ae26400a24cfd58965fd7ca9301b105fc9664, page, axis labels/coordinates and curve structure. Uses tick geometry to calibrate the axes and piecewise-linear CDF integration for quantiles. Cite as wenzl_eg.
- Rauhut, Blake et al. (2025), Testing gravitational physics by combining DESI DR1 and weak lensing datasets using the E_G estimator, https://arxiv.org/abs/2507.16098 . Use the maximum-likelihood column of Figure 7, DESI lenses with HSC-Y3 and KiDS-1000 sources. Each is evaluated separately using six redshifts. The release does not supply the full joint covariance. Its points are marginalised measurements with pipeline-dependent calibration. Cite as rauhut_eg.
- Chris Blake (2025), supplementary figure tables, https://doi.org/10.5281/zenodo.15726063 (CC BY 4.0). Fig7.dat is the unmodified original from https://zenodo.org/records/15726063/files/desieg.tgz?download=1 . SHA-256 3aafe6b1271c02d1373ac47a523e065674f57f478cbdf2138fff2c30a44481c4. Cite as blake_eg.
- Gleyzes, Langlois, Mancarella and Vernizzi, Effective Theory of Dark Energy at Redshift Survey Scales (2016), https://doi.org/10.1088/1475-7516/2016/02/056 , on velocity divergence for galaxies as composite tracers with non-universal forces. Cite as gleyzes_vel.

The Wenzl constraints and DESI/HSC/KiDS checks probe fresh observations relative to the previous DES-Y3 Weyl-amplitude comparison. Some underlying sky areas, modes and methods can overlap. This pilot forms no product of across-bin/cross-survey likelihoods. The local parameter q describes each sample's velocity response. No E_G score constitutes an entanglement measurement, and no halo fraction or global significance is inferred by these comparisons.
