# Planck temperature maps and the effect of pair selection

This is an audit of a proposed observational signature of cosmic entanglement. It uses the Planck mission's full-mission PR3 NILC and Commander temperature products and the confidence mask supplied inside each product. The two pipelines use observations of the same sky, including the same Solar-system dipole. They provide an independent instrument and processing check on the WMAP result, not independent realisations of the universe.

## Inputs

Each PR3 file has 50,331,648 NESTED HEALPix pixel rows at Nside 2048. We used every value of the delivered I_STOKES (thermodynamic kelvin) and TMASK columns. The compact file contains averages over all 1,024 children of each Nside64 pixel, with the original temperature in kelvin and mask acceptance fraction. A parent passes when at least 90% of its children pass. For the restored map we added a 3362.08 μK dipole along Galactic longitude 264.021°, latitude 48.253° to the released temperature fluctuations. The comparison is relative to the monopole: adding a constant to both the temperature and its reference cancels. The pure-dipole control contains no measured temperature fluctuations. [IRSA product table](https://irsa.ipac.caltech.edu/data/Planck/release_3/all-sky-maps/matrix_cmb.html) · [Dale et al. (2025), Tables 1, 3 and 7](https://arxiv.org/html/2502.13846v2).

## Estimators

Dale et al. published temperature correlations using 2°-wide angular bins. For a digital sign map F and binary mask M, the exact finite-pixel masked estimator for each bin is

    E = sum over eligible pairs of M_i M_j F_i F_j / sum over the same pairs of M_i M_j.

The primary angular centres are 133°, 135°, 137°, 45°. A complementary configuration has 43°, 45°, 47°, 135°. The fourth coefficient has a minus sign in both. We enumerate every unordered pair of distinct Nside64 pixel centres in the six relevant bins, yielding finite-map sums without stochastic error. The script stores each denominator and each correlation. SciPy kd-tree neighbour counting independently checks two NILC bins with a different algorithm.

For the fixed-angle test we rotate four coplanar unit vectors together, apply both the separate-pair and the all-four pass conditions, and evaluate the nearest pixel. For a common rotation of a sign map, A(B+B′)+A′(B−B′) has absolute value exactly two. Replacing any signs with local responses in [−1,1] still bounds the absolute value by two. The pair-conditioned means, however, have four generally different distributions of rotations. If w is the common mass of those four distributions, their sum is bounded in absolute value by 4−2w. For a binary mask the common mass equals the fraction passing all four divided by the largest pair pass fraction. [Larsson and Gill (2004)](https://doi.org/10.1209/epl/i2004-10124-7).

For a classical sign dipole on a complete sphere the correlation is 1−2α/π. The probability of the two directions straddling a randomly oriented great-circle equator is α/π. Any exact comparison with a finite map or angular bin must account for pixelisation and bin averaging. The separately conditioned statistic can be predicted entirely from a given dipole and mask even without a CMB amplitude map. In the continuum the ratio equals the rotation-averaged two-point function of MF divided by that of M at the same angle. This clarifies how non-uniform acceptance can shape the signal.

The supplementary soft-sign sensitivity uses the same 570 μK half-width for both pipelines, fixed before calculating these statistics. Local response q=clip(T/epsilon,−1,1) follows from a uniform temperature interval as used for the mixed-probability construction in Dale et al., Eqs. (3)–(6). Their complete pixel-dependent uncertainty and calibration treatment, sampling, and ranking of scanned tetrads are not reconstructed here. The Appendix B unmixed-sign statistic is the matching comparator where it is tabulated. Joint-mask standard errors are numerical integration errors only; the finite-bin results are deterministic functions of the supplied sky, not new sky-ensemble p-values.

## Measured results

The primary configuration gives the following absolute CHSH combinations. Hard/soft pair columns enumerate all eligible Nside64 centre pairs in bins of half-width one degree. The common-set columns use 1,048,576 uniformly drawn rotations at the exact angles. “Published mixed” refers to neighbour-averaged Table 3. Values in the matched soft columns use the fixed 570 μK input, not an adjusted fit.

| Pipeline | Published mixed | Soft, restored | Soft, pure dipole | Common soft, restored | Hard, restored | Hard, pure dipole | Hard, residual only | Common hard, restored |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| NILC | 2.4376 | 2.43813 | 2.44160 | 1.99594 | 2.47923 | 2.48326 | 0.02044 | 1.99987 |
| Commander | 2.1960 | 2.19647 | 2.20024 | 1.97788 | 2.23442 | 2.23845 | 0.02864 | 1.99861 |

The paper reports an unmixed Commander value of 2.2321 in Appendix B. The primary pure-dipole full-sky hard-sign value from the finite pixel bins is 1.99968. On the complementary tetrad, with each mask, the restored/dipole hard-sign scores are 2.47788/2.48313 (NILC) and 2.23408/2.23866 (Commander). Rotating the classical dipole to the Galactic pole gives 3.03381 and 2.55711 on the primary mask-conditioned geometry, respectively. Galactic-plane alignment gives 1.44420 and 1.75842. The observed direction is set by the Solar-system motion; these other directions are injected controls.

Crossing the two masks with the two reconstructed maps isolates the pipeline dependence. Both maps include the same restored dipole.

| Mask | Retained sky fraction | NILC map | Commander map |
|---|---:|---:|---:|
| NILC | 0.77649 | 2.47923 | 2.47981 |
| Commander | 0.86833 | 2.23411 | 2.23442 |
| Intersection | 0.77413 | 2.48270 | 2.48321 |

At fixed mask the change is under 0.00059. Swapping the masks changes the answer by approximately 0.245. For the two original masks the unmasked-pixel signs of the restored temperature agree with a deterministic dipole on 99.08% (NILC) and 99.01% (Commander) of pixels. The relevant full pair counts, outputs at other geometries, integration errors, and acceptance-dependent bounds are in the JSON files.

These measurements identify a classical source sufficient for the statistic and its pipeline dependence. The noise softening is a sensitivity case; a close table match does not establish identity of every pipeline step. The test does not address other primordial-quantum probes or distinguish a specific dark-sector action.

## Reproduce

Install NumPy, SciPy, Astropy, astropy-healpix, and a C++11 compiler. Run from the unpacked directory.

    python planck_sky.py > results.json
    python verify_pairs.py
    python crossover.py
    python soft_pairs.py

The compact Nside64 arrays suffice for these two commands. To rebuild them from the original IRSA FITS products, use a new directory and run

    python prepare_planck.py rebuilt
    python planck_sky.py rebuilt > rebuilt/results.json
    python verify_pairs.py rebuilt

The optional data preparation transfers about 3.22 GB. It streams verified byte ranges, averages each block in memory and persists small intermediate checkpoints. Provenance includes the input data-table chunk hash root and checksums of each output array. Periodically changing the transfer block size changes the chunk digest. Comparing each output array checksum checks the science inputs directly. No full-resolution FITS files are required in the bundle. DESIGN.md, MIXED_CONTROL.md and CROSSOVER_DESIGN.md record the decisions made before inspecting Planck statistic outputs.

