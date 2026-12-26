# Held-out DESI DR2 distance predictions

This directory scores the public all-GCcomb 13-component BAO measurement at the fixed CMB-only reference and weak profile points, with a common-seed equality control. Both use 2.7255 K photons, 3.035 massless effective neutrinos and helium mass fraction 0.2454. Late effective Ωm denotes the coefficient in the exact reference background. The true oscillating phase density is smaller for the weak trajectory. Both CMB fits omit BAO and their parameter uncertainties are held fixed for this predictive diagnostic.

## Reproduce

Build the reference and patched CLASS version 3.3.4 binaries as in the companion Einstein–Boltzmann analysis. The program uses native HyRec thermodynamics and the corresponding background output. It also independently quadratures the Friedmann equation with native Ωr. Run

```bash
python score_bao.py --class-source /path/to/class_public-3.3.4 --reference-binary /path/to/class-reference --weak-binary /path/to/class-ward
```

The default `planck-points.json` records the four frozen inputs. Use `--parameter-file` to supply the accompanying CMB likelihood's complete precision/results.json. Native calculations use Newtonian gauge with a small temperature multipole cap to initiate thermodynamics. Perturbation spectra do not enter these distances. The supplied `bao-results.json` and `distance-predictions.csv` appear on execution. `bao.tex` contains the manuscript contribution.

## Data and scores

The DESI collaboration publishes the DR2 distance likelihood. The analysed mean and covariance are the all-GCcomb files at CobayaSampler/bao_data commit bb0c1c9009dc76d1391300e169e8df38fd1096db. The script verifies both SHA-256 digests. It uses the released row order, including DH before DM at z=2.33, and all within-bin correlations. The likelihood score is (d−p)ᵀC⁻¹(d−p). In the free-ruler diagnostic one coefficient multiplies the entire predicted ratio vector, with its analytic maximum-likelihood value (pᵀC⁻¹d)/(pᵀC⁻¹p). For the shared-ruler check both models instead take the full CMB reference point's native drag ruler with unchanged distances.

- DESI Collaboration, DR2 Results II, [arXiv:2503.14738](https://arxiv.org/abs/2503.14738).
- [Pinned data directory](https://github.com/CobayaSampler/bao_data/tree/bb0c1c9009dc76d1391300e169e8df38fd1096db/desi_bao_dr2).
- [CLASS v3.3.4](https://github.com/lesgourg/class_public/tree/v3.3.4).
