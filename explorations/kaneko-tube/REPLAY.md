# Reproduce the comparison

Run in `explorations/kaneko-tube` in a fresh checkout. The bundled [statistics](stats/) suffice for all reported window and fit scores. [seeds.csv](seeds.csv) contains the simulation manifest. No third-party arrays are bundled. The code uses Python 3.12.16, NumPy 2.3.5, SciPy 1.17.0, Matplotlib 3.10.8 and python-flint 0.9.0 here, GCC/G++ 14.2 on Linux. Install dependencies in a virtual environment. No GPU, network, fitted data files or secret keys are needed for the new runs.

## Quick replay

```bash
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
python analyse.py stats
python -I example.py
python -I direct.py
python certify.py
python -I table.py
python -I mode_replay.py
python -I bessel.py
python figures.py
pdflatex -halt-on-error paper.tex
pdflatex -halt-on-error paper.tex
```

Use a normal TeX Live installation with Latin Modern, titlesec and microtype. Compile from here to use the repository's existing common-modes style. Different FFT libraries, CPU architectures, fonts and TeX releases can change the last digits or PDF bytes.

## Public inputs

Use the [versioned DOI](https://doi.org/10.5281/zenodo.23091783). The [source review](PRIOR.md) records date, files and licence. Verify the release checksums before using the archive.

| File | Release MD5 |
|---|---|
| Kaneko_2026_renewal_causal_set_dAlembertians.pdf | c5af6109690eca0d5a31b085095d65de |
| latex_source.zip | dc84c3542b588813fcdfc2aaff2c5051 |
| paper_code.zip | 5476848952348d13966583945b3e3eb9 |

Use a local copy of the unzipped `paper_code` directory for the following commands. Do not accept arbitrary NPZ archives here. The original uses object arrays with pickle. The independent scoring scripts verify the SHA-256 of the single public archive before loading it.

```bash
pub=/absolute/path/to/paper_code
archive="$pub/data/win/retard_3000_0.03_16.npz"
python -I score.py --release "$archive"
python -I ../named-problems/final-checks/typical-values/comparison.py "$archive"
python "$pub/code/retard_scan.py" "$archive"
gcc -O3 -march=native -fopenmp -shared -fPIC "$pub/code/retard.c" -o "$pub/code/libretard.so"
```

The released code and article stay with their author. The scan uses the author's Benincasa–Dowker oscillation fit. [archive.txt](archive.txt) checks the two stable lists separately, across three spans and both archived weight types. To rerun the other Table 8 settings use the separate benchmark build below. It takes the original point sampler, coefficients and oscillation fitter from that local package. The benchmark reuses two field slots for duplicate copies of the BD counts in place of grid weights. **Never use that build for new clouds.** It performs the same recurrence in a different arithmetic order. [table8.txt](table8.txt) reports both scripted groups at 1000 and .03, including the nonmatching four-sample result.

## Build and test

```bash
work=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE OMP_NUM_THREADS=2
flags="-O3 -std=c++17 -march=native -ffp-contract=off -fopenmp -shared -fPIC"
g++ $flags fast.cpp -o "$work/fast.so"
g++ $flags propagate.cpp -o "$work/tube.so"
g++ $flags -DBENCHMARK_BD fast.cpp -o "$work/benchmark.so"
python validate.py "$work/fast.so" "$pub/code"
python validate.py "$work/tube.so" "$pub/code"
python stress.py "$work/fast.so" "$work/tube.so" "$pub/code"
python table8.py "$work/benchmark.so" "$pub"
```

Omit the public code directory from validate and stress for standalone dense-inverse, batch and restriction checks. Small inverses, the exact three-chain, empty-link evolution, public C comparison and cross-batch tests all passed. At 4176 elements the two solvers matched in all 18 channels, with maximum absolute difference below $5.6\times10^{-13}$ from the released C in the four comparable layer channels. The public comparison tolerance is $2\times10^{-8}$ absolute plus relative. See [implementation review](METHODS-REVIEW.md) for the underflow estimate and why this is a numerical check only.

## Generate and rescore all new data

```bash
mkdir "$work/raw" "$work/cache"
python simulate.py "$work/fast.so" "$work/raw"
python reduce.py "$work/raw" "$work/stats"
python analyse.py "$work/stats"
python paired.py "$work/raw"
python -I score.py --hold "$work/raw"
python -I blind.py "$work/raw" theory.csv
python -I prefix.py "$work/raw"
python radial.py "$work/cache"
python -I radial_review.py "$work/cache/cut.npy"
python limit.py "$work/cache"
python mean.py
```

The solver takes optional integer seeds after the output directory. Use only those in [FREEZE](FREEZE.md). Use an empty directory for a new experiment, as existing files are skipped for restart. Keep one writer per seed. Each stream uses NumPy PCG64 and one Poisson draw, then four uniform rows in the order time fraction, radial fraction, direction cosine and azimuth. The inverse time law uses power 1/4 and the radial law 1/3. Coordinates are reproducible with `simulate.points`. The code sorts by time before any propagation. A virtual bottom event contributes only to unit point channels. For the other two channels the prescribed fields equal one on all elements earlier than 1 or 0.7. Their expected source counts are $\pi/(3\epsilon)$ and $0.7^4\pi/(3\epsilon)$. No normalisation to equal source mass is intended.

The raw files contain $t,R$ and every field as binary64. A conservative replay provision is 4 GiB RAM for one solver process and 1 GiB for these raw arrays. Use more to run concurrently. Schedule hours on an ordinary CPU. This run used a mixture of the full-future and blocked solvers on the same frozen design. [resources.csv](resources.csv) gives per-job seconds and process high-water memory, with shared CPU contention, not isolated benchmarks. The blocked solver stores future bits plus a moving batch of past bits, about $N^2/16+2048N/8$ bytes. In the worst case interval intersections require order $N^3/64$ word operations. No approximation to the count geometry was used. AVX-512 acceleration is optional. Do not compile with fast-math.

The null-grid theory uses a separate spectral cache. A fresh cache is essential if changing any parameter. The forecast was frozen at [63d8e6a6](https://github.com/andrew-scorchsoft/physics/commit/63d8e6a6e25c52f5e2e46b232a9c8db4adc9ed25). Its later optional mean-only return supports the separate deterministic median calculation. [Independent quadrature](RADIAL-REVIEW.md) checks the table, axial renewal residual and radial inversion with a different time solver.

## File conventions

* Each statistics NPZ is named by the first of three consecutive seeds. Prefixes are the receiver diamond volume and mask. The field index is the row-major product of (count, grid, smooth), (six, eight) and (layer, compact, point). For each prefix `med` gives per-cloud signed medians and median absolute values, `occ` counts the bins, `raw` gives G and R in the exact windows, `n` their counts and `zeros` their zero totals. A layer key holds full, prescribed and compact counts per seed.
* [plots.csv](plots.csv) pools qualifying runs for K,H,A. It uses geometric averages across whole runs for G,R. [slopes.csv](slopes.csv) gives mean disjoint-trio K,H,A slopes and mean individual G,R slopes, sample standard deviations in those units, pooled K and its range when omitting one cloud. Standard deviation is undefined with a single trio. [trios.csv](trios.csv) retains each official fit. [coverage.csv](coverage.csv) counts elements in exact windows and gives the unavailable cloud-bin count and bin sizes for centre-based medians.
* [errors.csv](errors.csv) holds every predeclared time, log-time and last-value prediction error by trio. [palm.csv](palm.csv) gives square roots of totals divided inside the root by expected occupancy, including leave-one-out ranges. [paired.csv](paired.csv) stores same-event products, sums of squares and sign products for post-test matched diagnostics. They are not extra forecasts.
* [limit.csv](limit.csv) and [limit_slopes.csv](limit_slopes.csv) are numerical zero-noise controls. Only [the early intervals](TURN.md) have this separate certification. [score.txt](score.txt) and [forward.txt](forward.txt) preserve the independent tests.

## G13 replays

From here use the following commands. Their coverage and limits are in [AUDIT](AUDIT.md). They do not mechanically prove the analytic inequalities.

```bash
cd ../named-problems/final-checks/typical-values
for p in check_switches.py check_split.py bounds.py check_upper.py weak/upweak.py weak/upweak_enclose.py weak/weak_switch.py weak/upweak_rate.py
do
    python -I "$p" || exit 1
done
```
