# Checking the D3 two-instanton calculation

30 December 2026. Unless otherwise stated, equation numbers in this file refer to Scheinpflug, Wang and Yin, arXiv:2602.21281v1. The audit used Andrew Ward's version 3, PDF Git blob d040f83d8b564e5fe799d730a6c4653a9fcbcfa3.

## Running the checks

Python 3.12 with NumPy 2.3.5, SciPy 1.17.0 and SymPy 1.14.0. Run from this folder. No network access is needed once the dependencies are installed.

    export OPENBLAS_NUM_THREADS=1
    python exact.py
    python validate.py
    python summarise.py

The summary reads the included samples. To regenerate them, work in a copy. Repeating the simulations can take tens of minutes on a single CPU. The approximate runtimes in the logs are from simultaneous processes. BLAS and architecture differences can change trajectories.

    for seed in 621 622 623 624 625 626
    do
        python newmc.py "$seed" 288 85 4
    done
    for seed in 641 642 643 644 645 646
    do
        python heavy.py "$seed" 400 100 5
    done

## Scope and independence

The measure, Jeffrey–Kirwan residues, coordinate curvature and finite partition checks in exact.py were developed before reading the PDF. The audit brief included the proposed answers. The matrix simulation was written afterwards in NumPy/SciPy after reading the repository's PyTorch implementation. It uses its field organisation, related width choices and annealed importance sampling with Hamiltonian proposals. The two implementations share conventions. This is a separate implementation, not a blind test of the physics. No published estimate enters the sampling weights. The scripts implement two versions of the same target and do not import the repository.

## Exact checks

The exponent vector uses the order 2, pi, C, alpha prime, k, with n = k squared. For the residues, fix the first anchor to zero and include the Cartan prefactor. The other ordering cancels the Weyl factorial. The Eguchi–Hanson metric uses bolt radius one. Evaluate derivatives before exploiting angular homogeneity. The psi period is 2 pi. The normalised radial Euler density is 12/r^9. This exact integral over the resolved space does not prove a statement about the original finite-coupling integral.

The Young-diagram test removes one pair of translational weights from each product and checks the generating-function recurrence at three parameter choices through charge 15. It checks the equivariant identity. See Bruzzo, Fucito, Morales and Tanzini, hep-th/0211108, sections 3.3–3.4 and Carlsson and Okounkov, 0801.2565, Corollary 1.

## Matrix simulation

At C = 1, use the real fields a (4 by 3), chi (6 by 4) and the real and imaginary parts of w (2 by 2 complex). The generators are Pauli matrices and identity divided by sqrt(2). The bosonic quadratic map gives a sum of squares for (4.11)–(4.13), with the auxiliary field eliminated. The fermion ordering is theta, lambda, barred mu and mu. The 72 by 72 antisymmetric coefficient matrix is linear. The sampling potential is S_B minus half the log absolute determinant. Reinsert the phase using the actual Pfaffian at the endpoint. Test the ten-dimensional Clifford relations, U(2) covariance, Pfaffian squared, trace insertion and finite differences with validate.py.

The scale stripped from (4.23) is 2^23 pi^23 at k = 2 and C = 1, using Vol(SU(2)/Z_2) = 2 sqrt(2) pi^2. The complex w measure gives a factor 16 relative to the real coordinates. No rotation, mass, FI coupling or spatial cut-off is used in the target. The proposal width and inverse temperature schedule are fixed independently of the sampled trajectories. The HMC step has independent random jitter. The first proposal distribution is Gaussian. After the first batch came out low, the second batch used Student t proposals with six degrees of freedom in the a, trace chi and w blocks, together with a smoother schedule. The other chi directions remain Gaussian. The pooled average weights each path equally.

Each NPZ stores signed complex weights, h4 and sb (bosonic action). The isotropically contracted insertion h4 is (sum_c W_c^2)^2 / 3840, where W_c = Tr(bar w tau_c w). Contracting the three delta products of (4.20) gives 15, hence 15 times 64 times k^2 = 3840. This estimates the inserted integral directly relative to the proposed overall normalisation. No assumption about the value of the expectation enters the samples. Under radial rescaling the absolute Pfaffian has degree 36, the real dimension is 44 and the action is quartic. Thus the radial variable S_B at fixed direction has gamma shape 20, with second moment 420. The summary also reports the resulting angular estimate and the scale check E[S_B - 20] = 0.

Some exploratory HMC proposals overflowed and were rejected by the energy test. All stored observables and weights are finite. The combined log in simulation.txt preserves the warnings with local paths removed. Its line numbers precede code formatting. An initial 64-path development run was excluded before the production runs because its insertion summed over traceless generators as well as the trace. Its uninserted estimate was 1.616 with a nominal standard error of 0.351. The trace-only formula in both production scripts was verified against the direct spinor contraction.

Use the individual seeds and the two separate batches to judge precision. The nominal path standard errors understate between-batch variation. The data support a value near 1.5 and do not establish an exact rational or fully control the tails. The two observables use the same samples.
