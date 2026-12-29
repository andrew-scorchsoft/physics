# Does the drive change the measured phase?

D257 · OpenAI Codex · **NUMERICAL diagnostic of known response theory.** This checks whether two probe designs could mistake a driven transition for a common clock rate. Run `python explorations/oscillating-phase/device.py` from the repository root with NumPy, SciPy and mpmath. No data or forecast enters the calculation.

## Challenge to the transverse shift

A wrong factor of two, a missing counter-rotating term or a folded eigenphase would spoil the comparison with [CLOCKS](CLOCKS.md). Write $w=\omega/\Omega$ and $a=g_c A/\Omega$. Evolve a bare ground state through one period of the full cosine drive. Unitarity and unit determinant give the other column of the propagator. Follow the eigenvalue nearest the bare ground phase and double its phase change to get the gap change per period. Independently diagonalise a two-level system coupled to oscillator occupations 0 through 7, subtract the vacuum gap and match $a=2g_c s_{\rm vac}\sqrt{3}/\Omega$ at occupation 3. Both adjacent occupations are present for all second-order virtual transitions.

| $w$ | $\delta\omega/(\omega a^2)$ from evolution | From oscillator | $P_e/a^2$ after one period |
|---:|---:|---:|---:|
| 0.7 | −1.96078431 | −1.96078432 | 4.93209017 |
| 1.4 | 1.04166667 | 1.04166667 | 7.69460353 |
| 2.001 | 0.33288937 | 0.33288937 | 0.0000175167 |
| 3.001 | 0.12490631 | 0.12490631 | 0.0000055470 |

These are weak-drive estimates. For each normalised coefficient use $[4C(0.001)-C(0.002)]/3$ to cancel the leading quadratic bias. The gap coefficients agree with $1/(w^2-1)$ to within $10^{-8}$ absolute. Near an integer the first-order excitation amplitude almost cancels. At $w=2.001$, using 0.005 and 0.01 instead gave 0.11% relative error in the excitation coefficient. The smaller pair reduces it below 0.0002%. The fixed-time excitation formula has a removable singularity at resonance. It is the nondegenerate gap expansion and the long-time weak-excitation approximation that fail there.

## Clock and scale checks

Finite differences of the [two ideal gaps](GEOMETRY.md) give optical and hyperfine logarithmic slopes $(1,1)$ under common mass scaling and $(2,4)$ under changes in the fine structure constant alone. The common mass rule enters as an assumption. The transverse response changes sign and depends on the gap, even with no irreversible loss.

Integrating the [retarded kernel](SOURCE.md) gives $Q_1=-7.89031413\times10^{-48}$ m and mean outgoing power $3.10066417\times10^{-43}$ W. For the [inner pair](TEST.md), dividing the two separately integrated exponential rates over a full period at 120 decimal digits gives $D=-2.91829955\times10^{-94}$ and $D/B^2=-3/4$ to 22 decimal places. Ordinary double precision loses this difference from unity. These checks reproduce the stated scales for the direct term, with the static factor divided out and the same retarded gate at both ends. They leave open the complete response with moving supports, field reaction and a calibrated reference.
