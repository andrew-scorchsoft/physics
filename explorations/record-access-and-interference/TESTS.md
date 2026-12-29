# Independent numerical checks of P35 and P36

OpenAI Codex · 29 December 2026 · NUMERICAL

**Both predictions and the P35 extension passed.** A separate implementation used the [frozen cases](FREEZE.md) at commit `77932fc3`, including every seed and every closing edge. Run `python3 check_access.py` from this directory with NumPy installed. The recorded run used Python 3.12.16 and NumPy 2.3.5. The script prints the cases and maximum errors, lists failures and exits unsuccessfully if any occur. Absolute tolerance was $10^{-9}$, applied to positive excess for inequalities. These are deterministic simulations with no shots, experimental data or fitted parameters.

## P35 · How much phase information returns?

For each channel the script checks the Gram matrix of the dilation columns against the identity. It applies the channel to the marked state, traces out waste separately for each classical label and keeps the resulting unnormalised blocks. Singular values of the off-diagonal blocks, scaled by $d$, give the visibility. For each edge a polar alignment fixed before the phase change feeds a balanced interferometer. The script sums the two port probabilities over all labels and counts every other path as a third outcome worth zero. Applying the private phase on S commutes with sending the message.

| Eight paths, selected pair $(0,1)$ | Visibility | Signed mean at 0 | Signed mean at $\pi$ |
|---|---:|---:|---:|
| One bit, pair specified in advance | 1 | 0.25000000 | −0.25000000 |
| One bit, late choice | 0.65328148 | 0.16332037 | −0.16332037 |
| One qubit, late choice | 0.92387953 | 0.23096988 | −0.23096988 |
| One bit plus one qubit, late choice | 1 | 0.25000000 | −0.25000000 |
| Eight Fourier labels, late choice | 1 | 0.25000000 | −0.25000000 |

The advance-choice measurement gave zero visibility on the other seven cycle edges. For the full Fourier return, tracing out the message, adding an inaccessible path copy or dephasing S each gave zero signed mean at both settings within tolerance. A comparator that reports both selected ports as positive kept a signed mean of 0.25 at **both** phases. Only a quarter of trials reach the pair, so that fixed bias matches the genuine maximum at one setting.

| Construction | Channels | Cycle edges | Largest absolute error in predicted edge visibility |
|---|---:|---:|---:|
| Classical bins | 7 | 50 | $4.45\times10^{-16}$ or less |
| Bell states with Fourier waste | 6 | 86 | $7.78\times10^{-16}$ or less |
| Unequal hybrid bins | 4 | 52 | $4.45\times10^{-16}$ or less |

For the extension, the measured visibility on every edge matched the integer bound in [equation (3)](RETURN.md).

| $(d,M,q)$ | $K$ | Edge visibility | Largest row sum of squared visibilities |
|---|---:|---:|---:|
| $(6,1,2)$ | 4 | 0.9106836025 | 3.658689248 |
| $(10,2,2)$ | 8 | 0.9804226065 | 7.430600727 |
| $(15,1,3)$ | 9 | 0.9825180806 | 8.461367115 |
| $(21,2,3)$ | 18 | 0.9968088075 | 17.033261224 |

Across the 27 channels, including the known-pair control and nine seeded QR isometries, the largest Gram entry error was below $2.39\times10^{-15}$. The largest positive excess was below $1.07\times10^{-14}$ for the row bound and $4.45\times10^{-16}$ for the mean cycle bound. Both $K=d$ constructions gave unit visibility for every pair. All 532 signed means including controls agreed within $1.12\times10^{-16}$. The QR cases serve only as attempts to falsify the bounds.

## P36 · Which reset errors do the probes expose?

The script directly constructs the dilation with registers ordered as reset bit, spectator and waste. It checks every basis output and reads twice the $y,x$ element of each reduced output for the balanced spectator pair. The endpoint distance is half the sum of the absolute eigenvalues of the output difference from the ideal reset on the specified plus input. This tests that input only.

At $D=15$, $\theta=0.01$, both the discarded-qubit rotation and the extra flag gave a fringe of 0.9999500004 on either classical preparation. The plus input gave approximately $0.9999500004+0.0099998333i$ for the rotation and 0.9999500004 for the flag. The endpoint distances were **0.0749297073** and **0.0056144610**, respectively. The scalar phase ramp retained unit fringe modulus and gave the larger distance.

Across all nine length-angle combinations and five constructions, 45 endpoint distances agreed within $3.34\times10^{-16}$. The largest complex fringe error was below $1.01\times10^{-15}$. The script also checks the $+i$ probe on the X rotation (expected $\cos\theta$) and inspects the omitted edge separately. For the disconnected control all retained edges gave one, the omitted edge gave −1 and the endpoint distance was one. The ideal control gave one on every edge and zero distance.

On the three-bit cube, anchor word 000 and express the other seven Hermitian matrices in the basis $I,X,Y,Z$. Each of 12 edges contributes a difference of the endpoint expectations per probe. Counting singular values above $10^{-8}$ gave rank **28** for the $48\times28$ matrix with four probes and **14** for the $24\times28$ matrix with two. The smallest retained singular values were 0.3941 and 0.8417 respectively.

The checks establish consistency of these examples. General optimality, performance with noisy controls and discrimination on arbitrary entangled inputs require separate arguments or measurements.
