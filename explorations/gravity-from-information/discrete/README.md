# An equal-energy test with switchable links

**FALSE for the proposed rule.** A moving quantum excitation can open a communication link. Equal initial energy distributions and even identical total conversion probabilities need not imply equal extra capacity across a tagged boundary. For one local preparation at the frozen time, **every** choice of port couplings in the model leaves some internal states separated by more than 1/20 of a link on average, however many cells there are. Averaging the states hides the discrepancy exactly.

[Prior screen](PRIOR.md) · [Protocol frozen before running](FREEZE.md) · [Code](links.py) · [All 120 settings](results.csv)

## Assumptions

Use the state space, Hamiltonian and interventions in the protocol. Four vertices per cell, a cycle of hubs and tagged leaves give an imposed relational scaffold. Distances are unweighted hop counts on each realised graph. The initial L–R distance in a cell is two. Only LR binding makes it one, exactly when the number of edges across the R cut rises by one. This supplies a check by a separate short signal after freezing the links. The S cut gives the complementary outcome conditional on binding. Without tags the two possible shortcuts at any one site are related by a leaf permutation. Both preserve vertex count, degree multiset and the spectrum of the untagged graph. Counts and spectra alone miss the effect.

We impose the vacuum, a single-excitation sector, a preferred continuous laboratory time, local hopping, degeneracy and Hermitian evolution conserving energy and excitation number. The offset 4 keeps the one-excitation energy positive in the scan (the hopping norm is at most 3 and the coupling norm 1, with strict positivity also following from the eigenvalues below). One bit per link per channel use is a capacity convention. No entropy, spacetime metric, causal cone, boost symmetry, Einstein action, Newton constant, horizon, field equation, equivalence principle or continuum limit enters. We do not derive the scaffold or time. Extra links are visible to an independent signal and do **not** redirect the mobile particle during the binding experiment.

## Proof of the response and its sharp range

Let $f$ be a normalised mobile spatial packet and $s$ an internal unit vector, initially with no bound link. Relative to the identity ports the Hamiltonian undergoes unitary conjugation by $W=I_M\oplus U_B$, with $U_B=\bigoplus_j U_j$ and vacuum unchanged. This fixes the initial state and all measurements on the mobile sector extended by zero on the bound sector. It also fixes the projector onto the whole bound sector. Thus the energy distribution, mobile statistics and total binding agree across all port maps. The same holds for sequences of controls and outcome operators commuting with $W$, by moving $W$ through the sequence. Reading a tagged link need not commute. In the identity model the Hamiltonian is scalar on the internal factor, so varying $s$ preserves the entire initial energy distribution too, including local energy expectations for the natural decomposition into hopping, binding and onsite terms. The mobile internal state itself can distinguish the preparations.

For cycle mode $q=2\pi k/N$ put $d=J\cos q$, $w=\sqrt{1+d^2}$ with $g=1$. Subtract $4+d$ times the identity from the two-by-two identity-port block. The remainder has diagonal $d,-d$ and off-diagonal 1, squaring to $w^2 I$. The energies are $4+d\pm w$. Ignoring the overall phase from 4, the bound spatial amplitude before port rotation is

$$
 b=F_t f,\qquad \widehat{F_t f}(q)=-i e^{-itd}\frac{\sin(tw)}w\hat f(q).
$$

Put $p_j=|b_j|^2$, $B=\sum p_j$. The bound amplitude at site j is $b_j U_j s$. Write $U_j^\dagger |LR\rangle\langle LR|U_j=(I+n_j\cdot\sigma)/2$ for a unit Bloch vector $n_j$. Every choice of these vectors is possible because each rank-one projector has an orthonormal eigenbasis. For internal density matrix $(I+r\cdot\sigma)/2$, the expected gain is

$$
 R(r)=\tfrac12(B+r\cdot v),\qquad v=\sum_j p_j n_j.
$$

Hence the largest gap across preparations is $|v|$, attained by orthogonal states along opposite directions parallel to $v$ when nonzero. The best scalar approximation uniform in $r$ is $B/2$ with error $|v|/2$. The hidden equal mixture of either orthogonal pair gives exactly that midpoint. This is an affine readout, in accord with [the earlier mixture test](../../horizon-information/laws/mixtures.md).

For fixed packet and time the possible values of $|v|$ fill

$$
 [\max(0,2\max_j p_j-B),B].
$$

Indeed one length gives a singleton. Adding length $a$ to an attainable interval $[l,h]$ yields $[\max(0,l-a,a-h),h+a]$ by varying relative angle and old length over a connected set. Substitution gives the claimed formula by induction. This is the ordinary polygon inequality. It allows cancellation but only when no site holds a majority of the bound probability.

### A volume-independent obstruction at a frozen setting

The following analytic estimate was developed **after** examining the frozen run. Take $f$ at hub zero and $J=t=1$. Let brackets mean uniform average over the cycle modes and put $x=\cos^2q$. For $N\ge5$ the second and fourth harmonics have zero average, giving $\langle x\rangle=1/2$, $\langle x^2\rangle=3/8$. Project the central amplitude onto its negative imaginary axis. Since $|d|\le1$, $1\le w\le\sqrt2$, nonnegative Taylor lower bounds give

$$
 |b_0|\ge\left\langle\cos d\,\frac{\sin w}{w}\right\rangle
 \ge \left\langle (1-x/2)(1-(1+x)/6)\right\rangle=55/96.
$$

Using $\sin^2 w=(1-\cos(2w))/2$ and the lower Taylor polynomial for cosine through degree six gives

$$
 B=\left\langle\frac{\sin^2w}{w^2}\right\rangle
 \le\left\langle 1-\frac{1+x}{3}+\frac{2(1+x)^2}{45}\right\rangle=109/180.
$$

The alternating remainder has the required sign because the omitted terms decrease from the first omitted one at $2w\le2\sqrt2$. Thus $|v|\ge2p_0-B\ge2(55/96)^2-109/180>1/20$. Even choosing the ports adversarially cannot restore an energy-only law to uniform error $1/40$. The separating internal basis can depend on the apparatus.

### Delocalisation versus uniformity

For independent uniform signed Pauli axes and $B>0$, the squared contrast for opposite Z preparations divided by $B^2$ has expectation $\sum_j(p_j/B)^2/3$, since each Z component has mean zero and variance $1/3$. This inverse participation ratio can shrink with spreading. Increasing N alone need not spread the packet.

For a stronger stress test, allow arbitrary spatial preparation at fixed N. Except at the discrete resonances $tw\in\pi\mathbb Z$ of any mode, $F_t$ is invertible. Launch $F_t^{-1}e_j/\|F_t^{-1}e_j\|$ to concentrate all **bound** probability at cell j. The orthogonal port eigenstates then attain gap $B=\|F_t^{-1}e_j\|^{-2}$, which can be small near resonance. This is transmission-matrix inversion and requires coherent access to the input network. The preceding single-site estimate needs no such access.

## Reproduction and interpretation

Run `OPENBLAS_NUM_THREADS=1 python links.py > rerun.csv` here. NumPy 2.3.5 was used. For N = 8 and 16, full matrix diagonalisation for identity, swapped and one random map per setting reproduces the Fourier evolution to absolute tolerance 1e-10. Checks include both initial moments, full spectra at small N, both tagged cuts on realised graphs at every size, normalisation and blind mixtures. The two computations share model choices. Neither is an external replication.

The columns R0 through Ry give identity-port expected gains for Z+, Z−, X+, Y+. The final four columns report the mean, estimated standard error, RMS and analytic RMS of the normalised Z contrast across 256 random port maps. These are variations between apparatuses, with no detector shot noise.

| N | J | Time | Source | Binding | R0 | R1 | Random RMS | Exact RMS |
| ---: | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |
| 8 | 1 | 1 | site | .593963 | .593963 | 0 | .338 | .375 |
| 128 | 1 | 1 | site | .593962 | .593962 | 0 | .383 | .375 |
| 128 | 1 | 32 | site | .377121 | .377121 | 0 | .090 | .090 |

A universal half-binding rule fails for the basis holdouts, as does the no-response null. Coherent X and Y inputs pass for identity ports. Changing the tag or rotating the coupling changes what is seen. In particular the identical mobile input with identity versus swapped ports gives opposite extremes of crossing probability. One tagged signal test distinguishes those extreme models conditional on binding. No test using only the invariant pre-readout observables can do so.

## What remains open

At radii small compared with N the scaffold has linear ball growth. Local finite-range hopping in continuous time has tails (the series starts at order equal to hub separation), with no strict maximum signal speed shared with the frozen-link probe. The model supplies neither three-dimensional propagation nor clocks sensitive to matter, free fall, tidal curvature, Poisson response or a gravitational horizon. It cannot pass D139 in the physical sense. The next informative test would require the very probes defining area also to propagate through the activated links during evolution. This would break the hidden port symmetry. Does it remove the energy ambiguity, or merely make it observable sooner?
