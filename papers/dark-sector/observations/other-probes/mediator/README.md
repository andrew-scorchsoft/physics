# What entangled gravitational probes would establish

Suppose two initially independent probes, $A,B$, finish in a verified maximally entangled state. Could one infer that the dark matter or other external source was entangled before the probes arrived? Two physically different information flows give precisely the same probe density matrix, even with ideal tomography.

## Two histories with the same final probes

1. **A shared dynamical mediator creates entanglement.** Couple $A$ and $B$ in turn to a single initially independent oscillator with $[X,P]=i$. Writing $Z_A,Z_B$ for the probe Pauli operators, the closed sequence is
   $$
   e^{igZ_AX}e^{ihZ_BP}e^{-igZ_AX}e^{-ihZ_BP}
   =e^{-igh Z_AZ_B}\otimes I_M .
   $$
   The first commutator commutes with all four generators, so the identity is exact. The probes begin in $|++\rangle$ and finish with concurrence $|\sin(2gh)|$. At $gh=\pi/4$ they are maximally entangled. The oscillator can begin thermal and returns to its initial state. Any external source can remain in an independent product state throughout. This is a channel counterexample, without a gravitational implementation assumed. A real electromagnetic analogue is the geometric two-ion gate of [Leibfried et al. (2003)](https://doi.org/10.1038/nature01492).
2. **Two local channels transfer existing source entanglement.** Prepare $S_A,S_B$ in the same maximally entangled state. Apply $\mathrm{SWAP}_{A,S_A}$ and $\mathrm{SWAP}_{B,S_B}$ independently. The probes finish in the very same state as above. Here, the initial correlation belonged to the source. No measurement of the outgoing probes alone distinguishes these two preparations.

The program verifies the closed-loop identity on every basis state of an eight-level Weyl mediator, with residual $3.2\times10^{-16}$, and checks equality of the two final probe density matrices. The negative partial transpose has negativity $1/2$ in both histories.

Bose et al. and Marletto and Vedral developed gravitational mediation proposals under assumptions about local interactions. The precise scope of a conclusion about gravity has been debated when the matter fields or channels transmit quantum information. The two-history argument requires no resolution of that debate. It concerns attribution to a pre-existing external source. [Bose et al. (2017)](https://doi.org/10.1103/PhysRevLett.119.240401) · [Marletto and Vedral (2017)](https://doi.org/10.1103/PhysRevLett.119.240402) · [Aziz and Howl (2025)](https://doi.org/10.1038/s41586-025-09595-7) · [Alternative analysis (2026)](https://doi.org/10.1088/1361-6382/ae6f62).

## Even an entangled source can be invisible to phase-only probes

Consider one phase interaction per probe,
$$
 U=e^{-iZ_AF_A}e^{-i Z_BF_B},\qquad [F_A,F_B]=0,
$$
where the $F$'s are the two sensed source observables. Their joint spectral measure gives a probability $p(f_A,f_B)$ in any possible initial source state. Tracing the source leaves a mixture of $e^{-if_AZ_A}\rho_Ae^{if_AZ_A}\otimes e^{-if_BZ_B}\rho_Be^{if_BZ_B}$ with precisely those probabilities. Even a Bell-pair source gives separable outgoing probes. Complete dephasing of that source in the sampled basis changes no probe measurement. The script checks this explicitly for phase-controlled Pauli gates. An interaction sequence that accesses noncommuting local observables, or a different detector Hamiltonian and time ordering, can change this conclusion.

For a positive source test, prepare independent probes and local ancillary systems, define the two source subsystems, and demonstrate that the readouts arise solely from local transfer channels or other separability-preserving operations across the split. If the implemented source-to-probe channel lies within $\epsilon=\tfrac12\|\mathcal E-\mathcal E_{\rm sep}\|_\diamond$ of a certified separability-preserving channel, every separable source gives Bell fidelity at most $1/2+\epsilon$. The proof combines the $1/2$ maximum overlap of a separable state with a Bell state with the trace-distance bound on a measurement probability. A lower confidence bound above that threshold would certify source entanglement under the calibrated model. The criterion assumes unconditional data or an explicitly calibrated heralded instrument with its successes accounted for.

A spacelike-separated harvesting protocol can exclude signalling between compact interaction regions, though shared fields, detector preparation and detector control paths still require independent characterisation. Harvesting from an apparatus or field vacuum would also be possible without a dark-matter source. Identifying dark matter additionally requires source-selective coupling or a quantitative bound on all other shared quantum resources. These distinctions matter especially for long-duration, short-baseline gravity experiments. [Pozas-Kerstjens and Martín-Martínez (2015)](https://doi.org/10.1103/PhysRevD.92.064042) · [Effective communication and field correlations (2024)](https://doi.org/10.1103/PhysRevD.110.025016).

## A measured external phase and an estimated two-probe phase

Asenbaum et al. measured a differential atom-interferometer phase of about one radian with an 84 kg lead source. Their experiment used clouds of ultracold rubidium. A prescribed potential produces one-body phases $a_i+b_j$ for joint probe paths $(i,j)$. These cancel exactly in the entangling combination $\delta=\phi_{00}+\phi_{11}-\phi_{01}-\phi_{10}$. Correlated classical potentials only mix products of such local unitaries. The measured external phase by itself therefore supplies no evidence for entangled probes. [Asenbaum et al. (2017), Figs. 1 and 3](https://doi.org/10.1103/PhysRevLett.118.183602).

For an order-of-magnitude scale, take one $^{87}$Rb atom per interferometer, use the published Fig. 1 typical centre baseline $D=0.20$ m, arm separation reaching $s_{\max}=0.12$ m and mirror time $T=0.70$ s. Approximate both splittings by matched triangles and keep their centres at fixed comoving separation. This calculation models an idealised pair, without collective cloud enhancement, finite pulse durations or environmental forces. The lead measurement used a separate geometry. For free-space Newtonian gravity the two same-side distances are $D$ and the other two are $D\pm s(t)$. Taking $\phi_{ij}=Gm^2\int dt/(\hbar r_{ij})$,
$$
 |\delta|=\frac{4Gm^2 T}{\hbar}\left[\frac{\operatorname{arctanh}(s_{\max}/D)}{s_{\max}}-\frac{1}{D}\right]
 =2.865\times10^{-26}\ {\rm rad}.
$$
The ideal pure-state concurrence from $|++\rangle$ equals $|\sin(\delta/2)|=1.432\times10^{-26}$. Direct integration agrees to $2.0\times10^{-15}$ relative. The one-radian external phase and the mutual phase correspond to different observables.

For comparison, hold two $10^{-14}$ kg masses at $D=450\,\mu$m with $s=250\,\mu$m for 2.5 s, following representative proposal parameters of Bose et al. The static hold alone gives $|\delta|=0.31393$ rad and ideal concurrence $0.15632$. The closest branches are $200\,\mu$m apart, giving a light crossing time of $0.667$ ps, far shorter than the hold. This time ordering allows mediation; a genuinely spacelike harvesting protocol has different requirements. No claim of an experimental two-probe detection or a dark-sector coupling follows from these estimates. [Bose et al. (2017)](https://doi.org/10.1103/PhysRevLett.119.240401).

## Reproduction

Run `python mediator.py` using Python 3 and NumPy. The script writes `mediator-results.json`. Every input, finite-dimensional operator and trajectory used in the calculation appears in the script. The finite Weyl check avoids using a truncated oscillator to approximate the canonical commutator.
