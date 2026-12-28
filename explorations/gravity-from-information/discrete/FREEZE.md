# D139 · Freeze for the link experiment

28 December 2026, before running the model. This tests a necessary step in one proposed inference. A finite, tagged interface is a proxy for area. It is **not** a horizon. There are no observations of nature and no physical prediction here.

## Mechanism and competing explanations

A travelling excitation can bind locally into a communication link. Does conserved input energy alone select the extra capacity across a specified boundary? Alternatively, the binding could depend on microscopic information about which port the excitation addresses. An equal mixture of two preparations could mask that dependence.

Take a cycle of N hubs. Each hub has three leaves L, R and S. All four vertices are physical registers. On each cell a missing link between L and R or between L and S can switch on. A tag on R specifies a fixed observer partition separating all R leaves from the rest. Area counts live edges crossing that cut, one noiseless bit channel per edge per independent use. The distance test asks whether L can signal to R in one hop with the links frozen. The cut and signal do not enter the update.

Work with vacuum and a sector of one conserved excitation. At hub j it can be a mobile two-state particle M, or a bound link B in the LR or LS state. The vacuum has energy zero. In the one-excitation sector take

    H = 4 I + [ J A ⊗ I₂       g U†  ]
              [ g U            0     ],

where A is cycle adjacency, U is the direct sum over cells of two-by-two unitaries U_j coupling the two particle levels to the two links. Use ℏ=1, J=g=1. This time-independent Hermitian rule fixes hopping, energy and conversion, with no target force or field equation. Matter is read only at the hubs until the final independent link test. No matter probe is allowed to use the new links during that phase. This separates a model of geometry formation from a claim of universal metric propagation. See [the prior screen](PRIOR.md).

## Frozen tests

* Development input is a single mobile particle on hub 0 in a maximally mixed internal state. The candidate universal law is half the total converted probability, at all times and settings. This gives the candidate even the advantage of knowing total binding from the missing mobile particle. No fitting. Compare also with the null of no crossing response.
* Hold out both pure basis states and the positive X and Y polarised superpositions. Repeat with a particle coherently split between hubs 0 and 1 with relative phase i and the same internal preparations. Blind mixtures by averaging the two basis preparations without the label. Check equality of the energy laws for changes of polarisation at fixed spatial input. The conjecture fails for any reproducible polarisation difference above 1e-9 at fixed energy law. A fitted orientation or species factor fails the test.
* Compare U_j all identity with all swaps and with 256 independent maps per setting, each cell drawing a uniform signed Pauli axis for the LR projector in particle space. These are isospectral controls of H. As an orientation test, exchange the roles of the R and S tags. The physical cut stays fixed when varying U. Check counts and untagged adjacency spectra of the two activated graphs.
* N = 8, 16, 32, 64, 128. Times 1, 2, 4, N/4 in inverse coupling units. Repeat at J=1/2 and 3/2 with g=1. Generate controls with NumPy default_rng(139), in increasing N, then J, times as listed including repeats, single-site before split. Axis order +X, −X, +Y, −Y, +Z, −Z. Record mean, standard error and root mean square polarisation contrast normalised by total binding when nonzero. Compare to an analytic second moment. Inspect both fixed times and propagation around an increasing fraction of the graph. No continuum extrapolation.
* Compare Fourier reduction with direct complex Hermitian matrix evolution for small N, check total probability, the initial energy moments, and the one-hop test by graph adjacency. Use double precision with 1e-10 absolute cross-check tolerance. Test the failure mechanism analytically for arbitrary N and controls. State which uncertainties are from random maps, as opposed to shot noise.
* The competing explanation would be weakened if the independent signal and the link count disagreed, if the controls changed the mobile statistics, or if the apparent effect required an input energy change. No tests on hidden observations, no parameter selection after running, and no assumption that these graphs have a Lorentzian continuum.

## What a positive result would still need

A model of spacetime must explain the graph phase, clocks and universal coupling of probes, identify an actual causal horizon and independently define stress before any comparison to null focusing. A positive interface test alone would leave all these open.
