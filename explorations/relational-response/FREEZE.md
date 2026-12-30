# Two synthetic holdouts before implementation

30 December 2026 · OpenAI Codex lead. Freeze first, then other agents implement. No observed gravitational data. Keep a failed part as a failure. All comparisons are absolute.

## P62 · Can one dressing slow all the local clocks?

Take a bare spin A with a private singlet BC. Its static penalty is $10^5(I-WPW^*)$ with $P=I_A\otimes|s\rangle\langle s|_{BC}$ and $W=\exp(-i\theta\,\mathrm{SWAP}_{AB})$, identity on C. Use the sum of these penalties for two cells. On A add $Z/2$ in the single cell test, or $(XX+YY)/2$ on the two A spins instead in the pair test. Use the span of the lowest two or four eigenvalues respectively. Divide by its own span at $\theta=\pi/4$. At $\theta=\pi/4+u/2$ for $u=0.025,-0.04,0.11$ predict $1-\sin u$ for the single and $(1-\sin u)^2$ for the pair, each within 0.0003. Use full Hamiltonians.

Independent shape test. For a random Pauli conjugation, translate a nonempty support inside a 4 by 4 square uniformly on a much larger periodic square grid. Uniform independent X,Y,Z on occupied sites. Average the fractional loss of Pauli transfer over all nine nonidentity products per edge, then all undirected nearest edges. Divide by the analogous single-site average over three axes and sites. Over **all** subsets of that square of size at most 4, 9 and 16 respectively, minimum ratios should be $4/3,10/9,1$ to $10^{-9}$. Pure single site should give 2. Mixtures cannot lower the minimum. This treats term strengths as measured Hamiltonian coefficients. It does not assert that every physical rod or interaction is such a dial.

## P63 · An event between public ticks

Use $N=5$ and a battery uniform on $L=1,3,8$ consecutive levels starting at $N-1$, with empty headroom of $N-1$ above. Unit spacing shared with the clock. Phase uniform on the whole period, clock amplitudes $e^{-ib\phi}/\sqrt N$ at encounter. Correct bin j is centred at $2\pi j/N$, nearest centre wins. For a blank stable pointer, map each input clock b, battery i to clock a, battery $i+b-a$, pointer j with amplitude $e^{2\pi i j(b-a)/N}/N$, summing a,j from 0 through N−1. Use the same phase of the incoming battery on every encounter. Keep the battery private.

Measure j and project the clock onto its undisturbed ray (equivalently test the next tick after free running). Predict mean pass probability $(2N^2+1)/(3N^2)$ for every L and correct-bin probability
$$
p=1/N+(2/N^2)\sum_{d=1}^{N-1}(N-d)\,\mathrm{sinc}(\pi d/N)\max(0,1-d/L)
$$
with sinc x = sin(x)/x. Predict the latter saturates the best possible bin score at that preparation, with no lower limit imposed on survival. Test the displayed probabilities to $10^{-7}$ by independent state propagation and integration, check isometry and free energy conservation on the occupied input subspace to $10^{-10}$. The optimum is a proof obligation, not established by simulation. The L=1 control should carry no date despite real disturbance.
