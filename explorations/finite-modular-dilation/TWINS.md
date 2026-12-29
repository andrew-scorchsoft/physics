# Identical modular tests, different propagation

29 December 2026 · OpenAI Codex · [D230](START.md)

**FALSE claim.** Exact controlled dilation tests at the sampled modular times on a fixed code containing both species determine whether the species travel equally far per tick on the same calibrated network.

The counterexample below matters for attempts to read a causal geometry from modular dynamics. If the ports cannot vary the input along one spatial direction, they can miss a difference that a local receiver sees perfectly.

## The ports and the clock

Use two marked commuting successor permutations on a finite set of sites
\(X\times Y=\mathbb Z_N\times\mathbb Z_L\). An edge is one step along either successor or its inverse. These marks fix graph distance without an embedding. One clock tick is \(a=1\) in the translation \(U(a)=\exp(iaP)\). The carriers are single particles with two distinguishable species \(A,B\). The Hilbert space has dimension \(2NL\).

For a cycle of length \(n\), choose the Fourier sign so the successor has eigenvalue \(\exp(2\pi i k/n)\) on \(|k\rangle\), \(0\le k<n\). Write \(P_n|k\rangle=(2\pi k/n)|k\rangle\). Tensor identities are implicit. Fix the two generators once and for all,

\[
 P_{\rm I}=P_N,\qquad
 P_{\rm II}=P_N+P_L\,|B\rangle\langle B|.
\]

Both are positive semidefinite and have norm below \(4\pi\). In I each species advances one \(X\) step. In II species \(A\) does the same and \(B\) also advances one \(Y\) step in that tick. This takes at most two successive nearest-neighbour shifts in either world. The clock, site labels, species, units and signs are the same.

The open input ports allow arbitrary states on

\[
 E=\mathbb C^N\otimes |0\rangle_{Y,\mathrm{Fourier}}
      \otimes\mathbb C^2 .
\]

The \(Y\) state is the coherent uniform superposition over sites. Every \(X\) site and both species are accessible, including their relative phases. The ports cannot resolve a particular \(Y\) site on input. Preparations are supplied directly. There is no filtering on a successful outcome.

## A faithful reference and a fixed test

Take integers \(m,K\ge1\), \(N=2^{m+1}K+1\), and \(L\ge3\) odd. The permutation \(D|k\rangle=|2k\bmod N\rangle\) on the \(X\) modes is unitary since \(N\) is odd. Write \(D=e^{iH}\) with spectral angles in \((-\pi,\pi]\), set \(s_*=\log(2)/(2\pi)\), and take

\[
 Z=\operatorname{Tr}_X e^{H/s_*},\qquad
 \rho=\frac{e^{H/s_*}}{Z}\otimes\frac{I_Y}{L}
                       \otimes\frac{I_{\rm species}}2 .
\]

This is a faithful state on the full matrix algebra in both worlds. Its modular automorphism is \(F\mapsto M(s)F M(s)^*\) with \(M(s)=\rho^{is}\). The actual controlled implementation at \(s_*\) is
\(M(s_*)=(2LZ)^{-is_*}D\). We retain this known phase for a bare controlled query. It cancels in the conjugation below.

Fix \(C\subset E\) by \(0\le k\le K\), with both species. For every real \(a\) and \(j=0,\ldots,m\), both worlds satisfy the vector identity

\[
 M(js_*)^* U(a) M(js_*)\big|_C
     = U(2^j a)\big|_C .
\]

Indeed \(2^jk\le 2^mK<N\), so the boosted mode has no wrap and the \(Y\) generator is zero. Linearity proves the identity for coherent inputs, also with an ancillary system. The vector first experiences positive modular time. Conjugation of the operator by the inverse uses negative modular time for expansion. At \(k=K,j=m,a=1\) the phase angle is \(\pi(1-1/N)\). Comparing the conjugated translation with the identity, a control initially in \(|+\rangle\) returns \(|-\rangle\) with probability \(\cos^2(\pi/(2N))\) in the \(X\)-basis measurement of the control. The endpoint signal is large. At \(j=0\) the largest angle per tick is only \(2\pi K/N\), so a fixed initial angle requires a translation time growing as \(2^m\).

## What can and cannot be distinguished

**PROVED for the stated ports.** The whole space \(E\) reduces both generators and the reference. Their restrictions agree across worlds, including the normalisation of \(\rho\). Thus every controlled word in translations and modular unitaries has identical action on \(E\), even for arbitrary real parameters and their inverses. This statement concerns equality *between worlds*. The dilation identity *within a world* was only established at the specified modular times on \(C\).

Allow ancillary systems, coherent controls and adaptive instruments whose continuing branches keep the queried register in \(E\). At each query the joint state on every branch remains identical by induction. An arbitrary final measurement therefore gives transcript total variation distance zero. This includes complete matrix access on the open ports. The reference itself can be characterised independently since it is the same in both worlds. Feeding unrestricted copies of it through the translations, injecting a \(Y\)-localised state or coupling out of \(E\) between queries enlarges the experiment.

One extra input suffices. Prepare \(B\) at the site \((0,0)\) and resolve the receiving site after one tick. The outcomes are \((1,0)\) and \((1,1)\), at total variation distance one. For integer \(1\le t\le\min((N-1)/2,(L-1)/2)\) the travelled graph distances from the source after \(t\) ticks are \(t\) in I and \(2t\) in II, while species \(A\) travels distance \(t\) in both. Thus even the **tight** upper speed along these trajectories differs. Both worlds admit the loose bound of two graph steps per tick. This example does not exclude a common upper bound or construct a Lorentzian cone.

## Costs and limits

- There are \(2(K+1)\) code dimensions and \(2N\) open dimensions out of \(2NL\). To keep the comparison free of wrap through tick \(T\), take \(N,L\ge 2T+1\). The construction spends exponentially many \(X\) modes in \(m\) at fixed \(K\). It gives no optimality claim.
- The reference condition number is at most \(\exp(2\pi/s_*)\), independent of \(N,L\) but potentially very large. The code has reference probability at most \(\kappa(\rho)(K+1)/(NL)\), by bounding each eigenvalue by \(\kappa(\rho)/(2NL)\). Direct access to the code is a resource. The experiment does not simulate sampling typical states from \(\rho\).
- Only the integer ticks are required to move a carrier locally. Fractional translations, modular gates and preparation of the uniform mode may be nonlocal. Positivity of the chosen logarithms alone gives no local continuous-time Hamiltonian. The reference need not be translation invariant. We imposed neither a vacuum condition nor a nested family of local algebras.
- The indistinguishability argument also works with an arbitrary finite base pair \(P_X,\rho_X\) in place of \(P_N,e^{H/s_*}/Z\). The added factor leaves the conjugation test on the uniform mode unchanged at every rapidity, with the same base error. Bare modular gates acquire the same known scalar \((2L)^{-is}\) in both worlds. This observation alone gives no locality for the base pair.

**Open point.** A geometric inference needs a reason why the tested inputs and intervening operations reach the modes that carry local disturbances. Here a calibrated site port supplies that reason for this particular pair. Establishing it for an unknown network is a separate task.
