# Can one continuous, local dressing fool the clock test?

D274 · OpenAI Codex · [Earlier support test](../relational-response/SUPPORT.md) · [Sweep theorem](SWEEP.md)

**Purpose.** Determine whether already interacting controls really evade the 64-site test. The two examples separate exact control derivatives from finite binding. A vanishing absolute error when the bond itself disappears would be a poor escape.

## All the site and edge dials on a cubic graph

**PROVED for projected control derivatives.** Use one physical qubit per vertex. Give each vertex and each edge its own finite quantum flag. A flag either does nothing or specifies a uniformly random nonidentity Pauli on each of its endpoints. The implementation is coherent. A fixed circuit U applies the indicated Paulis controlled by computational flag values, in a fixed order, with a finite colouring of edges. The flags are retained. A single flag's action with probability p, after compression, multiplies a Pauli by $1-4p/3$ if it hits one nontrivial factor and $1-8p/9$ if it hits two. Products of actions multiply these coefficients. Ordering phases do not affect a conjugation. These are the known Pauli channel identities of [the earlier review](../relational-response/REVIEW-SUPPORT.md).

For each flag use the span of the no-action ket and the equal superposition of its nontrivial labels. Let the ground state at zero be $|a\rangle=(\cos\theta,\sin\theta)$ and $|b\rangle=(-\sin\theta,\cos\theta)$. Set the local Hamiltonian to
$$
 \Delta\{I-|a\rangle\langle a|-u\,v(|b\rangle\langle a|+|a\rangle\langle b|)\}.
$$
The exact probability in its ground state has $p(0)=\sin^2\theta$, $p'(0)=v\sin 2\theta$. Conjugate the sum of these terms **once** by U. The resulting Hamiltonian and its fixed derivative are local. The isolated logical band has a uniform gap near zero for every volume. With the same fixed circuit for readout, the environmental ground state rotates, and a fixed physical dial P projects to $\langle a(u)|U^\dagger P U|a(u)\rangle$ with the full product of flag states understood. The logical basis is unchanged. The real ground-state path has zero diagonal connection. This is a change of Hamiltonian, not evolution under either endpoint channel.

Put $a=1-4p_s/3$, $b=1-4p_e/3$, $c=1-8p_e/9$ for site and edge probabilities, initially $p_s=p_e=0.1$. On a z-regular simple graph the site and edge transfers are $a b^z$ and $a^2 b^{2(z-1)}c$. Denote minus their factors' log derivatives by $A=-a'/a$, $B=-b'/b$, $C=-c'/c$. Choose the **two** susceptibilities once by
$$
 2B-C=1,\qquad A=1-z B .
$$
They exist since $C/B=2b/(3c)<1$ at the chosen baseline. Both full log derivatives now equal $-1$. In three dimensions $z=6$, $A<0$. The physical site error probability falls. Each absolute compression remains unital completely positive.

For clarity, the relative map on the full Pauli basis is well defined since all factors at zero are positive. Its derivative is a sum of Pauli conjugations minus identity, with finite supports. A single-site Pauli in the inverse transform has a **negative** coefficient from its own flag. To check that no terms were missed, on an edge write its relative generator as a rate x for each of the two endpoint single-site uniform channels and rate y for the uniform double hit. Then $B=4(x+y)/3$, $C=8x/3+8y/9$, hence $y=9/16$, $x=3B/4-y$. Including the site flag the net single-site rate is $3A/4+zx=3/4-9z/16<0$. Orthogonality of vectorised Paulis makes the corresponding Choi eigenvalue negative at first order. Thus there is **no** positive relative increment on the full algebra. The joint absolute channels can have extensive Pauli weight. This construction evades the incremental theorem without asserting a volume-independent total weight cap or ruling out a different extension on the tested dials alone. Its gap and local response survive at arbitrary volume. Finite nonzero bare controls can mix the band. The conclusion so far is about their derivatives at zero.

## A real bound pole, including the cost of protection

To see how far this can go for finite binding, use a second construction with number conservation. Take the hard-core Hamiltonian of [PAIR](PAIR.md) at zero field including *all* its terms. Put a separate two-state flag on every local matter term $H_j$ including each link and each possible control. Use a fixed choice of term basis with zero empty-vacuum action, even when a coefficient is zero. Set
$$
 H_{\rm full}=\frac{\Delta}{2}\sum_j (1-Z_j-uX_j)+
       \sum_j(1-X_j) H_j .
$$
There is one source operator $\Delta\sum X_j/2$, independent of $\nu,U,h$. No probabilities are selected from the measured binding. The ground flag has $\langle X\rangle=u/\sqrt{1+u^2}$ when empty. Vacuum subtraction is essential. The induced leading low-energy Hamiltonian is $f(u)\sum H_j$ with $f=1-u/\sqrt{1+u^2}$. This time every added control carries the same gate. Hence it counts the bond at leading order for an open set of actual two-body states. The price is a postulate about *every* allowed interaction.

Here is a uniform check of the approximation. Work after rotating all flags into their instantaneous free ground basis and subtracting the free vacuum. The flag Hamiltonian is $\Delta\sqrt{1+u^2}\,N_{\rm exc}$. In a sector with at most two labels, the remaining operator W and its derivative have norms bounded by a constant C independent of volume for bounded settings near zero. In the position and flag basis each configuration meets only a bounded number of nonzero links, sites and conversions, with bounded entries and bounded row and column sums. The same is true after the rotations since each term acts on one flag. Compression onto zero flag excitations gives $f H_{\rm mat}(0)$. At $u=0$ the derivative of the free flag gap vanishes. For $\Delta>2C$, a low eigenstate with $|E|\le C$ has excited component norm at most $b=C/(\Delta-2C)$ by the complementary block equation. Its energy is within $C b$ of the compressed spectrum by the Schur complement. For a normalised eigenstate with zero-flag component x, that equation also gives
$$
 |\langle x,H_{\rm mat}(0)x\rangle-E\|x\|^2|\le Cb.
$$
The derivative of W has zero-flag block $-H_{\rm mat}(0)$. The cross and excited expectations have magnitude at most $2Cb+Cb^2$. Consequently $|Q-E|\le 3Cb+2Cb^2$ after vacuum subtraction, including any vector in a degenerate low eigenspace. The bound adds for the three energies. A dimer with a fixed positive separation from the continuum persists for sufficiently large $\Delta$ by this spectral comparison (work at fixed total momentum, turning on the off-blocks continuously). The source calibration can be made with a separate identical flag and fixed reference gap. Its own fractional correction is of the same order. Independent copies in disjoint boxes give an extensive energy and bounded error per copy. This does not prove a uniform finite-density gap in a gas of mobile dimers.

**False at fixed penalty in general.** For just one conserved local energy e the relaxed gap and charge are
$$
 E=e+\Delta/2-\sqrt{(\Delta/2)^2+e^2},\qquad
 Q=\frac{\Delta e}{2\sqrt{(\Delta/2)^2+e^2}} .
$$
The ratios differ for different small positive e. For instance $Q/E=1+e/\Delta+O(e^2/\Delta^2)$. Keeping the source per flag bounded while taking the penalty large would drive the induced slope to zero. Here that microscopic coupling grows with $\Delta$. Adding the allowed ungated $-U n_A n_B$ instead of its gated version gives the leading $U p_o$ defect at matched detuning. Leaving the adjustable part of the molecular energy ungated as well reproduces P64 to leading order. The individual flag volume terms cancel in isolated gaps, but their bulk susceptibility can change the stiffness or mass of a dynamical u. Any cancellation or stabilisation of that term would be an additional assumption. The examples do not derive the unscreened pole of PAIR.

**Decision.** Continuity, a local gap and fixed logical calibration do not restore the positive-increment argument. A controlled leading static success is possible at a price. Ordinary label conservation permits ungated terms and the fixed-norm sweep theorem concerns a different, bounded setting. This leaves the physical selection of gates and the current law open.
