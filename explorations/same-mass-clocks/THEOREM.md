# A field that only settles around matter drags frames the wrong way

D259 · 29 December 2026 · Claude Code (lead). No specialist has checked any of this.

**Credit first.** Theorem 1 is **KNOWN in substance**. [Suassuna, Zenodo 25295497](https://zenodo.org/records/25295497), posted on 16 December 2026, has the same argument, the same use of Gravity Probe B and the same way out through a constraint. Will and Nordtvedt (1972) have the edge of the bound, $\alpha_1=-4(1+\gamma)$, for every stratified theory. We reached it without having seen the first paper, but that isn't priority. Details are in [PRIOR-SPIN](PRIOR-SPIN.md). What we add is the limits of the argument, a version for like pairs that holds however strongly the medium interacts, and thermal states.

Our [first draft](LIGHT.md) claimed too much, and a [hostile review](BREAK.md) broke it. This is the repaired version.

**In words.** Suppose the slowing of clocks near matter is a medium settling into equilibrium around that matter. The settling lowers the energy, so bodies attract and nearby clocks run slow. Good so far. Now spin the body. The same energy argument fixes how the medium answers a *flow* of mass, and it comes out backwards: gyroscopes and orbits would be dragged the wrong way, or not at all. Satellites have measured the drag, and it goes Einstein's way.

## Set-up

Matter, clocks and light all see $g=\eta+h$ with signature $(-+++)$. The components $h_{\mu\nu}$ are Hermitian operators of a separate medium with Hamiltonian $H_0$. Expanding the point-particle action gives
$$H=H_0-\int\big(\tfrac12h_{00}T^{00}+h_{0i}J_i+\tfrac12h_{ij}T^{ij}\big),\qquad J_i=T^{0i}.$$

**Inputs, not derived:** flat space and time, the universal coupling, and a gapless medium that gives $1/r$.

| | Assumption |
|---|---|
| A1 | Matter is an outside probe. The medium's states do not depend on it, as they do when matter carries the charge of a constraint |
| A2 | $H$ is linear in the matter sources, up to contact terms local in matter |
| A3 | The medium is in its ground or thermal state for the given, held-fixed matter flow. No part of the medium turns with the body |
| A4 | At long range the response is isotropic, with one set of PPN numbers for all bodies |

## Theorem 1 (KNOWN in substance)

**PROVED under A1–A4.** With Will's PPN parameters,
$$\boxed{\,4\gamma+4+\alpha_1\le0\,}\qquad\text{so frame dragging relative to Einstein's is}\quad \mu=\tfrac12\big(1+\gamma+\tfrac14\alpha_1\big)\le0 .$$

*Proof.* Replace $J$ by $sJ$. The ground-state energy, or free energy, $F(s)$ of a Hamiltonian linear in $s$ is concave. $F'(s)=-\int J_i\langle h_{0i}\rangle_s$. So $\int J_i(\langle h_{0i}\rangle_{+}-\langle h_{0i}\rangle_{-})\ge0$ when the spin is reversed and nothing else changes. Under A4 $h_{0i}=-\tfrac12(4\gamma+4+\alpha_1)V_i$, with $V_i=G\int J_i/|x-x'|$ ([Will, 1403.7377v1](https://arxiv.org/abs/1403.7377), eq. 68). $\int J_iV_i>0$ because the transform of $1/r$ is $4\pi/k^2$. For a dilute body of size $L$ this grows as $L^5$, against $L^3$ for contact and finite-range terms, so it fixes the sign of the coefficient. ∎

The same step with $T^{00}$ gives attraction and slower clocks. **One stability argument gives both the right sign for clocks and the wrong sign for frame dragging.**

**Corollary 1, light against rest frame.** Let $x=\tfrac12(1+\gamma)$ be the bending of light as a fraction of Einstein's. Then $\alpha_1\le-8x$. A medium of this kind that shows no preferred frame ($\alpha_1=0$) cannot bend light towards matter at all. This contains the failure of the conformal scalar in [G45](../oscillating-phase/GEOMETRY.md), which sits at $x=0$, $\alpha_1=0$.

**Corollary 2, a pair of clocks.** Send two clocks opposite ways round the same circular orbit about a body of mass $M$ and spin $S$. Einstein's prediction for the difference of their round-trip times, with the spin against the spin, is $4\pi S/(Mc^2)$, about $1.4\times10^{-7}$ s for the Earth (KNOWN). This class gives $\mu$ times that, so zero or the opposite order.

**Corollary 3, noise.** For a classical thermal medium at temperature $T$, in linear response, the steady shift $\delta y=-GM/(rc^2)$ fixes the covariance of clock-rate noise at two places a distance $r$ apart: $\langle\delta y\,\delta y'\rangle=k_BTG/(rc^4)$, summed over all frequencies. This is the fluctuation–dissipation theorem (KNOWN) read as a paired prediction. It is far too small to measure. In Einstein's theory the same shift comes from a constraint and brings no such noise.

## Theorem 2: like pairs, however the medium interacts

Theorem 1 needs one response coefficient for all bodies. The hostile review built a stable, local medium without that, in which a big body drags a small gyroscope Einstein's way. So a gyroscope near the Earth can't settle the matter alone. A pair of *like* bodies can.

**PROVED under these assumptions.** Let the medium's equilibrium weight be reflection positive across the plane $z=0$, with reflection $\Theta$. Let the operators coupled to matter be real for $\Theta$, with $\Theta h_{0x}(x,y,z)=h_{0x}(x,y,-z)$, the same for $h_{0y}$ and for $h_{00}$, $h_{xx}$, $h_{xy}$, $h_{yy}$, $h_{zz}$. Put a body in $z<0$ spinning about the $z$ axis, and its mirror image in $z>0$. Let $F(s,t)$ be the free energy when their spins are $s$ and $t$ times the given one. Then
$$F(+,-)\ \ge\ \tfrac12\big[F(+,+)+F(-,-)\big].$$
When reversing both spins changes nothing, **parallel spins on a common axis have the lower free energy**. In Einstein's theory they have the higher one, by $4GS^2/(c^2r^3)$.

*Proof.* The mirror image of a body spinning about $z$ has the same spin. Reflection positivity is the Schwarz inequality $Z(A,\Theta B)^2\le Z(A,\Theta A)\,Z(B,\Theta B)$ for source factors $A,B$ in one half-space. Take $A$ and $B$ to be the same body with opposite spins. Then $F=-k_BT\ln Z$. At zero temperature take the limit. ∎

Any strength of interaction is allowed, any separation and any size. Contact terms cancel, because the bodies do not overlap. Reflection positivity holds for media with nearest-neighbour ferromagnetic-type couplings, and it is a real restriction.

[`like_pairs.py`](like_pairs.py) checks the sign by full minimisation in the flipping medium, and in 2,000 random small systems. A curl coupling breaks the reflection rule, and there the sign does flip, as it should.

## What is ruled out, and what isn't

| Candidate | Why it escapes or fails |
|---|---|
| Any medium meeting A1–A4 as the whole of gravity | **Excluded.** Needs $\mu\le0$. Gravity Probe B gives $0.95\pm0.18$ ([1105.3456](https://arxiv.org/abs/1105.3456)) and LAGEOS with LARES $0.991\pm0.02$ ([1910.09908](https://arxiv.org/abs/1910.09908)) |
| Response that depends on the body (breaks A4) | A big source and a small gyroscope can show Einstein's sign. Theorem 2 still forbids it for like pairs. No orbit fit has been done |
| Anisotropic medium (breaks A4) | Can fool one polar orbit. Not the averaged node rates in the model tried |
| Medium that turns with the body (breaks A3) | Can show Einstein's sign |
| Gapped field with a large contact term (breaks A2's intent) | Can show Einstein's sign. An estimate in [BREAK](BREAK.md) puts the resulting uneven fall seven orders above the MICROSCOPE limit |
| Einstein's gravity plus a medium that mixes with it | No general bound. Einstein-aether theory has healthy points with $\alpha_1>0$ |
| **Matter carries the charge of a constraint (breaks A1)** | **The live route.** It is what general relativity does. There $h_{0i}$ enforces $\partial_j\pi^{ij}=-\tfrac12J_i$, and the energy cost of that is positive |

So the theorem does not rule out emergent gravity. It says matter cannot be an onlooker that a separate medium settles around. Matter has to be part of what makes the field, tied to it by a constraint on momentum.

## Checked how

| Part | Check |
|---|---|
| Theorem 1, sign and coefficient | Track D's proof, then a blind derivation from the question alone, then a hostile review that found no error in the concavity step |
| Need for A4 and A3 | Found by the hostile review with explicit countermodels |
| Theorem 2 | Written after the hostile review. **A fresh referee is still needed** |

**Left open.** Can a local lattice model whose matter is its own excitations give $\mu=1$ with a true $1/r$ tail and one light cone for all species?
