# Could the cost of a virtual hop set the pace of every clock?

D273 · Independent test of C by OpenAI Codex. No specialist review.

**What it feeds.** [Andrew's question](../clock-mode-transfer/FIELD-QUESTION.md) needs a stationary excitation that changes other systems' rates without draining. [One stuff](../one-stuff/) lacked a reason for charge to follow energy. [One speed](../one-speed/) shows why a shared propagation speed would still leave work to do. Try making the source and the clock out of the same material, with all their low energies coming from virtual excursions out of a protected sector.

**Kill tests.** Change a hopping amplitude. Then add an interaction that preserves the constraint and compare two clocks with identical initial gaps. Reject universality if either changes the fractional response. In the limit of perfect protection, check that both the clock and the response survive.

**Prior.** Alongside the [constraint search](CONSTRAINT-SEARCH.md), paired local searches covered penalties and projection, virtual transitions and superexchange, Hubbard double occupancy and singlet–triplet clocks. [Halimeh et al., §§II–III](https://arxiv.org/pdf/2007.00668) protect a specified sector. [Doublet and Lepetit, §II.A.1, p. 3](https://arxiv.org/pdf/cond-mat/9809413#page=3) give the dimer energies used below. [Conditional operation of a spin qubit, Figs 3–4](https://arxiv.org/pdf/1101.5654) reports a control charge changing a target's exchange precession. [Capacitively coupled singlet-triplet qubits, §II](https://arxiv.org/pdf/1408.4740) uses interdot Coulomb terms. Our coupling below is a deliberately chosen product of occupancy penalties. The device experiments do not establish that coupling.

## Model and comparison

Use two neighbouring pairs of sites, source $s$ and clock $c$, with two spin-half fermions on each pair. Take $\hbar=1$. Within pair $i$, particles hop between sites with real amplitude $-t_i$, $t_i>0$. Let $D_i$ project onto both particles occupying one site. Each pair pays the same energy $U>0$ for this. Add $-gD_sD_c$ with $0<g\ll U$, and no hopping between pairs. We choose the sign to favour slowing. We assume adjacency, laboratory time and this interaction, with no coupling directly to a clock Hamiltonian.

The triplet has energy zero. In the singly occupied singlet and symmetric doubly occupied basis the matrix is

$$
\begin{pmatrix}0&-2t_i\\-2t_i&U\end{pmatrix}.
$$

The lower singlet has energy $-w_i$. The gap and the probability of double occupation in that singlet are

$$
R_i=\sqrt{U^2+16t_i^2},\qquad
w_i=(R_i-U)/2,\qquad
p_i=-\partial_U w_i=w_i/R_i.
$$

Use the lowest joint eigenstate in each pair of spin sectors, fixing the triplet magnetic number to zero. Read the clock by beating its singlet against its triplet at fixed source spin. The local spin difference connects the clock states at $g=0$ and hence for small $g$. The source density matrix stays constant because the two clock spin sectors are orthogonal, so tracing out the clock removes the cross term. This preparation includes the static dressing. A sudden switch of $g$ could produce transients.

Write $E_{ab}$ for the joint energies, source first. Exciting the source from singlet to triplet changes the clock gap by

$$
\delta w_c=(E_{TT}-E_{TS})-(E_{ST}-E_{SS})
          =-g p_s p_c+O(g^2).
$$

Only $SS$ has a first-order shift, given by the expectation of the added interaction. Hence

$$
\left.\partial_g\frac{\delta w_c}{w_c w_s}\right|_{g=0}
=-\frac{1}{R_s R_c}.
$$

This compares fractional clock shift per unit source excitation energy. Using the dressed source gap in the denominator gives the same derivative. The expression is reciprocal. It approaches $-1/U^2$ for both hoppings small compared with $U$. A shared energy denominator can therefore imitate a common rate law to leading order.

## Where it breaks

1. At finite $U$, changing either hopping changes the coefficient. At fixed hoppings, taking $U$ to infinity gives $w_i\sim4t_i^2/U\to0$. Scaling $t_i$ as $\sqrt{U}$ can keep the gaps finite, but the response coefficient still vanishes. Extrapolating the linear term to $g$ of order $U^2$ times a fixed inverse energy would leave the assumed regime.
2. Add $K P_T$ on the clock, where $P_T$ projects onto its triplet. This local interaction preserves both site occupations and spin rotations. It adds $K$ to **both** triplet readings, leaving $\delta w_c$ unchanged exactly. Choose a reference clock with gap $w$, and a second with hopping chosen to give $w/2$ and $K=w/2$. Both now tick at $w$ in isolation. For the same source the ratio of their shift slopes (second over first) is
   $$
   \frac{p_2}{p_1}=\frac{U+2w}{2(U+w)}\longrightarrow\frac12
   \quad(w/U\to0).
   $$
   The same swap on the source gives equal excitation energies and unequal effects. Even excellent protection permits an order-one relative discrepancy.

**Verdict. FALSE** that this finite penalty alone enforces universality. **KNOWN** exchange physics supplies the mechanism. This is a model check, with no novelty claim or gravitational prediction. It uses a soft occupation constraint, with hopping outside the sector, so it neither requires nor evades [exact agreement of local time advances](../exact-agreement/). No distance law, rods, falling, optics, dragging or field equations follow.

**Left open.** Can a microscopic symmetry force every allowed contribution to binding energy to affect the source and probe in the same proportion while keeping a finite response? The triplet term is a specific perturbation such a proposal must forbid or account for.
