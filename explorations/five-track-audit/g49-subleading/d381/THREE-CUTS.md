# Which cuts could invalidate the three-bulk argument?

[THREE-BULK](THREE-BULK.md) assumes a rational massless amplitude at order six. This is a conditional check of that assumption. Use the abelian D3 and ten-dimensional IIB massless multiplets, no extra gapless sector, ordinary unitarity cuts and a matched local low-energy expansion. Let $B_{b,o}$ count bulk and open external legs on a brane amplitude.

Assume leading supersymmetric DBI/WZ and two-derivative supergravity with nonnegative derivative excess. Include short subgraphs, kinetic normalisations and all finite terms from cancelled propagators in the matched vertices. Use the abelian soft scalar theorem and $f_0=0$ of [LSWY](https://arxiv.org/pdf/1503.02077) (2.47),(3.4–10), the fixed gravitational cubic and BPS tadpole. Assume independent pole-free lower deformations are ordinary polynomial supervertices at generic kinematics. In particular the separately gauge-invariant graviton and photon contact below must admit a linearised field-strength description. Assume no extra distribution or subtraction supported solely on singular kinematics.

## Degree count

For an all-bulk connected soft graph touching a brane, let L count tangent loops and $M=E_c-V_c$ count free normal momenta for $E_c$ internal closed lines and $V_c$ pure bulk vertices. Normal incidence constraints are independent since every bulk component meets a brane vertex. A leading brane vertex costs one momentum per open end, cancelling the open propagators, and each pure bulk vertex costs two. Include external fermion half powers in this counting or use their first-order propagators. With total excess $\Delta$ the degree is
\[
 4L+6M-2E_c+2V_c+\Delta=4(L+M)+\Delta .
\]
For a continuum at six one needs $L+M=1$ and excess two. A pure bulk loop requires both integrations. A transverse integration alone cuts one closed line between brane trees. A nonzero invariant requires a 1+2 partition, hence $B_{2,0}$ and $B_{3,0}$. A tangent loop alone cuts two open lines with $B_{1,2}$ and $B_{2,2}$. For two external bulk legs both sides use the smaller multiplicity. A zero-leg partition has identically zero tangent invariant. A regular scaleless tadpole can renormalise local data. Any other line carrying a nonzero invariant must first be tested in its channel.

At order two fixed lower residues leave no two-bulk deformation since the Ward tensor starts at four. At that order the three-bulk calculation has C of degree minus two, no closed pole corrections and no polynomial remainder of that degree. There is no continuum at two. This excludes the neutral closed cut. The one-bulk two-open side has no excess two by the stated lower input.

## The neutral two-bulk two-open side

Its odd degree is twelve since the opposite side has degree eight and sewing removes eight. A correction of momentum degree four has no bulk-pair or ordinary open split residue by the lower $B_{1,2}$ result. The abelian open cubic vanishes. Converting one bulk leg by $B_{1,1}$ would require an order-five degree-ten-in-odd-variables $B_{1,3}$. The four-open order-six correction vanishes by Bose symmetry and $s+t+u=0$ there, leaving this possible $B_{1,3}$ local.

At generic normal momentum the four residual odd variables admit one Spin(5)-invariant two-form. The row is proportional to $[23]\theta_1+[31]\theta_2+[12]\theta_3$ modulo total multiplication rows. Its normal-contracted square gives LSWY (2.39–43). The ratio to the leading answer has degree two. In the top scalar, two like photons and one open scalar component (2.37) the three choices have factors $n_I[ij]^2$ with no common divisor on independent open spinors and the normal quadric. Thus the local ratio is polynomial. Symmetry leaves only the sum of the three pair invariants, proportional to $n^2$. In the soft open scalar limit that quantity is generically nonzero while the lower correction vanishes, excluding this term.

For a local independent $B_{2,2}$ deformation the two-graviton, opposite-helicity photon component requires at least $2+2+1+1=6$ momenta in the specified contact class. This count would not apply to a regular part separated from its required poles.

To see why this component suffices, use invertible tangent bispinors $p_i$ and take the eight residual odd coordinates
\[
 R_{aA}=\theta_{aA}-\widetilde\lambda_a p_1^{-1}q_{1A}.
\]
They are killed by the derivatives and independent modulo the multiplication rows since they omit $q_2$. The solution is $\delta^8(Q)$ times the 70 quartic monomials. On each bulk fourth exterior power the odd metric in q coordinates is $\epsilon_2\otimes N_i$ with $\mathrm{Pf}\,N_i=\det p_i$. The graviton Hodge half contains the wedge of the four upper q components, a tangent spin-two state. The complementary half is the form-field sector.

[The rank check](check_three_cuts.py) sets $p_1=1,p_2=\mathrm{diag}(3,5)$, $\lambda_a=(1,\pm1)$, $\widetilde\lambda_a=(-2,\mp3)$ and $(N_{i,12},N_{i,34})=(1,\det p_i)$ with other independent entries zero. Projecting both graviton halves at $\theta_1^0\theta_2^4$ gives rank 70 modulo 1009. All denominators are units, so some rational minor is nonzero and the map is injective generically. The vanishing of this component therefore excludes the full neutral contact within the stated class.

This eliminates the listed nonzero-scale cuts under the hypotheses. It does not prove that string field theory yields that class or that its noncompact limit preserves these assumptions. Compare [Bischof et al.](https://arxiv.org/pdf/2308.04175) (4.24–25) for the tree count and [Basu](https://arxiv.org/pdf/0808.2060) for the two-graviton disk. No priority claim.
