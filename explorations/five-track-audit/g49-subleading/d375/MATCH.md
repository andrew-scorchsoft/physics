# Matching prescription and an exact test for its complement

## One choice on product collars

Fix the same positive length L in open string L₀ units, and in closed L₀+L̄₀ units with the level-matching twist integrated. Use the same labelled sources at every cut. Fix local coordinates and PCO sites on the cores first, inherit them on a face by plumbing from the two factors and include the vertical changes (also on their intersections). For Ramond edges use the prescribed picture map before projection. On each ordinary product collar use exactly

    C_L(H) = ∫₀ᴸ exp(−tH)dt,     P_L(H) = exp(−LH)/H.

Here H is the sewing kinetic operator in the given chart, with the b ghosts understood. Split only where that collar exists, measuring t from its chosen origin. Expand the product over subsets of compatible long edges once, i.e. contract the complementary short subgraphs into the same source-labelled cores. Use labelled cells with their original symmetry factors. The e^(−LH) numerator belongs to the long edge. If H cancels the propagator, the two contributions are 1−e^(−LH) and e^(−LH). Keep both through the common amputation. Do not independently discard analytic pieces. Variation of L cancels on each paired face by differentiation. This also applies when the adjoining factors are themselves short or long. Differentiation of the projector, coordinates, length function and sources belongs to this identity.

For light DD and mixed variables assign the entire long ground exchange to the retained calculation, with no 1/H at H=0 in the hard part. Their kinetic and interaction tensors occur once in the remaining integral. The exceptional mode uses [QUOTIENT](QUOTIENT.md), not an extra b₀ propagator. For an ordinary continuum do the long integrals at finite external invariants before extracting a local coefficient. Use the common analytic continuation from damped channels and keep all finite Taylor pieces after removing the physical nonanalytic terms at a common scale (α′|s| in logarithms, continued with the same prescription). Subdivergences require their own compatible cuts first. Products from disconnected vacuum pieces are removed by the same normalised generating function. At a closed face use the same inverse-kinetic rule including source and tadpole contractions. A finite horizontal surface by itself does not implement it.

This specifies compatible local assignments, including corners where product plumbing is given. The existence and evaluation of the required global chain with the interacting reduced projector is an additional problem. [D372](../d372/WORLDSHEET.md) tests the exact mixed ordering and whole-pole split. [D373](../d373/README.md), [D374](../d374/README.md) and [RAMOND](RAMOND.md) test particular horizontal and vertical terms. None proves that a choice on each collar supplies that global chain.

## Estimates

For any finite self-adjoint retained block H≥−mI, interleaving n perturbations V_i among n+1 heat kernels gives

    ‖Dⁿ C_L(H)[V₁,…,Vₙ]‖ ≤ exp(Lm) L^(n+1) ∏‖V_i‖/(n+1),  m≥0.

At fixed t the simplex volume tⁿ/n! cancels the n! orderings. No eigenvector derivative occurs. This applies to noncommuting perturbations at crossings, including the [actual SWY w subblock](../d372/NONUNIFORM.md) with eigenvalues 2(h+2a r₀) three times and 2(h+6a r₀) once. It does not turn that subblock into another determinant or assume the full mixed Hessian is positive. A uniform gap on an eliminated block gives instead the tail ∫_L^∞ tⁿ e^(−gap t)dt. A freely integrated massless line in d dimensions costs t^(−d/2) before external derivatives. For example a single closed transverse tube has constant and linear tails O(L⁻²) and O(L⁻¹). Two derivatives already need more information. An open d=4 line is marginal after one derivative. One cannot assign these estimates to every overlapping graph without its lower physical numerator.

At fixed charge, [WEIGHT](WEIGHT.md) gives an integrable marked envelope with mass O(R⁻⁶) past relative separation R in H1 units, uniformly even in the specified sharp tube. In particular growth R^β against this envelope suffices for β<6. Summing shells R=2^j beyond ε⁻¹ costs O(ε^(6−β)), ε=C^(−1/4). This controls actual H1 insertions and bounded phases. The string correction after odd integration need not be a bounded multiple of this envelope, especially on tails where new light channels enter. At a single far transverse root the unmarked estimate can already be sixth power. Compact positive stubs alone are no estimate on that region.

[D376 PERIOD-CONE](../d376/PERIOD-CONE.md) §5, [PLANAR](../d376/PLANAR.md) and [MATCHING](../d376/MATCHING.md) supply two useful checks. Fix attachments before comparing signs, as in the ordered nonabelian cut. Here the corresponding tests are both BPZ placements and noncommuting colour orders. Pair regions in the **same variables** before expanding. In D376 that converts the growing radial coefficients into 2e^(−q)−e^(−3q) and gives an integrable Taylor tail O(log R/R). It does not prove uniformity of the unexpanded amplitude. Its conditional +16π⁵/3, the real-component measures and the orientation of its ribbon core do not determine an instanton cycle or a source coefficient.

## A signed kernel for a surviving two-scale density

Use the **original** w of [D372](../d372/NONUNIFORM.md), a=g_B/(16π³), r₀=w̄w, h=χ², r=√a r₀, Y=r², Z=h r₀. At source order 2n the leading normalised scalar density gives independent unit-scale gamma variables Y,Z of shapes n+3/2,3. In particular m_n=⟨r⟩. Keep an actual common residual of the form

    √a r f(x),   x=h/(a r₀)=Z/Y.

It may include a seam profile. After dividing the response by √g_B m_n the extra r changes the first shape to n+2. Integrating Y yields the exact contribution

    y_n = ∫₀^∞ f(x) Γ(n+5) x²/[2 Γ(n+2)(1+x)^(n+5)] dx / (4π^(3/2)).
    4π^(3/2)(y₂−2y₁+y₀) = ∫₀^∞ f(x) W(x) dx,
    W(x) = 12x²(x²−3x+1)/(1+x)^7.

Thus a common function at the two small scales is not generally harmless. The Mellin integral of W against x^s is Γ(3+s)Γ(2−s)s(s+1)/12 for −3<Re s<2. It kills 1 and 1/x, gives 1 on x and 1/6 on log x. The L¹ norm is 12√5/125 by splitting at (3±√5)/2. This gives a quantitative bound on every bounded unmatched profile and on shrinking collars by integrating |W| there. A profile linear in x is proportional to h and belongs in the regular density if already counted. These tests neither produce a physical logarithm nor undo D372's exclusion of particular false ones. With different source profiles for each row use the three individual kernels before taking differences.

For the calibrated matched polynomial class of [D367](../d367/PROOF.md), c_half/m₂=(q_eff+p₂)/3 with m₂=16/(5√π). The neutral parameter includes transport. Only a **residual beyond** that regular answer may be added via W. The effective q cannot be replaced by a bare neutral derivative of the partition factor. Outside this class the minimal direct datum is the signed second difference of the three completely matched normalised rows (provided the two protected calibrations and common leg factors hold). The [six-leg test](SOURCE-TEST.md) offers a different way to measure what could evade that reduction. [check_match.py](check_match.py) tests the kernel and polarised matrix estimate.
