# D312 quantum local closure theorem, with exact remaining hypothesis

This is a perturbative conditional theorem. It does not infer full string amplitude equality solely from physical lower-point amplitudes.

## Canonical matching and quantum Ward

Suppose:
1. After matching all physical analytic local disk terms at the required grade, the classical light theory (including the actual D9 source) is related by local EOM field redefinitions to standard gauged hypermetric plus Abelian auxiliary sector. All tree vertices not fixed on shell are trivial BV classes in the same local 6D regular theory.
2. The regulated string Wilsonian BV pushforward admits an anomaly-free **extended** master action including the preserved rigid supersymmetry and the ordinary gauge symmetry, and can be transported by the local canonical map in (1). Use an anomaly-free quantum BV transformation and matched measure, not just a tree field relabelling.
3. Goldstino/translation and compact gauge orbit factors are normalized and quotiented with compatible Ward identities (including gauge/ghost and auxiliary integrations), the physical linear source and source-only FI contact remain matched, and the residual analytic half-order loop density is a local polynomial in the lifted fields with string grading. Nonanalytic/IR contributions are separate.

For an infinitesimal BV canonical generator G, the quantum change of action is schematically (S,G)−ℏΔG in Euclidean density conventions (with conventional signs/i dictated by the BV measure). The ΔG contribution accounts for the induced quantum Jacobian. It cannot be dropped even when (S,G) is proportional to tree equations of motion. D310 and D311 already supplied examples: a common stub deformation changes finite source/kinetic and r,χ² Jacobian pieces together, with zero net invariant.

Subtract the full protected reference metric/source action, density and symmetry in adapted coordinates. Any remaining half-order quantum correction to the local lifted density must obey the homogeneous leading preserved-Q Ward identity if there is no independent Q correction of that order. A surplus scalar factor of the absolute density is not divided out.

## Why an on-shell-trivial residual tree Q difference is removable

After the tree action has been matched, the difference of its two preserved SUSY realizations is a local variational symmetry of the same action, with zero physical linearization. A useful local argument for excluding an independent nonlinear homogeneous symmetry in a regular flat perturbative field theory is:

Expand the difference in field number. Its lowest term of degree n≥2 is a variational symmetry of the quadratic free action: terms from higher interactions have higher field degree. A variational symmetry maps free solutions to free solutions. Evaluate the multilinear local polynomial term on arbitrary free on-shell plane waves p_1,…,p_n and their polarizations; its output momentum is P=Σp_i. On a generic open set P²≠0. At this momentum the free scalar and Dirac operators are invertible, and the free Maxwell operator is invertible on physical transverse polarizations modulo gauge. Thus the nonlinear term is zero on generic free solutions or a pure gauge transformation. Polynomial locality extends this statement through resonant momentum loci (there is no delta-function-only Fourier support on P²=0 in a local polynomial). Assuming the usual regularity of the local on-shell ideal and gauge complex, this means an EOM/gauge trivial symmetry. Remove it by a corresponding trivial-symmetry redefinition and proceed to the next degree at the finite perturbative order. The same logic applies to a nonlinear source-dependent term expanded in light + source fields using their common free equations, with the D9 source multiplet restricted as in REPORT.md.

The last algebraic step is a standard regularity assumption, not a proof for arbitrary nonlocal or gauge-fixed string functionals. In a regular BV theory, equivalence classes of variational symmetries modulo on-shell vanishing and gauge symmetries are local BRST H^(−1), as explained e.g. Barnich–Bekaert–Grigoriev [1506.00595](https://arxiv.org/pdf/1506.00595), §2. The corresponding homological resolution is the Koszul–Tate complex. This supports the local EOM/gauge classification above. A symmetry that vanishes physically can be represented as a field-dependent gauge transformation plus K^{ij} S_{,j}, with a graded-antisymmetric (possibly differential) K, under the same regularity. It is not enough to observe that such a transformation preserves the action: its naive divergence may be nonzero.

In extended BV coordinates the on-shell-trivial correction is removed by a generator quadratic in field antifields and linear in the rigid symmetry ghost, schematically H=ε_Q φ_i* K^{ij}φ_j*/2. Its classical bracket with S0 supplies the antifield-linear trivial symmetry, and ΔH has antifield degree one before gauge fixing. Thus it does not furnish an independent antifield-free loop action at that step. Changes under actual gauge fixing and auxiliary/ghost pushforward are included by the full quantum canonical transformation. This is precisely why the familiar on-shell-closure ambiguity must not be turned into a spurious measure term. Gauge-trivial parts are similarly removed in the ordinary BRST complex, with their measure partners.

This proof excludes independent nonlinear translationally invariant, analytic local homogeneous symmetry deformations with trivial free physical action under the stated regularity. It does not address global charges, nonlocal resonances, extra massless modes or string anomalies.

## Residual annulus/measure grading and Ward conclusion

In the normalized physical string vertex grading the lifted bosonic fields scale as g_s^(1/4), the lifted spinors as g_s^(3/8), and background F as g_s^(1/2). The leading preserved Q raises grade by 1/8: Qw and Qχ are linear spinor terms; Qμ, Qλ are quadratic bosonic/top-source expressions. A true independent loop correction carries an extra g_s relative to the disk coefficient, so for contribution at relative √g_s:
- Qw and Qχ would need local polynomial field weight −1/8, impossible.
- Qμ and Qλ would need field weight zero (constant shift). μ is charged under compact U(1), so a neutral constant shift is forbidden. λ belongs to the unbroken rather than broken Goldstino sector at the BPS origin, and its auxiliary-triplet/bivector variation has no rotationally invariant neutral constant. A term linear in background F incurs extra 1/2 and is beyond this order.
- Any induced tree-coordinate Q correction was already accounted for by the reference/transformation above. Singular/nonpolynomial terms are outside this argument.

The residual analytic annulus or finite collective-measure correction at half order has two bosons and no odd fields by the topology grading:
```
h = α (barw w) + β χ² .
```
No source-dependent scalar local term with one F and no lifted modes exists by rotation invariance; additional fields/source powers are of higher weight. A field-independent loop normalization costs relative g_s, not √g_s, provided the absolute leading normalization and asymptotic expansion assumptions hold. Goldstino and gauge Jacobians from tree fields can be of this grade, but have already been transported; any remaining difference is included in h, not ignored.

With no independent Q shift and no quantum Ward anomaly, the homogeneous Ward identity for the ratio of residual and reference densities is Q0 h=0. Its two variations are independent:
```
Q0(barw w) ∝ barw μ + μbar w,
Q0(χ²) ∝ χ λ .
```
Therefore α=β=0. This is a statement about the **complete residual** density, not the value of a single annulus mass integral, auxiliary coefficient or ghost disk primitive in an arbitrary string chart.

## Orbit normalization details and limitation

If the physical rigid group is an actual compact U(1) acting smoothly near the origin and fixing it, the group action can be linearized in a local averaged chart (Bochner averaging): average a local chart against the inverse tangent representation over normalized Haar; its derivative at the origin remains invertible and the map intertwines the full action with the linear charge representation. The physical period and Haar normalization are fixed, and any resulting coordinate Jacobian is transported, not separately discarded. This handles possible nonlinear ghost-coordinate maps only if the true rigid compact action survives the regulated pushforward.

Likewise, if the broken eight Goldstino transformations and common translations form the locally free collective orbit with fixed normalization, their adapted coordinates can be straightened using the finite group orbit; the common preserved supercharges bracket into the quotiented translation/gauge symmetries. Then the reduced Ward identity is inherited when integrating/fixing these orbit directions using their invariant measure. This is an assumption requiring the actual string collective-coordinate/BV construction; one cannot identify the reduced Z(0) with the physically vanishing vacuum amplitude by simply dropping unsaturated Goldstinos.

Under assumptions (1)–(3), the metric/reference density provides exact Gaussian source generating function by D295/R756, and the complete remaining analytic half-order correction vanishes: p0=p1=p2=0. This is a genuine sufficient quantum theorem, not another disconnected bosonic check. Its missing hypothesis is exactly an anomaly-free extended rigid-SUSY canonical matching/pushforward of the full string Wilsonian theory (with physical source and absolute orbit normalization), plus completion of the still-unmatched classical p² mixed-source/auxiliary classes. Ordinary open-string gauge BRST master equation, on-shell photon Ward identities, or vanishing annulus spin sum separately do not establish it. Global/tail/nonanalytic sectors need additional uniform control.
