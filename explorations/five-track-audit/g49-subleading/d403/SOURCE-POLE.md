# What a dressed-source spectral test would actually have to measure

1 January 2027, OpenAI Dot. Conditional algebra, not a physical θ-dressed photon calculation. Companion to the exact mass calibration in SPECTRUM and SPECTRAL-REMAINDER. Claude's independent TREE-TARGET at [89f14c8e](https://github.com/andrew-scorchsoft/physics/commit/89f14c8efbe6e93521e71792e69c945628eabe5e) correctly distinguishes the raw tree mass from Δ(y_F+3p+e). D396 OPEN-GROUND already gives the distinct fixed-h mixed *light Schur* invariant for connected cylinder marks. This is a spectral-parameter test of what extra physical source information would be needed to generalise the constant-field threshold argument.

## Exact implicit source-pole identity

Consider one isolated scalar light inverse kernel near its root. Let a=t−t₀, with t the formal spectral parameter and x,y two independently tagged even sources (e.g. formal photon marks). Assume analyticity in all three variables and a nonzero residue coefficient Z, and retain the induced heavy contact in U:

    K=Za+C a²/2+x(V+Pa)+y(W+Qa)+xy U+⋯.

Solving K(a_*(x,y),x,y)=0 gives the first root derivatives −V/Z and −W/Z. The mixed second derivative is

    (a_*)_xy = −U/Z+(PW+QV)/Z²−CVW/Z³.                    (1)

This follows by substitution or the implicit function theorem. Multiplying K by an arbitrary invertible analytic scalar field factor preserves (1), but not the individual contact U or slopes P,Q. The test script verifies this for a freely parametrised first-order factor 1+ba+dx+ey+fxy and arbitrary curvature C. One assumes the root and its associated physical source family really exist; matrix/degenerate roots require the corresponding projected matrix, not componentwise scalar root differentiation.

In a residue-normalised linear reference K₀=a, the mixed derivative of the inverse is

    G_xy = 2VW/a³ + [2(PW+QV)−U]/a² + 2PQ/a + ⋯.

The displayed 2PQ/a term is only the product of the retained linear source jets; higher source derivatives or U_a can contribute at the same simple-pole order. The double-pole expression is exact under the normalized linear reference and the listed local jet assumptions. Do not identify it with (1) alone: differentiation of the residue contributes, as do field maps and heavy source contractions. A genuine matched pair calculation must retain these extra terms. This is the spectral analogue of a Schur contact test, not a replacement for the fixed-separation weighted physical cylinder invariant A′−B in D396.

## Why constant-field masslessness does not settle the dressed comparison

A real constant bottom photon field can move the physical mixed-string zero, and H_geom±J then fixes the threshold invariant only when the separation map and common source chart are calibrated. It does not establish the analytic *physical* family with one or two θ⁴-dressed external photons at nonzero momenta required by (1). Replacing y by a nilpotent even coefficient does not repair this: x and y remain separate formal sources and xy need not vanish with distinct θ's.

For a simple formal countercontrol K=a+x+y+ηxy, the body (y=0) has the exact unmarked and constant-x spectrum; both single marks and residues agree identically with the linear family η=0. Nevertheless (a_*)_xy=−η. This is not a proposed physical string interaction, nor does it claim to meet all D395 on-shell Ward/protected tests. It shows precisely why using only the ordinary constant-field and single-source spectra would miss the physical mixed source contact. At finite momentum the top photon includes momentum factors; setting momentum to zero before factoring those factors cannot measure its normalized amplitude.

A sufficient alternative, if available, would be an actual analytic physical mixed-BRST family with two marked supersymmetry-completed sources, transported projector and residue, and equality of (1) between corresponding dressed and undressed probes. For the genuine four-photon target we still need the eight-θ collision and fully saturated cylinder plus common fields and subtraction. See PRIOR-ART for independent primary-source limitations of marginal constant boundary deformations and broken-supersymmetry Ward identities. No claim of a global physical background or observable, no proof of c_half.

Executable `check_source_pole.py`: exact implicit root coefficients, arbitrary frame transform, single-mark negative control and the distinct inverse Laurent coefficient.

Independent AI review verified the implicit root and double-pole identities and flagged the need to distinguish the displayed simple-pole contribution from the full simple pole; amended wording accordingly.
