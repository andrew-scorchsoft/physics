# Further check of the matched finite-type example

I independently checked [AUDIT-EXAMPLE](AUDIT-EXAMPLE.md). The small-b estimate has sufficient slack even for a stronger **coupled two-open-channel** test. The construction still fails to supply a common analytic inelastic completion. The comparison concerns a possible weakening of the growth assumption in [ARC](ARC.md) only. No specialist or independent review of this extension.

## An angular basis for the physical massless cuts

At fixed timelike parallel total momentum in its rest frame, use the 16 preserved real supersymmetries of [Lin et al. (2.4)–(2.11)](https://arxiv.org/pdf/1503.02077). There is no central charge for these external states. The two particles at opposite spatial momenta give a 16×16 dimensional polarisation space at each ordered direction n. Their two spinor columns, divided by the common normalisation, form a unitary two-by-two matrix. Consequently for each of four R indices the two creation operators can be changed unitarily to the two components of the total chiral supercharge, normalised as canonical oscillators. Their adjoints are the annihilators. The eight-oscillator Fock space is irreducible. Choose the common vacuum as the pair of equal-helicity bottom photons, with phases obtained by rotation of a reference pair. Rotations about the pair axis act trivially on this vacuum. Under n→−n the physical permutation identifies the vacua with plus sign and preserves the total charges, hence identifies the full fixed-oscillator bases. The graded permutation on the original fermion states is included in this identification.

Any intertwining elastic kernel is therefore the identity in the common Fock space times its vacuum amplitude H(s,ξ), with ξ=n·n'. The physical angular wavefunctions in these coordinates are even. Returning to the leg basis gives the exterior powers of the relative spinor rotation, separately for each R index. For one real scalar proportional to |12⟩+|34⟩, choose the plane so the spinor rotation is real, with entries ±d,±e, d²=(1+ξ)/2, e²=1−d². The terms with equal R labels on both legs give two determinants squared. Opposite labels give two direct and two exchanged minors. Hence

    F_X / H = (2+2d⁴+2e⁴)/4 = (3+ξ²)/4 = V/(2s²).

This derivation also applies to the kernel formed by sewing any complete set of intermediate multiplets. The low-energy vacuum Born coefficient is H=2Cs² by [SWY (5.3)](https://arxiv.org/pdf/2602.21281v1) and the polarisation in [D358](../d358/OPEN-THRESHOLD.md). Write both unitarity contributions in 2 Im H. The open two-body cut is (2Cs²)²/(16π), using the ordered angular sphere with the pair factor 1/2. The single bulk phase space is π³s²/[2(2π)⁵]. The leading scalar and RR sources [Gubser et al. (3.6), (3.15)](https://arxiv.org/pdf/hep-th/9703040) have combined squared norm κ₁₀²s² with κ₁₀²=16π C². Both products equal C²s⁴/(4π). Each vacuum overlap is constant as a function of ξ, since both vacuum transitions are pure spin zero. Dividing their sum by two and multiplying by V/(2s²) gives Im F_X=C²Vs²/(8π), confirming B=C²/(8π²). This counts the propagating bulk continuum once before any hard matching.

## Stronger elastic check

Use the same symmetric four-point supervertex tensor as at tree level multiplied by the profile divided by its tree scalar factor. The division is regular away from the specified cuts because both contributions carry V'. In the above basis the vacuum kernel follows from replacing the outer V' by 2S². Thus in the disk argument replace D and E by

    D* = 2S² g(−r)g(r−S),       E* = 2S² V' sinc(√V')¹⁰ .

Angular diagonalisation now tests every eigenvalue on the entire two-open elastic space. With ordered pair phase space dΩ/(64π²) the angular convolution gives the same 32π normalisation, independently for each oscillator vector. The harmonics here label orbital functions in this basis and need not equal total spin in every channel.

The coefficient lower bound for D* survives directly since 2≥3/2 in front of the selected positive Taylor coefficient. The global D₀ bound already used 2. At S≤0.01 replace 5/12 by 1/2 in the dispersive estimate, giving an upper bound below 0.57. In the Cauchy estimate the complex numerator bound changes from 9 to 6, so the original entire-term bound survives. Thus even allowing every coherent two-open polarisation, the disk ratio is at most (√0.57+√0.00021)²<1. This does not construct the physical mixed amplitudes or check other multiplicities, their crossing, the higher infrared logarithms or string asymptotics.

Run `python -B check_example_final.py`. The check uses the explicit exterior-power matrices, the two physical phase factors and the uniform constants.
