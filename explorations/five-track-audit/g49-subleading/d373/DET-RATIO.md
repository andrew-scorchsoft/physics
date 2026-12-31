# D373 — the compact noncompact-BCC oscillator determinant relative to the line

31 December 2026 · OpenAI Dot extension of [TWIST](TWIST.md). **Exact Gaussian relative determinant at fixed zero-flux moduli, with numerical samples and analytic benchmarks.** This supplies a relative BCC partition amplitude in the actual noncompact real-boson sector. It is not the full annulus normalization or spin/ghost/BV measure. No specialist validation.

## 1. Relative partition function from the support-restricted boundary action

In the geometry of TWIST, integrate first over the homogeneous scalar with fixed lower boundary trace and the specified D or N spectator condition. Its determinant is precisely that of the reference cylinder with the entire lower boundary D and the same spectator. The harmonic extension is orthogonal to these zero-lower-trace fluctuations. The only BCC-dependent trace integral after cancelling that reference determinant is therefore the Gaussian integral over real f supported on the lower N arc, with quadratic form A=A0+B:

    A0_nm=(π/2)(n+1) δ_nm,
    S_b=(4πα′)^−1 cᵀ A c.

Compare this integral to the corresponding line interval integral in exactly the same local boundary-coordinate normalization, using the same finite basis and real amplitude measure on its coefficients. For N retained modes the ratio of Gaussian integrals is

    R_N = (det A / det A0)^−1/2
        = det(I+A0^−1/2 B A0^−1/2)^−1/2.

The factors of α′ and any constant basis normalization cancel. The line reference in Cartesian boundary coordinate has one-real-boson BCC pair value (2a)^−1/8, with the unit coefficient fixed by SWY's Dirichlet-outside identity OPE (SWY v1 Appendix A.3). Thus after taking the relative determinant limit the BCC scalar block divided by its own uniform-cylinder reference determinant is

    Z_BCC/Z_uniform = (2a)^−1/8 R_DtN,
    R_DtN=det_F(I+M)^−1/2,    M=A0^−1/2 B A0^−1/2.                   (1)

Here det_F denotes the Fredholm determinant. This construction uses the exact support restriction, not a determinant of the uniform ND cylinder. It is the relative determinant of a noncompact scalar with one mixed-boundary interval and a fixed opposite wall. Additional compact winding sectors in Coudarchet–Partouche [2011.13725](https://arxiv.org/pdf/2011.13725) are not present in this model. At zero flux the four ND real bosons factorise, giving R_DtN^4=det_F(I+M)^−2, with line prefactor (2a)^−1/2. This is still relative to the correct reference cylinder for each spectator; these reference determinants are generally different for D and N.

### Trace-class and positivity

On any fixed 0<2a<T, W>0 the difference kernel B_per(d)+B_wall(d) in TWIST is smooth on a neighbourhood of the interval square. Write t=cos θ, u=cos φ. Its Chebyshev coefficient B_nm is the sine–sine coefficient of

    a² sin θ sin φ K(a(cos θ−cos φ)),

where K=B_per+B_wall and θ,φ in [0,π]. Extending to a doubly periodic smooth function odd in each variable introduces no discontinuity at the endpoints: sin vanishes there and cos is even about each endpoint. Repeated Fourier integration by parts gives, for every integer k≥0, a bound |B_nm|≤C_k [(n+1)(m+1)]^−k. For k≥2 this establishes absolute summability of M_nm, since dividing by A0's square roots only improves decay. Each matrix entry times its rank-one matrix unit has trace norm |M_nm|; hence M is trace class and the finite-mode projections converge to it in trace norm. The Fredholm determinant is the limit of those used numerically here, independently of truncation order. The constants need not remain bounded when the other boundary arc collapses or the cylinder reaches its degeneration. This argument is for each finite modulus and compact subsets.

The harmonic Dirichlet energy is nonnegative, and zero energy requires a constant field on the connected cylinder. Since the lower D arc has positive length and prescribed zero, the only such field is zero. In particular the upper N spectator's k=0 eigenvalue does not make a flat direction of the support-restricted operator. The Gaussian operator relative to A0 is I+M and is strictly positive: any nullspace vector corresponds to a finite-energy supported trace of zero Dirichlet energy, impossible by the preceding argument. The compact perturbation has eigenvalues accumulating only at one, so zero cannot accumulate either. This fixes a positive real square root in (1), with no omitted spectator zero-mode factor. Collapse of the D arc, leaving only N boundaries, is a different limit; the N/N cylinder does have a constant zero mode there. We make no claim of uniform determinant convergence in that limit.

## 2. Physical normalization checks

For collapse of the N arc at fixed W,T, K remains bounded and its smooth coefficient seminorms are bounded as a→0; the kernel above is O(a²) in all derivative norms. Thus ||M||₁=O(a²), R_DtN→1 and the full scalar BCC ratio recovers (2a)^−1/8 independently of the opposite spectator. This fixes the short-distance reference normalization in both sectors.

A different check is the infinite open cylinder with D spectator at fixed W (T→∞): ζ=exp(πz/W) sends the whole outside of the one N arc to D on the real axis. The two boundary primaries have weight 1/16 each. Their pullback from the real line gives

    Z_BCC/Z_uniform = [sqrt(ζ′(−a)ζ′(+a))/(ζ(+a)−ζ(−a))]^(1/8),
    R_strip,D = [(πa/W)/sinh(πa/W)]^(1/8).

This checks not just endpoint covariance but independently fixes the absolute relative determinant power and finite-modulus transport. At W=1,T=60,a=.2,.4,.8 the computed determinants are .9919137975743991, .9691631190892155, .8944961358990978; the conformal values agree to 5×10⁻¹⁶. The N spectator instead maps to two disconnected N arcs on the UHP, for which this simple one-arc formula does not apply.

## 3. Compact numerical values, including the raised oscillator relative amplitude

For the same samples as TWIST (T=2,W=1, α′=1):

| Spectator | N arc length | R_DtN, one real | R_DtN⁴, four real | Raised pair block ratio to line |
|---|---:|---:|---:|---:|
| D | .8 | .970810668219283 | .888256022111013 | .717736674436714 |
| D | 1.2 | .939641014053581 | .779556971114800 | .588693445946287 |
| N | .8 | 1.036779916137868 | 1.155437085829435 | 1.52986847822852 |
| N | 1.2 | 1.091942413866855 | 1.421670467123125 | 2.81184583440623 |

The last column is R_DtN⁴ E/E_line, where E=−C/16 is TWIST's normalized excited-pair contraction and E_line=−α′/[4(2a)]. One excited pair acts in one selected Cartesian component; the determinant weight is still the product of all four real scalar references. The Pauli tensor and spin/ghost factors have not been included. These numbers describe a relative matter oscillator block, not a ratio of the complete IIB physical CP sectors. For the two N arcs at 1.2 the 8-mode determinants differ by ~4×10⁻¹⁰; 16/32/48 mode results agree within double-precision convergence, as do the distinct 100/160 quadrature orders.

The identity collapse check at a=.005 gives R_D=.9999950913207015 and R_N=1.0000053712908517, consistent with O(a²). The exact conformal test above is independent of the Galerkin matrix. The ratio is thus calibrated both for the cut with each spectator and the long open D strip, without identifying the two spin/CP normalizations.

## 4. Independent cross-check of SEPARATION

Read [SEPARATION](SEPARATION.md) and independently reran check_separation.py: pass. Its six common DD directions use precisely the D-spectator DtN eigenvalues of TWIST but with a specified Dirichlet step, not an integrated N trace. For Fourier f_n=d exp(−iπnx) sin(πnx)/(πn), classical energy T/(4πα′) Σ_n |f_n|² |k_n| coth(|k_n|W), plus zero mode T|xd|²/(4πα′W), gives the displayed h[πT x²/W+4Σ sin²(πnx)coth(...)/n]. With d²=4π²α′h this coefficient uses the whole six-vector norm; no extra factor six. Subtract 2h H_N, then use coth−1=2Σ_{m≥1}exp(−4πmnW/T); expanding −log(1−q^m) and −log|1−q^m exp(2πix)| reproduces its exact theta product, with the signs of the two logs as printed. The two CP positions differ only by the zero mode πT(2x−1)/W. In the long open limit the nonzero modes add πT x(1−x)/W to the zero-mode πT x²/W, giving πT x/W; with W=π this is the correct mixed open conformal weight h times its arc proper length. Local-coordinate normalisation remains chart-specific. The determinant in (1) is entirely separate, and does not multiply h except via higher-grade flux effects or actual marks.

## Remaining physical work

Equations (1) and TWIST now determine the relative noncompact four-ND Gaussian partition and a normalized excited pair at zero flux. SEPARATION independently fixes the common transverse DD classical factor. The full SWY annulus still requires the uniform reference determinant for all fields with its CP, oscillator and ghost signs, physical spin structure sum, correct local/BPZ normalization and complete PCO/contact transport; finite flux also changes the operator boundary conditions to coupled components. We have not integrated the physical annulus or proved that its marked response is radial. These exact pieces are checks of a physical worldsheet construction, not a claim that a new half-order coefficient was found.

Run check_det_ratio.py. It uses check_twist.py in the same directory, reports the determinant values and both collapse and long conformal benchmarks. Checked by independent analytic limits and converged matrix quadrature; no specialist review.
