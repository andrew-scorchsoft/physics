# Cold review: orbit/three-slope countermodel
31 December 2026 · Dot reviewer. Review of hostile agent's `check_d361_hostile.py` and the displayed construction, not a specialist certification. No changes to their files.

## Verdict

The independently reproduced scalar disk residues, smooth clipping, exponentially concentrated primitive lattice weights, and weak-coupling expansions support this counterfamily. It keeps all original pole **locations**, each contribution at the first and third level of a named primitive tower, the exact F4 coefficient, and all stipulated target asymptotic terms while changing the charge-one half-power. In addition it uses only positive mixtures of complete tree disk amplitudes at different slopes, so no isolated low-spin pole subtraction is needed. Nonforward crossing and positivity of the tree-level pole residues survive. Full quantum unitarity, finite-angle Regge limits, high-energy arc control and the actual IR-subtracted D3 amplitude do not follow. One qualification on coincident poles is essential.

## 1. Source and exact residues

From SWY [2602.21281v1 (5.3)](https://arxiv.org/pdf/2602.21281v1), the scalar factor with positive convention is
[
 G(a,b,c)=-\sum_{cyc}\frac{\Gamma(-a)\Gamma(-b)}{\Gamma(1-a-b)},\quad c=-a-b.
]
Its value at zero is π²/2, and its forward limit is π tan(πa/2)/a (derived independently in MODULAR.md and DISK-MOMENTS.md). The ratio of initial forward D⁴F⁴ coefficient to F⁴ is π²y/12. If the model slope mean is R then this ratio is π²R/12, so R0=3f/π with f=−log(y|η|⁴) reproduces the corrected log-eta benchmark and κ times the hostile half deformation with prefactor 6/π gives ratio πκ/2 times y^(-1/2)e^(-2πy). This is the required relative κ shift since the undeformed charge-one ratio is π/2 e^(-2πy). These values agree with SWY (3.16),(5.3), not the inconsistent printed (5.4).

At a=N positive integer,
[
 \Gamma(-a)\sim\frac{(-1)^{N+1}}{N!(a-N)},\quad
 \frac{\Gamma(-b)}{\Gamma(1-N-b)}=(-1)^{N-1}\prod_{j=1}^{N-1}(b+j).
]
Accounting for the scalar minus sign and converting to the (N−a)^(-1) convention, G has residue
[
 \frac{1+(-1)^{N-1}}{N!}\prod_{j=1}^{N-1}(b+j).
]
The third cyclic term is regular at generic b. Thus every even level is absent; for odd N, the residue is twice the product/N!. At N=1 this scalar is 2, independent of b. At N odd the angular polynomial is even under b↔c. This reproduces the hostile agent's residue formula independently, with sign and orientation. The full amplitude multiplies the same SWY kinematic tensor K (neutral helicity components ∝⟨12⟩²[34]²). For scaled slopes the angular variable at a=N is still b=−N(1−cosθ)/2. The full physical pole residue, in units of inverse physical pole denominator, gains a positive slope-dependent multiplier; positive rescaling preserves tree-level residue positivity in every polarisation/partial-wave channel of the physical tree disk. A Legendre test of an isolated scalar factor is not by itself proof of photon helicity partial-wave positivity, but inheriting the full known tree disk gives the needed conditional statement.

For slopes √xγ/r with odd r=5,7, the physical pole occurs at rN/√xγ (N odd). It is an existing unscaled odd level. A strictly positive unscaled coefficient ensures no original level is removed. **Fixed-residue qualification:** changes to κ redistribute only 5- and 7-scaled towers. Each named primitive tower's N=1,3 contribution is independent of κ, and no *total* pole residue below the invariant energy 5/√(maxγ xγ) changes. But aggregate residues at accidental inter-tower degeneracies can vary even when one summand is N=1 or 3. For instance, τ=5i has x_(1,0)=5 and x_(0,1)=1/5, so N=5 of (1,0) coincides with N=1 of (0,1), at s=√5. The (1,0) scaled-r=5 pole contributes to the aggregate residue there. Do not assert all physical first/third poles of all named towers are invariant as aggregate residues across couplings. The stronger first/third tower-resolved statement and the global lower energy statement are valid.

## 2. Orbit, clip and positivity

With xγ=y/|m+nτ|², γ primitive modulo sign, define Pγ∝exp(−8π/xγ)>0, μ=Σ Pγ xγ. The lattice reindexes under SL(2,Z). The sums converge locally normally since the exponent is a coercive quadratic in (m,n) on compact τ sets. They are real analytic (in a sufficiently small complexification neighbourhood of coordinates (Reτ,Imτ), coercivity persists and gives common majorants). μ>0. The denominator is positive. The same argument works at elliptic points and seams, so no choice of a discontinuous preferred primitive charge has been made.

In the cusp the (1,0) orbit weight before normalisation is e^(-8π/y)=1+O(1/y). For n≥1, irrespective of primitivity,
[
 \sum_{m\in\mathbb Z}e^{-8\pi|m+n\tau|^2/y}
 =e^{-8\pi n^2 y}\sum_m e^{-8\pi(m+n\Re\tau)^2/y}
 =O(\sqrt y\,e^{-8\pi n^2y})
]
uniformly in Reτ, using a Gaussian integral plus two maxima per row. Summing over n≥1 gives O(√y e^(-8πy)). Since every such xγ≤y, μ/y=1+O(√y e^(-8πy)) uniformly (μ−y=O(y^(3/2)e^(-8πy))). This estimate by itself need not suppress every Fourier coefficient relative to every fixed-charge instanton, but **μ cancels from the intended target moment** after clipping.

For real z and η>0, let χη(z)=½(1+√(z²+η²)−√((z−1)²+η²)). Its range is strictly (0,1) because |d√(v²+η²)/dv|<1. It is real analytic as the roots have strictly positive arguments. For 0≤z≤1, the inequality |√(u²+η²)−|u||≤η gives |χη(z)−z|≤η (in fact η/2). Set η=exp(−|j(τ)|²), positive analytic modular invariant, and L=1−(1/25+1/49)/2=1188/1225; D=1/25−1/49=24/1225.
[
 w=\chi_\eta((1-R_0/\mu)/L),\quad
 d=w\left[\chi_\eta(1/2+\kappa h/(\mu D w))-1/2\right].
]
The three probabilities are 1−w,w/2+d,w/2−d; they are strictly positive and sum one everywhere, for any fixed real κ since χ never attains its endpoints. Their exact spectral moment is Rκ=μ(1−Lw+Dd). The functions are real analytic and modular invariant: η, μ, R0, h are, and w never vanishes. Exponentially tiny floating-point probabilities near boundaries must not be mistaken for zeros.

As y→∞, R0=y−(3/π)log y+O(e^(-2πy)), hence z=(1−R0/μ)/L=(3/(πL))(log y)/y+O(e^(-2πy)/y+√y e^(-8πy)) lies strictly between 0 and 1 uniformly. η=exp(−|j|²) is super-exponentially small as |j|∼e^(2πy), also uniform. Thus w=z+O(η). In particular μ w∼(3/(πL))log y. The hostile h is O(y^(-1/2)e^(-2πy)), so 1/2+κh/(μDw) lies in (1/4,3/4) for every fixed κ and sufficiently large y. The second clip gives d=κh/(μD)+O(wη). Consequently
[
 R_\kappa=R_0+\kappa h+O(y\eta)
]
uniformly in x near the cusp. The residual is smaller than y^(-A)e^(-2πky) for every finite A,k, even after Fourier projection; unlike a bare algebraic bound for μ, it meets all fixed-charge leading requirements. Neither equality Rκ=R0+κh nor full modular positivity of that prescribed R0+κh at strong coupling is claimed: clipping deliberately changes the value there. This is an asymptotic-data-preserving model, not an exact global realization of the unclipped R755 coefficient. The earlier MODULAR.md construction establishes exact equality globally for the R755 deformation under a small |ε| condition, at the price of reallocating first-pole strength.

If using tanh instead of the second clip, d=(w/2)tanh(2κh/(μDw)) is equally analytic and strictly within bounds. Its ordinary cusp error is O(h³/(μw)²)=O(y^(-3/2)log^-2y e^(-6πy)); for higher fixed charge one would also need a weighted Fourier estimate, not just this uniform bound. The double clip above avoids that complication.

## 3. All fixed-charge asymptotics of the alternate modular h

The hostile alternative uses
[
 Y=\frac1{4\pi}\log(2+|j|^2)>0,\qquad
 h=\frac6\pi\frac{j+\bar j}{1+|j|^2}\frac1{\sqrt Y}.
]
At every interior τ these are analytic real invariant functions; j may vanish but denominators are positive. At the cusp write q=e^(2πiτ), J0(q)=qj=1+744q+196884q²+…, ζ=1/j=q/J0(q). Then
[
 (j+\bar j)/(1+|j|^2)=(\zeta+\bar\zeta)/(1+|\zeta|^2),\quad
 Y=y+\frac{\log(J_0(q)\overline{J_0(q)})+\log(1+2|\zeta|^2)}{4\pi}.
]
All factors other than the prefactor y^(-1/2) possess convergent powers of the two independent variables q,qbar in a fixed sufficiently small bidisc around zero, with coefficients uniformly bounded for large y (choose log branches at 1 and use Cauchy estimates). Terms from the expansion of Y^(-1/2)/y^(-1/2) other than the constant 1 are O(1/y) in this analytic norm. Every monomial q^m qbar^n of Fourier charge k has m+n≥|k|, and matched opposite charge pairs have m+n≥|k|+2. The pure q coefficient at k≥1 is a_k from ζ(q); notably a_1=1, and all other corrections in the fixed-charge coefficient have either an additional 1/y or at least |q|². Hence
[
 h_k=(6/\pi)y^{-1/2}e^{-2\pi|k|y}[a_{|k|}+O_k(y^{-1})+O_k(e^{-4\pi y})].
]
h0=O(y^(-1/2)e^(-4πy)) because no constant monomial exists. These statements, together with the super-exponential clipping error, hold for all fixed nonzero charges, not just k≤3. They preserve all leading instanton coefficients of the corrected log-eta benchmark, leave all target algebraic/log perturbative terms unchanged, and shift the relative charge-one half-order by κ. This alternative differs from literal H_{1/2} of R755 at other charges and away from the cusp.

All leading higher-derivative **tree** moments also match the disk: P_(1,0)→1, w→0, d→0; the other slopes therefore have vanishing relative weight. Subleading perturbative coefficients of other derivatives are not fixed and should not be claimed.

## 4. Analyticity and arc caution

The actual ansatz is a positive sum of complete rescaled tree disks, not an amplitude with known physical finite-coupling residues. On compact subsets off pole hypersurfaces, primitive weight sums converge normally (small slopes uniformly approach the regular disk expansion). Thus the mathematical ansatz is meromorphic in s,t,u on the kinematic plane, with locally finite real pole loci, real analytic modular coefficient functions, crossing and the original four-point tensor. At fixed τ, the strictly positive probability weights and tree tangent expansions yield a convergent positive forward moment representation. There is no hidden massless abelian disk pole after adding cyclic orderings. The final HOSTILE.md additionally supplies a concrete nonforward unsubtracted scalar dispersion for fixed t∈(−1/a_max,0). This **can be justified**: for z=at∈(−1,0), the residue above is positive and bounded by 2/N (each h+z<h); choose large rectangular Cauchy contours with vertical sides a fixed distance from both the integer s and shifted u pole lattices, possible for fixed z, and horizontal imaginary heights growing with the radius. Reflection and Stirling give each gamma quotient in G an O(|as|^(z−1)) bound on these contours. The Cauchy arc of one stripped disk vanishes. Its pole expansion then is
\[
 G_a(s,t,u)=\sum_{N\ge1,\,N\;\mathrm{odd}}R_N(at)[(N-as)^{-1}+(N-au)^{-1}].
\]
For every compact kinematic set away from poles, all sufficiently small slopes have |as|,|au|≤1/2, so their terms are bounded by 8/N². Larger slopes occur only finitely many times. Therefore the orbit and pole sums commute normally. For a nonreal ray bounded away from the positive and negative real axes, N−au=N+at+as, with N+at≥δN, δ=1+a_max t>0 at this fixed transfer; the standard angle inequality |A+v|≥cθ(A+|v|) for A>0 and arg(v) away from π, similarly N−as, furnishes a slope-independent majorant proportional to 1/N². Dominated convergence establishes the stripped large-s decay on these sectors. This is exact nonforward spectral representation/sector control, not a global uniform near-real contour proof for the infinite weighted amplitude.

Each fixed-slope disk has ordinary Regge behaviour in non-real sectors; this statement for each member does not establish uniform estimates on the entire orbit sum near the real axes or the physical unsubtracted arc terms. At fixed negative t in a sector bounded away from both real directions, gamma asymptotics give a scalar falloff O(|as|^(at−1)) for each fixed positive slope a. Constants can grow as a↓0 and the full t-channel forward limit needs care. A uniform contour proof across all slopes, including near arbitrarily numerous real poles, was not performed. The underlying physical D3 amplitude includes massless open and bulk channels and potential finite subtractions; no claim that this artificial meromorphic representation equals that amplitude is warranted.

The resulting countermodel survives all stated mathematical checks with the aggregate-pole qualification. It cannot force the actual sqrt(g) coefficient to vanish or not vanish. Independent crossing/pole/positive forward representations remain underdetermined unless stronger actual physical input is imposed.

Independent `check_rev_orbit.py` passed numerical gamma residue checks for levels 1–12 at three angular values, clip interior/exterior checks, a direct Gaussian primitive lattice cusp deficit test with a rigorous analytic upper bound, and the exact τ=5i degeneracy example. These supplement, not replace, the proofs.
