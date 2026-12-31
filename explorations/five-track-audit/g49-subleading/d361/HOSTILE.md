# D361 hostile check: fixed-spectrum nonforward positivity does not determine the square-root term

**Verdict:** not a physical D3 computation. There is a strong counterfamily to the proposed constraints: real-analytic SL(2,Z)-invariant, crossing-symmetric four-point functions with the complete Abelian maximally supersymmetric open-string tensor, fixed pole *locations*, fixed light pole *residues* across family members, positive full tree residues, and convergent nonforward fixed-transfer dispersion. Their protected F4 coefficient and all perturbative powers of the chosen D4F4 target are identical; the leading charge-one coefficient is SWY's (3.16), but its relative half-order can have either sign or vanish. This is a mathematical model of spectral data, not a unitary all-loop string S-matrix, nor a claim that the M/IIB physical spectrum follows it.

## 1. Source and normalization

Read SWY [2602.21281v1](https://arxiv.org/pdf/2602.21281v1) (3.16),(5.1),(5.3), final two paragraphs of §5, and [2601.11705v1](https://arxiv.org/pdf/2601.11705v1) Appendix D (D.1)–(D.7). The latter actually finds no nonlinear constraints on Abelian higher-derivative four-point coefficients from six-point SUSY Ward identities through O(s^7), unlike the color-ordered SYM problem. This is a bounded-order result, not an all-orders general theorem. [2412.13368](https://arxiv.org/pdf/2412.13368) §5.1, §6.2–3, (6.1)–(6.3) describes stripped Abelian super-DBI as a genuine 0-subtraction dispersive benchmark and notes that fixing low-mass coupling/gap gives small numerical islands, not an exact D=4 uniqueness theorem. Primary PDFs were downloaded and read; hashes respectively d4bfb258a616a137e588aa2fe49b799b5a7d8a073f924c37dab436c3fe79ba99 and 4a92d7c5e9910b9ebd116a2043a6fcf6e4853b8b94b5bfde093e4d2ac27e44c1 for the latter two. SWY itself explains that an independent mixed open-bulk D-term at the target derivative order prevents the usual protected differential equation argument.

Use dimensionless Planck invariants s,t,u with s+t+u=0, y=Im τ. For any a>0,

```
G_a(s,t,u) = -[ Γ(-as)Γ(-at)/Γ(1+au)
                +Γ(-at)Γ(-au)/Γ(1+as)
                +Γ(-au)Γ(-as)/Γ(1+at) ].
```

Multiply by SWY's tensor K and 32π Mpl^-4. At fixed τ this is the complete Abelian four-point superstring tree tensor with rescaled positive tension and overall positive normalization (adjusting the open gauge coupling to keep F4 fixed). The stripped expansion is π²/2 + π⁴ a²(s²+t²+u²)/48 + …. Thus F4=16π³ Mpl^-4 K, coefficient of D4F4=(2/3)π^5 Mpl^-4 a². At weak coupling the disk slope a=√y; SWY k=1 leading charge coefficient 4π⁴ Mpl^-4 requires the first complex Fourier coefficient of the effective slope moment to be (6/π)e^-2πy. Gauge invariance follows from K (a product of field strengths) and a full N=4 superamplitude exists for every G_a. Neutral four-photon tensor has zero electromagnetic duality phase. All individual tree amplitudes and positive linear combinations satisfy four-point linear SUSY Ward identities and permutation-crossing. This does not compute their interactions with dynamical bulk fields or impose nonlinear soft Ward identities on a single common six/more-point amplitude.

As a simpler warmup one could shift a² itself by any modular half-order target. That changes masses. The following construction deliberately avoids that weakness.

## 2. A global invariant fixed-spectrum construction

Index primitive integer pairs γ=(p,q) modulo common sign. For each τ in the upper half-plane define

```
aγ = √y/|p+qτ|,   Xγ=aγ²,
Wγ = exp(-8π/Xγ)/Σγ' exp(-8π/Xγ'),
μ = Σγ Wγ Xγ > 0.
```

SL(2,Z) permutes primitive pairs. Both μ and the orbit-summed amplitude are invariant. At each τ the sums converge absolutely since 1/X grows quadratically along lattice directions and X has finite maximum Xmax. At the weak cusp only (1,0) has q=0: it gives X=y, W→1. For |x|≤1/2, q≠0 terms are suppressed by exp[-8π(q²y+(p+qx)²/y)]; summing p is O(√y) times the first q exponential by Gaussian bound. Thus μ=y+O(poly(y)e^-8πy) uniformly on the cusp. Nothing here assumes this is a physical (p,q)-string spectrum; it uses only the familiar invariant tension orbit as a set of model masses.

For odd r=5, b=7 define three convex families of amplitudes

```
Aτ = Σγ Wγ [ (1-w) G_{aγ}
              +(w/2+d) G_{aγ/r} +(w/2-d) G_{aγ/b} ],
L = 1-(r^-2+b^-2)/2 = 1188/1225,
D = r^-2-b^-2 = 24/1225,
Rτ = μ[1-Lw+Dd].
```

Rτ is the effective slope moment giving D4F4. If 0<w<1, |d|<w/2, all weights positive. The open Abelian tree poles are odd-positive-integer multiples of 1/aγ in mass squared. The subtrees with aγ/r and aγ/b have poles at a subset of the base tower because r,b odd. Thus this construction adds no pole locations to the parent orbit. The gap is 1/a_max. At all masses squared below r/a_max, the residues are independent of d exactly: subtree poles start at r/a_max. In particular the lowest two string-like levels of the maximum-slope tower retain fixed residues. By choosing arbitrarily large odd r,b we preserve any finite low-pole window across the family. Other primitive towers can overlap, but the preceding global inequality still holds. We do not assert that the chosen baseline low-pole residues are the exact finite-coupling D3 values.

A real-analytic modular calibration with a known cusp expansion is

```
r0 = -(3/π) log(y |η_Dedekind(τ)|^4)
   = y -(3/π) log y + (6/π) Σ_{k≥1} σ_-1(k)(qτ^k + qbarτ^k),
J = 2 Re j(τ)/(1+|j(τ)|²),
Y = log(2+|j(τ)|²)/(4π),
H = (6/π) J/√Y.
```

Here qτ=e^{2πiτ}, qbarτ=e^{-2πi τbar}, j=qτ^-1+744+… . These are globally analytic real functions, including at j=0 because Y>0. J=qτ+qbarτ+O(e^-4πy) and Y=y+O(e^-2πy), so H's k=1 coefficient is (6/π)y^-1/2 e^-2πy, with no perturbative power or leading y^0 charge change. At every fixed charge k, its expansion has only terms with qτ^m qbarτ^n times inverse half-integer powers; hence the leading qτ^k term, if present, is at most y^-1/2. r0 is the log-eta model, not a claim of exact SWY multi-instanton data: SWY printed k>1 disagrees with it, and the repo studies that discrepancy. The proof below works without alteration for any smooth real-analytic invariant r0 with the same leading y−(3/π)log y asymptotics (e.g. a target incorporating revised leading higher-charge coefficients). It leaves *whatever calibrated r0 is supplied* unchanged at all perturbative powers and leading fixed-charge terms.

For global positivity, let ε(τ)=exp(-|j(τ)|²)>0 and define

```
Clipε(z) = [1+√(z²+ε²)−√((z−1)²+ε²)]/2,
w = Clipε((1−r0/μ)/L),
d = w[ Clipε(1/2+κH/(μ D w)) − 1/2 ].
```

This is real-analytic, invariant for finite τ and real κ. Clipε is strictly between 0 and 1 because the difference of the two smooth norms has absolute value <1. Consequently both subweights and the parent weight are strictly positive. For z in (0,1), Clipε(z)=z+O(ε²/min(z,1−z)), from rationalizing the two square roots. In the cusp w_target~(3/(πL))log y/y, while H/(μ D w) goes exponentially to zero. Therefore ε is superexponentially small in y, first argument is in (0,1), second tends to 1/2, and

```
Rτ = r0 + κH + O(poly(y,1/log y) exp[-2|j|²]).
```

The uniform error over x is beyond every fixed exponential e^-2πky. This **double clip** avoids need to prove the Fourier suppression of nonlinear tanh corrections in the infinite orbit. For the explicit r0, the D4 coefficient is consequently full tree y−(3/π)log y plus, at charge one, 4π⁴ e^-2πy[1+κ/√y+o(y^-1/2)] in SWY normalization. κ=0,+1,-1 all meet the same constraints. A finite change in κ alters no perturbative powers, no leading charge data of r0, no pole locations, and no light residue below r/a_max. Each model shares a protected F4 coefficient exactly because convex weights sum to 1 and G_a has constant F4. The first subtree weights at the cusp vanish as log y/y, so all ordinary leading disk higher moments also match.

## 3. Nonforward dispersion and full tensor positivity

At fixed a, let x=as, z=at. In the convention 1/(n−x), gamma residues from the first and third channels sum to zero for even n, and for odd n give

```
R_n(z) = 2 ∏_{h=1}^{n−1}(h+z)/n! .
```

In the physical s-channel z = −n(1−cosθ)/2. This is even in cosθ for odd n. Multiplying by the supersymmetric tensor restores all polarizations. Positive residues in full Hilbert-space components are inherited nonperturbatively in a (at *tree level*) from the actual open-string amplitude Eq(D.4), with positive rescaling of tension and coupling; not inferred from scalar forward positivity. Independently the script expands each stripped scalar residue in exact rational Legendre coefficients through n=25 and finds all nonnegative. The primary source [2412.13368] §5.1 explains why the scalar stripping is compatible with positive partial waves. This finite explicit check is not a proof at all n; original physical tree factorization supplies that part. Each summand is crossing-symmetric; convex sums preserve linear tree dispersion/crossing null constraints and PSD residue matrices for all photon polarizations. They need not solve nonlinear all-loop optical theorem equality.

At fixed τ choose −1/a_max < t < 0. Since z∈(−1,0), 0<R_n(z)≤2/n. For each G_a the exact unsubtracted stripped dispersion is

```
G_a(s,t,u)=Σ_{n positive odd} R_n(at)[(n−as)^-1+(n−au)^-1].
```

To derive it: sum s- and u-channel poles of one gamma tree at fixed negative t, and close rectangular contours avoiding the poles at integer x and −at−integer x. By Stirling's ratio Γ(z+c)/Γ(z+d)~z^{c−d} and reflection, each gamma term is O(|x|^{at−1}) on those rectangles: B(s,t) near positive-real x acquires a bounded sine ratio, B(u,t) similarly at negative-real x, and B(s,u) a bounded inverse sine from reflection. Thus there is no constant/polynomial contour contribution. The residue series converges absolutely for compact s away from poles. In the infinite orbit sum, for small enough a depending on the compact s set the denominators have absolute value ≥n/2, so 8/n² suffices as a uniform majorant. There are only finitely many aγ above any fixed positive threshold. The sums and dispersion therefore interchange absolutely at fixed τ, away from the discrete pole set (finite poles in bounded compact regions). At large s on the imaginary ray, or in any fixed sector away from real axes, denominators give a uniform C/n bound and each summand tends to zero; dominated convergence gives stripped decay. No assumption of a uniform arbitrary near-pole contour for the whole infinite orbit is used; the explicit convergent spectral representation itself is the dispersive statement. Full tensor has at most two powers of s at fixed t, so the corresponding tree two-subtraction statement applies. Finite-t constraint is stronger than a forward probability distribution: all angular residues and crossing null relations are retained in a concrete full amplitude.

Forward t→0 is exact: G_a(s,0,−s)=π tan(π a s/2)/(a s)=Σ_{odd n}4/(n²−a²s²). All normalized positive moments exist, and the mixed tree family has the same F4 and the deliberately different D4 moment. Higher moments vary, so any *measured exact higher moment* can constrain it. Merely their perturbative leading values, crossing null equalities or strict interior positivity bounds cannot exclude exponentially small changes. The root's `DISK-MOMENTS.md` and script were cold-read and rerun: the moment normalization, Cauchy–Schwarz slack π⁴R²/720, and sharp relaxed total-variation median bound check. The signed charge Fourier mode need not be positive; no independent charge-one optical positivity follows from the full axion-dependent density.

## 4. First missing physical equality / actual way to settle it

The toy constrains no exact physical masses or residues beyond sharing fixed locations and a chosen finite low spectral window *between its own members*. The model represents tree amplitudes with deliberately moduli-dependent weights; there is no demonstrated actual D3 UV Hilbert space, instanton calculus, nonlinear bulk SUSY, nonperturbative all-loop factorization or exact causal completion. Actual massive open strings may be unstable; actual massless bulk and brane cuts must be subtracted in one physical scheme. The charged hard coefficient can be extracted from a physical signed spectral moment only once the high-energy arc, local contact/subtraction and charge-dependent massless threshold are accounted for. The existence proof rules out inferring the desired coefficient from four-point analyticity/tree positivity, crossing, S-duality, protected F4, known leading disk data and generic higher-moment/null constraints *alone*, not from all possible additional physical data. To close, one needs an equality fixing the first charged moment of the actual absorptive measure including finite hard subtraction, or an independent exact D-term relation/string spectrum and residues at the same nonperturbative accuracy. No physical D3 half-order value obtained; do not report this as a physical counterexample or new physical nonzero result.

## Reproduction and attribution

`python check_d361_hostile.py` uses SymPy and mpmath. Exact residue coefficients up to n=25, four forward zeta moments, modular seed leading coefficients, normalization, and fixed-spectrum coefficient algebra pass. Numerical S,T invariance, first Fourier coefficient, crossing, clip and finite orbit truncation checks corroborate but do not prove the analytic statements. The entire derivation and model are AI-generated, not externally validated. No source code from the research repo was changed by this subagent. The primary sources' known positivity/DBI residue properties are not new results. Novelty of this exact toy construction has not been established.
