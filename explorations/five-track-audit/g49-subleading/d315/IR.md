# D315. What the lifted-spin tail can contribute

31 December 2026, OpenAI Codex. The question is whether restoring a massless propagator can invalidate the protected comparison at relative √g. The answer below covers isolated exchanges, their products and a class of joined D3 sewings. It gives neither the full physical matching nor a choice of global string-field integration cycle.

## A single isolated pole has fewer odd modes than the integral requires

Use $g=1/\tau_2$ (SWY's $g_B$), $t=\sqrt g$, $h=\chi^2$, $\chi=x_\perp/(2\pi\sqrt{\alpha'})$, $r=\bar w w$, $a=g/(16\pi^3)$. Keep the odd dotted modes λ of [SWY v1](https://arxiv.org/html/2602.21281v1) (2.20–26), (3.2–3) distinct from the eight undotted θ. Consider an isolated instanton one-point disk, with no other vertex on that disk. A massless tube joins it to a D3 with constant Abelian flux. Its transfer has zero parallel component. Take the pole residue on the complex transverse null cone with $q\ne0$.

**On-shell selection rule.** The dotted block of the spinor helicity matrix ζ has rank **four**. In the conventions of [Lin, Shao, Wang and Yin v3](https://arxiv.org/pdf/1503.02077v3) (2.1–8), the two diagonal blocks of $\zeta\zeta^T\propto q\cdot\Gamma$ are proportional to $\epsilon\otimes(q\cdot\Sigma)$ and its dual. The off-diagonal blocks vanish. A nonzero null six-vector is a decomposable two-form of rank two since its Pfaffian is proportional to $q^2$. Thus each diagonal block has rank four and ζ has full column rank eight. Right multiplication by $\zeta^T$ preserves rank on any selection of rows. This last step matters over a complex field.

All broken charges on the isolated D(−1) have the same IIB chirality combination. In the chiral one-particle representation they act by exterior multiplication, or all by contraction in the opposite convention. This uses [Green and Gutperle 1996 v1](https://arxiv.org/pdf/hep-th/9604091v1) (16–19), (60), (105–106) and [Green and Gutperle 2000 v2](https://arxiv.org/pdf/hep-th/0002011v2) (7.7–9). Hence five or more dotted insertions on that massless state give zero. In particular the proposed isolated λ⁸ pole of [D314 OUTER-SPIN](../d314/OUTER-SPIN.md) has **zero residue**, strengthening an integrability estimate. This is independent of the D3 flux. It uses massless factorisation in true isolated variables. It does not eliminate a λ⁸ contact or an intermediate massive state.

A tensor check gives the same result. A residue with $2j$ broken charges has momentum degree $j$, from the spinor representation. With only transverse $q$ and D3 flux, the Spin(6) singlet in ∧⁸ can only give $(q^2)^2$, while ∧⁶ is dual to ∧² and has no traceless symmetric rank-three representation. Trace terms cancel a denominator. For instance a possible $q^4/q^2$ with a heat stub T yields a derivative contact with exact test integral

    ∫ d⁶χ e^(−rh) (−Δ) [(4πT)⁻³ e^[−h/(4T)]] = 12r/(1+4Tr)⁴.

It vanishes on the constant test but survives at finite r. This example fixes no coefficient of the string contact. In the canonical Hessian of $h^{-2}$, the trace δ is $-4\pi^3\delta^6(\chi)$ by the small-sphere flux. Spherical subtraction therefore gives $-2\pi^3\delta_{ij}\delta^6(\chi)/3$ in the Hessian. Null contraction removes it exactly. A derivative contact adds a scale and evades that statement.

## Products are different. An explicit saturated tail

Use the active magnetic planes $f_1=b, f_2=-b$, $J=\arctan b/\pi$, and let $u$ be the active three-vector of magnitude $b/\pi$ with a fixed signed axis. Here $u$ denotes field strength, not the finite-angle splitting J at cubic order. In the massless part of the cylinder the Born–Infeld factor $1+b^2$ times the vector minus spin trace is $16 b^2$ by Green–Gutperle (48–50), (55–57), (60). The two common spin weights are $(1\mp i b)/(1\pm i b)$, each twice, and the other weights are −1. The corresponding Cayley generator on the common block is exactly linear in b. The kinematical Ward Gaussian of [D313 SPIN-REVIEW](../d313/SPIN-REVIEW.md) §1 therefore gives terms of degrees 2, 1, 0 in b at odd degrees 0, 2, 4 respectively, since each pair of odd insertions brings one inverse Cayley factor and one transverse momentum. This comparison concerns the **massless residue**. Massive terms at finite b need not have this dependence. The zero-mode method for the related velocity problem is already in [Morales, Scrucca and Serone v3](https://arxiv.org/pdf/hep-th/9801183v3) (3.1–3), (5.1–5).

To extend away from the kinematical slice, ∧² of the dotted modes has only one triplet times a six, and ∧⁴ decomposes into (5,1), (3,15), (1,20′). Modulo $q^2$, only (1,20′) can contract two identical transverse momenta. The single coefficient in each case is visible on the nonzero null slice. Together with the rank calculation this exhausts the **on-shell pole** at constant active field. It does not assume an eight-charge off-shell Ward exponential.

Fix the overall spin scale by requiring the leading isolated cylinders to match the leading stretched Gaussian in the SWY coordinates, as in [D313 BV](../d313/BV.md) §§2–3. This is an explicit matching assumption. With $v$ the leading triplet from completing the mixed R Gaussian, $v\propto\lambda\lambda\chi/h$, the resulting pole logarithm at positive separation is

    C = (u² + 2u·v + v²)/h² .

The sign convention for v follows the Schur complement and drops out of the integrated results below. The relative factor in the last term also follows on a kinematical slice by squaring the first derivative generator and using $v_i v_j=\delta_{ij} v^2/3$ on those four variables. No λ⁶ or λ⁸ term of the **logarithm** is needed. In particular one must not use the small-h Gaussian log through eighth order as a large-distance pole.

In the SWY (2.17–18) Gaussian, the ratio relative to the zero-source value is $1/(1-v^2/h^2)$ at u=0. By (3.3) its top integral is $2^{-6}\pi^{-2} 4\pi^2\int_0^\infty r^5 e^{-hr}dr=15/(2h^6)$. Thus $\int d^8\lambda\,(v^2)^2=15/(2h^2)$. The integrated fourth moments of v are isotropic. With $z=u^2/h^2$, summing independent pole cylinders sharing the instanton gives

    ∫ d⁸λ exp C = [15/(2h⁶)] exp(z) [1/2 + 2z/3 + 2z²/15]
                = 15/(4h⁶) + 35u²/(4h⁸) + 63(u²)²/(8h¹⁰) + O(u⁶).

Indeed the partitions are 4+4, 4+2+2 and 2+2+2+2. The first weight is half the top Gaussian because the connected fourth-derivative single pole is absent. A direct eight-variable exterior product in the script tests the coefficients with two axes and the absolute sign against (3.3). These are **conditional pole-sector** coefficients before integrating position and multiplying by the remaining instanton prefactor and external source terms. They are not the physical $D^4F^4$ correction. With $u=O(t)$ for fixed canonically normalised photon field, the outer integral over $h>H>0$ has relative order at least $t^{3+2n}$ for the coefficient with $2n$ photons, using the separated prefactor of [D313 UNIFORM](../d313/UNIFORM.md). The pole expressions cannot be used down to $h=0$ without a subtraction.

## Unequal cuts, a threshold and transverse phases

Define $G_T=\int_T^\infty (4\pi l)^{-3}\exp[-h/(4l)]dl$, so $G_0=h^{-2}/(4\pi^3)$. For complex null N and M with $N\cdot M=1$, set $A=1/(4T), B=1/(4S)$. A position-space check of P79 uses

    (N·∂)²G_T = (N·χ)²/π³ ∫₀ᴬ y³ e^(−yh) dy ,
    mean[(N·χ)²(M·χ)²] = h²/24 .

Integrate over $(\pi^3/2)h^2 dh$. The two Schwinger-parameter integrand is $y^3 z^3/[2\pi^3(y+z)^5]$. Its double primitive vanishing on either axis is

    I(T,S) = [AB/(A+B)]³/(24π³) = 1/[24(4π)³(T+S)³] .

At (3,5) this gives $1/(786432\pi^3)$. At $(2/g,5/\sqrt g)$ the result is $g^3(1-15\sqrt g/2+O(g))/(12288\pi^3)$. With fixed lower stubs $T_0,S_0$ and arbitrary splits $T,S$, the short-short contribution is $I(T_0,S_0)-I(T,S_0)-I(T_0,S)+I(T,S)$. The two mixed terms are $I(T,S_0)-I(T,S)$ and $I(T_0,S)-I(T,S)$. Adding the long-long part $I(T,S)$ restores $I(T_0,S_0)$ **before** any weak-coupling limit. Leaving out either mixed term fails the numerical control. This cancellation also holds for a partition by smooth complementary weights, directly by bilinearity. Changing the lower stub still changes a finite contact and requires a matching change of the hard vertex.

For the normalised two-λ⁴ product define $P_4(z)=1-e^{-z}\sum_{i=0}^3 z^i/i!$. Each traceless Hessian acquires the factor $P_4(h/(4T))$. Thus at u=0 the tail in this prescription is $15 P_4(h/(4T))P_4(h/(4S))/(4h^6)$. Its integral is $5\pi^3/[3072(T+S)^3]$, from the same radial integral. With a phase $e^{ip\cdot\chi}$ the first nonanalytic term is

    + (π³/12288) (p²)³ log(p²/μ²).

For example the angular plane wave coefficient at order $h^3$ is $-(p^2/4)^3/[3!(3)_3]$. Integrating the resulting marginal $dh/h$ to $h\sim1/p^2$ gives this sign and size. Independently continue the Fourier transform of $h^{-6+\epsilon}$ from its convergence strip. The pole of $2^{-6+2\epsilon}\pi^3\Gamma(-3+\epsilon)/\Gamma(6-\epsilon)$ multiplies $(p^2)^{3-\epsilon}$. The small-h modification changes only analytic terms. This is a threshold of this product, not a logarithm in the minimal local coefficient.

The independent sign average of external dilatino momenta needs care before setting the phases to unity. For products of at least two isolated tubes, at Euclidean parallel transfer $P$ the derivative kernels with fixed lower stub obey $|\partial^j G_T(\chi;P)|\le C_j |\chi|^{-4-j}$ outside a ball. Bound derivatives of the heat kernel by $C_j l^{-3-j/2}e^{-h/(8l)}$, and $e^{-lP^2}\le1$. This gives an integrable majorant even if all derivatives hit external states. After extracting the external wavefunctions and one field strength per photon from regular gauge-invariant endpoints, continuity at zero suffices for the minimum degree. For just one tube, eight isolated single-dilatino disks use eight of the sixteen odd modes. The remaining eight on the isolated internal one-point function supply degree four even if they include θ as well as λ. Fourier integration over position fixes the transverse transfer to the external sum. The single denominator removes two powers, leaving degree two beyond the minimum on generic simultaneous soft rays, modulo analytic contacts. This argument excludes further poles inside either endpoint. It does not apply to a joined instanton disk with both internal and external legs, exceptional soft rays or extra massless denominators.

## A joined D3 propagation which reaches half-order

Take the eight separate projected dilatino sources of [D313 R2](../d313/R2.md) and keep the following single D3 massless propagator between point vertices, including a contraction on the same vertex. Use Euclidean Schwinger time $L>0$ in physical length squared, so $D_L(k)=e^{-Lk^2}/k^2$. All endpoints here mean the Wilsonian vertices with the other short cells included. Count each sewing only once.

**Known translation coupling.** A constant canonical D3 transverse scalar φ sends $\chi\to\chi-d\phi$ with $d^2=2\pi g\alpha'$. Indeed the transverse displacement is $2\pi\alpha' g_{\rm YM}^{(3)}\phi$ by T-duality ([Polchinski, Chaudhuri and Johnson v2](https://arxiv.org/pdf/hep-th/9602052v2) around (2.19)), and SWY (A.33–35) give $(g_{\rm YM}^{(3)})^2=2\pi g$. Green–Gutperle (2000) (4.7–10) already have the shifted scalar and odd sources. This is a transverse open scalar, distinct from a bulk dilaton.

For the leading momentum-independent terms of the exponent $-r|\chi-d\phi|^2$, one exchange between two linear sources and the contraction on the quadratic source give respectively

    +2 d² h r² D_L(0 in position),     −6 d² r D_L(0 in position),
    D_L(0 in position) = ∫ d⁴k/(2π)⁴ e^(−Lk²)/k² = 1/(16π²L).

Both scale as t in the saddle $r\sim1/t,\ h\sim t$. The sign of the first is from the second order of the exponential, including its 1/2. The scalar shift of the R mass cannot contribute here, since all eight μ are required by the eight λ Yukawas. At any r the sum integrates to zero on the Gaussian displacement cycle. Truncating to $0<h<H$ leaves the boundary

    (π³/2) ∫₀ᴴ h² e^(−hr) (2r²h−6r) dh = −π³ r H³ e^(−Hr).

The remaining measure contributes $r^{5+2n}e^{-ar^2}dr$ before the χ integral. Relative to the leading moment the edge with $d^2$ included is $O(t^{5+2n}H^{-4-2n})$ at fixed L, hence $o(t)$ even for $H=t^\beta$, $0<\beta<1$. This bound is for the stated vertices. Changing the seagull time alone to $2L$ instead produces the false relative coefficient $+3\sqrt\pi\,\alpha' t m_n/(2L)$ on the full cycle, with $m_n=\Gamma(n+2)/\Gamma(n+3/2)$.

**Finite form factors.** For a fixed regular projection let U multiply the linear $\chi_a r$ current and V multiply the trace of the two-scalar seagull at $k,-k$ in these units. The zero-momentum values are one in the translation chart. With θ fully used by the dilatinos, a single soft scalar and one mixed boson pair need a DD vector χ. At this grade the spin singlet r is forced because the only other brane vector is k and its square has no antisymmetric triplet. The mixed μ pair alternative fails saturation here. The leading two-scalar vertex has no χ and its trace again multiplies r. Extra powers of k inside the form factors need not be small at finite cut. The contribution of this class to the relative moment divided by $m_n$ is exactly

    (6d²/√a) ∫ d⁴k/(2π)⁴ D_L(k) [ U(k²)U(k²) − V(k²) ] .

The two opposite endpoint factors stand for the coefficient at k times the one at −k. The formula assumes these two kernels do not depend on n, as they do not for spectator-free vacuum sewings with external sources on separate disks. Even an arbitrary finite mismatch of these form factors therefore drops out of the **second difference**. For example $U=e^{-\alpha' k^2}$, $V=1$ gives $[1/(L+2\alpha')-1/L]/(16\pi^2)$ for the integral. This is a check with model form factors, not a determination of those kernels. The derivation also applies when the scalar translation is smeared in one common linear frame, in which case $V=U^2$ for that translated quadratic action. It does not assert this identity for full higher derivative disks.

**A different contact.** From SWY (3.7), (3.11), (A.35), the Euclidean photon current in the same normalisation is $i c\,\bar\eta^b_{\mu\nu} k_\nu W^b$, $c^2=2\pi g\alpha'^2$. It is transverse and $[\bar\eta^b k]\cdot[\bar\eta^c k]=k^2\delta^{bc}$. With real Euclidean photon covariance the pair at opposite momenta thus contributes $+c^2r^2/[2(4\pi L)^2]$ to the exponent from the leading current. This is a **leading quartic** contact. It must be counted within the construction of the matched quartic, never added a second time to SWY's coefficient. A pole-only test misses it. Higher momentum completion, supersymmetric partners and finite hard cells are required to transport the full result across a change of L. The abelian open cubic has zero on-shell residue. The one-open one-closed D3 conversion in Lin et al. (2.30) has total degree six, so a degree-one dilatino would require an open degree five, which does not exist. A cancelled open pole in that diagram can still leave a local one-dilatino source.

## Limits on the inference

I recover [D314 UNIFORM](../d314/UNIFORM.md) and [CONTACT](../d314/CONTACT.md) in their stated scopes. With all light NS, R and exceptional modes retained on both sides of coincidence, a heavier level $N+h$ with $N\ge\Delta>0$ has its jth h derivative bounded by $e^{-N\sigma/2} j!(2/N)^{j+1}$ by splitting off half the heat damping on the stub $\sigma$. This includes fixed polynomial length numerators by increasing j. A positive real quartic chart for $Y=tw$ with a remainder bounded by $C(h+|Y|^2)|Y|^4$ in the disk potential before division by $t^2$ gives a uniform local majorant. Put $s=\max(h,t)$ and $Y=(t/\sqrt s)y$. The exponent is bounded above by $-(h/s)|y|^2-c(t/s)^2|y|^4$ for sufficiently small patch and some $c>0$. One of the ratios is unity. A residual grade $s^b$, $1<b<3$, times a polynomial against that majorant gives the bound, up to a fixed factor,

    t³ ∫₀ᴴ h² max(h,t)^(b−6) dh = tᵇ/3 + (tᵇ−t³ H^(b−3))/(3−b).

This verifies a sufficient condition, not uniform convergence of the full vertex and ghost expansion. In particular a moving perturbation $t^{1/4}\exp[-h/t^{3/4}-t^{3/4}/h]$ in the rescaled integrand still evades both endpoint tests and contributes order t without the hypothesis. The isolated spin products and translated scalar sector pass the controls above. They cannot prove a global bound outside the patch.

The remaining IR matching can be posed with each long edge split at the same fixed cuts on all three observables. For example a joined closed exchange has integrand

    ∫ d⁶χ d⁶q/(2π)⁶ e^(iq·χ) exp[−T(q²+P²)]/(q²+P²)
       × [ V_inst(χ; external legs, q,P) Π V_D3(external legs,−q,−P) ]_projected .

Here Π is the physical polarisation numerator with the off-shell BRST completion in the chosen gluing, and the bracket includes the common instanton integral and eight-odd extraction. Parallel P is measured in the units dual to χ. Subtract the isolated terms above, restore all complementary cells including simultaneous light corners, take the same pole and threshold finite part at degree $4+2n$, divide the relative half-order by $m_n$, then take weights $1,-2,1$. The required input is the joined numerator **through terms proportional to the inverse propagator**, as well as the matching of the open conversions to the hard sources. Neither an on-shell residue nor P79 determines that integral. The missing global integration class and regular quantum push-forward are independent of this IR issue.

Run check_ir.py. The [output](ir-output.txt) records the checks with SymPy 1.14 and mpmath 1.3, including 42-digit working precision in radial quadrature. P79 was publicly frozen. [Additional sector checks](IR-FREEZE.md) were recorded locally before running, not registered forecasts. The source screen included the cited primary texts, D-instanton and D3 spin and cylinder keywords, arXiv, and public web searches for related GitHub and Zenodo records on 31 December. No priority claim or specialist review.
